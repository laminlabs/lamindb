from __future__ import annotations

import os
import shutil
from datetime import datetime
from typing import TYPE_CHECKING
from uuid import uuid4

import fsspec
from lamindb_setup import logger
from lamindb_setup.core import StorageSettings
from lamindb_setup.core.upath import (
    LocalPathClasses,
    UPath,
)

from lamindb.core._settings import settings

if TYPE_CHECKING:
    from lamindb_setup.types import AnyPath, AnyPathStr

    from lamindb.models.artifact import Artifact


AUTO_KEY_PREFIX = ".lamindb/"


# add type annotations back asap when re-organizing the module
def auto_storage_key_from_artifact(artifact: Artifact):
    if (real_key := artifact._real_key) is not None:
        return real_key
    key = artifact.key
    if key is None or artifact._key_is_virtual:
        return auto_storage_key_from_artifact_uid(
            artifact.uid, artifact.suffix, artifact._single_path_across_versions
        )
    return artifact.key


def auto_storage_key_from_artifact_uid(
    uid: str, suffix: str, single_path_across_versions: bool
) -> str:
    assert isinstance(suffix, str)  # noqa: S101 Suffix cannot be None.
    if single_path_across_versions:
        uid_storage = uid[:16]  # 16 chars, leave 4 chars for versioning
    else:
        uid_storage = uid
    storage_key = f"{AUTO_KEY_PREFIX}{uid_storage}{suffix}"
    return storage_key


def check_path_is_child_of_root(path: AnyPathStr, root: AnyPathStr) -> bool:
    if fsspec.utils.get_protocol(str(path)) != fsspec.utils.get_protocol(str(root)):
        return False
    path_upath = UPath(path)
    root_upath = UPath(root)
    if path_upath.protocol == "s3":
        endpoint_path = path_upath.storage_options.get("endpoint_url", "")
        endpoint_root = root_upath.storage_options.get("endpoint_url", "")
        if endpoint_path != endpoint_root:
            return False
    # we don't resolve http links because they can resolve into a different domain
    # for example into a temporary url
    if path_upath.protocol not in {"http", "https"}:
        path_upath = path_upath.resolve()
        root_upath = root_upath.resolve()
    # str is needed to eliminate UPath storage_options
    # which affect equality checks
    return UPath(str(root_upath)) in UPath(str(path_upath)).parents


# returns filepath and root of the storage
def attempt_accessing_path(
    artifact: Artifact,
    storage_key: str,
    using: str | None = None,
    access_token: str | None = None,
) -> tuple[UPath, StorageSettings]:
    # check whether the file is in the default db and whether storage
    # matches default storage
    from lamindb.models import Storage

    if (
        artifact._state.db in ("default", None)
        and artifact.storage_id == settings.storage._id
    ):
        if access_token is None:
            storage_settings = settings.storage
        else:
            storage_settings = StorageSettings(
                settings.storage.root, access_token=access_token
            )
    else:
        if artifact._state.db not in ("default", None) and using is None:
            storage = Storage.connect(artifact._state.db).get(id=artifact.storage_id)
        else:
            storage = Storage.objects.using(using).get(id=artifact.storage_id)
        # find a better way than passing None to instance_settings in the future!
        storage_settings = StorageSettings(storage.root, access_token=access_token)
    path = storage_settings.key_to_filepath(storage_key)
    return path, storage_settings


def filepath_from_artifact(
    artifact: Artifact, using: str | None = None
) -> tuple[UPath, StorageSettings | None]:
    if (local_filepath := getattr(artifact, "_local_filepath", None)) is not None:
        return local_filepath.resolve(), None
    storage_key = auto_storage_key_from_artifact(artifact)
    path, storage_settings = attempt_accessing_path(artifact, storage_key, using=using)
    return path, storage_settings


def _cache_key_from_artifact_storage(
    artifact: Artifact, storage_settings: StorageSettings | None
):
    cache_key = None
    if (
        artifact._key_is_virtual
        and artifact.key is not None
        and storage_settings is not None
        # A pending upload is not latest, so it keeps a version-specific cache path.
        and artifact.is_latest
    ):
        root = storage_settings.root
        cache_key = (root / artifact.key).path
        # .path does not strip protocol for http
        # have to do it manually
        if root.protocol in {"http", "https"}:
            cache_key = cache_key.split("://", 1)[-1]
    return cache_key


# return filepath and cache_key if needed
def filepath_cache_key_from_artifact(
    artifact: Artifact, using: str | None = None
) -> tuple[UPath, str | None]:
    filepath, storage_settings = filepath_from_artifact(artifact, using)
    if isinstance(filepath, LocalPathClasses):
        return filepath, None
    cache_key = _cache_key_from_artifact_storage(artifact, storage_settings)
    return filepath, cache_key


def store_file_or_folder(
    local_path: AnyPathStr,
    storage_path: UPath,
    print_progress: bool = True,
    *,
    preserve_existing: bool = False,
    **kwargs,
) -> UPath | None:
    """Store file or folder (localpath) at storagepath.

    With `preserve_existing`, a failed write puts the previous content back at
    `storage_path`, except for a single cloud object, see
    `content_may_have_changed()`. Returns the backup of that content if the write
    made one, for the caller to pass to `discard_backup()`.
    """
    local_path = UPath(local_path)
    # A `.lance` directory is an append-only version store. Copying it by
    # replacing the destination would drop fragments written only there.
    if local_path.suffix == ".lance" and local_path.is_dir():
        from ._lance import continues_lance_dataset, store_lance_directory

        # A new table, such as a later `from_dataframe()`, does not continue
        # the dataset already stored here. Replacing that directory is unchanged.
        if continues_lance_dataset(local_path, storage_path):
            store_lance_directory(
                local_path,
                storage_path,
                print_progress=print_progress,
                **kwargs,
            )
            return None
    if (
        isinstance(storage_path, LocalPathClasses)
        and local_path.resolve() == storage_path.resolve()
    ):
        return None
    if preserve_existing and isinstance(storage_path, LocalPathClasses):
        return _overwrite_local(local_path, storage_path, print_progress, **kwargs)
    if preserve_existing and local_path.is_dir():
        return _overwrite_cloud_folder(
            local_path, storage_path, print_progress, **kwargs
        )
    _store_file_or_folder(local_path, storage_path, print_progress, **kwargs)
    return None


def stat_uncached(path: UPath) -> os.stat_result | None:
    """Stat `path` without a cached listing. Returns `None` if nothing is there."""
    path.fs.invalidate_cache(path.path)
    try:
        return path.stat()
    except FileNotFoundError:
        return None


def content_may_have_changed(
    local_path: AnyPathStr,
    storage_path: UPath,
    previous: os.stat_result | None,
    error: Exception,
) -> bool:
    """Whether a failed `store_file_or_folder()` may have changed `storage_path`.

    `previous` is the result of `stat_uncached()` before the write.
    """
    if isinstance(error, PreviousContentNotRestored):
        return True
    if isinstance(storage_path, LocalPathClasses):
        return False
    if previous is not None and UPath(local_path).is_dir():
        # the write restored the folder from its backup
        return False
    # a server can store an object and still answer with an error
    try:
        return stat_uncached(storage_path) != previous
    except Exception:
        return True


class PreviousContentNotRestored(RuntimeError):
    """An overwrite failed and its path does not hold the previous content again."""

    def __init__(self, storage_path: UPath, backup: UPath):
        super().__init__(
            f"could not restore {storage_path}, its previous content is at {backup}"
        )


def _backup_path(storage_path: UPath) -> UPath:
    return storage_path.with_name(f".{storage_path.name}.{uuid4().hex}.backup")


def discard_backup(backup: UPath) -> None:
    try:
        delete_storage(backup, raise_file_not_found_error=False)
    except Exception as error:
        logger.warning(f"could not remove obsolete backup {backup}: {error}")


def _overwrite_local(
    local_path: UPath, storage_path: UPath, print_progress: bool, **kwargs
) -> UPath:
    storage_path = storage_path.resolve()
    backup = _backup_path(storage_path)
    try:
        storage_path.replace(backup)
        _store_file_or_folder(local_path, storage_path, print_progress, **kwargs)
        if local_path.is_file():
            shutil.copymode(backup, storage_path)
    except BaseException:
        if backup.exists():
            try:
                delete_storage(storage_path, raise_file_not_found_error=False)
                backup.replace(storage_path)
            except BaseException as error:
                raise PreviousContentNotRestored(storage_path, backup) from error
        raise
    return backup


def _overwrite_cloud_folder(
    local_path: UPath, storage_path: UPath, print_progress: bool, **kwargs
) -> UPath:
    backup = _backup_path(storage_path)
    fs = storage_path.fs
    files = fs.find(storage_path.path)
    backup_files = [
        backup.path + file.removeprefix(storage_path.path) for file in files
    ]
    try:
        fs.copy(files, backup_files, on_error="raise")
    except Exception:
        discard_backup(backup)
        raise
    try:
        _store_file_or_folder(local_path, storage_path, print_progress, **kwargs)
    except Exception:
        try:
            delete_storage(storage_path, raise_file_not_found_error=False)
            fs.copy(backup_files, files, on_error="raise")
            if fs.find(storage_path.path) != files:
                raise OSError(f"{storage_path} has other files than before")
        except BaseException as error:
            raise PreviousContentNotRestored(storage_path, backup) from error
        discard_backup(backup)
        raise
    except KeyboardInterrupt as error:
        # fsspec keeps uploading in its background thread, which would mix with a restore
        raise KeyboardInterrupt(
            f"{storage_path} is partly overwritten, its previous content is at {backup}"
        ) from error
    return backup


def _store_file_or_folder(
    local_path: UPath, storage_path: UPath, print_progress: bool, **kwargs
) -> None:
    if not isinstance(storage_path, LocalPathClasses):
        # this uploads files and directories
        if local_path.is_dir():
            create_folder = False
            try:
                # if storage_path already exists we need to delete it
                # if local_path is a directory
                # to replace storage_path correctly
                if storage_path.stat().as_info()["type"] == "directory":
                    storage_path.rmdir()
                else:
                    storage_path.unlink()
            except (FileNotFoundError, PermissionError):
                pass
        else:
            create_folder = None
        storage_path.upload_from(
            local_path,
            create_folder=create_folder,
            print_progress=print_progress,
            **kwargs,
        )
    else:  # storage path is local
        storage_path.parent.mkdir(parents=True, exist_ok=True)
        if local_path.is_file():
            shutil.copyfile(local_path, storage_path)
        else:
            if storage_path.exists():
                shutil.rmtree(storage_path)
            shutil.copytree(local_path, storage_path)


def delete_storage_using(
    artifact: Artifact,
    storage_key: str,
    raise_file_not_found_error: bool = True,
    using: str | None = None,
) -> None | str:
    filepath, _ = attempt_accessing_path(artifact, storage_key, using=using)
    return delete_storage(
        filepath, raise_file_not_found_error=raise_file_not_found_error
    )


def delete_storage(
    storagepath: AnyPath, raise_file_not_found_error: bool = True
) -> None | str:
    """Delete arbitrary artifact."""
    if storagepath.is_file():
        storagepath.unlink()
    elif storagepath.is_dir():
        if isinstance(storagepath, LocalPathClasses):
            shutil.rmtree(storagepath)
        else:
            storagepath.rmdir()
    elif raise_file_not_found_error:
        raise FileNotFoundError(f"{storagepath} is not an existing path!")
    else:
        return "did-not-delete"
    return None


def _replace_cache(source: UPath, dest: UPath) -> None:
    """Move a version-specific cache onto the virtual-key path."""
    if source == dest or not source.exists():
        return
    if dest.exists():
        if dest.is_dir():
            shutil.rmtree(dest)
        else:
            dest.unlink()
    else:
        dest.parent.mkdir(parents=True, exist_ok=True)
    source.replace(dest)
    mts = datetime.now().timestamp() + 1.0
    if dest.is_dir():
        for file in dest.rglob("*"):
            if file.is_file():
                os.utime(file, times=(mts, mts))
    else:
        os.utime(dest, times=(mts, mts))
