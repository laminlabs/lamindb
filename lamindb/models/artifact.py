# ruff: noqa: TC004
from __future__ import annotations

import shutil
import types
import warnings
from collections import defaultdict
from pathlib import Path, PurePath, PurePosixPath
from typing import (
    TYPE_CHECKING,
    Any,
    Iterator,
    Literal,
    NoReturn,
    Protocol,
    TypeVar,
    Union,
    overload,
)

import fsspec
import lamindb_setup as ln_setup
from django.db import models
from django.db.models import CASCADE, PROTECT, Q
from django.db.models.functions import Length
from lamindb_setup import logger
from lamindb_setup import settings as setup_settings
from lamindb_setup.core import colors
from lamindb_setup.core._hub_core import (
    get_instance_slug_by_uid,
    select_storage_or_parent,
)
from lamindb_setup.core.hashing import HASH_LENGTH, hash_dir, hash_file
from lamindb_setup.core.upath import (
    LocalPathClasses,
    UPath,
    create_path,
    fs_for_moving,
    get_stat_dir_cloud,
    get_stat_file_cloud,
)
from postgrest.exceptions import APIError

from lamindb.base.types import CanonicalSuffix, TransferMode

from ..base.fields import (
    BigIntegerField,
    BooleanField,
    CharField,
    ForeignKey,
    TextField,
)
from ..base.users import current_user_id
from ..base.utils import deprecated, strict_classmethod
from ..core._compat import (
    is_package_installed,
    is_polars_dataframe,
    with_package_obj,
)
from ..core._settings import settings
from ..core.storage._via import ViaAccessor
from ..errors import (
    FieldValidationError,
    IntegrityError,
    InvalidArgument,
    NoStorageLocationForSpace,
    UnknownStorageLocation,
    ValidationError,
)
from ._feature_manager import (
    FeatureManager,
    get_label_links,
)
from ._is_versioned import (
    IsVersioned,
    create_uid,
)
from ._lineage import (
    get_run,
    populate_recreating_run,
    track_run_inputs,
)
from ._relations import (
    dict_module_name_to_model_name,
    dict_related_model_to_related_name,
)
from ._transfer import normalize_transfer_config
from .feature import Feature, JsonValue
from .has_parents import view_lineage
from .query_set import QuerySet, SQLRecordList
from .run import Run, TracksRun, TracksUpdates, User
from .save import (
    check_and_attempt_clearing,
    check_and_attempt_upload,
)
from .schema import (
    Schema,
    external_slot_schema,
    is_external_only_schema,
    is_flat_feature_schema,
    schema_requires_content_curator,
)
from .sqlrecord import (
    BaseSQLRecord,
    Branch,
    IsLink,
    Space,
    SQLRecord,
    _get_record_kwargs,
    check_key,
)
from .storage import Storage
from .ulabel import ULabel


def _lazy_load_storage_module():
    """Lazy-import storage to avoid loading pandas/anndata at package import."""
    from ..core.storage import (
        delete_storage,
        infer_suffix,
        write_to_disk,
    )
    from ..core.storage.paths import (
        AUTO_KEY_PREFIX,
        auto_storage_key_from_artifact,
        auto_storage_key_from_artifact_uid,
        check_path_is_child_of_root,
        filepath_cache_key_from_artifact,
        filepath_from_artifact,
    )

    return types.SimpleNamespace(
        delete_storage=delete_storage,
        infer_suffix=infer_suffix,
        write_to_disk=write_to_disk,
        AUTO_KEY_PREFIX=AUTO_KEY_PREFIX,
        auto_storage_key_from_artifact=auto_storage_key_from_artifact,
        auto_storage_key_from_artifact_uid=auto_storage_key_from_artifact_uid,
        check_path_is_child_of_root=check_path_is_child_of_root,
        filepath_cache_key_from_artifact=filepath_cache_key_from_artifact,
        filepath_from_artifact=filepath_from_artifact,
    )


# Cache the storage utils on first use
_storage_cache: object | None = None


# refactor this module to group logic that needs storage access in a class
# in the future; then we don't need _s() anymore
def _s():
    global _storage_cache
    if _storage_cache is None:
        _storage_cache = _lazy_load_storage_module()
    return _storage_cache


def _identify_zarr_type(storepath, *, check: bool = True):
    """Lazy-import to avoid loading storage at package import."""
    try:
        from ..core.storage._zarr import identify_zarr_type

        return identify_zarr_type(storepath, check=check)
    except ImportError:
        raise ImportError("Please install zarr: pip install zarr") from None


if TYPE_CHECKING:
    from collections.abc import Iterable

    import pandas as pd
    from anndata import AnnData
    from fsspec import AbstractFileSystem
    from lamindb_setup.types import AnyPathStr
    from mudata import MuData  # noqa: TC004
    from polars import DataFrame as PolarsDataFrame
    from polars import LazyFrame as PolarsLazyFrame
    from pyarrow.dataset import Dataset as PyArrowDataset

    try:
        from spatialdata import SpatialData  # noqa: TC004
    except Exception:  # pragma: no cover
        SpatialData = Any
    try:
        from tiledbsoma import Collection as SOMACollection
        from tiledbsoma import Experiment as SOMAExperiment
        from tiledbsoma import Measurement as SOMAMeasurement
    except Exception:  # pragma: no cover
        SOMACollection = Any
        SOMAExperiment = Any
        SOMAMeasurement = Any

    from ..base.types import (
        ArtifactKind,
        StrField,
    )
    from ..core.storage._backed_access import (
        AnnDataAccessor,
        BackedAccessor,
        SpatialDataAccessor,
    )
    from ..core.storage._lance import LanceAccessor
    from ..core.storage.types import ScverseDataStructures
    from ._label_manager import LabelManager
    from .block import ArtifactBlock
    from .collection import Collection
    from .project import Project, Reference
    from .query_manager import RelatedManager
    from .record import Record
    from .transform import Transform
else:
    AnyPathStr = Any
    AnnData = Any
    MuData = Any
    SpatialData = Any
    SOMACollection = Any
    SOMAExperiment = Any
    SOMAMeasurement = Any
    PyArrowDataset = Any
    PolarsDataFrame = Any
    PolarsLazyFrame = Any
    AbstractFileSystem = Any
    ArtifactKind = Any
    StrField = Any
    AnnDataAccessor = Any
    BackedAccessor = Any
    SpatialDataAccessor = Any
    LanceAccessor = Any
    ScverseDataStructures = Any
    LabelManager = Any
    ArtifactBlock = Any
    Collection = Any
    Project = Any
    Reference = Any
    RelatedManager = Any
    Record = Any
    Transform = Any


OUTDATED_ARTIFACT_FILES_OVERWRITTEN_MSG = (
    "Cannot read this outdated artifact version: "
    "its files were overwritten and are no longer available.\n"
    "Read from the latest version: artifact.versions.get(is_latest=True)"
)


def process_pathlike(
    filepath: UPath,
    storage: Storage,
    using: str | None,
    skip_existence_check: bool = False,
) -> tuple[Storage, bool]:
    """Determines the appropriate storage for a given path and whether to use an existing storage key."""
    if not skip_existence_check:
        try:  # check if file exists
            exists = filepath.exists()
        except Exception as e:
            # s3fs: PermissionError; gcsfs 403: OSError("Forbidden: ...")
            if not (
                isinstance(e, PermissionError)
                or (isinstance(e, OSError) and "forbidden" in str(e).lower())
                # gcsfs.HttpError for anonymous/no credentials; .code is int 401
                or getattr(e, "code", None) == 401
            ):
                raise
            logger.warning(f"failed to check existence of {filepath}, proceeding: {e}")
        else:
            if not exists:
                raise FileNotFoundError(filepath)
    if _s().check_path_is_child_of_root(filepath, storage.root):
        use_existing_storage_key = True
        return storage, use_existing_storage_key
    else:
        # check whether the path is part of one of the existing
        # already-registered storage locations
        result = None
        # within the hub, we don't want to perform check_path_in_existing_storage
        if using is None:
            result = check_path_in_existing_storage(
                filepath, check_hub_register_storage=setup_settings.instance.is_on_hub
            )
        if isinstance(result, Storage):
            use_existing_storage_key = True
            return result, use_existing_storage_key
        else:
            # if the path is in the cloud, we have a good candidate
            # for the storage root: the bucket
            if not isinstance(filepath, LocalPathClasses):
                # for a cloud path, new_root defaults to the bucket (or hf repo)
                if filepath.protocol == "hf":
                    hf_path = filepath.fs.resolve_path(filepath.as_posix())
                    if hasattr(hf_path, "root"):
                        new_root = "hf://" + hf_path.root
                    else:
                        hf_path.path_in_repo = ""
                        new_root = "hf://" + hf_path.unresolve().rstrip("/")
                else:
                    if filepath.protocol == "s3":
                        # check that endpoint_url didn't propagate here
                        # as a part of the path string
                        assert "?" not in filepath.path  # noqa: S101
                    new_root = list(filepath.parents)[-1].as_posix().rstrip("/")
                # Re the Parallel execution of the logic below:
                # One of the threads (or processes) would start to write the hub record and then the test file.
                # The other ones would retrieve the hub record and the test file.
                # All of them would come out of the exercise with storage_record.instance_uid == setup_settings.instance.uid
                # and all of them would raise UnkownStorageLocation.
                # Then one of these threads will trigger storage_record.delete() but also this is idempotent;
                # this means they all throw the same error and deletion of the inexistent stuff (hub record, marker file)
                # would just silently fail.
                # Edge case: A user legitimately creates a storage location and another user runs this here at the exact same time.
                # There is no way to decide then which is the legitimate creation.
                try:
                    storage_record = Storage(root=new_root).save()
                except APIError:
                    # Hub RLS rejects a storage root that is a parent of an
                    # already-registered location (e.g. the bucket vs. bucket/folder).
                    # The raw APIError is not actionable, so if children exist under
                    # the bucket, recommend a more specific prefix of this path.
                    # If there are no children, the failure is unrelated — re-raise.
                    child_roots = Storage.filter(
                        root__startswith=f"{new_root}/"
                    ).values_list("root", flat=True)
                    if not child_roots.exists():
                        raise
                    recommended_root = new_root
                    # Walk from the bucket toward the file; pick the first prefix
                    # that is not a parent of any existing child storage.
                    for parent in reversed(filepath.parents):
                        parent_root = parent.as_posix().rstrip("/")
                        if not any(
                            root.startswith(f"{parent_root}/") for root in child_roots
                        ):
                            recommended_root = parent_root
                            break
                    raise UnknownStorageLocation(
                        f"{new_root} is a parent of an existing storage location; "
                        f"register a more specific one instead: ln.Storage(root='{recommended_root}').save()"
                    ) from None
                if storage_record.instance_uid == setup_settings.instance.uid:
                    # we don't want to inadvertently create managed storage locations
                    # hence, we revert the creation and throw an error
                    storage_record.delete()
                    raise UnknownStorageLocation(
                        f"Path {filepath} is not contained in any known storage location:\n{Storage.to_dataframe()[['uid', 'root', 'type']]}\n\n"
                        f"Create a managed storage location that contains the path, e.g., by calling: ln.Storage(root='{new_root}').save()"
                    )
                use_existing_storage_key = True
                return storage_record, use_existing_storage_key
            # if the filepath is local
            else:
                use_existing_storage_key = False
                # if the default storage is local we'll throw an error if the user
                # doesn't provide a key
                if storage.type == "local":
                    return storage, use_existing_storage_key
                # if the default storage is in the cloud (the file is going to
                # be uploaded upon saving it), we treat the filepath as a cache
                else:
                    return storage, use_existing_storage_key


def process_data(
    provisional_uid: str,
    data: AnyPathStr | pd.DataFrame | AnnData,
    format: str | None,
    key: str | None,
    storage: Storage,
    using: str | None,
    skip_existence_check: bool = False,
    is_replace: bool = False,
    to_disk_kwargs: dict[str, Any] | None = None,
) -> tuple[Any, Path | UPath, str, Storage, bool]:
    """Serialize a data object that's provided as file or in memory.

    if not overwritten, data gets stored in default storage
    """
    if with_package_obj(data, "AnnData", "anndata", lambda obj: True)[0]:
        is_anndata = True
        is_pathlike = False
    elif isinstance(data, (str, Path, UPath)):
        is_anndata = False
        is_pathlike = True
    else:
        is_anndata = False
        is_pathlike = False

    if key is not None:
        key_path = PurePosixPath(key)
        _, key_raw_suffix = CanonicalSuffix.extract_from_path(key_path)
        # use suffix as the (adata) format if the format is not provided
        if is_anndata and format is None and key_raw_suffix != "":
            format = key_raw_suffix[1:]
    else:
        key_raw_suffix = None

    if is_pathlike:
        access_token = (
            storage._access_token if hasattr(storage, "_access_token") else None
        )
        path = create_path(data, access_token=access_token)
        # we don't resolve http links because they can resolve into a different domain
        # for example into a temporary url
        if path.protocol not in {"http", "https"}:
            path = path.resolve()

        storage, use_existing_storage_key = process_pathlike(
            path,
            storage=storage,
            using=using,
            skip_existence_check=skip_existence_check,
        )
        suffix, raw_suffix = CanonicalSuffix.extract_from_path(path)
        memory_rep = None
    elif (
        is_anndata
        or data_is_dataframe(data)
        or data_is_scversedatastructure(data, "MuData")
        or data_is_scversedatastructure(data, "SpatialData")
    ):
        storage = storage
        memory_rep = data
        suffix = raw_suffix = _s().infer_suffix(data, format)
    else:
        raise NotImplementedError(
            f"Do not know how to create an Artifact from {data}, pass a path instead."
        )

    # Check for suffix consistency
    if key_raw_suffix is not None and key_raw_suffix != raw_suffix and not is_replace:
        # consciously omitting a trailing period
        if is_pathlike:
            message = f"The passed path's suffix '{raw_suffix}' must match the passed key's suffix '{key_raw_suffix}'."
        else:
            message = f"The passed key's suffix '{key_raw_suffix}' must match the passed path's suffix '{raw_suffix}'."
        raise InvalidArgument(message)

    # in case we have an in-memory representation, we need to write it to disk
    if memory_rep is not None:
        path = settings.cache_dir / f"{provisional_uid}{suffix}"
        logger.info("writing the in-memory object into cache")
        if to_disk_kwargs is None:
            to_disk_kwargs = {}
        _s().write_to_disk(data, path, **to_disk_kwargs)
        use_existing_storage_key = False

    return memory_rep, path, suffix, storage, use_existing_storage_key


def _validate_stats(
    stats: dict[str, Any],
) -> tuple[int | None, str | None, str | None, int | None]:
    """Validates precomputed stats passed via `Artifact(_stats=...)`."""
    if not isinstance(stats, dict):
        raise ValueError(f"_stats must be a dict, got {type(stats).__name__}")
    unknown = set(stats) - {"size", "hash", "hash_type", "n_files"}
    if unknown:
        raise ValueError(f"_stats has unknown keys: {sorted(unknown)}")
    size = stats.get("size")
    hash = stats.get("hash")
    hash_type = stats.get("hash_type")
    n_files = stats.get("n_files")
    for name, value in (("size", size), ("n_files", n_files)):
        if value is not None and (
            isinstance(value, bool) or not isinstance(value, int) or value < 0
        ):
            raise ValueError(
                f"_stats['{name}'] must be a non-negative integer, got {value!r}"
            )
    if hash is not None:
        if not isinstance(hash, str) or not 0 < len(hash) <= HASH_LENGTH:
            raise ValueError(
                f"_stats['hash'] must be a string of at most {HASH_LENGTH} characters, got {hash!r}"
            )
        if not isinstance(hash_type, str) or not 0 < len(hash_type) <= 30:
            raise ValueError(
                f"_stats['hash_type'] is required with a hash and must be at most 30 characters, got {hash_type!r}"
            )
    elif hash_type is not None:
        raise ValueError("_stats['hash_type'] requires _stats['hash']")
    return size, hash, hash_type, n_files


def get_stat_or_artifact(
    path: UPath,
    storage: Record,
    key: str | None = None,
    check_hash: bool = True,
    is_replace: bool = False,
    instance: str | None = None,
    skip_hash_lookup: bool = False,
    skip_key_revises_lookup: bool = False,
    target_branch_id: int | None = None,
    stats: dict[str, Any] | None = None,
    _run_artifact_space_id: int | None = None,
) -> Union[tuple[int, str | None, str | None, int | None, Artifact | None], Artifact]:
    """Retrieves file statistics or an existing artifact based on the path, hash, and key."""
    n_files = None
    if stats is not None:
        size, hash, hash_type, n_files = _validate_stats(stats)
        if hash is None:
            # without a hash there is nothing to deduplicate against
            return size, hash, hash_type, n_files, None
    elif settings.creation.artifact_skip_size_hash and _run_artifact_space_id is None:
        return None, None, None, n_files, None
    elif getattr(path, "suffix", None) == ".lance" and path.is_dir():
        from ..core.storage._lance import hash_lance_directory

        size, hash, hash_type, n_files = hash_lance_directory(path)
    elif not isinstance(path, LocalPathClasses):
        size, hash, hash_type = None, None, None
        try:
            if (stat := path.stat()) is not None:  # one network request
                # convert UPathStatResult to fsspec info dict
                stat = stat.as_info()
                if (store_type := stat["type"]) == "file":
                    size, hash, hash_type = get_stat_file_cloud(
                        stat, protocol=path.protocol
                    )
                elif store_type == "directory":
                    size, hash, hash_type, n_files = get_stat_dir_cloud(path)
        except Exception as e:
            logger.warning(
                f"failed to retrieve stats for {path}, proceeding without size and hash: {e}"
            )
            return None, None, None, None, None
        if hash is None:
            logger.warning(f"did not add hash for {path}")
            return size, hash, hash_type, n_files, None
    else:
        if path.is_dir():
            size, hash, hash_type, n_files = hash_dir(path)
        else:
            size, hash, hash_type = hash_file(path)
    if not check_hash:
        return size, hash, hash_type, n_files, None
    # Empty files all share the same content hash; skip cross-artifact hash
    # lookup so creating a new empty file path yields a new artifact.
    if n_files is None and size == 0 and _run_artifact_space_id is None:
        skip_hash_lookup = True
    previous_artifact_version = None
    artifacts_qs = Artifact.objects.using(instance)
    if _run_artifact_space_id is not None and not skip_hash_lookup:
        # Checked run files must not reuse an unrelated artifact or change
        # storage/space. Resolve exact collisions before a transactional insert.
        artifacts_qs = artifacts_qs.filter(storage=storage, key=key)
        existing = artifacts_qs.filter(hash=hash).first()
        if existing is not None:
            if (
                existing.kind != "__lamindb_run__"
                or existing.space_id != _run_artifact_space_id
                or existing.branch_id == -1
            ):
                from ..core._secret_redaction import _UnsafeRunArtifact

                raise _UnsafeRunArtifact(
                    "skipping run attachment: matching content belongs to an incompatible artifact"
                )
            return existing
        artifacts_qs = artifacts_qs.filter(
            kind="__lamindb_run__", space_id=_run_artifact_space_id
        )
    # Only run key-based latest version lookup when creating a new artifact version from key.
    # If explicit `revises` was passed in the constructor, this flag is False so that we
    # do not override/validate version from key lookup during init.
    # Also skip on replace(): replacement updates content in-place and must not create
    # a new version from key.
    should_lookup_key_version = (
        key is not None and not is_replace and not skip_key_revises_lookup
    )
    if skip_hash_lookup:
        artifact_with_same_hash_exists = False
        if should_lookup_key_version:
            # only search for a previous version of the artifact
            # ignoring hash
            queryset_same_hash_or_same_key = artifacts_qs.filter(
                ~Q(branch_id=-1),
                key=key,
                storage=storage,
            ).order_by("-created_at", "-id")
        else:
            queryset_same_hash_or_same_key = artifacts_qs.none()
    else:
        # this purposefully leaves out the storage location and key that we have
        # in the hard database unique constraints
        # so that the user is able to find artifacts with the same hash across
        # storage locations and keys
        # if this is not desired, set skip_hash_lookup=True
        if key is None or is_replace:
            queryset_same_hash = artifacts_qs.filter(~Q(branch_id=-1), hash=hash)
            artifact_with_same_hash_exists = queryset_same_hash.exists()
        else:
            # the following query achieves one more thing beyond hash lookup
            # it allows us to find a previous version of the artifact based on
            # matching key & storage even if the hash is different
            # we do this here so that we don't have to do an additional query later
            # see the `previous_artifact_version` variable below
            queryset_same_hash_or_same_key = artifacts_qs.filter(
                ~Q(branch_id=-1),
                (Q(hash=hash) | Q(key=key, storage=storage))
                # Key lookup is conditionally included only for inferred latest version. For
                # explicit `revises`, we only need hash dedup and should skip key latest version lookup.
                if should_lookup_key_version
                else Q(hash=hash),
            ).order_by("-created_at", "-id")
            queryset_same_hash = queryset_same_hash_or_same_key.filter(hash=hash)
            artifact_with_same_hash_exists = queryset_same_hash.exists()
    if key is not None and not is_replace:
        if (
            not artifact_with_same_hash_exists
            and should_lookup_key_version
            and queryset_same_hash_or_same_key.exists()
        ):
            queryset_same_key = queryset_same_hash_or_same_key.filter(is_latest=True)
            if not queryset_same_key.exists():
                raise IntegrityError(
                    "Cannot create a new artifact version: matching non-trashed artifacts "
                    f"exist for key '{key}' in storage '{storage.root}', but none has "
                    "`is_latest=True`."
                )
            logger.important(
                f"creating new artifact version for key '{key}' in storage '{storage.root}'"
            )
            # prefer the latest version on the branch this artifact will be created
            # on (is_latest is per-branch, so a family can have several heads); fall
            # back to the most recent head across branches.
            previous_artifact_version = None
            if target_branch_id is not None:
                previous_artifact_version = queryset_same_key.filter(
                    branch_id=target_branch_id
                ).first()
            if previous_artifact_version is None:
                previous_artifact_version = queryset_same_key.first()
    if artifact_with_same_hash_exists:
        artifact_with_same_hash = queryset_same_hash.first()
        logger.important(
            f"returning artifact with same hash: {artifact_with_same_hash}; to track this artifact as an input, use: ln.Artifact.get()"
        )
        return artifact_with_same_hash
    else:
        return size, hash, hash_type, n_files, previous_artifact_version


def check_path_in_existing_storage(
    path: Path | UPath,
    check_hub_register_storage: bool = False,
    using: str | None = None,
) -> Storage | None:
    for storage in Storage.objects.using(using).order_by(Length("root").desc()):
        # if path is part of storage, return it
        if _s().check_path_is_child_of_root(path, root=storage.root):
            return storage
    # we don't see parents registered in the db, so checking the hub
    # just check for 2 writable cloud protocols, maybe change in the future
    if check_hub_register_storage and getattr(path, "protocol", None) in {"s3", "gs"}:
        result = select_storage_or_parent(path.as_posix())
        if result is not None:
            return Storage(**result, _skip_preparation=True).save()
    return None


def get_relative_path_to_directory(
    path: PurePath | Path | UPath, directory: PurePath | Path | UPath
) -> PurePath | Path | UPath:
    if isinstance(directory, UPath) and not isinstance(directory, LocalPathClasses):
        # this is safer for cloud paths such as http paths
        relpath = PurePath(
            path.as_posix().replace(directory.as_posix(), "").lstrip("/")
        )
    elif isinstance(directory, LocalPathClasses):
        relpath = path.resolve().relative_to(directory.resolve())  # type: ignore
    elif isinstance(directory, PurePath):
        relpath = path.relative_to(directory)
    else:
        raise TypeError("Directory not of type Path or UPath")
    return relpath


def _raise_upload_in_progress() -> NoReturn:
    raise ValueError(
        "An upload for this artifact is already in progress. "
        "Retry save() on the writer that started it, or construct it "
        "again with recover_upload=True after that writer has stopped. "
        "To store other content, load the artifact again and call replace()."
    )


class _UploadTakenOver(ValueError):
    """Another writer replaced this upload's token."""


def get_artifact_kwargs_from_data(
    *,
    data: Path | UPath | str | pd.DataFrame | ScverseDataStructures,
    key: str | None,
    run: Run | None,
    format: str | None,
    provisional_uid: str,
    version_tag: str | None,
    storage: Storage,
    using: str | None = None,
    is_replace: bool = False,
    skip_check_exists: bool = False,
    single_path_across_versions: bool | None = None,
    skip_hash_lookup: bool | None = None,
    to_disk_kwargs: dict[str, Any] | None = None,
    key_is_virtual: bool | None = None,
    skip_key_revises_lookup: bool = False,
    target_branch_id: int | None = None,
    stats: dict[str, Any] | None = None,
    _run_artifact_space_id: int | None = None,
    recover_upload: bool = False,
):
    memory_rep, path, suffix, storage, use_existing_storage_key = process_data(
        provisional_uid,
        data,
        format,
        key,
        storage,
        using,
        skip_check_exists,
        is_replace=is_replace,
        to_disk_kwargs=to_disk_kwargs,
    )

    check_path_in_storage = False
    real_key = None
    if use_existing_storage_key:
        inferred_key = get_relative_path_to_directory(
            path=path, directory=UPath(storage.root)
        ).as_posix()
        if key is None:
            key = inferred_key
        elif key != inferred_key:
            real_key = inferred_key
        check_path_in_storage = True
    else:
        storage = storage
    if skip_hash_lookup is None:
        # For paths already in registered storage, default mode registers in place
        # and skips hash lookup.
        effective_skip_hash_lookup = use_existing_storage_key
    else:
        # Explicit override: True skips hash lookup, False forces hash lookup.
        effective_skip_hash_lookup = skip_hash_lookup

    stat_or_artifact = get_stat_or_artifact(
        path=path,
        storage=storage,
        key=key,
        instance=using,
        is_replace=is_replace,
        skip_hash_lookup=effective_skip_hash_lookup,
        skip_key_revises_lookup=skip_key_revises_lookup,
        target_branch_id=target_branch_id,
        stats=stats,
        _run_artifact_space_id=_run_artifact_space_id,
    )
    if not isinstance(path, LocalPathClasses):
        local_filepath = None
        cloud_filepath = path
    else:
        local_filepath = path
        cloud_filepath = None
    privates = {
        "local_filepath": local_filepath,
        "cloud_filepath": cloud_filepath,
        "memory_rep": memory_rep,
        "check_path_in_storage": check_path_in_storage,
    }
    if (
        is_replace
        and isinstance(stat_or_artifact, Artifact)
        and stat_or_artifact.uid == provisional_uid
        and stat_or_artifact._storage_ongoing
    ):
        # this artifact has the hash of a stopped upload, but maybe not its content
        stat_or_artifact = (
            stat_or_artifact.size,
            stat_or_artifact.hash,
            stat_or_artifact._hash_type,
            stat_or_artifact.n_files,
            None,
        )
    if isinstance(stat_or_artifact, Artifact):
        existing_artifact = stat_or_artifact
        # if the artifact was unsuccessfully saved, we want to
        # enable re-uploading after returning the artifact object
        # the upload is triggered by whether the privates are returned
        if existing_artifact._storage_ongoing:
            # replace() is an explicit write of these bytes, including finishing
            # an upload of the same content that did not complete.
            if not recover_upload and not is_replace:
                _raise_upload_in_progress()
            existing_artifact._assign_storage_ongoing(renew=True)
            privates["key"] = key
            returned_privates = privates  # re-upload necessary
        else:
            returned_privates = {"key": key}
        returned_privates["is_artifact_storage_managed_by_current_instance"] = (
            existing_artifact.storage.instance_uid == setup_settings.instance.uid
        )
        return existing_artifact, returned_privates
    else:
        size, hash, hash_type, n_files, revises = stat_or_artifact

    # update local path
    if revises is not None:  # update provisional_uid
        provisional_uid = create_uid(revises=revises, version_tag=version_tag)
        if settings.cache_dir in path.parents:
            path = path.rename(path.with_name(f"{provisional_uid}{suffix}"))
            privates["local_filepath"] = path

    log_storage_hint(
        check_path_in_storage=check_path_in_storage,
        storage=storage,
        key=key,
        uid=provisional_uid,
        suffix=suffix,
        is_dir=n_files is not None,
    )

    if single_path_across_versions is None:
        # `_single_path_across_versions` stores the artifact under its 16-character stem
        # uid, so versions share one directory. Folders use that, including
        # `.lance`: Lance keeps versions inside the directory.
        single_path_across_versions = n_files is not None

    if check_path_in_storage:
        # True here means that we have a path in an existing storage with a virtual key
        real_key_is_set = real_key is not None
        if key_is_virtual is not None and key_is_virtual != real_key_is_set:
            raise ValueError(
                f"Passing a path in an existing storage {'with' if real_key_is_set else 'without'} "
                f"a virtual key and key_is_virtual={key_is_virtual} is incompatible."
            )
        # we use an actual storage key if key is not provided explicitly
        set_key_is_virtual = real_key_is_set
    else:
        # do we use a virtual or an actual storage key?
        set_key_is_virtual = (
            settings.creation._artifact_use_virtual_keys
            if key_is_virtual is None
            else key_is_virtual
        )

    # needed to check if the artifact storage is managed by the current instance on artifact init
    privates["is_artifact_storage_managed_by_current_instance"] = (
        storage.instance_uid == setup_settings.instance.uid
    )

    kwargs = {
        "uid": provisional_uid,
        "suffix": suffix,
        "hash": hash,
        "_hash_type": hash_type,
        "key": key,
        "size": size,
        "storage_id": storage.id,
        "n_files": n_files,
        "_overwrite_versions": single_path_across_versions,  # True for folder, False for file
        "n_observations": None,  # to implement
        "run_id": run.id if run is not None else None,
        "run": run,
        "_key_is_virtual": set_key_is_virtual,
        "revises": revises,
        "_real_key": real_key,
    }
    return kwargs, privates


def log_storage_hint(
    *,
    check_path_in_storage: bool,
    storage: Storage | None,
    key: str | None,
    uid: str,
    suffix: str,
    is_dir: bool,
) -> None:
    hint = ""
    if check_path_in_storage:
        display_root = storage.root  # type: ignore
        # check whether path is local
        if fsspec.utils.get_protocol(storage.root) == "file":  # type: ignore
            # if it's a local path, check whether it's in the current working directory
            root_path = Path(storage.root)  # type: ignore
            if _s().check_path_is_child_of_root(root_path, Path.cwd()):
                # only display the relative path, not the fully resolved path
                display_root = root_path.relative_to(Path.cwd())  # type: ignore
        hint += f"path in storage '{display_root}'"  # type: ignore
    else:
        hint += "path content will be copied to default storage upon `save()`"
    if key is None:
        storage_key = _s().auto_storage_key_from_artifact_uid(uid, suffix, is_dir)
        hint += f" with key `None` ('{storage_key}')"
    else:
        hint += f" with key '{key}'"
    logger.hint(hint)


def data_is_dataframe(data: Any) -> bool:
    # TODO: maybe check also for pandas.DataFrame subclasses,
    # but in this case also infer_suffix should be updated
    return (
        is_polars_dataframe(data)
        or with_package_obj(data, "DataFrame", "pandas", lambda obj: True)[0]
    )


def data_is_scversedatastructure(
    data: ScverseDataStructures | AnyPathStr,
    structure_type: Literal["AnnData", "MuData", "SpatialData"] | None = None,
    cloud_warning: bool = True,
) -> bool:
    """Determine whether a specific in-memory object or a path is any or a specific scverse data structure."""
    file_suffix = None
    if structure_type == "AnnData":
        file_suffix = ".h5ad"
    elif structure_type == "MuData":
        file_suffix = ".h5mu"
    # SpatialData does not have a unique suffix but `.zarr`

    # AnnData allows both AnnDataAccessor and AnnData
    class_name = data.__class__.__name__
    if structure_type is None:
        return any(
            class_name
            in (["AnnData", "AnnDataAccessor"] if cl_name == "AnnData" else [cl_name])
            for cl_name in ["AnnData", "MuData", "SpatialData"]
        )
    elif class_name in (
        ["AnnData", "AnnDataAccessor"]
        if structure_type == "AnnData"
        else [structure_type]
    ):
        return True

    data_type = structure_type.lower()
    if isinstance(data, (str, Path, UPath)):
        data_path = UPath(data)

        if file_suffix in data_path.suffixes:
            return True

        if data_path.suffix == ".zarr":
            type_suffix = f".{data_type}"
            if type_suffix in data_path.suffixes:
                return True

            # check only for local, expensive for cloud
            if fsspec.utils.get_protocol(data_path.as_posix()) == "file":
                return (
                    _identify_zarr_type(
                        data_path if structure_type == "AnnData" else data,
                        check=True if structure_type == "AnnData" else False,
                    )
                    == data_type
                )
            elif cloud_warning:
                logger.warning(
                    f"we do not check whether cloud zarr is {structure_type}"
                )
                return False

    return False


def data_is_soma_experiment(data: SOMAExperiment | AnyPathStr) -> bool:
    # We are not importing tiledbsoma here to keep loaded modules minimal
    if hasattr(data, "__class__") and data.__class__.__name__ == "Experiment":
        return True
    if isinstance(data, (str, Path, UPath)):
        return UPath(data).suffix == ".tiledbsoma"
    return False


_CONTENT_CONSTRUCTORS = {
    "DataFrame": "Artifact.from_dataframe()",
    "AnnData": "Artifact.from_anndata()",
    "MuData": "Artifact.from_mudata()",
    "SpatialData": "Artifact.from_spatialdata()",
    "tiledbsoma": "Artifact.from_tiledbsoma()",
}
# `.tsv` is tabular but `check_otype_artifact` leaves its otype unset.
# `.lance` is registered with `from_lance()` and is not a dataframe schema.
_TABULAR_SUFFIXES = {".parquet", ".csv", ".tsv", ".ipc"}


def _schema_label(schema: Schema) -> str:
    if schema.name:
        return f" '{schema.name}'"
    return ""


def _reject_unvalidated_feature_schema(
    schema: Schema | None,
    otype: str | None,
    path: Any,
) -> None:
    """Refuse to store a feature schema that `Artifact()` will not validate.

    A flat feature schema on an unstructured file is external metadata and is
    checked later. The same schema on a typed or tabular artifact describes
    dataset content. Only a `from_*` constructor validates that content.
    """
    if schema is None or not is_flat_feature_schema(schema):
        return
    suffix = ""
    if isinstance(path, (str, Path, UPath)):
        suffix = UPath(path).suffix.lower()
    if otype is None and suffix not in _TABULAR_SUFFIXES:
        return
    constructor = _CONTENT_CONSTRUCTORS.get(otype) if otype is not None else None
    if constructor is None and suffix in _TABULAR_SUFFIXES:
        constructor = "Artifact.from_dataframe()"
    label = _schema_label(schema)
    if constructor is not None:
        raise InvalidArgument(
            f"Schema{label} defines dataset features and cannot be validated "
            f"by Artifact(). Use {constructor}."
        )
    raise InvalidArgument(
        f"Schema{label} defines dataset features and cannot be validated "
        f"by Artifact() for an artifact with otype {otype!r}. Use a from_* "
        "constructor to validate dataset content, or a schema whose only slot "
        "is '__external__' to validate metadata."
    )


def _validate_flat_external_features(
    schema: Schema,
    features: dict[str, Any] | None,
    existing: Artifact | None,
    *,
    members: list[Feature] | None = None,
) -> dict[str, Any]:
    """Validate a flat feature schema as external metadata."""
    from lamindb.curators.core import DictCurator

    if not features:
        if existing is not None and not existing._state.adding:
            logger.important(
                "no new external features provided, using existing external "
                "features of artifact for validation"
            )
            features = existing.features.get_values(external_only=True)
        if not features:
            raise ValidationError(
                "Schema defines features but no feature values were provided. "
                "Pass features={...} to validate external metadata, or use "
                "Artifact.from_dataframe() to validate dataset content."
            )
    DictCurator(features, schema, members=members).validate()
    return features


def _validated_external_features(
    schema: Schema | None,
    features: dict[str, Any] | None,
    existing: Artifact | None,
    *,
    otype: str | None,
) -> dict[str, Any] | None:
    """Validate external metadata for `Artifact()`.

    An external-only schema is checked against its `__external__` slot. A flat
    feature schema on an unstructured artifact is checked directly, and is
    refused when no feature values are available. Content schemas are rejected
    before this runs.
    """
    if schema is None:
        return features
    external_only = is_external_only_schema(schema)
    flat_external = otype is None and is_flat_feature_schema(schema)
    if features is None and not external_only and not flat_external:
        return None

    # Curators import numpy. Blob artifacts have no schema, so keep that import
    # off the `lamin save` path.
    from lamindb.curators.core import (
        DictCurator,
        validate_external_features,
        validate_external_schema,
    )

    annotation_schema = external_slot_schema(schema) if external_only else schema
    members = list(annotation_schema.members)
    validate_external_schema(annotation_schema, members=members)

    if external_only:
        return validate_external_features(
            schema, features, existing, external_members=members
        )
    if flat_external:
        return _validate_flat_external_features(
            schema, features, existing, members=members
        )
    DictCurator(features, schema, members=members).validate()
    return features


def check_otype_artifact(
    data: AnyPathStr | pd.DataFrame | ScverseDataStructures,
    otype: str | None = None,
    cloud_warning: bool = True,
) -> str:
    if otype is not None:
        return otype

    if isinstance(data, (str, Path, UPath)):
        is_pathlike = True
        suffix = UPath(data).suffix
    else:
        is_pathlike = False
        suffix = None

    if (is_pathlike and suffix in {".parquet", ".csv", ".ipc"}) or data_is_dataframe(
        data
    ):
        logger.warning("data is a DataFrame, please use .from_dataframe()")
        otype = "DataFrame"
        return otype
    if data_is_scversedatastructure(data, "AnnData", cloud_warning):
        if not is_pathlike:
            logger.warning("data is an AnnData, please use .from_anndata()")
        otype = "AnnData"
    elif data_is_scversedatastructure(data, "MuData", cloud_warning):
        if not is_pathlike:
            logger.warning("data is a MuData, please use .from_mudata()")
        otype = "MuData"
    elif data_is_scversedatastructure(data, "SpatialData", cloud_warning):
        if not is_pathlike:
            logger.warning("data is a SpatialData, please use .from_spatialdata()")
        otype = "SpatialData"
    elif not is_pathlike:
        raise TypeError("data has to be a string, Path, UPath")
    return otype


def validate_feature(feature: Feature, records: list[SQLRecord]) -> None:
    """Validate feature record, adjust feature.dtype based on labels records."""
    if not isinstance(feature, Feature):
        raise TypeError("feature has to be of type Feature")
    if feature._state.adding:
        registries = {record.__class__.__get_name_with_module__() for record in records}
        registries_str = "|".join(registries)
        msg = f"ln.Feature(name='{feature.name}', type='cat[{registries_str}]').save()"
        raise ValidationError(f"Feature not validated. If it looks correct: {msg}")


def get_labels(
    self,
    feature: Feature,
    mute: bool = False,
    flat_names: bool = False,
) -> QuerySet | dict[str, QuerySet] | list:
    """{}"""  # noqa: D415
    from .record import Record

    if not isinstance(feature, Feature):
        raise TypeError("feature has to be of type Feature")
    dtype_str = feature._dtype_str
    if dtype_str is None or not dtype_str.startswith("cat["):
        raise ValueError("feature does not have linked labels")
    registries_to_check = dtype_str.replace("cat[", "").rstrip("]").split("|")
    if len(registries_to_check) > 1 and not mute:
        logger.warning("labels come from multiple registries!")
    # return an empty query set if self.id is still None
    if self.id is None:
        return QuerySet(self.__class__)
    qs_by_registry = {}
    for registry in registries_to_check:
        # currently need to distinguish between ULabel and non-ULabel, because
        # we only have the feature information for Label
        if registry in {"ULabel", "Record"}:
            links_to_labels = get_label_links(self, registry, feature)
            label_ids = [
                (link.ulabel_id if registry == "ULabel" else link.record_id)
                for link in links_to_labels
            ]
            model = ULabel if registry == "ULabel" else Record
            qs_by_registry[registry] = model.objects.using(self._state.db).filter(
                id__in=label_ids
            )
        elif registry in self.features._accessor_by_registry:
            qs_by_registry[registry] = getattr(
                self, self.features._accessor_by_registry[registry]
            ).all()
    if flat_names:
        # returns a flat list of names
        from .sqlrecord import get_name_field

        values = []
        for v in qs_by_registry.values():
            values += v.to_list(get_name_field(v))
        return values
    if len(registries_to_check) == 1 and registry in qs_by_registry:
        return qs_by_registry[registry]
    else:
        return qs_by_registry


def add_labels(
    self,
    records: SQLRecord | list[SQLRecord] | QuerySet | Iterable,
    feature: Feature | None = None,
    *,
    field: StrField | None = None,
    from_curator: bool = False,
) -> None:
    """{}"""  # noqa: D415
    if self._state.adding:
        raise ValueError("Please save the artifact/collection before adding a label!")

    if isinstance(records, (QuerySet, QuerySet.__base__)):  # need to have both
        records = records.to_list()
    if isinstance(records, (str, SQLRecord)):
        records = [records]
    if not isinstance(records, list):  # avoids warning for pd Series
        records = list(records)
    # create records from values
    if len(records) == 0:
        return None
    if isinstance(records[0], str):  # type: ignore
        records_validated = []
        # feature is needed if we want to create records from values
        if feature is None:
            raise ValueError(
                "Please pass a feature, e.g., via: label = ln.ULabel(name='my_label',"
                " feature=ln.Feature(name='my_feature'))"
            )
        dtype_str = feature._dtype_str
        if dtype_str.startswith("cat["):
            orm_dict = dict_module_name_to_model_name(Artifact)
            for reg in dtype_str.replace("cat[", "").rstrip("]").split("|"):
                registry = orm_dict.get(reg)
                records_validated += registry.from_values(records, field=field)

        # feature doesn't have registries and therefore can't create records from values
        # ask users to pass records
        if len(records_validated) == 0:
            raise ValueError(
                "Please pass a record (a `SQLRecord` object), not a string, e.g., via:"
                " label"
                f" = ln.Record(name='{records[0]}')"  # type: ignore
            )
        records = records_validated

    for record in records:
        if record._state.adding:
            raise ValidationError(
                f"{record} not validated. If it looks correct: record.save()"
            )

    if feature is None:
        d = dict_related_model_to_related_name(self.__class__)
        # strategy: group records by registry to reduce number of transactions
        records_by_related_name: dict = {}
        for record in records:
            related_name = d.get(record.__class__.__get_name_with_module__())
            if related_name is None:
                raise ValueError(f"Can't add labels to {record.__class__} record!")
            if related_name not in records_by_related_name:
                records_by_related_name[related_name] = []
            records_by_related_name[related_name].append(record)
        for related_name, records in records_by_related_name.items():
            getattr(self, related_name).add(*records)
    else:
        validate_feature(feature, records)  # type:ignore
        records_by_registry = defaultdict(list)
        schemas = self.schemas.filter(itype="Feature")
        internal_features = set()  # type: ignore
        if len(schemas) > 0:
            for schema in schemas:
                internal_features = internal_features.union(
                    set(schema.members.values_list("name", flat=True))
                )  # type: ignore
        for record in records:
            records_by_registry[record.__class__.__get_name_with_module__()].append(
                record
            )
        for registry_name, records in records_by_registry.items():
            if not from_curator and feature.name in internal_features:
                raise ValidationError(
                    "Cannot manually annotate a feature measured *within* the dataset. Please use a Curator."
                )
            dtype_str = feature._dtype_str
            if registry_name not in dtype_str:
                if not dtype_str.startswith("cat"):
                    raise ValidationError(
                        f"Feature {feature.name} needs a categorical dtype for label annotation, currently has dtype='{dtype_str}'"
                    )
                if registry_name not in dtype_str:
                    new_dtype = dtype_str.rstrip("]") + f"|{registry_name}]"
                    raise ValidationError(
                        f"Label type {registry_name} is not valid for Feature(name='{feature.name}', dtype='{dtype_str}'), consider a feature with dtype='{new_dtype}'"
                    )
            if registry_name not in self.features._accessor_by_registry:
                logger.warning(f"skipping {registry_name}")
                continue
            if len(records) == 0:
                continue
            features_labels = {
                registry_name: [(feature, label_record) for label_record in records]
            }
            self.features._add_label_feature_links(
                features_labels,
            )


def delete_permanently(artifact: Artifact, storage: bool | None, using: str):
    # need to grab file path before deletion
    try:
        path, _ = _s().filepath_from_artifact(artifact, using)
    except OSError:
        # we can still delete the record
        logger.warning("Could not get path")
        storage = False
    # only delete in storage if DB delete is successful
    # DB delete might error because of a foreign key constraint violated etc.
    # With PostgreSQL RLS, DELETE can also return normally while deleting 0 rows.
    db_deleted = True
    if artifact._overwrite_versions and artifact.is_latest:
        logger.important(
            "deleting all versions of this artifact because they all share the same store"
        )
        # artifact.versions pulls only versions that are not in trash
        # this query set below contains all versions including those that are in trash
        versions = Artifact.objects.using(artifact._state.db).filter(
            uid__startswith=artifact.stem_uid
        )
        saw_version = False
        for version in versions:
            saw_version = True
            if not _delete_skip_storage(version):
                db_deleted = False
        if not saw_version:
            # Empty queryset with pk still set is suspicious: the rows may
            # still exist but be hidden (permissions changed after load).
            # Only treat as already-deleted when pk was cleared by a prior
            # successful delete (retry after storage deletion failed).
            db_deleted = artifact.pk is None
        elif db_deleted:
            # Queryset instances are not `artifact`; clear pk so a later retry
            # can tell metadata is already gone.
            artifact.pk = None
    else:
        # After a successful DB delete Django clears pk. If storage then
        # failed, retry sees pk is None and can still clean up storage.
        # After a denied (0-row) delete we restore pk, so this does not
        # treat RLS no-ops as success.
        db_deleted = artifact.pk is None or _delete_skip_storage(artifact)
    if not db_deleted:
        logger.warning(
            "did not delete artifact from the database; skipping storage deletion"
        )
        return
    # by default do not delete storage if deleting only a previous version
    # and the underlying store is mutable
    if artifact._overwrite_versions and not artifact.is_latest:
        delete_in_storage = False
        if storage:
            logger.warning(
                "storage argument is ignored; can't delete store of a previous version if _single_path_across_versions is True"
            )
    elif artifact.key is None or (
        artifact._key_is_virtual and artifact._real_key is None
    ):
        # do not ask for confirmation also if storage is None
        delete_in_storage = storage is None or storage
    else:
        # for artifacts with non-virtual semantic storage keys (key is not None)
        # ask for extra-confirmation if storage is None
        # the wording here is critical to avoid accidental deletions
        if storage is None:
            response = input(
                f"Artifact record deleted. Do you ALSO want to delete the data in storage at {path}? (y/n) You can't undo"
                " this action."
            )
            delete_in_storage = response == "y"
        else:
            delete_in_storage = storage
    if not delete_in_storage:
        logger.important(f"a file/folder remains here: {path}")
    # we don't yet have logic to bring back the deleted metadata record
    # in case storage deletion fails - this is important for ACID down the road
    if delete_in_storage:
        delete_msg = _s().delete_storage(path, raise_file_not_found_error=False)
        if delete_msg != "did-not-delete":
            logger.success(f"deleted {colors.yellow(f'{path}')}")


class LazyArtifact:
    """Lazy artifact for streaming to auto-generated internal paths.

    This is needed when it is desirable to stream to a `lamindb` auto-generated internal path
    and register the path as an artifact (see :class:`~lamindb.Artifact`).

    Reading `.path` reserves the artifact. `.save()` publishes that same row.

    Args:
        suffix: The suffix for the auto-generated internal path
        overwrite_versions: Whether to overwrite versions.
        **kwargs: Keyword arguments for the artifact to be created.

    Examples:

        Create a lazy artifact, write to the path and save to get a real artifact::

            lazy = ln.Artifact.from_lazy(suffix=".zarr", overwrite_versions=True, key="mydata.zarr")
            zarr.open(lazy.path, mode="w")["test"] = np.array(["test"]) # stream to the path
            artifact = lazy.save()
    """

    def __init__(self, suffix: str, overwrite_versions: bool, **kwargs):
        self.kwargs = kwargs
        self.kwargs["overwrite_versions"] = overwrite_versions
        self.suffix = suffix
        self._artifact: Artifact | None = None

        if (key := kwargs.get("key")) is not None and (
            key_raw_suffix := CanonicalSuffix.extract_from_path(PurePosixPath(key))[1]
        ) != suffix:
            raise ValueError(
                f"The suffix argument {suffix} and the suffix of key {key_raw_suffix} should be the same."
            )

    def _reserved(self) -> Artifact:
        # The uid and storage path come from the pending row, before any write.
        if self._artifact is None:
            self._artifact = Artifact._reserve_streaming(self.suffix, **self.kwargs)
        return self._artifact

    @property
    def path(self) -> UPath:
        return self._reserved().path

    def save(self, **kwargs) -> Artifact:
        artifact = self._reserved()
        try:
            size, hash_value, hash_type, n_files, _ = get_stat_or_artifact(
                artifact.path,
                artifact.storage,
                check_hash=False,
            )
        except Exception:
            artifact._abort_upload()
            raise
        artifact.size = size
        artifact.hash = hash_value
        artifact._hash_type = hash_type
        artifact.n_files = n_files
        artifact._finish_artifact_storage(**kwargs)
        return artifact

    def __repr__(self) -> str:  # pragma: no cover
        show_kwargs = {k: v for k, v in self.kwargs.items() if v is not None}
        return (
            f"LazyArtifact object with\n path: {self.path}\n arguments: {show_kwargs}"
        )


T = TypeVar("T", bound=BaseSQLRecord)


def _sqlrecord_or_id(
    model: type[T],
    sqlrecord: T | None,
    sqlrecord_id: int | None,
    check_type: bool = True,
) -> T | None:
    if sqlrecord is not None and sqlrecord_id is not None:
        raise ValueError(
            f"Do not pass both {model.__name__} and its id at the same time."
        )

    if sqlrecord is None and sqlrecord_id is None:
        return None
    elif sqlrecord is not None:
        if check_type and not isinstance(sqlrecord, model):
            raise TypeError(
                f"Expected {model.__name__}, got {type(sqlrecord).__name__}."
            )
        return sqlrecord
    elif sqlrecord_id is not None:
        return model.objects.get(id=sqlrecord_id)


def _automanaged_folder_parent(path_str: str) -> str | None:
    """If `path_str` is nested under `.lamindb/<child>/...`, return that child path.

    Example: `s3://bucket/.lamindb/{uid}/nested/file.txt` → `s3://bucket/.lamindb/{uid}`.
    """
    prefix = _s().AUTO_KEY_PREFIX
    idx = path_str.find(prefix)
    if idx == -1:
        return None
    len_prefix = len(prefix)
    rest = path_str[idx + len_prefix :]
    slash = rest.find("/")
    if slash == -1:
        return None
    return path_str[: idx + len_prefix + slash]


class _ArtifactGetByPath(Protocol):
    def get(self, *, path: str) -> Artifact: ...


def _get_artifact_by_automanaged_path(
    registry_or_queryset: _ArtifactGetByPath, path_str: str
) -> Artifact:
    """Look up an artifact by an automanaged `.lamindb/` path.

    `registry_or_queryset` is `Artifact` or `Artifact.connect(slug)`. If the exact path
    is missing, retries with the `.lamindb/<child>` folder parent (a file inside a folder artifact).
    """
    try:
        return registry_or_queryset.get(path=path_str)
    except Artifact.DoesNotExist:
        folder_path = _automanaged_folder_parent(path_str)
        if folder_path is None:
            raise
        return registry_or_queryset.get(path=folder_path)


_SCANNABLE_SUFFIXES = (".parquet", ".csv", ".tsv")
_POLARS_REMOTE_PROTOCOLS = ("s3://", "gs://", "gcs://", "az://", "abfs://", "https://")


def _can_scan_lazily(data: Any, schema: Any) -> bool:
    """Whether a dataframe file can be validated with Polars without loading it."""
    if not isinstance(data, (str, PurePath)) and not hasattr(data, "protocol"):
        return False
    path_str = str(data)
    if "://" in path_str and not path_str.startswith(_POLARS_REMOTE_PROTOCOLS):
        return False
    if not path_str.endswith(_SCANNABLE_SUFFIXES):
        return False
    if not is_package_installed("polars"):
        return False
    # Flexible schemas resolve features outside schema.members, so keep the pandas curator.
    if not isinstance(schema, Schema) or schema.index is not None or schema.flexible:
        return False
    if path_str.endswith(".tsv") and _schema_coerces(schema):
        # coerced values can only be written back as csv or parquet
        return False
    return not any(slot.startswith("attrs") for slot in schema.slots)


def _schema_coerces(schema: Any) -> bool:
    return bool(schema.coerce or any(f.coerce for f in schema.members))


def _scan_dataframe_file(data: UPath) -> PolarsLazyFrame | None:
    """Lazily scan a local or remote dataframe file, `None` if Polars can't access it."""
    from ..core.storage._polars_lazy_df import _open_polars_lazy_df

    try:
        with _open_polars_lazy_df(data, use_fsspec=False) as lazy:
            # probe readability; use_fsspec is false, so this scans a path string and closes nothing
            lazy.collect_schema()
        return lazy
    except Exception as e:
        logger.warning(f"could not lazily scan {data} with Polars: {e}")
        return None


def _require_key_run_or_description(key, description, run) -> None:
    """An artifact needs a key, a run, or a description."""
    if key is None and description is None and run is None:
        raise ValueError("Pass one of key, run or description as a parameter")


class Artifact(SQLRecord, IsVersioned, TracksRun, TracksUpdates):
    """Files and folders.

    Some artifacts are table- or array-like, e.g., when stored as `.parquet`, `.h5ad`, `.zarr`, or `.tiledb`.

    Args:
        path: `AnyPathStr` A path to a local or remote folder or file from which to create the artifact.
        key: `str | None = None` A key within the storage location, e.g., `"myfolder/myfile.fcs"`. Artifacts with the same key form a version family.
        description: `str | None = None` A description.
        kind: `Literal["dataset", "model"] | str | None = None` Distinguish models from datasets from other files & folders.
        features: `dict | None = None` External features to annotate via :class:`~lamindb.models.FeatureManager.set_values`.
        extra_data: `dict | None = None` Extra data in JSON format, not validated as features.
        schema: `Schema | None = None` A schema to validate features.
        revises: `Artifact | None = None` Previous version of the artifact. An alternative to passing `key` when creating a new version.
        run: `Run | bool | None = None` The run that creates the artifact. If `False`, suppress tracking the run.
            If `None`, infer the run from the global run context.
        storage: `Storage | None = None` The storage location for the artifact. If `None`, uses a storage location of the `space` if `space` is passed; otherwise uses the default storage location (:attr:`~lamindb.core.Settings.storage`).
        skip_hash_lookup: `bool | None = None` Controls hash-based deduplication.
            If `None`, de-duplicates new artifacts but skips deduplication for paths already in registered storage.
            If `True`, never deduplicates. If `False`, always deduplicates. Empty files are never deduplicated.
        key_is_virtual: `bool = True` Whether to use a virtual storage key.
            If `True`, the real storage path is auto-generated from the artifact `uid` in `.lamindb/`.
            If `False`, `key` is treated as part of the real storage path.
        branch: `Branch | None = None` A branch. If `None`, uses the current branch.
        space: `Space | None = None` A space. If `None`, uses the current space or, if `storage` is passed, the passed `storage.space`.

    See Also:
        :class:`~lamindb.Storage`
            Storage locations for artifacts.
        :class:`~lamindb.Collection`
            Collections of artifacts.
        :meth:`~lamindb.Artifact.from_dir`
            Bulk-create artifacts for each file in a directory.
        :meth:`~lamindb.Artifact.from_dataframe`
            Create an artifact from a `DataFrame`.
        :meth:`~lamindb.Artifact.from_lance`
            Create an artifact from a `.lance` directory.
        :attr:`~lamindb.Artifact.via`
            Format-specific accessors. `.lance` reads a `.lance` artifact and
            saves a new version after adding rows or columns.
        :meth:`~lamindb.Artifact.from_anndata`
            Create an artifact from an `AnnData`.
        :meth:`~lamindb.Artifact.from_spatialdata`
            Create an artifact from a `SpatialData`.
        :meth:`~lamindb.Artifact.from_mudata`
            Create an artifact from a `MuData`.
        :meth:`~lamindb.Artifact.from_tiledbsoma`
            Create an artifact from a `tiledbsoma` store.
        :meth:`~lamindb.Artifact.from_lazy`
            Create a lazy artifact for streaming to auto-generated internal paths.

    Examples
    --------

    Create an artifact **from a local file or folder**::

        artifact = ln.Artifact("./my_file.parquet", key="examples/my_file.parquet").save()
        artifact = ln.Artifact("./my_folder", key="project1/my_folder").save()

    Calling `.save()` copies or uploads the file to the default storage location of your lamindb instance.
    If you create an artifact **from a remote file or folder**, lamindb registers the S3 `key` and avoids copying the data::

        artifact = ln.Artifact("s3://my_bucket/my_folder/my_file.csv").save()  # can omit key/description because file is remote

    If you then want to query & access the artifact later on, this is how you do it::

        artifact = ln.Artifact.get(key="examples/my_file.parquet")
        cached_path = artifact.cache()  # sync to local cache & get local path

    If the storage format supports it, you can load the artifact directly into memory or query it through a streaming interface, e.g., for parquet files::

        df = artifact.load()               # load parquet file as DataFrame
        pyarrow_dataset = artifact.open()  # open a streaming file-like object

    To bulk-create artifacts for every file in a directory and **group them in a folder**, use :meth:`~lamindb.Artifact.from_dir`::

        artifacts = ln.Artifact.from_dir("project_alpha/run_001").save()  # create one artifact per file in the directory
        artifacts = ln.Artifact.filter(key__startswith="project_alpha/run_001/")  # query ingested artifacts via the folder prefix

    To create a **versioned immutable collection** of artifacts for a data release, use :class:`~lamindb.Collection`::

        collection = ln.Collection(artifacts, key="project_alpha/run_001").save()

    .. dropdown:: Virtual folders (key prefixes) vs. :class:`~lamindb.Collection` objects

        - prefix query on `key`: If a colleague adds a new file to that prefix tomorrow, your `filter(key__startswith=...)` result will change.
        - collection: A collection object provides a `uid` for every version and its content won't change.

    If you want to **validate & annotate** a dataframe or an array by parsing its data and mapping it onto
    the feature & label registries, pass `schema` to one of the `.from_dataframe()`, `.from_anndata()`, ... constructors::

        artifact = ln.Artifact.from_dataframe(
            "./my_file.parquet",
            key="my_dataset.parquet",
            schema="valid_features"
        ).save()

    To annotate any artifact by **external features** (not parsed from the dataset and therefore external to it)::

        artifact = ln.Artifact("./my_file.png", features={"cell_type_by_model": "T cell"}).save()

    You can make a **new version** of an artifact by passing an existing `key`::

        artifact_v2 = ln.Artifact("./my_file.parquet", key="examples/my_file.parquet").save()
        artifact_v2.versions.to_dataframe()  # see all versions

    You can write artifacts to **non-default storage locations** by passing the `storage` argument::

        storage = ln.Storage.get(root="s3://my_bucket")  # get storage location, or create via ln.Storage(root="s3://my_bucket").save()
        ln.Artifact("./my_file.parquet", key="examples/my_file.parquet", storage=storage).save()  # upload to s3://my_bucket

    To annotate an artifact with entities::

        # with a project
        project_a = ln.Project(name="Project A").save()
        artifact.projects.add(project_a)
        # with a universal label
        raw_data = ln.ULabel(name="raw_data").save()
        artifact.ulabels.add(raw_data)
        # requires bionty to be installed and mounted on the database
        alzheimers_disease = bt.Disease.from_source(name="Alzheimer's disease").save()
        artifact.diseases.add(alzheimers_disease)

    Notes
    -----

    .. _storage-formats-note:

    .. dropdown:: Storage formats & object types

        The `Artifact` registry tracks the storage format via :attr:`suffix` and an abstract object type via :attr:`otype`.

        ================  ==============================================  ================  ====================================================================
        description       :attr:`suffix`                                  :attr:`otype`     Python type examples
        ================  ==============================================  ================  ====================================================================
        table             `.csv`, `.tsv`, `.parquet`, `.ipc`, `.lance`    `"DataFrame"`     `pandas.DataFrame`, `polars.DataFrame`, `pyarrow.Table`
        lance table       `.lance`                                        ---               `lancedb.table.LanceTable`
        annotated matrix  `.h5ad`, `.zarr`, `.h5mu`                       `"AnnData"`       `anndata.AnnData`
        stacked matrix    `.zarr`                                         `"MuData"`        `mudata.MuData`
                          `.tiledbsoma`                                   `"tiledbsoma"`    `tiledbsoma.Experiment`
        spatial data      `.zarr`                                         `"SpatialData"`   `spatialdata.SpatialData`
        generic arrays    `.h5`, `.zarr`, `.tiledb`                       ---               `h5py.Dataset`, `zarr.Array`, `tiledb.Array`
        unstructured      `.fastq`, `.pdf`, `.vcf`, `.html`               ---               ---
        ================  ==============================================  ================  ====================================================================

        You can map storage formats onto **R types**, e.g., an `AnnData` might be accessed via `anndataR`.

        Because `otype` accepts any `str`, you can define custom object types that enable queries & logic
        that you need, e.g., `"SingleCellExperiment"` or `"MyCustomZarrDataStructure"`.

        LaminDB makes some default choices (e.g., serialize a `DataFrame` as a `.parquet` file).

    .. dropdown:: Will artifacts get duplicated?

        If an artifact with the exact same hash already exists, `Artifact()` returns the existing artifact.
        Exception: paths that already live in a registered storage location and empty files skip hash deduplication by default.

        In concurrent workloads where the same artifact is created repeatedly at the exact same time, `.save()`
        detects the duplication and will return the existing artifact.

    .. dropdown:: I cannot come up with a good file name, can I avoid mapping artifacts into a hierarchy?

        Sometimes you want to **avoid mapping the artifact into a path hierarchy**. You can do so by omitting the `key` argument and only passing `description`.
        However, note that a shared `description` does not trigger mapping artifacts into the same version family.

            artifact = ln.Artifact("./my_folder", description="My folder").save()
            artifact_v2 = ln.Artifact("./my_folder", revises=old_artifact).save()  # need to version based on `revises`, a shared description does not trigger a new version

    .. dropdown:: Why does the constructor look the way it looks?

        It's inspired by APIs building on AWS S3.

        Both boto3 and quilt select a bucket (a storage location in LaminDB) and define a target path through a `key` argument.

        In `boto3 <https://boto3.amazonaws.com/v1/documentation/api/latest/reference/services/s3/bucket/upload_file.html>`__::

            # signature: S3.Bucket.upload_file(filepath, key)
            import boto3
            s3 = boto3.resource('s3')
            bucket = s3.Bucket('mybucket')
            bucket.upload_file('/tmp/hello.txt', 'hello.txt')

        In `quilt3 <https://docs.quiltdata.com/api-reference/bucket>`__::

            # signature: quilt3.Bucket.put_file(key, filepath)
            import quilt3
            bucket = quilt3.Bucket('mybucket')
            bucket.put_file('hello.txt', '/tmp/hello.txt')

    """

    class Meta(SQLRecord.Meta, IsVersioned.Meta, TracksRun.Meta, TracksUpdates.Meta):
        abstract = False
        app_label = "lamindb"
        constraints = [
            # a simple hard unique constraint on `hash` clashes with the fact
            # that pipelines sometimes aim to ingest the exact same file in different
            # folders
            # the conditional composite constraint allows duplicating files in different parts of the
            # file hierarchy, but errors if the same file is to be registered with the same key
            # In SQL, NULL values are treated specially in unique constraints.
            # Multiple NULL values are not considered equal to each other for uniqueness purposes.
            # For non-NULL keys
            models.UniqueConstraint(
                fields=["storage", "key", "hash"],
                condition=models.Q(key__isnull=False),
                name="unique_artifact_storage_key_hash_not_null",
            ),
            # For NULL keys (only storage + hash need to be unique)
            models.UniqueConstraint(
                fields=["storage", "hash"],
                condition=models.Q(key__isnull=True),
                name="unique_artifact_storage_hash_null_key",
            ),
        ]

    _TRACK_FIELDS = ("space_id", "storage_id", "is_latest", "suffix", "key")

    _len_full_uid: int = 20
    _len_stem_uid: int = 16
    _name_field: str = "key"

    # State of the upload that this object reserved, see `_reserve()`.
    _upload_token: str | None = None
    # Token, hash and suffix of the row that the reservation replaced.
    _content_before_upload: tuple[str | None, str | None, str | None] | None = None
    # A rollback of the caller's transaction undoes the reservation.
    _is_reserved_in_transaction: bool = False
    # Column values of the published row that the pending row replaced.
    _published_values: dict[str, Any] | None = None
    # This upload found nothing at the storage path, so it may delete what is there.
    _owns_storage: bool = False
    # The storage path may not hold its published content, so the row stays pending.
    _storage_changed: bool = False

    @property
    def features(self) -> FeatureManager:
        """Feature manager.

        Define a few features::

            species_name = ln.Feature(name="species_name", dtype=str).save()
            scientist_names = ln.Feature(name="scientist_names", dtype=str).save()
            temperature = ln.Feature(name="temperature_in_celsius", dtype=float).save()
            experiment = ln.Feature(name="experiment", dtype=str).save()

        Annotate with features via :meth:`~lamindb.models.FeatureManager.set_values`:

        .. code-block:: python

            artifact.features.set_values({
                species_name: "human",
                scientist_names: ["Barbara McClintock", "Edgar Anderson"],
                temperature: 27.6,
                experiment: "Experiment 1"
            })

        Replace selected values while preserving the others via :meth:`~lamindb.models.FeatureManager.update_values`:

        .. code-block:: python

            artifact.features.update_values({temperature: 28.0})

        Query artifacts by features:

        .. code-block:: python

            ln.Artifact.filter(scientist_names == "Barbara McClintock")

        Get all feature annotations as a dictionary::

            artifact.features.get_values()
            #> {
            #>    "species_name": "human",
            #>    "scientist_names": ["Barbara McClintock", "Edgar Anderson"],
            #>    "temperature_in_celsius": 27.6,
            #>    "experiment": "Experiment 1"
            #> }

        Get a value for a single feature, returning categoricals as Python objects::

            organism = artifact.features["species_name"]  # returns an Organism object, not "human"
            temperature = artifact.features["temperature_in_celsius"]  # returns a temperature value, a float

        .. dropdown:: Dataset features vs. external features

            Features may or may not be stored in the dataset, i.e., the artifact content in storage.
            If you pass a schema to :meth:`~lamindb.Artifact.from_dataframe` you validate the columns of the
            `DataFrame` and annotate it with values parsed from these columns.
            `artifact.features.set_values()`, by contrast, does **not** validate the content of the artifact
            but annotates it with external features.

        """
        from ._feature_manager import FeatureManager

        return FeatureManager(self)

    @property
    @deprecated("relation accessors such as .ulabels and .records, or .features")
    def labels(self) -> LabelManager:
        """Label manager.

        .. deprecated::
           Use relation accessors such as `.ulabels` and `.records`, or `.features`.

        A way to access all label annotations of an artifact, irrespective of their type.
        """
        from ._label_manager import LabelManager

        return LabelManager(self)

    @property
    def via(self) -> ViaAccessor:
        """Access this artifact through a format-specific library.

        Libraries that only some artifacts support live here.
        :attr:`~lamindb.core.storage.ViaAccessor.lance` is the LanceDB table for
        a `.lance` artifact. Other accessors, for libraries such as Icechunk,
        will live here too.

        Examples:

            Open the pinned Lance version::

                table = artifact.via.lance.open()

            Append rows::

                revised = artifact.via.lance.add(new_rows)

            Add a column::

                revised = artifact.via.lance.add_columns({"score": "n_genes * 2"})
        """
        return ViaAccessor(self)

    # Never released. Pre-release callers only; remove soon.
    @property
    @deprecated("via.lance")
    def lance(self) -> LanceAccessor:
        """LanceDB table for this `.lance` artifact.

        .. deprecated::
           Use `.via.lance`.
        """
        return self.via.lance

    id: int = models.AutoField(primary_key=True)
    """Internal id, valid only in one DB instance."""
    uid: str = CharField(
        editable=False, unique=True, db_index=True, max_length=_len_full_uid
    )
    """A universal random id."""
    # the max length of 1024 equals the max length of a S3 key
    key: str | None = CharField(db_index=True, null=True, max_length=1024)
    """A (virtual) relative file path within the artifact's storage location.

    Setting a `key` is useful to automatically group artifacts into a version family.

    LaminDB defaults to a virtual file path to make renaming of data in object storage easy.

    If you register existing files in a storage location, the `key` equals the
    actual filepath on the underyling filesytem or object store.
    """
    _real_key: str | None = CharField(db_index=True, null=True, max_length=1024)
    """An optional real storage key."""
    # db_index on description because sometimes we query for equality in the case of artifacts
    description: str | None = TextField(null=True, db_index=True)
    """A description."""
    storage: Storage = ForeignKey(
        Storage, PROTECT, related_name="artifacts", editable=False
    )
    """Storage location, e.g. an S3 or GCP bucket or a local directory ← :attr:`~lamindb.Storage.artifacts`."""
    suffix: CanonicalSuffix | str = CharField(
        max_length=30, db_index=True, editable=False
    )
    """:class:`~lamindb.base.types.CanonicalSuffix` or user-defined strings.

    A canonical suffix such as `".csv"`, `".parquet"`, `".lance"`, or `".zarr"` indicates the storage format of an artifact.

    Unknown formats map to the empty string: `""`.
    Known formats are based on MIME types and can be extended via :class:`~lamindb.base.types.CanonicalSuffix`.
    """
    kind: ArtifactKind | str | None = CharField(
        max_length=20,
        db_index=True,
        null=True,
    )
    """:class:`~lamindb.base.types.ArtifactKind` or user-defined strings (default `None`)."""
    otype: (
        Literal["DataFrame", "AnnData", "MuData", "SpatialData", "tiledbsoma"]
        | str
        | None
    ) = CharField(max_length=64, db_index=True, null=True, editable=False)
    """The object type represented as a string.

    The field is automatically set when using the `from_dataframe()`, `from_anndata()`, ... constructors.
    Unstructured artifacts have `otype=None`.

    The field also accepts custom `str` values to allow for building logic around them in third-party packages.

    See section :ref:`storage formats & object types <storage-formats-note>` for more background.
    """
    size: int | None = BigIntegerField(
        null=True, db_index=True, default=None, editable=False
    )
    """The size in bytes.

    Examples: 1KB is 1e3 bytes, 1MB is 1e6, 1GB is 1e9, 1TB is 1e12 etc.
    """
    hash: str | None = CharField(
        max_length=HASH_LENGTH, db_index=True, null=True, editable=False
    )
    """The hash or pseudo-hash of the artifact content in storage.

    Useful to ascertain integrity and avoid duplication.

    Different versions of the artifact have different hashes.
    """
    n_files: int | None = BigIntegerField(
        null=True, db_index=True, default=None, editable=False
    )
    """The number of files for folder-like artifacts.

    Is `None` for file-like artifacts.

    Note that some arrays are also stored as folders, e.g., `.zarr` or `.tiledbsoma`.
    """
    n_observations: int | None = BigIntegerField(
        null=True, db_index=True, default=None, editable=False
    )
    """The number of observations in this artifact.

    Typically, this denotes the first array dimension.
    """
    _hash_type: str | None = CharField(
        max_length=30, db_index=True, null=True, editable=False
    )
    """Type of hash."""
    run: Run | None = ForeignKey(
        Run,
        PROTECT,
        related_name="output_artifacts",
        null=True,
        default=None,
        editable=False,
    )
    """The run that created the artifact ← :attr:`~lamindb.Run.output_artifacts`."""
    input_of_runs: RelatedManager[Run] = models.ManyToManyField(
        Run, related_name="input_artifacts"
    )
    """The runs that use this artifact as an input ← :attr:`~lamindb.Run.input_artifacts`."""
    recreating_runs: RelatedManager[Run] = models.ManyToManyField(
        "Run",
        related_name="recreated_artifacts",
    )
    """The runs that re-created the artifact after its initial creation ← :attr:`~lamindb.Run.recreated_artifacts`."""
    collections: RelatedManager[Collection]
    """The collections that this artifact is part of ← :attr:`~lamindb.Collection.artifacts`."""
    schema: Schema | None = ForeignKey(
        Schema,
        PROTECT,
        null=True,
        default=None,
        related_name="validated_artifacts",
    )
    """The validating schema of this artifact ← :attr:`~lamindb.Schema.validated_artifacts`.

    The validating schema is helpful to query artifacts that were validated by the same schema.

    `Artifact()` sets it only after checking external metadata or a suffix constraint.
    Dataset content is validated by `from_dataframe()`, `from_anndata()`, and the
    other `from_*` constructors.
    """
    schemas: RelatedManager[Schema] = models.ManyToManyField(
        Schema, related_name="artifacts", through="ArtifactSchema"
    )
    """The inferred schemas of this artifact ← :attr:`~lamindb.Schema.artifacts`.

    The inferred schemas are helpful to answer the question: "Which features are present in the artifact?"

    The validating schema typically allows a range of valid actual dataset schemas.
    The inferred schemas link the actual schemas of the artifact, and are
    auto-generated by parsing the artifact content during validation.
    """
    extra_data: dict | None = models.JSONField(null=True)
    """Extra data in JSON format, not validated as features."""
    json_values: RelatedManager[JsonValue] = models.ManyToManyField(
        JsonValue, through="ArtifactJsonValue", related_name="artifacts"
    )
    """The feature-indexed JSON values annotating this artifact ← :attr:`~lamindb.JsonValue.artifacts`."""
    _key_is_virtual: bool = BooleanField()
    """Indicates whether `key` is virtual or part of an actual file path."""
    # be mindful that below, passing related_name="+" leads to errors
    _actions: RelatedManager[Artifact] = models.ManyToManyField(
        "self", symmetrical=False, related_name="_action_targets"
    )
    """The actions to attach for the UI."""
    created_by: User = ForeignKey(
        "lamindb.User",
        PROTECT,
        default=current_user_id,
        related_name="created_artifacts",
        editable=False,
    )
    """The creator of this artifact ← :attr:`~lamindb.User.created_artifacts`."""
    _overwrite_versions: bool = BooleanField(default=None)
    """See corresponding property `_single_path_across_versions`."""
    ulabels: RelatedManager[ULabel]
    """The ulabels annotating this artifact ← :attr:`~lamindb.ULabel.artifacts`."""
    users: RelatedManager[User]
    """The users annotating this artifact ← :attr:`~lamindb.User.artifacts`."""
    projects: RelatedManager[Project]
    """The projects annotating this artifact ← :attr:`~lamindb.Project.artifacts`."""
    references: RelatedManager[Reference]
    """The references annotating this artifact ← :attr:`~lamindb.Reference.artifacts`."""
    records: RelatedManager[Record]
    """The records annotating this artifact ← :attr:`~lamindb.Record.artifacts`."""
    runs: RelatedManager[Run]
    """The runs annotating this artifact ← :attr:`~lamindb.Run.artifacts`."""
    linked_by_runs: RelatedManager[Run]
    """The runs linking this artifact ← :attr:`~lamindb.Run.linked_by_artifacts`."""
    artifacts: RelatedManager[Artifact] = models.ManyToManyField(
        "Artifact",
        through="ArtifactArtifact",
        symmetrical=False,
        related_name="linked_by_artifacts",
    )
    """The annotating artifacts of this artifact ← :attr:`~lamindb.Artifact.linked_by_artifacts`."""
    linked_by_artifacts: RelatedManager[Artifact]
    """The artifacts annotated by this artifact ← :attr:`~lamindb.Artifact.artifacts`."""
    linked_in_records: RelatedManager[Record] = models.ManyToManyField(
        "Record", through="RecordArtifact", related_name="linked_artifacts"
    )
    """The records linking this artifact as a feature value ← :attr:`~lamindb.Record.linked_artifacts`."""
    ablocks: RelatedManager[ArtifactBlock]
    """Attached blocks ← :attr:`~lamindb.ArtifactBlock.artifact`."""

    @overload
    def __init__(
        self,
        path: AnyPathStr,
        *,
        key: str | None = None,
        description: str | None = None,
        kind: ArtifactKind | str | None = None,
        otype: str | None = None,
        features: dict[str, Any] | None = None,
        extra_data: dict | None = None,
        schema: Schema | None = None,
        revises: Artifact | None = None,
        overwrite_versions: bool | None = None,
        run: Run | False | None = None,
        storage: Storage | None = None,
        skip_hash_lookup: bool | None = None,
        key_is_virtual: bool = True,
        branch: Branch | None = None,
        space: Space | None = None,
    ): ...

    @overload
    def __init__(
        self,
        *db_args,
    ): ...

    def __init__(
        self,
        *args,
        **kwargs,
    ):
        # `_aux` abbreviations:
        # "so": storage ongoing. Absent when finished; while uploading, the
        # writer's 8-character token.
        # "lv": lance version pinned for this artifact version
        # check whether we are called with db args
        if len(args) == len(self._meta.concrete_fields):
            super().__init__(*args, **kwargs)
            return None
        # now proceed with the user-facing constructor
        if len(args) > 1:
            raise ValueError("Only one non-keyword arg allowed: path")
        path = kwargs.pop("path") if len(args) == 0 else args[0]
        kind: str = kwargs.pop("kind", None)
        _check_run = kwargs.pop("_check_run", False)
        key: str | None = kwargs.pop("key", None)
        using = kwargs.pop("using", None)
        description: str | None = kwargs.pop("description", None)
        revises: Artifact | None = _sqlrecord_or_id(
            Artifact, kwargs.pop("revises", None), kwargs.pop("revises_id", None)
        )
        refresh_revises_if_stale = revises is None
        if revises is not None and description is None:
            description = revises.description
        passed_overwrite_versions = "overwrite_versions" in kwargs
        overwrite_versions: bool | None = kwargs.pop("overwrite_versions", None)
        version_tag: str | None = kwargs.pop("version_tag", kwargs.pop("version", None))
        features: dict[str, Any] | None = kwargs.pop("features", None)
        extra_data: dict | None = kwargs.pop("extra_data", None)
        skip_hash_lookup: bool | None = kwargs.pop("skip_hash_lookup", None)
        to_disk_kwargs: dict[str, Any] | None = kwargs.pop("to_disk_kwargs", None)
        format = kwargs.pop("format", None)

        key_is_virtual = kwargs.pop("key_is_virtual", None)
        _key_is_virtual = kwargs.pop("_key_is_virtual", None)
        if key_is_virtual is not None:
            if _key_is_virtual is not None:
                raise ValueError("Do not pass both key_is_virtual and _key_is_virtual.")
            _key_is_virtual = key_is_virtual

        _is_internal_call = kwargs.pop("_is_internal_call", False)
        if passed_overwrite_versions and not _is_internal_call:
            warnings.warn(
                "`overwrite_versions` is deprecated and will be removed in a future release.",
                DeprecationWarning,
                stacklevel=2,
            )
        # precomputed size/hash/hash_type/n_files, e.g. via API
        stats: dict[str, Any] | None = kwargs.pop("_stats", None)
        skip_check_exists = kwargs.pop("skip_check_exists", False)
        recover_upload = kwargs.pop("recover_upload", False)

        if key is not None and _s().AUTO_KEY_PREFIX in key:
            raise ValueError(
                f"Do not pass key that contains a managed storage path in `{_s().AUTO_KEY_PREFIX}`"
            )

        if isinstance(path, (str, Path, UPath)) and _s().AUTO_KEY_PREFIX in (
            path_str := path if isinstance(path, str) else path.as_posix()
        ):
            if not _is_internal_call:
                # just check for 2 writable cloud protocols, maybe change in the future
                if path_str.startswith(("s3://", "gs://")):
                    from .sqlrecord import init_self_from_db

                    # might be in the current instance already
                    # doing it here first because if the artifact was transferred already,
                    # the query further will still search in the instance managing the storage of the artifact
                    try:
                        # exclude trash?
                        existing_artifact = _get_artifact_by_automanaged_path(
                            Artifact, path_str
                        )
                        logger.important(
                            f"initializing from existing artifact with uid={existing_artifact.uid}"
                        )
                        init_self_from_db(self, existing_artifact)
                        return None
                    except Artifact.DoesNotExist:
                        pass

                    storage_record = select_storage_or_parent(path_str)
                    if storage_record is None:
                        raise ValueError(
                            f"Registered storage location for path '{path_str}' not found."
                        )
                    slug = get_instance_slug_by_uid(storage_record["instance_uid"])
                    if slug is None:
                        raise ValueError(
                            f"Managing instance for storage location '{storage_record['root']}' not found."
                        )
                    try:
                        # exclude trash?
                        existing_artifact = _get_artifact_by_automanaged_path(
                            Artifact.connect(slug), path_str
                        )
                    except Artifact.DoesNotExist as e:
                        raise ValueError(
                            f"Artifact for path '{path_str}' not found."
                        ) from e

                    logger.important(
                        f"initializing from existing artifact with uid={existing_artifact.uid} on {slug}"
                    )
                    init_self_from_db(
                        self, existing_artifact, db=existing_artifact._state.db
                    )
                    return None
                else:
                    raise ValueError(
                        f"Do not pass path inside the `{_s().AUTO_KEY_PREFIX}` directory for non-s3/gs paths."
                    )
            # below is for internal calls that require defining the storage location
            # ahead of constructing the Artifact
            else:
                if _key_is_virtual is False:
                    raise ValueError(
                        "Do not pass key_is_virtual=False with _is_internal_call=True."
                    )
                is_automanaged_path = True
                user_provided_key = key
                key = None
        else:
            is_automanaged_path = False

        # External-only schemas are validated below, once we know whether an
        # existing artifact can supply the feature values. Content schemas are
        # rejected here so a file is never marked validated without its curator.
        schema: Schema | None = _sqlrecord_or_id(
            Schema, kwargs.pop("schema", None), kwargs.pop("schema_id", None)
        )
        if schema is not None and schema_requires_content_curator(schema):
            raise InvalidArgument(
                "Schema defines dataset content and cannot be validated by Artifact(). "
                "Use Artifact.from_dataframe(), Artifact.from_anndata(), "
                "Artifact.from_mudata(), Artifact.from_spatialdata(), or "
                "Artifact.from_tiledbsoma()."
            )
        # check_type is False because run can be False also, see get_run
        run: Run | None | bool = _sqlrecord_or_id(
            Run, kwargs.pop("run", None), kwargs.pop("run_id", None), check_type=False
        )
        from .sqlrecord import get_current_branch

        # resolve the creation branch once (defaulting to the current branch) so the
        # inferred `revises` lookup and the record's actual branch_id can't diverge
        # (is_latest is per-branch, so the demoted head must be on this exact branch).
        branch: Branch = (
            _sqlrecord_or_id(
                Branch, kwargs.pop("branch", None), kwargs.pop("branch_id", None)
            )
            or get_current_branch()
        )
        space: Space | None = _sqlrecord_or_id(
            Space, kwargs.pop("space", None), kwargs.pop("space_id", None)
        )
        storage: Storage | None = _sqlrecord_or_id(
            Storage, kwargs.pop("storage", None), kwargs.pop("storage_id", None)
        )
        storage_was_passed = False
        if storage is not None:
            storage_was_passed = True
        elif (
            setup_settings.instance.keep_artifacts_local
            and setup_settings.instance._local_storage is not None
        ):
            storage = setup_settings.instance.local_storage.record
        else:
            storage = setup_settings.instance.storage.record
        if space is None:
            if storage_was_passed:
                # If storage is explicitly provided and space is omitted, infer space
                # from storage to preserve caller intent.
                space = storage.space
            else:
                from lamindb import context as run_context

                if run_context.space is not None:
                    space = run_context.space
                elif setup_settings.space is not None:
                    space = setup_settings.space
        # space - storage consistency is also checked in .save() when the space is changed
        if space is not None and space.id != storage.space_id:
            if storage_was_passed:
                logger.warning(
                    "storage argument ignored as storage information from space takes precedence"
                )
            storage_locs_for_space = Storage.filter(
                space=space, instance_uid=setup_settings.instance.uid
            ).order_by("id")
            n_storage_locs_for_space = storage_locs_for_space.count()
            if n_storage_locs_for_space == 0:
                raise NoStorageLocationForSpace(
                    "No storage location found for space.\n"
                    "Either create one via ln.Storage(root='create-s3', space=space).save()\n"
                    "Or start managing access to an existing storage location via the space: storage_loc.space = space; storage.save()"
                )
            else:
                storage = storage_locs_for_space.first()
                if n_storage_locs_for_space > 1:
                    other_storage_locs = ",".join(
                        f"{s.root}" for s in storage_locs_for_space[1:]
                    )
                    logger.warning(
                        f"more than one storage location is managed by this instance for space {space},\n"
                        f"choosing root={storage.root}\n"
                    )
                    logger.important_hint(
                        f"to choose one of the other storage locations ({other_storage_locs}), pass `storage` to the Artifact constructor"
                    )
        otype = kwargs.pop("otype") if "otype" in kwargs else None
        if isinstance(path, str) and path.startswith("s3:///"):
            # issue in Groovy / nf-lamin producing malformed S3 paths
            # https://laminlabs.slack.com/archives/C08J590666Q/p1751315027830849?thread_ts=1751039961.479259&cid=C08J590666Q
            path = path.replace("s3:///", "s3://")
        otype = check_otype_artifact(
            data=path, otype=otype, cloud_warning=not _is_internal_call
        )
        if not len(kwargs) == 0:
            valid_keywords = ", ".join([val[0] for val in _get_record_kwargs(Artifact)])
            raise FieldValidationError(
                f"Only {valid_keywords} can be passed, you passed: {kwargs}"
            )
        # Flat feature schemas on typed or tabular artifacts describe dataset
        # content. Refuse them before hashing so a deduplicated record cannot
        # receive the schema without a curator.
        _reject_unvalidated_feature_schema(schema, otype, path)
        if revises is not None and key is not None and revises.key != key:
            logger.warning(f"renaming artifact from '{revises.key}' to {key}")

        if _check_run:
            from ..core._secret_redaction import _validate_run_artifact

            path = _validate_run_artifact(path)
            self._check_run = True
            if skip_hash_lookup is None:
                skip_hash_lookup = False
            stats = None  # compute statistics from the file being checked

        provisional_uid = create_uid(revises=revises, version_tag=version_tag)
        run = get_run(run)
        kwargs_or_artifact, privates = get_artifact_kwargs_from_data(
            data=path,
            key=key,
            run=run,
            format=format,
            provisional_uid=provisional_uid,
            version_tag=version_tag,
            storage=storage,
            using=using,
            skip_check_exists=skip_check_exists,
            single_path_across_versions=overwrite_versions,
            skip_hash_lookup=skip_hash_lookup,
            to_disk_kwargs=to_disk_kwargs,
            # Managed paths get their virtual key after we extract the UID.
            key_is_virtual=None if is_automanaged_path else _key_is_virtual,
            skip_key_revises_lookup=revises is not None,
            target_branch_id=branch.id,
            stats=stats,
            recover_upload=recover_upload,
            _run_artifact_space_id=(
                space.id
                if space is not None
                else self._meta.get_field("space").get_default()
            )
            if _check_run
            else None,
        )

        def set_private_attributes():
            if path is not None and "local_filepath" in privates:
                self._local_filepath = privates["local_filepath"]
                self._cloud_filepath = privates["cloud_filepath"]
                self._memory_rep = privates["memory_rep"]
                self._to_store = not privates["check_path_in_storage"]

                if (
                    self._to_store
                    and not privates["is_artifact_storage_managed_by_current_instance"]
                ):
                    raise ValueError(
                        "Cannot create an artifact in a storage location that is not managed by the current instance."
                    )

        # an object with the same hash already exists
        if isinstance(kwargs_or_artifact, Artifact):
            from .sqlrecord import init_self_from_db, update_attributes

            validated_features = _validated_external_features(
                schema, features, kwargs_or_artifact, otype=otype
            )
            init_self_from_db(self, kwargs_or_artifact)
            if kwargs_or_artifact._storage_ongoing:
                self._upload_token = kwargs_or_artifact._upload_token
            if _check_run:
                # Reusing a checked attachment must honor run=False: the shared
                # initializer can otherwise attach the current run implicitly.
                self.run_id = kwargs_or_artifact.run_id
            # update key from inferred value
            key = privates.pop("key")
            # adding "key" here is dangerous because key might be auto-populated
            attr_to_update = {"description": description, "extra_data": extra_data}
            if schema is not None:
                attr_to_update["schema"] = schema
            if kwargs_or_artifact._key_is_virtual and kwargs_or_artifact.key is None:
                attr_to_update["key"] = key
            elif self.key != key and key is not None:
                if not self.path.exists():
                    logger.warning(f"updating previous key {self.key} to new key {key}")
                    self.key = key
                    # Keep tracked state aligned with this internal dedup-time key
                    # normalization so save() doesn't treat it as a user key edit.
                    self._original_values["key"] = key
                    assert self.path.exists(), (
                        f"The underlying file for artifact {self} does not exist anymore, clean up the artifact record."
                    )
                else:
                    logger.warning(
                        f"key {self.key} on existing artifact differs from passed key {key}, keeping original key; update manually if needed or pass skip_hash_lookup=True if you want to duplicate the artifact"
                    )
            update_attributes(self, attr_to_update)
            # an existing artifact might have an imcomplete upload and hence we should
            # re-populate _local_filepath because this is what triggers the upload
            set_private_attributes()
            populate_recreating_run(self, run)
            if validated_features is not None:
                self._external_features = validated_features
            return None
        else:
            kwargs = kwargs_or_artifact
            kwargs["schema"] = schema
            validated_features = _validated_external_features(
                schema, features, None, otype=otype
            )

        if revises is None:
            revises = kwargs_or_artifact.pop("revises")

        set_private_attributes()

        if is_automanaged_path and _is_internal_call:
            kwargs["_key_is_virtual"] = True
            assert _s().AUTO_KEY_PREFIX in kwargs["key"]  # noqa: S101
            uid = PurePosixPath(kwargs["key"]).stem
            kwargs["key"] = user_provided_key
            if revises is not None:
                assert uid.startswith(revises.stem_uid)  # noqa: S101
            if len(uid) == 16:
                if revises is None:
                    uid += "0000"
                else:
                    uid = create_uid(revises=revises, version_tag=version_tag)
            kwargs["uid"] = uid

        # only set key now so that we don't perform a look-up on it in case revises is passed
        if revises is not None and revises.key is not None and kwargs["key"] is None:
            kwargs["key"] = revises.key

        kwargs["kind"] = kind
        kwargs["version_tag"] = version_tag
        kwargs["description"] = description
        kwargs["extra_data"] = extra_data
        kwargs["branch"] = branch
        kwargs["space"] = space
        kwargs["otype"] = otype
        kwargs["revises"] = revises
        kwargs["_refresh_revises_if_stale"] = refresh_revises_if_stale
        # this check needs to come down here because key might be populated from an
        # existing file path during get_artifact_kwargs_from_data()
        _require_key_run_or_description(
            kwargs["key"], kwargs["description"], kwargs["run"]
        )

        super().__init__(**kwargs)
        if validated_features is not None:
            self._external_features = validated_features
        # `from_lance()` and `from_dataframe()` also pin this. Doing it here
        # covers `Artifact(some_dir.lance)` and `lamin save`.
        if self.suffix == ".lance" and self._state.adding:
            from ..core.storage._lance import record_current_lance_version

            record_current_lance_version(self)

    @property
    @deprecated("run.transform")
    def transform(self) -> Transform | None:
        """Transform whose run created the artifact."""
        return self.run.transform if self.run is not None else None

    @property
    def _single_path_across_versions(self) -> bool:
        """Whether versions of this artifact share one store path.

        `True` stores the artifact under its 16-character stem uid or a fixed version-independent storage key,
        so versions share a single storage path. `False` stores each version under its full uid.

        It defaults to `False` for file-like artifacts and to `True` for
        folder-like artifacts, including `.lance`. Lance keeps versions inside
        that directory.

        Note that this requires significant storage space for large folders with
        many duplicated files. Currently, `lamindb` does *not* de-duplicate files across
        versions as in git, but keeps all files for all versions of the folder in storage.
        """
        return self._overwrite_versions

    @property
    @deprecated("_single_path_across_versions")
    def overwrite_versions(self) -> bool:
        """Deprecated. Whether versions of this artifact share one store path."""
        return self._single_path_across_versions

    @property
    def _storage_ongoing(self) -> bool:
        """Whether the artifact is still in the process of being saved to storage (uploaded for cloud storage).

        - `True`: write started but not completed
        - `False`: storage completed or not yet started

        A new artifact stays `is_latest=False` while this is `True`.

        In the JSON `_aux` field, an absent `"so"` key means storage is complete.
        While an upload is in progress, `"so"` holds that writer's 8-character
        token.
        """
        if self._aux is None:
            return False
        return "so" in self._aux

    def _reassign_colliding_artifact_uid(
        self, error: BaseException, using: str
    ) -> bool:
        """Give a new version its own uid when another writer took the one it chose.

        Adopting the existing row would upload this writer's bytes onto that row.
        """
        from django.db import IntegrityError
        from lamindb_setup.core.base62 import increment_base62

        from ._is_versioned import max_version_uid_in_family
        from .sqlrecord import parse_violated_field_from_error_message

        if not isinstance(error, IntegrityError):
            return False
        if not self._state.adding or not self._storage_ongoing:
            return False
        if parse_violated_field_from_error_message(str(error)) != ["uid"]:
            return False
        retries = getattr(self, "_uid_collision_retries", 0)
        if retries >= 5:
            raise ValueError(
                f"artifact uid {self.uid} already exists and could not be reassigned"
            )
        self._uid_collision_retries = retries + 1
        old_uid = self.uid
        max_uid = max_version_uid_in_family(self, using) or old_uid
        self.uid = self.stem_uid + increment_base62(max_uid[-4:])
        self.pk = None
        logger.warning(f"artifact uid {old_uid} already exists; saving as {self.uid}")
        return True

    def _defer_artifact_version_publication(self) -> bool:
        """Leave the current head as latest while this upload still has `so` set.

        A new version is inserted with `is_latest=False`. Publication runs when
        `so` is removed: this row becomes latest unless a newer version in the
        family has already finished. Newer means a higher 4-character base62
        suffix on the uid.
        A version that is still uploading does not count, because its `so` is set.
        """
        if not self._storage_ongoing:
            return False
        # A new version stays unpublished until `so` is cleared.
        if self._state.adding:
            self.is_latest = False
            return True
        # Retry of a version inserted as not-latest. The head stays put.
        return not self.is_latest

    def _owned_upload_token(self) -> str | None:
        token = self._upload_token
        return token if token and (self._aux or {}).get("so") == token else None

    def _check_upload_owner(self) -> None:
        if self._storage_ongoing and self._owned_upload_token() is None:
            _raise_upload_in_progress()

    def _assign_storage_ongoing(self, *, renew: bool = False) -> None:
        """Write this upload's token into `so`.

        A new row gets a fresh token. A retry keeps the token already stored.
        `renew` replaces it when another writer takes over a stopped upload.
        `_upload_token` stays on this object, so a row loaded from the database
        is not the owner.
        """
        from ..base.uids import base62_8

        if self._storage_ongoing and not renew:
            self._check_upload_owner()
            return
        aux = {} if self._aux is None else dict(self._aux)
        token = base62_8()
        aux["so"] = token
        self._aux = aux
        self._upload_token = token

    def _reserve(self, **kwargs) -> None:
        """Commit this row as pending. The transaction ends before the write.

        A published row keeps its earlier values on this object, so that a failed
        upload can put them back.
        """
        from django.db import connections

        from .save import _ensure_using_connection

        _ensure_using_connection(self.__class__, kwargs.get("using"))
        using = kwargs.get("using") or self._state.db
        committed = (
            None
            if self.pk is None
            else self.__class__.objects.using(using).filter(pk=self.pk).values().first()
        )
        token = None if committed is None else (committed["_aux"] or {}).get("so")
        if token is not None and not self._storage_ongoing:
            _raise_upload_in_progress()
        self._content_before_upload = (
            None
            if committed is None
            else (token, committed["hash"], committed["suffix"])
        )
        self._is_reserved_in_transaction = connections[
            using or "default"
        ].in_atomic_block
        if token is None:
            self._published_values = committed
            self._owns_storage = False
            self._storage_changed = False
        elif token != self._upload_token or self._storage_changed:
            # a stopped upload, which may have replaced published content
            self._published_values = None
            self._owns_storage = False
            self._storage_changed = True
        elif self._owns_storage:
            # the content at the path is from the last attempt of this object
            self._owns_storage = not self._has_published_storage(using)
        self._assign_storage_ongoing()
        super().save(**kwargs)
        self._check_upload_owner()
        if not self._storage_ongoing:
            # save() returned a published artifact that already has this content
            self._to_store = False
            self._clear_storagekey = None
            self._published_values = None
            self._upload_token = None

    def _has_published_storage(self, using: str | None) -> bool:
        """Whether a published row may describe the content at the storage path."""
        from ..core.storage import paths

        if self._published_values is not None:
            return True
        storage_key = paths.auto_storage_key_from_artifact(self)
        others = (
            self.__class__.objects.using(using)
            .filter(storage_id=self.storage_id)
            .filter(
                Q(uid__startswith=self.stem_uid)
                | Q(key=storage_key)
                | Q(_real_key=storage_key)
            )
            .exclude(pk=self.pk)
        )
        return any(
            paths.auto_storage_key_from_artifact(other) == storage_key
            for other in others
        )

    def _release_reservation(self, *, using: str | None = None) -> None:
        """Undo this pending row. Only the writer that holds its token may do so.

        A published row gets its earlier values back. Any other row is deleted.
        """
        token = self._owned_upload_token()
        if token is None:
            return
        reservation = self.__class__.objects.using(using or self._state.db).filter(
            pk=self.pk, _aux__so=token
        )
        if self._published_values is not None:
            reservation.update(
                **{
                    name: value
                    for name, value in self._published_values.items()
                    if value != getattr(self, name)
                }
            )
            self._clear_storage_ongoing()
        elif (row := reservation.first()) is not None:
            row._delete_skip_storage()
            self.pk = row.pk
            self._state.adding = True

    def _abort_upload(self, *, using: str | None = None) -> None:
        """Delete this upload's bytes, then undo its pending row.

        The row stays pending if published content at its path may have changed, or
        if the bytes of a new artifact cannot be deleted.
        """
        from django.db import connections, transaction

        from ..core.storage import paths

        token = self._owned_upload_token()
        if token is None:
            return
        if self._storage_changed:
            storage_key = paths.auto_storage_key_from_artifact(self)
            logger.warning(
                f"artifact {self.uid} stays incomplete because {storage_key} may not"
                " hold its content, save it again. If its previous content was backed"
                " up, it is next to it as .*.backup"
            )
            return
        using = using or self._state.db
        if connections[using or "default"].needs_rollback:
            # the rollback of the caller's transaction restores the row
            return
        pending = self.pk, self._aux, self._state.adding
        try:
            with transaction.atomic(using=using):
                row = (
                    self.__class__.objects.using(using)
                    .select_for_update()
                    .filter(pk=self.pk, _aux__so=token)
                    .first()
                )
                if row is None:
                    return
                if self._owns_storage:
                    storage_key = paths.auto_storage_key_from_artifact(self)
                    try:
                        paths.delete_storage_using(
                            self,
                            storage_key,
                            raise_file_not_found_error=False,
                            using=using,
                        )
                    except Exception as error:
                        logger.warning(f"clean up of {storage_key} failed: {error}")
                        if self._published_values is None:
                            return
                self._release_reservation(using=using)
        except BaseException:
            self.pk, self._aux, self._state.adding = pending
            raise

    def _clear_storage_ongoing(self) -> None:
        """Remove `so`. The upload is no longer in progress."""
        aux = {} if self._aux is None else dict(self._aux)
        aux.pop("so", None)
        self._aux = aux or None

    def _lock_version_family(self, using: str | None) -> None:
        """Block other publishers in this version family until this transaction ends."""
        from django.db import connections
        from django.db.models import F

        family = self.__class__.objects.using(using).filter(
            uid__startswith=self.stem_uid, branch_id=self.branch_id
        )
        connection = connections[using or self._state.db or "default"]
        if connection.vendor == "postgresql":
            list(family.select_for_update())
            return
        # SQLite ignores SELECT FOR UPDATE. A write on one family row takes the
        # database lock; the caller re-reads heads after this returns.
        anchor_pk = family.order_by("pk").values_list("pk", flat=True).first()
        if anchor_pk is not None:
            family.filter(pk=anchor_pk).update(is_locked=F("is_locked"))

    def _install_virtual_key_cache(self, using: str | None) -> None:
        """Publish the pending cache at the virtual key after the version is latest."""
        if not (getattr(self, "_key_is_virtual", False) and self.key is not None):
            return
        from ..core.storage import paths

        storage_key = paths.auto_storage_key_from_artifact(self)
        storage_path, storage_settings = paths.attempt_accessing_path(
            self, storage_key, using=using
        )
        if isinstance(storage_path, LocalPathClasses):
            return
        paths._replace_cache(
            storage_settings.cloud_to_local_no_update(storage_path),
            storage_settings.cloud_to_local_no_update(
                storage_path,
                cache_key=paths._cache_key_from_artifact_storage(
                    self, storage_settings
                ),
            ),
        )

    def _finish_artifact_storage(self, **kwargs) -> None:
        """Publish this version. If that fails, this object can publish it again."""
        pending = {
            name: getattr(self, name) for name in ("_aux", "_revises", "is_latest")
        }
        using = kwargs.get("using")
        try:
            self._publish(**kwargs)
        except BaseException as error:
            for name, value in pending.items():
                setattr(self, name, value)
            if isinstance(error, _UploadTakenOver):
                self._mark_if_taken_over(using, is_stored=True)
            raise
        if self.is_latest:
            self._install_virtual_key_cache(using)

    def _is_taken_over(self, row: Artifact | None) -> bool:
        """Whether another writer changed `row` after this upload started."""
        token = None if row is None else (row._aux or {}).get("so")
        content = None if row is None else (token, row.hash, row.suffix)
        if self._is_reserved_in_transaction and content == self._content_before_upload:
            # the caller's transaction was rolled back
            return False
        if row is None:
            return True
        # without a token, an earlier attempt may have published this content
        return token != self._upload_token and (
            token is not None or (row.hash, row.suffix) != (self.hash, self.suffix)
        )

    def _mark_if_taken_over(
        self, using: str | None, *, is_stored: bool = False
    ) -> bool:
        """Mark the row as in progress if another writer took this upload over.

        Both writers wrote to the same path, so the row of the other writer may not
        describe the content there, unless this writer stored (`is_stored`) content
        with the same hash and suffix. This writer gives up its token, because it
        cannot publish anymore.
        """
        from django.db import transaction

        from ..base.uids import base62_8

        with transaction.atomic(using=using):
            rows = self.__class__.objects.using(using).filter(uid=self.uid)
            row = rows.select_for_update().first()
            if row is None:
                return False
            aux = row._aux or {}
            if aux.get("so") == self._upload_token:
                return False
            if not is_stored or (row.hash, row.suffix) != (self.hash, self.suffix):
                rows.update(_aux={**aux, "so": base62_8()})
                logger.warning(
                    f"artifact {self.uid} is incomplete because another process changed"
                    " it during its upload"
                )
        self._upload_token = None
        return True

    def _publish(self, **kwargs) -> None:
        """Clear `so` and publish this version.

        A new version is inserted with `is_latest=False` while `so` is set, so the
        previous head stays latest for the whole upload. Once `so` is removed, this
        row becomes latest unless a newer version in the family has already
        finished. Newer means a higher 4-character base62 suffix on the uid.
        A version that is still uploading does not count, because its `so` is set.
        """
        from django.db import transaction

        self._check_upload_owner()
        using = kwargs.get("using", None)
        revises = getattr(self, "_revises", None)
        with transaction.atomic(using=using):
            self._lock_version_family(using)
            members = list(
                self.__class__.objects.using(using).filter(
                    Q(uid__startswith=self.stem_uid, branch_id=self.branch_id)
                    | Q(uid=self.uid)
                )
            )
            row = next((member for member in members if member.uid == self.uid), None)
            if self._is_taken_over(row):
                raise _UploadTakenOver(
                    f"Another process changed artifact {self.uid} during its upload. "
                    "To store this content, load the artifact again and call replace()."
                )
            if row is None:
                # after a rollback, SQLite can give this id to another artifact
                self.pk = None
            suffix = self.uid[-4:]
            # Fixed-width base62 is ASCII-sorted, so suffix order is version order.
            # A row still uploading does not count.
            newer_is_published = any(
                member.pk != self.pk
                and not member._storage_ongoing
                and member.uid[-4:] > suffix
                for member in members
            )
            if not newer_is_published:
                for head in members:
                    if head.pk == self.pk or not head.is_latest:
                        continue
                    target = (
                        revises
                        if revises is not None and head.pk == revises.pk
                        else head
                    )
                    target.is_latest = False
                    target._revises = None
                    # `target` may be older than its row, which can describe new content
                    SQLRecord.save(target, using=using, update_fields=["is_latest"])
            # Removing `so` publishes this row.
            # While it is set, the previous head stays.
            self._clear_storage_ongoing()
            self._revises = None
            self.is_latest = not newer_is_published
            super().save(**kwargs)

    @property
    @deprecated("schemas")
    def feature_sets(self):
        return self.schemas

    @property
    def path(self) -> UPath:
        """Path.

        Examples::

            import lamindb as ln

            # File in cloud storage, here AWS S3:
            artifact = ln.Artifact("s3://my-bucket/my-file.csv").save()
            artifact.path
            #> S3QueryPath('s3://my-bucket/my-file.csv')

            # File in local storage:
            ln.Artifact("./myfile.csv", key="myfile.csv").save()
            artifact.path
            #> PosixPath('/home/runner/work/lamindb/lamindb/docs/guide/mydata/myfile.csv')
        """
        filepath, _ = _s().filepath_from_artifact(self)
        return filepath

    @property
    def _cache_path(self) -> UPath:
        filepath, cache_key = _s().filepath_cache_key_from_artifact(self)
        if isinstance(filepath, LocalPathClasses):
            return filepath
        return setup_settings.paths.cloud_to_local_no_update(
            filepath, cache_key=cache_key
        )

    @strict_classmethod
    def get(
        cls: type[Artifact],
        idlike: int | str | None = None,
        *,
        key: str | None = None,
        path: AnyPathStr | None = None,
        is_run_input: bool | Run = False,
        **expressions,
    ) -> Artifact:
        """Get a single artifact.

        Args:
            idlike: Either a uid stub, uid or an integer id.
            key: An optional key to query for.
            path: An optional full path to query for, including the storage root.
            is_run_input: Whether to track this artifact as run input.
            expressions: Other fields and values passed as Django query expressions.

        Raises:
            :exc:`lamindb.errors.DoesNotExist`: In case no matching record is found.

        See Also:
            - Guide: :doc:`query-search`
            - Method in `SQLRecord` base class: :meth:`~lamindb.models.SQLRecord.get`

        Examples:

            ::

                artifact = ln.Artifact.get("tCUkRcaEjTjhtozp")       # gets latest version for family tCUkRcaEjTjhtozp
                artifact = ln.Artifact.get("tCUkRcaEjTjhtozp0005")   # gets version 0005 for family tCUkRcaEjTjhtozp
                artifact = ln.Artifact.get(key="examples/my_file.parquet")               # gets latest version for a key
                artifact = ln.Artifact.get(key="examples/my_file.parquet", version="2")  # pass a version tag
                artifact = ln.Artifact.get(path="s3://bucket/folder/adata.h5ad")
        """
        if key is not None:
            expressions["key"] = key
        if path is not None:
            expressions["path"] = path
        return QuerySet(model=cls).get(idlike, is_run_input=is_run_input, **expressions)

    @strict_classmethod
    def filter(
        cls: type[Artifact],
        *queries,
        **expressions,
    ) -> QuerySet:
        """Query a set of artifacts.

        Args:
            *queries: `Q` expressions.
            **expressions: Features & fields via the Django query syntax.

        See Also:
            - Guide: :doc:`docs:query-search`

        Examples:

            Query by fields::

                ln.Arfifact.filter(key="examples/my_file.parquet")

            Query by features::

                ln.Arfifact.filter(cell_type_by_model__name="T cell")

        """
        # from Registry metaclass
        return type(cls).filter(cls, *queries, **expressions)

    @classmethod
    def _reserve_streaming(cls, suffix: str, **kwargs) -> Artifact:
        """Insert a pending artifact and return it. No file and no hash yet."""
        from ..core.storage import paths

        overwrite_versions = kwargs.pop("overwrite_versions")
        key = kwargs.pop("key", None)
        description = kwargs.pop("description", None)
        run = get_run(kwargs.pop("run", None))
        kind = kwargs.pop("kind", None)
        extra_data = kwargs.pop("extra_data", None)
        version_tag = kwargs.pop("version_tag", kwargs.pop("version", None))
        storage = kwargs.pop("storage", None)
        if storage is None:
            storage = setup_settings.instance.storage.record
        if kwargs:
            names = ", ".join(kwargs)
            raise FieldValidationError(
                f"Unknown arguments for a lazy artifact: {names}"
            )
        _require_key_run_or_description(key, description, run)
        revises = None
        if key is not None:
            family = cls.objects.filter(key=key, storage=storage).exclude(branch_id=-1)
            revises = (
                family.filter(is_latest=True).order_by("-created_at", "-id").first()
            )
            if revises is None and family.exists():
                raise IntegrityError(
                    "Cannot create a new artifact version: "
                    "matching non-trashed artifacts "
                    f"exist for key '{key}' in storage '{storage.root}', but none has "
                    "`is_latest=True`."
                )
            if revises is not None:
                logger.important(
                    f"creating new artifact version for key '{key}' "
                    f"in storage '{storage.root}'"
                )
        artifact = cls.__new__(cls)
        SQLRecord.__init__(
            artifact,
            uid=create_uid(revises=revises, version_tag=version_tag),
            key=key,
            description=description,
            suffix=suffix,
            storage=storage,
            run=run,
            kind=kind,
            extra_data=extra_data,
            version_tag=version_tag,
            _key_is_virtual=True,
            _overwrite_versions=overwrite_versions,
            revises=revises,
        )
        artifact._reserve()
        try:
            artifact._owns_storage = paths.stat_uncached(artifact.path) is None
        except PermissionError:
            logger.debug(f"no permission to check whether {artifact.path} exists")
        except Exception:
            artifact._release_reservation()
            raise
        return artifact

    @classmethod
    def from_lazy(
        cls,
        suffix: str,
        overwrite_versions: bool,
        key: str | None = None,
        description: str | None = None,
        run: Run | None = None,
        **kwargs,
    ) -> LazyArtifact:
        """Create a lazy artifact for streaming to auto-generated internal paths.

        This is needed when it is desirable to stream to a `lamindb` auto-generated internal path
        and register the path as an artifact. It allows writing directly into the default cloud
        (or local) storage of the current instance and then saving as an :class:`~lamindb.Artifact`.

        Reading `.path` reserves the artifact. `.save()` publishes that same row.

        Args:
            suffix: The suffix for the auto-generated internal path
            overwrite_versions: Whether to overwrite versions.
            key: An optional key to reference the artifact.
            description: A description.
            run: The run that creates the artifact.
            **kwargs: Other keyword arguments for the artifact to be created.

        Examples:

            Local storage: create a lazy artifact, stream to the path, then save::

                lazy = ln.Artifact.from_lazy(suffix=".zarr", overwrite_versions=True, key="mydata.zarr")
                zarr.open(lazy.path, mode="w")["test"] = np.array(["test"])
                artifact = lazy.save()

            Cloud storage (e.g. S3): use `zarr.storage.FsspecStore` to stream arrays::

                lazy = ln.Artifact.from_lazy(suffix=".zarr", overwrite_versions=True, key="mydata.zarr")
                store = zarr.storage.FsspecStore.from_url(lazy.path.as_posix())
                group = zarr.open(store, mode="w")
                group["ones"] = np.ones(3)
                artifact = lazy.save()
        """
        args = {"key": key, "description": description, "run": run, **kwargs}
        return LazyArtifact(suffix, overwrite_versions, **args)

    @classmethod
    def from_dataframe(
        cls,
        df: pd.DataFrame | PolarsDataFrame | PolarsLazyFrame | AnyPathStr,
        *,
        key: str | None = None,
        description: str | None = None,
        run: Run | None = None,
        revises: Artifact | None = None,
        schema: Schema | Literal["valid_features"] | None = None,
        features: dict[str, Any] | None = None,
        parquet_kwargs: dict[str, Any] | None = None,
        csv_kwargs: dict[str, Any] | None = None,
        **kwargs,
    ) -> Artifact:
        """Create from `DataFrame`, optionally validate & annotate.

        Sets `.otype` to `"DataFrame"` and populates `.n_observations`.
        An existing `.lance` directory is registered with
        :meth:`~lamindb.Artifact.from_lance`.

        Args:
            df: A pandas or Polars `DataFrame`, a Polars `LazyFrame`, or an
                `AnyPathStr` pointing to a dataframe in storage. Polars LazyFrames
                remain lazy during validation and are serialized with lazy sinks.
            key: A relative path within default storage, e.g., `"myfolder/myfile.parquet"`.
            description: A description.
            revises: An old version of the artifact.
            run: The run that creates the artifact.
            schema: A schema that defines how to validate & annotate.
            features: Additional external features to annotate the artifact via :class:`~lamindb.models.FeatureManager.set_values` (keys can be feature names or `Feature` objects).
            parquet_kwargs: Additional keyword arguments passed to the
                `pandas.DataFrame.to_parquet` method, which are passed
                on to `pyarrow.parquet.ParquetWriter`.
            csv_kwargs: Additional keyword arguments passed to the `pandas.DataFrame.to_csv` method.

        Examples:

            No validation and annotation::

                ln.Artifact.from_dataframe(df, key="examples/dataset1.parquet").save()

            Store the same dataframe as one LanceDB table::

                artifact = ln.Artifact.from_dataframe(df, key="examples/dataset1.lance").save()
                artifact.via.lance.open()

            With validation and annotation::

                ln.Artifact.from_dataframe(df, key="examples/dataset1.parquet", schema="valid_features").save()

            Under-the-hood, this uses the following build-in schema (:func:`~lamindb.examples.schemas.valid_features`)::

                schema = ln.Schema(name="valid_features", itype="Feature").save()

            External features:

            .. literalinclude:: scripts/curate_dataframe_external_features.py
               :language: python

            Parquet kwargs:

            .. literalinclude:: scripts/test_artifact_parquet.py
               :language: python
        """
        if isinstance(df, (str, Path, UPath)) and UPath(df).suffix == ".lance":
            raise ValueError("Use from_lance() to register a .lance directory.")
        is_polars = is_polars_dataframe(df)
        if (
            "format" not in kwargs
            and key is not None
            and key.endswith((".csv", ".lance"))
        ):
            kwargs["format"] = PurePosixPath(key).suffix
        if schema == "valid_features":
            from lamindb import examples

            schema = examples.schemas.valid_features()
        polars_curator = None
        # df is a Polars DataFrame or LazyFrame
        if is_polars and schema is not None:
            from lamindb.curators.core import DataFrameCurator

            polars_curator = DataFrameCurator(df, schema, features=features)
            polars_curator.validate()
            df = polars_curator.dataset
        # df is a pandas DataFrame; validate only when the schema coerces values
        elif (
            schema is not None
            and isinstance(schema, Schema)
            and data_is_dataframe(df)
            and _schema_coerces(schema)
        ):
            from lamindb.curators.core import DataFrameCurator

            # the artifact must be created from the coerced values
            coerced = DataFrameCurator(df, schema, features=features)
            coerced.validate()
            df = coerced.dataset
        # df is a local or remote .parquet, .csv, or .tsv path
        elif schema is not None and _can_scan_lazily(df, schema):
            from lamindb.curators.core import DataFrameCurator

            df = create_path(df)

            lazy = _scan_dataframe_file(df)
            if lazy is not None:
                path_suffix = df.suffix
                polars_curator = DataFrameCurator(lazy, schema, features=features)
                polars_curator.validate()
                if _schema_coerces(schema):
                    # replace the path with the coerced frame and store that instead
                    df = polars_curator.dataset
                    is_polars = True
                    kwargs.setdefault("format", path_suffix)
                # a non-coercing schema keeps the original file
        if kwargs.get("format") == ".lance":
            to_disk_kwargs = None
        else:
            to_disk_kwargs = parquet_kwargs or csv_kwargs
        artifact = Artifact(  # type: ignore
            path=df,
            key=key,
            run=run,
            description=description,
            revises=revises,
            otype="DataFrame",
            kind="dataset",
            to_disk_kwargs=to_disk_kwargs,
            **kwargs,
        )
        if is_polars:
            # df is a Polars DataFrame or LazyFrame, including one coerced from a scanned file
            import polars as pl

            artifact.n_observations = (
                df.select(pl.len()).collect().item()
                if isinstance(df, pl.LazyFrame)
                else df.height
            )
        elif data_is_dataframe(df):
            # df is a pandas DataFrame
            artifact.n_observations = len(df)
        else:
            # df is still a file path, either the original path or the UPath from the lazy scan
            path = create_path(df)
            if path.suffix == ".parquet":
                import pyarrow.parquet as pq

                with path.open("rb") as f:
                    artifact.n_observations = pq.read_metadata(f).num_rows
            else:
                # csv/tsv/others have no metadata and would require a full expensive read
                artifact.n_observations = None
        if features is not None:
            artifact._external_features = features
        if schema is not None:
            from lamindb.curators.core import DataFrameCurator

            if not artifact._state.adding and artifact.suffix not in {
                ".parquet",
                ".lance",
            }:
                logger.warning(
                    f"not re-validating existing artifact as it was stored as {artifact.suffix}, "
                    "which does not maintain categorical dtype information"
                )
                return artifact

            if polars_curator is not None:
                curator = polars_curator
                curator._artifact = artifact
            else:
                curator = DataFrameCurator(artifact, schema, features=features)
                curator.validate()
            artifact.schema = schema
            artifact._curator = curator
        if artifact.suffix == ".lance" and artifact._state.adding:
            from ..core.storage._lance import record_current_lance_version

            record_current_lance_version(artifact)
        return artifact

    @classmethod
    def from_lance(
        cls,
        path: AnyPathStr,
        *,
        key: str | None = None,
        description: str | None = None,
        run: Run | None = None,
        revises: Artifact | None = None,
        **kwargs,
    ) -> Artifact:
        """Create from a `.lance` directory.

        Populates `.n_observations`.

        Registers the directory and opens it once to record the row count and
        the current Lance version. Read the table with
        :meth:`~lamindb.core.storage.LanceAccessor.open` through
        `artifact.via.lance`. On S3, AWS credentials are read from the path
        when the table is opened.

        Support for validating columns will be added soon. Use
        :meth:`~lamindb.Artifact.from_dataframe` to validate columns for now.

        Args:
            path: Path to one `.lance` directory, local or remote.
            key: A relative path within default storage, e.g., `"myfolder/mytable.lance"`.
            description: A description.
            revises: An old version of the artifact.
            run: The run that creates the artifact.

        Examples:

            Register an existing LanceDB table on S3::

                import lamindb as ln

                artifact = ln.Artifact.from_lance(
                    "s3://mybucket/table.lance", description="a LanceDB table"
                ).save()
                artifact.via.lance.open()

            For more, see: :doc:`arrays`.
        """
        if not isinstance(path, (str, Path, UPath)) or UPath(path).suffix != ".lance":
            raise ValueError("Pass a path to a .lance directory.")
        artifact = Artifact(  # type: ignore
            path=path,
            key=key,
            run=run,
            description=description,
            revises=revises,
            kind="dataset",
            **kwargs,
        )
        if artifact._state.adding:
            from ..core.storage._lance import (
                lance_version,
                open_lance_table,
                set_lance_version,
            )

            table_path = getattr(artifact, "_local_filepath", None) or artifact.path
            table = open_lance_table(table_path)
            artifact.n_observations = table.count_rows()
            if lance_version(artifact) is None:
                set_lance_version(artifact, int(table.version))
        return artifact

    @classmethod
    def from_anndata(
        cls,
        adata: Union[AnnData, AnyPathStr],
        *,
        key: str | None = None,
        description: str | None = None,
        run: Run | None = None,
        revises: Artifact | None = None,
        schema: Schema
        | Literal["ensembl_gene_ids_and_valid_features_in_obs"]
        | None = None,
        features: dict[str, Any] | None = None,
        format: Literal["h5ad", "zarr", "anndata.zarr"] | None = None,
        h5ad_kwargs: dict[str, Any] | None = None,
        zarr_kwargs: dict[str, Any] | None = None,
        **kwargs,
    ) -> Artifact:
        """Create from `AnnData`, optionally validate & annotate.

        Sets `.otype` to `"AnnData"` and populates `.n_observations`.

        Args:
            adata: An `AnnData` object or a path of AnnData-like.
            key: A relative path within default storage, e.g., `"myfolder/myfile.h5ad"`.
            description: A description.
            revises: An old version of the artifact.
            run: The run that creates the artifact.
            schema: A schema that defines how to validate & annotate.
            features: Additional external features to annotate the artifact with.
            format: Storage format used when writing in-memory `AnnData`.
                In-memory `AnnData` is first written to cache in this format, then saved to instance storage when calling `.save()`.
                If `None`, infer from `key` suffix when available, otherwise default to `"h5ad"`.
                If provided, suffix is formed as `"." + format` (e.g., `"zarr"` -> `".zarr"`).
            h5ad_kwargs: Additional keyword arguments passed to the `anndata.AnnData.write_h5ad` method
                when writing in-memory `AnnData` to cache.
            zarr_kwargs: Additional keyword arguments passed to the `anndata.AnnData.write_zarr` method.
                when writing in-memory `AnnData` to cache. Use `key` with suffix `.zarr` or pass `format="zarr"` for this to work.

        See Also:
            :meth:`~lamindb.Collection`
                Track collections.
            :class:`~lamindb.Feature`
                Track features.

        Example:

            Write H5AD with custom serialization settings::

                ln.Artifact.from_anndata(
                    adata,
                    key="examples/dataset1.h5ad",
                    h5ad_kwargs={"compression": "gzip"},
                ).save()

            Write Zarr with custom chunking settings::

                ln.Artifact.from_anndata(
                    adata,
                    key="examples/dataset1.zarr",
                    format="zarr",
                    zarr_kwargs={"chunks": [1024, 1024]},
                ).save()

            No validation and annotation::

                ln.Artifact.from_anndata(adata, key="examples/dataset1.h5ad").save()

            With validation and annotation::

                ln.Artifact.from_anndata(adata, key="examples/dataset1.h5ad", schema="ensembl_gene_ids_and_valid_features_in_obs").save()

            Under-the-hood, this uses the following build-in schema (:func:`~lamindb.examples.schemas.anndata_ensembl_gene_ids_and_valid_features_in_obs`):

            .. literalinclude:: scripts/define_schema_anndata_ensembl_gene_ids_and_valid_features_in_obs.py
               :language: python

            This schema tranposes the `var` DataFrame during curation, so that one validates and annotates the columns of `var.T`, i.e., `[ENSG00000153563, ENSG00000010610, ENSG00000170458]`.
            If one doesn't transpose, one would annotate the columns of `var`, i.e., `[gene_symbol, gene_type]`.

            .. image:: https://lamin-site-assets.s3.amazonaws.com/.lamindb/gLyfToATM7WUzkWW0001.png
               :width: 800px
        """
        if not data_is_scversedatastructure(adata, "AnnData"):
            raise ValueError(
                "data has to be an AnnData object or a path to AnnData-like"
            )

        if schema == "ensembl_gene_ids_and_valid_features_in_obs":
            from lamindb import examples

            schema = (
                examples.schemas.anndata_ensembl_gene_ids_and_valid_features_in_obs()
            )
        to_disk_kwargs: dict[str, Any] = h5ad_kwargs or zarr_kwargs
        artifact = Artifact(  # type: ignore
            path=adata,
            key=key,
            run=run,
            description=description,
            revises=revises,
            otype="AnnData",
            kind="dataset",
            format=format,
            to_disk_kwargs=to_disk_kwargs,
            **kwargs,
        )
        # this is done instead of _anndata_n_observations(adata)
        # because we need a proper path through create_path for cloud paths
        # for additional upath options etc that create_path adds
        obj_for_obs: AnnData | UPath
        if hasattr(artifact, "_memory_rep") and artifact._memory_rep is not None:
            obj_for_obs = artifact._memory_rep
        else:
            # returns ._local_filepath for local files
            # and the proper path through create_path for cloud paths
            obj_for_obs = artifact.path
        from ..core.storage._anndata_accessor import _anndata_n_observations

        artifact.n_observations = _anndata_n_observations(obj_for_obs)
        if features is not None:
            artifact._external_features = features
        if schema is not None:
            from ..curators import AnnDataCurator

            curator = AnnDataCurator(artifact, schema, features=features)
            curator.validate()
            artifact.schema = schema
            artifact._curator = curator
        return artifact

    @classmethod
    def from_mudata(
        cls,
        mdata: Union[MuData, AnyPathStr],
        *,
        key: str | None = None,
        description: str | None = None,
        run: Run | None = None,
        revises: Artifact | None = None,
        schema: Schema | None = None,
        features: dict[str, Any] | None = None,
        **kwargs,
    ) -> Artifact:
        """Create from `MuData`, optionally validate & annotate.

        Sets `.otype` to `"MuData"`.

        Args:
            mdata: A `MuData` object.
            key: A relative path within default storage, e.g., `"myfolder/myfile.h5mu"`.
            description: A description.
            revises: An old version of the artifact.
            run: The run that creates the artifact.
            schema: A schema that defines how to validate & annotate.
            features: Additional external features to annotate the artifact with.

        See Also:
            :meth:`~lamindb.Collection`
                Track collections.
            :class:`~lamindb.Feature`
                Track features.

        Example::

            import lamindb as ln

            mdata = ln.examples.datasets.mudata_papalexi21_subset()
            artifact = ln.Artifact.from_mudata(mdata, key="mudata_papalexi21_subset.h5mu").save()
        """
        if not data_is_scversedatastructure(mdata, "MuData"):
            raise ValueError("data has to be a MuData object or a path to MuData-like")
        artifact = Artifact(  # type: ignore
            path=mdata,
            key=key,
            run=run,
            description=description,
            revises=revises,
            otype="MuData",
            kind="dataset",
            **kwargs,
        )
        if not isinstance(mdata, (str, Path, UPath)):
            artifact.n_observations = mdata.n_obs
        if features is not None:
            artifact._external_features = features
        if schema is not None:
            from ..curators import MuDataCurator

            curator = MuDataCurator(artifact, schema, features=features)
            curator.validate()
            artifact.schema = schema
            artifact._curator = curator
        return artifact

    @classmethod
    def from_spatialdata(
        cls,
        sdata: SpatialData | AnyPathStr,
        *,
        key: str | None = None,
        description: str | None = None,
        run: Run | None = None,
        revises: Artifact | None = None,
        schema: Schema | None = None,
        features: dict[str, Any] | None = None,
        **kwargs,
    ) -> Artifact:
        """Create from `SpatialData`, optionally validate & annotate.

        Sets `.otype` to `"SpatialData"`.

        Background: `blog.lamin.ai/spatialdata <https://blog.lamin.ai/spatialdata>`__.

        Args:
            sdata: A `SpatialData` object.
            key: A relative path within default storage, e.g., `"myfolder/myfile.zarr"`.
            description: A description.
            revises: An old version of the artifact.
            run: The run that creates the artifact.
            schema: A schema that defines how to validate & annotate.
            features: Additional external features to annotate the artifact with.

        See Also:
            :meth:`~lamindb.Collection`
                Track collections.
            :class:`~lamindb.Feature`
                Track features.

        Example:

            No validation and annotation::

                import lamindb as ln

                artifact = ln.Artifact.from_spatialdata(sdata, key="my_dataset.zarr").save()

            With validation and annotation. First, find a `SpatialData` schema, e.g.::

                ln.Schema.filter(otype="SpatialData").to_dataframe()
                schema = ln.Schema.get(name="spatialdata_blobs_schema")

            Then, pass the schema to the `from_spatialdata` method::

                artifact = ln.Artifact.from_spatialdata(sdata, key="my_dataset.zarr", schema=schema).save()

            You can also define a schema from scratch:

            .. literalinclude:: scripts/define_schema_spatialdata.py
                :language: python

        """
        if not data_is_scversedatastructure(sdata, "SpatialData"):
            raise ValueError(
                "data has to be a SpatialData object or a path to SpatialData-like"
            )
        artifact = Artifact(  # type: ignore
            path=sdata,
            key=key,
            run=run,
            description=description,
            revises=revises,
            otype="SpatialData",
            kind="dataset",
            **kwargs,
        )
        # ill-defined https://scverse.zulipchat.com/#narrow/channel/315824-spatial/topic/How.20to.20calculate.20the.20number.20of.20observations.3F
        # artifact.n_observations = ...
        if features is not None:
            artifact._external_features = features
        if schema is not None:
            from ..curators import SpatialDataCurator

            curator = SpatialDataCurator(artifact, schema, features=features)
            curator.validate()
            artifact.schema = schema
            artifact._curator = curator
        return artifact

    @classmethod
    def from_tiledbsoma(
        cls,
        exp: SOMAExperiment | AnyPathStr,
        *,
        key: str | None = None,
        description: str | None = None,
        run: Run | None = None,
        revises: Artifact | None = None,
        schema: Schema | None = None,
        features: dict[str, Any] | None = None,
        **kwargs,
    ) -> Artifact:
        """Create from a `tiledbsoma.Experiment` store.

        Sets `.otype` to `"tiledbsoma"` and populates `.n_observations`.

        Args:
            exp: TileDB-SOMA Experiment object or path to Experiment store.
            key: A relative path within default storage, e.g., `"myfolder/mystore.tiledbsoma"`.
            description: A description.
            revises: An old version of the artifact.
            run: The run that creates the artifact.
            schema: A schema that defines how to validate & annotate.
            features: Additional external features to annotate the artifact with.

        Example::

            import lamindb as ln

            artifact = ln.Artifact.from_tiledbsoma("s3://mybucket/store.tiledbsoma", description="a tiledbsoma store").save()
        """
        if not data_is_soma_experiment(exp):
            raise ValueError(
                "data has to be a SOMA Experiment object or a path to SOMA Experiment store."
            )
        # SOMAExperiment.uri may have file:// prefix for local paths which needs stripping for filesystem access.
        # Other URI schemes (s3://, etc.) are preserved and supported.
        exp = (
            exp.uri.removeprefix("file://")
            if not isinstance(exp, (str, Path, UPath))
            else exp
        )

        artifact = Artifact(  # type: ignore
            path=exp,
            key=key,
            run=run,
            description=description,
            revises=revises,
            otype="tiledbsoma",
            kind="dataset",
            **kwargs,
        )
        from ..core.storage._tiledbsoma import _soma_n_observations

        artifact.n_observations = _soma_n_observations(artifact.path)
        if features is not None:
            artifact._external_features = features
        if schema is not None:
            from ..curators import TiledbsomaExperimentCurator

            curator = TiledbsomaExperimentCurator(artifact, schema, features=features)
            curator.validate()
            artifact.schema = schema
            artifact._curator = curator
        return artifact

    @classmethod
    def from_dir(
        cls,
        path: AnyPathStr,
        *,
        key: str | None = None,
        run: Run | None = None,
    ) -> SQLRecordList:
        """Create a list of :class:`~lamindb.Artifact` objects from a directory.

        Hint:
            If you have a high number of files (several 100k) and don't want to
            track them individually, create a single :class:`~lamindb.Artifact` via
            ``Artifact(path)`` for them. See, e.g., :doc:`docs:rxrx`.

        Args:
            path: Source path of folder.
            key: Key for storage destination.
                If `None` and directory is in a registered location, the inferred `key` will reflect the relative position.
                If `None` and directory is outside of a registered storage location, the inferred key defaults to `path.name`.
            run: A `Run` object.

        Example::

            import lamindb as ln

            dir_path = ln.examples.datasets.dir_scrnaseq_cellranger("sample_001", ln.settings.storage)
            ln.Artifact.from_dir(dir_path).save()  # creates one artifact per file in dir_path
        """
        folderpath: UPath = create_path(path)  # returns Path for local
        storage = settings.storage.record
        storage, use_existing_storage = process_pathlike(folderpath, storage, None)
        folder_key_path: PurePath | Path
        if key is None:
            if not use_existing_storage:
                logger.warning(
                    "folder is outside existing storage location, will copy files from"
                    f" {path} to {storage.root}/{folderpath.name}"
                )
                folder_key_path = Path(folderpath.name)
            else:
                # maintain the hierachy within an existing storage location
                folder_key_path = get_relative_path_to_directory(
                    folderpath, UPath(storage.root)
                )
        else:
            folder_key_path = Path(key)

        folder_key = folder_key_path.as_posix()
        # silence fine-grained logging
        verbosity = settings.verbosity
        verbosity_int = settings._verbosity_int
        if verbosity_int >= 1:
            settings.verbosity = "warning"
        artifacts_dict = {}
        for filepath in folderpath.rglob("*"):
            if filepath.is_file():
                relative_path = get_relative_path_to_directory(filepath, folderpath)
                artifact_key = folder_key + "/" + relative_path.as_posix()
                # if creating from rglob, we don't need to check for existence
                artifact = Artifact(
                    filepath, run=run, key=artifact_key, skip_check_exists=True
                )
                artifacts_dict[artifact.uid] = artifact
        settings.verbosity = verbosity

        # run sanity check on hashes
        hashes = [
            artifact.hash
            for artifact in artifacts_dict.values()
            if artifact.hash is not None
        ]
        uids = artifacts_dict.keys()
        n_unique_hashes = len(set(hashes))
        if n_unique_hashes == len(hashes):
            artifacts = SQLRecordList(artifacts_dict.values())
        else:
            # consider exact duplicates (same id, same hash)
            # below can't happen anymore because artifacts is a dict now
            # if len(set(uids)) == len(set(hashes)):
            #     logger.warning("dropping duplicate records in list of artifact records")
            #     artifacts = list(set(uids))
            # consider false duplicates (different id, same hash)
            if not len(set(uids)) == n_unique_hashes:
                seen_hashes = set()
                non_unique_artifacts = {
                    hash: artifact
                    for hash, artifact in artifacts_dict.items()
                    if artifact.hash in seen_hashes or seen_hashes.add(artifact.hash)  # type: ignore
                }
                display_non_unique = "\n    ".join(
                    f"{artifact}" for artifact in non_unique_artifacts
                )
                logger.warning(
                    "there are multiple artifact uids with the same hashes, dropping"
                    f" {len(non_unique_artifacts)} duplicates out of"
                    f" {len(artifacts_dict)} artifacts:\n    {display_non_unique}"
                )
                artifacts = SQLRecordList(
                    [
                        artifact
                        for artifact in artifacts_dict.values()
                        if artifact not in non_unique_artifacts.values()
                    ]
                )
        logger.success(
            f"created {len(artifacts)} artifacts from directory using storage"
            f" {storage.root} and key = {folder_key}/"
        )
        return artifacts

    def replace(
        self,
        data: Union[AnyPathStr, pd.DataFrame, AnnData, MuData],
        run: Run | bool | None = None,
        format: str | None = None,
        *,
        _check_run: bool = False,
    ) -> Artifact | None:
        """Replace the artifact content in storage **without** making a new version.

        **Note:** If you want to create a new version, do **not** use the `.replace()` method but rather any `Artifact` constructor.

        Args:
            data: A file path or in-memory dataset object like a `DataFrame`, `AnnData`, `MuData`, or `SpatialData`.
            run: `Run | bool | None = None` The run that creates the artifact.
                If `False`, suppress tracking the run.
                If `None`, infer the run from the global run context.
            format: `str | None = None` The format of the data to write into storage.
                If `None`, infer the format from the data.

        Example:

            Query a text file and replace its content::

                artifact = ln.Artifact.get(key="my_file.txt")
                artifact.replace("./my_new_file.txt")
                artifact.save()

            Note that you need to call `.save()` to persist the changes in storage.
        """
        storage = self.storage if _check_run else settings.storage.record
        run = get_run(run)
        if _check_run:
            from ..core._secret_redaction import _validate_run_artifact

            data = _validate_run_artifact(data)
        kwargs, privates = get_artifact_kwargs_from_data(
            provisional_uid=self.uid,
            data=data,
            key=self.key,
            run=run,
            format=format,
            storage=storage,
            version_tag=None,
            is_replace=True,
            _run_artifact_space_id=(self.space_id if _check_run else None),
        )

        # this artifact already exists
        if isinstance(kwargs, Artifact):
            if _check_run:
                if "local_filepath" in privates:  # retry an incomplete upload
                    kwargs.__dict__.update(
                        _local_filepath=privates["local_filepath"],
                        _cloud_filepath=privates["cloud_filepath"],
                        _memory_rep=privates["memory_rep"],
                        _to_store=True,
                        _check_run=True,
                    )
            return kwargs

        check_path_in_storage = privates["check_path_in_storage"]
        if check_path_in_storage:
            err_msg = (
                "Can only replace with a local path not in any Storage. "
                f"This data is in {Storage.objects.get(id=kwargs['storage_id'])}."
            )
            raise ValueError(err_msg)

        _overwrite_versions = kwargs["_overwrite_versions"]
        if self._overwrite_versions != _overwrite_versions:
            err_msg = "It is not allowed to replace "
            err_msg += "a folder" if self._overwrite_versions else "a file"
            err_msg += " with " + ("a folder." if _overwrite_versions else "a file.")
            raise ValueError(err_msg)

        if self._storage_ongoing and self._owned_upload_token() is None:
            self._assign_storage_ongoing(renew=True)

        new_suffix = kwargs["suffix"]
        if new_suffix != self.suffix:
            key = self.key
            real_key = self._real_key
            if key is not None:
                new_key = PurePosixPath(key).with_suffix(new_suffix).as_posix()
            else:
                new_key = None
            if (key is not None and not self._key_is_virtual) or real_key is not None:
                # real_key is not None implies key is not None
                assert key is not None  # noqa: S101
                if real_key is not None:
                    self._clear_storagekey = real_key
                    self._real_key = (
                        PurePosixPath(real_key).with_suffix(new_suffix).as_posix()
                    )
                    warn_msg = f", _real_key '{real_key}' with '{self._real_key}'"
                else:
                    self._clear_storagekey = key
                    warn_msg = ""
                self.key = new_key
                self._original_values["key"] = new_key
                logger.warning(
                    f"replacing the file will replace key '{key}' with '{new_key}'{warn_msg}"
                    f" and delete '{self._clear_storagekey}' upon `save()`"
                )
            else:
                # purely virtual key case
                self._clear_storagekey = _s().auto_storage_key_from_artifact(self)
                # might replace None with None, not a big deal
                self.key = new_key
                self._original_values["key"] = new_key

        self.suffix = new_suffix
        self.size = kwargs["size"]
        self.hash = kwargs["hash"]
        self._hash_type = kwargs["_hash_type"]
        self.run_id = kwargs["run_id"]
        self.run = kwargs["run"]
        self.n_files = kwargs["n_files"]

        self._local_filepath = privates["local_filepath"]
        if _check_run:
            self._check_run = True
        self._cloud_filepath = privates["cloud_filepath"]
        self._memory_rep = privates["memory_rep"]
        # no need to upload if new file is already in storage
        self._to_store = not check_path_in_storage

        # update old suffix with the new one so that the check in artifact save pass
        # replace() supports changing the suffix
        self._original_values["suffix"] = self.suffix

    def open(
        self,
        mode: str = "r",
        engine: Literal["pyarrow", "polars"] = "pyarrow",
        is_run_input: bool | None = None,
        **kwargs,
    ) -> (
        PyArrowDataset
        # PolarsLazyFrame does not implement the context manager protocol hence we need `Iterator` in the type annotation
        | Iterator[
            PolarsLazyFrame
        ]  # note that intersphinx doesn't work for this, hence manual docs link: https://github.com/laminlabs/lamindb/issues/2736#issuecomment-3703889524
        | AnnDataAccessor  # AnnDataAccessor implements the context manager protocol
        | SpatialDataAccessor
        | BackedAccessor
        | SOMACollection
        | SOMAExperiment
        | SOMAMeasurement
    ):
        """Open a dataset for streaming.

        Works for the following object types (storage formats):

        - `DataFrame` (`.parquet`, `.csv`, `.ipc` files or directories with such files)
        - `AnnData` (`.h5ad`, `.zarr`)
        - `SpatialData` (`.zarr`)
        - `tiledbsoma` (`.tiledbsoma`)
        - generic arrays (`.h5`, `.zarr`)

        A `.lance` artifact opens with `artifact.via.lance.open()`.

        Args:
            mode: can be `"r"` or `"w"` (write mode) for `tiledbsoma` stores,
                `"r"` or `"r+"` for `AnnData` or `SpatialData` `zarr` stores,
                otherwise should be always `"r"` (read-only mode).
            engine: Which module to use for lazy loading of a dataframe
                from `pyarrow` or `polars` compatible formats.
                This has no effect if the artifact is not a dataframe, i.e.
                if it is an `AnnData,` `hdf5`, `zarr`, `tiledbsoma` object etc.
            is_run_input: Whether to track this artifact as run input.
            **kwargs: Keyword arguments for the accessor, i.e. `h5py` or `zarr` connection,
                `pyarrow.dataset.dataset`, `polars.scan_*` function.

        Returns:
            Streaming accessors, in particular,
            a :class:`pyarrow:pyarrow.dataset.Dataset` object,
            a context manager yielding a `polars.LazyFrame <https://docs.pola.rs/api/python/stable/reference/lazyframe/>`__,
            and objects of type :class:`~lamindb.core.storage.AnnDataAccessor`, :class:`~lamindb.core.storage.SpatialDataAccessor`, :class:`~lamindb.core.storage.BackedAccessor`,
            :class:`tiledbsoma:tiledbsoma.Collection`, :class:`tiledbsoma.Experiment`, :class:`tiledbsoma.Measurement`.

        Note:
            For TileDB-SOMA stores on S3 with federated credentials,
            credentials are updated only when the storage is opened, not while the
            store handle is held open. If credentials expire during a long-lived
            session, close the store and open it again to refresh.

        Examples:

            Open a `DataFrame`-like artifact via :class:`pyarrow:pyarrow.dataset.Dataset`::

                artifact = ln.Artifact.get(key="sequences/mydataset.parquet")
                artifact.open()
                #> pyarrow._dataset.FileSystemDataset

            Open a `DataFrame`-like artifact via `polars.LazyFrame <https://docs.pola.rs/api/python/stable/reference/lazyframe/>`__::

                artifact = ln.Artifact.get(key="sequences/mydataset.parquet")
                with artifact.open(engine="polars") as df:
                    # use the `polars.LazyFrame` object similar to a `DataFrame` object

            Open an `AnnData`-like artifact via :class:`~lamindb.core.storage.AnnDataAccessor`::

                import lamindb as ln

                artifact = ln.Artifact.get(key="scrna/mydataset.h5ad")
                with artifact.open() as adata:
                    # use the `AnnDataAccessor` similar to an `AnnData` object

            For more examples and background, see guide: :doc:`/arrays`.

        """
        from ..core.storage._backed_access import _track_writes_factory, backed_access
        from ..core.storage._polars_lazy_df import POLARS_SUFFIXES
        from ..core.storage._pyarrow_dataset import PYARROW_SUFFIXES

        if self._overwrite_versions and not self.is_latest:
            raise ValueError(OUTDATED_ARTIFACT_FILES_OVERWRITTEN_MSG)
        if self.suffix == ".lance":
            raise ValueError("Use artifact.via.lance.open() to open a .lance artifact.")
        # all hdf5 suffixes including gzipped
        h5_suffixes = [".h5", ".hdf5", ".h5ad"]
        h5_gz_suffixes = []
        for s in h5_suffixes:
            h5_gz_suffixes += [s, s + ".gz", s + ".tar.gz"]
        # ignore empty suffix for now
        df_suffixes = tuple(set(PYARROW_SUFFIXES).union(POLARS_SUFFIXES))
        suffixes = (
            (
                "",
                ".zarr",
                ".anndata.zarr",
                ".tiledbsoma",
            )
            + tuple(h5_gz_suffixes)
            + df_suffixes
        )
        suffix = self.suffix
        if suffix not in suffixes:
            raise ValueError(
                "Artifact should have a zarr, h5, tiledbsoma object"
                " or a compatible `pyarrow.dataset.dataset` or `polars.scan_*` directory"
                " as the underlying data, please use one of the following suffixes"
                f" for the object name: {', '.join(suffixes[1:])}."
                f" Or no suffix for a folder with {', '.join(df_suffixes)} files"
                " (no mixing allowed)."
            )
        filepath, cache_key = _s().filepath_cache_key_from_artifact(self)

        is_tiledbsoma_w = (
            filepath.name == "soma" or suffix == ".tiledbsoma"
        ) and mode == "w"
        is_zarr_w = suffix == ".zarr" and mode == "r+"

        if mode != "r":
            if not (is_tiledbsoma_w or is_zarr_w):
                raise ValueError(
                    f"It is not allowed to open a {suffix} object with `mode='{mode}'`. "
                    "You can open all supported formats with `mode='r'`, "
                    "a tiledbsoma store with `mode='w'`, "
                    "AnnData or SpatialData zarr store with `mode='r+'`."
                )
            elif not self._single_path_across_versions:
                raise ValueError(
                    "It is not possible to open artifacts having `_single_path_across_versions=False` "
                    "in non-read mode (other than `mode='r'`)."
                )
        # consider the case where an object is already locally cached
        localpath = setup_settings.paths.cloud_to_local_no_update(
            filepath, cache_key=cache_key
        )
        if is_tiledbsoma_w or is_zarr_w:
            open_cache = False
        else:
            open_cache = not isinstance(
                filepath, LocalPathClasses
            ) and not filepath.synchronize_to(localpath, just_check=True)
        using = self._state.db if self._state.db not in (None, "default") else None
        if open_cache:
            try:
                access = backed_access(localpath, mode, engine, using, **kwargs)
            except Exception as e:
                # also ignore ValueError here because
                # such errors most probably just imply an incorrect argument
                if isinstance(e, (ImportError, ValueError)) or isinstance(
                    filepath, LocalPathClasses
                ):
                    raise e
                logger.warning(
                    f"The cache might be corrupted: {e}. Trying to open directly."
                )
                access = backed_access(filepath, mode, engine, using, **kwargs)
                # happens only if backed_access has been successful
                # delete the corrupted cache
                if localpath.is_dir():
                    shutil.rmtree(localpath)
                else:
                    localpath.unlink(missing_ok=True)
        else:
            access = backed_access(self, mode, engine, using, **kwargs)
            if is_tiledbsoma_w:

                def finalize():
                    nonlocal self, filepath, localpath
                    if not isinstance(filepath, LocalPathClasses):
                        _, hash, _, _ = get_stat_dir_cloud(filepath)
                    else:
                        # this can be very slow
                        _, hash, _, _ = hash_dir(filepath)
                    if self.hash != hash:
                        from .sqlrecord import init_self_from_db

                        new_version = Artifact(
                            filepath, revises=self, _is_internal_call=True
                        ).save()
                        # note: sets _state.db = "default"
                        init_self_from_db(self, new_version)

                        if localpath != filepath and localpath.exists():
                            shutil.rmtree(localpath)

                access = _track_writes_factory(access, finalize)
        # only call if open is successfull
        track_run_inputs(self, is_run_input)
        return access

    def load(
        self, *, is_run_input: bool | None = None, mute: bool = False, **kwargs
    ) -> (
        pd.DataFrame
        | ScverseDataStructures
        | dict[str, Any]
        | list[Any]
        | AnyPathStr
        | None
    ):
        """Cache artifact in local cache and then load it into memory.

        See: :mod:`~lamindb.core.loaders`.

        Args:
            is_run_input: Whether to track this artifact as run input.
            mute: Silence logging of caching progress.
            **kwargs: Keyword arguments for the loader.

        Examples:

            Load a `DataFrame`-like artifact::

                df = artifact.load()

            Load an `AnnData`-like artifact::

                adata = artifact.load()
        """
        from ..core.loaders import load_to_memory

        if self._overwrite_versions and not self.is_latest:
            raise ValueError(OUTDATED_ARTIFACT_FILES_OVERWRITTEN_MSG)
        if self.suffix == ".lance" and self.otype != "DataFrame":
            raise ValueError("Use artifact.via.lance.open() to open a .lance artifact.")

        if hasattr(self, "_memory_rep") and self._memory_rep is not None:
            access_memory = self._memory_rep
            # SpatialData objects zarr stores are moved when saved
            # SpatialData's __repr__ method attempts to access information from the old path
            # Therefore, we need to update the in-memory path to the now moved Artifact storage path
            if access_memory.__class__.__name__ == "SpatialData":
                access_memory.path = self._cache_path
        else:
            filepath, cache_key = _s().filepath_cache_key_from_artifact(self)
            cache_path = _synchronize_cleanup_on_error(
                filepath, cache_key=cache_key, print_progress=not mute
            )
            try:
                # cache_path is local so doesn't trigger any sync in load_to_memory
                access_memory = load_to_memory(cache_path, **kwargs)
            except Exception as e:
                # raise the exception if it comes from not having a correct loader
                # import error is also most probbaly not a problem with the cache
                # or if the original path is local
                if isinstance(e, (NotImplementedError, ImportError)) or isinstance(
                    filepath, LocalPathClasses
                ):
                    raise e
                logger.warning(
                    f"The cache might be corrupted: {e}. Retrying to synchronize."
                )
                # delete the existing cache
                if cache_path.is_dir():
                    shutil.rmtree(cache_path)
                else:
                    cache_path.unlink(missing_ok=True)
                # download again and try to load into memory
                cache_path = _synchronize_cleanup_on_error(
                    filepath, cache_key=cache_key, print_progress=not mute
                )
                access_memory = load_to_memory(cache_path, **kwargs)
        # only call if load is successfull
        track_run_inputs(self, is_run_input)

        return access_memory

    def cache(
        self, *, is_run_input: bool | None = None, mute: bool = False, **kwargs
    ) -> UPath:
        """Download cloud artifact to local cache.

        Follows synching logic: only caches an artifact if it's outdated in the local cache.

        Returns a path to a locally cached on-disk object (say a `.jpg` file).

        Args:
            mute: Silence logging of caching progress.
            is_run_input: Whether to track this artifact as run input.

        Example:

            Sync the artifact from the cloud and return the local path to the cached file::

                artifact.cache()
                #> PosixPath('/home/runner/work/Caches/lamindb/lamindata/pbmc68k.h5ad')
        """
        if self._overwrite_versions and not self.is_latest:
            raise ValueError(OUTDATED_ARTIFACT_FILES_OVERWRITTEN_MSG)

        filepath, cache_key = _s().filepath_cache_key_from_artifact(self)
        if mute:
            kwargs["print_progress"] = False
        cache_path = _synchronize_cleanup_on_error(
            filepath, cache_key=cache_key, **kwargs
        )
        # only call if sync is successfull
        track_run_inputs(self, is_run_input)
        return cache_path

    def delete(
        self,
        permanent: bool | None = None,
        storage: bool | None = None,
        using: str | None = None,
    ) -> None:
        """Trash or permanently delete.

        A first call to `.delete()` puts an artifact into the trash (sets `branch_id` to `-1`).
        A second call permanently deletes the artifact.

        For an `artifact` that has multiple versions and for which `artifact._single_path_across_versions is True`, the default behavior for folders,
        deleting a non-latest version will not delete the underlying storage unless `storage=True` is passed.
        Deleting the latest version will delete all versions.

        Args:
            permanent: Permanently delete the artifact (skip trash).
            storage: Indicate whether you want to delete the artifact in storage.

        Examples:

            Delete a single file artifact::

                import lamindb as ln

                artifact = ln.Artifact.get(key="some.csv")
                artifact.delete() # delete a single file artifact

            Delete an old version of a folder-like artifact::

                artifact = ln.Artifact.filter(key="folder.zarr", is_latest=False).first()
                artiact.delete() # delete an old version, the data will not be deleted

            Delete all versions of a folder-like artifact::

                artifact = ln.Artifact.get(key="folder.zarr". is_latest=True)
                artifact.delete() # delete all versions, the data will be deleted or prompted for deletion.
        """
        super().delete(permanent=permanent, storage=storage, using=using)

    def save(
        self,
        upload: bool | None = None,
        transfer: TransferMode = "sqlrecord",
        **kwargs,
    ) -> Artifact:
        """Save to database & storage.

        Args:
            upload: Trigger upload to cloud storage in instances with hybrid storage mode.
            transfer: If the object lives on a different database, dictates behavior of sync. See :func:`~lamindb.core.sync`.

        See Also:
            :doc:`transfer`

        Example:

            Save a file-like artifact after creating it with the default constructor `Artifact()`::

                import lamindb as ln

                artifact = ln.Artifact("./myfile.csv", key="myfile.parquet").save()
        """
        if (
            not self._state.adding
            # skip on is_latest change
            # no need to check if saved because it is checked above
            and not self._field_changed("is_latest", check_is_saved=False)
            # a pending upload is not an edit of an old version
            and not self._storage_ongoing
            and not self.is_latest
            and self.branch_id != -1  # skip on soft deletion
        ):
            logger.warning("you are saving to a non-latest version of the artifact")

        schema = self.schema
        if (
            schema is not None
            and schema.suffix is not None
            and self.suffix != schema.suffix
        ):
            raise ValidationError(
                "Artifact not validated. Artifact suffix "
                f"'{self.suffix}' does not match schema suffix '{schema.suffix}'."
            )

        access_token = kwargs.pop("access_token", None)
        current_instance_uid = setup_settings.instance.uid
        # Handle storage/space moves before key/suffix so path-based renames run
        # against the final storage location (self.storage/path already reflect a
        # newly assigned storage before save).
        # Check storage change before space change. If both change and are consistent,
        # move here and sync tracked values so the space-change flow below is skipped.
        if self._field_changed("storage_id"):
            old_storage_id: int = self._original_values["storage_id"]
            new_storage = self.storage
            if new_storage.space_id != self.space_id:
                raise ValueError(
                    "Cannot change the storage of an artifact"
                    " to a storage location that is not in the same space."
                )
            old_storage = Storage.connect(self._state.db).get(id=old_storage_id)
            if old_storage.instance_uid != current_instance_uid:
                raise ValueError(
                    "Cannot change the storage of an artifact"
                    " in a storage location that is not managed by the current instance."
                )
            if new_storage.instance_uid != current_instance_uid:
                raise ValueError(
                    "Cannot change the storage of an artifact"
                    " to a storage location that is not managed by the current instance."
                )
            # self.storage is already the target; restore the source for path resolution
            self.storage_id = old_storage_id
            if not _move_artifact_to_storage(
                self, new_storage, access_token=access_token, ask_to_confirm=True
            ):
                # Keep the user's storage assignment if they cancel the move.
                self.storage_id = new_storage.id
                return None
            # _move_artifact_to_storage sets storage_id to the target; sync so
            # repeated saves don't re-enter this branch.
            self._original_values["storage_id"] = self.storage_id
            # If space changed too and matched the new storage, mark it handled
            # so the space-change flow below does not run (no storage picker).
            if self._field_changed("space_id"):
                self._original_values["space_id"] = self.space_id

        # when space is passed in init, storage is ignored, so space - storage consistency is enforced there
        # Source storage: storage_id is unchanged here (storage+space was handled above).
        artifact_storage = self.storage
        # Only run the storage move/picker when the source storage is managed by some
        # instance. If unmanaged (instance_uid is None), skip this block and allow a
        # metadata-only space update — no storage transfer is needed.
        # (instance_uid set means managed by some instance, not necessarily with
        # writable credentials; we still require current-instance management below.)
        if (
            self._field_changed("space_id")
            and artifact_storage.instance_uid is not None
        ):
            if artifact_storage.instance_uid != current_instance_uid:
                raise ValueError(
                    "Cannot change the space of an artifact"
                    " in a storage location that is not managed by the current instance."
                )
            space = self.space
            storage_type = artifact_storage.type
            storages = Storage.connect(self._state.db).filter(
                space=space, instance_uid=current_instance_uid, type=storage_type
            )
            n_storages = storages.count()
            if n_storages == 0:
                raise ValueError(
                    f"No {storage_type} storage locations managed by the current instance found for the space '{space.name}'."
                )
            elif n_storages > 1:
                storages = storages.order_by("id")
                roots_str = "\n".join(
                    f"{i}: {storage.root}" for i, storage in enumerate(storages)
                )
                choice = input(
                    f"Select a storage location of type '{storage_type}' from the target space '{space.name}':"
                    f" \n{roots_str}\n"
                    "Enter the number or 'x' to cancel: "
                )
                if choice == "x":
                    logger.warning("saving was cancelled")
                    return None
                storage = storages[int(choice)]
            else:
                storage = storages.one()
            if artifact_storage != storage:
                # try to transfer if both storages are writable / managed by an instance
                # replaces artifact.storage with the new storage if successful
                _move_artifact_to_storage(self, storage, access_token=access_token)
            else:
                logger.important("artifact is already in the target storage location")
            # Keep tracked values in sync after handling a space update so
            # repeated saves don't keep re-running this branch.
            self._original_values["space_id"] = self.space_id
            self._original_values["storage_id"] = self.storage_id

        is_not_artifact_storage_managed_by_current_instance = (
            self.storage.instance_uid != current_instance_uid
        )

        if self._field_changed("key", check_is_saved=False):
            new_key = self.key
            if new_key is None:
                raise InvalidArgument("Cannot update an artifact key to None.")
            check_key(new_key)
            new_key_raw_suffix = CanonicalSuffix.extract_from_path(
                PurePosixPath(new_key)
            )[1]
            if new_key_raw_suffix != self.suffix:
                raise InvalidArgument(
                    f"The suffix '{new_key_raw_suffix}' of the provided key is incorrect, it should be '{self.suffix}'."
                )
            # Virtual key updates are metadata-only because physical storage keys are
            # uid-based.
            if self._key_is_virtual:
                self._original_values["key"] = new_key
            else:
                if self._state.adding:
                    raise InvalidArgument(
                        "Cannot update the key of an artifact before it is saved."
                    )
                if is_not_artifact_storage_managed_by_current_instance:
                    raise InvalidArgument(
                        "Cannot update a non-virtual key of an artifact"
                        " in a storage location that is not managed by the current instance."
                    )
                old_key = self._original_values["key"]
                if old_key is None:
                    raise InvalidArgument(
                        "Cannot update a non-virtual artifact key from None."
                    )
                if not _handle_non_virtual_key_change_on_save(
                    self, old_key=old_key, new_key=new_key
                ):
                    return None

        if self._field_changed("suffix", check_is_saved=False):
            if self._state.adding:
                raise InvalidArgument(
                    "Cannot update the suffix of an artifact before it is saved."
                )
            if is_not_artifact_storage_managed_by_current_instance:
                raise InvalidArgument(
                    "Cannot update the suffix of an artifact"
                    " in a storage location that is not managed by the current instance."
                )
            if not _handle_suffix_change_on_save(self):
                return None

        kwargs["transfer"] = normalize_transfer_config(transfer)
        state_was_adding = self._state.adding
        store_kwargs = kwargs.pop(
            "store_kwargs", {}
        )  # kwargs for .upload_from in the end
        # prefer top-level print_progress; fall back to store_kwargs (popped to avoid double-pass).
        print_progress = kwargs.pop(
            "print_progress", store_kwargs.pop("print_progress", True)
        )
        local_path = None
        if upload and setup_settings.instance.keep_artifacts_local:
            # switch local storage location to cloud
            local_path = self.path
            self.storage_id = setup_settings.instance.storage._id
            self._local_filepath = local_path
            # switch to virtual storage key upon upload
            # the local filepath is already cached at that point
            self._key_is_virtual = True
            # ensure that the artifact is uploaded
            self._to_store = True

        local_filepath = getattr(self, "_local_filepath", None)
        has_local_filepath = local_filepath is not None
        if has_local_filepath and not local_filepath.exists():
            raise FileNotFoundError(
                f"Unable to save the artifact because the local path {local_filepath} does not exist."
            )

        flag_complete = has_local_filepath and getattr(self, "_to_store", False)
        # The same object can publish after the upload returned and finish failed.
        # A new object does not have this flag, so a file on the path is not enough.
        resume_publish = self._storage_changed and self._storage_ongoing
        using = kwargs.get("using", None)
        if flag_complete:
            if is_not_artifact_storage_managed_by_current_instance:
                raise ValueError(
                    "Cannot save an artifact to a storage location that is not managed by the current instance."
                )
            try:
                # The row, uid, and storage path are fixed before the upload.
                self._reserve(**kwargs)
                exception_upload = check_and_attempt_upload(
                    self,
                    using,
                    access_token=access_token,
                    print_progress=print_progress,
                    **store_kwargs,
                )
                if exception_upload is not None:
                    raise exception_upload
            except BaseException:
                self._abort_upload(using=using)
                raise
        if flag_complete or resume_publish:
            # pass kwargs below because it can contain `using`.
            # A new version becomes latest here.
            self._finish_artifact_storage(**kwargs)
        else:
            super().save(**kwargs)
        # this is triggered by replace(), and by a retry after the upload returned
        exception_clear = check_and_attempt_clearing(
            self,
            raise_file_not_found_error=True,
            using=using,
        )
        if exception_clear is not None:
            raise exception_clear

        # this is only for keep_artifacts_local
        if local_path is not None and not state_was_adding and self._to_store:
            # only move the local artifact to cache if it was not newly created
            local_path_cache = ln_setup.settings.cache_dir / local_path.name
            # don't use Path.rename here because of cross-device link error
            # https://laminlabs.slack.com/archives/C04A0RMA0SC/p1710259102686969
            shutil.move(
                local_path,  # type: ignore
                local_path_cache,
            )
            logger.important(f"moved local artifact to cache: {local_path_cache}")

        # annotate with external features
        if hasattr(self, "_external_features"):
            external_features = self._external_features
            self.features.set_values(external_features)
        # annotate with internal features based on curator
        if hasattr(self, "_curator"):
            curator = self._curator
            del self._curator
            # just annotates this artifact
            curator.save_artifact()
        if hasattr(self, "_external_features"):
            del self._external_features
        if hasattr(self, "_local_filepath"):
            del self._local_filepath
        self.__dict__.pop("_check_run", None)
        return self


def _update_artifact_keys_with_suffix(artifact: Artifact, suffix: str):
    key = artifact.key
    real_key = artifact._real_key
    if key is not None:
        new_key = PurePosixPath(key).with_suffix(suffix).as_posix()
        artifact.key = new_key
    if real_key is not None:
        artifact._real_key = PurePosixPath(real_key).with_suffix(suffix).as_posix()


def _confirm_artifact_move(source_path_str: str, target_path_str: str) -> bool:
    # ask for confirmation
    # TODO: add a way to disable confirmation
    response = input(
        f"You are about to move artifact from '{source_path_str}' to '{target_path_str}'.\n"
        "Continue? (y/n) "
    )
    if response != "y":
        logger.warning("saving was cancelled")
        return False
    return True


def _handle_non_virtual_key_change_on_save(
    artifact: Artifact, *, old_key: str, new_key: str
) -> bool:
    # _real_key should actually be None here because it goes with virtual key
    source_storage_key = (
        artifact._real_key if artifact._real_key is not None else old_key
    )
    source_path = artifact.storage.path / source_storage_key
    # key was updated, so artifact.path is the new path
    target_path_str = artifact.path.as_posix()
    source_path_str = source_path.as_posix()
    if not _confirm_artifact_move(source_path_str, target_path_str):
        return False
    _safe_move(source_path.fs, source_path_str, target_path_str)
    if artifact._real_key is not None:
        artifact._real_key = new_key
    # Keep tracked values in sync so repeated saves don't trigger another move.
    artifact._original_values["key"] = new_key
    # If key change already applied the suffix transition, skip suffix handling below.
    artifact._original_values["suffix"] = artifact.suffix
    return True


def _handle_suffix_change_on_save(artifact: Artifact) -> bool:
    suffix = artifact.suffix
    # depends on whether key is virtual or real key is present
    source_or_target_path = artifact.path
    source_path_str = source_or_target_path.with_suffix(
        artifact._original_values["suffix"]
    ).as_posix()
    target_path_str = source_or_target_path.with_suffix(suffix).as_posix()
    if not _confirm_artifact_move(source_path_str, target_path_str):
        return False
    # source_path and target_path are on the same filesystem
    _safe_move(source_or_target_path.fs, source_path_str, target_path_str)
    _update_artifact_keys_with_suffix(artifact, suffix)
    # Keep tracked values in sync so consecutive suffix updates on the same
    # in-memory instance trigger a move each time.
    artifact._original_values["suffix"] = suffix
    artifact._original_values["key"] = artifact.key
    return True


def _sorted_sizes(fs: AbstractFileSystem, path: str) -> list[int]:
    objects = fs.find(path, detail=True)
    return sorted(info["size"] for info in objects.values())


def _rm_catch_error(fs: AbstractFileSystem, path: str) -> Exception | None:
    if fs.exists(path):
        try:
            fs.rm(path, recursive=True)
        except Exception as rm_exc:
            return rm_exc
    return None


def _safe_move(fs: AbstractFileSystem, source: str, target: str):
    if fs.exists(target):
        raise FileExistsError(
            f"Cannot move artifact to '{target}' because it already exists."
        )
    logger.important(f"moving artifact from '{source}' to '{target}'")
    try:
        fs.copy(source, target, recursive=True)
    except Exception as e:
        message = "Failed to copy artifact to target storage during transfer."
        cleanup_error = _rm_catch_error(fs, target)
        if cleanup_error is not None:
            message += f" Cleanup of copied target also failed: {cleanup_error}"
        raise RuntimeError(message) from e
    # check that the sizes of the files are the same
    if _sorted_sizes(fs, source) != _sorted_sizes(fs, target):
        message = "Move verification failed: copied artifact does not match source."
        cleanup_error = _rm_catch_error(fs, target)
        if cleanup_error is not None:
            message += " Cleanup of copied target also failed."
        raise RuntimeError(message) from cleanup_error

    try:
        fs.rm(source, recursive=True)
    except Exception as e:
        logger.error(
            f"copying to '{target}' succeeded but failed to remove source '{source}': {e}"
        )


def _move_artifact_to_storage(
    artifact: Artifact,
    storage: Storage,
    access_token: str | None = None,
    ask_to_confirm: bool = False,
) -> bool:
    """Move an artifact's data to another storage location.

    Resolves the source path from ``artifact`` (so ``artifact.storage`` must still
    be the source) and the target path under ``storage``, then copies and removes
    the source. On success, sets ``artifact.storage_id`` to the target.

    Args:
        artifact: Artifact whose data to move; its current storage is the source.
        storage: Target storage location.
        access_token: Optional token for cloud access during the move.
        ask_to_confirm: If ``True``, prompt before moving; cancel returns ``False``.

    Returns:
        ``True`` if the move completed, ``False`` if the user cancelled.
    """
    storage_key = _s().auto_storage_key_from_artifact(artifact)

    source_path = artifact.path
    target_path = storage.path / storage_key

    source_path_str = source_path.as_posix()
    target_path_str = target_path.as_posix()
    if source_path_str == target_path_str:
        raise ValueError("Cannot move to the same path.")

    if ask_to_confirm and not _confirm_artifact_move(source_path_str, target_path_str):
        return False

    fs = fs_for_moving(source_path, target_path, access_token=access_token)
    _safe_move(fs, source_path_str, target_path_str)

    artifact.storage_id = storage.id
    return True


# can't really just call .cache in .load because of double tracking
def _synchronize_cleanup_on_error(
    filepath: UPath, cache_key: str | None = None, **kwargs
) -> UPath:
    try:
        print_progress = kwargs.pop("print_progress", True)
        cache_path = setup_settings.paths.cloud_to_local(
            filepath, cache_key=cache_key, print_progress=print_progress, **kwargs
        )
    except Exception as e:
        if not isinstance(filepath, LocalPathClasses):
            cache_path = setup_settings.paths.cloud_to_local_no_update(
                filepath, cache_key=cache_key
            )
            if cache_path.is_dir():
                shutil.rmtree(cache_path)
            else:
                cache_path.unlink(missing_ok=True)
        raise e
    return cache_path


def _delete_skip_storage(artifact, *args, **kwargs) -> bool:
    # Django returns (deleted_count, {model_label: count}). PostgreSQL RLS can
    # return from DELETE without error while deleting 0 rows; related CASCADE
    # rows can still be counted, so check this model only.
    # Collector.delete() still sets instance.pk = None after collection, even
    # when the count is 0. Restore the pk so the instance still refers to the
    # existing row and can be refreshed, saved, or deleted again.
    pk = artifact.pk
    delete_result = super(SQLRecord, artifact).delete(*args, **kwargs)
    if not delete_result:
        artifact.pk = pk
        return False
    _, deleted_by_type = delete_result
    if deleted_by_type.get(artifact._meta.label, 0) > 0:
        return True
    artifact.pk = pk
    return False


class ArtifactJsonValue(BaseSQLRecord, IsLink, TracksRun):
    id: int = models.BigAutoField(primary_key=True)
    artifact: Artifact = ForeignKey(Artifact, CASCADE, related_name="links_jsonvalue")
    # we follow the lower() case convention rather than snake case for link models
    jsonvalue: JsonValue = ForeignKey(JsonValue, PROTECT, related_name="links_artifact")

    class Meta:
        app_label = "lamindb"
        unique_together = ("artifact", "jsonvalue")


class ArtifactUser(BaseSQLRecord, IsLink, TracksRun):
    id: int = models.BigAutoField(primary_key=True)
    artifact: Artifact = ForeignKey("Artifact", CASCADE, related_name="links_user")
    user: User = ForeignKey(User, PROTECT, related_name="links_artifact")
    feature: Feature | None = ForeignKey(
        Feature, PROTECT, null=True, related_name="links_artifactuser", default=None
    )

    class Meta:
        # can have the same label linked to the same artifact if the feature is
        # different
        app_label = "lamindb"
        constraints = [
            models.UniqueConstraint(
                fields=["artifact", "user", "feature"],
                condition=models.Q(feature__isnull=False),
                name="unique_artifactuser",
            ),
            models.UniqueConstraint(
                fields=["artifact", "user"],
                condition=models.Q(feature__isnull=True),
                name="unique_artifactuser_null_feature",
            ),
        ]


class ArtifactRun(BaseSQLRecord, IsLink, TracksRun):
    id: int = models.BigAutoField(primary_key=True)
    artifact: Artifact = ForeignKey("Artifact", CASCADE, related_name="links_run")
    # consciously choosing CASCADE
    run: Run = ForeignKey(Run, CASCADE, related_name="links_artifact")
    feature: Feature | None = ForeignKey(
        Feature, PROTECT, null=True, related_name="links_artifactrun", default=None
    )

    class Meta:
        # can have the same label linked to the same artifact if the feature is
        # different
        app_label = "lamindb"
        constraints = [
            models.UniqueConstraint(
                fields=["artifact", "run", "feature"],
                condition=models.Q(feature__isnull=False),
                name="unique_artifactrun",
            ),
            models.UniqueConstraint(
                fields=["artifact", "run"],
                condition=models.Q(feature__isnull=True),
                name="unique_artifactrun_null_feature",
            ),
        ]


class ArtifactArtifact(BaseSQLRecord, IsLink, TracksRun):
    id: int = models.BigAutoField(primary_key=True)
    artifact: Artifact = ForeignKey("Artifact", CASCADE, related_name="links_artifact")
    # consciously choosing CASCADE
    value: Artifact = ForeignKey("Artifact", CASCADE, related_name="links_value")
    feature: Feature | None = ForeignKey(
        Feature, PROTECT, null=True, related_name="links_artifactartifact", default=None
    )

    class Meta:
        # can have the same label linked to the same artifact if the feature is
        # different
        app_label = "lamindb"
        constraints = [
            models.UniqueConstraint(
                fields=["artifact", "value", "feature"],
                condition=models.Q(feature__isnull=False),
                name="unique_artifactartifact",
            ),
            models.UniqueConstraint(
                fields=["artifact", "value"],
                condition=models.Q(feature__isnull=True),
                name="unique_artifactartifact_null_feature",
            ),
        ]


# backwards compatibility
track_run_input = track_run_inputs

# privates currently dealt with separately
# mypy: ignore-errors
Artifact._delete_skip_storage = _delete_skip_storage
Artifact.view_lineage = view_lineage
