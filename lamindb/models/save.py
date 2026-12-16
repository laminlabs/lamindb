# ruff: noqa: TC004
from __future__ import annotations

import os
import shutil
import traceback
from collections import defaultdict
from datetime import datetime
from typing import TYPE_CHECKING

from django.db import IntegrityError, connections, transaction
from django.db.models import F
from django.utils.functional import partition
from lamindb_setup import logger
from lamindb_setup.core.upath import LocalPathClasses, UPath

from ..base.utils import concrete_model, get_registry_name
from ..core._settings import settings
from .sqlrecord import (
    UNIQUE_FIELD_NAMES,
    SQLRecord,
    parse_violated_field_from_error_message,
)

if TYPE_CHECKING:
    from collections.abc import Iterable

    from .artifact import Artifact


def _ensure_using_connection(registry: type[SQLRecord], using: str | None) -> None:
    if using is None or using == "default" or using in connections:
        return
    registry.connect(using)


def _prepare_cross_instance_create(record: SQLRecord, using: str | None) -> None:
    if using is None:
        return
    # Unsaved objects may have `_state.db` pinned to "default" by branch/space FKs.
    if not (record._state.adding or record.pk is None) and record._state.db not in {
        None,
        using,
    }:
        raise ValueError(
            "Please use the transfer flow instead: https://docs.lamin.ai/transfer"
        )
    if using == "default":
        return
    if (record._state.adding or record.pk is None) and hasattr(record, "run_id"):
        record.run = None
        record.run_id = None


def save(
    records: Iterable[SQLRecord],
    ignore_conflicts: bool | None = False,
    batch_size: int = 10000,
    using: str | None = None,
) -> None:
    """Bulk save objects.

    This is a much faster than saving a list of objects
    and repeatedly calling `object.save()`.

    Warning:

        Bulk saving neither automatically creates related objects nor updates
        existing records! Use `record.save()` for these use cases.

    Args:
        records: Multiple :class:`~lamindb.models.SQLRecord` objects.
        ignore_conflicts: If `True`, do not error if some records violate a unique or another constraint.
            However, it won't inplace update the id fields of records.
            If you need records with ids, you need to query them from the database.
        batch_size: Number of records to process in each batch.
            Large batch sizes can improve performance but may lead to memory issues.
        using: Database slug for a target database that differs from the default database;
            won't track lineage, do not use for transferring data.

    Examples
    --------

    Save a list of :class:`~lamindb.models.SQLRecord` objects::

        labels = [ln.ULabel(f"Label {i}") for i in range(10)]
        ln.save(labels)

    For a single object, use `object.save()`::

        transform = ln.Transform(key="My pipeline")
        transform.save()

    Update a single existing object::

        transform = ln.Transform.get("0Cb86EZj")
        transform.description = "New description"
        transform.save()

    """
    from .artifact import Artifact

    if isinstance(records, SQLRecord):
        raise ValueError("Please use record.save() if saving a single record.")

    # previously, this was all set based,
    # but models without primary keys aren't hashable
    # we distinguish between artifacts and non-artifacts
    # for artifacts, we want to bulk-upload rather than upload one-by-one
    non_artifacts, artifacts = partition(lambda r: isinstance(r, Artifact), records)
    if non_artifacts:
        for record in non_artifacts:
            _prepare_cross_instance_create(record, using)
        non_artifacts_old, non_artifacts_new = partition(
            lambda r: r._state.adding or r.pk is None, non_artifacts
        )
        bulk_create(
            non_artifacts_new,
            ignore_conflicts=ignore_conflicts,
            batch_size=batch_size,
            using=using,
        )
        if non_artifacts_old:
            bulk_update(non_artifacts_old, batch_size=batch_size, using=using)
        non_artifacts_with_parents = [
            r for r in non_artifacts_new if hasattr(r, "_parents")
        ]
        if len(non_artifacts_with_parents) > 0:
            # this can only happen within bionty right now!!
            # we might extend to core lamindb later
            from bionty.core import add_ontology

            add_ontology(non_artifacts_with_parents)
        records_with_lazy_features = [
            record
            for record in non_artifacts
            if get_registry_name(record) == "Record" and hasattr(record, "_features")
        ]
        if records_with_lazy_features:
            from ._feature_manager import bulk_set_features_in_records

            bulk_set_features_in_records(records_with_lazy_features, using=using)

    if artifacts:
        for record in artifacts:
            _prepare_cross_instance_create(record, using)
        _ensure_using_connection(Artifact, using)
        with transaction.atomic():
            for record in artifacts:
                # will switch to True after the successful upload / saving
                if getattr(record, "_local_filepath", None) is not None and getattr(
                    record, "_to_store", False
                ):
                    _claim_upload_owner(record)
                    record._storage_ongoing = True
                super(Artifact, record).save(using=using)
        store_artifacts(artifacts, using=using)

    # this function returns None as potentially 10k records might be saved
    # refreshing all of them from the DB would mean a severe performance penalty
    # 2nd reason: consistency with Django Model.save(), which also returns None
    return None


def bulk_create(
    records: Iterable[SQLRecord],
    ignore_conflicts: bool | None = False,
    batch_size: int = 10000,
    using: str | None = None,
):
    """Create records in batches for safety and performance.

    Args:
        records: Iterable of SQLRecord objects to create
        ignore_conflicts: Whether to ignore conflicts during creation
        batch_size: Number of records to process in each batch.
        using: Optional database alias used for bulk operations.
    """
    from ..core._secret_redaction import _redact_record

    records_by_orm = defaultdict(list)
    for record in records:
        _redact_record(record)
        records_by_orm[concrete_model(record)].append(record)

    for registry, records_list in records_by_orm.items():
        _ensure_using_connection(registry, using)
        total_records = len(records_list)
        model_name = registry.__name__
        manager = (
            registry.objects.using(using) if using is not None else registry.objects
        )
        if total_records > batch_size:
            logger.important(
                f"starting creation of {total_records} {model_name} records in batches of {batch_size}"
            )

        # Process records in batches
        for i in range(0, len(records_list), batch_size):
            batch = records_list[i : i + batch_size]
            batch_num = (i // batch_size) + 1
            total_batches = (total_records + batch_size - 1) // batch_size

            if total_records > batch_size:
                logger.info(
                    f"processing batch {batch_num}/{total_batches} for {model_name}: {len(batch)} records"
                )
            try:
                manager.bulk_create(batch, ignore_conflicts=ignore_conflicts)
            # handle unique constraint violations due to non-default branches
            except IntegrityError as e:
                error_msg = str(e)
                if any(field in error_msg for field in UNIQUE_FIELD_NAMES) and (
                    "UNIQUE constraint failed" in error_msg
                    or "duplicate key value violates unique constraint" in error_msg
                ):
                    unique_fields = parse_violated_field_from_error_message(error_msg)

                    # Build tuples of unique field values for each record
                    unique_field_values = [
                        tuple(getattr(r, field) for field in unique_fields)
                        for r in batch
                    ]

                    # Build Q objects for multi-field lookup
                    from django.db.models import Q

                    q_objects = Q()
                    for values in unique_field_values:
                        field_kwargs = {
                            unique_fields[i]: values[i]
                            for i in range(len(unique_fields))
                        }
                        q_objects |= Q(**field_kwargs)

                    # Query against non-default branches
                    pre_existing_records_not_main_branch = manager.filter(
                        q_objects
                    ).exclude(branch_id=1)

                    # Get the unique field value tuples that already exist
                    pre_existing_value_tuples = {
                        tuple(getattr(rec, field) for field in unique_fields)
                        for rec in pre_existing_records_not_main_branch
                    }

                    # Records that can be saved normally (not in non-default branches)
                    records_main_branch = [
                        r
                        for r in batch
                        if tuple(getattr(r, field) for field in unique_fields)
                        not in pre_existing_value_tuples
                    ]
                    save(records_main_branch, using=using)

                    # Now move the pre-existing records to the main branch
                    if pre_existing_value_tuples:
                        unique_fields_str = ", ".join(unique_fields)
                        logger.warning(
                            f"some {model_name} records with the same ({unique_fields_str}) already exist in non-default branches - moving them to the default branch"
                        )
                        pre_existing_records_to_move = [
                            r
                            for r in batch
                            if tuple(getattr(r, field) for field in unique_fields)
                            in pre_existing_value_tuples
                        ]
                        for record in pre_existing_records_to_move:
                            if using is None:
                                record.save()
                            else:
                                record.save(using=using)
                else:
                    raise e


def bulk_update(
    records: Iterable[SQLRecord],
    ignore_conflicts: bool | None = False,
    batch_size: int = 10000,
    update_fields: list[str] | None = None,
    using: str | None = None,
):
    """Update records in batches for safety and performance.

    Args:
        records: Iterable of SQLRecord objects to update
        ignore_conflicts: Whether to ignore conflicts during update (currently unused but kept for consistency)
        batch_size: Number of records to process in each batch. If None, processes all at once.
        update_fields: Specific fields to update. If None, updates all fields except created_at and id.
        using: Optional database alias used for bulk operations.
    """
    from ..core._secret_redaction import _redact_record

    records_by_orm = defaultdict(list)
    for record in records:
        _redact_record(record)
        records_by_orm[concrete_model(record)].append(record)

    for registry, records_list in records_by_orm.items():
        _ensure_using_connection(registry, using)
        total_records = len(records_list)
        model_name = registry.__name__
        manager = (
            registry.objects.using(using) if using is not None else registry.objects
        )
        if total_records > batch_size:
            logger.warning(
                f"starting update for {total_records} {model_name} records in batches of {batch_size}"
            )

        field_names = update_fields or [
            field.name
            for field in registry._meta.fields
            if (field.name != "created_at" and field.name != "id")
        ]

        # Process records in batches
        for i in range(0, len(records_list), batch_size):
            batch = records_list[i : i + batch_size]
            batch_num = (i // batch_size) + 1
            total_batches = (total_records + batch_size - 1) // batch_size

            if total_records > batch_size:
                logger.info(
                    f"processing batch {batch_num}/{total_batches} for {model_name}: {len(batch)} records"
                )
            manager.bulk_update(batch, field_names)


# This is also used within Artifact.save()
def check_and_attempt_upload(
    artifact: Artifact,
    using: str | None = None,
    access_token: str | None = None,
    print_progress: bool = True,
    **kwargs,
) -> Exception | None:
    # kwargs are propagated to .upload_from in the end
    # if Artifact object is either newly instantiated or replace() was called on
    # a local env it will have a _local_filepath and needs to be uploaded
    if getattr(artifact, "_local_filepath", None) is not None:
        try:
            storage_path, cache_path = upload_artifact(
                artifact,
                using,
                access_token=access_token,
                print_progress=print_progress,
                **kwargs,
            )
        except Exception as exception:
            logger.warning(f"could not upload artifact: {artifact}")
            # clear dangling storages if we were actually uploading or saving
            if getattr(artifact, "_to_store", False):
                # avoid root-level import of core.storage module
                from ..core.storage import paths

                artifact._clear_storagekey = paths.auto_storage_key_from_artifact(
                    artifact
                )  # type: ignore
            return exception
        # copies (if on-disk) or moves the temporary file (if in-memory) to the cache
        if os.getenv("LAMINDB_MULTI_INSTANCE") is None:
            # this happens only after the actual upload was performed
            # we avoid failing here in case any problems happen in copy_or_move_to_cache
            # because the cache copying or cleanup is not absolutely necessary
            try:
                copy_or_move_to_cache(artifact, storage_path, cache_path)
            except Exception as e:
                if not str(e).startswith(
                    "[WinError 32] The process cannot access the file "
                    "because it is being used by another process"
                ):
                    # ignore WinError 32 error, this just means that the file is still open on save
                    # it is saved at this point, so not a big deal if copy or move to cache fails
                    # this mostly happens for run logs
                    # just ignore without a warning
                    logger.warning(f"A problem with cache on saving: {e}")
        # after successful upload, we should remove the attribute so that another call
        # call to save won't upload again, the user should call replace() then
        del artifact._local_filepath
    # returning None means proceed (either success or no action needed)
    return None


def copy_or_move_to_cache(
    artifact: Artifact, storage_path: UPath, cache_path: UPath | None
):
    local_path = artifact._local_filepath

    # in-memory cases
    if local_path is None or not local_path.exists():
        return None

    local_path = local_path.resolve()
    is_dir = local_path.is_dir()
    cache_dir = settings.cache_dir

    # just delete from the cache dir if storage_path is local
    if cache_path is None:
        if (
            local_path.as_posix() != storage_path.as_posix()
            and cache_dir in local_path.parents
        ):
            if is_dir:
                shutil.rmtree(local_path)
            else:
                local_path.unlink()
        return None
    # non-local storage_path further
    if local_path != cache_path:
        if cache_path.exists():
            logger.important_hint(
                f"replacing the existing cache path {cache_path.as_posix()}"
            )
            if cache_path.is_dir():
                shutil.rmtree(cache_path)
            else:
                cache_path.unlink()
        else:
            cache_path.parent.mkdir(parents=True, exist_ok=True)
        if cache_dir in local_path.parents:
            local_path.replace(cache_path)
        else:
            if is_dir:
                shutil.copytree(local_path, cache_path)
            else:
                shutil.copy(local_path, cache_path)
    # make sure that the cached version is older than the cloud one
    mts = datetime.now().timestamp() + 1.0
    if is_dir:
        files = (file for file in cache_path.rglob("*") if file.is_file())
        for file in files:
            os.utime(file, times=(mts, mts))
    else:
        os.utime(cache_path, times=(mts, mts))


def _replace_cache(source: UPath, dest: UPath) -> None:
    """Move a version-specific cache onto the virtual-key path."""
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


def _install_virtual_key_cache(artifact, using: str | None) -> None:
    """Publish the pending cache at the virtual key after the version is latest."""
    if not (getattr(artifact, "_key_is_virtual", False) and artifact.key is not None):
        return
    from ..core.storage import paths

    storage_key = paths.auto_storage_key_from_artifact(artifact)
    storage_path, storage_settings = paths.attempt_accessing_path(
        artifact, storage_key, using=using
    )
    if isinstance(storage_path, LocalPathClasses):
        return
    uid_cache = storage_settings.cloud_to_local_no_update(storage_path)
    key_cache = storage_settings.cloud_to_local_no_update(
        storage_path,
        cache_key=paths._cache_key_from_artifact_storage(artifact, storage_settings),
    )
    if uid_cache == key_cache or not uid_cache.exists():
        return
    try:
        _replace_cache(uid_cache, key_cache)
    except Exception as error:
        logger.warning(f"A problem with cache on saving: {error}")


def _version_suffix_value(uid: str) -> int:
    from lamindb_setup.core.base62 import decode as base62_to_int

    return base62_to_int(uid[-4:])


def _upload_finished(record) -> bool:
    aux = record._aux or {}
    return aux.get("so") != 1 and aux.get("pl") != 1


def _lock_version_family(artifact, using: str | None) -> None:
    """Block other publishers in this version family until this transaction ends."""
    manager = artifact.__class__.objects
    if using is not None:
        manager = manager.using(using)
    family = manager.filter(
        uid__startswith=artifact.stem_uid, branch_id=artifact.branch_id
    )
    connection = connections[using or artifact._state.db or "default"]
    if connection.vendor == "postgresql":
        list(family.select_for_update())
        return
    # SQLite ignores SELECT FOR UPDATE. A write on one family row takes the
    # database lock; the caller re-reads heads after this returns.
    anchor_pk = family.order_by("pk").values_list("pk", flat=True).first()
    if anchor_pk is not None:
        family.filter(pk=anchor_pk).update(is_locked=F("is_locked"))


def _clear_finished_upload(artifact) -> None:
    """Drop the in-progress flags once the upload has been published or abandoned."""
    aux = dict(artifact._aux or {})
    aux.pop("so", None)
    aux.pop("pl", None)
    aux.pop("ow", None)
    artifact._aux = aux or None
    artifact._upload_owner = None


def _claim_upload_owner(artifact) -> None:
    """Record which writer is uploading this artifact.

    A new row gets a fresh token. A retry keeps the token already stored on it.
    """
    from uuid import uuid4

    aux = {} if artifact._aux is None else dict(artifact._aux)
    if artifact._state.adding or not aux.get("ow"):
        aux["ow"] = getattr(artifact, "_upload_owner", None) or uuid4().hex
    artifact._upload_owner = aux["ow"]
    artifact._aux = aux


def _stored_pending_upload(artifact) -> bool:
    """The file is already stored and publication still has to run."""
    if not (artifact._aux and artifact._aux.get("pl") == 1):
        return False
    if getattr(artifact, "_local_filepath", None) is not None:
        return False
    try:
        return artifact.path.exists()
    except OSError:
        return False


def _finish_artifact_storage(artifact, **kwargs) -> None:
    """Clear the in-progress upload flag and publish a deferred version.

    A new artifact is inserted with `is_latest=False` while its file is still
    uploading. `_aux["pl"]` asks for that flag to be set once the upload works.
    Publication of one version family is serialized. A version that finishes
    after a newer one stays unpublished, so an older completion cannot become
    the latest.
    """
    from .artifact import Artifact

    pending_latest = bool(artifact._aux and artifact._aux.get("pl") == 1)
    if not pending_latest:
        _clear_finished_upload(artifact)
        super(Artifact, artifact).save(**kwargs)
        return

    using = kwargs.get("using", None)
    revises = getattr(artifact, "_revises", None)
    atomic_kwargs = {} if using is None else {"using": using}
    with transaction.atomic(**atomic_kwargs):
        _lock_version_family(artifact, using)
        manager = artifact.__class__.objects
        if using is not None:
            manager = manager.using(using)
        members = list(
            manager.filter(
                uid__startswith=artifact.stem_uid, branch_id=artifact.branch_id
            )
        )
        self_rank = _version_suffix_value(artifact.uid)
        newer_is_published = any(
            member.pk != artifact.pk
            and _upload_finished(member)
            and _version_suffix_value(member.uid) > self_rank
            for member in members
        )
        if not newer_is_published:
            for head in members:
                if head.pk == artifact.pk or not head.is_latest:
                    continue
                target = (
                    revises if revises is not None and head.pk == revises.pk else head
                )
                target.is_latest = False
                target._revises = None
                if using is None:
                    target.save()
                else:
                    target.save(using=using)
        _clear_finished_upload(artifact)
        artifact._revises = None
        artifact.is_latest = not newer_is_published
        super(Artifact, artifact).save(**kwargs)
    if artifact.is_latest:
        _install_virtual_key_cache(artifact, using)


# This is also used within Artifact.save()
def check_and_attempt_clearing(
    artifact: Artifact,
    raise_file_not_found_error: bool = True,
    using: str | None = None,
) -> Exception | None:
    # this is a clean-up operation after replace() was called
    # or if there was an exception during upload
    if hasattr(artifact, "_clear_storagekey"):
        try:
            if artifact._clear_storagekey is not None:  # type: ignore
                # avoid root-level import of core.storage module
                from ..core.storage import paths

                delete_msg = paths.delete_storage_using(
                    artifact,
                    artifact._clear_storagekey,  # type: ignore
                    raise_file_not_found_error=raise_file_not_found_error,
                    using=using,
                )
                if delete_msg != "did-not-delete":
                    logger.success(
                        f"deleted stale object at storage key {artifact._clear_storagekey}"  # type: ignore
                    )
                artifact._clear_storagekey = None  # type: ignore
        except Exception as exception:
            return exception
    # returning None means proceed (either success or no action needed)
    return None


def store_artifacts(artifacts: Iterable[Artifact], using: str | None = None) -> None:
    """Upload artifacts in a list of database-committed artifacts to storage.

    If any upload fails, subsequent artifacts are cleaned up from the DB.
    """
    exception: Exception | None = None
    # because uploads might fail, we need to maintain a new list of the succeeded uploads
    stored_artifacts = []

    # upload new local artifacts
    for artifact in artifacts:
        # failure here sets ._clear_storagekey
        # for cleanup below
        exception = check_and_attempt_upload(artifact, using)
        if exception is not None:
            break

        stored_artifacts += [artifact]
        # update to show successful saving
        # only update if _storage_ongoing was set to True before
        # this should be a single transaction for the updates of all the artifacts
        # but then it would just abort all artifacts, even those successfully stored before
        # TODO: there should also be some kind of exception handling here
        # but this requires refactoring
        if artifact._storage_ongoing:
            # each publish is a separate transaction below
            _finish_artifact_storage(artifact, using=using)
        # if check_and_attempt_upload was successful
        # then this can have only ._clear_storagekey from .replace
        exception = check_and_attempt_clearing(
            artifact, raise_file_not_found_error=True, using=using
        )
        if exception is not None:
            logger.warning(f"clean up of {artifact._clear_storagekey} failed")  # type: ignore
            break
        artifact.__dict__.pop("_check_run", None)

    if exception is not None:
        # clean up metadata for artifacts not uploaded to storage
        with transaction.atomic():
            for artifact in artifacts:
                if artifact not in stored_artifacts:
                    artifact._delete_skip_storage(using=using)
                    # clean up storage after failure in check_and_attempt_upload
                    exception_clear = check_and_attempt_clearing(
                        artifact, raise_file_not_found_error=False, using=using
                    )
                    if exception_clear is not None:
                        logger.warning(
                            f"clean up of {artifact._clear_storagekey} after the upload error failed"  # type: ignore
                        )
        error_message = prepare_error_message(artifacts, stored_artifacts, exception)
        # this is bad because we're losing the original traceback
        # needs to be refactored - also, the orginal error should be raised
        raise RuntimeError(error_message)
    return None


def prepare_error_message(records, stored_artifacts, exception) -> str:
    if len(stored_artifacts) == 0:
        error_message = (
            "No entries were uploaded or committed"
            " to the database. See error message:\n\n"
        )
    else:
        error_message = (
            "The following entries have been"
            " successfully uploaded and committed to the database:\n"
        )
        for record in stored_artifacts:
            error_message += (
                f"- {', '.join(record.__repr__().split(', ')[:3]) + ', ...)'}\n"
            )
        error_message += "\nSee error message:\n\n"
    error_message += f"{str(exception)}\n\n{traceback.format_exc()}"
    return error_message


def upload_artifact(
    artifact,
    using: str | None = None,
    access_token: str | None = None,
    print_progress: bool = True,
    **kwargs,
) -> tuple[UPath, UPath | None]:
    """Store and add file and its linked entries."""
    # kwargs are propagated to .upload_from in the end
    # can't currently use  filepath_from_artifact here because it resolves to ._local_filepath
    # avoid root-level import of core.storage module
    from ..core.storage import paths

    storage_key = paths.auto_storage_key_from_artifact(artifact)
    storage_path, storage_settings = paths.attempt_accessing_path(
        artifact, storage_key, using=using, access_token=access_token
    )
    if getattr(artifact, "_to_store", False):
        logger.save(f"storing artifact '{artifact.uid}' at '{storage_path}'")
        paths.store_file_or_folder(
            artifact._local_filepath,
            storage_path,
            print_progress=print_progress,
            **kwargs,
        )

    if isinstance(storage_path, LocalPathClasses):
        cache_path = None
    else:
        cache_key = paths._cache_key_from_artifact_storage(artifact, storage_settings)
        cache_path = storage_settings.cloud_to_local_no_update(
            storage_path, cache_key=cache_key
        )

    return storage_path, cache_path
