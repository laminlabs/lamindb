from __future__ import annotations

from typing import TYPE_CHECKING, Any

from django.db import transaction
from lamindb_setup import logger
from lamindb_setup import settings as setup_settings
from lamindb_setup.core.upath import LocalPathClasses

from lamindb.errors import IntegrityError

from ._is_versioned import create_uid

if TYPE_CHECKING:
    from polars import LazyFrame
    from upath import UPath

    from .artifact import Artifact
    from .query_set import QuerySet
    from .schema import Schema


class StreamedLazyArtifact:
    """Managed lazy writes with in-memory UID allocation, not reservations."""

    def __init__(
        self,
        *,
        key: str | None,
        frame: LazyFrame,
        schema: Schema | None,
        suffix: str = ".parquet",
        parquet_kwargs: dict[str, Any] | None = None,
        csv_kwargs: dict[str, Any] | None = None,
        streaming_unique_backend: str = "auto",
        **kwargs,
    ):
        from .artifact import Artifact
        from .sqlrecord import check_key, get_current_branch

        if key is not None:
            check_key(key)
        if kwargs.pop("key_is_virtual", True) is not True:
            raise ValueError("Streamed lazy artifacts require virtual keys.")
        allowed = {
            "description",
            "run",
            "revises",
            "storage",
            "branch",
            "version_tag",
            "features",
            "otype",
            "kind",
        }
        unsupported = set(kwargs) - allowed
        if unsupported:
            raise ValueError(f"Unsupported streaming arguments: {sorted(unsupported)}")
        storage = kwargs.pop("storage", None)
        if storage is None:
            if (
                setup_settings.instance.keep_artifacts_local
                and setup_settings.instance._local_storage is not None
            ):
                storage = setup_settings.instance.local_storage.record
            else:
                storage = setup_settings.storage.record
            from lamindb import context

            space = context.space or setup_settings.space
            if space is not None and space.id != storage.space_id:
                raise ValueError(
                    "Pass storage in the active space explicitly for streaming."
                )
        if storage._state.db not in {None, "default"}:
            raise ValueError("Streaming supports the current database only.")
        if storage.instance_uid != setup_settings.instance.uid:
            raise ValueError("Streaming requires storage managed by this instance.")
        self._root = storage.path
        if not isinstance(self._root, LocalPathClasses) and self._root.protocol != "s3":
            raise ValueError("Streaming supports local and S3 storage only.")
        self._storage = storage
        self._branch = kwargs.pop("branch", None) or get_current_branch()
        self._key = key
        self._kwargs = kwargs
        self._result: Artifact | None = None
        self._metadata_ready = False
        self._cleanup_pending = False
        self._frame = frame
        self._schema = schema
        self._suffix = suffix
        self._streaming_unique_backend = streaming_unique_backend
        self._sink_options = dict(
            (csv_kwargs if suffix in {".csv", ".tsv"} else parquet_kwargs) or {}
        )
        if suffix == ".tsv":
            self._sink_options.setdefault("separator", "\t")
        self._sink_complete = False
        self._sink_failed = False
        if self._sink_options.get("lazy") or "path" in self._sink_options:
            raise ValueError("The sink must execute at the managed path.")
        if (
            self._root.protocol == "s3"
            and {
                "storage_options",
                "credential_provider",
            }
            & self._sink_options.keys()
        ):
            raise ValueError(
                "S3 streaming uses the managed storage credentials; do not override "
                "storage_options or credential_provider."
            )
        if schema is not None and schema.index is not None:
            raise ValueError(
                "Dataframe indexes are not supported for LazyFrame streaming."
            )
        if (
            suffix == ".parquet"
            and schema is not None
            and {
                "field_overwrites",
                "arrow_schema",
            }
            & self._sink_options.keys()
        ):
            raise ValueError(
                "Schema-validated streaming does not support Parquet field or "
                "Arrow schema overrides."
            )
        if schema is not None and self._sink_options.get("maintain_order") is False:
            raise ValueError("Schema validation requires maintain_order=True.")
        revises = kwargs.get("revises")
        if revises is not None and (
            not isinstance(revises, Artifact)
            or revises.pk is None
            or revises.storage_id != storage.id
            or revises.key != key
            or revises._state.db not in {None, "default"}
        ):
            raise ValueError(
                "revises must be a saved artifact in this database "
                "with the same storage and key."
            )
        if transaction.get_connection().in_atomic_block:
            raise ValueError(
                "Create streamed lazy artifacts outside an existing database transaction."
            )
        self._allocate_path()

    def _head(self) -> Artifact | None:
        records = self._artifact_records()
        if self._key is None:
            revises = self._kwargs.get("revises")
            if revises is None:
                return None
            records = records.filter(uid__startswith=revises.stem_uid)
        heads = records.filter(is_latest=True)
        head = (
            heads.filter(branch=self._branch).order_by("-created_at", "-id").first()
            or heads.order_by("-created_at", "-id").first()
        )
        if head is None and records.exists():
            raise IntegrityError(
                f"Artifacts exist for {self._key!r}, but none is a latest version."
            )
        return head

    def _artifact_records(self) -> QuerySet:
        from .artifact import Artifact

        return Artifact.objects.filter(storage=self._storage, key=self._key).exclude(
            branch_id=-1
        )

    def _make_artifact(
        self,
        uid: str,
        path: UPath,
        revises: Artifact | None,
        stats: dict[str, Any],
    ) -> Artifact:
        from .artifact import Artifact

        options = {k: v for k, v in self._kwargs.items() if k != "revises"}
        options.setdefault("otype", "DataFrame")
        options.setdefault("kind", "dataset")
        artifact = Artifact(
            path,
            key=self._key,
            storage=self._storage,
            space=self._storage.space,
            branch=self._branch,
            revises=revises,
            overwrite_versions=self._suffix == ".lance",
            _is_internal_call=True,
            skip_check_exists=True,
            skip_hash_lookup=True,
            _stats=stats,
            **options,
        )
        if artifact.uid != uid:
            raise IntegrityError("Managed destination does not match artifact UID.")
        artifact._refresh_revises_if_stale = False
        return artifact

    def _allocate_path(self) -> None:
        from lamindb.core.storage.paths import auto_storage_key_from_artifact_uid

        head = self._head()
        explicit_revises = self._kwargs.get("revises")
        if (
            explicit_revises is not None
            and head is not None
            and explicit_revises.stem_uid != head.stem_uid
        ):
            raise IntegrityError(
                "revises does not belong to the current key's version family."
            )
        revises = head or explicit_revises
        if self._suffix == ".lance" and revises is not None:
            raise ValueError(
                "Streaming a new Lance dataframe over an existing version is "
                "not supported: its directory is shared by published versions."
            )
        uid = create_uid(revises=revises, version_tag=self._kwargs.get("version_tag"))
        path = self._root / auto_storage_key_from_artifact_uid(
            uid, self._suffix, single_path_across_versions=self._suffix == ".lance"
        )
        self._baseline_uid = revises.uid if revises is not None else None
        self._artifact = self._make_artifact(uid, path, revises, {})
        self._uid = uid
        self.path: UPath = path

    def _read_metadata(self) -> None:
        path = self.path
        if self._suffix == ".lance":
            from lamindb.core.storage._lance import _directory_size

            size, n_files = _directory_size(path)
            self._artifact.n_files = n_files
            hash_value, hash_type = None, None
        elif isinstance(path, LocalPathClasses):
            size, hash_value, hash_type = path.stat().st_size, None, None
        else:
            from lamindb_setup.core.upath import get_stat_file_cloud

            size, hash_value, hash_type = get_stat_file_cloud(
                path.stat().as_info(), protocol=path.protocol
            )
        self._artifact.size = size
        self._artifact.hash = hash_value
        self._artifact._hash_type = hash_type
        self._artifact.n_observations = getattr(self, "_validated_rows", None)
        self._metadata_ready = True

    def _sink(self) -> None:
        if self.path.exists():
            raise IntegrityError(
                f"Streaming destination already exists at {self.path}; "
                "refusing to overwrite it. Writers must be serialized."
            )
        options = dict(self._sink_options)
        if self.path.protocol == "s3" and self._suffix != ".lance":
            from lamindb.core.storage._polars_lazy_df import _polars_options

            for name, value in _polars_options(self.path).items():
                if name == "storage_options":
                    value = {
                        key: str(item).lower() if isinstance(item, bool) else item
                        for key, item in value.items()
                    }
                options.setdefault(name, value)
        existing_uploads = (
            self._multipart_uploads()
            if self.path.protocol == "s3" and self._suffix != ".lance"
            else set()
        )
        existing_lance_uploads = (
            self._lance_multipart_uploads()
            if self.path.protocol == "s3" and self._suffix == ".lance"
            else set()
        )
        if existing_uploads or existing_lance_uploads:
            raise IntegrityError(
                f"An unfinished multipart upload already exists at {self.path}; "
                "writers must be serialized."
            )
        try:
            if isinstance(self.path, LocalPathClasses):
                self.path.parent.mkdir(parents=True, exist_ok=True)
            if self._suffix == ".lance":
                self._sink_lance()
            elif self._schema is None:
                sink = (
                    self._frame.sink_csv
                    if self._suffix in {".csv", ".tsv"}
                    else self._frame.sink_parquet
                )
                sink(self.path.as_posix(), **options)
            else:
                self._sink_validated(options)
            self._sink_complete = True
        except BaseException as error:
            self._sink_failed = True
            try:
                try:
                    if self.path.protocol == "s3" and self._suffix != ".lance":
                        self._abort_uploads(existing_uploads)
                    elif self.path.protocol == "s3":
                        self._abort_lance_uploads(existing_lance_uploads)
                finally:
                    self._cleanup()
            except Exception as cleanup_error:
                if not isinstance(error, KeyboardInterrupt):
                    raise
                logger.error(f"Streaming cleanup failed: {cleanup_error}")
                error.add_note(f"Streaming cleanup failed: {cleanup_error}")
            raise

    def _sink_validated(self, options: dict[str, Any]) -> None:
        import polars as pl
        from packaging.version import Version

        if Version(pl.__version__) < Version("1.34.0") or not hasattr(
            self._frame, "collect_batches"
        ):
            raise RuntimeError(
                "Schema-validated LazyFrame streaming requires a Polars version "
                ">= 1.34.0 with LazyFrame.collect_batches()."
            )
        from polars.io.plugins import register_io_source

        from lamindb.curators._streaming_validation import _StreamingValidator

        validator = _StreamingValidator(self._schema, self._streaming_unique_backend)
        batches = iter(self._frame.collect_batches(maintain_order=True))
        validated_batches = None
        try:
            first = next(batches, None)
            if first is None:
                first = pl.DataFrame(schema=self._frame.collect_schema())
            first = validator.validate(first)
            validated_batches = validator.validated_batches(batches)
            exhausted = False
            source_error = None

            def source(with_columns, predicate, n_rows, batch_size):
                nonlocal exhausted, source_error
                try:
                    if (
                        with_columns is not None
                        or predicate is not None
                        or n_rows is not None
                    ):
                        raise RuntimeError(
                            "Pushdown into validated streaming is not supported."
                        )
                    yield first
                    yield from validated_batches
                    exhausted = True
                except (Exception, KeyboardInterrupt) as error:
                    source_error = error
                    raise

            try:
                frame = register_io_source(
                    source, schema=first.schema, validate_schema=True
                )
                sink = (
                    frame.sink_csv
                    if self._suffix in {".csv", ".tsv"}
                    else frame.sink_parquet
                )
                sink(self.path.as_posix(), **options)
            except (Exception, KeyboardInterrupt) as error:
                if source_error is not None:
                    raise source_error from error
                raise
            if not exhausted:
                raise RuntimeError("Validated source was not consumed completely.")
            self._validated_rows = validator.rows
            self._batch_curator = validator.curator
        finally:
            if validated_batches is not None:
                validated_batches.close()
            # Polars 1.34 cancels its producer in the batch iterator destructor.
            close = getattr(batches, "close", None)
            if close is not None:
                close()
            batches = None

    def _sink_lance(self) -> None:
        import polars as pl
        import pyarrow as pa
        from packaging.version import Version

        from lamindb.core.storage._lance import (
            import_lancedb,
            lance_storage_options,
            set_lance_version,
            warn_lance_sorted_snapshot,
        )

        warn_lance_sorted_snapshot(self._schema)
        if Version(pl.__version__) < Version("1.34.0") or not hasattr(
            self._frame, "collect_batches"
        ):
            raise RuntimeError("Lance streaming requires Polars >= 1.34.0.")
        validator = None
        if self._schema is not None:
            from lamindb.curators._streaming_validation import _StreamingValidator

            validator = _StreamingValidator(
                self._schema, self._streaming_unique_backend
            )
        batches = iter(self._frame.collect_batches(maintain_order=True))
        validated_batches = None
        try:
            first = next(batches, None)
            if first is None:
                first = pl.DataFrame(schema=self._frame.collect_schema())
            if validator is not None:
                first = validator.validate(first)
                validated_batches = validator.validated_batches(batches)
            first_arrow = first.to_arrow()
            source_error = None
            exhausted = False

            def arrow_batches():
                nonlocal source_error, exhausted
                remaining = None
                try:
                    yield from first_arrow.to_batches()
                    remaining = validated_batches if validator is not None else batches
                    for batch in remaining:
                        yield from batch.to_arrow().to_batches()
                    exhausted = True
                except (Exception, KeyboardInterrupt) as error:
                    source_error = error
                    raise
                finally:
                    remaining = None

            arrow_source = arrow_batches()
            reader = pa.RecordBatchReader.from_batches(first_arrow.schema, arrow_source)
            storage_options = lance_storage_options(self.path)
            connection_options = (
                {"storage_options": storage_options} if storage_options else {}
            )
            database = import_lancedb().connect(
                self.path.parent.as_posix(), **connection_options
            )
            try:
                try:
                    table = database.create_table(self.path.stem, reader, mode="create")
                finally:
                    reader.close()
                    arrow_source.close()
            except (Exception, KeyboardInterrupt) as error:
                if source_error is not None:
                    raise source_error from error
                raise
            if not exhausted:
                raise RuntimeError("Validated source was not consumed completely.")
            set_lance_version(self._artifact, int(table.version))
            if validator is not None:
                self._validated_rows = validator.rows
                self._batch_curator = validator.curator
        finally:
            if validated_batches is not None:
                validated_batches.close()
            close = getattr(batches, "close", None)
            if close is not None:
                close()
            batches = None

    def _multipart_uploads(self) -> set[str]:
        fs = self.path.fs
        bucket, key, _ = fs.split_path(self.path.as_posix())
        marker = {}
        uploads = set()
        while True:
            response = fs.call_s3(
                "list_multipart_uploads", Bucket=bucket, Prefix=key, **marker
            )
            uploads.update(
                item["UploadId"]
                for item in response.get("Uploads", [])
                if item["Key"] == key
            )
            if not response.get("IsTruncated"):
                return uploads
            marker = {
                "KeyMarker": response["NextKeyMarker"],
                "UploadIdMarker": response["NextUploadIdMarker"],
            }

    def _abort_uploads(self, existing: set[str]) -> None:
        fs = self.path.fs
        bucket, key, _ = fs.split_path(self.path.as_posix())
        for upload_id in self._multipart_uploads() - existing:
            self._abort_multipart_upload(bucket, key, upload_id, self.path)

    def _abort_multipart_upload(
        self, bucket: str, key: str, upload_id: str, location: Any
    ) -> None:
        arguments = {"Bucket": bucket, "Key": key, "UploadId": upload_id}
        for _ in range(3):
            try:
                self.path.fs.call_s3("abort_multipart_upload", **arguments)
                parts = self.path.fs.call_s3("list_parts", **arguments)
            except FileNotFoundError as error:
                response = getattr(error.__cause__, "response", {})
                if response.get("Error", {}).get("Code") == "NoSuchUpload":
                    break
                raise
            if not parts.get("Parts"):
                break
        else:
            raise RuntimeError(
                f"Multipart upload {upload_id} at {location} still has parts "
                "after repeated aborts."
            )

    def _lance_multipart_uploads(self) -> set[tuple[str, str]]:
        fs = self.path.fs
        bucket, key, _ = fs.split_path(self.path.as_posix())
        prefix = key.rstrip("/") + "/"
        marker = {}
        uploads = set()
        while True:
            response = fs.call_s3(
                "list_multipart_uploads", Bucket=bucket, Prefix=prefix, **marker
            )
            uploads.update(
                (item["Key"], item["UploadId"])
                for item in response.get("Uploads", [])
                if item["Key"].startswith(prefix)
            )
            if not response.get("IsTruncated"):
                return uploads
            marker = {
                "KeyMarker": response["NextKeyMarker"],
                "UploadIdMarker": response["NextUploadIdMarker"],
            }

    def _abort_lance_uploads(self, existing: set[tuple[str, str]]) -> None:
        fs = self.path.fs
        bucket, _, _ = fs.split_path(self.path.as_posix())
        for key, upload_id in self._lance_multipart_uploads() - existing:
            self._abort_multipart_upload(bucket, key, upload_id, key)

    def save(self) -> Artifact:
        """Write and publish the file without staging or renaming it."""
        if self._result is not None:
            if self._cleanup_pending:
                self._cleanup()
                self._cleanup_pending = False
            return self._result
        if transaction.get_connection().in_atomic_block:
            raise ValueError(
                "Streaming save must run outside an existing database transaction."
            )
        if self._sink_failed:
            raise ValueError("The sink failed; start a new write.")
        if (
            self._artifact.uid != self._uid
            or self._artifact.key != self._key
            or self._artifact.storage_id != self._storage.id
            or self._artifact.branch_id != self._branch.id
            or self._artifact.schema_id
            != (self._schema.id if self._schema is not None else None)
        ):
            raise ValueError(
                "Cannot change the UID, key, storage, branch, or schema of a "
                "pending streamed artifact; create a new artifact instead."
            )
        if self._artifact.__class__.objects.filter(uid=self._uid).exists():
            raise IntegrityError(
                f"The streaming UID {self._uid} was published by another writer; "
                "refusing to finalize or remove its object. Writers must be serialized."
            )
        try:
            if not self._sink_complete:
                head = self._head()
                if (head.uid if head is not None else None) != self._baseline_uid:
                    raise IntegrityError(
                        f"A different version of {self._key!r} was published before "
                        "streaming. Start a new write to revise the current head."
                    )
                if self._schema is not None:
                    from lamindb.curators.core import (
                        validate_external_features,
                        validate_external_schema,
                    )
                    from lamindb.models.schema import external_slot_schema

                    external_schema = external_slot_schema(self._schema)
                    if external_schema is not None:
                        validate_external_schema(external_schema)
                        validate_external_features(
                            self._schema,
                            getattr(self._artifact, "_external_features", None),
                        )
                self._sink()
            return self._publish()
        except BaseException as error:
            if self._result is None and self._sink_complete and not self._sink_failed:
                self._sink_failed = True
                try:
                    if not self._artifact.__class__.objects.filter(
                        uid=self._uid
                    ).exists():
                        self._artifact._streaming_writer = self
                        self._cleanup()
                except Exception as cleanup_error:
                    if not isinstance(error, KeyboardInterrupt):
                        raise
                    logger.error(f"Streaming cleanup failed: {cleanup_error}")
                    error.add_note(f"Streaming cleanup failed: {cleanup_error}")
            raise

    def _publish(self) -> Artifact:
        if not self._metadata_ready:
            self._read_metadata()
        with transaction.atomic():
            match = None
            if self._artifact.hash is not None:
                match = (
                    self._artifact_records()
                    .filter(
                        hash=self._artifact.hash,
                        _hash_type=self._artifact._hash_type,
                        size=self._artifact.size,
                    )
                    .order_by("-created_at", "-id")
                    .first()
                )
            if match is not None:
                if self._schema is not None and match.schema_id != self._schema.id:
                    match.schema = self._schema
                    match.save(update_fields=["schema"])
                external_features = getattr(self._artifact, "_external_features", None)
                if external_features is not None:
                    match.features.set_values(external_features)
                result = match
                duplicate = True
            else:
                head = self._head()
                if (head.uid if head is not None else None) != self._baseline_uid:
                    raise IntegrityError(
                        f"A different version of {self._key!r} was published during "
                        "streaming. Start a new write to revise the current head."
                    )
                artifact = self._artifact
                artifact.schema = self._schema
                pending = getattr(artifact, "_streaming_writer", None)
                if pending is not None:
                    del artifact._streaming_writer
                try:
                    result = artifact.save()
                except BaseException:
                    if pending is not None:
                        artifact._streaming_writer = pending
                    raise
                if result.uid != self._uid:
                    raise IntegrityError(
                        "Finalization changed the streaming artifact UID."
                    )
                duplicate = False
            if self._schema is not None:
                from lamindb.curators.core import DataFrameCurator, annotate_artifact

                curator = DataFrameCurator(self._frame, self._schema)
                curator._slots["columns"] = self._batch_curator
                annotate_artifact(
                    result,
                    curator=curator,
                    cat_vectors=self._batch_curator.cat._cat_vectors,
                )
        self._result = result
        if duplicate:
            self._cleanup_pending = True
            self._cleanup()
            self._cleanup_pending = False
        return result

    def _cleanup(self) -> None:
        if self._artifact.__class__.objects.filter(uid=self._uid).exists():
            raise ValueError(
                "Cannot remove an object belonging to a published artifact."
            )
        try:
            if self._suffix == ".lance" and self.path.exists():
                if isinstance(self.path, LocalPathClasses):
                    import shutil

                    shutil.rmtree(self.path)
                else:
                    self.path.fs.rm(self.path.as_posix(), recursive=True)
            elif self._suffix != ".lance":
                self.path.unlink(missing_ok=True)
        except Exception:
            logger.error(
                f"Could not remove redundant or abandoned streaming object at "
                f"{self.path}; remove it manually after verifying ownership."
            )
            raise
