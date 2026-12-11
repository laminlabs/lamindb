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
        schema: Schema,
        parquet_kwargs: dict[str, Any] | None = None,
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
        self._streaming_unique_backend = streaming_unique_backend
        self._sink_options = dict(parquet_kwargs or {})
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
        if schema.index is not None:
            raise ValueError(
                "Dataframe indexes are not supported for LazyFrame streaming."
            )
        if {"field_overwrites", "arrow_schema"} & self._sink_options.keys():
            raise ValueError(
                "Schema-validated streaming does not support Parquet field or "
                "Arrow schema overrides."
            )
        if self._sink_options.get("maintain_order") is False:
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
            overwrite_versions=False,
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
        uid = create_uid(revises=revises, version_tag=self._kwargs.get("version_tag"))
        path = self._root / auto_storage_key_from_artifact_uid(
            uid, ".parquet", single_path_across_versions=False
        )
        if path.exists():
            raise IntegrityError(
                f"Streaming destination already exists at {path}. "
                "Clean up its unfinished writer before starting another write."
            )
        self._baseline_uid = revises.uid if revises is not None else None
        self._artifact = self._make_artifact(uid, path, revises, {})
        self._uid = uid
        self.path: UPath = path
        if isinstance(path, LocalPathClasses):
            path.parent.mkdir(parents=True, exist_ok=True)

    def _read_metadata(self) -> None:
        path = self.path
        if path.is_dir():
            raise ValueError("Streaming currently supports single-file Parquet only.")
        if isinstance(path, LocalPathClasses):
            size, hash_value, hash_type = path.stat().st_size, None, None
        else:
            from lamindb_setup.core.upath import get_stat_file_cloud

            size, hash_value, hash_type = get_stat_file_cloud(
                path.stat().as_info(), protocol=path.protocol
            )
        self._artifact.size = size
        self._artifact.hash = hash_value
        self._artifact._hash_type = hash_type
        self._artifact.n_observations = self._validated_rows
        self._metadata_ready = True

    def _sink(self) -> None:
        if self.path.exists():
            raise IntegrityError(
                f"Streaming destination already exists at {self.path}; "
                "refusing to overwrite it. Writers must be serialized."
            )
        options = dict(self._sink_options)
        if self.path.protocol == "s3":
            from lamindb.core.storage._polars_lazy_df import _polars_options

            for name, value in _polars_options(self.path).items():
                if name == "storage_options":
                    value = {
                        key: str(item).lower() if isinstance(item, bool) else item
                        for key, item in value.items()
                    }
                options.setdefault(name, value)
        existing_uploads = (
            self._multipart_uploads() if self.path.protocol == "s3" else set()
        )
        if existing_uploads:
            raise IntegrityError(
                f"An unfinished multipart upload already exists at {self.path}; "
                "writers must be serialized."
            )
        try:
            self._sink_validated(options)
        except Exception:
            self._sink_failed = True
            try:
                if self.path.protocol == "s3":
                    self._abort_uploads(existing_uploads)
            finally:
                self._cleanup()
            raise
        self._sink_complete = True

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
                except Exception as error:
                    source_error = error
                    raise

            try:
                register_io_source(
                    source, schema=first.schema, validate_schema=True
                ).sink_parquet(self.path.as_posix(), **options)
            except Exception as error:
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
            arguments = {"Bucket": bucket, "Key": key, "UploadId": upload_id}
            for _ in range(3):
                try:
                    fs.call_s3("abort_multipart_upload", **arguments)
                    parts = fs.call_s3("list_parts", **arguments)
                except FileNotFoundError as error:
                    response = getattr(error.__cause__, "response", {})
                    if response.get("Error", {}).get("Code") == "NoSuchUpload":
                        break
                    raise
                if not parts.get("Parts"):
                    break
            else:
                raise RuntimeError(
                    f"Multipart upload {upload_id} at {self.path} still has parts "
                    "after repeated aborts."
                )

    def save(self) -> Artifact:
        """Publish an already-written file without renaming it."""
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
        if self._artifact.__class__.objects.filter(uid=self._uid).exists():
            raise IntegrityError(
                f"The streaming UID {self._uid} was published by another writer; "
                "refusing to finalize or remove its object. Writers must be serialized."
            )
        if not self._sink_complete:
            self._sink()
        try:
            return self._publish()
        except Exception:
            if self._result is None:
                self._sink_failed = True
                self._cleanup()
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
                if match.schema_id != self._schema.id:
                    match.schema = self._schema
                    match.save(update_fields=["schema"])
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
                except Exception:
                    if pending is not None:
                        artifact._streaming_writer = pending
                    raise
                if result.uid != self._uid:
                    raise IntegrityError(
                        "Finalization changed the streaming artifact UID."
                    )
                duplicate = False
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
            self.path.unlink(missing_ok=True)
        except Exception:
            logger.error(
                f"Could not remove redundant or abandoned streaming object at "
                f"{self.path}; remove it manually after verifying ownership."
            )
            raise
