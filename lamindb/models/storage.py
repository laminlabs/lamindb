from __future__ import annotations

from typing import (
    TYPE_CHECKING,
    overload,
)
from uuid import UUID

from django.db import models
from django.db.models import DEFERRED
from lamindb_setup import logger
from lamindb_setup import settings as setup_settings
from lamindb_setup.core._hub_core import (
    delete_storage_record,
    get_storage_records_for_instance,
    select_space,
    select_storage,
    update_storage_with_space,
)
from lamindb_setup.core._settings_storage import (
    StorageSettings,
    get_storage_type,
    init_storage,
    mark_storage_root_file,
)
from lamindb_setup.core.upath import check_storage_is_empty, create_path

from lamindb.base.fields import (
    CharField,
    TextField,
)

from ..base.uids import base62_12
from .run import TracksRun, TracksUpdates
from .sqlrecord import Space, SQLRecord

if TYPE_CHECKING:
    from lamindb_setup.types import StorageType
    from upath import UPath

    from .artifact import Artifact


class Storage(SQLRecord, TracksRun, TracksUpdates):
    """Storage locations of artifacts such as local directories or S3 buckets.

    A storage location is either a directory (local or a folder in the cloud) or
    an entire S3/GCP bucket.

    Args:
        root: `str` The root path of the storage location, e.g., `"./mydir"`, `"s3://my-bucket"`, `"s3://my-bucket/myfolder"`, `"gs://my-bucket/myfolder"`, `"/nfs/shared/datasets/genomics"`, `"/weka/shared/models/"`, ...
        description: `str | None = None` An optional description.
        space: `Space | None = None` A space to restrict access permissions to the storage location.
        host: `str | None = None` For local storage locations, a globally unique identifier for the physical machine/server hosting the storage.
            This distinguishes storage locations that may have the same local path but exist on different servers, e.g. `"my-institute-cluster-1"`, `"my-server-abcd"`.

    See Also:
        :attr:`lamindb.core.Settings.storage`
            Current default storage location of your compute session for writing artifacts.
        :class:`~lamindb_setup.core.StorageSettings`
            Storage settings.
        :doc:`faq/keep-artifacts-local`
            Avoid storing artifacts in the cloud, but keep them on local infrastructure.

    Examples
    --------

    When you create a LaminDB instance, you can **configure its default storage** location via `--storage`::

        lamin init --storage /path/to/myfolder  # or "s3://my-bucket/myfolder", "gs://my-bucket/myfolder", ...

    This is how you mount **new storage locations** in your LaminDB instance::

        # on AWS
        ln.Storage(root="s3://our-bucket/our-folder").save()
        # on Google Cloud
        ln.Storage(root="gs://our-bucket/our-folder").save()
        # on a local file system
        ln.Storage(root="/dir/our-shared-dir", host="our-server-123").save()

    .. dropdown:: On MinIO or Cloudflare R2

        You can also mount storage locations on MinIO or Cloudflare R2::

            # on MinIO
            ln.Storage(root="s3://our-bucket/our-folder?endpoint_url=http://our-minio.example.com:9000").save()
            # on Cloudflare R2
            ln.Storage(root="s3://our-bucket/our-folder?endpoint_url=https://our-account-id.r2.cloudflarestorage.com").save()

    **Query a storage location object** that you can pass to `Artifact()`::

        storage = ln.Storage.get(root="s3://our-bucket/our-folder")

    View **all storage locations** used in your LaminDB instance::

        ln.Storage.to_dataframe()

    View the **default storage location** of your LaminDB instance::

        ln.setup.settings.storage

    Temporarily **switch to another storage location**::

        ln.settings.storage = "/dir/our-shared-dir"  # or "s3://our-bucket/our-folder", "gs://our-bucket/our-folder", ...

    If you're operating in `keep-artifacts-local` mode (:doc:`faq/keep-artifacts-local`)::

        ln.settings.local_storage = "/dir/our-other-shared-dir"

    Notes
    -----

    A storage location is managed by at most one LaminDB instance: the location’s *managing instance*.
    Some locations are not managed with LaminDB and, hence, do not have a managing instance.

    .. dropdown:: Managing access to storage locations

        You can manage access through LaminHub's fine-grained access management or
        through AWS policies that you attach to your S3 bucket.

        To enable access management via LaminHub, head over to `lamin.ai/{account}/infrastructure`
        and click the green button that says "Connect S3 bucket". Read more: :doc:`docs:permissions`.

        By default, a storage location inherits the access permissions of its managing instance. If you
        want to further restrict access to a storage location, you can move it into a space::

            space = ln.Space.get(name="my-space")
            storage = ln.Storage.get(root="s3://my-storage-location")
            storage.space = space
            storage.save()

        If you don't want to store data in the cloud, you can use local storage locations: :doc:`faq/keep-artifacts-local`.

    .. dropdown:: Writable vs. read-only storage locations

        The `instance_uid` field of `Storage` defines its managing LaminDB instance.
        Only if a storage location's `instance_uid` matches your current instance's `uid` (`ln.settings.instance_uid`),
        you can write to it.
        All other storage locations are read-only in your current instance.

        Here is an example (`source <https://lamin.ai/laminlabs/lamindata/transform/dPco79GYgzag0000>`__).

        .. image:: https://lamin-site-assets.s3.amazonaws.com/.lamindb/eHDmIOAxLEoqZ2oK0000.png
           :width: 400px

        Some storage locations are not managed by any LaminDB instance, hence, their `instance_uid` is `None`.

    .. dropdown:: What is the `.lamindb/` directory inside a storage location?

        It stores all artifacts that are ingested through `lamindb`, indexed by the artifact `uid`.
        This means you don't have to worry about renaming or moving files, as this all happens on the database level.

        Existing artifacts are typically stored in hierarchical structures with semantic folder names.
        Instead of copying such artifacts into `.lamindb/` upon calls of `Artifact("legacy_path").save()`,
        LaminDB registers them with the semantic `key` representing the relative path within the storage location.
        These artifacts are marked with `artifact._key_is_virtual = False` and treated correspondingly.

        There is only a single `.lamindb/` directory per storage location.

    .. dropdown:: What should I do if I want to bulk migrate all artifacts to another storage location?

        Currently, you can only achieve this manually:

        1. Copy or move artifacts into the desired new storage location
        2. Adapt the corresponding record in the {class}`~lamindb.Storage` registry by setting the `root` field to the new location
        3. If your storage location is connected to the hub, you also need to update the storage record on the hub

    """

    class Meta(SQLRecord.Meta, TracksRun.Meta, TracksUpdates.Meta):
        abstract = False
        app_label = "lamindb"

    _name_field: str = "root"
    _TRACK_FIELDS = ("space_id",)

    id: int = models.AutoField(primary_key=True)
    """Internal id, valid only in one DB instance."""
    uid: str = CharField(
        editable=False, unique=True, max_length=12, default=base62_12, db_index=True
    )
    """Universal id, valid across DB instances."""
    root: str = CharField(db_index=True, unique=True)
    """Root path of storage (cloud or local path)."""
    description: str | None = TextField(null=True)
    """A description."""
    type: StorageType = CharField(max_length=30, db_index=True)
    """Can be "local" vs. "s3" vs. "gs". Is auto-detected from the format of the `root` path."""
    region: str | None = CharField(max_length=64, db_index=True, null=True)
    """Storage region for cloud storage locations. Host identifier for local storage locations."""
    instance_uid: str | None = CharField(max_length=12, db_index=True, null=True)
    """The writing instance.

    Only the LaminDB instance with this `uid` can write to this storage location.
    This instance also governs the access permissions of the storage location unless the location is moved into a space.
    """
    artifacts: Artifact
    """Artifacts contained in this storage location."""

    @overload
    def __init__(
        self,
        root: str,
        *,
        description: str | None = None,
        space: Space | None = None,
        host: str | None = None,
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
        if len(args) == len(self._meta.concrete_fields):
            super().__init__(*args)
            return None
        if args:
            assert len(args) == 1, (  # noqa: S101
                "Storage can only be initialized with a single positional argument, the root path."
            )
            kwargs["root"] = args[0]
        if "host" in kwargs:
            if "type" in kwargs:
                assert kwargs["type"] == "local", (  # noqa: S101
                    "type needs to be 'local' if host is set"
                )
            else:
                kwargs["type"] = "local"
            assert get_storage_type(kwargs["root"]) == "local", (  # noqa: S101
                "root must be a local path if host is set"
            )
            assert "region" not in kwargs, "region must not be set if host is set"  # noqa: S101
            kwargs["region"] = kwargs.pop("host")
            storage_record = Storage.filter(
                root=kwargs["root"], region=kwargs["region"]
            ).one_or_none()
        else:
            storage_record = Storage.filter(root=kwargs["root"]).one_or_none()
        space = kwargs.get("space", None)
        if storage_record is not None:
            from .sqlrecord import init_self_from_db

            init_self_from_db(self, storage_record)
            return None

        skip_mark_storage_root = kwargs.pop("skip_mark_storage_root", False)

        skip_preparation = kwargs.pop("_skip_preparation", False)
        if skip_preparation:
            assert space is None, "`space` must not be set if _skip_preparation is True"  # noqa: S101
            super().__init__(*args, **kwargs)
            return None

        space_uuid = None
        if space is not None:
            hub_space_record = select_space(space.uid)
            if hub_space_record is None:
                raise ValueError(
                    "Please first create a space on the hub: https://docs.lamin.ai/access"
                )
            space_uuid = UUID(hub_space_record["id"])

        # init_storage validates the root and may insert the hub row. Run it on
        # save so constructing a Storage does not write to the hub.
        # `type` is required on the record. `init_storage` confirms it on save.
        type_passed = "type" in kwargs
        if not type_passed:
            kwargs["type"] = get_storage_type(kwargs["root"])
        self._init_storage_args = {
            "region": kwargs.get("region"),
            "region_passed": "region" in kwargs,
            "type": kwargs["type"],
            "type_passed": type_passed,
            "instance_uid": kwargs.get("instance_uid"),
            "instance_uid_passed": "instance_uid" in kwargs,
            "space_uuid": space_uuid,
            "skip_mark_storage_root": skip_mark_storage_root,
        }
        super().__init__(**kwargs)

    @property
    def host(self) -> str | None:
        """Host identifier for local storage locations.

        Is `None` for locations with `type != "local"`.

        A globally unique user-defined host identifier (cluster, server, laptop, etc.).
        """
        if self.type != "local":
            return None
        return self.region

    @property
    def path(self) -> UPath:
        """Path.

        Uses the `.root` field and converts it into a `Path` or `UPath`.
        """
        access_token = self._access_token if hasattr(self, "_access_token") else None
        return create_path(self.root, access_token=access_token)

    def _apply_init_storage(self) -> None:
        """Validate new storage and retry Hub registration for existing storage."""
        self._created_hub_record = False
        init_args = getattr(self, "_init_storage_args", None)
        if not self._state.adding:
            # A referenced storage owned elsewhere must not be registered to the
            # currently connected instance. Local-only instances need no repair.
            if (
                self._state.db != "default"
                or self.instance_uid not in (None, setup_settings.instance.uid)
                or not setup_settings.instance.is_on_hub
            ):
                return
            # A root migration updates the instance before Central. Do not
            # register the same UID at its new root, including after a reload.
            hub_storage_record = select_storage(self.uid)
            if (
                hub_storage_record is not None
                and hub_storage_record["root"] != self.root
            ):
                return
            space_uuid = None
            if self.space_id != 1:
                hub_space_record = select_space(self.space.uid)
                if hub_space_record is None:
                    raise ValueError(
                        "Please first create a space on the hub: https://docs.lamin.ai/access"
                    )
                space_uuid = UUID(hub_space_record["id"])
            skip_mark_storage_root = False
        elif init_args is None:
            return
        else:
            space_uuid = init_args["space_uuid"]
            skip_mark_storage_root = init_args["skip_mark_storage_root"]
        # instance_id won't take effect if
        # - there is no write access
        # - the storage location is already managed by another instance
        # Read root, region, and type from the record so edits made after
        # construction are what get registered.
        ssettings, hub_record_status = init_storage(
            self.root,
            instance_id=setup_settings.instance._id,
            instance_slug=setup_settings.instance.slug,
            register_hub=setup_settings.instance.is_on_hub,
            region=self.region,
            space_uuid=space_uuid,
            skip_mark_storage_root=skip_mark_storage_root,
            uid=None if self._state.adding else self.uid,
        )
        self._inited_storage = ssettings
        self._created_hub_record = hub_record_status == "hub-record-created"
        if not self._state.adding:
            # Keep the instance record's identity even if Central has a different
            # UID for this root after migration. Only its management status changes.
            self.instance_uid = ssettings.instance_uid
            return
        # ssettings performed validation and normalization of the root path
        self.root = ssettings.root_as_str
        if init_args["instance_uid_passed"]:
            assert init_args["instance_uid"] == ssettings.instance_uid  # noqa: S101
        self.instance_uid = ssettings.instance_uid
        if ssettings._uid is not None:  # need private attribute here
            self.uid = ssettings._uid
        # An explicit or edited type must match the registered root. Otherwise
        # init_storage may correct an inferred type, as with create-s3.
        if init_args["type_passed"] or self.type != init_args["type"]:
            assert self.type == ssettings.type  # noqa: S101
        else:
            self.type = ssettings.type
        if init_args["region_passed"] or self.region != init_args["region"]:
            assert self.region == ssettings.region  # noqa: S101
        else:
            self.region = ssettings.region

        is_managed_by_current_instance = (
            ssettings.instance_uid == setup_settings.instance.uid
        )
        if ssettings.instance_uid is not None and not is_managed_by_current_instance:
            is_managed_by_instance = (
                f", is managed by instance with uid {ssettings.instance_uid}"
            )
        else:
            is_managed_by_instance = ""
        hub_message = ""
        if setup_settings.instance.is_on_hub and is_managed_by_current_instance:
            instance_owner = setup_settings.instance.owner
            ui_url = setup_settings.instance.ui_url
            hub_message = f", see: {ui_url}/{instance_owner}/infrastructure"
        managed_message = (
            "created managed"
            if is_managed_by_current_instance
            else "referenced read-only"
        )
        logger.important(
            f"{managed_message} storage location at {self.root}{is_managed_by_instance}{hub_message}"
        )

    def _remember_deferred_space_id(self) -> None:
        """Store the database space when a deferred record was assigned a new one."""
        original_values = getattr(self, "_original_values", None)
        # A missing key is not a deferred field. Transfer deletes tracked ids so a
        # remapped space is not treated as a change; reloading it would query a row
        # that is not in the target database yet.
        if (
            original_values is None
            or self._state.adding
            or "space_id" not in self.__dict__
            or original_values.get("space_id") is not DEFERRED
        ):
            return
        # Drop the caller's space so the deferred field loads the database value.
        # Put the caller's space back: the load above replaced it, and save must
        # persist that change while _original_values keeps the database space.
        # Write through __dict__ so this restore is not a self-typed assignment.
        assigned_space_id: int = self.__dict__.pop("space_id")
        original_values["space_id"] = self.space_id
        self.__dict__["space_id"] = assigned_space_id

    def save(self, *args, **kwargs):
        """Save the storage record, retrying Hub registration on full saves."""
        # Django also accepts update_fields as the fourth positional argument.
        update_fields = kwargs.get("update_fields", args[3] if len(args) > 3 else None)
        try:
            # Partial updates must not register ownership that they won't persist.
            if self._state.adding or update_fields is None:
                self._apply_init_storage()
            self._remember_deferred_space_id()
            # check_is_saved=False so a space change before the first save still updates the hub
            if self._field_changed("space_id", check_is_saved=False):
                update_storage_with_space(
                    storage_lnid=self.uid, space_lnid=self.space.uid
                )
            super().save(*args, **kwargs)
        except Exception:
            # adding stays True until the local INSERT finishes, so a later
            # post_save error does not drop the hub row.
            ssettings = getattr(self, "_inited_storage", None)
            if (
                self._state.adding
                and getattr(self, "_created_hub_record", False)
                and ssettings is not None
                and ssettings._uuid is not None
            ):
                delete_storage_record(ssettings)
                mark_file = mark_storage_root_file(ssettings.root)
                if mark_file.exists():
                    mark_file.unlink(
                        missing_ok=True  # this is totally weird, but needed on Py3.11
                    )
                self._created_hub_record = False
            raise
        self._init_storage_args = None
        return self

    def delete(self, permanent: bool | None = None) -> None:  # type: ignore
        # type ignore is there because we don't use a trash here unlike everywhere else
        """Delete the storage location.

        This errors in case the storage location is not empty.

        Unlike other `SQLRecord`-based registries, this does *not* move the storage record into the trash.

        Args:
            permanent: `False` raises an error, as soft delete is impossible.
        """
        from .. import settings

        if permanent is False:
            raise ValueError(
                "Soft delete is not possible for Storage, "
                "use 'permanent=True' or 'permanent=None' for permanent deletion."
            )
        assert not self.artifacts.exists(), (
            "Cannot delete storage with artifacts in current instance."
        )  # noqa: S101
        # the simple case of a read-only storage location
        if self.instance_uid != setup_settings.instance.uid:
            super(SQLRecord, self).delete()
            return None
        # now the complicated case of a written/managed storage location
        check_storage_is_empty(self.path)
        assert settings.storage.root_as_str != self.root, (  # noqa: S101
            "Cannot delete the current storage location, switch to another."
        )
        if setup_settings.user.handle != "anonymous":  # only attempt if authenticated
            storage_records = get_storage_records_for_instance(
                # only query those storage records on the hub that are managed by the current instance
                setup_settings.instance._id
            )
            for storage_record in storage_records:
                if storage_record["lnid"] == self.uid:
                    assert storage_record["is_default"] in {False, None}, (  # noqa: S101
                        "Cannot delete default storage of instance."
                    )
                    delete_storage_record(storage_record)
        ssettings = StorageSettings(self.root)
        if ssettings._mark_storage_root.exists():
            ssettings._mark_storage_root.unlink(
                missing_ok=True  # this is totally weird, but needed on Py3.11
            )
        super(SQLRecord, self).delete()
