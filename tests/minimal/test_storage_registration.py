from uuid import UUID

import lamindb as ln
import pytest
from lamindb_setup.core import _hub_core, _settings_storage


@pytest.fixture
def unregistered_storage(tmp_path, monkeypatch):
    monkeypatch.setattr(ln.setup.settings.instance, "_is_on_hub", False)
    storage = ln.Storage(root=tmp_path.as_posix(), host="test-host").save()
    # The first save could not retain its Central registration or write a marker.
    _settings_storage.mark_storage_root_file(storage.path).unlink()
    ln.Storage.objects.filter(id=storage.id).update(instance_uid=None)
    storage.refresh_from_db()
    central = {}

    def register(settings, **kwargs):
        if settings.root_as_str in central:
            settings._uid = central[settings.root_as_str]["uid"]
            settings._instance_id = central[settings.root_as_str]["instance_id"]
            return "hub-record-retrieved"
        if any(record["uid"] == settings.uid for record in central.values()):
            raise ValueError("Central storage UID must be unique")
        central[settings.root_as_str] = {
            "uid": settings.uid,
            "instance_id": settings._instance_id,
            "space_id": kwargs["space_id"],
        }
        settings._uuid_ = UUID(int=1)
        return "hub-record-created"

    def unregister(settings, **kwargs):
        del central[settings.root_as_str]

    def select_storage(uid):
        return next(
            (
                {"root": root}
                for root, record in central.items()
                if record["uid"] == uid
            ),
            None,
        )

    monkeypatch.setattr("lamindb.models.storage.select_storage", select_storage)
    monkeypatch.setattr(_hub_core, "init_storage_hub", register)
    monkeypatch.setattr(_hub_core, "delete_storage_record", unregister)
    monkeypatch.setattr(ln.setup.settings.instance, "_is_on_hub", True)
    yield storage, central
    # Delete only local metadata; Central and provider calls above are mocked.
    ln.Storage.objects.filter(id=storage.id).delete()


@pytest.mark.parametrize("custom_space", [False, True])
def test_save_existing_storage_registers_without_changing_identity(
    unregistered_storage, monkeypatch, custom_space
):
    original, central = unregistered_storage
    if custom_space:
        space = ln.Space(name="storage-registration-test").save()
        ln.Storage.objects.filter(id=original.id).update(space=space)
        original.refresh_from_db()
    space_id = UUID(int=2) if custom_space else None
    monkeypatch.setattr(
        "lamindb.models.storage.select_space", lambda uid: {"id": str(space_id)}
    )

    storage = ln.Storage(root=original.root, host="test-host")
    assert central == {}  # Constructing a record must not write to Central.
    storage.save()

    assert central[original.root] == {
        "uid": original.uid,
        "instance_id": ln.setup.settings.instance._id,
        "space_id": space_id,
    }
    assert storage.id == original.id
    assert storage.uid == original.uid
    assert storage.space_id == original.space_id
    assert storage.instance_uid == ln.setup.settings.instance.uid
    marker = _settings_storage.mark_storage_root_file(storage.path).read_text()
    assert marker.splitlines()[0] == original.uid
    # Central migrations may leave a different UID for the same root.
    central[original.root]["uid"] = "centraluid12"
    storage.save()
    assert len(central) == 1
    assert storage.uid == original.uid
    assert _settings_storage.mark_storage_root_file(storage.path).read_text() == marker


def test_save_existing_storage_retries_after_write_access_is_granted(
    unregistered_storage, monkeypatch
):
    original, central = unregistered_storage
    with monkeypatch.context() as denied:
        denied.setattr(
            _settings_storage, "mark_storage_root", lambda **kwargs: "no-write-access"
        )
        ln.Storage(root=original.root, host="test-host").save()
    assert central == {}
    assert ln.Storage.get(id=original.id).uid == original.uid
    assert ln.Storage.get(id=original.id).instance_uid is None
    assert not _settings_storage.mark_storage_root_file(original.path).exists()

    storage = ln.Storage(root=original.root, host="test-host").save()
    assert central[original.root]["uid"] == original.uid
    assert storage.uid == original.uid


def test_save_storage_owned_by_another_instance_does_not_register(
    unregistered_storage,
):
    original, central = unregistered_storage
    ln.Storage.objects.filter(id=original.id).update(instance_uid="otherinst123")
    storage = ln.Storage(root=original.root, host="test-host").save()
    assert central == {}
    assert storage.instance_uid == "otherinst123"


@pytest.mark.parametrize("reload_before_save", [False, True])
def test_save_existing_storage_preserves_root_migration(
    unregistered_storage, tmp_path, reload_before_save
):
    storage, central = unregistered_storage
    storage.save()
    original_root = storage.root
    original_uid = storage.uid
    original_registration = central[original_root].copy()
    marker = _settings_storage.mark_storage_root_file(storage.path).read_text()
    moved_root = tmp_path / "moved"
    moved_marker = moved_root / ".lamindb" / "storage_uid.txt"
    moved_marker.parent.mkdir(parents=True)
    moved_marker.write_text(marker)
    storage.root = moved_root.as_posix()
    if reload_before_save:
        # The local-first migration was saved before Central was updated.
        ln.Storage.objects.filter(id=storage.id).update(root=storage.root)
        storage = ln.Storage.get(id=storage.id)
    storage.save()

    persisted = ln.Storage.get(id=storage.id)
    assert persisted.root == moved_root.as_posix()
    assert persisted.uid == original_uid
    assert persisted.instance_uid == ln.setup.settings.instance.uid
    assert central == {original_root: original_registration}
    assert moved_marker.read_text() == marker


@pytest.mark.parametrize("update_fields", [["description"], []])
@pytest.mark.parametrize("positional", [False, True])
def test_partial_save_does_not_register_storage(
    unregistered_storage, update_fields, positional
):
    storage, central = unregistered_storage
    original_description = storage.description
    storage.description = "updated description"
    if positional:
        storage.save(False, False, None, update_fields)
    else:
        storage.save(update_fields=update_fields)

    persisted = ln.Storage.get(id=storage.id)
    assert persisted.description == (
        "updated description" if update_fields else original_description
    )
    assert storage.instance_uid is None
    assert persisted.instance_uid is None
    assert central == {}
    assert not _settings_storage.mark_storage_root_file(storage.path).exists()

    # A subsequent full save still performs the requested registration repair.
    persisted.save()
    assert central[storage.root]["uid"] == storage.uid
    assert ln.Storage.get(id=storage.id).instance_uid == ln.setup.settings.instance.uid


@pytest.mark.parametrize("existing_marker", [False, True])
def test_save_existing_storage_recovers_after_instance_update_failure(
    unregistered_storage, monkeypatch, existing_marker
):
    from lamindb.models import SQLRecord

    storage, central = unregistered_storage
    original_marker = None
    if existing_marker:
        _settings_storage.mark_storage_root(
            storage.path,
            storage.uid,
            ln.setup.settings.instance._id,
            ln.setup.settings.instance.slug,
        )
        original_marker = _settings_storage.mark_storage_root_file(
            storage.path
        ).read_text()

    def fail_save(*args, **kwargs):
        raise RuntimeError("instance update failed")

    with monkeypatch.context() as failure:
        failure.setattr(SQLRecord, "save", fail_save)
        with pytest.raises(RuntimeError, match="instance update failed"):
            storage.save()

    registration = central[storage.root].copy()
    marker = _settings_storage.mark_storage_root_file(storage.path).read_text()
    if existing_marker:
        assert marker == original_marker
    persisted = ln.Storage.get(id=storage.id)
    assert persisted.instance_uid is None
    persisted.save()

    assert central == {storage.root: registration}
    assert ln.Storage.get(id=storage.id).instance_uid == ln.setup.settings.instance.uid
    assert persisted.uid == storage.uid
    assert _settings_storage.mark_storage_root_file(storage.path).read_text() == marker


@pytest.mark.parametrize(
    ("handle", "access_token"),
    [("anonymous", None), ("signed-in-user", "test-token"), ("signed-in-user", None)],
)
def test_save_existing_storage_uses_matching_lookup_auth(
    tmp_path, monkeypatch, handle, access_token
):
    from types import SimpleNamespace

    from lamindb_setup.core import _hub_client
    from lamindb_setup.errors import NoAccessTokenError

    monkeypatch.setattr(ln.setup.settings.instance, "_is_on_hub", False)
    storage = ln.Storage(root=tmp_path.as_posix(), host="test-host").save()
    ln.Storage.objects.filter(id=storage.id).update(instance_uid=None)
    storage.refresh_from_db()
    monkeypatch.setattr(ln.setup.settings.instance, "_is_on_hub", True)
    row = {
        "root": storage.root,
        "lnid": storage.uid,
        "id": str(UUID(int=1)),
        "instance_id": str(ln.setup.settings.instance._id),
    }
    reads = []
    authenticated_tokens = []

    class ReadOnlyClient:
        auth = SimpleNamespace(sign_out=lambda **kwargs: None)
        postgrest = SimpleNamespace(auth=authenticated_tokens.append)
        functions = SimpleNamespace(set_auth=lambda token: None)

        def table(self, name):
            assert name == "storage"
            return self

        def select(self, fields):
            assert fields == "*"
            return self

        def eq(self, field, value):
            reads.append((field, value))
            self.matches = row[field] == value
            return self

        def execute(self):
            return SimpleNamespace(data=[row] if self.matches else [])

    monkeypatch.setattr(_hub_client, "connect_hub", lambda **kwargs: ReadOnlyClient())
    for key, value in {
        "handle": handle,
        "access_token": access_token,
        "api_key": None,
        "email": None,
        "password": None,
    }.items():
        monkeypatch.setattr(ln.setup.settings.user, key, value)
    try:
        if handle != "anonymous" and access_token is None:
            with pytest.raises(NoAccessTokenError):
                storage.save()
            assert (
                reads == []
            )  # Failed authentication must not fall back to public reads.
            assert ln.Storage.get(id=storage.id).instance_uid is None
        else:
            storage.save()
            assert reads == [("lnid", storage.uid), ("root", storage.root)]
            persisted = ln.Storage.get(id=storage.id)
            assert persisted.uid == storage.uid
            assert persisted.instance_uid == ln.setup.settings.instance.uid
        assert authenticated_tokens == (
            [access_token, access_token] if access_token else []
        )
    finally:
        ln.Storage.objects.filter(id=storage.id).delete()
