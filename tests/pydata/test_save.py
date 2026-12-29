# ruff: noqa: F811

import lamindb as ln
import pytest
from _dataset_fixtures import (  # noqa
    get_mini_csv,
)
from lamindb.models.save import (
    prepare_error_message,
    store_artifacts,
)
from lamindb_setup.core.upath import UPath


def test_bulk_save_and_update():
    label_names = [f"Record {i} new" for i in range(3)]
    labels = [ln.Record(name=name) for name in label_names]
    # test bulk creation of new records
    ln.save(labels)
    assert len(ln.Record.filter(name__in=label_names).distinct()) == 3
    labels[0].name = "Record 0 updated"
    # test bulk update of existing records
    ln.save(labels)
    assert len(ln.Record.filter(name__in=label_names).distinct()) == 2
    assert ln.Record.get(name="Record 0 updated")


def test_prepare_error_message(get_mini_csv):
    artifact = ln.Artifact(get_mini_csv, description="test")
    exception = Exception("exception")

    error = prepare_error_message([], [artifact], exception)
    assert error.startswith(
        "The following entries have been successfully uploaded and committed to the database"
    )

    error = prepare_error_message([artifact], [], exception)
    assert error.startswith("No entries were uploaded or committed to the database")


def test_save_data_object(get_mini_csv):
    artifact = ln.Artifact(get_mini_csv, description="test")
    artifact.save()
    assert artifact.path.exists()
    artifact.delete(permanent=True, storage=True)


@pytest.mark.parametrize("kind", ["saved", "deduplicated", "in-place"])
@pytest.mark.parametrize("completed", [False, True])
def test_failed_batch_preserves_other_artifact(tmp_path, kind, completed):
    source = tmp_path / "original.txt"
    key = f"{tmp_path.name}/original.txt"
    if kind == "in-place":
        source = UPath(ln.settings.storage.root) / key
        source.parent.mkdir(parents=True, exist_ok=True)
    content = f"original {tmp_path.name}".encode()
    source.write_bytes(content)
    artifact = ln.Artifact(source, key=key)
    collection = None
    if kind != "in-place":
        artifact.save()
        collection = ln.Collection([artifact], key=f"{tmp_path.name}/collection").save()
        artifact = (
            ln.Artifact(source, key=key)
            if kind == "deduplicated"
            else ln.Artifact.get(artifact.uid)
        )
    uid = artifact.uid
    stored_path = artifact.path
    incoming = tmp_path / "incoming.txt"
    incoming.write_text(f"incoming {tmp_path.name}")
    failed = ln.Artifact(incoming, key=f"{tmp_path.name}/incoming.txt")
    incoming.rename(tmp_path / "moved.txt")
    ordered = [artifact, failed] if completed else [failed, artifact]
    with pytest.raises(RuntimeError, match="does not exist|No such file"):
        ln.save(ordered)
    assert stored_path.read_bytes() == content
    assert source.read_bytes() == content
    assert not ln.Artifact.objects.filter(uid=failed.uid).exists()
    row = ln.Artifact.objects.get(uid=uid)
    assert row.is_latest and not row._storage_ongoing
    if collection is not None:
        assert list(collection.artifacts.values_list("uid", flat=True)) == [uid]


@pytest.mark.parametrize("kind", ["virtual", "real", "folder", "folder-separate"])
def test_failed_batch_preserves_unstarted_revision(tmp_path, kind):
    source = tmp_path / ("data" if kind.startswith("folder") else "data.txt")
    if kind.startswith("folder"):
        source.mkdir()
        data = source / "value.txt"
    else:
        data = source
    options = {"key_is_virtual": False} if kind == "real" else {}
    if kind == "folder-separate":
        options["overwrite_versions"] = False
    key = f"{tmp_path.name}/{source.name}"
    original = f"original {tmp_path.name}"
    data.write_text(original)
    previous = ln.Artifact(source, key=key, **options).save()
    saved = previous.path / "value.txt" if source.is_dir() else previous.path
    data.write_text(f"replacement {tmp_path.name}")
    pending = ln.Artifact(source, key=key, **options)
    incoming = tmp_path / "incoming.txt"
    incoming.write_text(f"incoming {tmp_path.name}")
    failed = ln.Artifact(incoming, key=f"{tmp_path.name}/incoming.txt")
    incoming.unlink()
    with pytest.raises(RuntimeError, match="does not exist|No such file"):
        ln.save([failed, pending])
    assert saved.read_text() == original
    previous.refresh_from_db()
    assert previous.is_latest
    assert not ln.Artifact.objects.filter(uid=pending.uid).exists()


def _fail_copy_of(monkeypatch, name, error):
    """Let the local upload fail after writing part of the file called `name`."""
    import shutil
    from pathlib import Path

    copyfile = shutil.copyfile

    def fail_copy(src, dst, *args, **kwargs):
        if Path(src).name == name:
            Path(dst).write_bytes(b"partial")
            raise error
        return copyfile(src, dst, *args, **kwargs)

    monkeypatch.setattr(shutil, "copyfile", fail_copy)
    return lambda: monkeypatch.setattr(shutil, "copyfile", copyfile)


def _columns(artifact):
    return ln.Artifact.objects.filter(pk=artifact.pk).values().get()


@pytest.mark.parametrize("suffix", [".txt", ".csv"])
@pytest.mark.parametrize("bulk", [False, True])
@pytest.mark.parametrize("error", [PermissionError("unreadable"), KeyboardInterrupt()])
def test_failed_replacement_restores_the_published_artifact(
    tmp_path, monkeypatch, suffix, bulk, error
):
    source = tmp_path / "original.txt"
    source.write_text(f"original {tmp_path.name}")
    artifact = ln.Artifact(source, key=f"{tmp_path.name}/original.txt").save()
    published = _columns(artifact)
    old_path = artifact.path
    old_path.chmod(0o640)
    siblings = set(old_path.parent.iterdir())
    replacement = tmp_path / f"replacement{suffix}"
    replacement.write_text(f"replacement {tmp_path.name}")
    artifact.replace(replacement)

    allow_copy = _fail_copy_of(monkeypatch, replacement.name, error)
    expected = RuntimeError if bulk and isinstance(error, Exception) else type(error)
    with pytest.raises(expected):
        ln.save([artifact]) if bulk else artifact.save()
    assert _columns(artifact) == published
    assert old_path.read_bytes() == source.read_bytes()
    assert set(old_path.parent.iterdir()) == siblings

    allow_copy()
    ln.save([artifact]) if bulk else artifact.save()
    current = ln.Artifact.get(artifact.uid)
    assert current.hash != published["hash"]
    assert not current._storage_ongoing
    assert current.path.read_bytes() == replacement.read_bytes()
    assert len(set(old_path.parent.iterdir())) == len(siblings)
    if suffix == ".txt":
        assert current.path.stat().st_mode & 0o777 == 0o640


@pytest.mark.parametrize("suffix", [".txt", ".csv"])
def test_replacement_keeps_its_file_if_the_row_is_rejected(tmp_path, suffix):
    source = tmp_path / "original.txt"
    source.write_text(f"original {tmp_path.name}")
    artifact = ln.Artifact(source, key=f"{tmp_path.name}/data.txt").save()
    published = _columns(artifact)
    path = artifact.path
    replacement = tmp_path / f"replacement{suffix}"
    replacement.write_text(f"replacement {tmp_path.name}")
    replaced = ln.Artifact.get(artifact.uid)
    replaced.replace(replacement)
    other = ln.Artifact(replacement, key=f"{tmp_path.name}/data{suffix}").save()
    # The unique constraint rejects the row, and save() returns the other artifact.
    replaced.save()
    assert replaced.uid == other.uid
    assert _columns(artifact) == {
        **published,
        "is_latest": suffix == ".csv",
        "updated_at": _columns(artifact)["updated_at"],
    }
    assert path.read_bytes() == source.read_bytes()


@pytest.mark.parametrize("kind", ["new", "replacement", "version"])
def test_failed_recovery_of_a_stopped_upload(tmp_path, monkeypatch, kind):
    folder = tmp_path / "folder"
    folder.mkdir()
    (folder / "a.txt").write_text(f"a {tmp_path.name}")
    key = f"{tmp_path.name}/folder"
    artifact = None if kind == "new" else ln.Artifact(folder, key=key).save()
    (folder / "b.txt").write_text("b")
    if kind == "replacement":
        artifact.replace(folder)
    else:
        artifact = ln.Artifact(folder, key=key)
    allow_copy = _fail_copy_of(monkeypatch, "b.txt", PermissionError("unreadable"))
    with monkeypatch.context() as stopped:
        stopped.setattr(ln.Artifact, "_abort_upload", lambda *args, **kwargs: None)
        with pytest.raises(OSError, match="unreadable"):
            artifact.save()
    path = ln.Artifact.objects.get(uid=artifact.uid).path
    stored = {file.name: file.read_bytes() for file in path.iterdir()}

    # The content could belong to a published artifact, so both stay as they are.
    with pytest.raises(OSError, match="unreadable"):
        ln.Artifact(folder, key=key, recover_upload=True).save()
    assert ln.Artifact.objects.get(uid=artifact.uid)._storage_ongoing
    assert {file.name: file.read_bytes() for file in path.iterdir()} == stored
    allow_copy()
    recovered = ln.Artifact(folder, key=key, recover_upload=True).save()
    assert not recovered._storage_ongoing
    assert (recovered.path / "b.txt").read_text() == "b"


def test_failed_publication_can_be_retried(tmp_path):
    from django.db import OperationalError, connection

    source = tmp_path / "first.txt"
    source.write_text(f"previous {tmp_path.name}")
    previous = ln.Artifact(source, key=f"{tmp_path.name}/first.txt").save()
    artifacts = []
    for name in ["first", "second"]:
        source = tmp_path / f"{name}.txt"
        source.write_text(f"{name} {tmp_path.name}")
        artifacts.append(ln.Artifact(source, key=f"{tmp_path.name}/{name}.txt"))
    first, second = artifacts

    def reject_publication(execute, sql, params, many, context):
        if sql.startswith("UPDATE") and first.uid in map(str, params or ()):
            raise OperationalError("database unavailable")
        return execute(sql, params, many, context)

    with connection.execute_wrapper(reject_publication):
        with pytest.raises(OperationalError, match="database unavailable"):
            ln.save(artifacts)
    assert ln.Artifact.objects.get(uid=first.uid)._storage_ongoing
    assert ln.Artifact.objects.get(uid=previous.uid).is_latest
    assert first.path.exists()
    assert not ln.Artifact.objects.filter(uid=second.uid).exists()
    ln.save(artifacts)
    for artifact in artifacts:
        current = ln.Artifact.objects.get(uid=artifact.uid)
        assert current.is_latest and not current._storage_ongoing
        assert artifact.path.exists()
    assert not ln.Artifact.objects.get(uid=previous.uid).is_latest


def test_replacement_is_undone_if_a_link_is_denied(tmp_path, monkeypatch):
    from django.db.models.query import QuerySet

    source = tmp_path / "data.txt"
    source.write_text(f"original {tmp_path.name}")
    artifact = ln.Artifact(source, key=f"{tmp_path.name}/data.txt").save()
    published = _columns(artifact)
    source.write_text(f"replacement {tmp_path.name}")
    artifact.replace(source)
    project = ln.Project(name=tmp_path.name).save()
    monkeypatch.setattr(ln.context, "_project", project)

    def deny(*args, **kwargs):
        raise PermissionError("link denied")

    with monkeypatch.context() as denied:
        denied.setattr(QuerySet, "bulk_create", deny)
        with pytest.raises(PermissionError, match="link denied"):
            artifact.save()
    assert _columns(artifact) == published
    artifact.save()
    assert ln.Artifact.get(artifact.uid).path.read_bytes() == source.read_bytes()


def test_rejected_row_raises_its_own_error_in_a_transaction(tmp_path):
    from django.db import IntegrityError, transaction

    source = tmp_path / "data.txt"
    source.write_text(tmp_path.name)
    artifact = ln.Artifact(source, key=f"{tmp_path.name}/data.txt")
    artifact.is_locked = None
    with pytest.raises(IntegrityError, match="is_locked"), transaction.atomic():
        artifact.save()


def test_retried_upload_keeps_the_source_file(tmp_path, monkeypatch):
    from lamindb_setup import settings as setup_settings

    storage = ln.Storage(root=(tmp_path / "local").as_posix()).save()
    source = tmp_path / "data.txt"
    source.write_text(tmp_path.name)
    artifact = ln.Artifact(source, key=f"{tmp_path.name}/data.txt", storage=storage)
    monkeypatch.setattr(setup_settings.instance, "_keep_artifacts_local", True)
    allow_copy = _fail_copy_of(monkeypatch, source.name, PermissionError("unreadable"))
    with pytest.raises(PermissionError, match="unreadable"):
        artifact.save(upload=True)
    allow_copy()
    artifact.save(upload=True)
    assert artifact.path.read_text() == tmp_path.name
    assert source.exists()


@pytest.mark.parametrize("kind", ["denied", "stored", "stale listing", "write-only"])
def test_failed_cloud_upload_restores_only_an_unchanged_object(
    tmp_path, monkeypatch, kind
):
    root = UPath(f"memory://{tmp_path.name}")
    monkeypatch.setattr(ln.settings.storage, "_root", root)
    monkeypatch.setattr(
        ln.settings.storage,
        "cloud_to_local_no_update",
        lambda path, **kwargs: tmp_path / "cache" / path.name,
    )
    source = tmp_path / "data.txt"
    source.write_text(f"original {tmp_path.name}")
    artifact = ln.Artifact(source, key=f"{tmp_path.name}/data.txt").save()
    path = artifact.path
    published = _columns(artifact)
    replacement = tmp_path / "replacement.txt"
    replacement.write_text(f"replacement {tmp_path.name}")
    artifact.replace(replacement)
    put_file, info, invalidate_cache = (
        getattr(root.fs, name) for name in ("put_file", "info", "invalidate_cache")
    )
    is_stale = kind == "stale listing"

    def refresh(*args):
        nonlocal is_stale
        is_stale = False
        invalidate_cache(*args)

    def limited_info(remote_path, **kwargs):
        if kind == "write-only":
            raise PermissionError("read denied")
        if is_stale:
            raise FileNotFoundError(remote_path)
        return info(remote_path, **kwargs)

    def fail_upload(local_path, remote_path, **kwargs):
        refresh(remote_path)
        if kind == "stored":
            put_file(local_path, remote_path, **kwargs)
        raise PermissionError("upload denied")

    with monkeypatch.context() as limited:
        limited.setattr(root.fs, "invalidate_cache", refresh)
        limited.setattr(root.fs, "info", limited_info)
        limited.setattr(root.fs, "put_file", fail_upload)
        with pytest.raises(PermissionError, match="upload denied"):
            artifact.save()
    stored = replacement if kind == "stored" else source
    assert path.read_bytes() == stored.read_bytes()
    if kind in {"denied", "stale listing"}:
        assert _columns(artifact) == published
    else:
        assert _columns(artifact)["_aux"] is not None

    with monkeypatch.context() as limited:
        limited.setattr(root.fs, "info", limited_info)
        artifact.save()
    assert _columns(artifact)["_aux"] is None
    assert path.read_bytes() == replacement.read_bytes()


@pytest.mark.parametrize("shared", [False, True])
def test_failed_directory_upload_restores_previous_content(
    tmp_path, monkeypatch, shared
):
    source = tmp_path / "folder"
    source.mkdir()
    original = f"original {tmp_path.name}"
    (source / "a.txt").write_text(original)
    (source / "b.txt").write_text("second original")
    previous = ln.Artifact(
        source, key=f"{tmp_path.name}/folder", overwrite_versions=shared
    ).save()
    (source / "a.txt").write_text("replacement")
    pending = ln.Artifact(source, key=previous.key, overwrite_versions=shared)
    _fail_copy_of(monkeypatch, "b.txt", PermissionError("second input unreadable"))
    with pytest.raises(OSError, match="second input unreadable"):
        pending.save()
    previous.refresh_from_db()
    assert previous.is_latest
    assert (previous.path / "a.txt").read_text() == original
    assert (previous.path / "b.txt").read_text() == "second original"
    assert not ln.Artifact.objects.filter(uid=pending.uid).exists()


@pytest.mark.parametrize("other_first", [True, False])
def test_bulk_save_does_not_adopt_an_unfinished_upload(tmp_path, other_first):
    key = f"{tmp_path.name}/reserved.zarr"
    pending = ln.Artifact.from_lazy(suffix=".zarr", overwrite_versions=False, key=key)
    path = pending.path
    path.mkdir(parents=True)
    (path / "data").write_bytes(b"unfinished")
    saved = ln.Artifact.objects.get(key=key)
    token = saved._aux["so"]
    source = tmp_path / "input.txt"
    source.write_text(f"input {tmp_path.name}")
    other = ln.Artifact(source, key=f"{tmp_path.name}/input.txt")
    source.rename(tmp_path / "moved.txt")
    with pytest.raises(ValueError, match="already in progress"):
        ln.save([other, saved] if other_first else [saved, other])
    saved.refresh_from_db()
    assert saved._aux["so"] == token
    assert not saved.is_latest
    assert (path / "data").read_bytes() == b"unfinished"
    assert not ln.Artifact.objects.filter(uid=other.uid).exists()
    pending._artifact._abort_upload()


def test_abort_requires_live_reservation_token(tmp_path):
    source = tmp_path / "original.txt"
    source.write_text(f"original {tmp_path.name}")
    artifact = ln.Artifact(source, key=f"{tmp_path.name}/original.txt").save()
    saved = artifact.path
    uid = artifact.uid
    artifact._abort_upload()
    artifact._release_reservation()
    assert ln.Artifact.get(uid).path.read_bytes() == saved.read_bytes()
    pending = ln.Artifact.from_lazy(
        suffix=".zarr", overwrite_versions=False, key=f"{tmp_path.name}/pending.zarr"
    )
    path = pending.path
    path.mkdir(parents=True)
    (path / "value").write_text("other writer")
    writer = pending._artifact
    token = writer._upload_token
    ln.Artifact.objects.filter(pk=writer.pk).update(_aux={"so": "newtoken"})
    writer._abort_upload()
    writer._release_reservation()
    assert (path / "value").read_text() == "other writer"
    assert ln.Artifact.objects.filter(uid=writer.uid).exists()
    ln.Artifact.objects.filter(pk=writer.pk).update(_aux={"so": token})
    writer._abort_upload()
    assert not path.exists()
    assert not ln.Artifact.objects.filter(uid=writer.uid).exists()


@pytest.mark.parametrize("shared", [False, True])
def test_failed_lazy_save_preserves_preexisting_store(tmp_path, monkeypatch, shared):
    import lamindb.models.artifact as artifact_module
    import numpy as np
    import zarr

    key = f"{tmp_path.name}/data.zarr"
    first = ln.Artifact.from_lazy(suffix=".zarr", overwrite_versions=shared, key=key)
    zarr.open_group(first.path, mode="w").create_array("v", data=np.array([1, 2]))
    previous = first.save()
    expected = {
        file.relative_to(previous.path): file.read_bytes()
        for file in previous.path.rglob("*")
        if file.is_file()
    }
    pending = ln.Artifact.from_lazy(suffix=".zarr", overwrite_versions=shared, key=key)
    path = pending.path
    uid = pending._artifact.uid
    if not shared:
        zarr.open_group(path, mode="w").create_array("v", data=np.array([3, 4]))

    def fail_stat(*args, **kwargs):
        raise PermissionError("metadata unreadable")

    monkeypatch.setattr(artifact_module, "get_stat_or_artifact", fail_stat)
    with pytest.raises(PermissionError, match="metadata unreadable"):
        pending.save()
    previous.refresh_from_db()
    assert previous.is_latest
    assert not ln.Artifact.objects.filter(uid=uid).exists()
    assert {
        file.relative_to(previous.path): file.read_bytes()
        for file in previous.path.rglob("*")
        if file.is_file()
    } == expected
    if not shared:
        assert not path.exists()


def test_shared_upload_publishes_if_obsolete_backup_cleanup_fails(
    tmp_path, monkeypatch, ccaplog
):
    from lamindb.core.storage import paths

    source = tmp_path / "dataset"
    source.mkdir()
    data = source / "value.txt"
    data.write_text(f"original {tmp_path.name}")
    original = ln.Artifact(source, key=f"{tmp_path.name}/dataset").save()
    data.write_text(f"new {tmp_path.name}")
    replacement = ln.Artifact(source, key=original.key)
    delete_storage = paths.delete_storage

    def deny_cleanup(path, **kwargs):
        if path.name.endswith(".backup"):
            raise PermissionError("backup retained")
        return delete_storage(path, **kwargs)

    monkeypatch.setattr(paths, "delete_storage", deny_cleanup)
    replacement.save()
    assert "backup retained" in ccaplog.text
    current = ln.Artifact.get(replacement.uid)
    assert current.is_latest and current.hash == replacement.hash
    assert (current.path / "value.txt").read_bytes() == data.read_bytes()
    original.refresh_from_db()
    assert not original.is_latest


@pytest.mark.parametrize("previous", [{}, {"a.txt": "old first", "old.txt": "old"}])
@pytest.mark.parametrize(
    "error", [None, PermissionError("upload denied"), KeyboardInterrupt()]
)
def test_cloud_folder_overwrite_preserves_previous_content(
    tmp_path, monkeypatch, previous, error
):
    from lamindb.core.storage.paths import store_file_or_folder

    source = tmp_path / "folder"
    source.mkdir()
    (source / "a.txt").write_text("new first")
    (source / "b.txt").write_text("new second")
    destination = UPath(f"memory://{tmp_path.name}/folder")
    destination.mkdir(parents=True)
    for name, text in previous.items():
        (destination / name).write_text(text)
    put_file = destination.fs.put_file

    def interrupt_upload(local_path, remote_path, **kwargs):
        put_file(local_path, remote_path, **kwargs)
        raise error

    def content(folder):
        return {path.name: path.read_text() for path in folder.iterdir()}

    def store():
        return store_file_or_folder(
            source, destination, print_progress=False, preserve_existing=True
        )

    if error is None:
        backup = store()
        assert content(destination) == {"a.txt": "new first", "b.txt": "new second"}
        if previous:
            assert content(backup) == previous
        return
    monkeypatch.setattr(destination.fs, "put_file", interrupt_upload)
    with pytest.raises(type(error)) as raised:
        store()
    if isinstance(error, KeyboardInterrupt):
        # The upload may still be running, so the message names the backup instead.
        backup = UPath("memory:/" + str(raised.value).rsplit(" ", 1)[1].split(":/")[-1])
        assert not previous or content(backup) == previous
    else:
        assert not previous or content(destination) == previous
        assert not list(destination.parent.glob(".*"))


def test_row_stays_pending_if_previous_content_is_not_restored(tmp_path, monkeypatch):
    from lamindb.core.storage import paths

    source = tmp_path / "data.txt"
    source.write_text(f"original {tmp_path.name}")
    artifact = ln.Artifact(source, key=f"{tmp_path.name}/data.txt").save()
    source.write_text(f"replacement {tmp_path.name}")
    artifact.replace(source)
    _fail_copy_of(monkeypatch, "data.txt", PermissionError("unreadable"))
    delete_storage = paths.delete_storage

    def fail(*args, **kwargs):
        raise OSError("storage unavailable")

    monkeypatch.setattr(paths, "delete_storage", fail)
    with pytest.raises(paths.PreviousContentNotRestored) as raised:
        artifact.save()
    backup = UPath(str(raised.value).rsplit(" ", 1)[1])
    assert backup.read_text() == f"original {tmp_path.name}"
    assert ln.Artifact.objects.get(uid=artifact.uid)._storage_ongoing
    delete_storage(backup)


def test_store_artifacts_acid(get_mini_csv):
    artifact = ln.Artifact(get_mini_csv, description="test")
    artifact._clear_storagekey = "test.csv"
    # errors on check_and_attempt_clearing
    with pytest.raises(FileNotFoundError):
        artifact.save()

    with pytest.raises(RuntimeError) as error:
        store_artifacts([artifact], using=None)
    assert str(error.exconly()).startswith(
        "RuntimeError: The following entries have been successfully uploaded"
    )

    artifact.delete(permanent=True)


def test_save_parents():
    import bionty as bt

    bt.CellType.from_values(["B cell", "T cell"]).save()
    assert bt.CellType.get(name="B cell").parents.to_dataframe().shape[0] == 1
    bt.CellType.filter().delete(permanent=True)


def test_save_batch_size():
    label_names = [f"Record {i} batch_size" for i in range(3)]
    labels = [ln.Record(name=name) for name in label_names]
    # test bulk creation of new records with batch size
    ln.save(labels, batch_size=2)
    assert ln.Record.filter(name__in=label_names).distinct().count() == 3


def test_bulk_save_lazy_record_features():
    cell_type = ln.Record(name="lazy-cell-type", is_type=True).save()
    ln.Record(name="lazy-b-cell", type=cell_type).save()
    ln.Record(name="lazy-t-cell", type=cell_type).save()
    score_feature = ln.Feature(name="lazy-bulk-score", dtype=float).save()
    cell_feature = ln.Feature(name="lazy-bulk-cell", dtype=cell_type).save()
    schema = ln.Schema([score_feature, cell_feature], name="lazy-bulk-schema").save()
    sheet = ln.Record(name="lazy-sheet", is_type=True, schema=schema).save()

    records = [
        ln.Record(
            name="lazy-sample-1",
            type=sheet,
            features={"lazy-bulk-score": 0.1, "lazy-bulk-cell": "lazy-b-cell"},
        ),
        ln.Record(
            name="lazy-sample-2",
            type=sheet,
            features={"lazy-bulk-score": 0.2, "lazy-bulk-cell": "lazy-t-cell"},
        ),
    ]
    ln.save(records)

    sample_1 = ln.Record.get(name="lazy-sample-1")
    sample_2 = ln.Record.get(name="lazy-sample-2")
    sample_1_values = sample_1.features.get_values()
    sample_2_values = sample_2.features.get_values()
    assert sample_1_values["lazy-bulk-score"] == 0.1
    assert sample_2_values["lazy-bulk-score"] == 0.2
    assert sample_1_values["lazy-bulk-cell"] == "lazy-b-cell"
    assert sample_2_values["lazy-bulk-cell"] == "lazy-t-cell"
    assert not hasattr(records[0], "_features")
    assert not hasattr(records[1], "_features")

    ln.Record.filter(name__in=["lazy-sample-1", "lazy-sample-2"]).delete(permanent=True)
    ln.Record.filter(name="lazy-sheet").delete(permanent=True)
    ln.Record.filter(name__in=["lazy-b-cell", "lazy-t-cell"]).delete(permanent=True)
    ln.Record.filter(name="lazy-cell-type").delete(permanent=True)
    schema.delete(permanent=True)
    score_feature.delete(permanent=True)
    cell_feature.delete(permanent=True)


def test_bulk_save_lazy_record_features_requires_same_schema():
    feature_a = ln.Feature(name="lazy-schema-a", dtype=float).save()
    feature_b = ln.Feature(name="lazy-schema-b", dtype=float).save()
    schema_a = ln.Schema([feature_a], name="lazy-schema-a").save()
    schema_b = ln.Schema([feature_b], name="lazy-schema-b").save()
    type_a = ln.Record(name="lazy-type-a", is_type=True, schema=schema_a).save()
    type_b = ln.Record(name="lazy-type-b", is_type=True, schema=schema_b).save()

    records = [
        ln.Record(name="lazy-mixed-1", type=type_a, features={"lazy-schema-a": 1.0}),
        ln.Record(name="lazy-mixed-2", type=type_b, features={"lazy-schema-b": 2.0}),
    ]
    with pytest.raises(
        ln.errors.ValidationError,
        match="same type schema",
    ):
        ln.save(records)

    ln.Record.filter(name__in=["lazy-mixed-1", "lazy-mixed-2"]).delete(permanent=True)
    ln.Record.filter(name__in=["lazy-type-a", "lazy-type-b"]).delete(permanent=True)
    schema_a.delete(permanent=True)
    schema_b.delete(permanent=True)
    feature_a.delete(permanent=True)
    feature_b.delete(permanent=True)


def test_bulk_save_lazy_record_features_requires_schema():
    unschematized_type = ln.Record(name="lazy-no-schema-type", is_type=True).save()

    records = [
        ln.Record(
            name="lazy-no-schema-1", type=unschematized_type, features={"foo": 1.0}
        )
    ]
    with pytest.raises(
        ln.errors.ValidationError,
        match="same non-null type schema",
    ):
        ln.save(records)

    ln.Record.filter(name="lazy-no-schema-1").delete(permanent=True)
    ln.Record.filter(name="lazy-no-schema-type").delete(permanent=True)


def test_bulk_resave_trashed_records():
    import bionty as bt

    # first create records from public source
    records = bt.Ethnicity.from_values(["asian", "white"]).save()
    assert len(records) == 2
    # parents are also created
    ethnicities = bt.Ethnicity.filter()
    assert ethnicities.count() > 2
    # soft delete the records including parent
    ethnicities.delete()
    # then create them again from public source
    # the new records will now have the same uids as they are hashed from the ontology_ids
    assert bt.Ethnicity.filter().count() == 0
    new_records = bt.Ethnicity.from_values(["asian", "white", "african"])
    assert new_records[0].branch_id == 1
    assert new_records[0].uid == records[0].uid
    # after saving, the trashed records should be restored
    new_records.save()
    assert new_records[0].branch_id == 1
    ethnicities = bt.Ethnicity.filter()
    # the parent should also be restored
    assert ethnicities.count() > 3

    # clean up
    ethnicities.delete(permanent=True)
