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
    row = ln.Artifact.objects.filter(uid=uid).first()
    if kind == "in-place" and not completed:
        assert row is None
    else:
        assert row is not None and row.is_latest and not row._storage_ongoing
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


@pytest.mark.parametrize("suffix", [".txt", ".csv"])
@pytest.mark.parametrize("bulk", [False, True])
@pytest.mark.parametrize("fail", [False, True])
def test_replacement_preserves_published_content_on_failure(
    tmp_path, monkeypatch, suffix, bulk, fail
):
    import shutil
    from pathlib import Path

    source = tmp_path / "original.txt"
    original = f"original {tmp_path.name}".encode()
    source.write_bytes(original)
    artifact = ln.Artifact(source, key=f"{tmp_path.name}/original.txt").save()
    uid = artifact.uid
    old_path = artifact.path
    old_key = artifact.key
    replacement = tmp_path / f"replacement{suffix}"
    new_content = f"replacement {tmp_path.name}".encode()
    replacement.write_bytes(new_content)
    artifact.replace(replacement)
    from lamindb.core.storage import paths

    destination, _ = paths.attempt_accessing_path(
        artifact, paths.auto_storage_key_from_artifact(artifact)
    )
    copyfile = shutil.copyfile

    def fail_copy(src, dst, *args, **kwargs):
        if Path(src) == replacement:
            Path(dst).write_bytes(b"partial")
            raise PermissionError("replacement unreadable")
        return copyfile(src, dst, *args, **kwargs)

    if fail:
        monkeypatch.setattr(shutil, "copyfile", fail_copy)
        with pytest.raises(
            RuntimeError if bulk else PermissionError, match="unreadable"
        ):
            ln.save([artifact]) if bulk else artifact.save()
    else:
        ln.save([artifact]) if bulk else artifact.save()
    current = ln.Artifact.get(uid)
    assert current.is_latest and not current._storage_ongoing
    assert current.path.read_bytes() == (original if fail else new_content)
    if fail:
        assert current.key == old_key
        assert old_path.read_bytes() == original
        if destination != old_path:
            assert not destination.exists()
        monkeypatch.setattr(shutil, "copyfile", copyfile)
        ln.save([artifact]) if bulk else artifact.save()
        assert ln.Artifact.get(uid).path.read_bytes() == new_content
        if destination != old_path:
            assert not old_path.exists()


@pytest.mark.parametrize("shared", [False, True])
def test_failed_directory_upload_restores_previous_content(
    tmp_path, monkeypatch, shared
):
    import shutil
    from pathlib import Path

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
    copyfile = shutil.copyfile

    def fail_second(src, dst, *args, **kwargs):
        if Path(src) == source / "b.txt":
            raise PermissionError("second input unreadable")
        return copyfile(src, dst, *args, **kwargs)

    monkeypatch.setattr(shutil, "copyfile", fail_second)
    with pytest.raises(shutil.Error, match="second input unreadable"):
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


@pytest.mark.parametrize("fail", [False, True])
def test_remote_directory_overwrite_preserves_previous_content(
    tmp_path, monkeypatch, fail
):
    from lamindb.core.storage.paths import store_file_or_folder

    source = tmp_path / "folder"
    source.mkdir()
    (source / "a.txt").write_text("new first")
    (source / "b.txt").write_text("new second")
    destination = UPath(f"memory://{tmp_path.name}/folder")
    destination.mkdir(parents=True)
    (destination / "a.txt").write_text("old first")
    (destination / "old.txt").write_text("old second")
    put_file = destination.fs.put_file

    def interrupt_upload(local_path, remote_path, **kwargs):
        put_file(local_path, remote_path, **kwargs)
        raise PermissionError("upload interrupted after one file")

    if fail:
        monkeypatch.setattr(destination.fs, "put_file", interrupt_upload)
        with pytest.raises(PermissionError, match="upload interrupted"):
            store_file_or_folder(
                source, destination, print_progress=False, preserve_existing=True
            )
    else:
        store_file_or_folder(
            source, destination, print_progress=False, preserve_existing=True
        )
    assert {file.name: file.read_text() for file in destination.iterdir()} == (
        {"a.txt": "old first", "old.txt": "old second"}
        if fail
        else {"a.txt": "new first", "b.txt": "new second"}
    )
    assert list(destination.parent.iterdir()) == [destination]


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
