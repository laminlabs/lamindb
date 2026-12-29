# ruff: noqa: F811

from contextlib import nullcontext

import lamindb as ln
import pytest
from _dataset_fixtures import (  # noqa
    get_mini_csv,
)
from django.db import DatabaseError, OperationalError, transaction
from lamindb.core.storage import paths
from lamindb.models.save import (
    prepare_error_message,
    store_artifacts,
)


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

    error = prepare_error_message([artifact], [artifact], exception)
    assert error.startswith("These artifacts finished saving")
    assert artifact.uid in error

    error = prepare_error_message([artifact], [], exception)
    assert error.startswith("No artifacts finished saving")


def test_save_data_object(get_mini_csv):
    artifact = ln.Artifact(get_mini_csv, description="test")
    artifact.save()
    assert artifact.path.exists()
    artifact.delete(permanent=True, storage=True)


def test_store_artifacts_acid(get_mini_csv):
    artifact = ln.Artifact(get_mini_csv, description="test")
    artifact._clear_storagekey = "test.csv"
    # errors on check_and_attempt_clearing
    with pytest.raises(FileNotFoundError):
        artifact.save()

    with pytest.raises(RuntimeError) as error:
        store_artifacts([artifact], using=None)
    assert "These artifacts finished saving" in str(error.value)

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


@pytest.mark.parametrize("artifact_first", [False, True])
@pytest.mark.parametrize("caller_atomic", [False, True])
def test_mixed_save_reports_metadata_on_upload_failure(
    tmp_path, artifact_first, caller_atomic
):
    name = f"mixed-save-{artifact_first}-{caller_atomic}"
    path = tmp_path / "input.csv"
    path.write_text(f"sample,value\n{name},1\n")
    record = ln.Record(name=name)
    artifact = ln.Artifact(path, key=f"{name}/input.csv")
    path.rename(tmp_path / "moved.csv")
    items = [artifact, record] if artifact_first else [record, artifact]

    with pytest.raises(RuntimeError) as error:
        with transaction.atomic() if caller_atomic else nullcontext():
            ln.save(items)

    message = str(error.value)
    assert "Database writes for the non-artifact records completed" in message
    assert "input.csv" in message
    assert isinstance(error.value.__cause__, FileNotFoundError)
    if caller_atomic:
        assert "caller-managed transaction" in message
        assert not ln.Record.filter(name=name).exists()
    else:
        assert "Completed database writes are committed" in message
        assert ln.Record.filter(name=name).count() == 1
        ln.Record.filter(name=name).delete(permanent=True)
    assert not ln.Artifact.filter(uid=artifact.uid).exists()


@pytest.mark.parametrize("caller_atomic", [False, True])
@pytest.mark.parametrize("edit_first", [False, True])
def test_failed_save_reports_existing_artifact_edits(
    tmp_path, caller_atomic, edit_first
):
    source = tmp_path / "result.txt"
    source.write_text(f"original {tmp_path.name}")
    existing = ln.Artifact(
        source, key=f"{tmp_path.name}/result.txt", description="original"
    ).save()
    existing.description = "edited"
    bad = tmp_path / "missing.txt"
    bad.write_text(f"failed {tmp_path.name}")
    failed = ln.Artifact(bad, key=f"{tmp_path.name}/missing.txt")
    bad.rename(tmp_path / "moved.txt")
    batch = [existing, failed] if edit_first else [failed, existing]
    with pytest.raises(RuntimeError) as error:
        with transaction.atomic() if caller_atomic else nullcontext():
            ln.save(batch)
    message = str(error.value)
    assert message.count(existing.uid) == 1
    assert "No artifacts finished saving" not in message
    assert ("caller-managed transaction" in message) == caller_atomic
    saved = ln.Artifact.get(existing.uid)
    assert saved.description == ("original" if caller_atomic else "edited")
    assert saved.path.read_bytes() == source.read_bytes()
    assert not ln.Artifact.objects.filter(uid=failed.uid).exists()
    saved.delete(permanent=True, storage=True)


def test_mixed_save_reports_ignored_conflicts(tmp_path):
    existing = ln.ULabel(name="mixed-save-conflict").save()
    duplicate = ln.ULabel(name="mixed-save-duplicate")
    duplicate.uid = existing.uid
    valid = ln.ULabel(name="mixed-save-valid")
    path = tmp_path / "input.csv"
    path.write_text("sample,value\nmixed-ignore,2\n")
    artifact = ln.Artifact(path, key="mixed-save-ignore/input.csv")
    path.rename(tmp_path / "moved.csv")

    existing.description = "updated before upload failure"
    with pytest.raises(RuntimeError) as error:
        ln.save([existing, duplicate, valid, artifact], ignore_conflicts=True)

    message = str(error.value)
    assert "New records with conflicts may have been skipped" in message
    assert (
        ln.ULabel.get(uid=existing.uid).description == "updated before upload failure"
    )
    assert ln.ULabel.filter(uid=existing.uid).count() == 1
    assert not ln.ULabel.filter(name="mixed-save-duplicate").exists()
    assert ln.ULabel.filter(name="mixed-save-valid").count() == 1
    ln.ULabel.filter(uid__in=[existing.uid, valid.uid]).delete(permanent=True)


@pytest.mark.parametrize("caller_atomic", [False, True])
def test_mixed_save_preserves_completed_artifact(tmp_path, caller_atomic):
    name = f"mixed-save-partial-{caller_atomic}"
    record = ln.Record(name=name)
    first_path = tmp_path / "first.csv"
    first_path.write_text("sample,value\nfirst,3\n")
    second_path = tmp_path / "second.csv"
    second_path.write_text("sample,value\nsecond,4\n")
    first = ln.Artifact(first_path, key=f"{name}/first.csv")
    second = ln.Artifact(second_path, key=f"{name}/second.csv")
    second_path.rename(tmp_path / "moved.csv")

    with pytest.raises(RuntimeError) as error:
        with transaction.atomic() if caller_atomic else nullcontext():
            ln.save([record, first, second])

    assert "Database writes for the non-artifact records completed" in str(error.value)
    assert first.uid in str(error.value)
    assert first.path.read_text() == "sample,value\nfirst,3\n"
    assert not ln.Artifact.filter(uid=second.uid).exists()
    if caller_atomic:
        assert "Storage writes are not rolled back with the database" in str(
            error.value
        )
        assert not ln.Record.filter(name=name).exists()
        assert not ln.Artifact.filter(uid=first.uid).exists()
        first.path.unlink()
    else:
        assert ln.Record.filter(name=name).count() == 1
        ln.Artifact.get(uid=first.uid).delete(permanent=True, storage=True)
        ln.Record.filter(name=name).delete(permanent=True)


def _missing_upload(tmp_path):
    source = tmp_path / "missing.txt"
    source.write_text(f"missing {tmp_path.name}")
    artifact = ln.Artifact(source, key=f"{tmp_path.name}/missing.txt")
    source.unlink()
    return artifact


def test_failed_upload_keeps_file_registered_in_place(tmp_path):
    source = ln.settings.storage.root / f"{tmp_path.name}.txt"
    source.write_text("in place")
    in_place = ln.Artifact(source)

    with pytest.raises(RuntimeError) as error:
        ln.save([_missing_upload(tmp_path), in_place])

    assert f"finished saving:\n- {in_place.uid}" in str(error.value)
    assert ln.Artifact.get(in_place.uid).path == source
    assert source.read_text() == "in place"
    in_place.delete(permanent=True, storage=True)


def test_failed_publication_reports_completed_writes(tmp_path, monkeypatch):
    artifacts = []
    for name in ["first", "second", "third"]:
        source = tmp_path / f"{name}.txt"
        source.write_text(f"{name} {tmp_path.name}")
        artifacts.append(ln.Artifact(source, key=f"{tmp_path.name}/{name}.txt"))
    first, second, third = artifacts
    record = ln.Record(name=tmp_path.name)
    failure = OperationalError("database is locked")
    finish = ln.Artifact._finish_artifact_storage

    def fail_second(self, **kwargs):
        if self is second:
            raise failure
        finish(self, **kwargs)

    with monkeypatch.context() as patch:
        patch.setattr(ln.Artifact, "_finish_artifact_storage", fail_second)
        with pytest.raises(RuntimeError) as error:
            ln.save([record, *artifacts])

    message = str(error.value)
    assert error.value.__cause__ is failure
    assert "Database writes for the non-artifact records completed" in message
    finished, unfinished = message.split("did not finish saving:")
    assert first.uid in finished
    assert second.uid in unfinished
    saved_uids = set(
        ln.Artifact.objects.filter(key__startswith=tmp_path.name).values_list(
            "uid", flat=True
        )
    )
    assert {a.uid for a in artifacts if a.uid in message} == saved_uids
    assert ln.Record.filter(name=tmp_path.name).exists()
    for artifact in artifacts:
        artifact.delete(permanent=True, storage=True)
    record.delete(permanent=True)


@pytest.mark.parametrize(
    "owner, cleanup",
    [(paths, "delete_storage_using"), (ln.Artifact, "_delete_skip_storage")],
)
def test_failed_cleanup_keeps_and_reports_later_artifacts(
    tmp_path, monkeypatch, owner, cleanup
):
    source = tmp_path / "published.txt"
    source.write_text(f"published {tmp_path.name}")
    published = ln.Artifact(source, key=f"{tmp_path.name}/published.txt").save()
    published_path = published.path
    content = published_path.read_text()
    replacement = tmp_path / "replacement.txt"
    replacement.write_text(f"replacement {tmp_path.name}")
    published.replace(replacement)
    failed = _missing_upload(tmp_path)

    def fail(*args, **kwargs):
        raise OSError("cannot delete")

    with monkeypatch.context() as patch:
        patch.setattr(owner, cleanup, fail)
        with pytest.raises(RuntimeError) as error:
            ln.save([failed, published])

    assert isinstance(error.value.__cause__, FileNotFoundError)
    unfinished = str(error.value).split("did not finish saving:")[1]
    for artifact in [failed, published]:
        assert artifact.uid in unfinished
        assert ln.Artifact.objects.filter(uid=artifact.uid).exists()
    assert published_path.read_text() == content
    for artifact in [failed, published]:
        artifact.delete(permanent=True)


def test_failed_artifact_row_reports_saved_records(tmp_path):
    source = tmp_path / "input.txt"
    source.write_text(tmp_path.name)
    existing = ln.Artifact(source, key=f"{tmp_path.name}/input.txt").save()
    other = tmp_path / "other.txt"
    other.write_text(f"other {tmp_path.name}")
    colliding = ln.Artifact(other, key=f"{tmp_path.name}/other.txt")
    colliding.uid = existing.uid
    record = ln.Record(name=tmp_path.name)

    with pytest.raises(DatabaseError) as error:
        ln.save([record, colliding])

    [note] = error.value.__notes__
    assert "Database writes for the non-artifact records completed" in note
    assert "Completed database writes are committed" in note
    assert ln.Record.filter(name=tmp_path.name).exists()
    record.delete(permanent=True)
    existing.delete(permanent=True, storage=True)
