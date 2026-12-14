import warnings
from uuid import uuid4

import polars as pl
import pytest


def _schema(*, unique=False, sorted_by=False, minimum=None, coerce=False):
    import lamindb as ln

    name = f"column_{uuid4().hex}"
    feature = ln.Feature(
        name=name, dtype=int, unique=unique, min_value=minimum, coerce=coerce
    ).save()
    return name, ln.Schema([feature], sorted_by=[name] if sorted_by else None).save()


def _float_schema(*, unique=False, sorted_by=False):
    import lamindb as ln

    name = f"column_{uuid4().hex}"
    feature = ln.Feature(name=name, dtype=float, unique=unique).save()
    return (
        name,
        ln.Schema(
            [feature],
            sorted_by=[name] if sorted_by else None,
            sort_order="ieee",
        ).save(),
    )


def _variant_schema():
    import lamindb as ln

    keys = [f"column_{uuid4().hex}" for _ in range(4)]
    chr_name, pos_name, ref_name, alt_name = keys
    features = [
        ln.Feature(name=chr_name, dtype=str).save(),
        ln.Feature(name=pos_name, dtype=int).save(),
        ln.Feature(name=ref_name, dtype=str).save(),
        ln.Feature(name=alt_name, dtype=str).save(),
    ]
    return (
        keys,
        ln.Schema(
            features,
            unique=[chr_name, pos_name, ref_name, alt_name],
            sorted_by=[chr_name, pos_name],
        ).save(),
    )


def _payload_schema():
    import lamindb as ln

    chr_name, pos_name, payload_name = [f"column_{uuid4().hex}" for _ in range(3)]
    features = [
        ln.Feature(name=chr_name, dtype=str).save(),
        ln.Feature(name=pos_name, dtype=int).save(),
        ln.Feature(name=payload_name, dtype=list[str]).save(),
    ]
    return (
        (chr_name, pos_name, payload_name),
        ln.Schema(
            features,
            unique=[chr_name, pos_name, payload_name],
            sorted_by=[chr_name, pos_name],
        ).save(),
    )


def _write(frame, schema, api, **kwargs):
    import lamindb as ln

    key = f"streaming/{uuid4().hex}.parquet"
    if api == "artifact":
        return ln.Artifact.from_dataframe(
            frame, key=key, schema=schema, **kwargs
        ).save()
    return ln.curators.DataFrameCurator(frame, schema).save_artifact(key=key, **kwargs)


@pytest.mark.parametrize("suffix", [".csv", ".tsv", ".lance"])
@pytest.mark.parametrize("validated", [True, False])
def test_deferred_format_write(monkeypatch, suffix, validated):
    import lamindb as ln

    if suffix == ".lance":
        pytest.importorskip("lancedb")
    name, schema = _schema()
    schema = schema if validated else None
    frame = pl.LazyFrame({name: [1, 2, 3]})
    artifact = ln.Artifact.from_dataframe(
        frame, key=f"streaming/{uuid4().hex}{suffix}", schema=schema
    )
    target = artifact._streaming_writer.path
    assert not target.exists()
    result = artifact.save()
    assert result.path == target
    assert result.suffix == suffix
    if suffix == ".lance":
        assert result.via.lance.open().to_arrow().column(name).to_pylist() == [1, 2, 3]
        assert result._single_path_across_versions
    else:
        separator = "\t" if suffix == ".tsv" else ","
        assert pl.read_csv(target, separator=separator)[name].to_list() == [1, 2, 3]
    assert artifact.save().uid == result.uid


@pytest.mark.parametrize("suffix", [".csv", ".tsv", ".lance"])
def test_format_validation_failure_cleans_partial_output(monkeypatch, suffix):
    import lamindb as ln
    from lamindb.errors import ValidationError

    if suffix == ".lance":
        pytest.importorskip("lancedb")
    name, schema = _schema(minimum=0)
    _chunk(monkeypatch, 1)
    artifact = ln.Artifact.from_dataframe(
        pl.LazyFrame({name: [1, 2, -1]}),
        key=f"streaming/{uuid4().hex}{suffix}",
        schema=schema,
    )
    target = artifact._streaming_writer.path
    count = ln.Artifact.objects.count()
    with pytest.raises(ValidationError):
        artifact.save()
    assert not target.exists()
    assert ln.Artifact.objects.count() == count


@pytest.mark.parametrize("suffix", [".csv", ".tsv", ".lance"])
def test_format_preserves_cross_batch_unique_validation(monkeypatch, suffix):
    import lamindb as ln
    from lamindb.errors import ValidationError

    if suffix == ".lance":
        pytest.importorskip("lancedb")
    name, schema = _schema(unique=True, sorted_by=True)
    _chunk(monkeypatch, 1)
    artifact = ln.Artifact.from_dataframe(
        pl.LazyFrame({name: [1, 2, 2]}),
        key=f"streaming/{uuid4().hex}{suffix}",
        schema=schema,
    )
    target = artifact._streaming_writer.path
    with pytest.raises(ValidationError, match="must be unique"):
        artifact.save()
    assert not target.exists()


@pytest.mark.parametrize("suffix", [".csv", ".lance"])
def test_format_preserves_categorical_annotations(monkeypatch, suffix):
    import lamindb as ln
    from lamindb.models.schema import ArtifactSchema

    if suffix == ".lance":
        pytest.importorskip("lancedb")
    labels = [ln.ULabel(name=f"label_{uuid4().hex}").save() for _ in range(2)]
    feature = ln.Feature(name=f"category_{uuid4().hex}", dtype=ln.ULabel).save()
    schema = ln.Schema([feature]).save()
    _chunk(monkeypatch, 1)
    artifact = ln.Artifact.from_dataframe(
        pl.LazyFrame({feature.name: [label.name for label in labels]}),
        key=f"streaming/{uuid4().hex}{suffix}",
        schema=schema,
    ).save()
    assert set(artifact.ulabels.values_list("uid", flat=True)) == {
        label.uid for label in labels
    }
    assert ArtifactSchema.objects.filter(artifact=artifact, slot="columns").exists()


@pytest.mark.parametrize("validated", [True, False])
def test_csv_options_and_explicit_format(validated):
    import lamindb as ln

    names = [f"column_{uuid4().hex}" for _ in range(2)]
    schema = ln.Schema(
        [ln.Feature(name=name, dtype=int).save() for name in names]
    ).save()
    artifact = ln.Artifact.from_dataframe(
        pl.LazyFrame({names[0]: [1, 2], names[1]: [3, 4]}),
        key=f"streaming/{uuid4().hex}.csv",
        schema=schema if validated else None,
        format=".csv",
        csv_kwargs={"separator": ";"},
    ).save()
    assert artifact.path.read_text().splitlines() == [
        ";".join(names),
        "1;3",
        "2;4",
    ]


@pytest.mark.parametrize("validated", [True, False])
def test_tsv_uses_tab_separator(validated):
    import lamindb as ln

    names = [f"column_{uuid4().hex}" for _ in range(2)]
    schema = ln.Schema(
        [ln.Feature(name=name, dtype=int).save() for name in names]
    ).save()
    artifact = ln.Artifact.from_dataframe(
        pl.LazyFrame({names[0]: [1], names[1]: [2]}),
        key=f"streaming/{uuid4().hex}.tsv",
        schema=schema if validated else None,
    ).save()
    assert artifact.path.read_text().splitlines() == ["\t".join(names), "1\t2"]


@pytest.mark.parametrize("validated", [True, False])
def test_lance_writer_failure_removes_partial_directory(monkeypatch, validated):
    import lamindb as ln
    import lamindb.core.storage._lance as lance_module

    pytest.importorskip("lancedb")
    name, schema = _schema()
    artifact = ln.Artifact.from_dataframe(
        pl.LazyFrame({name: [1]}),
        key=f"streaming/{uuid4().hex}.lance",
        schema=schema if validated else None,
    )
    target = artifact._streaming_writer.path
    count = ln.Artifact.objects.count()

    class Connection:
        def create_table(self, *args, **kwargs):
            target.mkdir(parents=True)
            (target / "partial").write_bytes(b"partial")
            raise OSError("injected Lance failure")

    class LanceDB:
        @staticmethod
        def connect(*args, **kwargs):
            return Connection()

    monkeypatch.setattr(lance_module, "import_lancedb", lambda: LanceDB())
    with pytest.raises(OSError, match="injected Lance failure"):
        artifact.save()
    assert not target.exists()
    assert ln.Artifact.objects.count() == count


def test_lance_existing_version_family_is_protected():
    import lamindb as ln

    pytest.importorskip("lancedb")
    name, _ = _schema()
    key = f"streaming/{uuid4().hex}.lance"
    original = ln.Artifact.from_dataframe(pl.LazyFrame({name: [1]}), key=key).save()
    with pytest.raises(ValueError, match="shared by published versions"):
        ln.Artifact.from_dataframe(pl.LazyFrame({name: [2]}), key=key)
    assert original.via.lance.open().to_arrow().column(name).to_pylist() == [1]


@pytest.mark.parametrize("api", ["artifact", "curator"])
@pytest.mark.parametrize("lazy", [True, False])
def test_lance_sorted_snapshot_warning(monkeypatch, api, lazy):
    import lamindb as ln
    import lamindb.core.storage._lance as lance_module

    pytest.importorskip("lancedb")
    messages = []
    monkeypatch.setattr(lance_module.logger, "warning", messages.append)
    name, schema = _schema(sorted_by=True)
    frame = pl.LazyFrame({name: [1, 2]}) if lazy else pl.DataFrame({name: [1, 2]})
    key = f"streaming/{uuid4().hex}.lance"
    if api == "artifact":
        artifact = ln.Artifact.from_dataframe(frame, key=key, schema=schema).save()
    else:
        artifact = ln.curators.DataFrameCurator(frame, schema).save_artifact(key=key)
    assert artifact.schema_id == schema.id
    assert artifact.via.lance.open().to_arrow().column(name).to_pylist() == [1, 2]
    assert (
        len([message for message in messages if "input snapshot only" in message]) == 1
    )
    assert any("future writes or query results" in message for message in messages)


@pytest.mark.parametrize("api", ["artifact", "curator"])
def test_lance_invalid_sorted_input_never_publishes(monkeypatch, api):
    import lamindb as ln
    from lamindb.errors import ValidationError

    pytest.importorskip("lancedb")
    name, schema = _schema(sorted_by=True)
    _chunk(monkeypatch, 1)
    key = f"streaming/{uuid4().hex}.lance"
    frame = pl.LazyFrame({name: [1, 3, 2]})
    before = ln.Artifact.objects.count()
    if api == "artifact":
        artifact = ln.Artifact.from_dataframe(frame, key=key, schema=schema)
        path = artifact._streaming_writer.path
        with pytest.raises(ValidationError, match="sorted"):
            artifact.save()
        assert not path.exists()
    else:
        with pytest.raises(ValidationError, match="sorted"):
            ln.curators.DataFrameCurator(frame, schema).save_artifact(key=key)
    assert ln.Artifact.objects.count() == before


@pytest.mark.parametrize("operation", ["add", "add_columns"])
@pytest.mark.parametrize("constraint", ["sorted", "unique", "feature_unique", "none"])
def test_lance_revision_constraint_warnings(monkeypatch, operation, constraint):
    import lamindb as ln
    import lamindb.core.storage._lance as lance_module

    pytest.importorskip("lancedb")
    name = f"column_{uuid4().hex}"
    feature = ln.Feature(
        name=name, dtype=int, unique=constraint == "feature_unique"
    ).save()
    schema = ln.Schema(
        [feature],
        unique=[name] if constraint == "unique" else None,
        sorted_by=[name] if constraint == "sorted" else None,
    ).save()
    artifact = ln.Artifact.from_dataframe(
        pl.LazyFrame({name: [1, 2]}),
        key=f"streaming/{uuid4().hex}.lance",
        schema=schema,
    ).save()
    messages = []
    monkeypatch.setattr(lance_module.logger, "warning", messages.append)
    if operation == "add":
        revised = artifact.via.lance.add(pl.DataFrame({name: [1]}))
        assert revised.via.lance.open().count_rows() == 3
    else:
        revised = artifact.via.lance.add_columns({"derived": f"{name} + 1"})
        assert "derived" in revised.via.lance.open().schema.names
    assert artifact.schema_id == schema.id
    assert revised.schema_id is None
    assert artifact.via.lance.open().count_rows() == 2
    relevant = [message for message in messages if f"Lance {operation}()" in message]
    assert len(relevant) == (0 if constraint == "none" else 1)
    if relevant and operation == "add":
        assert "without checking new rows or their ordering" in relevant[0]
    if relevant and operation == "add_columns":
        assert "does not revalidate" in relevant[0]


def test_lance_snapshot_without_sorted_by_has_no_warning(monkeypatch):
    import lamindb as ln
    import lamindb.core.storage._lance as lance_module

    pytest.importorskip("lancedb")
    messages = []
    monkeypatch.setattr(lance_module.logger, "warning", messages.append)
    name, schema = _schema()
    ln.Artifact.from_dataframe(
        pl.LazyFrame({name: [1]}),
        key=f"streaming/{uuid4().hex}.lance",
        schema=schema,
    ).save()
    assert not any("input snapshot only" in message for message in messages)


@pytest.mark.parametrize("api", ["artifact", "curator"])
def test_pandas_lance_sorted_snapshot_warning(monkeypatch, api):
    import lamindb as ln
    import lamindb.core.storage._lance as lance_module
    import pandas as pd

    pytest.importorskip("lancedb")
    messages = []
    monkeypatch.setattr(lance_module.logger, "warning", messages.append)
    name, schema = _schema(sorted_by=True)
    frame = pd.DataFrame({name: [1, 2]})
    key = f"streaming/{uuid4().hex}.lance"
    if api == "artifact":
        result = ln.Artifact.from_dataframe(frame, key=key, schema=schema).save()
    else:
        result = ln.curators.DataFrameCurator(frame, schema).save_artifact(key=key)
    assert result.schema_id == schema.id
    assert (
        len([message for message in messages if "input snapshot only" in message]) == 1
    )


@pytest.mark.parametrize("validated", [True, False])
def test_lazy_construction_defers_direct_write(monkeypatch, validated):
    import tempfile
    from pathlib import Path

    import lamindb as ln

    name, schema = _schema()
    schema = schema if validated else None
    frame = pl.LazyFrame({name: [1, 2]})
    original_sink = pl.LazyFrame.sink_parquet
    destinations = []

    def observe_sink(
        frame, destination, _destinations=destinations, _sink=original_sink, **kwargs
    ):
        _destinations.append(str(destination))
        return _sink(frame, destination, **kwargs)

    def unexpected(*args, **kwargs):
        pytest.fail("Streaming must not stage, scan, or read its output")

    monkeypatch.setattr(pl.LazyFrame, "sink_parquet", observe_sink)
    monkeypatch.setattr(tempfile, "TemporaryDirectory", unexpected)
    monkeypatch.setattr(pl, "scan_parquet", unexpected)
    monkeypatch.setattr(pl, "read_parquet", unexpected)
    original_open = Path.open

    def checked_open(path, *args, _open=original_open, **kwargs):
        if path.suffix == ".parquet":
            unexpected()
        return _open(path, *args, **kwargs)

    monkeypatch.setattr(Path, "open", checked_open)
    artifact = ln.Artifact.from_dataframe(
        frame, key=f"streaming/{uuid4().hex}.parquet", schema=schema
    )
    target = artifact._streaming_writer.path
    assert artifact._state.adding
    assert artifact.schema_id == (schema.id if validated else None)
    assert destinations == [] and not target.exists()
    with pytest.raises(ValueError, match="save options"):
        artifact.save(upload=True)
    assert destinations == [] and not target.exists()
    result = artifact.save()
    assert destinations == [target.as_posix()]
    assert result.path == target
    assert result.n_observations == (2 if validated else None)
    result.save()
    assert destinations == [target.as_posix()]


@pytest.mark.parametrize("validated", [True, False])
def test_lazy_destination_checked_only_at_save(monkeypatch, validated):
    import lamindb as ln
    import lamindb.models._lazy_artifact as lazy_artifact
    from lamindb.core.storage.paths import auto_storage_key_from_artifact_uid
    from lamindb.errors import IntegrityError

    name, schema = _schema()
    uid = lazy_artifact.create_uid()
    target = ln.setup.settings.storage.record.path / auto_storage_key_from_artifact_uid(
        uid, ".parquet", single_path_across_versions=False
    )
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_bytes(b"existing payload")
    monkeypatch.setattr(lazy_artifact, "create_uid", lambda **kwargs: uid)
    path_type = type(target)
    original_exists = path_type.exists
    probes = []

    def observe_exists(path):
        if path == target:
            probes.append(path)
        return original_exists(path)

    monkeypatch.setattr(path_type, "exists", observe_exists)
    count = ln.Artifact.objects.count()
    artifact = ln.Artifact.from_dataframe(
        pl.LazyFrame({name: [1]}),
        key=f"streaming/{uuid4().hex}.parquet",
        schema=schema if validated else None,
    )
    assert artifact._streaming_writer.path == target
    assert probes == []
    with pytest.raises(IntegrityError, match="destination already exists"):
        artifact.save()
    assert probes == [target]
    assert target.read_bytes() == b"existing payload"
    assert ln.Artifact.objects.count() == count


@pytest.mark.parametrize("suffix", [".parquet", ".csv"])
@pytest.mark.parametrize("case", ["valid", "unique", "sorted", "bounds", "external"])
def test_existing_managed_file_validation(monkeypatch, suffix, case):
    import lamindb as ln
    from lamindb.errors import ValidationError

    column = ln.Feature(
        name=f"column_{uuid4().hex}", dtype=int, min_value=0, unique=True
    ).save()
    external = ln.Feature(name=f"external_{uuid4().hex}", dtype=int, min_value=1).save()
    external_schema = ln.Schema([external]).save()
    schema = ln.Schema(
        [column],
        sorted_by=[column.name],
        slots={"__external__": external_schema},
        otype="DataFrame",
    ).save()
    values = {
        "valid": [1, 2, 3],
        "unique": [1, 2, 2],
        "sorted": [1, 3, 2],
        "bounds": [1, 2, -1],
        "external": [1, 2, 3],
    }[case]
    frame = pl.DataFrame({column.name: values})
    path = ln.setup.settings.storage.record.path / f"existing/{uuid4().hex}{suffix}"
    path.parent.mkdir(parents=True, exist_ok=True)
    if suffix == ".parquet":
        frame.write_parquet(path)
    else:
        frame.write_csv(path)
    original = path.read_bytes()
    _chunk(monkeypatch, 1)

    def unexpected(*args, **kwargs):
        pytest.fail("In-place registration must not write a dataframe")

    monkeypatch.setattr(pl.LazyFrame, "sink_parquet", unexpected)
    monkeypatch.setattr(pl.LazyFrame, "sink_csv", unexpected)
    count = ln.Artifact.objects.count()

    def register():
        return ln.Artifact.from_dataframe(
            path,
            schema=schema,
            features={external.name: 0 if case == "external" else 3},
        ).save()

    if case == "valid":
        artifact = register()
        assert artifact.path == path
        assert artifact.n_observations == 3
        assert artifact.schema_id == schema.id
        assert artifact.features.get_values()[external.name] == 3
        assert ln.Artifact.objects.count() == count + 1
    else:
        with pytest.raises(ValidationError):
            register()
        assert ln.Artifact.objects.count() == count
    assert path.read_bytes() == original


def test_existing_managed_file_rejects_changing_coercion():
    import lamindb as ln
    from lamindb.errors import ValidationError

    name, schema = _schema(coerce=True)
    path = ln.setup.settings.storage.record.path / f"existing/{uuid4().hex}.parquet"
    path.parent.mkdir(parents=True, exist_ok=True)
    pl.DataFrame({name: ["1", "2"]}).write_parquet(path)
    original = path.read_bytes()
    count = ln.Artifact.objects.count()
    with pytest.raises(ValidationError, match="coercion would change"):
        ln.Artifact.from_dataframe(path, schema=schema)
    assert path.read_bytes() == original
    assert ln.Artifact.objects.count() == count


@pytest.mark.parametrize("empty", [False, True])
def test_existing_managed_file_unchanged_coercion_and_empty(empty):
    import lamindb as ln

    name, schema = _schema(coerce=True)
    path = ln.setup.settings.storage.record.path / f"existing/{uuid4().hex}.parquet"
    path.parent.mkdir(parents=True, exist_ok=True)
    pl.DataFrame(
        {name: pl.Series([], dtype=pl.Int64) if empty else [1, 2]}
    ).write_parquet(path)
    original = path.read_bytes()
    artifact = ln.Artifact.from_dataframe(path, schema=schema).save()
    assert artifact.path == path
    assert artifact.n_observations == (0 if empty else 2)
    assert path.read_bytes() == original


def test_existing_managed_file_scan_failure_does_not_fallback(monkeypatch):
    import lamindb as ln
    import lamindb.models.artifact as artifact_module
    from lamindb.errors import ValidationError

    name, schema = _schema()
    path = ln.setup.settings.storage.record.path / f"existing/{uuid4().hex}.parquet"
    path.parent.mkdir(parents=True, exist_ok=True)
    pl.DataFrame({name: [1]}).write_parquet(path)
    original = path.read_bytes()
    count = ln.Artifact.objects.count()
    monkeypatch.setattr(artifact_module, "_scan_dataframe_file", lambda path: None)
    with pytest.raises(ValidationError, match="Cannot scan"):
        ln.Artifact.from_dataframe(path, schema=schema)
    assert path.read_bytes() == original
    assert ln.Artifact.objects.count() == count


def test_existing_managed_file_invalid_unschematized_external_feature():
    import lamindb as ln
    from lamindb.errors import ValidationError

    name, schema = _schema()
    external = ln.Feature(name=f"external_{uuid4().hex}", dtype=int).save()
    path = ln.setup.settings.storage.record.path / f"existing/{uuid4().hex}.parquet"
    path.parent.mkdir(parents=True, exist_ok=True)
    pl.DataFrame({name: [1]}).write_parquet(path)
    original = path.read_bytes()
    count = ln.Artifact.objects.count()
    artifact = ln.Artifact.from_dataframe(
        path, schema=schema, features={external.name: "invalid"}
    )
    with pytest.raises(ValidationError):
        artifact.save()
    assert ln.Artifact.objects.count() == count
    assert path.read_bytes() == original
    with pytest.raises(ValueError, match="construct a new artifact"):
        artifact.save()


def test_existing_managed_file_annotation_failure_rolls_back(monkeypatch):
    import lamindb as ln
    import lamindb.curators.core as core

    name, schema = _schema()
    path = ln.setup.settings.storage.record.path / f"existing/{uuid4().hex}.parquet"
    path.parent.mkdir(parents=True, exist_ok=True)
    pl.DataFrame({name: [1]}).write_parquet(path)
    original = path.read_bytes()
    count = ln.Artifact.objects.count()
    artifact = ln.Artifact.from_dataframe(path, schema=schema)

    def fail(*args, **kwargs):
        raise RuntimeError("annotation failure")

    monkeypatch.setattr(core, "annotate_artifact", fail)
    with pytest.raises(RuntimeError, match="annotation failure"):
        artifact.save()
    assert ln.Artifact.objects.count() == count
    assert path.read_bytes() == original
    with pytest.raises(ValueError, match="construct a new artifact"):
        artifact.save()


def test_existing_managed_file_requires_supported_polars(monkeypatch):
    import lamindb as ln

    name, schema = _schema()
    path = ln.setup.settings.storage.record.path / f"existing/{uuid4().hex}.parquet"
    path.parent.mkdir(parents=True, exist_ok=True)
    pl.DataFrame({name: [1]}).write_parquet(path)
    original = path.read_bytes()
    count = ln.Artifact.objects.count()
    monkeypatch.setattr(pl, "__version__", "1.33.0")
    with pytest.raises(RuntimeError, match="requires Polars >= 1.34.0"):
        ln.Artifact.from_dataframe(path, schema=schema)
    assert path.read_bytes() == original
    assert ln.Artifact.objects.count() == count


def test_existing_managed_file_unsorted_unique_cross_batch(monkeypatch):
    import lamindb as ln
    from lamindb.errors import ValidationError

    name, schema = _schema(unique=True)
    path = ln.setup.settings.storage.record.path / f"existing/{uuid4().hex}.parquet"
    path.parent.mkdir(parents=True, exist_ok=True)
    pl.DataFrame({name: [1, 2, 1]}).write_parquet(path)
    original = path.read_bytes()
    _chunk(monkeypatch, 1)
    with pytest.raises(ValidationError, match="must be unique"):
        ln.Artifact.from_dataframe(path, schema=schema)
    assert path.read_bytes() == original


@pytest.mark.parametrize("backend", ["auto", "polars", "hashfilter"])
def test_existing_managed_file_unsorted_backend(monkeypatch, backend):
    import lamindb as ln
    from lamindb.curators._streaming_validation import _StreamingValidator

    if backend == "hashfilter":
        _require_hashfilter()
    name, schema = _schema(unique=True)
    path = ln.setup.settings.storage.record.path / f"existing/{uuid4().hex}.parquet"
    path.parent.mkdir(parents=True, exist_ok=True)
    pl.DataFrame({name: [1, 2, 3]}).write_parquet(path)
    original = _StreamingValidator._load_hashfilter
    loads = []

    def observe():
        loads.append(True)
        return original()

    monkeypatch.setattr(_StreamingValidator, "_load_hashfilter", staticmethod(observe))
    _chunk(monkeypatch, 1)
    artifact = ln.Artifact.from_dataframe(
        path, schema=schema, streaming_unique_backend=backend
    ).save()
    assert artifact.path == path
    assert bool(loads) == (backend != "polars")
    assert len(loads) <= 1


def test_existing_managed_file_categorical_annotations(monkeypatch):
    import lamindb as ln

    labels = [ln.ULabel(name=f"label_{uuid4().hex}").save() for _ in range(2)]
    feature = ln.Feature(name=f"category_{uuid4().hex}", dtype=ln.ULabel).save()
    schema = ln.Schema([feature]).save()
    path = ln.setup.settings.storage.record.path / f"existing/{uuid4().hex}.parquet"
    path.parent.mkdir(parents=True, exist_ok=True)
    pl.DataFrame({feature.name: [label.name for label in labels]}).write_parquet(path)
    _chunk(monkeypatch, 1)
    artifact = ln.Artifact.from_dataframe(path, schema=schema).save()
    assert set(artifact.ulabels.values_list("uid", flat=True)) == {
        label.uid for label in labels
    }


def test_external_local_file_preserves_copy_on_save(tmp_path):
    import lamindb as ln

    name, schema = _schema()
    path = tmp_path / "external.parquet"
    pl.DataFrame({name: [1, 2]}).write_parquet(path)
    original = path.read_bytes()
    artifact = ln.Artifact.from_dataframe(
        path, schema=schema, key=f"streaming/{uuid4().hex}.parquet"
    ).save()
    assert artifact.path != path
    assert artifact.path.read_bytes() == original == path.read_bytes()


@pytest.mark.parametrize("validated", [True, False])
def test_lazy_unsupported_formats_and_save_options(validated):
    import lamindb as ln

    name, schema = _schema()
    schema = schema if validated else None
    frame = pl.LazyFrame({name: [1]})
    with pytest.raises(ValueError, match="Unsupported LazyFrame"):
        ln.Artifact.from_dataframe(frame, key="unsupported.json", schema=schema)
    with pytest.raises(ValueError, match="format suffix"):
        ln.Artifact.from_dataframe(
            frame,
            key="unsupported.parquet",
            schema=schema,
            format={"suffix": ".parquet", "unexpected": True},
        )
    artifact = ln.Artifact.from_dataframe(
        frame, key=f"streaming/{uuid4().hex}.parquet", schema=schema
    )
    with pytest.raises(ValueError, match="save options"):
        artifact.save(transfer="everything")
    assert not artifact._streaming_writer.path.exists()


@pytest.mark.parametrize("validated", [True, False])
def test_lazy_save_rejects_outer_transaction(validated):
    import lamindb as ln
    from django.db import transaction

    name, schema = _schema()
    artifact = ln.Artifact.from_dataframe(
        pl.LazyFrame({name: [1]}),
        key=f"streaming/{uuid4().hex}.parquet",
        schema=schema if validated else None,
    )
    with transaction.atomic(), pytest.raises(ValueError, match="outside"):
        artifact.save()
    assert not artifact._streaming_writer.path.exists()


@pytest.mark.parametrize("validated", [True, False])
def test_unsaved_lazy_artifact_never_writes(monkeypatch, validated):
    import lamindb as ln

    name, schema = _schema()

    def unexpected(*args, **kwargs):
        pytest.fail("Lazy construction must not write")

    monkeypatch.setattr(pl.LazyFrame, "sink_parquet", unexpected)
    artifact = ln.Artifact.from_dataframe(
        pl.LazyFrame({name: [1]}),
        key=f"streaming/{uuid4().hex}.parquet",
        schema=schema if validated else None,
    )
    assert not artifact._streaming_writer.path.exists()


@pytest.mark.parametrize("validated", [True, False])
def test_lazy_sink_failure_removes_partial_output(monkeypatch, validated):
    import lamindb as ln

    name, schema = _schema()
    artifact = ln.Artifact.from_dataframe(
        pl.LazyFrame({name: [1]}),
        key=f"streaming/{uuid4().hex}.parquet",
        schema=schema if validated else None,
    )
    target = artifact._streaming_writer.path
    count = ln.Artifact.objects.count()

    def fail(frame, destination, **kwargs):
        target.write_bytes(b"partial")
        raise OSError("injected sink failure")

    monkeypatch.setattr(pl.LazyFrame, "sink_parquet", fail)
    with pytest.raises(OSError, match="injected sink failure"):
        artifact.save()
    assert not target.exists()
    assert ln.Artifact.objects.count() == count


@pytest.mark.parametrize("validated", [True, False])
def test_deferred_version_conflict_does_not_remove_published_data(validated):
    import lamindb as ln
    from lamindb.errors import IntegrityError

    name, schema = _schema()
    schema = schema if validated else None
    key = f"streaming/{uuid4().hex}.parquet"
    original = ln.Artifact.from_dataframe(
        pl.LazyFrame({name: [1]}), key=key, schema=schema
    ).save()
    first = ln.Artifact.from_dataframe(
        pl.LazyFrame({name: [2]}), key=key, revises=original, schema=schema
    )
    second = ln.Artifact.from_dataframe(
        pl.LazyFrame({name: [3]}), key=key, revises=original, schema=schema
    )
    assert first.uid == second.uid
    published = first.save()
    with pytest.raises(IntegrityError, match="published by another writer"):
        second.save()
    assert pl.read_parquet(published.path)[name].to_list() == [2]


def test_unvalidated_lazy_external_features():
    import lamindb as ln

    name, _ = _schema()
    external = ln.Feature(name=f"external_{uuid4().hex}", dtype=str).save()
    artifact = ln.Artifact.from_dataframe(
        pl.LazyFrame({name: [1]}),
        key=f"streaming/{uuid4().hex}.parquet",
        features={external.name: "value"},
    ).save()
    assert artifact.features.get_values()[external.name] == "value"


def test_eager_pandas_dataframe_remains_eager():
    import lamindb as ln
    import pandas as pd

    name, _ = _schema()
    artifact = ln.Artifact.from_dataframe(
        pd.DataFrame({name: [1, 2]}), key=f"streaming/{uuid4().hex}.parquet"
    )
    assert not hasattr(artifact, "_streaming_writer")
    assert artifact.n_observations == 2
    assert artifact.save().n_observations == 2


def test_changed_pending_destination_fails_before_sink(monkeypatch):
    import lamindb as ln

    name, schema = _schema()
    artifact = ln.Artifact.from_dataframe(
        pl.LazyFrame({name: [1]}),
        key=f"streaming/{uuid4().hex}.parquet",
        schema=schema,
    )
    target = artifact._streaming_writer.path
    artifact.key = f"streaming/{uuid4().hex}.parquet"

    def unexpected(*args, **kwargs):
        pytest.fail("A changed pending destination must not be written")

    monkeypatch.setattr(pl.LazyFrame, "sink_parquet", unexpected)
    with pytest.raises(ValueError, match="Cannot change"):
        artifact.save()
    assert not target.exists()


def test_sink_failure_does_not_remove_concurrently_published_object(monkeypatch):
    import lamindb as ln

    name, _ = _schema()
    key = f"streaming/{uuid4().hex}.parquet"
    original = ln.Artifact.from_dataframe(pl.LazyFrame({name: [1]}), key=key).save()
    first = ln.Artifact.from_dataframe(
        pl.LazyFrame({name: [2]}), key=key, revises=original
    )
    second = ln.Artifact.from_dataframe(
        pl.LazyFrame({name: [3]}), key=key, revises=original
    )
    sink = pl.LazyFrame.sink_parquet
    concurrent = False

    def publish_then_fail(frame, destination, **kwargs):
        nonlocal concurrent
        if concurrent:
            return sink(frame, destination, **kwargs)
        concurrent = True
        second.save()
        raise OSError("first sink failed")

    monkeypatch.setattr(pl.LazyFrame, "sink_parquet", publish_then_fail)
    with pytest.raises(ValueError, match="published artifact"):
        first.save()
    assert pl.read_parquet(second.path)[name].to_list() == [3]


@pytest.mark.parametrize("api", ["artifact", "curator"])
def test_streaming_has_no_snapshot_or_readback(monkeypatch, api):
    import tempfile
    from pathlib import Path

    import pyarrow.parquet as pq

    name, schema = _schema(coerce=True, sorted_by=True)
    original_collect = pl.LazyFrame.collect_batches

    def small_batches(frame, **kwargs):
        return original_collect(frame, chunk_size=1, **kwargs)

    def unexpected(*args, **kwargs):
        pytest.fail("Streaming must not stage, scan, or read its output")

    original_open = Path.open

    def checked_open(path, *args, **kwargs):
        if path.suffix == ".parquet":
            unexpected()
        return original_open(path, *args, **kwargs)

    monkeypatch.setattr(pl.LazyFrame, "collect_batches", small_batches)
    monkeypatch.setattr(tempfile, "TemporaryDirectory", unexpected)
    monkeypatch.setattr(pl, "scan_parquet", unexpected)
    monkeypatch.setattr(pl, "read_parquet", unexpected)
    monkeypatch.setattr(pq, "read_metadata", unexpected)
    monkeypatch.setattr(Path, "open", checked_open)
    artifact = _write(pl.LazyFrame({name: ["1", "2"]}), schema, api)
    assert artifact.n_observations == 2
    assert artifact.schema_id == schema.id
    assert artifact.hash is None
    monkeypatch.undo()
    assert pl.read_parquet(artifact.path)[name].to_list() == [1, 2]


@pytest.mark.parametrize("api", ["artifact", "curator"])
@pytest.mark.parametrize("failure", ["sorted", "unique", "bounds"])
def test_late_validation_failure_never_publishes(monkeypatch, api, failure):
    import lamindb as ln
    from lamindb.errors import ValidationError
    from lamindb.models._lazy_artifact import StreamedLazyArtifact

    name, schema = _schema(
        unique=failure == "unique",
        sorted_by=failure != "bounds",
        minimum=0 if failure == "bounds" else None,
    )
    original = pl.LazyFrame.collect_batches
    monkeypatch.setattr(
        pl.LazyFrame,
        "collect_batches",
        lambda frame, **kwargs: original(frame, chunk_size=1, **kwargs),
    )
    allocated = []
    allocate = StreamedLazyArtifact._allocate_path

    def observe(writer):
        allocate(writer)
        allocated.append(writer.path)

    monkeypatch.setattr(StreamedLazyArtifact, "_allocate_path", observe)
    count = ln.Artifact.objects.count()
    values = [1, 2, 2] if failure == "unique" else [1, 2, -1]
    with pytest.raises(ValidationError):
        _write(pl.LazyFrame({name: values}), schema, api)
    assert ln.Artifact.objects.count() == count
    assert len(allocated) == 1 and not allocated[0].exists()


def _chunk(monkeypatch, size):
    original = pl.LazyFrame.collect_batches
    monkeypatch.setattr(
        pl.LazyFrame,
        "collect_batches",
        lambda frame, **kwargs: original(frame, chunk_size=size, **kwargs),
    )


def _unsorted_unique_schema():
    import lamindb as ln

    key = f"column_{uuid4().hex}"
    lead = f"column_{uuid4().hex}"
    feature_key = ln.Feature(name=key, dtype=str, unique=True).save()
    feature_lead = ln.Feature(name=lead, dtype=str).save()
    return key, lead, ln.Schema([feature_lead, feature_key], sorted_by=[lead]).save()


@pytest.mark.parametrize("api", ["artifact", "curator"])
def test_unsorted_unique_passes(monkeypatch, api):
    key, lead, schema = _unsorted_unique_schema()
    _chunk(monkeypatch, 1)
    frame = pl.LazyFrame({lead: ["a", "b", "c"], key: ["z", "x", "y"]})
    assert _write(frame, schema, api).n_observations == 3


@pytest.mark.parametrize("api", ["artifact", "curator"])
def test_unsorted_unique_duplicate_across_batches_is_caught(monkeypatch, api):
    import lamindb as ln
    from lamindb.errors import ValidationError

    key, lead, schema = _unsorted_unique_schema()
    _chunk(monkeypatch, 1)
    count = ln.Artifact.objects.count()
    frame = pl.LazyFrame({lead: ["a", "b", "c"], key: ["x", "y", "x"]})
    with pytest.raises(ValidationError, match="must be unique"):
        _write(frame, schema, api)
    assert ln.Artifact.objects.count() == count


@pytest.mark.parametrize("api", ["artifact", "curator"])
def test_native_mode_does_not_use_hashfilter(monkeypatch, api):
    from lamindb.curators._streaming_validation import _StreamingValidator

    def unexpected():
        pytest.fail("native validation must not load hashfilter")

    monkeypatch.setattr(
        _StreamingValidator, "_load_hashfilter", staticmethod(unexpected)
    )
    key, lead, schema = _unsorted_unique_schema()
    _write(
        pl.LazyFrame({lead: ["a", "b"], key: ["x", "y"]}),
        schema,
        api,
        streaming_unique_backend="polars",
    )


@pytest.mark.parametrize("api", ["artifact", "curator"])
@pytest.mark.parametrize("backend", ["auto", "polars"])
def test_non_streaming_accepts_native_modes(api, backend):
    name, schema = _schema()
    artifact = _write(
        pl.DataFrame({name: [1, 2]}),
        schema,
        api,
        streaming_unique_backend=backend,
    )
    assert artifact.n_observations == 2


@pytest.mark.parametrize("api", ["artifact", "curator"])
def test_hashfilter_missing_dependency_is_explicit(monkeypatch, api):
    import importlib.metadata
    from importlib.metadata import PackageNotFoundError

    original = importlib.metadata.version

    def version(name):
        if name == "polars-hashfilter":
            raise PackageNotFoundError(name)
        return original(name)

    monkeypatch.setattr(importlib.metadata, "version", version)
    key, lead, schema = _unsorted_unique_schema()
    with pytest.raises(ImportError, match="polars-hashfilter==0.3.0"):
        _write(
            pl.LazyFrame({lead: ["a"], key: ["x"]}),
            schema,
            api,
            streaming_unique_backend="hashfilter",
        )


@pytest.mark.parametrize("api", ["artifact", "curator"])
def test_hashfilter_unsupported_version_is_explicit(monkeypatch, api):
    import importlib.metadata

    original = importlib.metadata.version
    monkeypatch.setattr(
        importlib.metadata,
        "version",
        lambda name: "0.2.0" if name == "polars-hashfilter" else original(name),
    )
    key, lead, schema = _unsorted_unique_schema()
    with pytest.raises(RuntimeError, match="polars-hashfilter==0.3.0"):
        _write(
            pl.LazyFrame({lead: ["a"], key: ["x"]}),
            schema,
            api,
            streaming_unique_backend="hashfilter",
        )


@pytest.mark.parametrize("api", ["artifact", "curator"])
@pytest.mark.parametrize("backend", ["auto", "hashfilter"])
def test_hashfilter_only_loads_for_unsorted_groups(monkeypatch, api, backend):
    from lamindb.curators._streaming_validation import _StreamingValidator

    def unexpected():
        pytest.fail("sorted uniqueness must not load hashfilter")

    monkeypatch.setattr(
        _StreamingValidator, "_load_hashfilter", staticmethod(unexpected)
    )
    name, schema = _schema(unique=True, sorted_by=True)
    _write(
        pl.LazyFrame({name: [1, 2]}),
        schema,
        api,
        streaming_unique_backend=backend,
    )


@pytest.mark.parametrize("api", ["artifact", "curator"])
def test_auto_uses_hashfilter_when_available(monkeypatch, api):
    import lamindb as ln
    from lamindb.curators._streaming_validation import _StreamingValidator

    _require_hashfilter()
    original = _StreamingValidator._load_hashfilter
    loads = []

    def observe():
        loads.append(True)
        return original()

    monkeypatch.setattr(_StreamingValidator, "_load_hashfilter", staticmethod(observe))
    left, right = [f"column_{uuid4().hex}" for _ in range(2)]
    schema = ln.Schema(
        [
            ln.Feature(name=left, dtype=str, unique=True).save(),
            ln.Feature(name=right, dtype=str, unique=True).save(),
        ]
    ).save()
    _write(pl.LazyFrame({left: ["a", "b"], right: ["b", "a"]}), schema, api)
    assert loads == [True]


@pytest.mark.parametrize("api", ["artifact", "curator"])
def test_auto_falls_back_when_import_blocked(monkeypatch, api):
    import builtins
    import importlib.metadata

    original_import = builtins.__import__
    original_version = importlib.metadata.version

    def block(name, *args, **kwargs):
        if name == "polars_hashfilter":
            raise ImportError("blocked plugin import")
        return original_import(name, *args, **kwargs)

    monkeypatch.setattr(builtins, "__import__", block)
    monkeypatch.setattr(
        importlib.metadata,
        "version",
        lambda name: "0.3.0" if name == "polars-hashfilter" else original_version(name),
    )
    monkeypatch.setattr(pl, "__version__", "2.2.0")
    key, lead, schema = _unsorted_unique_schema()
    frame = pl.LazyFrame({lead: ["a", "b"], key: ["x", "y"]})
    assert _write(frame, schema, api).n_observations == 2


@pytest.mark.parametrize("api", ["artifact", "curator"])
def test_auto_falls_back_when_version_is_incompatible(monkeypatch, api):
    import importlib.metadata

    original = importlib.metadata.version
    monkeypatch.setattr(
        importlib.metadata,
        "version",
        lambda name: "0.2.0" if name == "polars-hashfilter" else original(name),
    )
    key, lead, schema = _unsorted_unique_schema()
    frame = pl.LazyFrame({lead: ["a", "b"], key: ["x", "y"]})
    assert _write(frame, schema, api).n_observations == 2


def _require_hashfilter():
    from importlib.metadata import PackageNotFoundError, version

    from packaging.version import Version

    try:
        installed = version("polars-hashfilter")
    except PackageNotFoundError:
        pytest.skip("polars-hashfilter not installed")
    if installed != "0.3.0" or not Version("2") <= Version(pl.__version__) < Version(
        "3"
    ):
        pytest.skip("requires polars-hashfilter 0.3.0 and Polars 2.x")


@pytest.mark.parametrize("api", ["artifact", "curator"])
def test_hashfilter_unsorted_unique_and_fresh_set(monkeypatch, api):
    _require_hashfilter()
    _chunk(monkeypatch, 1)
    key, lead, schema = _unsorted_unique_schema()
    frame = pl.LazyFrame({lead: ["a", "b", "c"], key: ["z", "x", "y"]})
    for _ in range(2):
        artifact = _write(frame, schema, api, streaming_unique_backend="hashfilter")
        assert pl.read_parquet(artifact.path).get_column(key).to_list() == [
            "z",
            "x",
            "y",
        ]


@pytest.mark.parametrize("api", ["artifact", "curator"])
def test_hashfilter_uses_coerced_values(monkeypatch, api):
    from lamindb.errors import ValidationError

    _require_hashfilter()
    _chunk(monkeypatch, 1)
    name, schema = _schema(unique=True, coerce=True)
    with pytest.raises(ValidationError, match="must be unique"):
        _write(
            pl.LazyFrame({name: ["01", "1"]}),
            schema,
            api,
            streaming_unique_backend="hashfilter",
        )


@pytest.mark.parametrize("api", ["artifact", "curator"])
def test_hashfilter_uses_independent_sets_per_constraint(api):
    import lamindb as ln

    _require_hashfilter()
    left, right = [f"column_{uuid4().hex}" for _ in range(2)]
    schema = ln.Schema(
        [
            ln.Feature(name=left, dtype=str, unique=True).save(),
            ln.Feature(name=right, dtype=str, unique=True).save(),
        ]
    ).save()
    frame = pl.LazyFrame({left: ["a", "b"], right: ["b", "a"]})
    assert (
        _write(frame, schema, api, streaming_unique_backend="hashfilter").n_observations
        == 2
    )


@pytest.mark.parametrize("api", ["artifact", "curator"])
@pytest.mark.parametrize("chunk_size", [1, 3])
def test_hashfilter_unsorted_duplicate_never_publishes(monkeypatch, api, chunk_size):
    import lamindb as ln
    from lamindb.errors import ValidationError
    from lamindb.models._lazy_artifact import StreamedLazyArtifact

    _require_hashfilter()
    _chunk(monkeypatch, chunk_size)
    key, lead, schema = _unsorted_unique_schema()
    paths = []
    allocate = StreamedLazyArtifact._allocate_path

    def observe(writer):
        allocate(writer)
        paths.append(writer.path)

    monkeypatch.setattr(StreamedLazyArtifact, "_allocate_path", observe)
    count = ln.Artifact.objects.count()
    with pytest.raises(ValidationError, match="must be unique"):
        _write(
            pl.LazyFrame({lead: ["a", "b", "c"], key: ["x", "y", "x"]}),
            schema,
            api,
            streaming_unique_backend="hashfilter",
        )
    assert ln.Artifact.objects.count() == count
    assert len(paths) == 1 and not paths[0].exists()


@pytest.mark.parametrize(
    "values",
    [
        [None, "", None, ""],
        [0.0, -0.0, 1.0],
        [float("nan"), 1.0, -float("nan")],
        [None, float("nan"), 0.0],
    ],
)
def test_hashfilter_equality_matches_polars(values):
    _require_hashfilter()
    from polars_hashfilter import BinaryHashSet, update_bool

    frame = pl.DataFrame({"key": values})
    expected = frame.select(pl.struct("key").is_duplicated().any()).item()
    seen = BinaryHashSet()
    first = frame.slice(0, 1).select(update_bool(["key"], seen, nulls="equal"))
    rest = frame.slice(1).select(update_bool(["key"], seen, nulls="equal"))
    assert (not pl.concat([first, rest]).to_series().all()) == expected


def test_hashfilter_composite_key_boundaries():
    _require_hashfilter()
    from polars_hashfilter import BinaryHashSet, update_bool

    frame = pl.DataFrame(
        {"left": ["ab", "a", "ab", None], "right": ["c", "bc", "c", ""]}
    )
    expected = frame.select(pl.struct(frame.columns).is_first_distinct()).to_series()
    actual = frame.select(
        update_bool(frame.columns, BinaryHashSet(), nulls="equal")
    ).to_series()
    assert actual.to_list() == expected.to_list()


@pytest.mark.parametrize("api", ["artifact", "curator"])
def test_parallel_validation_preserves_order(monkeypatch, api):
    _chunk(monkeypatch, 1)
    name, schema = _schema(sorted_by=True)
    values = list(range(50))
    artifact = _write(pl.LazyFrame({name: values}), schema, api)
    assert artifact.n_observations == 50
    assert pl.read_parquet(artifact.path.as_posix())[name].to_list() == values


@pytest.mark.parametrize("api", ["artifact", "curator"])
def test_worker_exception_does_not_publish(monkeypatch, api):
    import threading

    import lamindb as ln
    from lamindb.curators._streaming_validation import _StreamingValidator

    list(pl.LazyFrame({"warmup": [1]}).collect_batches())
    existing_threads = set(threading.enumerate())
    collect = pl.LazyFrame.collect_batches
    producer_futures = []

    def small_batches(frame, **kwargs):
        batches = collect(frame, chunk_size=1, **kwargs)
        future = getattr(batches, "_fut", None)
        if future is not None:
            producer_futures.append(future)
        return batches

    monkeypatch.setattr(pl.LazyFrame, "collect_batches", small_batches)
    name, schema = _schema()
    original = _StreamingValidator.validate_batch

    def fail(self, batch):
        if batch[name][0] == 5:
            raise ValueError("boom")
        return original(self, batch)

    monkeypatch.setattr(_StreamingValidator, "validate_batch", fail)
    count = ln.Artifact.objects.count()
    with pytest.raises(ValueError, match="boom"):
        _write(pl.LazyFrame({name: list(range(20))}), schema, api)
    assert ln.Artifact.objects.count() == count
    assert all(future.done() for future in producer_futures)
    assert not [
        thread
        for thread in threading.enumerate()
        if thread not in existing_threads and thread.is_alive() and not thread.daemon
    ]


@pytest.mark.parametrize("api", ["artifact", "curator"])
def test_run_based_unique_catches_cross_batch_duplicates(monkeypatch, api):
    from lamindb.errors import ValidationError

    (chr_name, pos_name, ref_name, alt_name), schema = _variant_schema()
    original = pl.LazyFrame.collect_batches
    monkeypatch.setattr(
        pl.LazyFrame,
        "collect_batches",
        lambda frame, **kwargs: original(frame, chunk_size=2, **kwargs),
    )
    frame = pl.LazyFrame(
        {
            chr_name: ["1", "1", "1"],
            pos_name: [1, 1, 1],
            ref_name: ["A", "A", "A"],
            alt_name: ["C", "G", "C"],
        }
    )
    with pytest.raises(ValidationError, match="must be unique"):
        _write(frame, schema, api)


@pytest.mark.parametrize("api", ["artifact", "curator"])
@pytest.mark.parametrize("duplicate", [False, True])
def test_sorted_unique_run_preserves_nanoseconds(monkeypatch, api, duplicate):
    import lamindb as ln
    from lamindb.errors import ValidationError

    time = ln.Feature(name=f"time_{uuid4().hex}", dtype="datetime64[ns]").save()
    value = ln.Feature(name=f"value_{uuid4().hex}", dtype=str).save()
    schema = ln.Schema(
        [time, value], sorted_by=[time.name], unique=[time.name, value.name]
    ).save()
    _chunk(monkeypatch, 1)
    timestamps = [1_000_000_001, 1_000_000_001 if duplicate else 1_000_000_002]
    frame = pl.DataFrame(
        {
            time.name: pl.Series(timestamps).cast(pl.Datetime("ns")),
            value.name: ["same", "same"],
        }
    ).lazy()
    if duplicate:
        with pytest.raises(ValidationError, match="must be unique"):
            _write(frame, schema, api)
    else:
        assert _write(frame, schema, api).n_observations == 2


@pytest.mark.parametrize("api", ["artifact", "curator"])
def test_run_based_unique_allows_extra_columns_when_unique(monkeypatch, api):
    (chr_name, pos_name, ref_name, alt_name), schema = _variant_schema()
    original = pl.LazyFrame.collect_batches
    monkeypatch.setattr(
        pl.LazyFrame,
        "collect_batches",
        lambda frame, **kwargs: original(frame, chunk_size=2, **kwargs),
    )
    frame = pl.LazyFrame(
        {
            chr_name: ["1", "1", "1", "1"],
            pos_name: [1, 1, 1, 2],
            ref_name: ["A", "A", "A", "G"],
            alt_name: ["C", "G", "T", "A"],
        }
    )
    artifact = _write(frame, schema, api)
    assert artifact.n_observations == 4


@pytest.mark.parametrize("api", ["artifact", "curator"])
def test_run_based_unique_catches_same_batch_duplicates(api):
    from lamindb.errors import ValidationError

    (chr_name, pos_name, ref_name, alt_name), schema = _variant_schema()
    frame = pl.LazyFrame(
        {
            chr_name: ["1", "1"],
            pos_name: [1, 1],
            ref_name: ["A", "A"],
            alt_name: ["C", "C"],
        }
    )
    with pytest.raises(ValidationError, match="must be unique"):
        _write(frame, schema, api)


@pytest.mark.parametrize("api", ["artifact", "curator"])
def test_run_based_unique_allows_non_run_nested_column(monkeypatch, api):
    (chr_name, pos_name, payload_name), schema = _payload_schema()
    original = pl.LazyFrame.collect_batches
    monkeypatch.setattr(
        pl.LazyFrame,
        "collect_batches",
        lambda frame, **kwargs: original(frame, chunk_size=1, **kwargs),
    )
    frame = pl.LazyFrame(
        {
            chr_name: ["1", "1", "2"],
            pos_name: [1, 1, 1],
            payload_name: [["A"], ["B"], ["A"]],
        }
    )
    artifact = _write(frame, schema, api)
    assert artifact.n_observations == 3


@pytest.mark.parametrize("api", ["artifact", "curator"])
def test_float_unique_keys_warn_best_effort(api):
    name, schema = _float_schema(unique=True, sorted_by=True)
    with pytest.warns(UserWarning, match="best effort"):
        artifact = _write(pl.LazyFrame({name: [1.0, float("nan")]}), schema, api)
    assert artifact.n_observations == 2


@pytest.mark.parametrize("api", ["artifact", "curator"])
def test_non_float_unique_keys_do_not_warn(api):
    name, schema = _schema(unique=True, sorted_by=True)
    with warnings.catch_warnings(record=True) as captured:
        warnings.simplefilter("always")
        artifact = _write(pl.LazyFrame({name: [1, 2]}), schema, api)
    assert artifact.n_observations == 2
    assert not captured


@pytest.mark.parametrize("api", ["artifact", "curator"])
def test_missing_collect_batches_has_clear_error(monkeypatch, api):
    name, schema = _schema()
    monkeypatch.delattr(pl.LazyFrame, "collect_batches")
    with pytest.raises(RuntimeError, match="1.34.0"):
        _write(pl.LazyFrame({name: [1]}), schema, api)


def test_old_polars_version_is_rejected(monkeypatch):
    name, schema = _schema()
    monkeypatch.setattr(pl, "__version__", "1.33.1")
    with pytest.raises(RuntimeError, match="1.34.0"):
        _write(pl.LazyFrame({name: [1]}), schema, "artifact")


@pytest.mark.parametrize("api", ["artifact", "curator"])
def test_annotation_failure_rolls_back_publication(monkeypatch, api):
    import lamindb as ln
    import lamindb.curators.core as core
    from lamindb.models._lazy_artifact import StreamedLazyArtifact

    name, schema = _schema()
    before = ln.Artifact.objects.count()

    def fail(*args, **kwargs):
        raise RuntimeError("annotation failed")

    monkeypatch.setattr(core, "annotate_artifact", fail)
    allocated = []
    allocate = StreamedLazyArtifact._allocate_path

    def observe(writer):
        allocate(writer)
        allocated.append(writer.path)

    monkeypatch.setattr(StreamedLazyArtifact, "_allocate_path", observe)
    with pytest.raises(RuntimeError, match="annotation failed"):
        _write(pl.LazyFrame({name: [1]}), schema, api)
    assert ln.Artifact.objects.count() == before
    assert len(allocated) == 1 and not allocated[0].exists()


@pytest.mark.parametrize("api", ["artifact", "curator"])
def test_streaming_annotates_labels_from_all_batches(monkeypatch, api):
    import lamindb as ln
    from lamindb.models.schema import ArtifactSchema

    labels = [ln.ULabel(name=f"label_{uuid4().hex}").save() for _ in range(2)]
    feature = ln.Feature(name=f"category_{uuid4().hex}", dtype=ln.ULabel).save()
    schema = ln.Schema([feature]).save()
    original = pl.LazyFrame.collect_batches
    monkeypatch.setattr(
        pl.LazyFrame,
        "collect_batches",
        lambda frame, **kwargs: original(frame, chunk_size=1, **kwargs),
    )
    artifact = _write(
        pl.LazyFrame({feature.name: [label.name for label in labels]}), schema, api
    )
    assert set(artifact.ulabels.values_list("uid", flat=True)) == {
        label.uid for label in labels
    }
    assert ArtifactSchema.objects.filter(artifact=artifact, slot="columns").exists()


@pytest.mark.parametrize("api", ["artifact", "curator"])
def test_streaming_preserves_external_features(api):
    import lamindb as ln

    name, schema = _schema()
    external = ln.Feature(name=f"external_{uuid4().hex}", dtype=str).save()
    frame = pl.LazyFrame({name: [1]})
    key = f"streaming/{uuid4().hex}.parquet"
    if api == "artifact":
        artifact = ln.Artifact.from_dataframe(
            frame, key=key, schema=schema, features={external.name: "value"}
        ).save()
    else:
        artifact = ln.curators.DataFrameCurator(
            frame, schema, features={external.name: "value"}
        ).save_artifact(key=key)
    assert artifact.features.get_values()[external.name] == "value"


@pytest.mark.parametrize("api", ["artifact", "curator"])
@pytest.mark.parametrize("case", ["valid", "missing", "invalid", "invalid_rows"])
def test_streaming_external_slot(monkeypatch, api, case):
    import lamindb as ln
    from lamindb.errors import ValidationError

    column = ln.Feature(name=f"column_{uuid4().hex}", dtype=int, min_value=0).save()
    external = ln.Feature(name=f"external_{uuid4().hex}", dtype=int, min_value=1).save()
    external_schema = ln.Schema([external]).save()
    schema = ln.Schema(
        [column], slots={"__external__": external_schema}, otype="DataFrame"
    ).save()
    features = (
        None if case == "missing" else {external.name: 0 if case == "invalid" else 3}
    )
    frame = pl.LazyFrame({column.name: [-1 if case == "invalid_rows" else 1]})
    key = f"streaming/{uuid4().hex}.parquet"
    if api == "artifact":
        pending = ln.Artifact.from_dataframe(
            frame, key=key, schema=schema, features=features
        )
        save = pending.save
    else:
        curator = ln.curators.DataFrameCurator(frame, schema, features=features)
        save = lambda: curator.save_artifact(key=key)
    count = ln.Artifact.objects.count()
    if case != "valid":
        with pytest.raises(ValidationError):
            save()
        assert ln.Artifact.objects.count() == count
    else:
        artifact = save()
        assert artifact.features.get_values()[external.name] == 3
        assert artifact.schema_id == schema.id
        assert pl.read_parquet(artifact.path).columns == [column.name]


def test_streaming_rejects_non_external_slots():
    import lamindb as ln
    from lamindb.errors import ValidationError

    name, base = _schema()
    schema = ln.Schema(
        list(base.members), slots={"attrs": base}, otype="DataFrame"
    ).save()
    artifact = ln.Artifact.from_dataframe(
        pl.LazyFrame({name: [1]}), schema=schema, key=f"streaming/{uuid4().hex}.parquet"
    )
    with pytest.raises(ValidationError, match="slots are unsupported"):
        artifact.save()


@pytest.mark.parametrize(
    "phase", ["sink", "publish", "annotation", "published", "committed"]
)
def test_keyboard_interrupt_cleans_only_unpublished(monkeypatch, phase):
    import lamindb as ln
    from lamindb.models._lazy_artifact import StreamedLazyArtifact

    name, schema = _schema()
    artifact = ln.Artifact.from_dataframe(
        pl.LazyFrame({name: [1]}), schema=schema, key=f"streaming/{uuid4().hex}.parquet"
    )
    writer = artifact._streaming_writer
    target = writer.path
    count = ln.Artifact.objects.count()
    if phase == "sink":

        def interrupt(frame, destination, **kwargs):
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_bytes(b"partial")
            raise KeyboardInterrupt("sink interrupted")

        monkeypatch.setattr(pl.LazyFrame, "sink_parquet", interrupt)
    elif phase == "publish":

        def interrupt(writer):
            raise KeyboardInterrupt("publish interrupted")

        monkeypatch.setattr(StreamedLazyArtifact, "_publish", interrupt)
    elif phase == "annotation":
        import lamindb.curators.core as core

        def interrupt(*args, **kwargs):
            raise KeyboardInterrupt("annotation interrupted")

        monkeypatch.setattr(core, "annotate_artifact", interrupt)
    else:
        original = StreamedLazyArtifact._publish

        def interrupt(writer):
            original(writer)
            if phase == "committed":
                writer._result = None
            raise KeyboardInterrupt("after publish")

        monkeypatch.setattr(StreamedLazyArtifact, "_publish", interrupt)
    with pytest.raises(KeyboardInterrupt):
        artifact.save()
    published = phase in {"published", "committed"}
    assert target.exists() == published
    assert ln.Artifact.objects.count() == count + published
    if phase == "annotation":
        with pytest.raises(ValueError, match="sink failed"):
            artifact.save()


@pytest.mark.parametrize("phase", ["sink", "publish"])
def test_keyboard_interrupt_preserves_original_if_cleanup_fails(monkeypatch, phase):
    import lamindb as ln
    from lamindb.models._lazy_artifact import StreamedLazyArtifact

    name, schema = _schema()
    artifact = ln.Artifact.from_dataframe(
        pl.LazyFrame({name: [1]}), schema=schema, key=f"streaming/{uuid4().hex}.parquet"
    )

    def interrupt(*args, **kwargs):
        raise KeyboardInterrupt("original interruption")

    def fail_cleanup(writer):
        raise OSError("cleanup error")

    if phase == "sink":
        monkeypatch.setattr(pl.LazyFrame, "sink_parquet", interrupt)
    else:
        monkeypatch.setattr(StreamedLazyArtifact, "_publish", interrupt)
    monkeypatch.setattr(StreamedLazyArtifact, "_cleanup", fail_cleanup)
    with pytest.raises(KeyboardInterrupt, match="original interruption") as error:
        artifact.save()
    assert any("cleanup error" in note for note in error.value.__notes__)


@pytest.mark.parametrize("suffix", [".parquet", ".lance"])
def test_worker_keyboard_interrupt_cleans_output(monkeypatch, suffix):
    import lamindb as ln
    from lamindb.curators._streaming_validation import _StreamingValidator

    if suffix == ".lance":
        pytest.importorskip("lancedb")
    name, schema = _schema()
    _chunk(monkeypatch, 1)
    original = _StreamingValidator.validate_batch

    def interrupt(self, batch):
        if batch[name][0] == 2:
            raise KeyboardInterrupt("worker interrupted")
        return original(self, batch)

    monkeypatch.setattr(_StreamingValidator, "validate_batch", interrupt)
    artifact = ln.Artifact.from_dataframe(
        pl.LazyFrame({name: [1, 2, 3]}),
        key=f"streaming/{uuid4().hex}{suffix}",
        schema=schema,
    )
    target = artifact._streaming_writer.path
    count = ln.Artifact.objects.count()
    with pytest.raises(KeyboardInterrupt, match="worker interrupted"):
        artifact.save()
    assert not target.exists()
    assert ln.Artifact.objects.count() == count


@pytest.mark.parametrize("pushdown", ["projection", "predicate", "limit"])
def test_pushdown_is_rejected(monkeypatch, pushdown):
    import polars.io.plugins

    name, schema = _schema()
    original = polars.io.plugins.register_io_source

    def inject(source, **kwargs):
        columns = [name] if pushdown == "projection" else None
        predicate = pl.col(name) > 0 if pushdown == "predicate" else None
        limit = 1 if pushdown == "limit" else None
        with pytest.raises(RuntimeError, match="Pushdown"):
            next(source(columns, predicate, limit, None))
        return original(source, **kwargs)

    monkeypatch.setattr(polars.io.plugins, "register_io_source", inject)
    assert _write(pl.LazyFrame({name: [1, 2]}), schema, "artifact").n_observations == 2


def test_exact_key_multipart_cleanup_and_retries():
    from lamindb.models._lazy_artifact import StreamedLazyArtifact

    class Filesystem:
        def __init__(self):
            self.aborted = []

        def split_path(self, path):
            return "bucket", "target/file.parquet", None

        def call_s3(self, method, **kwargs):
            assert kwargs["Bucket"] == "bucket"
            if method == "abort_multipart_upload":
                self.aborted.append((kwargs["Key"], kwargs["UploadId"]))
                return {}
            if method == "list_parts":
                return {"Parts": [{"PartNumber": 1}]} if len(self.aborted) == 1 else {}
            assert kwargs["Prefix"] == "target/file.parquet"
            if "KeyMarker" not in kwargs:
                return {
                    "Uploads": [
                        {"Key": "target/file.parquet", "UploadId": "old"},
                        {"Key": "target/file.parquet-other", "UploadId": "other"},
                    ],
                    "IsTruncated": True,
                    "NextKeyMarker": "target/file.parquet",
                    "NextUploadIdMarker": "old",
                }
            return {
                "Uploads": [{"Key": "target/file.parquet", "UploadId": "new"}],
                "IsTruncated": False,
            }

    class Path:
        fs = Filesystem()

        def as_posix(self):
            return "s3://bucket/target/file.parquet"

    writer = StreamedLazyArtifact.__new__(StreamedLazyArtifact)
    writer.path = Path()
    writer._abort_uploads({"old"})
    assert writer.path.fs.aborted == [("target/file.parquet", "new")] * 2


def test_lance_multipart_cleanup_selects_dataset_prefix():
    from lamindb.models._lazy_artifact import StreamedLazyArtifact

    class Filesystem:
        def __init__(self):
            self.aborted = []

        def split_path(self, path):
            return "bucket", "target/data.lance", None

        def call_s3(self, method, **kwargs):
            if method == "abort_multipart_upload":
                self.aborted.append((kwargs["Key"], kwargs["UploadId"]))
                return {}
            if method == "list_parts":
                return {"Parts": [{}]} if len(self.aborted) == 1 else {}
            assert kwargs["Prefix"] == "target/data.lance/"
            if "KeyMarker" not in kwargs:
                return {
                    "Uploads": [
                        {"Key": "target/data.lance/old", "UploadId": "old"},
                        {"Key": "target/data.lance-other/file", "UploadId": "other"},
                    ],
                    "IsTruncated": True,
                    "NextKeyMarker": "target/data.lance/old",
                    "NextUploadIdMarker": "old",
                }
            return {
                "Uploads": [{"Key": "target/data.lance/new", "UploadId": "new"}],
                "IsTruncated": False,
            }

    class Path:
        fs = Filesystem()

        def as_posix(self):
            return "s3://bucket/target/data.lance"

    writer = StreamedLazyArtifact.__new__(StreamedLazyArtifact)
    writer.path = Path()
    writer._abort_lance_uploads({("target/data.lance/old", "old")})
    assert writer.path.fs.aborted == [("target/data.lance/new", "new")] * 2


@pytest.mark.parametrize("lance", [False, True])
@pytest.mark.parametrize("outcome", ["gone", "missing", "remaining"])
def test_multipart_abort_error_handling(monkeypatch, lance, outcome):
    from lamindb.models._lazy_artifact import StreamedLazyArtifact

    class Filesystem:
        attempts = 0

        def split_path(self, path):
            return "bucket", "target", None

        def call_s3(self, method, **kwargs):
            assert kwargs == {
                "Bucket": "bucket",
                "Key": "target/part" if lance else "target",
                "UploadId": "new",
            }
            if method == "abort_multipart_upload":
                self.attempts += 1
                if outcome in {"gone", "missing"}:
                    cause = OSError("S3 error")
                    cause.response = {
                        "Error": {
                            "Code": "NoSuchUpload" if outcome == "gone" else "Other"
                        }
                    }
                    raise FileNotFoundError("missing") from cause
                return {}
            return {"Parts": [{}]}

    class Path:
        fs = Filesystem()

        def as_posix(self):
            return "s3://bucket/target"

    writer = StreamedLazyArtifact.__new__(StreamedLazyArtifact)
    writer.path = Path()
    if lance:
        monkeypatch.setattr(
            writer, "_lance_multipart_uploads", lambda: {("target/part", "new")}
        )
        abort = writer._abort_lance_uploads
    else:
        monkeypatch.setattr(writer, "_multipart_uploads", lambda: {"new"})
        abort = writer._abort_uploads
    if outcome == "gone":
        abort(set())
        assert writer.path.fs.attempts == 1
    elif outcome == "missing":
        with pytest.raises(FileNotFoundError, match="missing"):
            abort(set())
        assert writer.path.fs.attempts == 1
    else:
        with pytest.raises(RuntimeError, match="still has parts after repeated aborts"):
            abort(set())
        assert writer.path.fs.attempts == 3


@pytest.mark.parametrize("api", ["artifact", "curator"])
@pytest.mark.parametrize("backend", ["auto", "polars", "hashfilter"])
def test_s3_direct_sink_and_failure(monkeypatch, api, backend):
    import tempfile

    import lamindb as ln
    from lamindb.models._lazy_artifact import StreamedLazyArtifact
    from upath import UPath

    if backend == "hashfilter":
        _require_hashfilter()
    moto = pytest.importorskip("moto.server")
    boto3 = pytest.importorskip("boto3")
    server = moto.ThreadedMotoServer(ip_address="127.0.0.1", port=0, verbose=False)
    server.start()
    try:
        bucket = f"streaming-{uuid4().hex}"
        host, port = server.get_host_and_port()
        endpoint = f"http://{host}:{port}"
        client = boto3.client(
            "s3",
            endpoint_url=endpoint,
            aws_access_key_id="testing",
            aws_secret_access_key="testing",  # noqa: S106
            region_name="us-east-1",
        )
        client.create_bucket(Bucket=bucket)
        monkeypatch.setenv("AWS_ACCESS_KEY_ID", "testing")
        monkeypatch.setenv("AWS_SECRET_ACCESS_KEY", "testing")
        monkeypatch.setenv("AWS_DEFAULT_REGION", "us-east-1")
        storage = ln.Storage(
            root=f"s3://{bucket}?endpoint_url={endpoint}",
            type="s3",
            instance_uid=ln.setup.settings.instance.uid,
            _skip_preparation=True,
        ).save()
        name, schema = _schema(minimum=0, unique=backend != "polars")
        with monkeypatch.context() as patch:

            def unexpected(*args, **kwargs):
                pytest.fail("Streaming must not stage, scan, or read its output")

            patch.setattr(tempfile, "TemporaryDirectory", unexpected)
            patch.setattr(pl, "scan_parquet", unexpected)
            fs_path_type = type(storage.path)
            original_open = fs_path_type.open

            def checked_open(path, *args, **kwargs):
                if path.suffix == ".parquet":
                    unexpected()
                return original_open(path, *args, **kwargs)

            patch.setattr(fs_path_type, "open", checked_open)
            artifact = _write(
                pl.LazyFrame({name: [1, 2]}),
                schema,
                api,
                storage=storage,
                streaming_unique_backend=backend,
            )
        assert artifact.n_observations == 2
        with artifact.path.open("rb") as file:
            assert pl.read_parquet(file)[name].to_list() == [1, 2]

        if backend == "polars" and api == "artifact":
            from io import BytesIO

            from lamindb.errors import ValidationError

            existing_name, existing_schema = _schema(unique=True, sorted_by=True)
            for suffix in (".parquet", ".csv"):
                for values in ([1, 2, 3], [1, 2, 2]):
                    existing = storage.path / f"existing/{uuid4().hex}{suffix}"
                    data = pl.DataFrame({existing_name: values})
                    buffer = BytesIO()
                    if suffix == ".parquet":
                        data.write_parquet(buffer)
                    else:
                        buffer.write(data.write_csv().encode())
                    with existing.open("wb") as file:
                        file.write(buffer.getvalue())
                    with existing.open("rb") as file:
                        original = file.read()
                    count_before = ln.Artifact.objects.count()
                    keys_before = {
                        item["Key"]
                        for item in client.list_objects_v2(Bucket=bucket).get(
                            "Contents", []
                        )
                    }
                    with monkeypatch.context() as patch:
                        _chunk(patch, 1)

                        def no_sink(*args, **kwargs):
                            pytest.fail(
                                "In-place validation must not write a dataframe"
                            )

                        patch.setattr(pl.LazyFrame, "sink_parquet", no_sink)
                        patch.setattr(pl.LazyFrame, "sink_csv", no_sink)
                        if values[-1] == 2:
                            with pytest.raises(ValidationError, match="must be unique"):
                                ln.Artifact.from_dataframe(
                                    existing, schema=existing_schema
                                )
                            assert ln.Artifact.objects.count() == count_before
                        else:
                            result = ln.Artifact.from_dataframe(
                                existing, schema=existing_schema
                            ).save()
                            assert result.path == existing
                            assert result.n_observations == 3
                    with existing.open("rb") as file:
                        assert file.read() == original
                    assert {
                        item["Key"]
                        for item in client.list_objects_v2(Bucket=bucket).get(
                            "Contents", []
                        )
                    } == keys_before
            import importlib.util

            formats = [".csv", ".tsv"]
            if importlib.util.find_spec("lancedb") is not None:
                formats.append(".lance")
            for suffix in formats:
                for selected_schema in (None, schema):
                    pending = ln.Artifact.from_dataframe(
                        pl.LazyFrame({name: [7, 8]}),
                        schema=selected_schema,
                        storage=storage,
                        key=f"streaming/{uuid4().hex}{suffix}",
                    )
                    target = pending._streaming_writer.path
                    assert not target.exists()
                    result = pending.save()
                    assert result.path == target
                    if suffix == ".lance":
                        assert result.via.lance.open().count_rows() == 2
                    else:
                        with result.path.open("rb") as file:
                            separator = "\t" if suffix == ".tsv" else ","
                            assert pl.read_csv(file, separator=separator)[
                                name
                            ].to_list() == [7, 8]

            if ".lance" in formats:
                import lamindb.core.storage._lance as lance_module

                pending = ln.Artifact.from_dataframe(
                    pl.LazyFrame({name: [1]}),
                    schema=schema,
                    storage=storage,
                    key=f"streaming/{uuid4().hex}.lance",
                )
                target = pending._streaming_writer.path

                class FailingConnection:
                    def create_table(self, *args, **kwargs):
                        with (target / "partial").open("wb") as file:
                            file.write(b"partial")
                        bucket_name, prefix, _ = target.fs.split_path(target.as_posix())
                        client.create_multipart_upload(
                            Bucket=bucket_name, Key=f"{prefix}/uncommitted"
                        )
                        raise OSError("injected Lance S3 failure")

                class FailingLanceDB:
                    @staticmethod
                    def connect(*args, **kwargs):
                        return FailingConnection()

                count = ln.Artifact.objects.count()
                with monkeypatch.context() as patch:
                    patch.setattr(
                        lance_module, "import_lancedb", lambda: FailingLanceDB()
                    )
                    with pytest.raises(OSError, match="injected Lance S3 failure"):
                        pending.save()
                assert ln.Artifact.objects.count() == count
                assert not target.exists()
                assert not client.list_multipart_uploads(Bucket=bucket).get("Uploads")

        if backend == "polars" and api == "artifact":
            for deferred_schema in (None, schema):
                original_sink = pl.LazyFrame.sink_parquet
                destinations = []

                def observe_sink(
                    frame,
                    destination,
                    _destinations=destinations,
                    _sink=original_sink,
                    **kwargs,
                ):
                    _destinations.append(str(destination))
                    return _sink(frame, destination, **kwargs)

                with monkeypatch.context() as patch:
                    patch.setattr(pl.LazyFrame, "sink_parquet", observe_sink)
                    patch.setattr(tempfile, "TemporaryDirectory", unexpected)
                    patch.setattr(pl, "scan_parquet", unexpected)
                    fs_path_type = type(storage.path)
                    original_open = fs_path_type.open

                    def checked_open(path, *args, _open=original_open, **kwargs):
                        if path.suffix == ".parquet":
                            unexpected()
                        return _open(path, *args, **kwargs)

                    patch.setattr(fs_path_type, "open", checked_open)
                    pending = ln.Artifact.from_dataframe(
                        pl.LazyFrame({name: [5, 6]}),
                        schema=deferred_schema,
                        storage=storage,
                        key=f"streaming/{uuid4().hex}.parquet",
                    )
                    target = pending._streaming_writer.path
                    assert not target.exists() and not destinations
                    result = pending.save()
                    assert destinations == [target.as_posix()]
                    assert result.path == target
                    result.save()
                    assert destinations == [target.as_posix()]
                with result.path.open("rb") as file:
                    assert pl.read_parquet(file)[name].to_list() == [5, 6]

            external = ln.Feature(name=f"external_{uuid4().hex}", dtype=str).save()
            key = f"streaming/{uuid4().hex}.parquet"
            frame = pl.LazyFrame({name: [8, 9]})
            saved = ln.Artifact.from_dataframe(frame, key=key, storage=storage).save()
            matched = ln.Artifact.from_dataframe(
                frame,
                key=key,
                storage=storage,
                features={external.name: "value"},
            ).save()
            assert matched.uid == saved.uid
            assert matched.features.get_values()[external.name] == "value"

        if backend != "polars":
            from lamindb.errors import ValidationError

            _chunk(monkeypatch, 1)
            count = ln.Artifact.objects.count()
            with pytest.raises(ValidationError, match="must be unique"):
                _write(
                    pl.LazyFrame({name: [1, 2, 1]}),
                    schema,
                    api,
                    storage=storage,
                    streaming_unique_backend=backend,
                )
            assert ln.Artifact.objects.count() == count

        other = client.create_multipart_upload(Bucket=bucket, Key="unrelated")[
            "UploadId"
        ]

        created_uploads = []

        def fail_sink(frame, destination, **kwargs):
            key = UPath(destination).path.split("/", 1)[1]
            upload_id = client.create_multipart_upload(Bucket=bucket, Key=key)[
                "UploadId"
            ]
            created_uploads.append((key, upload_id))
            raise OSError("injected write failure")

        monkeypatch.setattr(pl.LazyFrame, "sink_parquet", fail_sink)
        count = ln.Artifact.objects.count()
        with pytest.raises(OSError, match="injected write failure"):
            _write(pl.LazyFrame({name: [1]}), schema, api, storage=storage)
        assert ln.Artifact.objects.count() == count
        if backend == "polars" and api == "artifact":

            def interrupted_sink(frame, destination, **kwargs):
                key = UPath(destination).path.split("/", 1)[1]
                client.create_multipart_upload(Bucket=bucket, Key=key)
                raise KeyboardInterrupt("injected interrupt")

            with monkeypatch.context() as patch:
                patch.setattr(pl.LazyFrame, "sink_parquet", interrupted_sink)
                with pytest.raises(KeyboardInterrupt, match="injected interrupt"):
                    _write(pl.LazyFrame({name: [1]}), schema, api, storage=storage)
            assert ln.Artifact.objects.count() == count
            uploads = client.list_multipart_uploads(Bucket=bucket).get("Uploads", [])
            assert [(item["Key"], item["UploadId"]) for item in uploads] == [
                ("unrelated", other)
            ]
            with monkeypatch.context() as patch:
                patch.setattr(pl.LazyFrame, "sink_csv", fail_sink)
                for selected_schema in (None, schema):
                    with pytest.raises(OSError, match="injected write failure"):
                        ln.Artifact.from_dataframe(
                            pl.LazyFrame({name: [1]}),
                            key=f"streaming/{uuid4().hex}.csv",
                            schema=selected_schema,
                            storage=storage,
                        ).save()
                    assert ln.Artifact.objects.count() == count
            with pytest.raises(OSError, match="injected write failure"):
                ln.Artifact.from_dataframe(
                    pl.LazyFrame({name: [1]}),
                    key=f"streaming/{uuid4().hex}.parquet",
                    storage=storage,
                ).save()
            assert ln.Artifact.objects.count() == count
        cleaned = []
        cleanup = StreamedLazyArtifact._cleanup

        def fail_abort(*args):
            raise RuntimeError("abort failed")

        def track_cleanup(writer):
            cleaned.append(writer.path)
            cleanup(writer)

        with monkeypatch.context() as patch:
            patch.setattr(StreamedLazyArtifact, "_abort_uploads", fail_abort)
            patch.setattr(StreamedLazyArtifact, "_cleanup", track_cleanup)
            with pytest.raises(RuntimeError, match="abort failed"):
                _write(pl.LazyFrame({name: [1]}), schema, api, storage=storage)
        assert len(cleaned) == 1 and not cleaned[0].exists()
        assert ln.Artifact.objects.count() == count
        key, upload_id = created_uploads[-1]
        client.abort_multipart_upload(Bucket=bucket, Key=key, UploadId=upload_id)
        uploads = client.list_multipart_uploads(Bucket=bucket).get("Uploads", [])
        assert [(item["Key"], item["UploadId"]) for item in uploads] == [
            ("unrelated", other)
        ]
    finally:
        if "storage" in locals():
            fs = storage.path.fs
            if fs._s3creator is not None:
                fs.close_session(fs.loop, fs._s3creator)
        if "client" in locals():
            client.close()
        server.stop()
