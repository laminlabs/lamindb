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
