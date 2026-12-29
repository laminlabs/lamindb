import struct

import lamindb as ln
import numpy as np
import pandas as pd
import pytest
from django.db import transaction
from lamindb.curators.core import _is_sorted
from lamindb.errors import InvalidArgument, ValidationError

pl = pytest.importorskip("polars")
pa = pytest.importorskip("pyarrow")
duckdb = pytest.importorskip("duckdb")


@pytest.fixture(autouse=True)
def isolate_records():
    with transaction.atomic():
        yield
        transaction.set_rollback(True)


def _ieee_float(value):
    bits = struct.unpack(">q", struct.pack(">d", value))[0]
    return bits ^ 0x7FFFFFFFFFFFFFFF if bits < 0 else bits


def _ieee_compare(left, right, ascending):
    if isinstance(left, dict) or isinstance(right, dict):
        for field in left or right:
            comparison = _ieee_compare(
                None if left is None else left[field],
                None if right is None else right[field],
                ascending,
            )
            if comparison:
                return comparison
        return 0
    if left is None or right is None:
        return (left is None) - (right is None)
    if isinstance(left, list):
        for a, b in zip(left, right):
            comparison = _ieee_compare(a, b, ascending)
            if comparison:
                return comparison
        comparison = (len(left) > len(right)) - (len(left) < len(right))
    else:
        if isinstance(left, float):
            left, right = _ieee_float(left), _ieee_float(right)
        comparison = (left > right) - (left < right)
    return comparison if ascending else -comparison


@pytest.mark.parametrize("descending", [False, True])
@pytest.mark.parametrize("backend", ["pandas", "arrow", "polars", "lazy"])
@pytest.mark.parametrize(
    "values,dtype",
    [
        ([0.0, -0.0, None], pa.float64()),
        ([float("nan"), 1.0, None], pa.float64()),
        ([[-1, None], [-1, 2]], pa.list_(pa.int64())),
        ([{"x": None}, {"x": 1}], pa.struct([("x", pa.int64())])),
        ([None, {"x": None}, {"x": 1}], pa.struct([("x", pa.int64())])),
    ],
)
def test_modes_against_engine_oracles(values, dtype, backend, descending):
    table = pa.table({"value": pa.array(values, type=dtype, from_pandas=False)})
    if backend == "pandas":
        frame = pd.DataFrame({"value": table.column("value").to_pylist()})
        table = pa.Table.from_pandas(frame, preserve_index=False)
    elif backend == "arrow":
        frame = table.to_pandas(types_mapper=pd.ArrowDtype)
    else:
        frame = pl.from_arrow(table)
        if backend == "lazy":
            frame = frame.lazy()

    ascending = not descending
    key = [("value", ascending)]
    rows = table.column("value").to_pylist()
    ieee = all(_ieee_compare(a, b, ascending) <= 0 for a, b in zip(rows, rows[1:]))
    sorted_polars = (
        pl.from_arrow(table)
        .with_row_index("rid")
        .sort(["value", "rid"], descending=[descending, False], nulls_last=True)
    )
    polars = sorted_polars["rid"].to_list() == list(range(len(rows)))
    connection = duckdb.connect()
    connection.register("source", table)
    direction = "DESC" if descending else "ASC"
    ids = connection.sql(
        f"SELECT rid FROM (SELECT row_number() OVER () - 1 AS rid, * FROM source) "
        f"ORDER BY value {direction} NULLS LAST, rid"
    ).fetchall()
    duck = [row[0] for row in ids] == list(range(len(rows)))
    expected = {
        "ieee": ieee,
        "polars": polars,
        "duckdb": duck,
        "portable": ieee and polars and duck,
    }
    for mode, verdict in expected.items():
        assert _is_sorted(frame, key, backend in {"polars", "lazy"}, mode) == verdict


def test_schema_sort_order_persists_and_affects_identity():
    feature = ln.Feature(name="ordering_mode_test", dtype=int).save()
    portable = ln.Schema([feature], sorted_by=[feature.name]).save()
    explicit = ln.Schema(
        [feature], sorted_by=[feature.name], sort_order="portable"
    ).save()
    ieee = ln.Schema([feature], sorted_by=[feature.name], sort_order="ieee").save()
    assert portable.uid == explicit.uid
    assert portable.uid != ieee.uid
    assert ln.Schema.get(uid=ieee.uid).sort_order == "ieee"
    assert ln.Schema.get(uid=portable.uid).sort_order == "portable"
    with pytest.raises(InvalidArgument, match="sort_order"):
        ln.Schema([feature], sorted_by=[feature.name], sort_order="invalid")


@pytest.mark.parametrize("descending", [False, True])
@pytest.mark.parametrize(
    "values",
    [
        [np.array([1, 2]), np.array([1, 3]), np.array([2])],
        [{"x": 1, "y": "a"}, {"x": 1, "y": "b"}, {"x": 2, "y": "a"}],
        [np.array([2]), np.array([1, 3]), np.array([1, 2])],
        [{"x": 2, "y": "a"}, {"x": 1, "y": "b"}, {"x": 1, "y": "a"}],
    ],
)
def test_pandas_simple_nested_fast_path_matches_all_modes(values, descending):
    frame = pd.DataFrame({"value": values})
    key = [("value", not descending)]
    table = pa.Table.from_pandas(frame, preserve_index=False)
    polars_ids = (
        pl.from_arrow(table)
        .with_row_index("rid")
        .sort(["value", "rid"], descending=[descending, False], nulls_last=True)["rid"]
        .to_list()
    )
    connection = duckdb.connect()
    connection.register("source", table)
    direction = "DESC" if descending else "ASC"
    duck_ids = connection.sql(
        f"SELECT rid FROM (SELECT row_number() OVER () - 1 AS rid, * FROM source) "
        f"ORDER BY value {direction} NULLS LAST, rid"
    ).fetchall()
    expected = (
        _is_sorted(frame, key, False, "ieee")
        and polars_ids == list(range(len(values)))
        and [row[0] for row in duck_ids] == list(range(len(values)))
    )
    assert _is_sorted(frame, key, False, "portable") == expected


@pytest.mark.parametrize("backend", ["pandas", "polars", "lazy"])
@pytest.mark.parametrize("mode", ["portable", "ieee", "polars", "duckdb"])
def test_schema_order_is_used_by_curator(backend, mode):
    feature = ln.Feature(name="schema_order_value", dtype=dict, nullable=True).save()
    schema = ln.Schema([feature], sorted_by=[feature.name], sort_order=mode).save()
    values = [{"x": None}, {"x": 1}, None]
    if backend == "pandas":
        frame = pd.DataFrame({feature.name: values})
    else:
        frame = pl.DataFrame(
            {feature.name: pl.Series(values, dtype=pl.Struct({"x": pl.Int64}))}
        )
        if backend == "lazy":
            frame = frame.lazy()
    expected = _is_sorted(frame, [(feature.name, True)], backend != "pandas", mode)
    curator = ln.curators.DataFrameCurator(frame, schema)
    if expected:
        curator.validate()
    else:
        with pytest.raises(ValidationError, match="not sorted"):
            curator.validate()


@pytest.mark.parametrize("via_curator", [False, True])
@pytest.mark.parametrize("valid", [False, True])
def test_lazy_save_validates_the_written_rows_once(via_curator, valid):
    feature = ln.Feature(name="snapshot_key", dtype=int, unique=True).save()
    schema = ln.Schema([feature], sorted_by=[feature.name]).save()
    calls = []

    def generate(batch):
        calls.append(1)
        if len(calls) == 1:
            return pl.DataFrame({"snapshot_key": [1, 2] if valid else [1, 1]})
        return pl.DataFrame({"snapshot_key": [2, 1] if valid else [1, 2]})

    source = pl.LazyFrame({"snapshot_key": [0, 0]}).map_batches(
        generate, schema={"snapshot_key": pl.Int64}, streamable=False
    )

    def save():
        if via_curator:
            return ln.curators.DataFrameCurator(source, schema).save_artifact(
                key="tests/snapshot-curator.parquet"
            )
        return ln.Artifact.from_dataframe(
            source, schema=schema, key="tests/snapshot-constructor.parquet"
        ).save()

    if valid:
        artifact = save()
        assert duckdb.sql(
            "SELECT snapshot_key FROM read_parquet(?) ORDER BY snapshot_key",
            params=[str(artifact.path)],
        ).fetchall() == [(1,), (2,)]
        artifact.delete(permanent=True)
    else:
        with pytest.raises(ValidationError, match="must be unique"):
            save()
    assert len(calls) == 1
