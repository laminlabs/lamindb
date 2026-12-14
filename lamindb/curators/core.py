"""Curator utilities.

.. autoclass:: Curator
.. autoclass:: SlotsCurator
.. autoclass:: ComponentCurator
.. autoclass:: CatVector
.. autoclass:: CatLookup
.. autoclass:: DataFrameCatManager

"""

from __future__ import annotations

import copy
import importlib.util
import re
from typing import TYPE_CHECKING, Any, Callable, Literal, cast

import lamindb_setup as ln_setup
import numpy as np
import pandas as pd
import pandera.pandas as pandera
from django.db.models import Q
from lamindb_setup import logger
from lamindb_setup.core import colors
from lamindb_setup.core._docs import doc_args
from lamindb_setup.core.upath import LocalPathClasses
from pandera.engines import pandas_engine

from lamindb.base.dtypes import (
    check_dtype,
    check_pandera_str,
    is_dict_value,
    is_utc_datetime_dtype,
    parse_exact_datetime_dtype,
    tz_is_utc,
)
from lamindb.base.types import FieldAttr  # noqa
from lamindb.base.utils import get_registry_name
from lamindb.core._compat import is_polars_dataframe
from lamindb.models import (
    Artifact,
    Feature,
    Run,
    Schema,
    SQLRecord,
)
from lamindb.models._from_values import (
    _format_values,
    _from_values,
    _is_biorecord,
    build_create_records_hint,
)
from lamindb.models.artifact import (
    data_is_scversedatastructure,
    data_is_soma_experiment,
)
from lamindb.models.feature import (
    _matches_regex,
    _regex_error,
    parse_cat_dtype,
    parse_dtype,
    parse_filter_string,
    resolve_relation_filters,
)
from lamindb.models.query_set import BasicQuerySet, SQLRecordList
from lamindb.models.schema import EXTERNAL_SLOT, external_slot_schema
from lamindb.models.sqlrecord import HasType

from ..errors import InvalidArgument, ValidationError
from ..models._from_values import get_organism_record_from_field
from ..models.feature import get_record_type_from_uid
from ._zarr import validate_zarr_conventions

if TYPE_CHECKING:
    from collections.abc import Iterable

    from anndata import AnnData
    from mudata import MuData
    from pandera.api.polars.container import DataFrameSchema as PolarsDataFrameSchema
    from polars import DataFrame as PolarsDataFrame
    from polars import LazyFrame as PolarsLazyFrame

    try:
        from spatialdata import SpatialData
    except Exception:  # pragma: no cover
        SpatialData = Any
    try:
        from tiledbsoma._experiment import Experiment as SOMAExperiment
    except Exception:  # pragma: no cover
        SOMAExperiment = Any

    from lamindb.core.storage.types import ScverseDataStructures
else:
    AnnData = Any
    MuData = Any
    PolarsDataFrame = Any
    PolarsLazyFrame = Any
    SpatialData = Any
    SOMAExperiment = Any
    ScverseDataStructures = Any


def try_coerce_simple_dtype(series, expected_type: str):
    """Losslessly coerce a Series to `int` or `float`, or return `None`.

    Does not truncate (e.g. `1.1` → `int` fails). Returns the original series
    if it already has the expected pandas dtype, without changing its width.
    """
    if expected_type == "int":
        if pd.api.types.is_integer_dtype(series.dtype):
            return series
        try:
            numeric = pd.to_numeric(series, errors="raise")
        except (TypeError, ValueError):
            return None
        non_null = numeric.dropna()
        if len(non_null) and not bool((non_null == non_null.round()).all()):
            return None
        if numeric.hasnans:
            return numeric.astype("Int64")
        return numeric.astype("int64")
    if expected_type == "float":
        if pd.api.types.is_float_dtype(series.dtype):
            return series
        try:
            return pd.to_numeric(series, errors="raise").astype("float64")
        except (TypeError, ValueError):
            return None
    return None


def _accepts_any_width(series, kind_check) -> bool:
    """True when every value is missing, or the series dtype passes `kind_check`."""
    if series is None:
        return False
    if len(series) == 0 or bool(series.isna().all()):
        return True
    return bool(kind_check(series.dtype))


def _coerce_lossless(series, expected_type: str):
    """Return a lossless coercion, or raise pandera's ParserError."""
    from pandera.errors import ParserError

    coerced = try_coerce_simple_dtype(series, expected_type)
    if coerced is None:
        raise ParserError(
            f"Could not losslessly coerce into {expected_type}",
            failure_cases=series,
        )
    return coerced


def _pandas_regex_check(feature: Feature, pattern: re.Pattern) -> pandera.Check:
    """Build the same full-string check for pandas columns and indexes."""
    # Mapping categoricals directly can produce categorical booleans.
    return pandera.Check(
        lambda series: series.astype(object).map(
            lambda value: _matches_regex(value, pattern)
        ),
        element_wise=False,
        error=_regex_error(feature),
    )


def _pandas_scalar_sort_key(
    item: Any, ascending: bool, nan_is_value: bool, mode: str = "ieee"
) -> tuple:
    if pd.api.types.is_scalar(item) and pd.isna(item):
        if nan_is_value and isinstance(item, (float, np.floating)) and np.isnan(item):
            bits = int(_numpy_float_sort_keys(np.asarray([item]))[0])
            if mode != "ieee":
                return (2, 0)
            return (0 if np.signbit(item) else 2, bits)
        null_high = ascending if mode == "ieee" else mode == "duckdb"
        return (3 if null_high else -1, None)
    if mode == "ieee" and isinstance(item, (float, np.floating)) and item == 0:
        return (1, item, -1 if np.signbit(item) else 0)
    return (1, item, 0)


def _numpy_float_sort_keys(values: np.ndarray) -> np.ndarray:
    """Map floating-point bits to signed integers ordered by IEEE totalOrder."""
    integer_dtype = {2: np.int16, 4: np.int32, 8: np.int64}.get(values.dtype.itemsize)
    if integer_dtype is None:
        raise ValidationError(f"Cannot sort floating-point dtype {values.dtype}")
    values = values.astype(values.dtype.newbyteorder("="), copy=False)
    bits = values.view(integer_dtype)
    return bits ^ (
        (bits >> (values.dtype.itemsize * 8 - 1)) & np.iinfo(integer_dtype).max
    )


def _pandas_arrow_nested_sort_keys(
    values: pd.Series, ascending: bool, mode: str = "ieee"
) -> pd.Series:
    import pyarrow as pa
    import pyarrow.compute as pc

    null_high = ascending if mode == "ieee" else mode == "duckdb"
    missing_key = (1 if null_high else -1, None)

    def keys(array: Any) -> list[tuple]:
        dtype = array.type
        if pa.types.is_struct(dtype):
            if not dtype.num_fields:
                raise ValidationError("Cannot sort an empty struct")
            fields = [
                keys(pc.struct_field(array, [i])) for i in range(dtype.num_fields)
            ]
            return [
                missing_key
                if mode != "ieee" and not array[i].is_valid
                else (0, tuple(row))
                for i, row in enumerate(zip(*fields))
            ]
        if (
            pa.types.is_list(dtype)
            or pa.types.is_large_list(dtype)
            or pa.types.is_fixed_size_list(dtype)
            or pa.types.is_map(dtype)
            or getattr(pa.types, "is_list_view", lambda _: False)(dtype)
            or getattr(pa.types, "is_large_list_view", lambda _: False)(dtype)
        ):
            children = keys(array.values)
            if pa.types.is_fixed_size_list(dtype):
                offsets = [
                    (array.offset + i) * dtype.list_size for i in range(len(array) + 1)
                ]
                ends = offsets[1:]
            elif getattr(pa.types, "is_list_view", lambda _: False)(dtype) or getattr(
                pa.types, "is_large_list_view", lambda _: False
            )(dtype):
                offsets = array.offsets.to_pylist()
                ends = [
                    offset + size
                    for offset, size in zip(offsets, array.sizes.to_pylist())
                ]
            else:
                offsets = array.offsets.to_pylist()
                ends = offsets[1:]
            return [
                missing_key
                if not scalar.is_valid
                else (0, tuple(children[offsets[i] : ends[i]]))
                for i, scalar in enumerate(array)
            ]
        if pa.types.is_nested(dtype):
            raise ValidationError(f"Cannot sort by nested dtype {dtype}")
        if pa.types.is_floating(dtype):
            numbers = array.to_numpy(zero_copy_only=False)
            if mode != "ieee":
                numbers = numbers.copy()
                numbers[np.isnan(numbers)] = np.nan
                numbers[numbers == 0] = 0
            order = _numpy_float_sort_keys(numbers)
            return [
                (0, int(order[i])) if scalar.is_valid else missing_key
                for i, scalar in enumerate(array)
            ]
        return [
            (0, value) if value is not None else missing_key
            for value in array.to_pylist()
        ]

    array = pa.array(values)
    if isinstance(array, pa.ChunkedArray):
        array = array.combine_chunks()
    return pd.Series(keys(array), index=values.index, dtype=object)


def _pandas_list_sort_key(
    value: Any, ascending: bool, nan_is_value: bool, mode: str = "ieee"
) -> tuple:
    def item_key(item: Any) -> tuple:
        if isinstance(item, (list, tuple, np.ndarray)):
            return (1, tuple(item_key(part) for part in item))
        if not pd.api.types.is_scalar(item):
            raise ValidationError(
                f"Cannot sort a pandas list containing {type(item).__name__} values"
            )
        return _pandas_scalar_sort_key(item, ascending, nan_is_value, mode)

    return tuple(item_key(item) for item in value)


def _pandas_struct_sort_keys(
    values: pd.Series, ascending: bool, nan_is_value: bool, mode: str = "ieee"
) -> pd.Series:
    fields: dict[str, Any] = {}

    def collect_fields(tree: dict[str, Any], value: dict) -> None:
        for name, item in value.items():
            if not isinstance(name, str):
                raise ValidationError("Struct field names must be strings")
            if name not in tree:
                tree[name] = None
            if isinstance(item, dict):
                if tree[name] is False:
                    raise ValidationError(f"Cannot sort mixed struct field {name!r}")
                if tree[name] is None:
                    tree[name] = {}
                collect_fields(tree[name], item)
            elif not (pd.api.types.is_scalar(item) and pd.isna(item)):
                if isinstance(tree[name], dict):
                    raise ValidationError(f"Cannot sort mixed struct field {name!r}")
                tree[name] = False

    for value in values:
        if isinstance(value, dict):
            collect_fields(fields, value)
        elif not (pd.api.types.is_scalar(value) and pd.isna(value)):
            raise ValidationError("Cannot sort mixed struct and non-struct values")

    def leaf_paths(tree: dict[str, Any], prefix: tuple[str, ...] = ()):
        for name, child in tree.items():
            path = (*prefix, name)
            if isinstance(child, dict):
                yield from leaf_paths(child, path)
            else:
                yield path

    paths = list(leaf_paths(fields))
    if not paths:
        raise ValidationError("Cannot sort an empty struct")

    def struct_key(value: Any, tree: dict[str, Any]) -> tuple:
        if pd.api.types.is_scalar(value) and pd.isna(value):
            null_high = ascending if mode == "ieee" else mode == "duckdb"
            return (3 if null_high else -1, None)
        if not isinstance(value, dict):
            raise ValidationError("Cannot sort mixed struct and non-struct values")
        result = []
        for name, child in tree.items():
            item = value.get(name)
            if isinstance(child, dict):
                result.append(struct_key(item, child))
            elif isinstance(item, (list, tuple, np.ndarray)):
                result.append(
                    (1, _pandas_list_sort_key(item, ascending, nan_is_value, mode))
                )
            else:
                result.append(
                    _pandas_scalar_sort_key(item, ascending, nan_is_value, mode)
                )
        return (1, tuple(result))

    if mode != "ieee":
        return values.map(lambda value: struct_key(value, fields))

    def sort_key(value: Any) -> tuple:
        result: list[tuple[int, Any]] = []
        for path in paths:
            item = value
            for name in path:
                if pd.api.types.is_scalar(item) and pd.isna(item):
                    break
                if not isinstance(item, dict):
                    raise ValidationError(f"Cannot sort mixed struct field {name!r}")
                item = item.get(name)
            if isinstance(item, (list, tuple, np.ndarray)):
                result.append(
                    (1, _pandas_list_sort_key(item, ascending, nan_is_value, mode))
                )
            elif pd.api.types.is_scalar(item):
                result.append(
                    _pandas_scalar_sort_key(item, ascending, nan_is_value, mode)
                )
            else:
                raise ValidationError(
                    f"Cannot sort a struct containing {type(item).__name__} values"
                )
        return tuple(result)

    return values.map(sort_key)


def _polars_literal_aliases(
    columns: Iterable[str], existing_names: Iterable[str]
) -> dict[str, str]:
    columns = list(columns)
    used_names = set(existing_names) | set(columns)
    aliases = {}
    for i, name in enumerate(dict.fromkeys(columns)):
        if name.startswith("^") and name.endswith("$"):
            alias = f"_lamin_literal_{i}"
            while alias in used_names:
                alias += "_"
            aliases[name] = alias
            used_names.add(alias)
    return aliases


def _polars_with_literal_aliases(data: Any, columns: Iterable[str]):
    names = data.collect_schema().names()
    aliases = _polars_literal_aliases(
        (name for name in columns if name in names), names
    )
    return (data.rename(aliases) if aliases else data), aliases


def _polars_collect_streaming(query: Any) -> Any:
    import polars as pl

    version = tuple(int(part) for part in pl.__version__.split(".")[:2])
    if version < (1, 25):
        return query.collect(streaming=True)
    return query.collect(engine="streaming")


def _polars_alias_struct_fields(value: Any, dtype: Any):
    names = [field.name for field in dtype.fields]
    aliases = _polars_literal_aliases(names, names)
    if aliases:
        value = value.struct.rename_fields([aliases.get(name, name) for name in names])
    return value, aliases


def _polars_has_list(dtype: Any) -> bool:
    import polars as pl

    if isinstance(dtype, pl.List):
        return True
    if isinstance(dtype, pl.Struct):
        return any(_polars_has_list(field.dtype) for field in dtype.fields)
    return False


def _polars_first_difference(comparisons: list[Any]) -> Any:
    import polars as pl

    result = pl.lit(0)
    for comparison in reversed(comparisons):
        result = pl.when(comparison != 0).then(comparison).otherwise(result)
    return result


def _polars_float_sort_key(value: Any, dtype: Any) -> Any:
    import inspect

    import polars as pl

    integer_dtype = pl.Int32 if dtype == pl.Float32 else pl.Int64
    if "dtype" in inspect.signature(pl.Expr.reinterpret).parameters:
        bits = value.reinterpret(dtype=integer_dtype)
        mask = np.iinfo(np.int32 if dtype == pl.Float32 else np.int64).max
        return bits ^ pl.when(bits < 0).then(pl.lit(mask)).otherwise(pl.lit(0))

    def sort_key(batch: pl.Series) -> pl.Series:
        return pl.Series(_numpy_float_sort_keys(batch.to_numpy()), dtype=integer_dtype)

    return value.map_batches(sort_key, return_dtype=integer_dtype, is_elementwise=True)


def _polars_null_compare(previous, current, comparison, ascending, mode, nested):
    import polars as pl

    null_after = not nested or mode == "ieee"
    if nested and mode == "polars":
        null_after = not ascending
    elif nested and mode == "duckdb":
        null_after = ascending
    return (
        pl.when(previous.is_null() & current.is_null())
        .then(0)
        .when(previous.is_null())
        .then(1 if null_after else -1)
        .when(current.is_null())
        .then(-1 if null_after else 1)
        .otherwise(comparison)
    )


def _polars_compare(
    previous: Any,
    current: Any,
    dtype: Any,
    ascending: bool,
    mode: str = "ieee",
    nested: bool = False,
) -> Any:
    """Return -1, 0, or 1 if `previous` sorts before, ties, or sorts after `current`."""
    import polars as pl

    # Struct keys sort by their depth-first leaves, as Parquet sorting columns
    # do. Ancestor nulls become null leaves, matching the serialized values.
    if isinstance(dtype, pl.Struct):
        if not dtype.fields:
            raise ValidationError(f"Cannot sort by nested dtype {dtype}")
        previous, aliases = _polars_alias_struct_fields(previous, dtype)
        if aliases:
            current = current.struct.rename_fields(
                [aliases.get(field.name, field.name) for field in dtype.fields]
            )
        comparison = _polars_first_difference(
            [
                _polars_compare(
                    previous.struct.field(aliases.get(field.name, field.name)),
                    current.struct.field(aliases.get(field.name, field.name)),
                    field.dtype,
                    ascending,
                    mode,
                    True,
                )
                for field in dtype.fields
            ]
        )
        return (
            comparison
            if mode == "ieee"
            else _polars_null_compare(
                previous, current, comparison, ascending, mode, nested
            )
        )
    if dtype.is_nested():
        raise ValidationError(f"Cannot sort by nested dtype {dtype}")
    previous_null, current_null = previous.is_null(), current.is_null()
    if dtype.is_float() and mode == "ieee":
        previous, current = (
            _polars_float_sort_key(previous, dtype),
            _polars_float_sort_key(current, dtype),
        )
    elif isinstance(dtype, (pl.Categorical, pl.Enum)) and mode != "polars":
        previous, current = previous.cast(pl.String), current.cast(pl.String)
    # Nulls go last in both directions.
    null_after = not nested or mode == "ieee"
    if nested and mode == "polars":
        null_after = not ascending
    elif nested and mode == "duckdb":
        null_after = ascending
    result = (
        pl.when(previous_null & current_null)
        .then(0)
        .when(previous_null)
        .then(1 if null_after else -1)
        .when(current_null)
        .then(-1 if null_after else 1)
    )
    if dtype != pl.Null:
        before, after = previous < current, previous > current
        if not ascending:
            before, after = after, before
        result = result.when(before).then(-1).when(after).then(1)
    return result.otherwise(0)


def _polars_sorted_batch(
    batch: Any, sort_keys: list[tuple[str, bool]], previous: Any | None
) -> tuple[bool, Any]:
    import polars as pl

    positions = {name: i for i, name in enumerate(batch.columns)}
    keys = batch.select([pl.nth(positions[name]) for name, _ in sort_keys])
    last = keys.tail(1)
    if previous is not None:
        keys = pl.concat([previous, keys])
    comparisons = [
        _polars_compare(pl.nth(i).shift(1), pl.nth(i), keys.schema[name], ascending)
        for i, (name, ascending) in enumerate(sort_keys)
    ]
    ordered = keys.select(
        (_polars_first_difference(comparisons).slice(1) <= 0).all()
    ).item()
    return ordered, last


def _polars_compare_rows(
    pairs: Any, dtype: Any, ascending: bool, mode: str = "ieee", nested: bool = False
) -> Any:
    """Compare columns `p` and `c` of a LazyFrame into column `cmp`, row by row."""
    import polars as pl

    previous, current = pl.col("p"), pl.col("c")
    if not _polars_has_list(dtype):
        return pairs.select(
            _polars_compare(previous, current, dtype, ascending, mode, nested).alias(
                "cmp"
            )
        )
    if isinstance(dtype, pl.Struct):
        previous, aliases = _polars_alias_struct_fields(previous, dtype)
        if aliases:
            current = current.struct.rename_fields(
                [aliases.get(field.name, field.name) for field in dtype.fields]
            )
        fields = [
            _polars_compare_rows(
                pairs.select(
                    previous.struct.field(aliases.get(field.name, field.name)).alias(
                        "p"
                    ),
                    current.struct.field(aliases.get(field.name, field.name)).alias(
                        "c"
                    ),
                ),
                field.dtype,
                ascending,
                mode,
                True,
            ).rename({"cmp": f"cmp_{i}"})
            for i, field in enumerate(dtype.fields)
        ]
        compared = pl.concat(fields, how="horizontal").select(
            _polars_first_difference(
                [pl.col(f"cmp_{i}") for i in range(len(fields))]
            ).alias("cmp")
        )
        if mode == "ieee":
            return compared
        return pl.concat([pairs, compared], how="horizontal").select(
            _polars_null_compare(
                pl.col("p"), pl.col("c"), pl.col("cmp"), ascending, mode, nested
            ).alias("cmp")
        )
    # Polars has no `<` for lists, so compare adjacent lists element by element
    # and keep the first difference. This is linear in the number of elements.
    empty = pl.lit([], dtype=dtype)
    previous_len = previous.list.len().fill_null(0)
    current_len = current.list.len().fill_null(0)
    # Emit at least one position so that rows with empty lists survive explode.
    positions = pl.int_ranges(0, pl.max_horizontal(previous_len, current_len, 1))
    elements = (
        pairs.with_row_index("row")
        .select(
            "row",
            positions.alias("pos"),
            previous.fill_null(empty).list.gather(positions, null_on_oob=True),
            current.fill_null(empty).list.gather(positions, null_on_oob=True),
            previous_len.alias("p_len"),
            current_len.alias("c_len"),
            previous.is_null().alias("p_null"),
            current.is_null().alias("c_null"),
        )
        .explode(["pos", "p", "c"])
        # Polars 1.23 drops the element dtype when exploding an empty frame.
        .with_columns(pl.col("p", "c").cast(dtype.inner))
    )
    values = _polars_compare_rows(
        elements.select("p", "c"), dtype.inner, ascending, mode, True
    )
    has_previous = pl.col("pos") < pl.col("p_len")
    has_current = pl.col("pos") < pl.col("c_len")
    # A list sorts before any longer list it prefixes; descending reverses this.
    shorter = -1 if ascending else 1
    step = (
        pl.when(has_previous & has_current)
        .then(pl.col("cmp"))
        .when(has_current)
        .then(shorter)
        .when(has_previous)
        .then(-shorter)
        .otherwise(0)
    )
    first = step.filter(step != 0).first().over("row").fill_null(0)
    null_after = not nested or mode == "ieee"
    if nested and mode == "polars":
        null_after = not ascending
    elif nested and mode == "duckdb":
        null_after = ascending
    return (
        pl.concat([elements, values], how="horizontal")
        .with_columns(first.alias("cmp"))
        .filter(pl.col("pos") == 0)
        .select(
            pl.when(pl.col("p_null") & pl.col("c_null"))
            .then(0)
            .when(pl.col("p_null"))
            .then(1 if null_after else -1)
            .when(pl.col("c_null"))
            .then(-1 if null_after else 1)
            .otherwise(pl.col("cmp"))
            .alias("cmp")
        )
    )


def _polars_compare_values(
    previous: Any,
    current: Any,
    dtype: Any,
    ascending: bool,
    mode: str = "ieee",
    nested: bool = False,
) -> Any:
    """Like `_polars_compare_rows`, but as one expression for a combined select."""
    import polars as pl

    if not _polars_has_list(dtype):
        return _polars_compare(previous, current, dtype, ascending, mode, nested)
    if isinstance(dtype, pl.Struct):
        previous, aliases = _polars_alias_struct_fields(previous, dtype)
        if aliases:
            current = current.struct.rename_fields(
                [aliases.get(field.name, field.name) for field in dtype.fields]
            )
        comparison = _polars_first_difference(
            [
                _polars_compare_values(
                    previous.struct.field(aliases.get(field.name, field.name)),
                    current.struct.field(aliases.get(field.name, field.name)),
                    field.dtype,
                    ascending,
                    mode,
                    True,
                )
                for field in dtype.fields
            ]
        )
        return (
            comparison
            if mode == "ieee"
            else _polars_null_compare(
                previous, current, comparison, ascending, mode, nested
            )
        )
    # The element-wise comparison of `_polars_compare_rows` with exploded
    # expressions. Windows are not used, so the first difference of each row
    # is found by back-filling the index of the next nonzero step.
    empty = pl.lit([], dtype=dtype)
    previous_len = previous.list.len().fill_null(0)
    current_len = current.list.len().fill_null(0)
    count = pl.max_horizontal(previous_len, current_len, 1)
    positions = pl.int_ranges(0, count)
    position = positions.explode()

    def elements(value: Any) -> Any:
        gathered = value.fill_null(empty).list.gather(positions, null_on_oob=True)
        return gathered.explode().cast(dtype.inner)

    def per_element(value: Any) -> Any:
        return value.repeat_by(count).explode()

    values = _polars_compare_values(
        elements(previous), elements(current), dtype.inner, ascending, mode, True
    )
    has_previous = position < per_element(previous_len)
    has_current = position < per_element(current_len)
    shorter = -1 if ascending else 1
    step = (
        pl.when(has_previous & has_current)
        .then(values)
        .when(has_current)
        .then(shorter)
        .when(has_previous)
        .then(-shorter)
        .otherwise(0)
    )
    index = pl.int_range(0, position.len())
    next_difference = pl.when(step != 0).then(index).otherwise(None).backward_fill()
    first = (
        pl.when(
            next_difference.is_not_null()
            & (next_difference < index + per_element(count))
        )
        .then(step.gather(next_difference.fill_null(0)))
        .otherwise(0)
        .filter(position == 0)
    )
    null_after = not nested or mode == "ieee"
    if nested and mode == "polars":
        null_after = not ascending
    elif nested and mode == "duckdb":
        null_after = ascending
    return (
        pl.when(previous.is_null() & current.is_null())
        .then(0)
        .when(previous.is_null())
        .then(1 if null_after else -1)
        .when(current.is_null())
        .then(-1 if null_after else 1)
        .otherwise(first)
    )


def _pandas_simple_nested_sorted(
    data: pd.DataFrame, sort_keys: list[tuple[str, bool]]
) -> bool | None:
    """Use native comparisons only where all ordering conventions coincide."""
    if len(sort_keys) != 1 or importlib.util.find_spec("polars") is None:
        return None
    name, ascending = sort_keys[0]
    values = data[name]
    if values.dtype != object or len(values) < 2:
        return None
    rows = values.to_numpy()
    first = rows[0]
    if isinstance(first, np.ndarray) and first.ndim == 1 and first.dtype.kind in "iu":
        if not all(
            isinstance(row, np.ndarray) and row.ndim == 1 and row.dtype == first.dtype
            for row in rows
        ):
            return None
    elif isinstance(first, dict) and first:
        fields = tuple(first)
        types = tuple(type(value) for value in first.values())
        if not all(isinstance(field, str) for field in fields) or not all(
            dtype in (int, str) for dtype in types
        ):
            return None
        if not all(
            isinstance(row, dict)
            and tuple(row) == fields
            and all(type(value) is dtype for value, dtype in zip(row.values(), types))
            for row in rows
        ):
            return None
    else:
        return None

    import polars as pl
    import pyarrow as pa

    try:
        array = pa.array(values, from_pandas=True)
    except (
        pa.ArrowInvalid,
        pa.ArrowNotImplementedError,
        pa.ArrowTypeError,
        OverflowError,
    ):
        # Arrow cannot represent every pandas object column; use the general path.
        return None
    frame = pl.from_arrow(pa.table({name: array}))
    return _is_sorted(frame, [(name, ascending)], True, "ieee")


def _is_sorted(
    data: Any,
    sort_keys: list[tuple[str, bool]],
    is_polars: bool,
    mode: str = "ieee",
) -> bool:
    if mode == "portable":
        if not is_polars:
            simple_result = _pandas_simple_nested_sorted(data, sort_keys)
            if simple_result is not None:
                return simple_result
        return all(
            _is_sorted(data, sort_keys, is_polars, convention)
            for convention in ("ieee", "polars", "duckdb")
        )
    if not is_polars:
        if len(data) < 2:
            return True
        # Only ties on preceding keys need to be compared on the next key.
        tied = np.ones(len(data) - 1, dtype=bool)
        for name, ascending in sort_keys:
            values = data[name]
            arrow_dtype = getattr(values.dtype, "pyarrow_dtype", None)
            nan_is_value = arrow_dtype is not None
            missing = values.isna().to_numpy()
            nested_keys = False
            if getattr(arrow_dtype, "num_fields", 0):
                # `astype(object)` would turn nulls inside lists into NaN.
                values = _pandas_arrow_nested_sort_keys(values, ascending, mode)
                nested_keys = True
                import pyarrow as pa

                if pa.types.is_struct(arrow_dtype) and mode == "ieee":
                    missing = np.zeros(len(values), dtype=bool)
            elif pd.api.types.is_float_dtype(values.dtype):
                float_dtype = getattr(values.dtype, "numpy_dtype", values.dtype)
                numbers = values.to_numpy(dtype=float_dtype, na_value=0.0)
                if mode != "ieee":
                    numbers = numbers.copy()
                    numbers[np.isnan(numbers)] = np.nan
                    numbers[numbers == 0] = 0
                values = pd.Series(_numpy_float_sort_keys(numbers), index=values.index)
            is_struct = False
            if values.dtype == object and not nested_keys:
                non_null = values[~missing]
                if len(non_null) and isinstance(non_null.iloc[0], dict):
                    values = _pandas_struct_sort_keys(
                        values, ascending, nan_is_value, mode
                    )
                    if mode == "ieee":
                        missing = np.zeros(len(values), dtype=bool)
                    is_struct = True
                elif len(non_null) and pd.api.types.infer_dtype(
                    non_null, skipna=True
                ) in {"floating", "mixed-integer-float"}:
                    numbers = pd.to_numeric(values).to_numpy(
                        dtype=np.float64, na_value=0.0
                    )
                    if mode != "ieee":
                        numbers = numbers.copy()
                        numbers[np.isnan(numbers)] = np.nan
                        numbers[numbers == 0] = 0
                    values = pd.Series(
                        _numpy_float_sort_keys(numbers), index=values.index
                    )
            if (tied & missing[:-1] & ~missing[1:]).any():
                return False
            present = tied & ~missing[:-1] & ~missing[1:]
            if isinstance(values.dtype, pd.CategoricalDtype):
                # Compare values, as they are written, not category positions.
                values = values.astype(object)
            elif values.dtype == object and not is_struct and not nested_keys:
                non_null = values[~missing]
                if len(non_null) and isinstance(
                    non_null.iloc[0], (list, tuple, np.ndarray)
                ):
                    values = values.map(
                        lambda value,
                        ascending=ascending,
                        nan_is_value=nan_is_value,
                        mode=mode: _pandas_list_sort_key(
                            value, ascending, nan_is_value, mode
                        )
                        if isinstance(value, (list, tuple, np.ndarray))
                        else value
                    )
            left = values.iloc[:-1].reset_index(drop=True)[present]
            right = values.iloc[1:].reset_index(drop=True)[present]
            greater = left.gt(right).to_numpy(dtype=bool)
            less = left.lt(right).to_numpy(dtype=bool)
            equal = left.eq(right).to_numpy(dtype=bool)
            if (greater if ascending else less).any():
                return False
            tied &= missing[:-1] & missing[1:]
            tied[present] = equal
            if not tied.any():
                break
        return True

    check = _polars_sorted_check(data, sort_keys, mode)
    return True if check is None else check.collect().item()


def _polars_sorted_check(
    data: Any, sort_keys: list[tuple[str, bool]], mode: str = "ieee"
) -> Any:
    """Return a lazy one-row boolean check, or `None` without sort keys."""
    import polars as pl

    if mode == "portable":
        checks = [
            _polars_sorted_check(data, sort_keys, convention).rename(
                {"__ordered": f"__ordered_{convention}"}
            )
            for convention in ("ieee", "polars", "duckdb")
        ]
        return pl.concat(checks, how="horizontal").select(pl.all_horizontal(pl.all()))

    frame = data
    if isinstance(frame, pl.DataFrame):
        frame = frame.lazy()
    frame, aliases = _polars_with_literal_aliases(
        frame, [name for name, _ in sort_keys]
    )
    schema = frame.collect_schema()
    positions = {name: i for i, name in enumerate(schema.names())}
    # Compare each row with the previous one; this needs no extra sort.
    comparisons = []
    for i, (name, ascending) in enumerate(sort_keys):
        selected_name = aliases.get(name, name)
        column = pl.nth(positions[selected_name])
        pairs = frame.select(
            column.shift(1).slice(1).alias("p"),
            column.slice(1).alias("c"),
        )
        comparisons.append(
            _polars_compare_rows(pairs, schema[selected_name], ascending, mode).rename(
                {"cmp": f"__cmp_{i}"}
            )
        )
    if not comparisons:
        return None
    first = _polars_first_difference(
        [pl.col(f"__cmp_{i}") for i in range(len(comparisons))]
    )
    return pl.concat(comparisons, how="horizontal").select(
        (first <= 0).all().alias("__ordered")
    )


def _pandas_hashable_unique_value(value: Any, nan_key: Any | None = None) -> Any:
    if isinstance(value, dict):
        return frozenset(
            (key, _pandas_hashable_unique_value(item, nan_key))
            for key, item in value.items()
        )
    if isinstance(value, (list, tuple, np.ndarray)):
        return tuple(_pandas_hashable_unique_value(item, nan_key) for item in value)
    if pd.api.types.is_scalar(value) and pd.isna(value):
        if nan_key is not None and isinstance(value, (float, np.floating)):
            return nan_key
        return None
    return value


def _validate_dataframe_rule_columns(names, unique_groups, sort_keys):
    for columns in [*unique_groups, [name for name, _ in sort_keys]]:
        missing = [name for name in columns if name not in names]
        if missing:
            raise ValidationError(f"Missing dataframe rule columns: {missing}")


def _validate_dataframe_rules(data, unique_groups, sort_keys, is_polars, mode="ieee"):
    schema = data.collect_schema() if is_polars else None
    names = schema.names() if is_polars else data.columns
    _validate_dataframe_rule_columns(names, unique_groups, sort_keys)
    if is_polars:
        frame, aliases = _polars_with_literal_aliases(
            data, [name for columns in unique_groups for name in columns]
        )
        schema = frame.collect_schema()
        positions = {name: i for i, name in enumerate(schema.names())}
    for columns in unique_groups:
        if is_polars:
            import polars as pl

            expressions = []
            for i, name in enumerate(columns):
                selected_name = aliases.get(name, name)
                column = pl.nth(positions[selected_name])
                expressions.append(column.alias(f"key_{i}"))
            duplicated = frame.select(pl.struct(expressions).is_duplicated().any())
            if isinstance(duplicated, pl.LazyFrame):
                duplicated = duplicated.collect()
            has_duplicates = duplicated.item()
        else:
            keys = data.loc[:, columns]
            copied = False
            for name in columns:
                values = keys[name]
                arrow_dtype = getattr(values.dtype, "pyarrow_dtype", None)
                if getattr(arrow_dtype, "num_fields", 0):
                    import pyarrow as pa

                    values = pd.Series(
                        pa.array(values).to_pylist(), index=values.index, dtype=object
                    )
                if values.dtype == object:
                    nested = any(
                        isinstance(value, (dict, list, tuple, np.ndarray))
                        for value in values
                    )
                    missing = values.isna()
                    if nested or missing.sum() > 1:
                        if not copied:
                            keys = keys.copy()
                            copied = True
                        nan_key = object() if arrow_dtype is not None else None
                        keys[name] = (
                            values.map(
                                lambda value,
                                nan_key=nan_key: _pandas_hashable_unique_value(
                                    value, nan_key
                                )
                            )
                            if nested
                            else values.mask(missing, None)
                        )
            has_duplicates = keys.duplicated().any()
        if has_duplicates:
            raise ValidationError(f"Columns {columns} must be unique")
    if sort_keys and not _is_sorted(data, sort_keys, is_polars, mode):
        raise ValidationError(f"Dataframe is not sorted by {sort_keys}")


# Registered with no "int"/"float" equivalents, so pandera's fixed-width
# dtypes stay unchanged. A real dtype is what pandera coerces; a Check cannot.
@pandas_engine.Engine.register_dtype
@pandas_engine.immutable
class AnyInt(pandas_engine.DataType):
    """Integer dtype that accepts any width and coerces only losslessly."""

    type = np.dtype("int64")

    def check(self, pandera_dtype, data_container=None):
        return _accepts_any_width(data_container, pd.api.types.is_integer_dtype)

    def coerce(self, data_container):
        return _coerce_lossless(data_container, "int")

    def __str__(self) -> str:
        return "int"


@pandas_engine.Engine.register_dtype
@pandas_engine.immutable
class AnyFloat(pandas_engine.DataType):
    """Float dtype that accepts any width and coerces only losslessly."""

    type = np.dtype("float64")

    def check(self, pandera_dtype, data_container=None):
        return _accepts_any_width(data_container, pd.api.types.is_float_dtype)

    def coerce(self, data_container):
        return _coerce_lossless(data_container, "float")

    def __str__(self) -> str:
        return "float"


def _tz_is_utc(tz) -> bool:
    return tz_is_utc(tz)


def _naive_datetime_dtype(dtype) -> bool:
    return (
        pd.api.types.is_datetime64_any_dtype(dtype)
        and getattr(dtype, "tz", None) is None
    )


def _utc_datetime_dtype(dtype) -> bool:
    return pd.api.types.is_datetime64_any_dtype(dtype) and _tz_is_utc(
        getattr(dtype, "tz", None)
    )


@pandas_engine.Engine.register_dtype
@pandas_engine.immutable
class AnyNaiveDatetime(pandas_engine.DataType):
    """Naive datetime at any resolution. Pandera's DateTime is fixed at nanoseconds."""

    type = np.dtype("datetime64[ns]")

    def check(self, pandera_dtype, data_container=None):
        return _naive_datetime_dtype(data_container.dtype)

    def coerce(self, data_container):
        converted = pd.to_datetime(data_container, utc=True)
        if isinstance(converted, pd.Series):
            return converted.dt.tz_localize(None)
        return converted.tz_localize(None)

    def __str__(self) -> str:
        return "datetime"


@pandas_engine.Engine.register_dtype
@pandas_engine.immutable
class AnyUTCDatetime(pandas_engine.DataType):
    """UTC datetime at any resolution.

    This is the `datetime[UTC]` feature dtype. `datetime64[us, UTC]` and
    `datetime64[ns, UTC]` are different dtypes and are checked exactly.
    """

    type = np.dtype("datetime64[ns]")

    def check(self, pandera_dtype, data_container=None):
        return _utc_datetime_dtype(data_container.dtype)

    def coerce(self, data_container):
        return pd.to_datetime(data_container, utc=True)

    def __str__(self) -> str:
        return "datetime[UTC]"


def strip_ansi_codes(text):
    # This pattern matches ANSI escape sequences
    ansi_pattern = re.compile(r"\x1b\[[0-9;]*m")
    return ansi_pattern.sub("", text)


class CatLookup:
    """Lookup categories from the reference instance.

    Args:
        categoricals: A dictionary of categorical fields to lookup.
        slots: A dictionary of slot fields to lookup.
        public: Whether to lookup from the public instance. Defaults to False.

    Example::

        curator = ln.curators.DataFrameCurator(...)
        curator.cat.lookup()["cell_type"].alveolar_type_1_fibroblast_cell

    """

    def __init__(
        self,
        categoricals: list[Feature] | dict[str, FieldAttr],
        slots: dict[str, FieldAttr] = None,
        public: bool = False,
        sources: dict[str, SQLRecord] | None = None,
    ) -> None:
        slots = slots or {}
        if isinstance(categoricals, list):
            categoricals = {
                feature.name: parse_dtype(feature._dtype_str)[0]["field"]
                for feature in categoricals
            }
        self._categoricals = {**categoricals, **slots}
        self._public = public
        self._sources = sources

    def __getattr__(self, name):
        if name in self._categoricals:
            registry = self._categoricals[name].field.model
            if self._public and hasattr(registry, "public"):
                return registry.public(source=self._sources.get(name)).lookup()
            else:
                return registry.lookup()
        raise AttributeError(
            f'"{self.__class__.__name__}" object has no attribute "{name}"'
        )

    def __getitem__(self, name):
        if name in self._categoricals:
            registry = self._categoricals[name].field.model
            if self._public and hasattr(registry, "public"):
                return registry.public(source=self._sources.get(name)).lookup()
            else:
                return registry.lookup()
        raise AttributeError(
            f'"{self.__class__.__name__}" object has no attribute "{name}"'
        )

    def __repr__(self) -> str:
        if len(self._categoricals) > 0:
            getattr_keys = "\n ".join(
                [f".{key}" for key in self._categoricals if key.isidentifier()]
            )
            getitem_keys = "\n ".join(
                [str([key]) for key in self._categoricals if not key.isidentifier()]
            )
            ref = "public" if self._public else "registries"
            return (
                f"Lookup objects from the {colors.italic(ref)}:\n "
                f"{colors.green(getattr_keys)}\n "
                f"{colors.green(getitem_keys)}\n"
                'Example:\n    → categories = curator.lookup()["cell_type"]\n'
                "    → categories.alveolar_type_1_fibroblast_cell\n\n"
                "To look up public ontologies, use .lookup(public=True)"
            )
        else:  # pragma: no cover
            return colors.warning("No fields are found!")


CAT_MANAGER_DOCSTRING = """Manage categoricals by updating registries."""


SLOTS_DOCSTRING = """Access sub curators by slot."""

SLOTS_DETAILS_DOCSTRING = """Uses **slots** to specify which component contains which schema. Slots are keys that identify where features are stored within composite data structures."""

VALIDATE_DOCSTRING = """Validate dataset against Schema.

Raises:
    lamindb.errors.ValidationError: If validation fails.
"""

SAVE_ARTIFACT_DOCSTRING = """Save an annotated artifact.

Args:
    key: A path-like key to reference artifact in default storage, e.g., `"myfolder/myfile.fcs"`. Artifacts with the same key form a version family.
    description: A description.
    revises: Previous version of the artifact. Is an alternative way to passing `key` to trigger a new version.
    run: The run that creates the artifact.
    **kwargs: Additional arguments forwarded to the matching `Artifact.from_*` constructor, such as `parquet_kwargs`, `csv_kwargs`, `h5ad_kwargs`, or `zarr_kwargs`. These cannot be passed when curating an existing artifact.

Returns:
    A saved artifact record.
"""

LAMINDB_COLUMN_PREFIX_REGEX = r"^__lamindb_.*$"


def _resolve_record_categorical_from_sheet_export(
    cat_vector: CatVector,
    str_values: list[str],
) -> tuple[list[str], SQLRecordList, list[str]] | None:
    """Resolve linked `Record` categoricals during record frame export round-trips.

    Background
    ----------
    Data records can link to other :class:`~lamindb.Record` objects through features
    with dtypes like `cat[Record[BioSample].name]`. On export, only the linked
    record's *display field* (usually `name`) is written into the dataframe column
    — not the linked record's uid.

    When validating that export dataframe again (e.g. `frame.to_artifact()`), the
    default categorical resolver looks up registry values **globally by name**. If two
    different linked records share the same display name (e.g. two BioSamples both
    named `poolsample1`), that lookup is ambiguous and raises
    :class:`~lamindb.errors.ValidationError`.

    This helper avoids global name matching when the dataframe still carries enough
    information to identify **which data record** each value came from. It resolves
    linked records through existing :class:`~lamindb.models.record.RecordRecord` rows
    in the database instead.

    Row keys (two export shapes)
    ----------------------------
    Record frames **without** :attr:`~lamindb.Schema.index` include encoded metadata columns
    on export::

        sample,fastq_1,...,__lamindb_record_uid__
        poolsample1,read_a,...,L2iXQt4UoivWTSut

    Record frames **with** `Schema.index` omit `__lamindb_record_*` columns; the index
    feature becomes `df.index` (values are stored on `Record.name`)::

        name,treatment,cell_line
        Sample 1,treatment1,HEK293T

    This function detects which shape applies and queries `RecordRecord` with the
    matching row key:

    - **No index**: `record__uid__in` from `__lamindb_record_uid__`.
    - **With index**: `record__name__in` from `df.index` (or the index column),
      scoped to sheet types registered on the validating schema
      (`Record.filter(is_type=True, schema_id=...)`). Index names are only unique
      within a sheet, so the type filter is required.

    What this does *not* do
    -----------------------
    - Does not add uid columns to exports; row keys come from the existing export
      layout.
    - Does not replace dtype-based validation — dtype still defines *what* to validate.
    - Returns `None` for external dataframes without row keys, so normal global name
      lookup proceeds unchanged.

    Args:
        cat_vector: Categorical being validated; must be a `Record` registry feature.
        str_values: Distinct string values observed in the dataframe column.

    Returns:
        `(validated_values, linked_records, non_validated_values)` when row keys are
        present and matching DB links exist; otherwise `None` (fall back to default
        validation).
    """
    if cat_vector.feature is None or cat_vector._cat_manager is None:
        return None
    if cat_vector._registry.__name__ != "Record":
        return None
    if cat_vector.feature.pk is None:
        return None

    dataset = cat_vector._cat_manager._dataset
    if not isinstance(dataset, pd.DataFrame):
        return None

    from lamindb.models.query_set import (
        encode_lamindb_fields_as_columns,
        get_default_branch_ids,
    )
    from lamindb.models.record import Record as RecordModel
    from lamindb.models.record import RecordRecord

    row_record_filter: dict[str, Any] = {}
    uid_col = encode_lamindb_fields_as_columns(RecordModel, "uid")
    if isinstance(uid_col, str) and uid_col in dataset.columns:
        row_uids = dataset[uid_col].dropna().astype(str).unique().tolist()
        if not row_uids:
            return None
        row_record_filter["record__uid__in"] = row_uids
    else:
        cat_manager = cat_vector._cat_manager
        index_feature = cat_manager._index
        schema = cat_manager._schema
        if index_feature is None or schema is None or schema.id is None:
            return None

        index_name = feature_identifier(index_feature, schema)
        if dataset.index.name == index_name and not isinstance(
            dataset.index, pd.RangeIndex
        ):
            index_values = dataset.index.dropna().astype(str).unique().tolist()
        elif index_name in dataset.columns:
            index_values = dataset[index_name].dropna().astype(str).unique().tolist()
        else:
            return None
        if not index_values:
            return None

        sheet_type_ids = list(
            RecordModel.objects.filter(is_type=True, schema_id=schema.id).values_list(
                "id", flat=True
            )
        )
        if not sheet_type_ids:
            return None
        row_record_filter["record__name__in"] = index_values
        row_record_filter["record__type_id__in"] = sheet_type_ids

    branch_ids = get_default_branch_ids(db=cat_vector._using)
    links = RecordRecord.objects.filter(
        **row_record_filter,
        record__branch_id__in=branch_ids,
        feature_id=cat_vector.feature.id,
        value__branch_id__in=branch_ids,
    ).select_related("value", "value__type")
    if cat_vector._filter_kwargs:
        value_filters = {}
        for key, val in cat_vector._filter_kwargs.items():
            if isinstance(val, SQLRecord):
                value_filters[f"value__{key}_id"] = val.id
            else:
                value_filters[f"value__{key}"] = val
        links = links.filter(**value_filters)

    records_by_id: dict[int, SQLRecord] = {}
    linked_field_values: set[str] = set()
    field_name = cat_vector._field_name
    for link in links:
        record = link.value
        records_by_id[record.id] = record
        field_value = getattr(record, field_name, None)
        if field_value is not None:
            linked_field_values.add(field_value)

    if not records_by_id:
        return None

    records = SQLRecordList(records_by_id.values())
    validated_values = [v for v in str_values if v in linked_field_values]
    non_validated_values = [v for v in str_values if v not in linked_field_values]
    return validated_values, records, non_validated_values


class Curator:
    """Curator base class.

    A `Curator` object makes it easy to validate, standardize & annotate datasets.

    See:
        - :class:`~lamindb.curators.DataFrameCurator`
        - :class:`~lamindb.curators.AnnDataCurator`
        - :class:`~lamindb.curators.MuDataCurator`
        - :class:`~lamindb.curators.SpatialDataCurator`
        - :class:`~lamindb.curators.TiledbsomaExperimentCurator`
    """

    def __init__(
        self,
        dataset: Any,
        schema: Schema,
        *,
        features: dict[str, Any] | None = None,
        require_saved_schema: bool = True,
    ) -> None:
        if not isinstance(schema, Schema):
            raise InvalidArgument("schema argument must be a Schema record.")
        if require_saved_schema and schema.pk is None:
            raise ValueError(
                "Schema must be saved before curation. Please save it using '.save()'."
            )
        self._artifact: Artifact | None = None
        self._dataset: Any = None
        # self._dataset is set below, it is opened or loaded if dataset is an Artifact
        if isinstance(dataset, Artifact):
            self._artifact = dataset
            if self._artifact.otype == "tiledbsoma":
                # A SOMA store stays on disk. Open it instead of loading a copy.
                self._dataset = self._artifact.open(mode="r")
            elif self._artifact.otype in {
                "DataFrame",
                "AnnData",
                "MuData",
                "SpatialData",
            }:
                if (
                    not isinstance(self._artifact.path, LocalPathClasses)
                    and self._artifact.otype == "AnnData"
                ):
                    try:
                        self._dataset = self._artifact.open(mode="r")
                        logger.important(
                            "opened remote artifact for streaming during validation"
                        )
                    except Exception as e:
                        logger.warning(
                            f"unable to open remote AnnData Artifact: {e}, falling back to loading into memory"
                        )
                if self._dataset is None:
                    logger.important("loading artifact into memory for validation")
                    self._dataset = self._artifact.load(is_run_input=False)
            else:
                raise InvalidArgument(
                    f"Cannot load or open artifact of this type: {self._artifact}"
                )
        else:
            self._dataset = dataset
        self._schema: Schema = schema
        self._external_features: dict[str, Any] = features
        self._is_validated: bool = False

    @doc_args(VALIDATE_DOCSTRING)
    def validate(self) -> bool | str:
        """{}"""  # noqa: D415
        pass  # pragma: no cover

    @doc_args(SAVE_ARTIFACT_DOCSTRING)
    def save_artifact(
        self,
        *,
        key: str | None = None,
        description: str | None = None,
        revises: Artifact | None = None,
        run: Run | None = None,
        **kwargs: Any,
    ) -> Artifact:
        """{}"""  # noqa: D415
        # Note that this docstring has to be consistent with the Artifact()
        # constructor signature
        pass  # pragma: no cover

    def __repr__(self) -> str:
        from lamindb_setup.core import colors

        if self._schema is not None:
            # Schema might have different attributes
            if hasattr(self._schema, "name") and self._schema.name:
                schema_str = colors.italic(self._schema.name)
            elif hasattr(self._schema, "uid"):
                schema_str = colors.italic(f"uid={self._schema.uid}")
            elif hasattr(self._schema, "id"):
                schema_str = colors.italic(f"id={self._schema.id}")
            else:
                schema_str = colors.italic("unnamed")

            # Add schema type info if available
            if hasattr(self._schema, "otype") and self._schema.otype:
                schema_str += f" ({self._schema.otype})"
        else:
            schema_str = colors.warning("None")

        status_str = ""
        if self._is_validated:
            status_str = f", {colors.green('validated')}"
        else:
            status_str = f", {colors.yellow('unvalidated')}"

        cls_name = colors.green(self.__class__.__name__)

        # Get additional info based on curator type
        extra_info = ""
        if hasattr(self, "_slots") and self._slots:
            # For SlotsCurator and its subclasses
            slots_count = len(self._slots)
            if slots_count > 0:
                slot_names = list(self._slots.keys())
                if len(slot_names) <= 3:
                    extra_info = f", slots: {slot_names}"
                else:
                    extra_info = f", slots: [{', '.join(slot_names[:3])}... +{len(slot_names) - 3} more]"
        elif (
            cls_name == "DataFrameCurator"
            and hasattr(self, "cat")
            and hasattr(self.cat, "_categoricals")
        ):
            # For DataFrameCurator
            cat_count = len(getattr(self.cat, "_categoricals", []))
            if cat_count > 0:
                extra_info = f", categorical_features={cat_count}"

        artifact_info = ""
        if self._artifact is not None:
            artifact_info = f", artifact: {colors.italic(self._artifact.uid)}"

        return (
            f"{cls_name}{artifact_info}(Schema: {schema_str}{extra_info}{status_str})"
        )


@doc_args(SLOTS_DETAILS_DOCSTRING)
class SlotsCurator(Curator):
    """Curator for a dataset with slots.

    {}

    Args:
        dataset: The dataset to validate & annotate.
        schema: A :class:`~lamindb.Schema` object that defines the validation constraints.
    """

    def __init__(
        self,
        dataset: Artifact | ScverseDataStructures | SOMAExperiment,
        schema: Schema,
        *,
        features: dict[str, Any] | None = None,
        require_saved_schema: bool = True,
        external_members: list[Feature] | None = None,
    ) -> None:
        self._external_members = external_members
        super().__init__(
            dataset=dataset,
            schema=schema,
            features=features,
            require_saved_schema=require_saved_schema,
        )
        self._slots: dict[str, ComponentCurator] = {}

        # used for multimodal data structures (not AnnData)
        # in form of {table/modality_key: var_field}
        self._var_fields: dict[str, FieldAttr] = {}
        # in form of {table/modality_key: categoricals}
        self._cat_vectors: dict[str, dict[str, CatVector]] = {}

    @property
    @doc_args(SLOTS_DOCSTRING)
    def slots(self) -> dict[str, ComponentCurator]:
        """{}"""  # noqa: D415
        return self._slots

    @doc_args(VALIDATE_DOCSTRING)
    def validate(self) -> None:
        """{}"""  # noqa: D415
        self._is_validated = False
        self._refresh_rule_slots()
        slot_schema = external_slot_schema(self._schema)
        external_members = self._external_members
        if slot_schema is not None:
            if external_members is None:
                external_members = list(slot_schema.members)
            validate_external_schema(slot_schema, members=external_members)
        external_features = validate_external_features(
            self._schema,
            self._external_features,
            self._artifact,
            external_members=external_members,
        )
        if external_features is not None:
            self._external_features = external_features
        for slot, curator in self._slots.items():
            logger.debug(f"validating slot {slot} ...")
            curator.validate()
        # set _is_validated to True as no slot raised an error
        self._is_validated = True

    def _refresh_rule_slots(self) -> None:
        if isinstance(
            self,
            (
                DataFrameCurator,
                AnnDataCurator,
                MuDataCurator,
                SpatialDataCurator,
                TiledbsomaExperimentCurator,
            ),
        ):
            for slot, curator in self._slots.items():
                if not curator._has_dataframe_rules:
                    continue
                curator._set_dataset(self._read_current_rule_slot(slot, curator))

    def _read_current_rule_slot(
        self, slot: str, curator: ComponentCurator
    ) -> pd.DataFrame:
        if isinstance(self, DataFrameCurator):
            attrs = self._dataset.attrs
            parts = slot.split(":")
            data = (
                attrs
                if len(parts) == 1
                else _resolve_schema_slot_path(attrs, parts[1:], slot, "attrs")
            )
            return convert_dict_to_dataframe_for_validation(data, curator._schema)

        dataset = self._dataset
        if (
            (isinstance(self, AnnDataCurator) and slot.startswith("uns"))
            or (isinstance(self, MuDataCurator) and "uns" in slot)
            or (isinstance(self, SpatialDataCurator) and slot.startswith("attrs"))
        ):
            frame, _, _ = _handle_dict_slots(dataset, slot)
            if frame is None:
                raise InvalidArgument(f"Cannot resolve schema slot '{slot}'.")
            return frame

        if isinstance(self, TiledbsomaExperimentCurator):
            if slot.startswith("ms:"):
                _, modality_slot = slot.split(":")
                frame = (
                    dataset.ms[modality_slot.removesuffix(".T")]
                    .var.read()
                    .concat()
                    .to_pandas()
                    .drop("soma_joinid", axis=1, errors="ignore")
                )
                return frame.T if modality_slot == "var.T" else frame
            return (
                dataset.obs.read()
                .concat()
                .to_pandas()
                .drop(["soma_joinid", "obs_id"], axis=1, errors="ignore")
            )

        slot_type = slot
        if isinstance(self, MuDataCurator):
            parts = slot.split(":")
            if len(parts) == 2:
                modality, slot_type = parts
                try:
                    dataset = dataset[modality]
                except KeyError:
                    raise InvalidArgument(
                        f"Modality '{modality}' not found in MuData"
                    ) from None
        elif isinstance(self, SpatialDataCurator):
            parts = slot.split(":")
            if len(parts) == 3 and parts[0] == "tables":
                table, slot_type = parts[1:]
                try:
                    dataset = dataset.tables[table]
                except KeyError:
                    raise InvalidArgument(
                        f"Table '{table}' not found in sdata.tables"
                    ) from None
            elif len(parts) == 1 and parts[0] != "attrs":
                try:
                    return pd.DataFrame([dataset.attrs[slot]])
                except KeyError:
                    raise InvalidArgument(
                        f"Slot '{slot}' not found in sdata.attrs"
                    ) from None
            else:
                raise InvalidArgument(f"Unrecognized slot format: {slot}")

        try:
            frame = getattr(dataset, slot_type.removesuffix(".T"))
        except AttributeError:
            raise InvalidArgument(
                f"Attribute '{slot_type}' not found for schema slot '{slot}'"
            ) from None
        if slot_type == "var.T" or (
            slot_type == "var"
            and curator._schema.itype is not None
            and not curator._schema.itype.startswith("Feature")
        ):
            frame = frame.T
        return frame

    @doc_args(SAVE_ARTIFACT_DOCSTRING)
    def save_artifact(
        self,
        *,
        key: str | None = None,
        description: str | None = None,
        revises: Artifact | None = None,
        run: Run | None = None,
        **kwargs: Any,
    ) -> Artifact:
        """{}"""  # noqa: D415
        if not self._is_validated or any(
            curator._has_dataframe_rules for curator in self._slots.values()
        ):
            self.validate()
        return self._save_artifact(
            key=key,
            description=description,
            revises=revises,
            run=run,
            **kwargs,
        )

    def _save_artifact(
        self,
        *,
        key: str | None = None,
        description: str | None = None,
        revises: Artifact | None = None,
        run: Run | None = None,
        **kwargs: Any,
    ) -> Artifact:
        if "schema" in kwargs or "features" in kwargs:
            raise InvalidArgument(
                "Pass schema and features to the curator, not to save_artifact."
            )
        if kwargs and self._artifact is not None:
            raise InvalidArgument(
                "Artifact constructor options cannot be used when curating an "
                "existing artifact."
            )

        if self._artifact is None:
            type_mapping = [
                (
                    lambda dataset: (
                        isinstance(dataset, pd.DataFrame)
                        or is_polars_dataframe(dataset)
                    ),
                    Artifact.from_dataframe,
                ),
                (
                    lambda dataset: data_is_scversedatastructure(dataset, "AnnData"),
                    Artifact.from_anndata,
                ),
                (
                    lambda dataset: data_is_scversedatastructure(dataset, "MuData"),
                    Artifact.from_mudata,
                ),
                (
                    lambda dataset: data_is_scversedatastructure(
                        dataset, "SpatialData"
                    ),
                    Artifact.from_spatialdata,
                ),
                (data_is_soma_experiment, Artifact.from_tiledbsoma),
            ]
            for type_check, af_constructor in type_mapping:
                if type_check(self._dataset):
                    artifact_kwargs = kwargs.copy()
                    self._artifact = af_constructor(  # type: ignore
                        self._dataset,
                        key=key,
                        description=description,
                        revises=revises,
                        run=run,
                        **artifact_kwargs,
                    )
                    break
        cat_vectors = {}
        for curator in self._slots.values():
            for key, cat_vector in curator.cat._cat_vectors.items():
                cat_vectors[key] = cat_vector
        self._artifact.schema = self._schema
        if self._external_features:
            self._artifact._external_features = self._external_features
        self._artifact.save()
        return annotate_artifact(  # type: ignore
            self._artifact,
            curator=self,
            cat_vectors=cat_vectors,
        )


def _check_sqlrecord_type(value: SQLRecord, feature: Feature) -> None:
    """Raise ValidationError if value.type_id doesn't match the type_uid in feature's dtype.

    Only runs when the dtype contains a type_uid (e.g. cat[Record[<uid>]]).
    Plain cat[ULabel], cat[bionty.Gene], etc. are unaffected.
    """
    from lamindb.models.feature import parse_dtype

    parsed = parse_dtype(feature._dtype_str)
    if not parsed:
        return
    type_uid = parsed[0].get("type_uid")
    if not type_uid:
        return
    registry = parsed[0]["registry"]
    type_record = registry.objects.using(feature._state.db).get(uid=type_uid)
    if _sqlrecord_matches_feature_type(value, type_record):
        return
    actual = getattr(value, "type", None)
    raise ValidationError(
        f"Expected a record of type '{type_record.name}' "
        f"for feature '{feature.name}', but received "
        f"'{value.name}' of type '{getattr(actual, 'name', None)}'."
    )


def _sqlrecord_matches_feature_type(value: SQLRecord, type_record: SQLRecord) -> bool:
    """Whether ``value`` is ``type_record`` or a record on a sheet under it.

    Name lookup already accepts those sheet records via ``query_records``. The
    SQLRecord fast path has to use the same rule, or linking a row from a
    record frame fails even though the label string would pass.
    """
    if getattr(value, "type_id", None) == type_record.id:
        return True
    if value.pk is None:
        return False
    from lamindb.base.utils import get_registry_name

    query_subtypes = getattr(
        type_record, f"query_{get_registry_name(type_record).lower()}s", None
    )
    if query_subtypes is None:
        return False
    # Record queries reject `pk`; the primary key field is `id`.
    return query_subtypes().filter(id=value.id).exists()


def _check_sqlrecord_type_in_list(values: list, feature: Feature) -> None:
    """Apply _check_sqlrecord_type to each SQLRecord in a list."""
    for v in values:
        if isinstance(v, SQLRecord):
            _check_sqlrecord_type(v, feature)


class _UnsetIndex:
    """Index argument that still has to be read from the schema."""


_UNSET_INDEX = _UnsetIndex()


def _passed_index(
    schema: Schema, index: Feature | None | _UnsetIndex
) -> Feature | None:
    if isinstance(index, _UnsetIndex):
        return schema.index
    return index


def _duplicate_feature_names(features: list[Feature]) -> list[str]:
    """Names used by more than one feature in this fixed list."""
    counts: dict[str, int] = {}
    for feature in features:
        counts[feature.name] = counts.get(feature.name, 0) + 1
    return [name for name, count in counts.items() if count > 1]


def _duplicate_feature_keys(features: list[Feature], schema: Schema) -> list[str]:
    """Identifiers used by more than one feature in this fixed list."""
    counts: dict[str, int] = {}
    for feature in features:
        key = feature_identifier(feature, schema)
        counts[key] = counts.get(key, 0) + 1
    return [key for key, count in counts.items() if count > 1]


def _series_holds_datetimes(series: pd.Series) -> bool:
    """Whether non-null values are datetimes, not strings or other objects."""
    if pd.api.types.is_datetime64_any_dtype(series):
        return True
    from datetime import datetime

    # The caller skips an all-null series. The remaining values are datetimes or not.
    return bool(series.dropna().map(lambda value: isinstance(value, datetime)).all())


def _as_datetime(series: pd.Series, *, utc: bool) -> pd.Series:
    """Parse values as datetimes without changing their resolution.

    `utc=False` drops the timezone. Feature dtype `datetime` is naive.
    `datetime[UTC]` keeps the timezone and whatever unit pandas inferred.
    """
    converted = pd.to_datetime(series, utc=True)
    if utc:
        return converted
    return converted.dt.tz_localize(None)


def convert_dict_to_dataframe_for_validation(
    d: dict,
    schema: Schema,
    *,
    members: list[Feature] | None = None,
    index: Feature | None | _UnsetIndex = _UNSET_INDEX,
) -> pd.DataFrame:
    """Convert a dictionary to a DataFrame for validation against a schema.

    Dictionary keys are the schema identifier: feature names, or feature uids
    when `itype` is `Feature.uid`.
    """
    d = dict(d)
    index_feature = _passed_index(schema, index)
    feature_list = schema.members if members is None else members
    index_key = (
        feature_identifier(index_feature, schema) if index_feature is not None else None
    )
    if index_feature is not None and index_key in d:
        index_value = d.pop(index_key)
        df = pd.DataFrame([d])
        df.index = pd.Index([index_value], name=index_key)
    else:
        df = pd.DataFrame([d])
    if df.empty:
        return df
    index_is_row_name = index_feature is not None and df.index.name == index_key
    for feature in feature_list:
        column = feature_identifier(feature, schema)
        # Validate categorical record types for both to-one and to-many features.
        if feature.dtype_as_str.startswith(("cat", "list[cat")):
            if column in df.columns:
                value = df[column].iloc[0] if index_is_row_name else df.loc[0, column]
                if isinstance(value, (list, SQLRecordList, set, BasicQuerySet)):
                    _check_sqlrecord_type_in_list(value, feature)  # type: ignore
                    df.attrs[column] = "list_of_categories"
                else:
                    if isinstance(value, SQLRecord) and value._state.adding:
                        raise ValidationError(
                            f"{value.__class__.__name__} {getattr(value, getattr(value, 'name_field', 'name'), value.uid)} is not saved."
                        )
                    if isinstance(value, SQLRecord):
                        _check_sqlrecord_type(value, feature)
                    # List-valued cells are unhashable and cannot be pandas categories.
                    if not feature.dtype_as_str.startswith("list["):
                        df[column] = pd.Categorical(df[column])
        elif feature.dtype_as_str == "dict" and column in df.columns:
            # pandas 3 infers strings as str; dict validation expects object.
            df[column] = df[column].astype(object)
        elif feature.dtype_as_str == "datetime" and column in df.columns:
            series = df[column]
            if series.isna().all():
                if feature.nullable:
                    # A dictionary containing None has no datetime dtype to infer.
                    df[column] = pd.Series(
                        pd.NaT, index=df.index, dtype="datetime64[ns]"
                    )
            elif _series_holds_datetimes(series):
                df[column] = _as_datetime(series, utc=False)
        elif is_utc_datetime_dtype(feature.dtype_as_str) and column in df.columns:
            df[column] = _as_datetime(df[column], utc=True)
        elif (
            (parsed := parse_exact_datetime_dtype(feature.dtype_as_str)) is not None
            and column in df.columns
            and _series_holds_datetimes(df[column])
        ):
            # Dict values are Python datetimes, which have no pandas unit.
            # DataFrame() may already have inferred one. Store the resolution
            # this feature names. DataFrame validation does not do this cast.
            unit, utc = parsed
            target = f"datetime64[{unit}, UTC]" if utc else f"datetime64[{unit}]"
            df[column] = _as_datetime(df[column], utc=utc).astype(target)
    return df


def _feature_column_field(schema: Schema) -> str:
    """Attribute of a Feature that names its column or dictionary key.

    `itype="Feature"` keeps `name`. `itype="Feature.uid"` uses the uid.
    Other itypes, such as `bionty.Gene.ensembl_gene_id`, are not Feature
    fields. Their headers are checked by the columns vector, not here.
    """
    itype = schema.itype
    if (
        not isinstance(itype, str)
        or itype == "Composite"
        or not itype.startswith("Feature")
    ):
        return "name"
    return parse_cat_dtype(itype, is_itype=True)["field_str"]


def feature_identifier(feature: Feature, schema: Schema | None) -> str:
    """Key for this feature in a dataset validated against `schema`.

    With no schema, or when `itype` names features by name, this is
    `feature.name`. `itype="Feature.uid"` returns `feature.uid`.
    """
    if schema is None:
        return feature.name
    return getattr(feature, _feature_column_field(schema))


# For more context, read https://laminlabs.slack.com/archives/C07DB677JF6/p1753994077716099 and
# https://www.notion.so/laminlabs/Add-a-DictCurator-2422aeaa55e180b9a513f91d13970836
class ComponentCurator(Curator):
    """Curator for `DataFrame`.

    Provides all key functionality to validate pandas and Polars DataFrames.
    This class is not user facing unlike :class:`~lamindb.curators.DataFrameCurator` which extends this
    class with functionality to validate the `attrs` slot.

    Args:
        dataset: The DataFrame-like object to validate & annotate.
        schema: A :class:`~lamindb.Schema` object that defines the validation constraints.
        slot: Indicate the slot in a composite curator for a composite data structure.
    """

    def __init__(
        self,
        dataset: pd.DataFrame | PolarsDataFrame | PolarsLazyFrame | Artifact,
        schema: Schema,
        slot: str | None = None,
        require_saved_schema: bool = True,
        using: str | None = None,
        members: list[Feature] | None = None,
        index: Feature | None | _UnsetIndex = _UNSET_INDEX,
    ) -> None:
        super().__init__(
            dataset=dataset, schema=schema, require_saved_schema=require_saved_schema
        )
        self._using = using
        self._feature_key = _feature_column_field(schema)
        index_feature = _passed_index(schema, index)
        self._is_polars = is_polars_dataframe(self._dataset)
        if self._is_polars:
            from pandera import polars as polars_pandera

            from ._polars import _regex_column as _polars_regex_column
            from ._polars import column as polars_column

            if index_feature is not None:
                raise InvalidArgument(
                    "Polars frames do not have an index. Use a column feature instead of Schema.index."
                )
            if schema.flexible:
                raise InvalidArgument(
                    "Polars frames cannot be curated with a flexible schema. Pass an explicit list of features, or use pandas."
                )
        dataset_columns = (
            self._dataset.collect_schema().names()
            if self._is_polars
            else self._dataset.keys()
        )

        categoricals = []
        features = []
        feature_ids: set[int] = set()

        if schema.flexible:
            itype = schema.itype
            # Feature schemas look columns up by name, or by uid when itype is Feature.uid.
            lookup = {f"{self._feature_key}__in": dataset_columns}
            if itype and itype.startswith("Feature["):
                # Scoped itype "Feature[<uid>]": use query_features() which
                # efficiently traverses the full sub-type hierarchy in one
                # query per depth level (BFS implemented in _query_relatives).
                # Note: startswith("Feature[") not startswith("Feature") because
                # the unscoped "Feature" itype should not filter by type.
                root_uid = itype[8:-1]  # len("Feature[") == 8
                feature_type = Feature.connect(using).get(uid=root_uid)
                qs = feature_type.query_features().filter(**lookup)
            else:
                qs = Feature.connect(using).filter(**lookup)
            features += qs.to_list()
            feature_ids = {feature.id for feature in features}

        if schema.n_members and schema.n_members > 0:
            member_list = schema.members.to_list() if members is None else members
            if schema._index_feature_uid is not None:
                schema_features = [
                    feature
                    for feature in member_list
                    if feature.uid != schema._index_feature_uid  # type: ignore
                ]
            else:
                schema_features = list(member_list)
            if feature_ids:
                # Schema features take precedence over flexible-fetched features
                # with the same column key. Remove any flexible-fetched feature
                # the schema already defines, then append the schema version.
                schema_feature_keys = {
                    getattr(feature, self._feature_key) for feature in schema_features
                }
                features = [
                    feature
                    for feature in features
                    if getattr(feature, self._feature_key) not in schema_feature_keys
                ] + schema_features  # type: ignore
            else:
                features.extend(schema_features)
        else:
            assert schema.itype is not None  # noqa: S101

        self._polars_column_aliases: dict[str, str] = {}
        if self._is_polars:
            self._polars_column_aliases = _polars_literal_aliases(
                (feature.name for feature in features), dataset_columns
            )

        # Pandera coerces when the schema or the feature requests it.
        self._coercion_requested = bool(schema.coerce) or any(
            feature.coerce for feature in features
        )
        if index_feature is not None and index_feature.coerce:
            self._coercion_requested = True

        pandera_columns = {}
        polars_regex_columns = {}
        self._polars_column_checks: list[tuple[str, Feature, str | None]] = []
        self._pandera_schema: pandera.DataFrameSchema | PolarsDataFrameSchema | None = (
            None
        )
        self._polars_regex_schema: PolarsDataFrameSchema | None = None
        self._feature_unique_columns = {
            feature.name for feature in features if feature.unique
        }
        self._has_feature_rules = bool(
            self._feature_unique_columns
            or any(
                feature.min_value is not None or feature.max_value is not None
                for feature in features
            )
            or (
                index_feature is not None
                and (
                    index_feature.unique
                    or index_feature.min_value is not None
                    or index_feature.max_value is not None
                )
            )
        )
        if features or schema._index_feature_uid is not None:
            # populate features
            if schema.minimal_set:
                optional_feature_uids = set(schema.optionals.get_uids())
            for feature in features:
                header = getattr(feature, self._feature_key)
                feature_checks = []
                if feature.min_value is not None:
                    feature_checks.append(pandera.Check.ge(feature.min_value))
                if feature.max_value is not None:
                    feature_checks.append(pandera.Check.le(feature.max_value))
                if schema.minimal_set:
                    required = feature.uid not in optional_feature_uids
                else:
                    required = False
                # series.dtype is "object" if the column has lists types, e.g. [["a", "b"], ["a"], ["b"]]
                dtype_str = feature._dtype_str
                pattern = feature._validate_regex()
                if self._is_polars:
                    name = self._polars_column_aliases.get(header, header)
                    pandera_columns[name] = polars_column(
                        feature, required, schema.coerce
                    )
                    self._polars_column_checks.append((name, feature, pattern))
                elif (
                    dtype_str.startswith("list[cat")
                    or self._dataset.attrs.get(header) == "list_of_categories"
                ):
                    pandera_columns[header] = pandera.Column(
                        dtype=None,
                        checks=pandera.Check(
                            check_dtype("list", feature.nullable),
                            element_wise=False,
                            error=f"Column '{header}' failed dtype check for '{dtype_str}' against (list, nullable={feature.nullable})",
                        ),
                        nullable=feature.nullable,
                        coerce=feature.coerce,
                        required=required,
                    )
                # AnyInt / AnyFloat: width-agnostic dtypes, same hook as DateTime
                # so Feature.coerce and Schema.coerce both reach pandera.
                elif dtype_str in {"int", "float"}:
                    pandera_columns[header] = pandera.Column(
                        AnyInt() if dtype_str == "int" else AnyFloat(),
                        nullable=feature.nullable,
                        coerce=feature.coerce,
                        required=required,
                        checks=feature_checks,
                    )
                # "str" via check_dtype/check_pandera_str: keep pandas 2
                # Column("str") results on pandas 3 (see check_pandera_str).
                # dtype=None, so coerce on this path is a no-op.
                elif dtype_str in {
                    "bool",
                    "num",
                    "str",
                    "path",
                    "url",
                } or dtype_str.startswith("list"):
                    if isinstance(self._dataset, pd.DataFrame):
                        dtype = (
                            self._dataset[header].dtype
                            if header in self._dataset.keys()
                            else None
                        )
                    else:
                        dtype = None
                    pandera_columns[header] = pandera.Column(
                        dtype=None,
                        checks=[
                            pandera.Check(
                                check_dtype(dtype_str, feature.nullable),
                                element_wise=False,
                                error=f"Column '{header}' failed dtype check for '{dtype_str}': got {dtype}",
                            ),
                            *feature_checks,
                        ],
                        nullable=feature.nullable,
                        coerce=feature.coerce,
                        required=required,
                    )
                elif dtype_str == "dict":
                    pandera_columns[header] = pandera.Column(
                        dtype=object,
                        nullable=feature.nullable,
                        coerce=feature.coerce,
                        required=required,
                        checks=pandera.Check(
                            lambda s: s.dropna().apply(is_dict_value).all(),
                            error="Non-null values must be dicts or strings representing dicts",
                        ),
                    )
                else:
                    exact = parse_exact_datetime_dtype(dtype_str)
                    pandera_dtype: Any
                    if dtype_str == "datetime":
                        pandera_dtype = AnyNaiveDatetime()
                    elif is_utc_datetime_dtype(dtype_str):
                        pandera_dtype = AnyUTCDatetime()
                    elif exact is not None and exact[1]:
                        # Pandera checks datetime64[unit, UTC] exactly.
                        pandera_dtype = dtype_str
                    elif exact is not None:
                        # Pandera collapses naive datetime64[us] to nanoseconds.
                        pandera_dtype = None
                    else:
                        pandera_dtype = (
                            dtype_str if not dtype_str.startswith("cat") else "category"
                        )
                    column = pandera.Column(
                        pandera_dtype,
                        nullable=feature.nullable,
                        coerce=feature.coerce,
                        required=required,
                    )
                    if exact is not None and not exact[1]:
                        unit = exact[0]
                        expected = f"datetime64[{unit}]"
                        column.checks.append(
                            pandera.Check(
                                lambda series, expected=expected: str(series.dtype)
                                == expected,
                                element_wise=False,
                                error=f"WRONG_DATATYPE: expected series to have type {expected}",
                            )
                        )
                    pandera_columns[header] = column
                if pattern is not None:
                    if self._is_polars:
                        name = self._polars_column_aliases.get(header, header)
                        polars_regex_columns[name] = _polars_regex_column(
                            feature, pattern
                        )
                    else:
                        pandera_columns[header].checks.append(
                            _pandas_regex_check(feature, pattern)
                        )
                if dtype_str.startswith("cat") or dtype_str.startswith("list[cat["):
                    # validate categoricals if the column is required or if the column is present
                    # but exclude the index feature from column categoricals
                    if (self._is_polars or required or header in dataset_columns) and (
                        schema._index_feature_uid is None
                        or feature.uid != schema._index_feature_uid
                    ):
                        categoricals.append(feature)
            # in almost no case, an index should have a pandas.CategoricalDtype in a DataFrame
            # so, we're typing it as `str` here
            if index_feature is not None:
                index_dtype = (
                    "str"
                    if index_feature._dtype_str.startswith("cat")
                    else index_feature._dtype_str
                )
                index_pattern = index_feature._validate_regex()
                if index_dtype == "str":
                    # same str rules as columns (incl. empty default RangeIndex)
                    pandera_index = pandera.Index(
                        dtype=None,
                        checks=pandera.Check(
                            check_pandera_str,
                            element_wise=False,
                            error="expected series 'None' to have type str",
                        ),
                    )
                elif index_dtype == "int":
                    pandera_index = pandera.Index(AnyInt(), coerce=index_feature.coerce)
                elif index_dtype == "float":
                    pandera_index = pandera.Index(
                        AnyFloat(), coerce=index_feature.coerce
                    )
                elif index_dtype == "datetime":
                    pandera_index = pandera.Index(
                        AnyNaiveDatetime(), coerce=index_feature.coerce
                    )
                elif is_utc_datetime_dtype(index_dtype):
                    pandera_index = pandera.Index(
                        AnyUTCDatetime(), coerce=index_feature.coerce
                    )
                elif (exact := parse_exact_datetime_dtype(index_dtype)) is not None:
                    if exact[1]:
                        pandera_index = pandera.Index(
                            index_dtype, coerce=index_feature.coerce
                        )
                    else:
                        unit = exact[0]
                        expected = f"datetime64[{unit}]"
                        pandera_index = pandera.Index(
                            dtype=None,
                            checks=pandera.Check(
                                lambda series, expected=expected: str(series.dtype)
                                == expected,
                                element_wise=False,
                                error=f"WRONG_DATATYPE: expected series to have type {expected}",
                            ),
                        )
                else:
                    pandera_index = pandera.Index(index_dtype)
                pandera_index.unique = index_feature.unique
                if index_feature.min_value is not None:
                    pandera_index.checks.append(
                        pandera.Check.ge(index_feature.min_value)
                    )
                if index_feature.max_value is not None:
                    pandera_index.checks.append(
                        pandera.Check.le(index_feature.max_value)
                    )
                if index_pattern is not None:
                    pandera_index.checks.append(
                        _pandas_regex_check(index_feature, index_pattern)
                    )
                if index_feature.min_value is not None:
                    pandera_index.checks.append(
                        pandera.Check.ge(index_feature.min_value)
                    )
                if index_feature.max_value is not None:
                    pandera_index.checks.append(
                        pandera.Check.le(index_feature.max_value)
                    )
                if index_feature.unique:
                    pandera_index.unique = True
            else:
                pandera_index = None
            if schema.maximal_set:
                # allow any columns starting with "__lamindb" even if maximal_set is True
                backend = polars_pandera if self._is_polars else pandera
                pandera_columns[LAMINDB_COLUMN_PREFIX_REGEX] = backend.Column(
                    regex=True, required=False, nullable=True
                )
            if self._is_polars:
                self._pandera_schema = polars_pandera.DataFrameSchema(
                    pandera_columns,
                    # Polars cannot coerce dtype=None columns. The schema flag
                    # is propagated to typed columns by polars_column instead.
                    coerce=False,
                    strict=schema.maximal_set,
                    ordered=schema.ordered_set,
                )
                if polars_regex_columns:
                    self._polars_regex_schema = polars_pandera.DataFrameSchema(
                        polars_regex_columns
                    )
            else:
                self._pandera_schema = pandera.DataFrameSchema(
                    pandera_columns,
                    index=pandera_index,
                    coerce=schema.coerce,
                    strict=schema.maximal_set,
                    ordered=schema.ordered_set,
                )
        if (
            schema.itype == "Composite"
        ):  # backward compat, should be migrated to Feature.name
            columns_field = Feature.name
        else:
            columns_field = parse_cat_dtype(schema.itype, is_itype=True)["field"]
        # in the DataFrameCatManager, we use the
        # actual columns of the dataset, not the pandera columns
        # the pandera columns might have additional optional columns
        self._cat_manager = DataFrameCatManager(
            self._dataset,
            columns_field=columns_field,
            categoricals=categoricals,
            index=index_feature,
            slot=slot,
            using=using,
            maximal_set=schema.maximal_set,
            schema=schema,
            dataset_setter=self._set_dataset if self._is_polars else None,
            member_key=self._feature_key,
        )

    @property
    def _has_dataframe_rules(self) -> bool:
        return bool(
            self._has_feature_rules or self._schema.unique or self._schema.sorted_by
        )

    def _set_dataset(self, dataset) -> None:
        self._dataset = dataset
        self._cat_manager._dataset = dataset
        # Cached distinct values belong to the previous frame.
        self._cat_manager._unique_values = None
        self._is_validated = False

    @property
    @doc_args(CAT_MANAGER_DOCSTRING)
    def cat(self) -> DataFrameCatManager:
        """{}"""  # noqa: D415
        return self._cat_manager

    def standardize(self) -> None:
        """Standardize the dataset.

        - Adds missing columns for features
        - Fills missing values for features with default values
        """
        if self._artifact is not None:
            raise RuntimeError(
                "Cannot mutate the dataset when an artifact is passed! Please load the dataset into memory using `dataset.load()` and pass it to a curator."
            )

        for feature in self._schema.members:
            header = getattr(feature, self._feature_key)
            if self._is_polars:
                import polars as pl

                from ._polars import polars_dtype

                if header not in self._dataset.collect_schema().names():
                    if feature.default_value is None and not feature.nullable:
                        raise ValidationError(
                            f"Missing column {header} cannot be added because is not nullable and has no default value"
                        )
                    fill = pl.lit(feature.default_value)
                    # pl.lit(None) is an untyped Null column. Typed date and
                    # datetime checks reject that even when the feature is nullable.
                    if feature.default_value is None:
                        dtype = polars_dtype(feature._dtype_str)
                        if dtype is not None:
                            fill = fill.cast(dtype)
                    self._set_dataset(
                        self._dataset.with_columns(
                            pl.repeat(fill, pl.len()).alias(header)
                        )
                    )
                    logger.important(
                        f"added column {header} with fill value {feature.default_value}"
                    )
                elif feature.default_value is not None:
                    frame, aliases = _polars_with_literal_aliases(
                        self._dataset, [header]
                    )
                    name = aliases.get(header, header)
                    frame = frame.with_columns(
                        pl.col(name).fill_null(feature.default_value)
                    )
                    if aliases:
                        frame = frame.rename(
                            {alias: name for name, alias in aliases.items()}
                        )
                    self._set_dataset(frame)
                continue
            if header not in self._dataset.columns:
                if feature.default_value is not None or feature.nullable:
                    fill_value = (
                        feature.default_value
                        if feature.default_value is not None
                        else pd.NA
                    )
                    dtype_str = feature._dtype_str
                    if dtype_str.startswith("cat"):
                        self._dataset[header] = pd.Categorical(
                            [fill_value] * len(self._dataset)
                        )
                    else:
                        self._dataset[header] = fill_value
                    logger.important(
                        f"added column {header} with fill value {fill_value}"
                    )
                else:
                    raise ValidationError(
                        f"Missing column {header} cannot be added because is not nullable and has no default value"
                    )
            else:
                if feature.default_value is not None:
                    if isinstance(self._dataset[header].dtype, pd.CategoricalDtype):
                        if (
                            feature.default_value
                            not in self._dataset[header].cat.categories
                        ):
                            self._dataset[header] = self._dataset[
                                header
                            ].cat.add_categories(feature.default_value)
                    self._dataset[header] = self._dataset[header].fillna(
                        feature.default_value
                    )

    def _cat_manager_validate(self) -> None:
        self.cat.validate()

        if self.cat._is_validated:
            self._is_validated = True
        else:
            self._is_validated = False
            raise ValidationError(self.cat._validate_category_error_messages)

    @doc_args(VALIDATE_DOCSTRING)
    def validate(self) -> None:
        """{}"""  # noqa: D415
        self._validate()

    def _unique_groups(self, names) -> list[list[str]]:
        unique_groups = [
            [name] for name in sorted(self._feature_unique_columns) if name in names
        ]
        if self._schema.unique:
            unique_groups.append(self._schema.unique)
        return unique_groups

    def _validate_lazyframe(self, *, skip_sorted: bool) -> bool:
        """Validate a LazyFrame with one combined query.

        Only failed checks are queried again, to report them in the usual
        format. Returns `False` for a reserved column-name collision.
        """
        import polars as pl
        from pandera.config import ValidationDepth, config_context

        from ._polars import _data_checks, _deferred_checks

        names = self._dataset.collect_schema().names()
        if set(self._polars_column_aliases.values()) & set(names):
            return False
        aliases = {
            name: alias
            for name, alias in self._polars_column_aliases.items()
            if name in names
        }
        dataset = self._dataset.rename(aliases) if aliases else self._dataset
        # Each aggregate records the specific check needed for error reporting.
        checks: list = []
        token = _deferred_checks.set(checks)
        try:
            # Coerces lazily and checks the schema; data checks are added below.
            with config_context(validation_depth=ValidationDepth.SCHEMA_ONLY):
                validated = self._pandera_schema.validate(dataset, lazy=True)
        except (pandera.errors.SchemaError, pandera.errors.SchemaErrors) as err:
            raise self._pandera_validation_error(err) from err
        finally:
            _deferred_checks.reset(token)
        schema = validated.collect_schema()
        positions = {name: i for i, name in enumerate(schema.names())}
        coerced = []
        for key, feature, pattern in self._polars_column_checks:
            if key in positions:
                checks.extend(
                    (kind, key, check)
                    for kind, check in _data_checks(feature, key, schema[key], pattern)
                )
                if self._pandera_schema.columns[key].coerce:
                    coerced.append(key)
                    # Read the values so that a failed lazy cast raises; Polars
                    # skips the cast if only null counts are requested.
                    value = pl.col(key)
                    checks.append(
                        (
                            "coerce",
                            key,
                            value.max().is_not_null() | value.is_null().all(),
                        )
                    )

        def column(name: str) -> tuple[Any, Any]:
            key = aliases.get(name, name)
            return pl.nth(positions[key]), schema[key]

        unique_groups = self._unique_groups(names)
        sort_keys = [] if skip_sorted else self._schema.sorted_by
        _validate_dataframe_rule_columns(names, unique_groups, sort_keys)
        for columns in unique_groups:
            keys = []
            for i, name in enumerate(columns):
                value, _ = column(name)
                keys.append(value.alias(f"key_{i}"))
            checks.append(
                ("unique", tuple(columns), ~pl.struct(keys).is_duplicated().any())
            )
        if sort_keys:
            modes = (
                ("ieee", "polars", "duckdb")
                if self._schema.sort_order == "portable"
                else (self._schema.sort_order,)
            )
            for mode in modes:
                comparisons = []
                for name, ascending in sort_keys:
                    value, dtype = column(name)
                    comparisons.append(
                        _polars_compare_values(
                            value.shift(1), value, dtype, ascending, mode
                        )
                    )
                # The first row has no predecessor. Slicing it off instead yields a
                # wrong result on Polars 1.33.
                first = pl.int_range(0, pl.len()) == 0
                difference = _polars_first_difference(comparisons)
                checks.append(
                    (
                        "sorted",
                        None,
                        (pl.when(first).then(0).otherwise(difference) <= 0).all(),
                    )
                )
        failed = [(kind, key) for kind, key, check in checks if check is False]
        cat_keys = [
            feature.name
            for feature in self._cat_manager._categoricals
            if feature.name in names
        ]
        expressions = [
            check.alias(f"__check_{i}")
            for i, (_, _, check) in enumerate(checks)
            if isinstance(check, pl.Expr)
        ]
        expressions.extend(
            DataFrameCatManager._unique_values_expression(*column(key)).alias(
                f"__cat_{i}"
            )
            for i, key in enumerate(cat_keys)
        )
        result = None
        if expressions and not failed:
            try:
                result = _polars_collect_streaming(validated.select(expressions))
            except (pl.exceptions.InvalidOperationError, pl.exceptions.ComputeError):
                # A lazy cast failed; report the coerced columns.
                self._raise_failed_coercions(dataset, coerced)
                raise
            failed = [
                (kind, key)
                for i, (kind, key, check) in enumerate(checks)
                if isinstance(check, pl.Expr) and not result[f"__check_{i}"].item()
            ]
        if failed:
            # Pandera column checks precede regex and dataframe-wide rules.
            for kind, key in sorted(
                failed,
                key=lambda item: {"regex": 1, "unique": 2, "sorted": 3}.get(item[0], 0),
            ):
                if kind == "unique":
                    raise ValidationError(f"Columns {list(key)} must be unique")
                if kind == "sorted":
                    raise ValidationError(f"Dataframe is not sorted by {sort_keys}")
                self._raise_failed_column_check(validated, kind, key)
                raise RuntimeError(
                    f"Combined {kind} check failed for {key!r}, but its "
                    "targeted validation passed"
                )
        if aliases:
            validated = validated.rename(
                {alias: name for name, alias in aliases.items()}
            )
        self._set_dataset(validated)
        if cat_keys:
            self._cat_manager._unique_values = {
                key: pd.Series(result[f"__cat_{i}"][0].to_list(), name=key)
                for i, key in enumerate(cat_keys)
            }
        return True

    def _raise_failed_column_check(self, dataset: Any, kind: str, key: str) -> None:
        """Report one failed check using the corresponding Pandera check."""
        from pandera.config import ValidationDepth, config_context

        if kind == "regex":
            schema = self._polars_regex_schema.select_columns([key])
        else:
            schema = self._pandera_schema.select_columns([key])
            column = schema.columns[key]
            if kind == "dtype":
                checks = [
                    check
                    for check in column.checks
                    if check.error and "failed dtype check" in check.error
                ]
                dtype = column.dtype
            else:
                checks = [
                    check
                    for check in column.checks
                    if check.error and check.error.startswith(f"{kind}=")
                ]
                dtype = None
            schema = schema.update_column(
                key,
                dtype=dtype,
                checks=checks,
                nullable=kind != "nullable",
                coerce=False,
            )
        try:
            with config_context(validation_depth=ValidationDepth.SCHEMA_AND_DATA):
                schema.validate(dataset.select([key]), lazy=True)
        except (pandera.errors.SchemaError, pandera.errors.SchemaErrors) as err:
            raise self._pandera_validation_error(err) from err

    def _raise_failed_coercions(self, dataset: Any, keys: list[str]) -> None:
        from pandera.config import ValidationDepth, config_context

        for key in keys:
            schema = self._pandera_schema.select_columns([key]).update_column(
                key, checks=[], nullable=True
            )
            try:
                with config_context(validation_depth=ValidationDepth.SCHEMA_AND_DATA):
                    schema.validate(dataset.select([key]), lazy=True)
            except (pandera.errors.SchemaError, pandera.errors.SchemaErrors) as err:
                raise self._pandera_validation_error(err) from err

    def _pandera_validation_error(self, err: Exception) -> ValidationError:
        self._is_validated = False
        has_dtype_error = "WRONG_DATATYPE" in str(err)
        error_msg = str(err)
        for name, alias in self._polars_column_aliases.items():
            error_msg = error_msg.replace(alias, name)
        if has_dtype_error:
            error_msg += "   ▶ Hint: Consider setting `feature.coerce = True` to attempt coercing values during validation to the required dtype."
        return ValidationError(error_msg)

    def _validate(self, *, skip_sorted: bool = False) -> None:
        self._is_validated = False
        if (
            self._is_polars
            and self._pandera_schema is not None
            and type(self._dataset).__name__ == "LazyFrame"
        ):
            if self._validate_lazyframe(skip_sorted=skip_sorted):
                self._cat_manager_validate()
                return
        if self._pandera_schema is not None:
            try:
                # first validate through pandera
                if self._is_polars:
                    from pandera.config import ValidationDepth, config_context

                    names = self._dataset.collect_schema().names()
                    aliases = {
                        name: alias
                        for name, alias in self._polars_column_aliases.items()
                        if name in names
                    }
                    collisions = set(self._polars_column_aliases.values()) & set(names)
                    if collisions:
                        raise InvalidArgument(
                            f"Dataframe contains reserved validation column names: {sorted(collisions)}"
                        )
                    dataset = (
                        self._dataset.rename(aliases) if aliases else self._dataset
                    )
                    with config_context(
                        validation_depth=ValidationDepth.SCHEMA_AND_DATA
                    ):
                        validated = self._pandera_schema.validate(dataset, lazy=True)
                        if self._polars_regex_schema is not None:
                            # Pandera cannot combine scalar dtype failures with
                            # row-level regex failures in one error report.
                            validated = self._polars_regex_schema.validate(
                                validated, lazy=True
                            )
                    if aliases:
                        validated = validated.rename(
                            {alias: name for name, alias in aliases.items()}
                        )
                    self._set_dataset(validated)
                else:
                    validated = self._pandera_schema.validate(self._dataset, lazy=True)
                    # Keep coerced values so saved artifacts carry them. Some
                    # coercions, such as ISO strings to datetime.date, leave the
                    # dtype unchanged. An unchanged copy must stay the caller's
                    # frame so later in-place edits remain visible.
                    if (
                        isinstance(validated, pd.DataFrame)
                        and isinstance(self._dataset, pd.DataFrame)
                        and validated is not self._dataset
                        and (
                            not validated.dtypes.equals(self._dataset.dtypes)
                            or not validated.index.dtype == self._dataset.index.dtype
                            or (
                                self._coercion_requested
                                and not validated.equals(self._dataset)
                            )
                        )
                    ):
                        self._set_dataset(validated)
            except (pandera.errors.SchemaError, pandera.errors.SchemaErrors) as err:
                raise self._pandera_validation_error(err) from err
        if (
            self._feature_unique_columns
            or self._schema.unique
            or self._schema.sorted_by
        ):
            data = self._dataset
            names = data.collect_schema().names() if self._is_polars else data.columns
            _validate_dataframe_rules(
                data,
                self._unique_groups(names),
                [] if skip_sorted else self._schema.sorted_by,
                self._is_polars,
                self._schema.sort_order,
            )
        # then validate lamindb categoricals
        self._cat_manager_validate()


class DataFrameCurator(SlotsCurator):
    # the example in the docstring is tested in test_curators_quickstart_example
    """Curator for `DataFrame`.

    Args:
        dataset: A pandas or Polars DataFrame, a Polars LazyFrame, or an Artifact.
            LazyFrames remain lazy; value checks run in one combined query, and
            only a failure re-runs them one by one to report errors.
            The validated/coerced frame is available through `dataset`.
        schema: A :class:`~lamindb.Schema` object that defines the validation constraints.
        slot: Indicate the slot in a composite curator for a composite data structure.
        require_saved_schema: Whether the schema must be saved before curation.

    Examples:

        For a simple example using a flexible schema, see :meth:`~lamindb.Artifact.from_dataframe`.

        Here is an example that enforces a minimal set of columns in the dataframe.

        .. literalinclude:: scripts/curate_dataframe_minimal_errors.py
            :language: python

        Under-the-hood, this used the following schema.

        .. literalinclude:: scripts/define_mini_immuno_schema_flexible.py
            :language: python

        Valid features & labels were defined as:

        .. literalinclude:: scripts/define_mini_immuno_features_labels.py
            :language: python

        It is also possible to curate the `attrs` slot.

        .. literalinclude:: scripts/curate_dataframe_attrs.py
            :language: python
    """

    def __init__(
        self,
        dataset: pd.DataFrame | PolarsDataFrame | PolarsLazyFrame | Artifact,
        schema: Schema,
        *,
        slot: str | None = None,
        features: dict[str, Any] | None = None,
        require_saved_schema: bool = True,
        using: str | None = None,
        members: list[Feature] | None = None,
        index: Feature | None | _UnsetIndex = _UNSET_INDEX,
        external_members: list[Feature] | None = None,
    ) -> None:
        # loads or opens dataset, dataset may be an artifact
        super().__init__(
            dataset=dataset,
            schema=schema,
            features=features,
            require_saved_schema=require_saved_schema,
            external_members=external_members,
        )
        self._using = using
        self._sort_validated_artifact: tuple[Artifact, Any] | None = None
        # uses open dataset at self._dataset
        self._atomic_curator = ComponentCurator(
            dataset=self._dataset,
            schema=schema,
            slot=slot,
            require_saved_schema=require_saved_schema,
            using=using,
            members=members,
            index=index,
        )
        self._dataset = self._atomic_curator._dataset
        # Handle (nested) attrs
        if slot is None and schema.slots:
            for slot_name, slot_schema in schema.slots.items():
                if slot_name.startswith("attrs"):
                    if self._atomic_curator._is_polars:
                        raise InvalidArgument(
                            "Polars frames do not have an attrs slot. Use external features instead."
                        )
                    path_parts = slot_name.split(":")
                    attrs_dict = getattr(self._dataset, "attrs", None)
                    if attrs_dict is not None:
                        if len(path_parts) == 1:
                            data = attrs_dict
                        else:
                            deeper_keys = path_parts[1:]
                            data = _resolve_schema_slot_path(
                                attrs_dict, deeper_keys, slot_name, "attrs"
                            )
                        df = convert_dict_to_dataframe_for_validation(data, slot_schema)
                        self._slots[slot_name] = ComponentCurator(
                            df,
                            slot_schema,
                            slot=slot_name,
                            require_saved_schema=require_saved_schema,
                            using=using,
                        )
                elif slot_name != EXTERNAL_SLOT:
                    raise ValueError(
                        f"Slot '{slot_name}' is not supported for DataFrameCurator. Must be 'attrs'."
                    )

    @property
    def cat(self) -> DataFrameCatManager:
        """Manage categoricals by updating registries."""
        return self._atomic_curator.cat

    @property
    def dataset(self) -> pd.DataFrame | PolarsDataFrame | PolarsLazyFrame:
        """The curated frame, preserving Polars LazyFrame inputs as LazyFrames."""
        return self._atomic_curator._dataset

    def standardize(self) -> None:
        """Standardize the dataset.

        - Adds missing columns for features
        - Fills missing values for features with default values
        """
        self._atomic_curator.standardize()
        for slot_curator in self._slots.values():
            slot_curator.standardize()

    @doc_args(VALIDATE_DOCSTRING)
    def validate(self) -> None:
        """{}."""
        self._validate()

    def _validate(self, *, skip_sorted: bool = False) -> None:
        self._is_validated = False
        if skip_sorted:
            self._atomic_curator._validate(skip_sorted=True)
        else:
            self._atomic_curator.validate()
        self._dataset = self.dataset
        self._is_validated = self._atomic_curator._is_validated
        super().validate()

    @doc_args(SAVE_ARTIFACT_DOCSTRING)
    def save_artifact(
        self,
        *,
        key: str | None = None,
        description: str | None = None,
        revises: Artifact | None = None,
        run: Run | None = None,
        parquet_kwargs: dict[str, Any] | None = None,
        streaming_unique_backend: Literal["auto", "polars", "hashfilter"] = "auto",
        **kwargs: Any,
    ) -> Artifact:
        """{}.

        Args:
            parquet_kwargs: Parquet writer options.
            streaming_unique_backend: Unsorted uniqueness backend for validated
                LazyFrame streaming: `"auto"` (default), `"polars"`, or `"hashfilter"`.
        """
        if self._artifact is None and self._atomic_curator._is_polars:
            import polars as pl

            original = self.dataset
            if isinstance(original, pl.LazyFrame):
                if "schema" in kwargs or "features" in kwargs:
                    raise InvalidArgument(
                        "Pass schema and features to the curator, not to save_artifact."
                    )
                try:
                    artifact = Artifact.from_dataframe(
                        original,
                        key=key,
                        description=description,
                        revises=revises,
                        run=run,
                        schema=self._schema,
                        features=self._external_features,
                        parquet_kwargs=parquet_kwargs,
                        streaming_unique_backend=streaming_unique_backend,
                        **kwargs,
                    ).save()
                    self._artifact = artifact
                    return artifact
                finally:
                    self._is_validated = False
                    self._atomic_curator._is_validated = False
        if streaming_unique_backend not in {"auto", "polars"}:
            raise ValueError(
                "streaming_unique_backend requires an unbound Polars LazyFrame curator."
            )
        if parquet_kwargs is not None:
            kwargs["parquet_kwargs"] = parquet_kwargs
        deferred_sort = False
        if (
            self._artifact is None
            and self._atomic_curator._is_polars
            and self._schema.sorted_by
        ):
            import polars as pl

            from lamindb.core.storage.objects import _infer_dataframe_suffix

            if isinstance(self.dataset, pl.LazyFrame):
                if _infer_dataframe_suffix(kwargs.get("format")) != ".lance" and not (
                    key or ""
                ).endswith(".lance"):
                    # the writer validates the order while writing
                    deferred_sort = True
                    kwargs["_lamindb_sorted_by"] = self._schema.sorted_by
                    kwargs["_lamindb_sort_order"] = self._schema.sort_order
        validated_artifact = self._sort_validated_artifact
        reuse_validated = False
        if validated_artifact is not None:
            self._sort_validated_artifact = None
            reuse_validated = (
                self._artifact is validated_artifact[0]
                and self.dataset is validated_artifact[1]
            )
        if not reuse_validated and (
            not self._is_validated
            or not self._atomic_curator._is_validated
            or self._atomic_curator._has_dataframe_rules
            or any(curator._has_dataframe_rules for curator in self._slots.values())
        ):
            if deferred_sort:
                self._validate(skip_sorted=True)
            else:
                self.validate()
        self._dataset = self.dataset
        self._slots["columns"] = self._atomic_curator
        format_value = kwargs.get("format")
        suffix = (
            format_value.get("suffix")
            if isinstance(format_value, dict)
            else format_value
        )
        if self._artifact is None and (
            suffix == ".lance" or (suffix is None and (key or "").endswith(".lance"))
        ):
            from lamindb.core.storage._lance import warn_lance_sorted_snapshot

            warn_lance_sorted_snapshot(self._schema)
        succeeded = False
        try:
            artifact = self._save_artifact(
                key=key,
                description=description,
                revises=revises,
                run=run,
                **kwargs,
            )
            succeeded = True
            return artifact
        finally:
            if deferred_sort and not succeeded:
                self._is_validated = False
                self._atomic_curator._is_validated = False
            del self._slots["columns"]


class DictCurator(DataFrameCurator):
    """Curator for `dict` based on `DataFrameCurator`."""

    def __init__(
        self,
        dataset: dict | Artifact,
        schema: Schema,
        slot: str | None = None,
        require_saved_schema: bool = False,
        using: str | None = None,
        key_label: str = "items",
        validate_keys: bool = False,
        *,
        members: list[Feature] | None = None,
        index: Feature | None | _UnsetIndex = _UNSET_INDEX,
    ) -> None:
        if not isinstance(dataset, dict) and not isinstance(dataset, Artifact):
            raise InvalidArgument("The dataset must be a dict or dict-like artifact.")
        if isinstance(dataset, Artifact):
            assert dataset.otype == "dict", "Artifact must be of otype 'dict'."  # noqa: S101
            d = cast("dict", dataset.load(is_run_input=False))
        else:
            d = dataset
        if members is None:
            members = list(schema.members)
        index_feature = _passed_index(schema, index)
        duplicates = _duplicate_feature_keys(members, schema)
        if duplicates:
            rendered = ", ".join(repr(name) for name in duplicates)
            raise ValidationError(f"features {rendered} share a name")
        df = convert_dict_to_dataframe_for_validation(
            d, schema, members=members, index=index_feature
        )
        super().__init__(
            df,
            schema,
            slot=slot,
            require_saved_schema=require_saved_schema,
            using=using,
            members=members,
            index=index_feature,
        )
        self._atomic_curator.cat._cat_vectors["columns"]._key = key_label
        self._atomic_curator.cat._validate_columns = validate_keys


def validate_external_schema(
    schema: Schema | None,
    *,
    members: list[Feature] | None = None,
) -> None:
    """Validate an external annotation schema definition.

    Optional, non-nullable features must have a default value. When
    `schema.minimal_set=False`, all members are treated as optional.
    The index feature and features using `values_through` are exempt
    from this check.

    Args:
        schema: The annotation schema, such as the `__external__`
            component of a composite schema.
        members: Preloaded schema members to avoid querying
            `schema.members` again.
    """
    if schema is None or (schema._state.adding and not hasattr(schema, "_features")):
        return
    optional_uids = set(schema.optionals.get_uids())
    if schema.minimal_set and not optional_uids:
        return
    features = list(schema.members) if members is None else members
    if not features or not isinstance(features[0], Feature):
        return
    from lamindb.models.record import (
        get_feature_sqlrecord_field,
        get_feature_values_through_source_uid,
    )

    index_uid = schema._index_feature_uid
    invalid_features = [
        feature.name
        for feature in features
        if (
            (not schema.minimal_set or feature.uid in optional_uids)
            and not feature.nullable
            and feature.default_value is None
            and feature.uid != index_uid
            # Exclude both forms of values_through: record fields and reverse relations.
            and get_feature_sqlrecord_field(feature) is None
            and get_feature_values_through_source_uid(feature) is None
        )
    ]
    if invalid_features:
        names = ", ".join(repr(name) for name in invalid_features)
        raise InvalidArgument(
            f"Optional non-nullable features without a default_value: {names}."
        )


def validate_external_features(
    schema: Schema,
    features: dict[str, Any] | None,
    artifact: Artifact | None = None,
    *,
    external_members: list[Feature] | None = None,
) -> dict[str, Any] | None:
    """Validate feature values against a schema's `__external__` slot.

    Returns the feature dictionary when the slot exists, including values read
    from a saved artifact when none were passed. Returns `None` when the schema
    has no external slot.

    Args:
        schema: The parent schema containing the `__external__` slot.
        features: External annotation values, keyed by feature name.
        artifact: Existing artifact to read annotation values from when needed.
        external_members: Preloaded external schema members to avoid querying
            them again. Must match
            `list(schema.slots["__external__"].members)`, including their order.
    """
    slot_schema = external_slot_schema(schema)
    if slot_schema is None:
        return None
    if not features:
        if artifact is not None and not artifact._state.adding:
            logger.important(
                "no new external features provided, using existing external features of artifact for validation"
            )
            features = artifact.features.get_values(external_only=True)
        else:
            raise ValidationError(
                "External features slot is defined in schema but no external features were provided."
            )
    DictCurator(features, slot_schema, members=external_members).validate()
    return features


def _resolve_schema_slot_path(
    target_dict: dict[str, Any], slot_keys: Iterable[str], slot: str, base_path: str
) -> Any:
    """Resolve a schema slot path by traversing nested dictionary keys.

    Args:
        target_dict: Root dictionary to traverse
        slot_keys: Sequence of keys defining the paths to traverse
        slot_name: Schema slot identifier for error context
        base_path: Base path string for error context

    Returns:
        The value at the resolved path
    """
    current = target_dict

    for key in slot_keys:
        base_path += f"['{key}']"
        try:
            current = current[key]
        except (
            KeyError,
            TypeError,
        ):  # if not a dict, raises TypeError; if a dict and key not found, raises KeyError
            available = (
                list(current.keys())
                if isinstance(current, dict)
                else "none (not a dict)"
            )
            raise InvalidArgument(
                f"Schema slot '{slot}' requires keys {base_path} but key '{key}' "
                f"not found. Available keys at this level: {available}."
            ) from None

    return current


def _handle_dict_slots(
    dataset: ScverseDataStructures, slot: str
) -> tuple[pd.DataFrame | None, str | None, str | None]:
    """Handle dict-based slot paths (uns/attrs standalone or of modalities) for all ScverseCurators.

    Supports two patterns:
        - Direct dict access: "uns", "attrs", "uns:key1:key2", "attrs:key"
        - Modality dict access: "modality:uns"

    Args:
        dataset: The scverse datastructure object
        slot: The slot path string to parse like 'uns:path:to'.

    Returns:
        tuple: (dataframe, modality_key, remaining_slot_path)
            - dataframe: Single-row DataFrame containing the resolved data
            - modality_key: Modality identifier if slot targets modality dict, else None
            - remaining_slot_path: The dict attribute and nested keys as string
    """
    path_parts = slot.split(":")

    # Handle direct dict slots: "uns", "attrs", "uns:key1:key2:..."
    if len(path_parts) >= 1 and path_parts[0] in ["uns", "attrs"]:
        dict_attr = getattr(dataset, path_parts[0], None)
        if dict_attr is not None:
            if len(path_parts) == 1:
                return pd.DataFrame([dict_attr]), None, path_parts[0]

            deeper_keys = path_parts[1:]
            data = _resolve_schema_slot_path(
                dict_attr, deeper_keys, slot, path_parts[0]
            )
            return pd.DataFrame([data]), None, ":".join(path_parts[1:])

    # Handle modality dict slots: "modality:uns", "modality:uns:key1:key2"
    elif len(path_parts) >= 2 and path_parts[1] in ["uns", "attrs"]:
        modality, dict_name = path_parts[0], path_parts[1]
        try:
            modality_dataset = dataset[modality]
            dict_attr = getattr(modality_dataset, dict_name, None)
            if dict_attr is not None:
                if len(path_parts) == 2:
                    return pd.DataFrame([dict_attr]), modality, dict_name

                deeper_keys = path_parts[2:]
                data = _resolve_schema_slot_path(
                    dict_attr, deeper_keys, slot, f"{modality}.{dict_name}"
                )
                return pd.DataFrame([data]), modality, ":".join(path_parts[1:])
        except (KeyError, AttributeError):
            pass
    else:
        raise InvalidArgument(
            f"Invalid dict slot pattern '{slot}'. Expected formats: "
            f"'uns', 'attrs', 'uns:key', 'attrs:key', 'modality:uns'"
        )

    return None, None, None


@doc_args(SLOTS_DETAILS_DOCSTRING)
class AnnDataCurator(SlotsCurator):
    """Curator for `AnnData`.

    {}

    Args:
        dataset: The AnnData-like object to validate & annotate.
        schema: A :class:`~lamindb.Schema` object that defines the validation constraints.
        features: External feature values for the `__external__` slot.

    Examples:

        Curate Ensembl gene IDs and valid features in obs:

        .. literalinclude:: scripts/curate_anndata_flexible.py
            :language: python
            :caption: curate_anndata_flexible.py

        Curate `uns` dictionary:

        .. literalinclude:: scripts/curate_anndata_uns.py
            :language: python
            :caption: curate_anndata_uns.py

    See Also:
        :meth:`~lamindb.Artifact.from_anndata`.
    """

    def __init__(
        self,
        dataset: AnnData | Artifact,
        schema: Schema,
        *,
        features: dict[str, Any] | None = None,
        external_members: list[Feature] | None = None,
    ) -> None:
        super().__init__(
            dataset=dataset,
            schema=schema,
            features=features,
            external_members=external_members,
        )
        if not data_is_scversedatastructure(self._dataset, "AnnData"):
            raise InvalidArgument("dataset must be AnnData-like.")
        if schema.otype != "AnnData":
            raise InvalidArgument("Schema otype must be 'AnnData'.")

        for slot, slot_schema in schema.slots.items():
            if slot == EXTERNAL_SLOT:
                continue
            if slot not in {"var", "var.T", "obs"} and not slot.startswith("uns"):
                raise ValueError(
                    f"AnnDataCurator currently only supports the slots 'var', 'var.T', 'obs', and 'uns', not {slot}"
                )
            if slot.startswith("uns"):
                df, _, _ = _handle_dict_slots(self._dataset, slot)
            elif slot in {"obs", "var", "var.T"}:
                df = (
                    getattr(self._dataset, slot.strip(".T")).T
                    if slot == "var.T"
                    or (
                        slot == "var"
                        and schema.slots["var"].itype is not None
                        # startswith("Feature") covers both "Feature" and "Feature[uid]":
                        # neither generic nor scoped Feature schemas use gene-ID indices,
                        # so neither should be transposed. Only gene-registry itypes
                        # (e.g. "bionty.Gene.ensembl_gene_id") need transposition.
                        and not schema.slots["var"].itype.startswith("Feature")
                    )
                    else getattr(self._dataset, slot)
                )
            self._slots[slot] = ComponentCurator(df, slot_schema, slot=slot)

            # Handle var index naming for backward compat
            if (
                slot == "var"
                and schema.slots["var"].itype is not None
                and not schema.slots["var"].itype.startswith("Feature")
            ):
                logger.warning(
                    "auto-transposed `var` for backward compat, please indicate transposition in the schema definition by calling out `.T`: slots={'var.T': itype=bt.Gene.ensembl_gene_id}"
                )
                self._slots["var"].cat._cat_vectors["var_index"] = self._slots[
                    "var"
                ].cat._cat_vectors.pop("columns")
                self._slots["var"].cat._cat_vectors["var_index"]._key = "var_index"


def _assign_var_fields_categoricals_multimodal(
    modality: str | None,
    slot_type: str,
    slot: str,
    slot_schema: Schema,
    var_fields: dict[str, FieldAttr],
    cat_vectors: dict[str, dict[str, CatVector]],
    slots: dict[str, ComponentCurator],
) -> None:
    """Assigns var_fields and categoricals for multimodal data curators."""
    if modality is not None:
        var_fields[modality] = None
        cat_vectors[modality] = {}

    if slot_type == "var":
        var_field = parse_cat_dtype(slot_schema.itype, is_itype=True)["field"]
        if modality is None:
            # This should rarely/never be used since tables should have different var fields
            var_fields[slot] = var_field  # pragma: no cover
        else:
            # Note that this is NOT nested since the nested key is always "var"
            var_fields[modality] = var_field
    else:
        obs_fields = slots[slot].cat._cat_vectors
        if modality is None:
            cat_vectors[slot] = obs_fields
        else:
            # Note that this is NOT nested since the nested key is always "obs"
            cat_vectors[modality] = obs_fields


@doc_args(SLOTS_DETAILS_DOCSTRING)
class MuDataCurator(SlotsCurator):
    """Curator for `MuData`.

    {}

    Args:
        dataset: The MuData-like object to validate & annotate.
        schema: A :class:`~lamindb.Schema` object that defines the validation constraints.
        features: External feature values for the `__external__` slot.

    Example:
        .. literalinclude:: scripts/curate_mudata.py
            :language: python
            :caption: curate_mudata.py

    See Also:
        :meth:`~lamindb.Artifact.from_mudata`.
    """

    def __init__(
        self,
        dataset: MuData | Artifact,
        schema: Schema,
        *,
        features: dict[str, Any] | None = None,
        external_members: list[Feature] | None = None,
    ) -> None:
        super().__init__(
            dataset=dataset,
            schema=schema,
            features=features,
            external_members=external_members,
        )
        if not data_is_scversedatastructure(self._dataset, "MuData"):
            raise InvalidArgument("dataset must be MuData-like.")
        if schema.otype != "MuData":
            raise InvalidArgument("Schema otype must be 'MuData'.")

        for slot, slot_schema in schema.slots.items():
            if slot == EXTERNAL_SLOT:
                continue
            # Handle slots: "mdata.uns", "modality:uns"
            if "uns" in slot:
                df, modality, modality_slot = _handle_dict_slots(self._dataset, slot)
            else:
                # Handle slots: "modality:obs", "modality:var"
                parts = slot.split(":")
                if len(parts) == 2:
                    modality, modality_slot = parts
                    try:
                        schema_dataset = self._dataset[modality]
                        df = getattr(schema_dataset, modality_slot.rstrip(".T"))
                    except KeyError:
                        raise InvalidArgument(
                            f"Modality '{modality}' not found in MuData"
                        ) from None
                    except AttributeError:
                        raise InvalidArgument(
                            f"Attribute '{modality_slot}' not found on modality '{modality}'"
                        ) from None
                else:
                    # Handle slots: "mdata:obs", "mdata:var" (uns is a dictionary and gets handled above)
                    modality, modality_slot = None, slot
                    schema_dataset = self._dataset
                    df = getattr(schema_dataset, modality_slot.rstrip(".T"))

            # Transpose var if necessary
            if (
                modality_slot == "var"
                and schema.slots[slot].itype is not None
                and not schema.slots[slot].itype.startswith("Feature")
            ):
                logger.warning(
                    "auto-transposed `var` for backward compat, please indicate transposition in the schema definition by calling out `.T`: slots={'var.T': itype=bt.Gene.ensembl_gene_id}"
                )
                df = df.T
            elif modality_slot == "var.T":
                df = df.T

            self._slots[slot] = ComponentCurator(df, slot_schema, slot=slot)

            _assign_var_fields_categoricals_multimodal(
                modality=modality,
                slot_type=modality_slot,
                slot=slot,
                slot_schema=slot_schema,
                var_fields=self._var_fields,
                cat_vectors=self._cat_vectors,
                slots=self._slots,
            )

        self._columns_field = self._var_fields


@doc_args(SLOTS_DETAILS_DOCSTRING)
class SpatialDataCurator(SlotsCurator):
    """Curator for `SpatialData`.

    {}

    Background: `blog.lamin.ai/spatialdata <https://blog.lamin.ai/spatialdata>`__.

    Args:
        dataset: The SpatialData-like object to validate & annotate.
        schema: A :class:`~lamindb.Schema` object that defines the validation constraints.
        features: External feature values for the `__external__` slot.

    Example:
        .. literalinclude:: scripts/curate_spatialdata.py
            :language: python
            :caption: curate_spatialdata.py

    See Also:
        :meth:`~lamindb.Artifact.from_spatialdata`.
        :attr:`~lamindb.Schema.formats`.
    """

    def __init__(
        self,
        dataset: SpatialData | Artifact,
        schema: Schema,
        *,
        features: dict[str, Any] | None = None,
        external_members: list[Feature] | None = None,
    ) -> None:
        super().__init__(
            dataset=dataset,
            schema=schema,
            features=features,
            external_members=external_members,
        )
        if not data_is_scversedatastructure(self._dataset, "SpatialData"):
            raise InvalidArgument("dataset must be SpatialData-like.")
        if schema.otype != "SpatialData":
            raise InvalidArgument("Schema otype must be 'SpatialData'.")

        for slot, slot_schema in schema.slots.items():
            if slot == EXTERNAL_SLOT:
                continue
            # Handle slots: "sdata:attrs"
            if slot.startswith("attrs"):
                df, table_key, table_slot = _handle_dict_slots(self._dataset, slot)
            else:
                parts = slot.split(":")
                # Handle slots: "tables:table_key:obs", "tables:table_key:var"
                if len(parts) == 3 and parts[0] == "tables":
                    table_key, table_slot = parts[1], parts[2]
                    try:
                        slot_object = self._dataset.tables[table_key]
                        df = getattr(slot_object, table_slot.rstrip(".T"))
                    except KeyError:
                        raise InvalidArgument(
                            f"Table '{table_key}' not found in sdata.tables"
                        ) from None
                    except AttributeError:
                        raise InvalidArgument(
                            f"Attribute '{table_slot}' not found on table '{table_key}'"
                        ) from None
                else:
                    # Handle legacy single keys for backward compatibility
                    if len(parts) == 1 and parts[0] != "attrs":
                        logger.warning(
                            f"please prefix slot {slot} with 'attrs:' going forward"
                        )
                        try:
                            df = pd.DataFrame([self._dataset.attrs[slot]])
                            table_key = None
                            table_slot = slot
                        except KeyError:
                            raise InvalidArgument(
                                f"Slot '{slot}' not found in sdata.attrs"
                            ) from None
                    else:
                        raise InvalidArgument(f"Unrecognized slot format: {slot}")

            # Handle var transposition logic
            if (
                table_slot == "var"
                and schema.slots[slot].itype is not None
                and not schema.slots[slot].itype.startswith("Feature")
            ):
                logger.warning(
                    "auto-transposed `var` for backward compat, please indicate transposition in the schema definition by calling out `.T`: slots={'var.T': itype=bt.Gene.ensembl_gene_id}"
                )
                df = df.T
            elif table_slot == "var.T":
                df = df.T

            self._slots[slot] = ComponentCurator(df, slot_schema, slot)

            _assign_var_fields_categoricals_multimodal(
                modality=table_key,
                slot_type=table_slot,
                slot=slot,
                slot_schema=slot_schema,
                var_fields=self._var_fields,
                cat_vectors=self._cat_vectors,
                slots=self._slots,
            )

        self._columns_field = self._var_fields

    @doc_args(VALIDATE_DOCSTRING)
    def validate(self) -> None:
        """{}"""  # noqa: D415
        # cheap structural checks short-circuit the slot validation
        spec = self._schema.formats.zarr
        if spec is not None:
            validate_zarr_conventions(self, spec)
        super().validate()


@doc_args(SLOTS_DETAILS_DOCSTRING)
class TiledbsomaExperimentCurator(SlotsCurator):
    """Curator for `tiledbsoma.Experiment`.

    {}

    Args:
        dataset: The `tiledbsoma.Experiment` object.
        schema: A :class:`~lamindb.Schema` object that defines the validation constraints.
        features: External feature values for the `__external__` slot.

    Example:

        .. literalinclude:: scripts/curate_soma_experiment.py
            :language: python
            :caption: curate_soma_experiment.py

    See Also:
        :meth:`~lamindb.Artifact.from_tiledbsoma`.
    """

    def __init__(
        self,
        dataset: SOMAExperiment | Artifact,
        schema: Schema,
        *,
        features: dict[str, Any] | None = None,
        external_members: list[Feature] | None = None,
    ) -> None:
        super().__init__(
            dataset=dataset,
            schema=schema,
            features=features,
            external_members=external_members,
        )
        if not data_is_soma_experiment(self._dataset):
            raise InvalidArgument("dataset must be SOMAExperiment-like.")
        if schema.otype != "tiledbsoma":
            raise InvalidArgument("Schema otype must be 'tiledbsoma'.")

        for slot, slot_schema in schema.slots.items():
            if slot == EXTERNAL_SLOT:
                continue
            if slot.startswith("ms:"):
                _, modality_slot = slot.split(":")
                schema_dataset = (
                    self._dataset.ms[modality_slot.removesuffix(".T")]
                    .var.read()
                    .concat()
                    .to_pandas()
                    .drop("soma_joinid", axis=1, errors="ignore")
                )

                self._slots[slot] = ComponentCurator(
                    (schema_dataset.T if modality_slot == "var.T" else schema_dataset),
                    slot_schema,
                )
            else:
                # global Experiment obs slot
                modality_slot = slot
                schema_dataset = (
                    self._dataset.obs.read()
                    .concat()
                    .to_pandas()
                    .drop(["soma_joinid", "obs_id"], axis=1, errors="ignore")
                )
                self._slots[slot] = ComponentCurator(
                    schema_dataset,
                    slot_schema,
                )

            _assign_var_fields_categoricals_multimodal(
                modality=slot,  # not passing `measurement` here because it's a constant. The slot has the actual modality
                slot_type=modality_slot,
                slot=slot,
                slot_schema=slot_schema,
                var_fields=self._var_fields,
                cat_vectors=self._cat_vectors,
                slots=self._slots,
            )
        self._columns_field = self._var_fields


class CatVector:
    """Vector with categorical values."""

    def __init__(
        self,
        values_getter: Callable
        | Iterable[str],  # A callable or iterable that returns the values to validate.
        field: FieldAttr,  # The field to validate against.
        key: str,  # The name of the vector to validate. Only used for logging.
        values_setter: Callable | None = None,  # A callable that sets the values.
        source: SQLRecord | None = None,  # The ontology source to validate against.
        feature: Feature | None = None,
        cat_manager: DataFrameCatManager | None = None,
        filter_str: str = "",
        type_uid: str | None = None,
        maximal_set: bool = True,  # whether unvalidated categoricals cause validation failure.
        schema: Schema = None,
        using: str | None = None,  # target instance for cross-instance curation
    ) -> None:
        self._values_getter = values_getter
        self._values_setter = values_setter
        self._field = field
        self._key = key
        self._source = source
        self._validated: None | list[str] = None
        self._non_validated: None | list[str] = None
        self._synonyms: None | dict[str, str] = None
        self._type_uid = type_uid
        self._subtype_query_set = None
        self._cat_manager = cat_manager
        self.feature = feature
        self.records = None
        self._maximal_set = maximal_set
        self._type_record = None
        self._using = using
        self._registry = self._field.field.model
        self._field_name = self._field.field.name
        self._filter_kwargs = {}
        self._schema = schema
        if filter_str and filter_str != "unsaved":
            self._filter_kwargs.update(
                resolve_relation_filters(
                    parse_filter_string(filter_str),
                    self._registry,
                    using=self._using,
                )  # type: ignore
            )
        if _is_biorecord(self._registry):
            if self._source is not None:
                self._filter_kwargs["source"] = self._source
            organism_record = get_organism_record_from_field(
                field=self._field,
                organism=self._filter_kwargs.get("organism"),
                values=self.values,
            )
            if organism_record is not None:
                self._filter_kwargs["organism"] = organism_record
        self._filter_kwargs = get_current_filter_kwargs(
            self._registry, self._filter_kwargs
        )

        # get the dtype associated record based on the type_uid
        if self._type_uid:
            self._type_record = get_record_type_from_uid(
                self._registry,
                self._type_uid,
                using=self._using,
            )

        if hasattr(self._registry, "_name_field"):
            label_ref_is_name = self._field_name == self._registry._name_field
        else:
            label_ref_is_name = self._field_name == "name"
        self.label_ref_is_name = label_ref_is_name

    @property
    def values(self):
        """Get the current values using the getter function."""
        if callable(self._values_getter):
            return self._values_getter()
        return self._values_getter

    @values.setter
    def values(self, new_values):
        """Set new values using the setter function if available."""
        if callable(self._values_setter):
            self._values_setter(new_values)
        else:
            # If values_getter is not callable, it's a direct reference we can update
            self._values_getter = new_values

    @property
    def is_validated(self) -> bool:
        """Whether the vector is validated."""
        # if nothing was validated, something likely is fundamentally wrong
        # should probably add a setting `at_least_one_validated`
        result = True
        if len(self.values) > 0 and len(self.values) == len(self._non_validated):
            logger.warning(f"no values were validated for {self._key}!")
        # len(self._non_validated) != 0
        #     if maximal_set is True, return False
        #     if maximal_set is False, return True
        # len(self._non_validated) == 0
        #     return True
        if len(self._non_validated) != 0:
            if self._maximal_set:
                result = False
        return result

    def _replace_synonyms(self) -> list[str]:
        """Replace synonyms in the vector with standardized values."""

        def process_value(value, syn_mapper):
            """Helper function to process values recursively."""
            if isinstance(value, list):
                # Handle list - recursively process each item
                return [process_value(item, syn_mapper) for item in value]
            else:
                # Handle single value
                return syn_mapper.get(value, value)

        syn_mapper = self._synonyms
        # replace the values in df
        std_values = self.values.map(
            lambda unstd_val: process_value(unstd_val, syn_mapper)
        )
        # remove the standardized values from self.non_validated
        non_validated = [i for i in self._non_validated if i not in syn_mapper]
        if len(non_validated) == 0:
            self._non_validated = []
        else:
            self._non_validated = non_validated  # type: ignore
        # logging
        n = len(syn_mapper)
        if n > 0:
            syn_mapper_print = _format_values(
                [f'"{k}" → "{v}"' for k, v in syn_mapper.items()], sep=""
            )
            s = "s" if n > 1 else ""
            logger.success(
                f'standardized {n} synonym{s} in "{self._key}": {colors.green(syn_mapper_print)}'
            )
        return std_values

    def __repr__(self) -> str:
        if self._non_validated is None:
            status = "unvalidated"
        else:
            status = (
                "validated"
                if len(self._non_validated) == 0
                else f"non-validated ({len(self._non_validated)})"
            )

        field_name = getattr(self._field, "name", str(self._field))
        values_count = len(self.values) if hasattr(self.values, "__len__") else "?"
        return f"CatVector(key='{self._key}', field='{field_name}', values={values_count}, {status})"

    def _add_validated(self) -> tuple[list, list]:
        """Save features or labels records in the default instance."""
        from lamindb.models.has_parents import keep_topmost_matches
        from lamindb.models.save import save as ln_save

        model_field = self._registry.__get_name_with_module__()

        values = [
            value
            for value in self.values
            if (isinstance(value, str) and value)
            or (
                isinstance(value, (int, float))
                and not isinstance(value, bool)
                and value == value
            )
            or (isinstance(value, list) and value)
            or (
                isinstance(value, np.ndarray) and value.size > 0 and value.dtype != bool
            )
        ]
        if not values:
            return [], []

        # if a value is a list, we need to flatten it
        str_values = _flatten_unique(values)

        # if values are SQLRecord, we don't need to validate them
        if all(isinstance(v, SQLRecord) for v in str_values):
            assert all(v._state.adding is False for v in str_values), (
                "All records must be saved."
            )
            self.records = str_values  # type: ignore
            validated_values = str_values  # type: ignore
            return validated_values, []

        sheet_export_result = _resolve_record_categorical_from_sheet_export(
            self, str_values
        )
        if sheet_export_result is not None:
            validated_values, records, remaining_values = sheet_export_result
            self.records = records
            return validated_values, remaining_values

        # get all field specs for union types
        if self.feature:
            results = parse_dtype(self.feature._dtype_str)
        else:
            results = [None]

        all_validated = []
        all_records: list[SQLRecord] = []
        remaining_values = str_values

        for result in results:
            if not remaining_values:
                break  # pragma: no cover

            if result is not None:
                field = result["field"]
                registry = field.field.model
                field_name = field.field.name
                filter_kwargs: dict[str, str | SQLRecord] = {}
                filter_str = result.get("filter_str", "")
                if filter_str:
                    parsed_filters = parse_filter_string(filter_str)
                    filter_kwargs.update(
                        resolve_relation_filters(
                            parsed_filters, registry, using=self._using
                        )
                    )
                if _is_biorecord(registry):
                    organism_record = get_organism_record_from_field(
                        field=field,
                        organism=None,
                        values=remaining_values,
                    )
                    if organism_record is not None:
                        filter_kwargs["organism"] = organism_record
                # Merge in self._filter_kwargs (contains cat_filters from Feature)
                if self._filter_kwargs:
                    filter_kwargs.update(self._filter_kwargs)
                filter_kwargs = get_current_filter_kwargs(registry, filter_kwargs)
            else:
                field = self._field
                registry = self._registry
                field_name = self._field_name
                filter_kwargs = self._filter_kwargs

            # inspect the default instance and save validated records from public
            if issubclass(registry, HasType):
                if self._type_record is None:
                    # When we have a Schema with typed members,
                    # scope the query to the types present in the schema's members (plus untyped features)
                    # to avoid ambiguous matches across different feature types.
                    qs = registry.connect(self._using).filter()
                    if self._schema and self._schema.n_members:
                        type_ids = {
                            m.type_id
                            for m in self._schema.members
                            if m.type_id is not None
                        }
                        if type_ids:
                            qs = registry.connect(self._using).filter(
                                Q(type_id__in=type_ids) | Q(type_id__isnull=True)
                            )
                    self._subtype_query_set = qs
                else:
                    query_sub_types = getattr(
                        self._type_record,
                        f"query_{get_registry_name(registry).lower()}s",
                    )
                    self._subtype_query_set = query_sub_types()
                subtype_query_set = (
                    self._subtype_query_set.filter(**filter_kwargs)
                    if filter_kwargs
                    else self._subtype_query_set
                )
                values_array = np.array(remaining_values)
                validated_mask = subtype_query_set.validate(
                    values_array, field=field, mute=True
                )
                validated_values, non_validated_values = (
                    list(set(values_array[validated_mask])),
                    list(set(values_array[~validated_mask])),
                )
                records = subtype_query_set.filter(
                    **{f"{field_name}__in": validated_values}
                ).to_list()
                # If the schema explicitly defines a Feature with this name, prefer that
                # specific Feature instance over any duplicates that may exist in the DB.
                # This prevents ambiguity errors for schema-defined column/features in
                # flexible schemas when duplicate root-level Features exist.
                if (
                    get_registry_name(registry) == "Feature"
                    and self._schema
                    and self._schema.n_members
                ):
                    schema_members = cast(
                        "list[Feature]",
                        self._schema.members.to_list(),  # type: ignore
                    )
                    schema_feature_by_name = {f.name: f.id for f in schema_members}
                    filtered_records: list[Any] = [
                        r
                        for r in cast("list[Feature]", records)
                        if r.name not in schema_feature_by_name
                        or r.id == schema_feature_by_name[r.name]
                    ]
                    records = cast(
                        "SQLRecordList[Any]",
                        SQLRecordList(filtered_records),
                    )
                try:
                    records = keep_topmost_matches(records)
                except ValidationError as error:
                    if self.feature is None:
                        raise
                    raise ValidationError(
                        f"{error}. For feature {self.feature.name!r}, pass the "
                        "intended record object instead of a string."
                    ) from error
            else:
                existing_and_public_records = _from_values(
                    remaining_values,
                    field=field,
                    mute=True,
                    using=self._using,
                    **filter_kwargs,  # type: ignore
                )
                existing_and_public_values = [
                    getattr(r, field_name) for r in existing_and_public_records
                ]
                # public records that are not already in the database
                public_records = [
                    r for r in existing_and_public_records if r._state.adding
                ]
                if len(public_records) > 0:
                    logger.info(f"saving validated records of '{self._key}'")
                    ln_save(public_records)
                    values_saved_public = [
                        getattr(r, field_name) for r in public_records
                    ]
                    # log the saved public labels
                    # the term "transferred" stresses that this is always in the context of transferring
                    # labels from a public ontology or a different instance to the present instance
                    if len(values_saved_public) > 0:
                        s = "s" if len(values_saved_public) > 1 else ""
                        logger.success(
                            f'added {len(values_saved_public)} record{s} {colors.green("from_public")} with {model_field} for "{self._key}": {_format_values(values_saved_public)}'
                        )
                        # non-validated records from the default instance
                non_validated_values = [
                    i for i in remaining_values if i not in existing_and_public_values
                ]
                validated_values = existing_and_public_values
                records = existing_and_public_records

            all_validated.extend(validated_values)
            all_records.extend(records)
            remaining_values = non_validated_values

        self.records = all_records
        # validated values, non-validated values
        return all_validated, remaining_values

    def _add_new(
        self,
        values: list[str],
        df: pd.DataFrame | None = None,  # remove when all users use schema
        dtype: str | None = None,
        **create_kwargs,
    ) -> None:
        """Add new labels to the registry."""
        from lamindb.models.save import save as ln_save

        non_validated_records: SQLRecordList[Any] = []  # type: ignore
        if df is not None and self._registry == Feature:
            nonval_columns = Feature.inspect(df.columns, mute=True).non_validated
            non_validated_records = Feature.from_dataframe(df.loc[:, nonval_columns])
        else:
            organism_record = self._filter_kwargs.get("organism", None)
            for value in values:
                init_kwargs = {self._field_name: value}
                if self._registry == Feature:
                    init_kwargs["dtype"] = "cat[ULabel]" if dtype is None else dtype
                if self._type_record is not None:
                    # if type_record is set, we need to set the type for new records
                    init_kwargs["type"] = self._type_record
                if organism_record is not None:
                    init_kwargs["organism"] = organism_record
                # here we create non-validated records skipping validation since we already ensured that they don't exist
                non_validated_records.append(
                    self._registry(
                        **init_kwargs, **create_kwargs, _skip_validation=True
                    )
                )
        if len(non_validated_records) > 0:
            ln_save(non_validated_records)
            model_field = colors.italic(self._registry.__get_name_with_module__())
            s = "s" if len(values) > 1 else ""
            logger.success(
                f'added {len(values)} record{s} with {model_field} for "{self._key}": {_format_values(values)}'
            )

    def _validate(
        self,
        values: list[str],
    ) -> tuple[list[str], dict]:
        """Validate ontology terms using LaminDB registries."""
        model_field = f"{self._registry.__name__}.{self._field_name}"

        # get all field specs for union types
        if self.feature:
            results = parse_dtype(self.feature._dtype_str)
        else:
            results = [{"field": self._field}]

        non_validated = values
        syn_mapper: dict[str, str] = {}

        for result in results:
            if not non_validated:
                break
            field = result["field"]
            registry = field.field.model
            filter_kwargs = self._filter_kwargs.copy()
            filter_str = result.get("filter_str", "")
            if filter_str:
                parsed_filters = parse_filter_string(filter_str)
                filter_kwargs.update(
                    resolve_relation_filters(
                        parsed_filters, registry, using=self._using
                    )
                )
            registry_or_queryset = registry
            if self._subtype_query_set is not None and registry == self._registry:
                registry_or_queryset = self._subtype_query_set
            # first inspect against the registry
            if registry_or_queryset is registry:
                queryset = registry.connect(self._using).filter(**filter_kwargs)
            else:
                queryset = registry_or_queryset.filter(**filter_kwargs)
            inspect_result = queryset.inspect(
                non_validated,
                field=field,
                mute=True,
                from_source=False,
            )
            # here non_validated includes synonyms and new values
            non_validated = inspect_result.non_validated
            syn_mapper.update(inspect_result.synonyms_mapper)

        # logging messages
        if self._cat_manager is not None:
            slot = self._cat_manager._slot
        else:
            slot = None
        in_slot = f" in slot '{slot}'" if slot is not None else ""
        slot_prefix = f".slots['{slot}']" if slot is not None else ""
        cat_prefix = f"curator{slot_prefix}.cat"
        n_non_validated = len(non_validated)
        if n_non_validated == 0:
            logger.debug(
                f'"{self._key}" is validated against {colors.italic(model_field)}'
            )
            return [], {}
        else:
            s = "" if n_non_validated == 1 else "s"
            print_values = _format_values(non_validated)
            key_label = (
                "columns" if self._key == "columns" else f"feature '{self._key}'"
            )
            warning_message = f"{colors.red(f'{n_non_validated} term{s}')} not validated in {key_label}{in_slot}: {colors.red(print_values)}\n"
            # log synonyms if any
            if syn_mapper:
                s = "" if len(syn_mapper) == 1 else "s"
                syn_mapper_print = _format_values(
                    [f'"{k}" → "{v}"' for k, v in syn_mapper.items()], sep=""
                )
                hint_msg = f'{cat_prefix}.standardize("{self._key}")'
                warning_message += f"    {colors.yellow(f'{len(syn_mapper)} synonym{s}')} found: {colors.yellow(syn_mapper_print)}\n    → curate synonyms via: {colors.cyan(hint_msg)}"
            if n_non_validated > len(syn_mapper):
                if syn_mapper:
                    warning_message += "\n    for remaining terms:\n"
                check_organism = ""
                if _is_biorecord(self._registry) and self._registry.require_organism(
                    field=self._field
                ):
                    organism = self._filter_kwargs.get("organism", None)
                    check_organism = f"fix organism '{organism}', "
                registry_str = self._registry.__get_name_with_module__()
                create_hint = build_create_records_hint(
                    {registry_str: (self._field_name, non_validated)},
                    title=None,
                )
                warning_message += (
                    f"    → {check_organism}fix typos, remove non-existent values, "
                    "or create objects via:\n\n"
                    f"{colors.cyan(create_hint)}"
                )
                if self._subtype_query_set is not None and self._type_record:
                    warning_message += f"\n    → a valid label for subtype '{self._type_record.name}' has to be one of {self._subtype_query_set.to_list('name')}"
            logger.debug(f'mapping "{self._key}" on {colors.italic(model_field)}')
            logger.debug(warning_message)
            if self._cat_manager is not None:
                self._cat_manager._validate_category_error_messages = strip_ansi_codes(
                    warning_message
                )
            return non_validated, syn_mapper

    def validate(self) -> None:
        """Validate the vector."""
        # add source-validated values to the registry
        self._validated, self._non_validated = self._add_validated()
        self._non_validated, self._synonyms = self._validate(values=self._non_validated)

    def standardize(self) -> None:
        """Standardize the vector."""
        if not hasattr(self._registry, "standardize"):
            return self.values
        if self._synonyms is None:
            self.validate()
        # get standardized values
        std_values = self._replace_synonyms()
        self.values = std_values
        # update non_validated values
        self._non_validated = [
            i for i in self._non_validated if i not in self._synonyms.keys()
        ]
        # remove synonyms since they are now standardized
        self._synonyms = {}

    def add_new(self, **create_kwargs) -> None:
        """Add new values to the registry."""
        if self._non_validated is None:
            self.validate()
        if len(self._synonyms) > 0:
            # raise error because .standardize modifies the input dataset
            raise ValidationError(
                "Please run `.standardize()` before adding new values."
            )
        self._add_new(
            values=self._non_validated,
            **create_kwargs,
        )
        # remove the non_validated values since they are now registered
        self._non_validated = []


class DataFrameCatManager:
    """Manage categoricals by updating registries.

    This class is accessible from within a `DataFrameCurator` via the `.cat` attribute.

    If you find non-validated values, you have two options:

    - new values found in the data can be registered via `DataFrameCurator.cat.add_new_from()` :meth:`~lamindb.curators.core.DataFrameCatManager.add_new_from`
    - non-validated values can be accessed via `DataFrameCurator.cat.add_new_from()` :meth:`~lamindb.curators.core.DataFrameCatManager.non_validated` and addressed manually
    """

    def __init__(
        self,
        df: pd.DataFrame | PolarsDataFrame | PolarsLazyFrame | Artifact,
        columns_field: FieldAttr = Feature.name,
        categoricals: list[Feature] | None = None,
        sources: dict[str, SQLRecord] | None = None,
        index: Feature | None = None,
        slot: str | None = None,
        maximal_set: bool = False,
        schema: Schema | None = None,
        using: str | None = None,
        validate_columns: bool = True,
        dataset_setter: Callable | None = None,
        member_key: str = "name",
    ) -> None:
        self._non_validated = None
        self._index = index
        self._schema = schema
        self._using = using
        self._artifact: Artifact = None  # pass the dataset as an artifact
        self._dataset: Any = df  # pass the dataset as an AnyPathStr or data object
        if isinstance(self._dataset, Artifact):
            self._artifact = self._dataset
            self._dataset = self._dataset.load(is_run_input=False)
        self._is_validated: bool = False
        self._categoricals = categoricals or []
        self._non_validated = None
        self._sources = sources or {}
        self._columns_field = columns_field
        self._validate_category_error_messages: str = ""
        self._cat_vectors: dict[str, CatVector] = {}
        self._slot = slot
        self._maximal_set = maximal_set
        self._validate_columns = validate_columns
        self._member_key = member_key
        self._is_polars = is_polars_dataframe(self._dataset)
        self._dataset_setter = dataset_setter
        self._unique_values: dict[str, pd.Series] | None = None
        # Feature-type schemas store itype as Feature[<uid>]. Column names must
        # resolve inside that type, otherwise a same-named feature under another
        # type is an ambiguous match.
        type_uid = None
        if (
            schema is not None
            and isinstance(schema.itype, str)
            and schema.itype.startswith("Feature[")
            and schema.itype.endswith("]")
        ):
            type_uid = schema.itype[len("Feature[") : -1]
        self._cat_vectors["columns"] = CatVector(
            values_getter=self._get_columns,
            values_setter=self._set_columns,
            field=columns_field,
            key="columns"
            if isinstance(self._dataset, pd.DataFrame) or self._is_polars
            else "keys",
            source=self._sources.get("columns"),
            cat_manager=self,
            maximal_set=self._maximal_set,
            filter_str=""
            if schema.flexible
            else "unsaved"
            if schema.id is None
            else f"schemas__id={schema.id}",
            type_uid=type_uid,
            schema=schema,
            using=using,
        )
        self._add_categorical_vectors()
        if index is not None and index._dtype_str.startswith("cat"):
            result = parse_dtype(index._dtype_str)[0]
            key = "index"
            self._cat_vectors[key] = CatVector(
                values_getter=lambda: self._dataset.index,
                values_setter=lambda new_values: setattr(
                    self._dataset, "index", new_values
                ),
                field=result["field"],
                key=key,
                feature=index,
                cat_manager=self,
                filter_str=result["filter_str"],
                type_uid=result.get("type_uid"),
                using=using,
            )

    def _add_categorical_vectors(self) -> None:
        columns = (
            self._dataset.collect_schema().names()
            if self._is_polars
            else self._dataset.columns
        )
        for feature in self._categoricals:
            result = parse_dtype(feature._dtype_str)[0]
            key = getattr(feature, self._member_key)
            # only create CatVector if the key exists in the DataFrame
            if key in columns and key not in self._cat_vectors:
                self._cat_vectors[key] = CatVector(
                    values_getter=lambda k=key: self._get_column(k),
                    values_setter=lambda new_values, k=key: self._set_column(
                        k, new_values
                    ),
                    field=result["field"],
                    key=key,
                    source=self._sources.get(key),
                    feature=feature,
                    cat_manager=self,
                    filter_str=result["filter_str"],
                    type_uid=result.get("type_uid"),
                    using=self._using,
                )

    def _update_dataset(self, dataset) -> None:
        self._dataset = dataset
        self._unique_values = None
        if self._dataset_setter is not None:
            self._dataset_setter(dataset)

    def _get_columns(self):
        if self._is_polars:
            return self._get_polars_columns()
        columns = self._dataset.keys()
        if self._maximal_set:
            return [
                col for col in columns if not re.match(LAMINDB_COLUMN_PREFIX_REGEX, col)
            ]
        return columns

    def _get_polars_columns(self) -> pd.Index:
        return pd.Index(
            [
                name
                for name in self._dataset.collect_schema().names()
                if not self._maximal_set
                or not re.match(LAMINDB_COLUMN_PREFIX_REGEX, name)
            ]
        )

    def _set_columns(self, values) -> None:
        if self._is_polars:
            renamed = self._dataset.rename(
                dict(zip(self._get_polars_columns(), values))
            )
            self._update_dataset(renamed)
        elif isinstance(self._dataset, pd.DataFrame):
            self._dataset.columns = pd.Index(values)

    def _get_column(self, key):
        if self._is_polars:
            return self._get_unique_values()[key]
        return self._dataset[key]

    def _get_unique_values(self) -> dict[str, pd.Series]:
        """Distinct values of all registry columns, computed in one batched query.

        Registry lookups only need distinct values, so memory is bound by the
        cardinality of the columns instead of the number of rows. All columns are
        resolved in a single pass over the (lazy) data and cached until the dataset changes.
        """
        import polars as pl

        if self._unique_values is None:
            keys = self._cat_vectors_keys()
            if not keys:
                return {}
            frame, aliases = _polars_with_literal_aliases(self._dataset, keys)
            schema = frame.collect_schema()
            expressions = []
            for key in keys:
                name = aliases.get(key, key)
                expressions.append(
                    self._unique_values_expression(pl.col(name), schema[name]).alias(
                        key
                    )
                )
            query = frame.select(expressions)
            if isinstance(query, pl.LazyFrame):
                query = _polars_collect_streaming(query)
            self._unique_values = {
                key: pd.Series(query[key][0].to_list(), name=key) for key in keys
            }
        return self._unique_values

    @staticmethod
    def _unique_values_expression(column: Any, dtype: Any) -> Any:
        import polars as pl

        if isinstance(dtype, pl.List):
            column = pl.struct(column.alias("value")).unique().struct.field("value")
        else:
            column = column.unique()
        return column.implode()

    def _cat_vectors_keys(self) -> list[str]:
        columns = set(self._dataset.collect_schema().names())
        return [
            getattr(feature, self._member_key)
            for feature in self._categoricals
            if getattr(feature, self._member_key) in columns
        ]

    def _set_column(self, key, values) -> None:
        if self._is_polars:
            import polars as pl

            def enum_including(enum_dtype, synonyms):
                # Enum categories are fixed, so a canonical label has to be
                # added before the replaced values can be cast back.
                categories = list(enum_dtype.categories)
                known = set(categories)
                for value in dict.fromkeys(synonyms.values()):
                    if value not in known:
                        categories.append(value)
                        known.add(value)
                if len(categories) == len(enum_dtype.categories):
                    return enum_dtype
                return pl.Enum(categories)

            frame, aliases = _polars_with_literal_aliases(self._dataset, [key])
            name = aliases.get(key, key)
            dtype = frame.collect_schema()[name]
            synonyms = self._cat_vectors[key]._synonyms or {}
            expression = pl.col(name)
            if isinstance(dtype, pl.List):
                if isinstance(dtype.inner, pl.Enum):
                    dtype = pl.List(enum_including(dtype.inner, synonyms))
                    expression = expression.list.eval(
                        pl.element().cast(pl.String).replace(synonyms)
                    )
                else:
                    expression = expression.list.eval(pl.element().replace(synonyms))
            elif isinstance(dtype, pl.Enum):
                dtype = enum_including(dtype, synonyms)
                # replace() casts new labels to the original enum and fails
                # when the canonical value is not already a category.
                expression = expression.cast(pl.String).replace(synonyms)
            else:
                expression = expression.replace(synonyms)
            frame = frame.with_columns(expression.cast(dtype).alias(name))
            if aliases:
                frame = frame.rename({alias: key for key, alias in aliases.items()})
            self._update_dataset(frame)
        else:
            self._dataset[key] = values

    @property
    def non_validated(self) -> dict[str, list[str]]:
        """Return the non-validated features and labels."""
        if self._non_validated is None:
            raise ValidationError("Please run validate() first!")
        return {
            key: cat_vector._non_validated
            for key, cat_vector in self._cat_vectors.items()
            if cat_vector._non_validated and key != "columns"
        }

    @property
    def categoricals(self) -> list[Feature]:
        """The categorical features."""
        return self._categoricals

    def __repr__(self) -> str:
        cls_name = colors.green(self.__class__.__name__)

        status_str = (
            f"{colors.green('validated')}"
            if self._is_validated
            else f"{colors.yellow('unvalidated')}"
        )

        info_parts = []

        cat_count = len(self._categoricals)
        if cat_count > 0:
            info_parts.append(f"categorical_features={cat_count}")

        if self._slot:
            info_parts.append(f"slot: {colors.italic(self._slot)}")

        info_str = ", ".join(info_parts)
        if info_str:
            return f"{cls_name}({info_str}, {status_str})"
        else:
            return f"{cls_name}({status_str})"

    def lookup(self, public: bool = False) -> CatLookup:
        """Lookup categories.

        Args:
            public: If "public", the lookup is performed on the public reference.
        """
        return CatLookup(
            categoricals=self._categoricals,
            slots={"columns": self._columns_field},
            public=public,
            sources=self._sources,
        )

    def validate(self) -> bool:
        """Validate variables and categorical observations."""
        if self._is_polars:
            self._add_categorical_vectors()
        self._validate_category_error_messages = ""  # reset the error messages
        validated = True
        for key, cat_vector in self._cat_vectors.items():
            if key == "columns" and not self._validate_columns:
                continue
            logger.info(f"validating vector {key}")
            cat_vector.validate()
            validated &= cat_vector.is_validated
        self._is_validated = validated
        self._non_validated = {}  # type: ignore

        if self._index is not None and "columns" in self._cat_vectors:
            # cat_vector.validate() populates validated labels
            # the index should become part of the feature set corresponding to the dataframe
            if self._cat_vectors["columns"].records is not None:
                self._cat_vectors["columns"].records.insert(0, self._index)  # type: ignore
            else:
                self._cat_vectors["columns"].records = [self._index]  # type: ignore

        return self._is_validated

    def standardize(self, key: str) -> None:
        """Replace synonyms with standardized values.

        Modifies the input dataset inplace.

        Args:
            key: The key referencing the column in the DataFrame to standardize.
        """
        if self._artifact is not None:
            raise RuntimeError(
                "Cannot mutate the dataset when an artifact is passed! Please load the dataset into memory using `dataset.load()` and pass it to a curator."
            )

        if key == "all":
            logger.warning(
                "'all' is deprecated, please pass a single key from `.non_validated.keys()` instead!"
            )
            for k in self.non_validated.keys():
                self._cat_vectors[k].standardize()
        else:
            self._cat_vectors[key].standardize()

    def add_new_from(self, key: str, **kwargs):
        """Add validated & new categories.

        Args:
            key: The key referencing the slot in the DataFrame from which to draw terms.
            **kwargs: Additional keyword arguments to pass to create new records
        """
        if len(kwargs) > 0 and key == "all":
            raise ValueError("Cannot pass additional arguments to 'all' key!")
        if key == "all":
            logger.warning(
                "'all' is deprecated, please pass a single key from `.non_validated.keys()` instead!"
            )
            for k in self.non_validated.keys():
                self._cat_vectors[k].add_new(**kwargs)
        else:
            self._cat_vectors[key].add_new(**kwargs)


def get_current_filter_kwargs(
    registry: type[SQLRecord], kwargs: dict[str, str | SQLRecord]
) -> dict:
    """Make sure the source and organism are saved in the same database as the registry."""
    db = registry.filter().db
    filter_kwargs = kwargs.copy()

    for key, value in kwargs.items():
        if isinstance(value, SQLRecord) and value._state.db != "default":
            if db is None or db == "default":
                value_default = copy.copy(value)
                value_default.save()
                filter_kwargs[key] = value_default

    return filter_kwargs


def annotate_artifact(
    artifact: Artifact,
    *,
    curator: SlotsCurator | None = None,
    cat_vectors: dict[str, CatVector] | None = None,
) -> Artifact:
    from .. import settings
    from ..models.artifact import add_labels
    from ..models.schema import ArtifactSchema

    if cat_vectors is None:
        cat_vectors = {}

    # annotate with labels
    for key, cat_vector in cat_vectors.items():
        if (
            cat_vector._registry == Feature
            or key == "columns"
            or key == "var_index"
            or cat_vector.records is None
        ):
            continue
        if len(cat_vector.records) > settings.annotation.n_max_records:
            logger.important(
                f"not annotating with {len(cat_vector.records)} labels for feature {key} as it exceeds {settings.annotation.n_max_records} (ln.settings.annotation.n_max_records)"
            )
            continue
        add_labels(
            artifact,
            records=cat_vector.records,
            feature=cat_vector.feature,
            from_curator=True,
        )

    # annotate with inferred schemas aka feature sets
    if (
        artifact.otype == "DataFrame" and getattr(curator, "_schema", None) is None
    ):  # Prevent overwriting user-defined schemas that contain slots
        features = cat_vectors["columns"].records
        if features is not None:
            index_feature = artifact.schema.index
            index_feature_id = None if index_feature is None else index_feature.id
            feature_set = Schema(
                features=[
                    f
                    for f in features
                    if index_feature_id is None or f.id != index_feature_id
                ],
                itype=artifact.schema.itype,
                index=index_feature,
                minimal_set=artifact.schema.minimal_set,
                maximal_set=artifact.schema.maximal_set,
                coerce=artifact.schema.coerce,
                # Members come from an unordered query, so this schema cannot
                # require column order.
                ordered_set=False,
            )
            if (
                feature_set._state.adding
                and len(features) > settings.annotation.n_max_records
            ):
                logger.important(
                    f"not annotating with {len(features)} features as it exceeds {settings.annotation.n_max_records} (ln.settings.annotation.n_max_records)"
                )
                itype = (
                    Feature.name
                    if artifact.schema.itype == "Composite"  # backward compat
                    else parse_cat_dtype(artifact.schema.itype, is_itype=True)["field"]
                )
                feature_set = Schema(itype=itype, n_members=len(features))

            ArtifactSchema.objects.update_or_create(
                artifact=artifact,
                slot="columns",
                defaults={
                    "schema": feature_set.save()
                    if feature_set._state.adding
                    else feature_set
                },
            )

    else:
        for slot, slot_curator in curator._slots.items():
            # var_index is backward compat (2025-05-01)
            name = (
                "var_index"
                if (slot == "var" and "var_index" in slot_curator.cat._cat_vectors)
                else "columns"
            )
            features = slot_curator.cat._cat_vectors[name].records
            if features is None:
                logger.warning(f"no features found for slot {slot}")
                continue
            validating_schema = slot_curator._schema
            index_feature = validating_schema.index
            index_feature_id = None if index_feature is None else index_feature.id
            feature_set = Schema(
                features=[
                    f
                    for f in features
                    if index_feature_id is None or f.id != index_feature_id
                ],
                itype=validating_schema.itype,
                index=index_feature,
                minimal_set=validating_schema.minimal_set,
                maximal_set=validating_schema.maximal_set,
                coerce=validating_schema.coerce,
                # Members come from an unordered query, so this schema cannot
                # require column order.
                ordered_set=False,
            )
            if (
                feature_set._state.adding
                and len(features) > settings.annotation.n_max_records
            ):
                logger.important(
                    f"not annotating with {len(features)} features for slot {slot} as it exceeds {settings.annotation.n_max_records} (ln.settings.annotation.n_max_records)"
                )
                itype = (
                    Feature.name
                    if artifact.schema.slots[slot].itype
                    == "Composite"  # backward compat
                    else parse_cat_dtype(
                        artifact.schema.slots[slot].itype, is_itype=True
                    )["field"]
                )
                feature_set = Schema(itype=itype, n_members=len(features))
            ArtifactSchema.objects.update_or_create(
                artifact=artifact,
                slot=slot,
                defaults={
                    "schema": feature_set.save()
                    if feature_set._state.adding
                    else feature_set
                },
            )

    slug = ln_setup.settings.instance.slug
    if ln_setup.settings.instance.is_remote:  # pdagma: no cover
        ui_url = ln_setup.settings.instance.ui_url
        logger.important(f"go to {ui_url}/{slug}/artifact/{artifact.uid}")
    return artifact


def _flatten_unique(series: pd.Series[list[Any] | Any]) -> list[Any]:
    """Flatten a Pandas series containing lists or single items into a unique list of elements.

    The order of elements in the result list preserves the order they first appear in the input series.
    """
    # Use dict.fromkeys to preserve order while ensuring uniqueness
    result: dict = {}

    for item in series:
        if isinstance(item, list | np.ndarray):
            # Add each element to the dict (only first occurrence is kept)
            for element in item:
                result[element] = None
        else:
            result[item] = None

    # Return the keys as a list, preserving order
    return list(result.keys())
