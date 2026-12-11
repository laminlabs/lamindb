"""Data types.

Most data types in LaminDB are string-serializable representations of standard Python types, commonly used for validating data in libraries such as pydantic.
Categorical data types are absent from built-in Python types and are needed to anchor the validation of a categorical variable in a LaminDB registry.

Simple
------

In the table below, the first column shows the object that
can be passed to the `dtype` argument of `Feature()` or `Schema()` and the second the string serialization
that's used in the database.

.. list-table::
    :header-rows: 1

    * - dtype
      - string serialization
      - pandas
    * - `int`
      - `"int"`
      - `int64 | int32 | int16 | int8 | uint | ...`
    * - `float`
      - `"float"`
      - `float64 | float32 | float16 | float8 | ...`
    * - `str`
      - `"str"`
      - `object`
    * - `bool`
      - `"bool"`
      - `boolean | bool`
    * - `datetime`
      - `"datetime"`
      - `datetime64[s] | datetime64[ms] | datetime64[us] | datetime64[ns]`
    * - `"datetime[UTC]"`
      - `"datetime[UTC]"`
      - `datetime64[ms, UTC] | datetime64[us, UTC] | datetime64[ns, UTC]`
    * - `"datetime64[ns]"`, `"datetime64[us]"`, `"datetime64[ms]"`
      - the same string
      - that exact naive dtype
    * - `"datetime64[ns, UTC]"`, `"datetime64[us, UTC]"`, `"datetime64[ms, UTC]"`
      - the same string
      - that exact UTC dtype
    * - `date`
      - `"date"`
      - `object` (pandera requires an ISO-format string, convert with `df["date"] = df["date"].dt.date`)
    * - `dict`
      - `"dict"`
      - `object`
    * - `"num"`
      - `"num"`
      - `int | float` ("num" is a convenience type for `int | float`)
    * - `"path"`
      - `"path"`
      - `str` (pandas does not have a dedicated path type, validated as `str`)
    * - `"url"`
      - `"url"`
      - `str` (pandas does not have a dedicated url type, validated as `str`)

Categorical/ relational
-----------------------

For any categorical, you can restrict permissible
values to the values defined in a registry. This establishes a relationship.

.. list-table::
    :header-rows: 1

    * - dtype
      - string serialization
    * - `ln.ULabel`
      - `"cat[ULabel]"`
    * - `bt.CellType`
      - `"cat[bionty.CellType]"`
    * - `bt.Disease`
      - `"cat[bionty.Disease]"`
    * - `ln.Artifact`
      - `"cat[Artifact]"`

You can restrict permissible values to instances of `ULabel` or `Record` types, i.e., to dynamic registries.

.. list-table::
    :header-rows: 1

    * - dtype
      - string serialization
    * - `ulabel_type` (a `ULabel` with `is_type=True`)
      - `"cat[ULabel[<uid_of_ulabel_type>]]"`
    * - `record_type` (a `Record` with `is_type=True`)
      - `"cat[Record[<uid_of_record_type>]]"`

You can restrict permissible values by filtering the categorical on fields of its registry.

.. list-table::
    :header-rows: 1

    * - dtype
      - cat_filters
      - string serialization
    * - `bt.Disease`
      - `{"source": source}`
      - `"cat[bionty.Disease[source__uid='<uid_of_source>']]"`
    * - `ln.Artifact`
      - `{"schema": schema}`
      - `"cat[Artifact[schema__uid='<uid_of_schema>']]"`

Lists
-----

.. list-table::
    :header-rows: 1

    * - dtype
      - string serialization
    * - `list[bt.CellType]`
      - `"list[cat[bionty.CellType]]"`
    * - `list[float]`
      - `"list[float]"`

Unions
------

Unions are currently only supported for static registries.

.. list-table::
    :header-rows: 1

    * - dtype
      - string serialization
    * - `[bt.Tissue.ontology_id, bt.CellType.ontology_id]`
      - `"cat[bionty.Tissue.ontology_id|bionty.CellType.ontology_id]"`

Usage
-----

In features, you can pass dtypes to the `dtype` argument. See :class:`~lamindb.Feature` for more details.

In function signatures, you can use dtypes to type annotate and validate arguments.
See :doc:`docs:track` or :func:`~lamindb.flow` for examples.

"""

import ast
from collections.abc import Iterable, Sequence
from datetime import datetime
from typing import Any, Callable

# Aware UTC datetime at any resolution. Postgres timestamptz and Python
# datetimes are microseconds; pandas may store the same instant as nanoseconds.
UTC_DATETIME_DTYPE = "datetime[UTC]"
# Units pandas and Polars can both store and check. Seconds are a pandas dtype,
# but Polars has no second unit.
DATETIME64_UNITS = ("ms", "us", "ns")


def parse_dict_value(value: Any) -> dict:
    """Parse a dictionary or a Python dictionary literal string."""
    if isinstance(value, str):
        try:
            value = ast.literal_eval(value)
        except (ValueError, SyntaxError) as error:
            raise ValueError(
                "Value must be a dict or a string representing a dict"
            ) from error
    if not isinstance(value, dict):
        raise ValueError("Value must be a dict or a string representing a dict")
    return value


def tz_is_utc(tz) -> bool:
    """True when a tzinfo is UTC, rather than a zone that is sometimes offset 0."""
    if tz is None:
        return False
    key = getattr(tz, "key", None) or getattr(tz, "zone", None)
    return key in {"UTC", "Etc/UTC"} or str(tz) in {"UTC", "tzutc()"}


def parse_exact_datetime_dtype(dtype: str | None) -> tuple[str, bool] | None:
    """Return `(unit, utc)` when `dtype` names one resolution.

    `datetime64[ns, UTC]` is nanosecond UTC. `datetime64[us]` is naive
    microseconds. `datetime[UTC]` and `datetime` are not exact and return None.
    """
    unit: str | None = None
    utc = False
    if dtype and dtype.startswith("datetime64[") and dtype.endswith("]"):
        inner = dtype[len("datetime64[") : -1]
        if inner in DATETIME64_UNITS:
            unit = inner
        else:
            parsed_unit, separator, zone = inner.partition(", ")
            if separator and zone == "UTC" and parsed_unit in DATETIME64_UNITS:
                unit = parsed_unit
                utc = True
    if unit is None:
        return None
    return unit, utc


def is_exact_datetime_dtype(dtype: str | None) -> bool:
    """True when the dtype string pins a datetime resolution."""
    return parse_exact_datetime_dtype(dtype) is not None


def is_utc_datetime_dtype(dtype: str | None) -> bool:
    """True for `datetime[UTC]`: aware UTC, any resolution."""
    return dtype == UTC_DATETIME_DTYPE


def is_datetime_dtype(dtype: str | None) -> bool:
    """True for any Lamin datetime dtype, exact or resolution-free."""
    return (
        dtype == "datetime"
        or is_utc_datetime_dtype(dtype)
        or is_exact_datetime_dtype(dtype)
    )


def is_dict_value(value: Any) -> bool:
    """Check whether a value can be parsed as a dictionary."""
    try:
        parse_dict_value(value)
    except ValueError:
        return False
    return True


def is_list_of_type(value: Any, expected_type: Any) -> bool:
    """Helper function to check if a value is either of expected_type or a list of that type, or a mix of both in a nested structure."""
    if isinstance(value, Iterable) and not isinstance(value, (str, bytes)):
        import numpy as np
        import pandas as pd

        # handle nested lists recursively
        return all(
            isinstance(
                item.item() if isinstance(item, np.generic) else item, expected_type
            )
            or (pd.api.types.is_scalar(item) and bool(pd.isna(item)))
            for item in value
        )
    return False


def check_pandera_str(series) -> bool:
    """Validate a series/index as lamin `str`, matching pandas 2 pandera results.

    Pandera maps `Column("str")` differently by pandas version:

    - pandas 2: `NpString` — default strings are `object`
    - pandas 3: `STRING` / `string[pyarrow]` — default strings are `str`

    Target results (pandas 2 `Column("str")`):

    - `object` all-str → accept
    - `object` mixed → reject (elementwise)
    - `object` empty → accept
    - `string` / `string[pyarrow]` → accept
    - string `category` → accept
    - `int64` / other → reject

    On pandas 3, bare `Engine.dtype("str").check` already matches all-str /
    mixed `object` and string dtypes, but rejects empty `object` and
    `category`. Those two cases are handled explicitly below.
    """
    import pandas as pd
    from pandera.engines import pandas_engine

    # any empty series: pandas 2 NpString accepts vacuously (incl. empty int64);
    # pandas 3 STRING rejects empty object/int. also covers empty export RangeIndex
    if len(series) == 0:
        return True
    # string category: accept on pandas 2 (elementwise), reject on pandas 3 STRING.
    # AnnData often stores str obs as categorical
    if isinstance(series.dtype, pd.CategoricalDtype):
        return all(isinstance(x, str) for x in series.dtype.categories)

    arrow_dtype = getattr(series.dtype, "pyarrow_dtype", None)
    if arrow_dtype is not None:
        import pyarrow as pa

        if pa.types.is_string(arrow_dtype) or pa.types.is_large_string(arrow_dtype):
            return True

    # pandas 2 and 3 agree here: string dtypes accept; object is checked
    # elementwise (all-str accept, mixed reject)
    result = pandas_engine.Engine.dtype("str").check(series.dtype, series)
    # object dtype → iterable of bools; string dtypes → scalar bool
    if isinstance(result, bool):
        return result
    return bool(all(result))


def check_dtype(expected_type: Any, nullable: bool) -> Callable:
    """Creates a check function for Pandera that validates a column's dtype.

    Used for `bool`, `num`, `str`, `path`, `url`, and `list[...]`
    columns. `int` and `float` go through `AnyInt` / `AnyFloat` in the
    curator and never reach this check.

    Args:
        expected_type: String identifier for the expected type
            (`bool`, `num`, `str`, `path`, `url`, or `list[...]`).
        nullable: Whether an all-null series is valid.

    Returns:
        A function that checks if a series has the expected dtype or contains mixed types.
    """
    import pandas as pd

    def check_function(series):
        # empty series are considered valid if feature is nullable
        # the issue is that nullable in Pandera controls whether None/NaN values are allowed in the column, not whether the column can be empty (0 rows).
        # so "col": [1, 2, None, 4] is correctly handled by pandera nullable=True, but an empty column "col": [] is not.
        if nullable and series.isnull().all():
            return True
        # first check if the series is entirely of the expected dtype (fast path)
        if expected_type == "num" and pd.api.types.is_numeric_dtype(series.dtype):
            return True
        elif expected_type == "str":
            return check_pandera_str(series)
        elif expected_type == "path" and pd.api.types.is_string_dtype(series.dtype):
            return True
        elif expected_type == "url" and pd.api.types.is_string_dtype(series.dtype):
            return True
        elif expected_type == "bool" and pd.api.types.is_bool_dtype(series.dtype):
            return True

        # if we're here, it might be a mixed column with object dtype
        # need to check each value individually
        arrow_dtype = getattr(series.dtype, "pyarrow_dtype", None)
        arrow_list = False
        if arrow_dtype is not None and expected_type.startswith("list"):
            import pyarrow as pa

            arrow_list = (
                pa.types.is_list(arrow_dtype)
                or pa.types.is_large_list(arrow_dtype)
                or pa.types.is_fixed_size_list(arrow_dtype)
            )
        if expected_type.startswith("list") and (
            series.dtype == "object" or arrow_list
        ):
            series = series.astype(object).dropna()
            expected_type_member = expected_type.replace("list[", "").removesuffix("]")
            if expected_type_member == "int":
                return series.apply(lambda x: is_list_of_type(x, int)).all()
            elif expected_type_member == "float":
                return series.apply(lambda x: is_list_of_type(x, float)).all()
            elif expected_type_member == "bool":
                return series.apply(lambda x: is_list_of_type(x, bool)).all()
            elif expected_type_member == "num":
                # for numeric, accept either int or float
                return series.apply(lambda x: is_list_of_type(x, (int, float))).all()
            elif (
                expected_type_member == "str"
                or expected_type_member == "path"
                or expected_type_member == "url"
                or expected_type_member.startswith("cat[")
            ):
                return series.apply(lambda x: is_list_of_type(x, str)).all()
            elif expected_type_member == "list":
                return series.apply(
                    lambda x: isinstance(x, Sequence)
                    and not isinstance(x, (str, bytes))
                ).all()

        # if we get here, the validation failed
        return False

    return check_function


def is_valid_datetime_str(date_string: str) -> bool | str:
    try:
        dt = datetime.fromisoformat(date_string)
        return dt.isoformat()
    except ValueError:
        return False


def is_iterable_of_sqlrecord(value: Any):
    from lamindb.models.sqlrecord import BaseSQLRecord

    if isinstance(value, (str, bytes)) or not isinstance(value, Iterable):
        return False
    records = iter(value)
    return isinstance(next(records, None), BaseSQLRecord) and all(
        isinstance(item, BaseSQLRecord) for item in records
    )
