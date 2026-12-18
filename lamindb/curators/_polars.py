"""Native Pandera validation for the optional Polars backend."""

import re
from contextvars import ContextVar

import polars as pl
from pandera import polars as pandera
from pandera.constants import CHECK_OUTPUT_KEY
from pandera.engines import polars_engine
from pandera.errors import ParserError

from lamindb.base.dtypes import is_utc_datetime_dtype, parse_exact_datetime_dtype
from lamindb.models.feature import _matches_regex, _regex_error

# While set, data-dependent dtype checks append `(kind, column, boolean aggregate)`
# here instead of collecting, so that a LazyFrame is validated in one query.
_deferred_checks: ContextVar[list | None] = ContextVar("_deferred_checks", default=None)


def _all_missing(data) -> bool:
    missing = pl.col(data.key).is_null().all()
    deferred = _deferred_checks.get()
    if deferred is not None:
        deferred.append(("dtype", data.key, missing))
        return True
    return data.lazyframe.select(missing).collect().item()


class _NumericCoercion:
    def try_coerce(self, data_container):
        coerced = self.coerce(data_container)
        try:
            # Evaluate the cast, not the entire LazyFrame.
            coerced.select(pl.col(data_container.key).is_null().sum()).collect()
        except (pl.exceptions.InvalidOperationError, pl.exceptions.ComputeError) as err:
            values = pl.col(data_container.key)
            valid = (
                values.is_null() | values.cast(self.type, strict=False).is_not_null()
            )
            raise ParserError(
                f"Could not coerce into {self.type}",
                failure_cases=data_container.lazyframe.filter(~valid)
                .select(data_container.key)
                .collect(),
                parser_output=data_container.lazyframe.select(
                    valid.alias(CHECK_OUTPUT_KEY)
                ).collect(),
            ) from err
        return coerced


@polars_engine.Engine.register_dtype(equivalents=["lamindb.int"])
@polars_engine.immutable
class AnyInt(_NumericCoercion, polars_engine.Int64):
    """Accept all integer widths and prevent truncating float coercions."""

    def check(self, pandera_dtype, data_container=None):
        dtype = polars_engine.Engine.dtype(pandera_dtype).type
        return dtype.is_integer() or (
            data_container is not None and _all_missing(data_container)
        )

    def coerce(self, data_container):
        dtype = data_container.lazyframe.collect_schema()[data_container.key]
        if dtype.is_integer():
            return data_container.lazyframe
        if dtype.is_float():
            values = pl.col(data_container.key)
            valid = values.is_null() | (values == values.floor())
            if _deferred_checks.get() is not None:
                # A lossy value becomes NaN, which the strict cast rejects.
                lazyframe = data_container.lazyframe.with_columns(
                    pl.when(valid).then(values).otherwise(float("nan"))
                )
                return super().coerce(
                    polars_engine.PolarsData(lazyframe, data_container.key)
                )
            lossless = data_container.lazyframe.select(valid.all()).collect().item()
            if not lossless:
                raise ParserError(
                    "Could not losslessly coerce into int",
                    failure_cases=data_container.lazyframe.filter(~valid)
                    .select(data_container.key)
                    .collect(),
                    parser_output=data_container.lazyframe.select(
                        valid.alias(CHECK_OUTPUT_KEY)
                    ).collect(),
                )
        return super().coerce(data_container)


@polars_engine.Engine.register_dtype(equivalents=["lamindb.float"])
@polars_engine.immutable
class AnyFloat(_NumericCoercion, polars_engine.Float64):
    """Accept all float widths, preserving existing floating-point dtypes."""

    def check(self, pandera_dtype, data_container=None):
        dtype = polars_engine.Engine.dtype(pandera_dtype).type
        return dtype.is_float() or (
            data_container is not None and _all_missing(data_container)
        )

    def coerce(self, data_container):
        dtype = data_container.lazyframe.collect_schema()[data_container.key]
        if dtype.is_float():
            return data_container.lazyframe
        return super().coerce(data_container)


def _matches_dtype(dtype, expected: str) -> bool:
    if expected.startswith("list["):
        return isinstance(dtype, pl.List) and _matches_dtype(
            dtype.inner, expected[5:-1]
        )
    if expected in {"str", "path", "url"} or expected.startswith("cat"):
        return dtype == pl.String or isinstance(dtype, (pl.Categorical, pl.Enum))
    if expected == "int":
        return dtype.is_integer()
    if expected == "float":
        return dtype.is_float()
    if expected == "num":
        return dtype.is_integer() or dtype.is_float()
    if expected == "bool":
        return dtype == pl.Boolean
    if expected == "dict":
        return isinstance(dtype, pl.Struct)
    return False


def _matches_polars_datetime(dtype, *, utc: bool) -> bool:
    """True for a Polars datetime with the requested timezone and any time unit."""
    if not isinstance(dtype, pl.Datetime):
        return False
    if utc:
        return dtype.time_zone == "UTC"
    return dtype.time_zone is None


def polars_dtype(dtype_str: str):
    """Polars dtype used to fill a missing column, or None for a custom check.

    Date and datetime columns reject an untyped `pl.Null` column even when the
    feature is nullable. Strings, numbers, lists, and categoricals do not.
    `datetime` and `datetime[UTC]` accept any time unit. An exact
    `datetime64[unit]` or `datetime64[unit, UTC]` is that Polars dtype.
    """
    exact = parse_exact_datetime_dtype(dtype_str)
    if exact is not None:
        unit, utc = exact
        if utc:
            return pl.Datetime(time_unit=unit, time_zone="UTC")
        return pl.Datetime(time_unit=unit)
    if is_utc_datetime_dtype(dtype_str):
        return pl.Datetime(time_zone="UTC")
    if dtype_str == "datetime":
        return pl.Datetime
    if dtype_str == "date":
        return pl.Date
    return None


def column(feature, required: bool, schema_coerce: bool = False):
    """Translate a Lamin feature into a native Polars Pandera column."""
    dtype_str = feature._dtype_str
    kwargs = {
        "nullable": feature.nullable,
        "coerce": feature.coerce or schema_coerce,
        "required": required,
    }
    checks = []
    for bound, lower in ((feature.min_value, True), (feature.max_value, False)):
        if bound is not None:
            checks.append(_numeric_bound_check(bound, lower=lower))
    if dtype_str in {"int", "float"}:
        return pandera.Column(f"lamindb.{dtype_str}", checks=checks, **kwargs)
    if _has_dtype_check(dtype_str):
        kwargs["coerce"] = False

        def check(data):
            dtype = data.lazyframe.collect_schema()[data.key]
            passed = _dtype_check(feature, data.key, dtype)
            if isinstance(passed, pl.Expr):
                return data.lazyframe.select(passed).collect().item()
            return passed

        checks.append(
            pandera.Check(
                check,
                error=f"Column '{feature.name}' failed dtype check for '{dtype_str}'",
            )
        )
        return pandera.Column(dtype=None, checks=checks, **kwargs)
    if dtype_str == "datetime" or is_utc_datetime_dtype(dtype_str):
        utc = is_utc_datetime_dtype(dtype_str)

        def check(data):
            dtype = data.lazyframe.collect_schema()[data.key]
            return _matches_polars_datetime(dtype, utc=utc)

        return pandera.Column(
            dtype=None,
            checks=[
                pandera.Check(
                    check,
                    error=f"Column '{feature.name}' failed dtype check for '{dtype_str}'",
                )
            ]
            + checks,
            **kwargs,
        )
    return pandera.Column(polars_dtype(dtype_str) or dtype_str, checks=checks, **kwargs)


def _has_dtype_check(dtype_str: str) -> bool:
    return (
        dtype_str in {"bool", "num", "str", "path", "url", "dict"}
        or dtype_str.startswith("list")
        or dtype_str.startswith("cat")
    )


def _dtype_check(feature, key: str, dtype) -> "bool | pl.Expr":
    """Whether `dtype` passes, or a boolean aggregate that decides it."""
    dtype_str = feature._dtype_str
    values = pl.col(key)
    if dtype_str.startswith("list") and isinstance(dtype, pl.List):
        if dtype.inner == pl.Null:
            return (values.is_null() | (values.list.len() == 0)).all()
    if dtype == pl.Null and (dtype_str == "str" or dtype_str.startswith("list")):
        return True
    if _matches_dtype(dtype, dtype_str):
        return True
    return values.is_null().all() if feature.nullable else False


def _data_checks(feature, key: str, dtype, pattern: str | None) -> list:
    """Boolean aggregates that all pass if the column's Pandera data checks pass."""
    values = pl.col(key)
    checks: list = []
    if not feature.nullable:
        present = values.is_not_null()
        if dtype.is_float():
            present = present & values.is_not_nan()
        checks.append(("nullable", present.all()))
    for bound, lower in ((feature.min_value, True), (feature.max_value, False)):
        if bound is not None:
            value = values.fill_nan(None) if dtype.is_float() else values
            checks.append(
                (
                    "min_value" if lower else "max_value",
                    (value >= bound if lower else value <= bound).all(),
                )
            )
    if feature._dtype_str == "datetime" or is_utc_datetime_dtype(feature._dtype_str):
        checks.append(
            (
                "dtype",
                _matches_polars_datetime(
                    dtype, utc=is_utc_datetime_dtype(feature._dtype_str)
                ),
            )
        )
    elif _has_dtype_check(feature._dtype_str):
        checks.append(("dtype", _dtype_check(feature, key, dtype)))
    if pattern is not None:
        checks.append(("regex", _regex_expr(key, pattern, dtype).all()))
    return checks


def _regex_expr(key: str, pattern: re.Pattern, dtype) -> pl.Expr:
    source = pattern.pattern
    native_pattern = (
        rf"\A(?:{source})\z"
        if pattern.flags == re.UNICODE
        and len(source) <= 128
        and _NATIVE_REGEX_SUBSET.fullmatch(source)
        else None
    )
    values = pl.col(key)
    if native_pattern and (
        dtype in (pl.String, pl.Null) or isinstance(dtype, (pl.Categorical, pl.Enum))
    ):
        strings = values if dtype == pl.String else values.cast(pl.String)
        matches = strings.str.contains(native_pattern)
    else:
        matches = values.map_elements(
            lambda value: _matches_regex(value, pattern),
            return_dtype=pl.Boolean,
        )
    return matches.fill_null(True)


def _numeric_bound_check(bound, *, lower):
    def check(data):
        schema = data.lazyframe.collect_schema()
        value = pl.nth(schema.names().index(data.key))
        if schema[data.key].is_float():
            # Pandera's Polars bounds skip nulls but not NaN:
            # https://github.com/unionai-oss/pandera/issues/2598
            value = value.fill_nan(None)
        return data.lazyframe.select(value >= bound if lower else value <= bound)

    return pandera.Check(
        check, error=f"{'min_value' if lower else 'max_value'}={bound}"
    )


# Allow only ASCII literals and positive ASCII classes/ranges, with simple
# quantifiers and optional outer anchors. Cap the size to keep Rust compilation
# bounded; everything outside this subset uses Python.
_ASCII_REGEX_ATOM = r"(?:[A-Za-z0-9_ -]|\[-?(?:[A-Za-z0-9_](?:-[A-Za-z0-9_])?)+-?\])"
_NATIVE_REGEX_SUBSET = re.compile(rf"\^?(?:{_ASCII_REGEX_ATOM}[?*+]?)+\$?")


def _regex_column(feature, pattern: re.Pattern[str]):
    def check_regex(data):
        dtype = data.lazyframe.collect_schema()[data.key]
        return data.lazyframe.select(
            _regex_expr(data.key, pattern, dtype).alias(CHECK_OUTPUT_KEY)
        )

    return pandera.Column(
        dtype=None,
        checks=pandera.Check(check_regex, error=_regex_error(feature)),
        nullable=True,
        required=False,
    )
