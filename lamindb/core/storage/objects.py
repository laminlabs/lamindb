from __future__ import annotations

from pathlib import Path
from tempfile import TemporaryDirectory
from typing import TYPE_CHECKING, Any, TypeAlias

from lamindb.core._compat import (
    is_polars_dataframe,
    with_package_obj,
)

if TYPE_CHECKING:
    from pandas import DataFrame
    from polars import DataFrame as PolarsDataFrame
    from polars import LazyFrame as PolarsLazyFrame

    from .types import ScverseDataStructures

    SupportedDataTypes: TypeAlias = (
        DataFrame | PolarsDataFrame | PolarsLazyFrame | ScverseDataStructures
    )
else:
    SupportedDataTypes: TypeAlias = Any


def infer_suffix(
    dmem: SupportedDataTypes, format: str | dict[str, Any] | None = None
) -> str:
    """Infer LaminDB storage file suffix from a data object."""
    if is_polars_dataframe(dmem):
        return _infer_dataframe_suffix(format)
    has_anndata, anndata_suffix = with_package_obj(
        dmem,
        "AnnData",
        "anndata",
        lambda obj: _infer_anndata_suffix(format),
    )
    if has_anndata:
        return anndata_suffix

    has_dataframe, dataframe_suffix = with_package_obj(
        dmem,
        "DataFrame",
        "pandas",
        lambda obj: _infer_dataframe_suffix(format),
    )
    if has_dataframe:
        return dataframe_suffix

    if with_package_obj(
        dmem,
        "MuData",
        "mudata",
        lambda obj: True,  # Just checking type, not calling any method
    )[0]:
        return ".h5mu"

    has_spatialdata, spatialdata_suffix = with_package_obj(
        dmem,
        "SpatialData",
        "spatialdata",
        lambda obj: _infer_spatialdata_suffix(format),
    )
    if has_spatialdata:
        return spatialdata_suffix
    else:
        raise NotImplementedError


def _infer_anndata_suffix(format: str | dict[str, Any] | None) -> str:
    assert not isinstance(format, dict)  # noqa: S101
    if format is not None:
        # should be `.h5ad`, `.`zarr`, or `.anndata.zarr`
        if format not in {"h5ad", "zarr", "anndata.zarr"}:
            raise ValueError(
                "Error when specifying AnnData storage format, it should be"
                f" 'h5ad', 'zarr', not '{format}'. Check 'format'"
                " or the suffix of 'key'."
            )
        return "." + format
    return ".h5ad"


def _infer_dataframe_suffix(format: str | dict[str, Any] | None) -> str:
    suffix = None
    if isinstance(format, str):
        suffix = format
    elif isinstance(format, dict):
        suffix = format.get("suffix")
    if suffix in {".csv", ".lance"}:
        return suffix
    return ".parquet"


def _infer_spatialdata_suffix(format: str | dict[str, Any] | None) -> str:
    if format is None:
        return ".zarr"
    if isinstance(format, str) and format in {"spatialdata.zarr", "zarr"}:
        return f".{format}"
    raise ValueError(
        "Error when specifying SpatialData storage format, it should be"
        f" 'zarr', 'spatialdata.zarr', not '{format}'. Check 'format'"
        " or the suffix of 'key'."
    )


# for types below note that local UPaths are subclasses of Path
# Path(UPath(...)) properly coerces local UPaths and throws an error for cloud UPaths


def write_to_disk(dmem: SupportedDataTypes, filepath: Path | str, **kwargs) -> None:
    """Writes the passed in memory data to disk to a specified path."""
    sorted_by = kwargs.pop("_lamindb_sorted_by", None)
    sort_order = kwargs.pop("_lamindb_sort_order", "portable")
    if is_polars_dataframe(dmem):
        import polars as pl

        if isinstance(dmem, pl.LazyFrame):
            suffix = _suffix(filepath)
            if sorted_by and suffix != ".lance":
                _sink_sorted(dmem, filepath, sorted_by, kwargs, sort_order)
                return
            if sorted_by:
                from lamindb.curators.core import _is_sorted
                from lamindb.errors import ValidationError

                if not _is_sorted(dmem, sorted_by, is_polars=True, mode=sort_order):
                    raise ValidationError(f"Dataframe is not sorted by {sorted_by}")
            if suffix == ".csv":
                dmem.sink_csv(filepath, **kwargs)
            elif suffix == ".lance":
                from ._lance import write_lance_table

                write_lance_table(dmem.collect(), filepath, **kwargs)
            else:
                dmem.sink_parquet(filepath, **kwargs)
            return
        if Path(filepath).suffix == ".csv":
            dmem.write_csv(filepath, **kwargs)
        elif Path(filepath).suffix == ".lance":
            from ._lance import write_lance_table

            write_lance_table(dmem, filepath, **kwargs)
        else:
            dmem.write_parquet(filepath, **kwargs)
        return
    if with_package_obj(
        dmem,
        "AnnData",
        "anndata",
        lambda obj: _write_anndata(obj, filepath, **kwargs),
    )[0]:
        return

    if with_package_obj(
        dmem,
        "DataFrame",
        "pandas",
        lambda obj: _write_dataframe(obj, filepath, **kwargs),
    )[0]:
        return

    if with_package_obj(dmem, "MuData", "mudata", lambda obj: obj.write(filepath))[0]:
        return

    if with_package_obj(
        dmem,
        "SpatialData",
        "spatialdata",
        lambda obj: obj.write(filepath, overwrite=True),
    )[0]:
        return

    raise NotImplementedError


def _collect_sorted(
    frame: Any, sorting_keys: list[tuple[str, bool]], engine: str, mode: str
) -> None:
    """Check staged data without re-executing the original source."""
    import polars as pl

    from lamindb.curators.core import _polars_sorted_check
    from lamindb.errors import ValidationError

    check = _polars_sorted_check(frame, sorting_keys, mode)
    if tuple(int(part) for part in pl.__version__.split(".")[:2]) < (1, 25):
        ordered = check.collect(streaming=True)
    else:
        ordered = check.collect(engine=engine)
    if not ordered.item():
        raise ValidationError(f"Dataframe is not sorted by {sorting_keys}")


def _suffix(filepath: Any) -> str:
    return filepath.suffix if hasattr(filepath, "suffix") else Path(filepath).suffix


def _sink_sorted(
    frame: Any,
    filepath: Any,
    sorting_keys: list[tuple[str, bool]],
    kwargs: dict[str, Any],
    mode: str = "portable",
) -> None:
    """Sink a LazyFrame to a sibling temporary file and check its written order.

    Rows are never reordered, and checks use a streaming scan. The file only
    replaces `filepath` once it's validated.
    """
    import polars as pl

    from lamindb.errors import InvalidArgument

    if kwargs.pop("maintain_order", True) is False:
        raise InvalidArgument("Sorted writes require maintain_order=True.")
    engine = kwargs.pop("engine", "streaming")
    path = Path(filepath)
    sink = frame.sink_csv if path.suffix == ".csv" else frame.sink_parquet
    scan = pl.scan_csv if path.suffix == ".csv" else pl.scan_parquet
    with TemporaryDirectory(dir=path.parent, prefix="lamindb-sorted-") as tmp:
        staged = Path(tmp) / f"data{path.suffix}"
        sink(staged, maintain_order=True, **kwargs)
        _collect_sorted(scan(staged), sorting_keys, engine, mode)
        staged.replace(path)


def _write_anndata(dmem: Any, filepath: Path | str, **kwargs) -> None:
    suffix = Path(filepath).suffix
    if suffix == ".h5ad":
        dmem.write_h5ad(filepath, **kwargs)
        return
    elif suffix == ".zarr":
        dmem.write_zarr(filepath, **kwargs)
        return
    else:
        raise NotImplementedError


def _write_dataframe(dmem: Any, filepath: Path | str, **kwargs) -> None:
    suffix = Path(filepath).suffix
    if suffix == ".csv":
        dmem.to_csv(filepath, **kwargs)
        return
    if suffix == ".lance":
        from ._lance import write_lance_table

        write_lance_table(dmem, filepath, **kwargs)
        return
    dmem.to_parquet(filepath, **kwargs)
