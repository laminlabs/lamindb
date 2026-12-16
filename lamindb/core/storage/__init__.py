"""Storage API.

Array accessors
---------------

.. autoclass:: AnnDataAccessor
.. autoclass:: SpatialDataAccessor
.. autoclass:: BackedAccessor

Format-specific libraries
-------------------------

.. autoclass:: ViaAccessor

LanceDB tables
--------------

.. autoclass:: LanceAccessor
"""

from typing import TYPE_CHECKING, Any

from lamindb_setup.core.canonical_suffix import CanonicalSuffix  # for backward compat
from lamindb_setup.core.upath import LocalPathClasses, UPath, infer_filesystem

from .paths import delete_storage

if TYPE_CHECKING:
    from ._anndata_accessor import AnnDataAccessor
    from ._backed_access import BackedAccessor
    from ._lance import LanceAccessor
    from ._spatialdata_accessor import SpatialDataAccessor
    from ._tiledbsoma import save_tiledbsoma_experiment
    from ._via import ViaAccessor
    from .objects import infer_suffix, write_to_disk


__all__ = [
    "AnnDataAccessor",
    "BackedAccessor",
    "LanceAccessor",
    "LocalPathClasses",
    "SpatialDataAccessor",
    "UPath",
    "VALID_SUFFIXES",
    "ViaAccessor",
    "delete_storage",
    "infer_filesystem",
    "infer_suffix",
    "save_tiledbsoma_experiment",
    "write_to_disk",
]

_LAZY_EXPORTS = frozenset(
    {
        "AnnDataAccessor",
        "BackedAccessor",
        "LanceAccessor",
        "SpatialDataAccessor",
        "ViaAccessor",
        "infer_suffix",
        "save_tiledbsoma_experiment",
        "write_to_disk",
    }
)


def __getattr__(name: str) -> Any:
    if name not in _LAZY_EXPORTS:
        raise AttributeError(f"module {__name__!r} has no attribute {name!r}")

    attr: Any
    if name == "AnnDataAccessor":
        from ._anndata_accessor import AnnDataAccessor as attr
    elif name == "BackedAccessor":
        from ._backed_access import BackedAccessor as attr
    elif name == "LanceAccessor":
        from ._lance import LanceAccessor as attr
    elif name == "ViaAccessor":
        from ._via import ViaAccessor as attr
    elif name == "SpatialDataAccessor":
        from ._spatialdata_accessor import SpatialDataAccessor as attr
    elif name == "save_tiledbsoma_experiment":
        from ._tiledbsoma import save_tiledbsoma_experiment as attr
    else:
        from .objects import infer_suffix, write_to_disk

        attr = infer_suffix if name == "infer_suffix" else write_to_disk

    globals()[name] = attr
    return attr


class VALID_SUFFIXES:  # for backward compatibility
    SIMPLE = CanonicalSuffix.simple_formats
    COMPOSITE = CanonicalSuffix.composite_formats
    ENCODING = CanonicalSuffix.encoding_formats
