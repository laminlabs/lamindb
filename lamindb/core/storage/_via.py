from __future__ import annotations

from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from lamindb.models.artifact import Artifact

    from ._lance import LanceAccessor


class ViaAccessor:
    """Accessors for libraries that only some artifacts support.

    Reached through :attr:`~lamindb.Artifact.via`. Each accessor here exposes
    operations that do not apply to every artifact. :attr:`lance` is the
    LanceDB table for a `.lance` artifact. Other formats will add their own
    accessors here, for example Icechunk for a versioned `.zarr` store.
    """

    def __init__(self, artifact: Artifact) -> None:
        self._artifact = artifact

    def __repr__(self) -> str:
        artifact = self._artifact
        return f"ViaAccessor({artifact.key or artifact.uid})"

    @property
    def lance(self) -> LanceAccessor:
        """LanceDB table for a `.lance` artifact.

        :meth:`~lamindb.core.storage.LanceAccessor.open` reads the version pinned
        on this artifact. :meth:`~lamindb.core.storage.LanceAccessor.add` appends
        rows and :meth:`~lamindb.core.storage.LanceAccessor.add_columns` adds
        columns. Both save a new artifact version and leave this one pinned.

        Examples:

            Open the pinned Lance version::

                table = artifact.via.lance.open()

            Append rows::

                revised = artifact.via.lance.add(new_rows)

            Add a column::

                revised = artifact.via.lance.add_columns({"score": "n_genes * 2"})
        """
        from ._lance import LanceAccessor

        return LanceAccessor(self._artifact)
