"""Validation state for ordered Polars dataframe batches."""

from __future__ import annotations

import os
from collections import deque
from concurrent.futures import ThreadPoolExecutor
from io import BytesIO
from typing import TYPE_CHECKING, Any
from warnings import warn

from lamindb.errors import ValidationError

from .core import ComponentCurator, _validate_dataframe_rules

if TYPE_CHECKING:
    import polars as pl

    from lamindb.models import Schema


STREAMING_VALIDATION_WORKERS = min(4, os.cpu_count() or 1)


class _StreamingValidator:
    """Stateless per-batch validation plus serial cross-batch checks."""

    def __init__(
        self,
        schema: Schema,
        unique_backend: str = "auto",
        *,
        require_unchanged: bool = False,
    ):
        if set(schema.slots) - {"__external__"}:
            raise ValidationError(
                "Schema slots are unsupported in streaming validation"
            )
        self.schema = schema
        self.unique_backend = unique_backend
        self.require_unchanged = require_unchanged
        self._update_hashfilter = None
        self.previous: pl.DataFrame | None = None
        self.groups: list[list[str]] | None = None
        self.columns: tuple[str, ...] | None = None
        self.dtypes: tuple | None = None
        self.rows = 0
        self.curator: ComponentCurator | None = None
        self._warned_float_unique = False
        self._group_states: list[dict[str, Any]] | None = None

    def validate_batch(self, batch: pl.DataFrame):
        """Validate and coerce one batch with its own curator; shares no state."""
        import polars as pl

        curator = ComponentCurator(batch, self.schema)
        curator.validate()
        result = curator._dataset
        if isinstance(result, pl.LazyFrame):
            result = result.collect()
        if self.require_unchanged and (
            batch.schema != result.schema or not batch.equals(result)
        ):
            raise ValidationError(
                "Schema coercion would change the existing file's data or types. "
                "Write the coerced dataframe as a new artifact instead."
            )
        return result, curator, curator._unique_groups(result.columns)

    def validate_in_worker(self, batch: pl.DataFrame):
        from django.db import connections

        try:
            return self.validate_batch(batch)
        finally:
            connections.close_all()

    def validate(self, batch: pl.DataFrame) -> pl.DataFrame:
        return self.accept(*self.validate_batch(batch))

    def validated_batches(self, batches):
        """Yield accepted batches in input order, validating them in threads."""
        workers = STREAMING_VALIDATION_WORKERS
        pending: deque = deque()
        pool = ThreadPoolExecutor(max_workers=workers)
        try:
            for batch in batches:
                pending.append(pool.submit(self.validate_in_worker, batch))
                if len(pending) >= workers:
                    yield self.accept(*pending.popleft().result())
            while pending:
                yield self.accept(*pending.popleft().result())
        finally:
            for future in pending:
                future.cancel()
            pool.shutdown(wait=True, cancel_futures=True)
            batches = None
        self.finish()

    def accept(
        self, result: pl.DataFrame, curator: ComponentCurator, groups
    ) -> pl.DataFrame:
        import polars as pl

        if self.curator is None:
            self.curator = curator
            curator._set_dataset(result.head(0))
            curator.cat._unique_values = None
        else:
            from lamindb import settings

            for name, vector in curator.cat._cat_vectors.items():
                previous = self.curator.cat._cat_vectors[name]
                if vector.records is not None and previous.records is not None:
                    known = {
                        (record.__class__, record.pk) for record in previous.records
                    }
                    for record in vector.records:
                        identity = (record.__class__, record.pk)
                        if identity not in known:
                            previous.records.append(record)
                            known.add(identity)
                            if (
                                len(previous.records)
                                > settings.annotation.n_max_records
                            ):
                                break
        sort_keys = self.schema.sorted_by
        sort_names = [name for name, _ in sort_keys]
        group_states = []
        for group in groups:
            run_keys = []
            for name, ascending in sort_keys:
                if name in group:
                    run_keys.append((name, ascending))
                else:
                    break
            for name, _ in run_keys:
                if result.schema[name].is_nested():
                    raise ValidationError(
                        "Nested dtypes are unsupported for unique-key run columns "
                        "in streaming validation."
                    )
            group_states.append(
                {
                    "group": group,
                    "run_keys": tuple(run_keys),
                    "carry": None,
                    "keys": [],
                    "seen": None,
                }
            )
            for name in group:
                dtype = result.schema[name]
                if (
                    dtype.is_float()
                    and self.schema.sort_order in {"ieee", "portable"}
                    and not self._warned_float_unique
                ):
                    warn(
                        "Streaming uniqueness on IEEE/portable float keys is best "
                        "effort; NaN payload/sign and signed-zero edge-cases can "
                        "produce slightly unexpected uniqueness outcomes.",
                        UserWarning,
                        stacklevel=2,
                    )
                    self._warned_float_unique = True
        columns = tuple(result.columns)
        dtypes = tuple(result.dtypes)
        if self.columns is not None and (
            self.columns != columns or self.dtypes != dtypes or self.groups != groups
        ):
            raise ValidationError("Streaming batch schema or rules changed")
        if self._group_states is None:
            self._group_states = group_states
            unsorted_states = [state for state in group_states if not state["run_keys"]]
            if unsorted_states and self.unique_backend != "polars":
                try:
                    set_type, self._update_hashfilter = self._load_hashfilter()
                except (ImportError, OSError, RuntimeError) as error:
                    if self.unique_backend == "hashfilter":
                        raise
                    from lamindb_setup import logger

                    logger.debug(f"Using native streaming uniqueness: {error}")
                else:
                    for state in unsorted_states:
                        state["seen"] = set_type()
        else:
            for current, previous in zip(
                group_states, self._group_states, strict=False
            ):
                if (
                    current["group"] != previous["group"]
                    or current["run_keys"] != previous["run_keys"]
                ):
                    raise ValidationError("Streaming batch schema or rules changed")
        self.columns, self.dtypes, self.groups = columns, dtypes, groups
        self._validate_unique_runs(result)
        if result.height and self.previous is not None:
            boundary = pl.concat([self.previous, result.select(sort_names).head(1)])
            _validate_dataframe_rules(
                boundary.lazy(), [], sort_keys, True, self.schema.sort_order
            )
        if result.height and sort_names:
            # A clone of a slice can retain the original batch's backing buffers.
            self.previous = pl.DataFrame.deserialize(
                BytesIO(result.select(sort_names).tail(1).serialize())
            )
        self.rows += result.height
        return result

    def _validate_unique_runs(self, result: pl.DataFrame) -> None:
        import polars as pl

        for state in self._group_states or []:
            group = list(state["group"])
            run_keys = list(state["run_keys"])
            if not run_keys:
                if state["seen"] is not None:
                    assert self._update_hashfilter is not None
                    new = result.select(
                        self._update_hashfilter(group, state["seen"], nulls="equal")
                    ).to_series()
                    duplicates = result.select(group).filter(~new)
                    if duplicates.height:
                        raise ValidationError(
                            f"Columns {group} must be unique; duplicate keys such as "
                            f"{duplicates.head(5).rows()} were found"
                        )
                else:
                    # Unsorted keys: only the key columns are retained until finish().
                    state["keys"].append(result.select(group))
                continue
            run = [name for name, _ in run_keys]
            block = result.select(group)
            carry = state["carry"]
            if carry is not None and carry.height:
                block = pl.concat([carry, block], rechunk=True)
            _validate_dataframe_rules(
                block.lazy(), [group], run_keys, True, self.schema.sort_order
            )
            if result.height == 0:
                continue
            condition = None
            for name in run:
                predicate = pl.col(name).eq_missing(pl.col(name).last())
                condition = predicate if condition is None else condition & predicate
            carry_rows = block.filter(condition)
            state["carry"] = pl.DataFrame.deserialize(BytesIO(carry_rows.serialize()))

    @staticmethod
    def _load_hashfilter():
        from importlib.metadata import PackageNotFoundError, version

        import polars as pl
        from packaging.version import Version

        message = (
            "The hashfilter streaming uniqueness backend requires "
            "polars-hashfilter==0.3.0 and Polars >=2,<3."
        )
        try:
            plugin_version = version("polars-hashfilter")
        except PackageNotFoundError as error:
            raise ImportError(message) from error
        if plugin_version != "0.3.0" or not (
            Version("2") <= Version(pl.__version__) < Version("3")
        ):
            raise RuntimeError(message)
        try:
            from polars_hashfilter import BinaryHashSet, update_bool
        except (ImportError, OSError) as error:
            raise ImportError(message) from error
        return BinaryHashSet, update_bool

    def finish(self) -> None:
        """Check uniqueness of keys that cannot be tied to a sorted run."""
        import polars as pl

        for state in self._group_states or []:
            if state["run_keys"] or not state["keys"]:
                continue
            group = list(state["group"])
            keys = pl.concat(state["keys"], rechunk=False)
            state["keys"] = []
            keys = keys.rename({name: f"key_{i}" for i, name in enumerate(group)})
            duplicated = keys.filter(pl.struct(keys.columns).is_duplicated())
            if duplicated.height:
                examples = duplicated.head(5).rows()
                raise ValidationError(
                    f"Columns {group} must be unique; duplicate keys such as "
                    f"{examples} were found"
                )


def validate_existing_dataframe_file(
    frame: pl.LazyFrame, schema: Schema, unique_backend: str = "auto"
) -> _StreamingValidator:
    """Validate an existing file in batches without changing its stored contents."""
    import polars as pl
    from packaging.version import Version

    if Version(pl.__version__) < Version("1.34.0") or not hasattr(
        frame, "collect_batches"
    ):
        raise RuntimeError(
            "Existing-file streaming validation requires Polars >= 1.34.0 "
            "with LazyFrame.collect_batches()."
        )
    validator = _StreamingValidator(schema, unique_backend, require_unchanged=True)
    batches = iter(frame.collect_batches(maintain_order=True))
    validated = None
    try:
        first = next(batches, None)
        if first is None:
            first = pl.DataFrame(schema=frame.collect_schema())
        validator.validate(first)
        validated = validator.validated_batches(batches)
        for _ in validated:
            pass
    finally:
        if validated is not None:
            validated.close()
        close = getattr(batches, "close", None)
        if close is not None:
            close()
        batches = None
    return validator
