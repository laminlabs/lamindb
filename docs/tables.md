---
execute_via: python
---

# Query tables in storage

This guide walks through querying tabular datasets stored in parquet and related file formats.
Queries stream directly from disk or cloud storage with PyArrow, Polars, or DuckDB.

For an in-depth example, read this blog post: [blog.lamin.ai/1000genomes](https://blog.lamin.ai/1000genomes).

For managing datasets using the LanceDB and other array formats, see {doc}`arrays`.

## Stream a validated Polars LazyFrame

`Artifact.from_dataframe()` constructs an unsaved artifact for a Polars
LazyFrame; `.save()` streams it directly to managed local or S3 storage.
Construction allocates the destination without checking whether it exists;
the existence check happens at save time. Construction may still query the
database to allocate the artifact version.
Parquet, CSV, TSV and new Lance datasets are supported.
`DataFrameCurator.save_artifact()` uses the same save path.
With a schema, Polars 1.34.0 or later validates and coerces each ordered batch
before the writer stores it:

```{code-block} python
artifact = ln.Artifact.from_dataframe(
    lazy_df, key="results/measurements.parquet", schema=schema
).save()
```

For an existing Parquet or CSV file in registered local or S3 storage, pass its
path and schema to `Artifact.from_dataframe(path, schema=schema).save()`. The
file is read in batches for validation and registered in place, without copying
or rewriting it; existing stat and hash behavior is unchanged. A local file
outside registered storage retains the usual
copy-on-save behavior. In-place validation requires Polars 1.34.0 or later
and a non-flexible schema without an index or unsupported slots. If coercion
would change the file's data or types, write the coerced dataframe as a new
artifact instead. Keep the input unchanged from validation through registration;
in-place validation does not lock the file against concurrent changes. CSV
scanning uses Polars' default parsing and type inference.

Validation checks bounds and other feature rules on every batch, using up to
four worker threads while preserving batch order, and carries the last sort key
across batch boundaries. If `sorted_by` starts with columns of a unique key,
streaming keeps only that key's rows for the current sorted run in memory and
validates uniqueness exactly within that run. For other unique keys, the native
backend collects key columns while the file is written and checks them before
the write completes, so memory grows with the number of rows; the hash-set
backend grows with the number of unique keys. A sorted run can also span the
entire input. These memory limits apply to existing-file validation too; future
spill-to-disk support may reduce them. Nested dtypes are unsupported for run
columns.
For IEEE or portable ordering, float unique keys are checked in a best-effort
streaming mode and emit a warning: NaN payload/sign and signed-zero edge-cases
can produce slightly unexpected uniqueness outcomes.

For unsorted unique keys, the default `"auto"` backend uses an exact in-memory
hash set if `polars-hashfilter==0.3.0` and Polars 2.x are available; otherwise
it uses the native Polars check. Install `lamindb-core[polars-hashfilter]` to
enable the hash set. You can also select a backend per write:

```{code-block} python
artifact = ln.Artifact.from_dataframe(
    lazy_df, schema=schema, streaming_unique_backend="hashfilter"
).save()
# Alternatively: curator.save_artifact(streaming_unique_backend="polars")
```

`"polars"` forces the native check; `"hashfilter"` requires the compatible
plugin and raises if it is unavailable. Each unique constraint has its own set,
and memory grows with the number and encoded size of distinct keys; it does not
spill to disk. Null keys compare equal, as do signed zeros and NaNs; NaN is
distinct from null. Sorted-run checks are unchanged in all modes.

Without a schema, the native sink writes the LazyFrame without validation;
`n_observations` is unknown because the output is not read back. An artifact
that is never saved writes no file. Streaming does not support
`overwrite_versions` or `Artifact.save()`
transfer/upload options. Validated streaming requires a saved dataframe schema
without an index or slots other than `__external__` and does not support Parquet
field or Arrow schema overrides. Create and save these artifacts outside an
existing database transaction.
Streaming a new Lance dataframe into an existing Lance version family is not
supported because those versions share the published dataset directory.
For Lance, `sorted_by` validates the initial input snapshot; it does not
guarantee the order of future writes or query results. `via.lance.add()` does
not validate appended rows or their ordering against the existing table and may
violate sortedness or uniqueness. `via.lance.add_columns()` does not
revalidate the revised table against these constraints. These warnings use the
source artifact's schema; the unvalidated revision does not inherit that schema,
so later revisions will not emit warnings based on those constraints.
On S3, deduplication happens after the full upload, so it saves neither upload
time nor bandwidth. When an ETag is available, a match on storage, key, ETag and
size reuses the existing artifact, applies the supplied schema and external
features, and removes the redundant upload rather than creating a version. Lance
directory writes do not record a content hash. Local streaming records no content
hash to avoid reading the file back, so rerunning identical content with the same
key creates a new version.
The managed path is allocated in memory. Serialize writers for the same key and
version family: there is no durable reservation, and concurrent writers could
otherwise use the same path. S3 credentials come from the managed storage;
`storage_options` and `credential_provider` overrides are not accepted. The
writer needs permission to list multipart uploads for the destination prefix,
abort uploads, and list upload parts. On failure it aborts newly observed uploads
for the exact object key and does not register an artifact; cleanup errors are
surfaced to the caller. Cleanup also runs on `KeyboardInterrupt`, but cannot
guarantee recovery after a hard process or machine crash. Streamed LazyFrames
do not use `_storage_ongoing`; a crash may leave a destination object or
incomplete multipart upload, and a retry may be refused because the destination
remains occupied. Normal `lamin save` recovery does not apply; a future shared
design must address crash recovery.
A durable version reservation—a database row claimed before writing—would remove both limits: parallel writers would get separate paths, and crashed writes would stay visible and recoverable.

```python
import lamindb as ln

db = ln.DB("laminlabs/lamindata")
```

## Open a dataset for queries

To open an **artifact** as a [pyarrow dataset](https://arrow.apache.org/docs/python/dataset.html) call `.open()` with default arguments:

```python
artifact = db.Artifact.filter(
    key__startswith="example_datasets/small", suffix=".parquet"
).first()
dataset = artifact.open()
dataset
```

To open a **collection** of parquet files -- a sharded dataset similar to an Iceberg table -- call:

```python
collection = db.Collection.get(key="sharded_parquet_collection")
dataset = collection.open()
dataset
```

We recommend to use {class}`~lamindb.Collection` to manage large-scale datasets as this gives you typical lakehouse guarantees. For more background, read {doc}`architecture`.

<!-- #region -->

:::{dropdown} Open sets of artifacts ad hoc

You can also filter artifacts by a prefix and open the resulting `ArtifactSet`:

```python
dataset = db.Artifact.filter(
    key__startswith="example_datasets/small", suffix=".parquet", is_latest=True
).open()
dataset
```

:::

<!-- #endregion -->

## Queries

Stream data via `pyarrow`:

```python
import pyarrow.compute as pc

dataset.to_table(filter=pc.field("cell_type").is_valid()).to_pandas().head(5)
```

You can build up from there. Materialize the filtered result once, then compute against it in memory — for example, count rows per cell type without re-reading storage:

```python
counts = (
    dataset.to_table(filter=pc.field("cell_type").is_valid())
    .group_by("cell_type")
    .aggregate([("cell_type", "count")])
    .to_pandas()
)
counts.head()
```

These filters run the same way on every engine below. For heavier patterns — schema evolution, time travel, appends, and concurrent writers — the [LaminDB lakehouse benchmark](https://lamin.ai/blog/lakehouse-benchmark) walks through all six operations end to end across the five engines on a shared genomics dataset.

By default `Artifact.open()` and `Collection.open()` use `pyarrow` to lazily open dataframes. `polars` can also be used by passing `engine="polars"`, which returns a [LazyFrame](https://docs.pola.rs/api/python/stable/reference/lazyframe/index.html).

```python
with collection.open(engine="polars") as lazy_df:
    display(lazy_df.collect().to_pandas())
```

LaminDB artifacts are plain files or folders on S3, so any engine that reads the format works. DuckDB and Iceberg read Parquet. You pick the engine based on your query pattern.

::::::{tab-set}
:::::{tab-item} PyArrow
`.open()` returns a lazy PyArrow dataset backed by S3. Filters push down into Parquet row groups.

```{code-block} python
import pyarrow.compute as pc

dataset = collection.open()
result = dataset.to_table(filter=pc.field("cell_type").is_valid()).to_pandas()
```

:::::

:::::{tab-item} Polars
`.open(engine="polars")` returns a context manager yielding a Polars LazyFrame backed by S3. No data is read until `.collect()` is called.

```{code-block} python
import polars as pl

with collection.open(engine="polars") as lazy_df:
    result = lazy_df.filter(pl.col("cell_type").is_not_null()).collect()
```

:::::

:::::{tab-item} DuckDB
DuckDB reads Parquet files directly via `read_parquet()`. Use `.cache()` to get a local path, or register a view over S3 paths via `httpfs` for a collection:

```{code-block} python
import duckdb

con = duckdb.connect()
con.execute("INSTALL httpfs; LOAD httpfs;")
con.execute("CREATE OR REPLACE SECRET s3 (TYPE s3, PROVIDER credential_chain);")

s3_paths = [str(a.path) for a in collection.ordered_artifacts.all()]
con.execute(f"CREATE OR REPLACE VIEW data AS SELECT * FROM read_parquet({s3_paths})")

result = con.execute("SELECT * FROM data WHERE cell_type IS NOT NULL").df()
```

:::::

:::::{tab-item} Iceberg
Iceberg requires a one-time ingestion into a catalog-managed table on S3. After ingestion you get native partition pruning, metadata-only schema evolution, and snapshot-based time travel.

```{code-block} python
from pyiceberg.catalog.sql import SqlCatalog
from pyiceberg.expressions import NotNull

arrow = collection.open().to_table()

catalog = SqlCatalog(
    "local", uri="sqlite:///iceberg_catalog.db", warehouse="/tmp/iceberg_warehouse"
)
if not catalog.namespace_exists("demo"):
    catalog.create_namespace("demo")
table = catalog.create_table("demo.data", schema=arrow.schema)
table.append(arrow)

result = table.scan(row_filter=NotNull("cell_type")).to_arrow().to_pandas()
```

:::::
::::::
