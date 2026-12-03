---
execute_via: python
---

# Query arrays in storage

This guide covers streaming array-like datasets — `AnnData`, `SpatialData`, and generic `HDF5` — directly from disk or cloud storage. For tabular datasets, see {doc}`tables`.
For an in-depth example of distributed data loaders for the `AnnData` format, see these blog posts:

- [blog.lamin.ai/mapped-collection](https://blog.lamin.ai/mapped-collection) (2024)
- [blog.lamin.ai/annbatch](https://blog.lamin.ai/annbatch) (2026)

This guide uses a storage location on S3, hence we authenticate:

```bash
# replace with your username and S3 bucket
lamin login testuser1
lamin init --storage s3://lamindb-ci/test-arrays
```

## Lance

A Lance artifact contains one or more LanceDB tables that can hold arbitrary arrays:

```python
import lamindb as ln
import numpy as np
import lancedb

image_artifact = ln.DB("laminlabs/lamindata").Artifact.get("7iIfvB6FKedt1s9N")
image_bytes = image_artifact.cache().read_bytes()

lance_db = lancedb.connect("local_frame_images_db")
multimodal_table = lance_db.create_table(
    "frame_images",
    data=[
        {
            "frame_id": "thumb-1",
            "caption": image_artifact.key,
            "image": image_bytes,
            "embedding": [0.9, 0.1, 0.5, 0.4],
        }
    ],
    mode="overwrite",
)
images_artifact = ln.Artifact.from_lance(
    multimodal_table.uri,
    key="lance/frame_images.lance",
    description="A frame thumbnail stored as bytes",
).save()
images_artifact
```

Stream the image from the Lance artifact:

```python
from io import BytesIO

import matplotlib.pyplot as plt
from PIL import Image

loaded = images_artifact.via.lance.open().to_arrow().to_pylist()[0]
plt.imshow(Image.open(BytesIO(loaded["image"])))
plt.axis("off")
plt.show()
```

For more, see the `Lance quickstart <https://lamin.ai/laminlabs/lamindata/transform/Obg6nerHuTBk>`\_\_.

## AnnData

We'll need some test data:

```python
ln.Artifact("s3://lamindb-ci/test-arrays/pbmc68k.h5ad").save()
ln.Artifact("s3://lamindb-ci/test-arrays/testfile.hdf5").save()
```

An `h5ad` artifact stored on s3:

```python
artifact = ln.Artifact.get(key="pbmc68k.h5ad")
artifact.path
```

Open it for streaming:

```python
adata = artifact.open()
```

This is an `AnnDataAccessor` — an `AnnData` backed by cloud storage:

```python
adata
```

Without subsetting, it references the underlying lazy `h5` or `zarr` arrays:

```python
adata.X
```

You can subset it like a normal `AnnData` object:

```python
obs_idx = adata.obs.cell_type.isin(["Dendritic cells", "CD14+ Monocytes"]) & (
    adata.obs.percent_mito <= 0.05
)
adata_subset = adata[obs_idx]
adata_subset
```

Subsets load arrays into memory upon direct access:

```python
adata_subset.X
```

To load the entire subset into memory as an actual `AnnData` object, use `to_memory()`:

```python
adata_subset.to_memory()
```

You can also add columns to `.obs` and `.var` of a cloud `AnnData` without downloading it. First, create a new `AnnData` `zarr` artifact:

```python
adata_subset.to_memory().write_zarr("adata_subset.zarr")
artifact = ln.Artifact(
    "adata_subset.zarr", description="test add column to adata"
).save()
```

This is how you add a column:

```python
with artifact.open(mode="r+") as adata_accessor:
    adata_accessor.add_column(where="obs", col_name="ones", col=np.ones(adata_accessor.shape[0]))
    display(adata_accessor)
```

The version of the artifact is updated after the modification.

```python
artifact
```

```python
artifact.delete(permanent=True)
```

## SpatialData

You can also access `AnnData` objects inside `SpatialData` tables:

```python
db = ln.DB("laminlabs/lamindata")

artifact = db.Artifact.get(key="visium_aligned_guide_min.zarr")

access = artifact.open()
```

```python
access
```

```python
access.tables
```

This gives you the same `AnnDataAccessor` object as for a normal `AnnData`.

```python
table = access.tables["table"]

table
```

You can subset it and read into memory as an actual `AnnData`:

```python
table_subset = table[table.obs["clone"] == "diploid"]

table_subset
```

```python
adata = table_subset.to_memory()
```

## Generic HDF5

Let us query a generic HDF5 artifact:

```python
artifact = ln.Artifact.get(key="testfile.hdf5")
```

And get a backed accessor:

```python
backed = artifact.open()
```

The returned object contains the `.connection` and `h5py.File` or `zarr.Group` in `.storage`

```python
backed
```

```python
backed.storage
```

```python tags=["hide-cell"]
# `.lance` folders use a virtual key, so they live in `.lamindb` and block instance deletion.
ln.Artifact.filter(suffix=".lance").delete(permanent=True)
```

```bash tags=["hide-cell"]
lamin delete --force test-arrays
```
