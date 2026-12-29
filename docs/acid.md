---
execute_via: python
---

# Will data & metadata stay in sync?

Yes. Transactions within Python across data & metadata are [ACID](https://en.wikipedia.org/wiki/ACID).

Because LaminDB manages a hybrid architecture—a relational database for metadata and object storage (like AWS S3) for actual file data—it uses a **two-phase commit** mechanism to guarantee that the database and storage never permanently diverge.

## How LaminDB achieves ACID

- **Atomicity:** Under normal operation, a file upload and its corresponding metadata registration succeed or fail together. If a standard error occurs (e.g., network failure or permission denied), the operation is cleanly rolled back, leaving no trace in the database or storage.
- **Consistency:** The storage state and the database state are never allowed to permanently diverge, even in the event of a hard crash (e.g., power loss). If the process is externally killed mid-upload, an internal flag ensures the database knows the file is incomplete, preventing users from querying corrupted data.
- **Isolation:** Metadata transactions inherit the strong isolation levels of the underlying relational database (e.g., PostgreSQL). Concurrent writers are safely managed by the database's native concurrency controls.
- **Durability:** Once a transaction is committed, the metadata is persisted in the relational DB and the file is safely written to storage.

### The Two-Phase Commit mechanism

To prevent dangling metadata or orphaned files, LaminDB executes a save operation in three steps:

1. **Phase 1:** LaminDB writes the metadata to the database with `so` set, so `_storage_ongoing` is true.
2. **Phase 2:** The actual file bytes are uploaded to storage.
3. **Phase 3:** LaminDB removes `so`, so `_storage_ongoing` is false.

If an upload process is externally killed during Phase 2, `so` stays set and `_storage_ongoing` remains true. This is visible in the UI, and the system knows the data is incomplete. To complete the artifact, upload its file again with `ln.Artifact("./myfile.csv", key="myfile.csv", recover_upload=True).save()`, or load it with `artifact = ln.Artifact.get(uid)` and call `artifact.replace("./myfile.csv")` and `artifact.save()`. Only `replace()` accepts other content. Calling `save()` on a loaded artifact without `replace()` uploads nothing.

`artifact.replace()` followed by `artifact.save()` goes through the same phases. If the database refuses the new metadata in Phase 1, the published file is not touched. If the upload fails in Phase 2, LaminDB puts back the previous metadata and the previous content. The artifact stays marked as incomplete if LaminDB cannot confirm that the previous content is in place, for example because the process was killed, or because cloud storage returned an error although it may have stored the new file. It also stays incomplete if the database fails in Phase 3, after the new file is stored, or while LaminDB undoes a failed upload. If the process is still running, call `save()` again on the same object. Otherwise, complete the artifact as described above.

All versions of a folder share one storage path by default, as do versions of a file that is stored under its key. If saving a new version there is interrupted, or the database fails after the upload, the new version stays incomplete. The older version stays published although its files may be missing or may already be the new ones.

If you call `save()` inside your own database transaction, a database error after the upload has the same effect as a killed process: the rollback restores the metadata but not the stored file. To complete the artifact, call `save()` again on the same object.

If a second process replaces an artifact while the first is still uploading it, the second takes over and `save()` fails in the first. If the first process may have overwritten the new content, it marks the artifact as incomplete again. It cannot do so if it is killed after it wrote its file. The artifact then stays published with the wrong content.

When LaminDB overwrites a local file or any folder, it keeps the previous content next to it as `.<id>.backup` until the upload is done. Appending to a Lance dataset needs no backup, and a folder that the credentials cannot read is overwritten without one. A killed process can leave a backup behind. Pressing Ctrl+C during an upload to cloud storage leaves the artifact incomplete because the transfer can continue in the background.

### ACID guarantees for collections

In tabular lakehouse formats like Iceberg or DuckLake, appending rows to a table means writing new Parquet files to storage and atomically updating a metadata file (or relational database, in DuckLake's case) to point to a new snapshot.

LaminDB uses an identical architectural pattern for dataset appends, but generalized beyond tabular data. When you call `Collection.append()`, LaminDB does not mutate existing files. Instead, it provides ACID guarantees and snapshot isolation through versioning:

1. **Artifact creation:** The new data is saved as a new `Artifact` (following the two-phase commit described above). Just like Iceberg writing a new Parquet file, the data is staged in storage.
2. **Collection versioning:** LaminDB creates a _new version_ of the `Collection` that links to the new artifact alongside the existing ones. This is the equivalent of Iceberg atomically updating its manifest to point to a new snapshot.

This architecture guarantees:

- **Atomicity:** The new collection version is only created if the new artifact is successfully stored and registered.
- **Isolation (Snapshot/Time Travel):** Concurrent readers querying the original collection version are completely unaffected by the append. The previous state of the collection remains addressable via its original version, providing the exact same "time travel" capabilities as Iceberg.

## Proving it in practice: Simulating failures

Here, we walk through different errors that can occur while saving artifacts & metadata records, and show that the LaminDB instance does not get corrupted.

Let's create a test database:

```bash
lamin init
```

We're starting by writing a simple `acid.fasta` file:

```python
import pytest
import lamindb as ln

open("acid.fasta", "w").write(">seq1\ACID\n")
```

### Simulating a failed upload within Python

Let's try to save an artifact to a storage location without permission.

```python
artifact = ln.Artifact("acid.fasta", key="acid.fasta")
```

To simulate an unauthorized storage location, we temporarily override the default storage root:

```python
ln.settings.storage._root = ln.UPath("s3://nf-core-awsmegatests")
```

This raises an exception, and because the transaction is atomic, nothing gets saved to the database:

```python
with pytest.raises(PermissionError) as error:
    artifact.save()
print(error.exconly())
assert not ln.Artifact.filter(key="acid.fasta").exists()
```

### Atomicity during bulk creation

Atomicity is guaranteed at the _individual artifact_ level. If a list of data objects is passed to `ln.save()` and the upload of one of these data objects fails, the successful uploads up to that point are maintained, and a `RuntimeError` reports them. Writes that need no upload are completed before the first upload and are also maintained: records other than artifacts, metadata edits to existing artifacts, and files registered in place. If you called `ln.save()` inside your own transaction, rolling it back undoes all of these database writes but not the files written to storage.

If the failure happens before any uploads begin (e.g., due to a validation error), no artifact is saved:

```python
artifacts = [artifact, "this is not a record"]

with pytest.raises(Exception) as error:
    ln.save(artifacts)
print(error.exconly())
assert not ln.Artifact.filter(key="acid.fasta").exists()
```

### Simulating an externally aborted upload

Let's restore the storage location in the `./storage` folder:

```python
ln.settings.storage._root = ln.UPath("./acid/storage").absolute()
```

The save operation works:

```python
artifact.save()
```

Now, we simulate an upload that was killed mid-flight by recording a writer token in `so` and deleting the stored file:

```python
# The stored file is gone, as it is after a killed upload.
# Persist the token on the row through the record save.
artifact._assign_storage_ongoing()
artifact.path.unlink()
super(ln.Artifact, artifact).save()
assert artifact._storage_ongoing
```

Because the system knows the upload is incomplete, pass `recover_upload=True` to take over that row and re-run the save:

```python
artifact = ln.Artifact("acid.fasta", key="acid.fasta", recover_upload=True).save()
```

A few checks:

```python
assert ln.Artifact.filter(key="acid.fasta").exists()
assert not artifact._storage_ongoing
assert artifact._aux is None
```
