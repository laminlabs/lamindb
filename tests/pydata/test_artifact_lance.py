"""LanceDB table artifacts."""

import shutil
from pathlib import Path
from types import SimpleNamespace
from typing import cast

import lamindb as ln
import pandas as pd
import pytest

lancedb = pytest.importorskip("lancedb")


def _cells(names: list[str | None]) -> pd.DataFrame:
    return pd.DataFrame(
        {
            "cell_type": names,
            "n_genes": list(range(len(names))),
        }
    )


def test_lance_table_roundtrip_filter_schema_and_versions(tmp_path: Path):
    df = _cells(["T cell", None, "B cell"])
    artifact = ln.Artifact.from_dataframe(df, key="lance/cells.lance").save()
    other = None
    revised = None
    collection = None
    schema = None
    feature = None
    from_path = None
    try:
        assert artifact.suffix == ".lance"
        assert artifact.key == "lance/cells.lance"
        assert artifact.otype == "DataFrame"
        assert artifact.kind == "dataset"
        assert artifact.n_observations == 3
        assert artifact._single_path_across_versions is True
        assert artifact.path.name == f"{artifact.stem_uid}.lance"
        assert artifact.path.is_dir()

        stored = ln.Artifact.get(artifact.uid)
        loaded = cast(pd.DataFrame, stored.load())
        assert list(loaded["n_genes"]) == [0, 1, 2]
        with pytest.raises(ValueError, match="lance.open"):
            artifact.open()
        assert repr(artifact.via) == "ViaAccessor(lance/cells.lance)"
        assert repr(artifact.via.lance) == "LanceAccessor(lance/cells.lance)"
        table = artifact.via.lance.open()
        filtered = (
            table.search()
            .where("cell_type IS NOT NULL", prefilter=True)
            .limit(5)
            .to_pandas()
        )
        assert set(filtered["cell_type"]) == {"T cell", "B cell"}

        copied = tmp_path / "copied.lance"
        shutil.copytree(artifact.path, copied)
        with pytest.raises(ValueError, match="from_lance"):
            ln.Artifact.from_dataframe(copied, key="lance/copied.lance")
        with pytest.raises(ValueError, match=r"\.lance"):
            ln.Artifact.from_lance(df)
        from_path = ln.Artifact.from_lance(
            copied, key="lance/copied.lance", skip_hash_lookup=True
        ).save()
        assert from_path.uid != artifact.uid
        assert from_path.suffix == ".lance"
        assert from_path.n_observations == 3
        table = from_path.via.lance.open()
        assert table.count_rows() == 3
        from lamindb.core.storage._lance import lance_version

        assert lance_version(from_path) == int(table.version)
        stored_path = ln.Artifact.get(from_path.uid)
        with pytest.raises(ValueError, match="lance.open"):
            stored_path.load()

        feature = ln.Feature(name="lance_schema_feature", dtype=str).save()
        schema = ln.Schema(features=[feature], suffix=".lance").save()
        assert schema.suffix == ".lance"

        previous_path = artifact.path
        revised = ln.Artifact.from_dataframe(
            _cells(["NK cell", "T cell"]), key="lance/cells.lance"
        ).save()
        artifact.refresh_from_db()
        assert revised.path == previous_path
        assert revised.n_observations == 2
        assert revised._single_path_across_versions is True
        assert artifact._single_path_across_versions is True
        assert not artifact.is_latest
        assert revised.via.lance.open().count_rows() == 2
        with pytest.raises(ValueError, match="overwritten"):
            artifact.open()

        other = ln.Artifact.from_dataframe(
            _cells(["B cell"]), key="lance/other.lance"
        ).save()
        collection = ln.Collection([revised, other], key="lance/release").save()
        with pytest.raises(ValueError, match="separate tables"):
            collection.open()
        assert revised.via.lance.open().count_rows() == 2
        assert other.via.lance.open().count_rows() == 1
    finally:
        if collection is not None:
            collection.delete(permanent=True)
        for record in (from_path, revised, other, artifact, schema, feature):
            if record is not None:
                record.delete(permanent=True)


def test_lance_add_keeps_one_directory_and_pins_versions():
    artifact = ln.Artifact.from_dataframe(
        _cells(["T cell"]), key="lance/append.lance"
    ).save()
    revised = None
    try:
        revised = artifact.via.lance.add(_cells(["B cell"]))
        artifact.refresh_from_db()

        assert revised.path == artifact.path
        assert revised.otype == "DataFrame"
        assert revised.is_latest
        assert not artifact.is_latest
        assert revised.n_observations == 2
        assert artifact._single_path_across_versions
        assert revised._single_path_across_versions
        assert artifact.via.lance.open().count_rows() == 1
        assert revised.via.lance.open().count_rows() == 2
        with pytest.raises(ValueError, match="overwritten"):
            artifact.open()

        again = revised.via.lance.add(_cells(["NK cell"]))
        revised.refresh_from_db()
        assert again.path == revised.path
        assert again.via.lance.open().count_rows() == 3
        assert revised.via.lance.open().count_rows() == 2
        again.delete(permanent=True)
        revised = None
    finally:
        # The latest version owns the shared directory and deletes the family.
        if revised is not None:
            revised.delete(permanent=True)
        elif artifact is not None:
            artifact.delete(permanent=True)


def test_lance_add_columns_pins_the_previous_schema():
    artifact = ln.Artifact.from_dataframe(
        _cells(["T cell"]), key="lance/columns.lance"
    ).save()
    revised = None
    try:
        revised = artifact.via.lance.add_columns({"score": "n_genes * 2"})
        artifact.refresh_from_db()

        assert revised.path == artifact.path
        assert revised.is_latest
        assert not artifact.is_latest
        assert revised.n_observations == 1
        previous = artifact.via.lance.open().to_arrow()
        current = revised.via.lance.open().to_arrow()
        assert "score" not in previous.column_names
        assert current.column("score").to_pylist() == [0]
    finally:
        if revised is not None:
            revised.delete(permanent=True)
        elif artifact is not None:
            artifact.delete(permanent=True)


def test_lance_open_and_add_reject_bad_calls_and_pin_missing_version():
    from lamindb.core.storage._lance import LANCE_VERSION_AUX_KEY, lance_version

    parquet = ln.Artifact.from_dataframe(
        _cells(["parquet"]), key="lance/not-lance.parquet"
    ).save()
    try:
        with pytest.raises(ValueError, match="artifact.via.lance"):
            parquet.via.lance.open()
        with pytest.raises(ValueError, match="artifact.via.lance"):
            parquet.via.lance.add(_cells(["B cell"]))
    finally:
        parquet.delete(permanent=True)

    unsaved = ln.Artifact.from_dataframe(
        _cells(["unsaved-lance"]),
        key="lance/unsaved.lance",
        skip_hash_lookup=True,
    )
    with pytest.raises(ValueError, match="Save the artifact"):
        unsaved.via.lance.add(_cells(["B cell"]))

    artifact = ln.Artifact.from_dataframe(
        _cells(["unpinned"]), key="lance/unpinned.lance"
    ).save()
    revised = None
    try:
        aux = dict(artifact._aux or {})
        aux.pop(LANCE_VERSION_AUX_KEY, None)
        artifact._aux = aux
        artifact.save()
        assert lance_version(artifact) is None

        revised = artifact.via.lance.add(_cells(["B cell"]))
        artifact.refresh_from_db()
        pinned = lance_version(artifact)
        assert pinned is not None
        assert pinned != lance_version(revised)
        assert artifact.via.lance.open().count_rows() == 1
        assert revised.via.lance.open(version=pinned).count_rows() == 1
        with pytest.raises(ValueError, match="latest"):
            artifact.via.lance.add(_cells(["NK cell"]))
    finally:
        if revised is not None:
            revised.delete(permanent=True)
        elif artifact is not None:
            artifact.delete(permanent=True)


def test_lance_property_is_deprecated():
    artifact = ln.Artifact.from_dataframe(
        _cells(["T cell"]), key="lance/deprecated-alias.lance"
    ).save()
    try:
        with pytest.warns(DeprecationWarning, match="Use via.lance instead of lance"):
            assert artifact.lance.open().count_rows() == 1
        assert repr(artifact.via.lance) == "LanceAccessor(lance/deprecated-alias.lance)"
    finally:
        artifact.delete(permanent=True)


def test_lance_suffix_from_format_dict():
    from lamindb.core.storage.objects import infer_suffix

    frame = _cells(["T cell"])
    assert infer_suffix(frame, format={"suffix": ".lance"}) == ".lance"
    assert infer_suffix(frame, format=".lance") == ".lance"
    assert infer_suffix(frame, format={"suffix": ".csv"}) == ".csv"


def test_lance_from_polars_frame_and_lazyframe():
    pl = pytest.importorskip("polars")
    frame = pl.DataFrame({"cell_type": ["T cell", None], "n_genes": [1, 2]})
    eager = ln.Artifact.from_dataframe(frame, key="lance/polars.lance").save()
    lazy = ln.Artifact.from_dataframe(frame.lazy(), key="lance/lazy.lance").save()
    try:
        assert eager.n_observations == 2
        assert lazy.n_observations == 2
        assert eager.via.lance.open().count_rows() == 2
        assert lazy.via.lance.open().count_rows() == 2
    finally:
        lazy.delete(permanent=True)
        eager.delete(permanent=True)


def test_lance_storage_options_from_s3_filesystem():
    from lamindb.core.storage._lance import lance_storage_options

    anon = ln.UPath(
        "s3://bucket/table.lance?endpoint_url=http://localhost:9000/s3", anon=True
    )
    anon_options = lance_storage_options(anon)
    assert anon_options["aws_endpoint"] == "http://localhost:9000/s3"
    assert anon_options["aws_virtual_hosted_style_request"] == "false"
    assert anon_options["allow_http"] == "true"
    assert anon_options["skip_signature"] == "true"

    keyed = ln.UPath(
        "s3://bucket/table.lance?endpoint_url=https://localhost:9000/s3",
        key="AKIA",
        secret="session-secret",  # noqa: S106
        token="session-token",  # noqa: S106
    )
    keyed_options = lance_storage_options(keyed)
    assert keyed_options["aws_access_key_id"] == "AKIA"
    assert keyed_options["aws_secret_access_key"] == "session-secret"  # noqa: S105
    assert keyed_options["aws_session_token"] == "session-token"  # noqa: S105
    assert keyed_options["aws_endpoint"] == "https://localhost:9000/s3"
    assert "allow_http" not in keyed_options
    assert "skip_signature" not in keyed_options

    assert lance_storage_options(ln.UPath("table.lance")) is None


def test_lance_storage_options_snapshots_refreshable_credentials(monkeypatch):
    from lamindb.core.storage._lance import lance_storage_options

    def provider():
        return {
            "aws_access_key_id": "AKIA",
            "aws_secret_access_key": "secret",
            "aws_session_token": "token",
        }, 123

    monkeypatch.setattr(
        "lamindb.core.storage._polars_lazy_df._polars_options",
        lambda path: {
            "storage_options": {"aws_region": "us-east-1"},
            "credential_provider": provider,
        },
    )
    options = lance_storage_options(SimpleNamespace(protocol="s3"))
    assert options == {
        "aws_region": "us-east-1",
        "aws_access_key_id": "AKIA",
        "aws_secret_access_key": "secret",
        "aws_session_token": "token",
    }


def test_open_lance_table_passes_s3_storage_options(monkeypatch):
    from lamindb.core.storage._lance import open_lance_table

    captured: dict = {}

    class FakeDatabase:
        def open_table(self, name):
            captured["name"] = name
            return "table"

    def connect(uri, **kwargs):
        captured["uri"] = uri
        captured["kwargs"] = kwargs
        return FakeDatabase()

    monkeypatch.setattr(lancedb, "connect", connect)
    monkeypatch.setattr(
        "lamindb.core.storage._lance.lance_storage_options",
        lambda path: {"aws_access_key_id": "AKIA"},
    )
    path = SimpleNamespace(
        parent=SimpleNamespace(as_posix=lambda: "s3://bucket/prefix"),
        stem="cells",
    )
    assert open_lance_table(path) == "table"
    assert captured == {
        "uri": "s3://bucket/prefix",
        "kwargs": {"storage_options": {"aws_access_key_id": "AKIA"}},
        "name": "cells",
    }


def test_record_current_lance_version_keeps_an_existing_pin(monkeypatch):
    from lamindb.core.storage._lance import (
        lance_version,
        record_current_lance_version,
        set_lance_version,
    )

    artifact = SimpleNamespace(_aux=None)
    set_lance_version(artifact, 4)

    def fail(path):
        raise AssertionError("pinned artifacts do not reopen the table")

    monkeypatch.setattr("lamindb.core.storage._lance.open_lance_table", fail)
    record_current_lance_version(artifact)
    assert lance_version(artifact) == 4


def _stored_inodes(root: Path) -> dict[str, int]:
    """Inodes of stored Lance files, excluding the mutable latest-version pointer."""
    root = Path(root)
    mutable = {"_versions/latest_version_hint.json", "_latest.manifest"}
    return {
        file.relative_to(root).as_posix(): file.stat().st_ino
        for file in root.rglob("*")
        if file.is_file() and file.relative_to(root).as_posix() not in mutable
    }


@pytest.mark.parametrize("v2_manifests", [True, False])
def test_lance_save_keeps_fragments_and_pins_manifest_hash(
    tmp_path: Path, v2_manifests: bool
):
    from lamindb.core.storage._lance import (
        _copy_lance_file,
        continues_lance_dataset,
        lance_manifest_path,
        lance_version,
    )
    from lamindb_setup.core.hashing import hash_file

    local = tmp_path / "cells.lance"
    database = lancedb.connect(
        tmp_path.as_posix(),
        storage_options={
            "new_table_enable_v2_manifest_paths": str(v2_manifests).lower()
        },
    )
    table = database.create_table("cells", _cells(["T cell"]))
    key = f"lance/incremental-{v2_manifests}.lance"
    artifact = ln.Artifact(local, key=key).save()
    revised = None
    try:
        same = ln.Artifact(local, key=key).save()
        assert same.uid == artifact.uid

        stored = Path(artifact.path)
        marker = stored / "remote-only.bin"
        marker.write_bytes(b"remote-only")
        before = _stored_inodes(stored)

        table.add(_cells(["B cell"]), mode="append")
        local_version = int(table.version)
        del table
        del database
        revised = ln.Artifact(local, key=key).save()
        artifact.refresh_from_db()

        after = _stored_inodes(stored)
        for relative, inode in before.items():
            assert after[relative] == inode
        assert marker.read_bytes() == b"remote-only"
        assert not list(stored.rglob("*.tmp"))
        assert lance_version(revised) == local_version
        assert lance_version(artifact) != lance_version(revised)
        assert artifact.via.lance.open().count_rows() == 1
        assert revised.via.lance.open().count_rows() == 2

        manifest = lance_manifest_path(stored, lance_version(artifact))
        _, digest, _ = hash_file(Path(manifest))
        assert artifact.hash == digest
        hint = (stored / "_versions" / "latest_version_hint.json").read_text()
        assert f'"version":{lance_version(revised)}' in hint.replace(" ", "")
        with pytest.raises(FileNotFoundError):
            lance_manifest_path(stored, 999)

        occupied = tmp_path / "occupied"
        occupied.write_text("not a lance directory")
        assert continues_lance_dataset(local, occupied) is False
        other = tmp_path / "other.lance"
        (other / "_versions").mkdir(parents=True)
        (other / "_versions" / "1.manifest").write_bytes(b"other-table")
        assert continues_lance_dataset(local, other) is False

        uploaded: dict[str, bytes] = {}

        class CloudFile:
            def upload_from(
                self, source, create_folder=False, print_progress=True, **kwargs
            ):
                uploaded["body"] = Path(source).read_bytes()
                uploaded["print_progress"] = print_progress

        hint_file = stored / "_versions" / "latest_version_hint.json"
        _copy_lance_file(hint_file, CloudFile(), overwrite=False, print_progress=False)
        assert uploaded["body"] == hint_file.read_bytes()
        assert uploaded["print_progress"] is False
    finally:
        if revised is not None:
            revised.delete(permanent=True)
        elif artifact is not None:
            artifact.delete(permanent=True)


def test_lance_save_of_older_copy_keeps_remote_fragment(tmp_path: Path):
    from lamin_cli._save import save as lamin_save

    local = tmp_path / "older.lance"
    database = lancedb.connect(tmp_path.as_posix())
    database.create_table("older", _cells(["T cell"]))
    del database
    key = "lance/older-copy.lance"
    artifact = ln.Artifact(local, key=key).save()
    revised = None
    try:
        stored = Path(artifact.path)
        before = {
            path.relative_to(stored).as_posix()
            for path in stored.rglob("*")
            if path.is_file()
        }
        revised = artifact.via.lance.add(_cells(["B cell"]))
        artifact.refresh_from_db()
        remote_only = {
            path.relative_to(stored).as_posix()
            for path in stored.rglob("*")
            if path.is_file()
        } - before
        remote_only = {path for path in remote_only if path.startswith("data/")}
        assert remote_only
        assert all(not (local / relative).exists() for relative in remote_only)
        from lamindb.core.storage._lance import store_lance_directory

        store_lance_directory(local, stored, print_progress=False)

        versions = ln.Artifact.filter(key=key).count()
        assert lamin_save(local, key=key) is None
        assert ln.Artifact.filter(key=key).count() == versions
        for relative in remote_only:
            assert (stored / relative).is_file()
        assert artifact.via.lance.open().count_rows() == 1
        assert revised.via.lance.open().count_rows() == 2
    finally:
        if revised is not None:
            revised.delete(permanent=True)
        elif artifact is not None:
            artifact.delete(permanent=True)


def test_import_lancedb_missing_extra(monkeypatch):
    import builtins

    from lamindb.core.storage._lance import import_lancedb

    real_import = builtins.__import__

    def guarded_import(name, *args, **kwargs):
        if name == "lancedb" or name.startswith("lancedb."):
            raise ImportError("No module named 'lancedb'")
        return real_import(name, *args, **kwargs)

    monkeypatch.setattr(builtins, "__import__", guarded_import)
    with pytest.raises(ImportError, match=r"lamindb\[lance\]") as exc_info:
        import_lancedb()
    assert isinstance(exc_info.value.__cause__, ImportError)
