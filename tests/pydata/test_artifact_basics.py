"""Artifact tests."""

# ruff: noqa: F811

import shutil
import sys
from pathlib import Path, PurePosixPath
from types import ModuleType, SimpleNamespace
from unittest.mock import patch
from uuid import uuid4

import anndata as ad
import h5py
import lamindb as ln
import lamindb_setup
import mudata as md
import pandas as pd
import pytest
import zarr
from _dataset_fixtures import (  # noqa
    get_mini_csv,
    get_small_adata,
    get_small_mdata,
    get_small_sdata,
)
from django.db import transaction
from lamindb.core.loaders import load_fcs, load_to_memory, load_tsv
from lamindb.core.storage.paths import (
    AUTO_KEY_PREFIX,
    _cache_key_from_artifact_storage,
    _replace_cache,
    auto_storage_key_from_artifact_uid,
    check_path_is_child_of_root,
    delete_storage,
)
from lamindb.errors import (
    IntegrityError,
    InvalidArgument,
)
from lamindb.models.artifact import (
    data_is_scversedatastructure,
    get_relative_path_to_directory,
    process_data,
)
from lamindb_setup.core.hashing import hash_file
from lamindb_setup.core.upath import (
    CloudPath,
    LocalPathClasses,
    UPath,
)

# how do we properly abstract out the default storage variable?
# currently, we're only mocking it through `storage` as set in conftest.py

ln.settings.verbosity = "success"


@pytest.fixture
def data(request):
    if request.param == "get_small_adata":
        return request.getfixturevalue("get_small_adata")
    else:
        return request.param


# -------------------------------------------------------------------------------------
# Basic construction
# -------------------------------------------------------------------------------------


def test_path_init_existing_artifact():
    # any artifact on s3 fits this test
    artifact = ln.Artifact.connect("laminlabs/lamindata").get("cGi8QjXNQQfZzL4n")
    assert artifact is not None

    artifact_transfer = ln.Artifact(artifact.path)
    assert artifact_transfer.uid == artifact.uid
    assert artifact_transfer._state.db == "laminlabs/lamindata"

    artifact_transfer.save()
    assert artifact_transfer._state.db == "default"
    # repeated init pulls the transfered artifact from the current instance
    artifact_transfer = ln.Artifact(artifact.path)
    assert artifact_transfer.uid == artifact.uid
    assert artifact_transfer._state.db == "default"

    storage = artifact_transfer.storage
    assert storage.instance_uid != ln.settings.instance_uid

    artifact_transfer.delete(permanent=True, storage=False)
    storage.delete()


def test_delete_permanently_from_trash_folder(tmp_path):
    folder_path = tmp_path / "folder-overwrite-versions"
    folder_path.mkdir()
    (folder_path / "v1.txt").write_text("v1")
    key = f"{tmp_path.name}/folder-overwrite-versions"

    artifact = ln.Artifact(folder_path, key=key).save()
    assert artifact._single_path_across_versions

    # First soft-delete (move to trash), then delete permanently.
    artifact.delete()
    artifact.refresh_from_db()
    assert artifact.branch_id == -1

    with patch("builtins.input", return_value="y"):
        artifact.delete()

    assert ln.Artifact.objects.filter(uid__startswith=artifact.stem_uid).count() == 0


def test_delete_permanently_skips_storage_if_db_delete_is_noop():
    # PostgreSQL RLS can return from DELETE without error while deleting 0 rows.
    artifact = ln.Artifact(".gitignore", key="test-rls-noop-delete").save()
    path = artifact.path
    assert path.exists()

    with patch(
        "lamindb.models.artifact._delete_skip_storage",
        return_value=False,
    ):
        artifact.delete(permanent=True)

    assert path.exists()
    assert ln.Artifact.filter(uid=artifact.uid).one() == artifact

    artifact.delete(permanent=True)
    assert not path.exists()


def test_delete_skip_storage_restores_pk_when_db_delete_is_noop():
    # Django clears instance.pk even when DELETE removes 0 rows (e.g. RLS).
    artifact = ln.Artifact(".gitignore", key="test-rls-preserve-pk").save()
    original_pk = artifact.pk

    def clear_pk_and_report_zero(self, *args, **kwargs):
        self.pk = None
        return (0, {self._meta.label: 0})

    from django.db.models import Model
    from lamindb.models.artifact import _delete_skip_storage

    with patch.object(Model, "delete", clear_pk_and_report_zero):
        assert _delete_skip_storage(artifact) is False

    assert artifact.pk == original_pk
    artifact.delete(permanent=True)


def test_delete_permanently_skips_storage_if_version_db_delete_fails(tmp_path):
    folder_path = tmp_path / "folder-rls-noop-delete"
    folder_path.mkdir()
    (folder_path / "v1.txt").write_text("v1")
    key = f"{tmp_path.name}/folder-rls-noop-delete"

    artifact = ln.Artifact(folder_path, key=key).save()
    assert artifact._single_path_across_versions
    path = artifact.path
    assert path.exists()

    with patch(
        "lamindb.models.artifact._delete_skip_storage",
        return_value=False,
    ):
        artifact.delete(permanent=True)

    assert path.exists()
    assert ln.Artifact.filter(uid=artifact.uid).one() == artifact

    artifact.delete(permanent=True)
    assert not path.exists()


def test_delete_skip_storage_restores_pk_when_delete_returns_nothing():
    artifact = ln.Artifact(".gitignore", key="test-rls-delete-none").save()
    original_pk = artifact.pk

    def clear_pk_and_return_none(self, *args, **kwargs):
        self.pk = None
        return None

    from django.db.models import Model
    from lamindb.models.artifact import _delete_skip_storage

    with patch.object(Model, "delete", clear_pk_and_return_none):
        assert _delete_skip_storage(artifact) is False

    assert artifact.pk == original_pk
    artifact.delete(permanent=True)


def test_create_from_dataframe(example_dataframe: pd.DataFrame):
    df = example_dataframe
    artifact = ln.Artifact.from_dataframe(df, description="test1")
    assert artifact.description == "test1"
    assert artifact.key is None
    assert artifact.otype == "DataFrame"
    assert artifact.kind == "dataset"
    assert artifact.n_observations == 2
    assert hasattr(artifact, "_local_filepath")
    artifact.key = "my-test-dataset"  # try changing key
    with pytest.raises(ln.errors.InvalidArgument) as error:
        artifact.save()
    assert (
        error.exconly()
        == "lamindb.errors.InvalidArgument: The suffix '' of the provided key is incorrect, it should be '.parquet'."
    )
    artifact.key = None  # restore
    artifact.suffix = ".whatever"  # changing suffix before first save is invalid
    with pytest.raises(
        ln.errors.InvalidArgument,
        match="Cannot update the suffix of an artifact before it is saved.",
    ):
        artifact.save()
    artifact.suffix = ".parquet"
    artifact.save()
    # check that the local filepath has been cleared
    assert not hasattr(artifact, "_local_filepath")
    del artifact

    # now get an artifact from the database
    artifact = ln.Artifact.get(description="test1")
    parquet_path = artifact.path
    assert parquet_path.exists()
    assert parquet_path.suffix == ".parquet"
    # test cancelling the move
    artifact.suffix = ".whatever"
    with patch("builtins.input", return_value="n"):
        assert artifact.save() is None
    assert parquet_path.exists()

    artifact = ln.Artifact.get(description="test1")
    assert artifact.suffix == ".parquet"
    artifact.suffix = ".whatever"
    with patch("builtins.input", return_value="y"):
        artifact.save()
    assert artifact.suffix == ".whatever"
    whatever_path = artifact.path
    assert whatever_path.exists()
    assert whatever_path.suffix == ".whatever"
    assert not parquet_path.exists()
    artifact.suffix = ".parquet"
    with patch("builtins.input", return_value="y"):
        artifact.save()
    assert artifact.suffix == ".parquet"
    parquet_path_restored = artifact.path
    assert parquet_path_restored.exists()
    assert parquet_path_restored.suffix == ".parquet"
    assert not whatever_path.exists()

    # coming from `key is None` that setting a key with different suffix is not allowed
    artifact.key = "my-test-dataset.suffix"
    with pytest.raises(ln.errors.InvalidArgument) as error:
        artifact.save()
    assert (
        error.exconly()
        == "lamindb.errors.InvalidArgument: The suffix '.suffix' of the provided key is incorrect, it should be '.parquet'."
    )

    # coming from `key is None` test with no suffix
    artifact.key = "my-test-dataset"
    with pytest.raises(ln.errors.InvalidArgument) as error:
        artifact.save()
    assert (
        error.exconly()
        == "lamindb.errors.InvalidArgument: The suffix '' of the provided key is incorrect, it should be '.parquet'."
    )

    # virtual key and suffix can now be updated together
    artifact.key = "my-test-dataset"
    artifact.suffix = ""
    with patch("builtins.input", return_value="y"):
        artifact.save()
    assert artifact.suffix == ""
    assert artifact.key == "my-test-dataset"

    # changing the suffix updates the key suffix as well
    artifact.suffix = ".parquet"
    with patch("builtins.input", return_value="y"):
        artifact.save()
    assert artifact.key == "my-test-dataset.parquet"

    # coming from a .parquet key, test changing the key to no suffix
    artifact.key = "my-test-dataset"
    with pytest.raises(ln.errors.InvalidArgument) as error:
        artifact.save()
    assert (
        error.exconly()
        == "lamindb.errors.InvalidArgument: The suffix '' of the provided key is incorrect, it should be '.parquet'."
    )

    artifact.delete(permanent=True)

    # test from_dataframe with a path
    path = Path("test_df_from_path.parquet")
    try:
        example_dataframe.to_parquet(path)
        for path_input in [path, str(path)]:
            artifact = ln.Artifact.from_dataframe(
                path_input, description="test from path"
            )
            assert artifact.description == "test from path"
            assert artifact.otype == "DataFrame"
            assert artifact.kind == "dataset"
            assert artifact.n_observations == 2
            artifact.save()
            artifact.delete(permanent=True)
    finally:
        path.unlink(missing_ok=True)


def test_invalid_key_on_artifact_save():
    artifact = ln.Artifact.from_dataframe(
        pd.DataFrame({"a": [1]}), key="check-key-ok.parquet"
    ).save()
    try:
        artifact.key = "a/../b"
        with pytest.raises(ValueError):
            artifact.save()
    finally:
        artifact.delete(permanent=True)


def test_dataframe_validate_suffix(example_dataframe: pd.DataFrame):
    df = example_dataframe
    artifact = ln.Artifact.from_dataframe(df, key="test_.parquet")
    assert artifact.suffix == ".parquet"
    csv_artifact = ln.Artifact.from_dataframe(df, key="test_.csv")
    assert csv_artifact.suffix == ".csv"
    csv_artifact._local_filepath.unlink(missing_ok=True)

    with pytest.raises(ln.errors.InvalidArgument) as error:
        artifact = ln.Artifact.from_dataframe(df, key="test_.def")
    assert (
        error.exconly().partition(",")[0]
        == "lamindb.errors.InvalidArgument: The passed key's suffix '.def' must match the passed path's suffix '.parquet'."
    )


def test_create_from_parquet_file_default_constructor(
    example_dataframe: pd.DataFrame, ccaplog: pytest.LogCaptureFixture
):
    path = "test_df.parquet"
    example_dataframe.to_parquet(path)
    ln.Artifact(path, key=path)
    assert "data is a DataFrame, please use .from_dataframe()" in ccaplog.text
    Path(path).unlink()


def test_create_from_anndata(get_small_adata, adata_file, example_dataframe):
    with pytest.raises(ValueError) as error:
        ln.Artifact.from_anndata(example_dataframe, description="test1")
    assert (
        "data has to be an AnnData object or a path to AnnData-like" in error.exconly()
    )

    for i, _a in enumerate([get_small_adata, adata_file]):
        artifact = ln.Artifact.from_anndata(_a, description="test1")
        assert artifact.description == "test1"
        assert artifact.key is None
        assert artifact.otype == "AnnData"
        assert artifact.kind == "dataset"
        assert artifact.n_observations == 2
        if i == 0:
            assert hasattr(artifact, "_local_filepath")
            artifact.save()
            # check that the local filepath has been cleared
            assert not hasattr(artifact, "_local_filepath")
            artifact.delete(permanent=True)


def test_from_anndata_uses_h5ad_kwargs(get_small_adata):
    artifact = ln.Artifact.from_anndata(
        get_small_adata,
        key="test_kwargs.h5ad",
        h5ad_kwargs={"compression": "gzip"},
    )

    local_path = artifact._local_filepath
    with h5py.File(local_path, mode="r") as store:
        assert store["X"].compression == "gzip"

    local_path.unlink(missing_ok=True)


def test_from_anndata_uses_zarr_kwargs(get_small_adata):
    chunks = (1, get_small_adata.n_vars)
    artifact = ln.Artifact.from_anndata(
        get_small_adata,
        key="test_kwargs.zarr",
        format="zarr",
        zarr_kwargs={"chunks": chunks},
    )

    local_path = artifact._local_filepath
    assert zarr.open(local_path, mode="r")["X"].chunks == chunks

    shutil.rmtree(local_path)


def test_from_anndata_validate_suffix(get_small_adata):
    artifact = ln.Artifact.from_anndata(get_small_adata, key="test_.h5ad")
    assert artifact.suffix == ".h5ad"
    artifact = ln.Artifact.from_anndata(
        get_small_adata, format="h5ad", key="test_.h5ad"
    )
    assert artifact.suffix == ".h5ad"
    artifact = ln.Artifact.from_anndata(get_small_adata, key="test_.zarr")
    assert artifact.suffix == ".zarr"

    with pytest.raises(ValueError) as error:
        artifact = ln.Artifact.from_anndata(get_small_adata, key="test_.def")
    assert (
        error.exconly().partition(",")[0]
        == "ValueError: Error when specifying AnnData storage format"
    )

    with pytest.raises(InvalidArgument) as error:
        artifact = ln.Artifact.from_anndata(get_small_adata, key="test_")
    assert (
        error.exconly().partition(",")[0]
        == "lamindb.errors.InvalidArgument: The passed key's suffix '' must match the passed path's suffix '.h5ad'."
    )


def test_create_from_mudata(get_small_mdata, mudata_file, adata_file, ccaplog):
    with pytest.raises(ValueError) as error:
        ln.Artifact.from_mudata(adata_file, description="test1")
    assert "data has to be a MuData object or a path to MuData-like" in error.exconly()

    for m in [get_small_mdata, mudata_file]:
        af = ln.Artifact(m, description="test1")
        assert af.description == "test1"
        assert af.key is None
        assert af.otype == "MuData"
        assert af.kind is None
    assert "data is a MuData, please use .from_mudata()" in ccaplog.text
    for m in [get_small_mdata, mudata_file]:
        af = ln.Artifact.from_mudata(m, description="test1")
        assert af.description == "test1"
        assert af.key is None
        assert af.otype == "MuData"
        assert af.kind == "dataset"
        if isinstance(m, md.MuData):
            assert af.n_observations == 2


def test_create_from_spatialdata(
    get_small_sdata, spatialdata_file, adata_file, ccaplog
):
    with pytest.raises(ValueError) as error:
        ln.Artifact.from_spatialdata(adata_file, description="test1")
    assert (
        "data has to be a SpatialData object or a path to SpatialData-like"
        in error.exconly()
    )

    for s in [get_small_sdata, spatialdata_file]:
        af = ln.Artifact(s, description="test1")
        assert af.description == "test1"
        assert af.key is None
        assert af.otype == "SpatialData"
        assert af.kind is None
        # n_observations not defined
    assert "data is a SpatialData, please use .from_spatialdata()" in ccaplog.text
    for s in [get_small_sdata, spatialdata_file]:
        af = ln.Artifact.from_spatialdata(s, description="test1")
        assert af.description == "test1"
        assert af.key is None
        assert af.otype == "SpatialData"
        assert af.kind == "dataset"
        # n_observations not defined

    zarr_af = ln.Artifact.from_spatialdata(
        get_small_sdata, format="zarr", description="zarr format"
    )
    assert zarr_af.suffix == ".zarr"
    shutil.rmtree(zarr_af._local_filepath, ignore_errors=True)
    spatial_af = ln.Artifact.from_spatialdata(
        get_small_sdata,
        format="spatialdata.zarr",
        description="spatialdata.zarr format",
    )
    assert spatial_af.suffix == ".spatialdata.zarr"
    shutil.rmtree(spatial_af._local_filepath, ignore_errors=True)
    with pytest.raises(ValueError, match="SpatialData storage format"):
        ln.Artifact.from_spatialdata(get_small_sdata, format="h5ad")


@pytest.mark.parametrize(
    "data",
    ["get_small_adata"],
    indirect=True,
)
def test_create_from_anndata_in_storage(data):
    artifact = ln.Artifact.from_anndata(
        data, description="test_create_from_anndata_memory"
    )
    assert artifact.n_observations == data.n_obs
    assert artifact.otype == "AnnData"
    assert hasattr(artifact, "_local_filepath")
    artifact.save()
    # check that the local filepath has been cleared
    assert not hasattr(artifact, "_local_filepath")


# -------------------------------------------------------------------------------------
# Life cycle management
# -------------------------------------------------------------------------------------


def _virtual_key_cache(artifact):
    root = UPath("s3://bucket/core")
    return _cache_key_from_artifact_storage(artifact, SimpleNamespace(root=root)), (
        root / artifact.key
    ).path


def _assert_unpublished_upload(artifact):
    """A new version stays unpublished during upload and keeps its own cache path."""
    row = ln.Artifact.objects.get(uid=artifact.uid)
    assert not row.is_latest
    assert row._storage_ongoing
    if not (artifact._key_is_virtual and artifact.key is not None):
        return
    cache_key, key_path = _virtual_key_cache(artifact)
    assert cache_key is None
    assert cache_key != key_path
    try:
        found = ln.Artifact.get(key=artifact.key)
    except ln.Artifact.DoesNotExist:
        found = None
    assert found is None or found.uid != artifact.uid


def test_revise_recreate_artifact(
    example_dataframe: pd.DataFrame, ccaplog, monkeypatch
):
    import lamindb.models.artifact as artifact_module
    import lamindb.models.save as save_module

    uploaded: set[str] = set()
    original_upload = save_module.upload_artifact
    original_finish = artifact_module.Artifact._finish_artifact_storage

    def track_upload(artifact, *args, **kwargs):
        row = ln.Artifact.objects.filter(uid=artifact.uid).first()
        if row is not None and row._storage_ongoing and not row.is_latest:
            _assert_unpublished_upload(artifact)
            uploaded.add(artifact.uid)
        return original_upload(artifact, *args, **kwargs)

    monkeypatch.setattr(save_module, "upload_artifact", track_upload)
    df = example_dataframe
    # attempt to create a file with an invalid version
    with pytest.raises(ValueError) as error:
        artifact = ln.Artifact.from_dataframe(df, description="test", version=0)
    assert (
        error.exconly()
        == "ValueError: `version` parameter must be `None` or `str`, e.g., '0.1', '1',"
        " '2', etc."
    )

    # create a file and tag it with a version
    key = "my-test-dataset.parquet"
    artifact = ln.Artifact.from_dataframe(df, key=key, description="test", version="1")
    assert artifact.version_tag == "1"
    assert artifact.version == "1"
    assert artifact.uid.endswith("0000")
    assert artifact.path.exists()  # because of cache file already exists
    artifact.save()
    assert artifact.uid in uploaded
    assert artifact.is_latest
    assert not artifact._storage_ongoing
    assert artifact.path.exists()
    assert artifact.suffix == ".parquet"

    with pytest.raises(ValueError) as error:
        artifact_v2 = ln.Artifact.from_dataframe(df, revises=artifact, version="1")
    assert (
        error.exconly()
        == "ValueError: Please change the version tag or leave it `None`, '1' is already taken"
    )

    # create new file from old file
    df.iloc[0, 0] = 99  # mutate dataframe so that hash lookup doesn't trigger
    artifact_v2 = ln.Artifact.from_dataframe(df, revises=artifact)
    assert artifact_v2.stem_uid == artifact.stem_uid
    assert artifact_v2.uid.endswith("0001")

    def fail_upload(uploading, *args, **kwargs):
        _assert_unpublished_upload(uploading)
        raise RuntimeError("upload failed")

    original_clear = save_module.check_and_attempt_clearing

    def fail_clear(*args, **kwargs):
        return RuntimeError("cleanup failed")

    monkeypatch.setattr(save_module, "upload_artifact", fail_upload)
    monkeypatch.setattr(save_module, "check_and_attempt_clearing", fail_clear)
    with pytest.raises(RuntimeError, match="upload failed"):
        artifact_v2.save()
    # Cleanup failed, so the uid stays reserved.
    assert ln.Artifact.objects.filter(uid=artifact_v2.uid).exists()
    assert artifact_v2._storage_ongoing
    artifact.refresh_from_db()
    assert artifact.is_latest
    # Another writer does not hold this token, so the pending row stays.
    token = artifact_v2._upload_token
    other_writer = "otherone"
    artifact_v2._upload_token = other_writer
    artifact_v2._release_reservation()
    assert ln.Artifact.objects.filter(uid=artifact_v2.uid).exists()
    artifact_v2._upload_token = token
    monkeypatch.setattr(save_module, "check_and_attempt_clearing", original_clear)
    with pytest.raises(RuntimeError, match="upload failed"):
        artifact_v2.save()
    assert not ln.Artifact.objects.filter(uid=artifact_v2.uid).exists()
    artifact.refresh_from_db()
    assert artifact.is_latest
    bulk_df = df.copy()
    bulk_df.iloc[0, 0] = 5
    bulk = ln.Artifact.from_dataframe(
        bulk_df, key="bulk-upload-fail.parquet", description="bulk"
    )
    with pytest.raises(RuntimeError, match="upload failed"):
        ln.save([bulk])
    assert not ln.Artifact.objects.filter(uid=bulk.uid).exists()
    monkeypatch.setattr(save_module, "upload_artifact", track_upload)

    # call this again
    artifact_v2 = ln.Artifact.from_dataframe(df, revises=artifact)
    assert artifact_v2.uid.endswith("0001")
    assert artifact_v2.stem_uid == artifact.stem_uid
    assert artifact_v2.version_tag is None
    assert (
        artifact_v2.version == artifact_v2.uid[-4:]
    )  # version falls back to uid suffix
    assert artifact_v2.key == key
    assert artifact.suffix == ".parquet"
    assert artifact_v2.description == "test"
    assert artifact_v2._revises is not None

    def crash_before_publish(*args, **kwargs):
        raise RuntimeError("crash before publish")

    monkeypatch.setattr(
        artifact_module.Artifact, "_finish_artifact_storage", crash_before_publish
    )
    with pytest.raises(RuntimeError, match="crash before publish"):
        artifact_v2.save()
    pending = ln.Artifact.objects.get(uid=artifact_v2.uid)
    assert not pending.is_latest
    assert pending._storage_ongoing
    assert artifact.is_latest
    monkeypatch.setattr(
        artifact_module.Artifact, "_finish_artifact_storage", original_finish
    )
    # The upload in this process already returned. Saving again publishes.
    assert artifact.is_latest
    assert not hasattr(artifact_v2, "_local_filepath")
    artifact_v2.save()
    assert artifact_v2.uid in uploaded
    assert artifact_v2.path.exists()
    assert artifact_v2._revises is None
    assert artifact_v2.is_latest
    assert not artifact_v2._storage_ongoing
    assert hash_file(artifact_v2.path)[1] == artifact_v2.hash
    artifact.refresh_from_db()
    assert not artifact.is_latest

    # revise by providing `revises` and a new key (do not save)
    df.iloc[0, 0] = 0  # mutate dataframe so that hash lookup doesn't trigger
    renamed_key = "my-test-dataset-renamed.parquet"
    artifact_v3 = ln.Artifact.from_dataframe(
        df, key=renamed_key, description="test1", revises=artifact_v2, version="2"
    )
    assert artifact_v3.uid.endswith("0002")
    assert artifact_v3.stem_uid == artifact.stem_uid
    assert artifact_v3.version_tag == "2"
    assert artifact_v3.version == "2"
    assert artifact_v3.description == "test1"
    assert artifact_v3.key == renamed_key
    assert artifact_v2.key == key
    assert f"renaming artifact from '{key}' to {renamed_key}" in ccaplog.text

    # revise by matching on `key` (do not save)
    artifact_v3 = ln.Artifact.from_dataframe(
        df, key=key, description="test1", version="2"
    )
    assert artifact_v3.uid.endswith("0002")
    assert artifact_v3.stem_uid == artifact.stem_uid
    assert artifact_v3.key == key
    assert artifact_v3.version_tag == "2"
    assert artifact_v3.version == "2"
    assert artifact_v3.description == "test1"
    assert artifact_v3.is_latest
    assert artifact_v2.is_latest
    # Bulk save follows the same publish-after-upload rule.
    ln.save([artifact_v3])
    assert artifact_v3.uid in uploaded
    assert artifact_v3.is_latest
    # now r2 is no longer the latest version, but need to re-fresh from db
    artifact_v2.refresh_from_db()
    assert not artifact_v2.is_latest
    old_cache, _ = _virtual_key_cache(artifact_v2)
    new_cache, new_key_path = _virtual_key_cache(artifact_v3)
    assert old_cache is None
    assert new_cache == new_key_path

    # re-create based on hash when artifact_v3 is in trash
    artifact_v3.delete()
    artifact_new = ln.Artifact.from_dataframe(
        df,
        key="my-test-dataset1.parquet",
    )
    assert artifact_new != artifact_v3
    assert artifact_new.hash == artifact_v3.hash
    assert artifact_new.key == "my-test-dataset1.parquet"
    artifact_v3.restore()  # restore from trash

    # re-create based on hash while providing same key, previous version
    df.iloc[0, 0] = 99  # this is a previous version
    artifact_new = ln.Artifact.from_dataframe(
        df,
        key=key,
    )
    assert artifact_new == artifact_v2
    assert artifact_new.hash == artifact_v2.hash
    assert artifact_new.key == key
    assert artifact.is_latest is False

    # re-create based on hash while providing a different key
    df.iloc[0, 0] = 0
    artifact_new = ln.Artifact.from_dataframe(
        df,
        key="my-test-dataset1.parquet",
        description="test1 updated",
    )
    assert artifact_new == artifact_v3
    assert artifact_new.hash == artifact_v3.hash
    assert artifact_new.key == key  # old key
    assert artifact_new.description == "test1 updated"

    # re-create while skipping hash lookup with different key
    artifact_v4 = ln.Artifact.from_dataframe(
        df,
        key="my-test-dataset1.parquet",
        skip_hash_lookup=True,
    )
    assert artifact_v4.uid != artifact_v3.uid
    assert artifact_v4.hash == artifact_v3.hash
    assert artifact_v4.key == "my-test-dataset1.parquet"
    artifact_v4.save()  # this just saves a duplicated file

    # re-create while skipping hash lookup with same key
    artifact_new = ln.Artifact.from_dataframe(
        df,
        key="my-test-dataset1.parquet",
        skip_hash_lookup=True,
    )
    assert artifact_new.uid != artifact_v4.uid
    assert artifact_new.stem_uid == artifact_v4.stem_uid
    assert artifact_new.hash == artifact_v4.hash
    artifact_new.save()  # should now violate unique constraint, falls back artifact_v4
    assert artifact_new.uid == artifact_v4.uid

    # re-create while skipping hash lookup artifact, move to trash before
    artifact_v4.delete()
    artifact_new = ln.Artifact.from_dataframe(
        df,
        key="my-test-dataset1.parquet",
        skip_hash_lookup=True,
    )
    assert artifact_new.uid != artifact_v4.uid
    assert artifact_new.key == "my-test-dataset1.parquet"
    assert "returning artifact from trash" not in ccaplog.text
    artifact_new.save()  # should now violate unique constraint, retrieve artifact_v4 from trash
    assert "returning artifact from trash" in ccaplog.text
    assert artifact_new.uid == artifact_v4.uid
    assert artifact_new.branch_id == 1  # restored to default branch

    with pytest.raises(TypeError) as error:
        ln.Artifact.from_dataframe(
            df, description="test1a", revises=ln.Record(name="test")
        )
    assert error.exconly() == "TypeError: Expected Artifact, got Record."

    artifact_v3.delete(permanent=True)
    artifact_v2.delete(permanent=True)
    artifact.delete(permanent=True)

    # unversioned file
    artifact = ln.Artifact.from_dataframe(df, description="test2")
    assert artifact.version_tag is None
    assert artifact.version == artifact.uid[-4:]  # version falls back to uid suffix

    # what happens if we don't save the old file?
    # add a test for it!
    artifact.save()

    # create new file from old file
    df.iloc[0, 0] = 101  # mutate dataframe so that hash lookup doesn't trigger
    new_artifact = ln.Artifact.from_dataframe(df, revises=artifact)
    assert artifact.version_tag is None
    assert artifact.version == artifact.uid[-4:]  # version falls back to uid suffix
    assert new_artifact.stem_uid == artifact.stem_uid
    assert new_artifact.version_tag is None
    assert (
        new_artifact.version == new_artifact.uid[-4:]
    )  # version falls back to uid suffix
    assert new_artifact.description == artifact.description

    new_artifact.save()
    assert new_artifact.is_latest

    assert "you are saving to a non-latest version of the artifact" not in ccaplog.text

    old_artifact = ln.Artifact.get(artifact.id)  # to update is_latest from the db
    assert not old_artifact.is_latest
    old_artifact.description = "change old version description"
    old_artifact.save()

    assert "you are saving to a non-latest version of the artifact" in ccaplog.text

    old_artifact.delete()
    new_artifact.delete()

    artifact_from_trash = ln.Artifact.get(new_artifact.uid[:-4])  # query with stem uid
    assert artifact_from_trash.branch_id == -1

    old_artifact.delete(permanent=True)
    new_artifact.delete(permanent=True)
    # check after cleanups
    assert (
        ccaplog.text.count("you are saving to a non-latest version of the artifact")
        == 1
    )


def test_uid_collision_retries_instead_of_adopting(example_dataframe: pd.DataFrame):
    df = example_dataframe.copy()
    key = "uid-collision.parquet"
    first = ln.Artifact.from_dataframe(df, key=key, description="first").save()
    try:
        df.iloc[0, 0] = 7
        left = ln.Artifact.from_dataframe(
            df, key=key, description="left", revises=first
        )
        left.save()
        df.iloc[0, 0] = 8
        right = ln.Artifact.from_dataframe(
            df, key=key, description="right", revises=left
        )
        # The file keeps the path from construction. Only the uid collides.
        assert right.uid != left.uid
        right.uid = left.uid
        # revises is the current head, so save keeps this uid and hits the constraint.
        right._uid_collision_retries = 5
        with pytest.raises(ValueError, match="could not be reassigned"):
            right.save()
        right.pk = None
        right._uid_collision_retries = 0
        right.save()
        assert right.uid != left.uid
        assert right.stem_uid == left.stem_uid
        stored_left = ln.Artifact.objects.get(uid=left.uid)
        assert stored_left.description == "left"
        assert stored_left.hash == left.hash
        assert hash_file(left.path)[1] == left.hash
        assert hash_file(right.path)[1] == right.hash
        assert left.hash != right.hash
    finally:
        for record in ln.Artifact.objects.filter(uid__startswith=first.stem_uid):
            record.delete(permanent=True)


def _pending_versions(df, key, monkeypatch, real_finish, marks: tuple[int, int]):
    import lamindb.models.artifact as artifact_module

    df = df.copy()
    first = ln.Artifact.from_dataframe(df, key=key, description="first").save()

    def crash(*args, **kwargs):
        raise RuntimeError("crash before publish")

    monkeypatch.setattr(artifact_module.Artifact, "_finish_artifact_storage", crash)
    df.iloc[0, 0] = marks[0]
    older = ln.Artifact.from_dataframe(df, key=key, description="older", revises=first)
    with pytest.raises(RuntimeError, match="crash before publish"):
        older.save()
    df.iloc[0, 0] = marks[1]
    newer = ln.Artifact.from_dataframe(df, key=key, description="newer", revises=first)
    with pytest.raises(RuntimeError, match="crash before publish"):
        newer.save()
    monkeypatch.setattr(
        artifact_module.Artifact, "_finish_artifact_storage", real_finish
    )
    return first, older, newer


def test_publication_keeps_a_single_newest_version(
    example_dataframe: pd.DataFrame, monkeypatch
):
    import lamindb.models.artifact as artifact_module

    real_finish = artifact_module.Artifact._finish_artifact_storage
    stems = []
    try:
        # A newer upload that has not finished yet does not block the older one.
        first, older, newer = _pending_versions(
            example_dataframe,
            "publish-while-pending.parquet",
            monkeypatch,
            real_finish,
            (5, 6),
        )
        stems.append(first.stem_uid)
        real_finish(older)
        assert older.is_latest
        real_finish(newer)
        newer.refresh_from_db()
        older.refresh_from_db()
        assert newer.is_latest
        assert not older.is_latest

        # A slower older upload must not take latest back from a newer one.
        second = example_dataframe.copy()
        second.iloc[1, 1] = 9
        first, older, newer = _pending_versions(
            second,
            "publish-out-of-order.parquet",
            monkeypatch,
            real_finish,
            (7, 8),
        )
        stems.append(first.stem_uid)
        real_finish(newer)
        real_finish(older)
        newer.refresh_from_db()
        older.refresh_from_db()
        first.refresh_from_db()
        assert newer.is_latest
        assert not older.is_latest
        assert not first.is_latest
        assert (
            ln.Artifact.objects.filter(
                uid__startswith=first.stem_uid, is_latest=True
            ).count()
            == 1
        )
    finally:
        monkeypatch.setattr(
            artifact_module.Artifact, "_finish_artifact_storage", real_finish
        )
        for stem in stems:
            for record in ln.Artifact.objects.filter(uid__startswith=stem):
                record.delete(permanent=True)


def test_second_writer_does_not_resume_an_active_upload(
    example_dataframe: pd.DataFrame, monkeypatch
):
    import lamindb.models.artifact as artifact_module

    df = example_dataframe.copy()
    key = "active-upload.parquet"
    first = ln.Artifact.from_dataframe(df, key=key, description="first").save()
    real_finish = artifact_module.Artifact._finish_artifact_storage

    def crash(*args, **kwargs):
        raise RuntimeError("crash before publish")

    monkeypatch.setattr(artifact_module.Artifact, "_finish_artifact_storage", crash)
    try:
        df.iloc[0, 0] = 4
        pending = ln.Artifact.from_dataframe(
            df, key=key, description="pending", revises=first
        )
        with pytest.raises(RuntimeError, match="crash before publish"):
            pending.save()
        assert pending._storage_ongoing
        with pytest.raises(ValueError, match="already in progress"):
            ln.Artifact.from_dataframe(df, key=key, description="other", revises=first)
        stored = ln.Artifact.objects.get(uid=pending.uid)
        assert stored._storage_ongoing
        assert isinstance(stored._aux.get("so"), str) and len(stored._aux["so"]) == 8
        first.refresh_from_db()
        assert first.is_latest
        assert hash_file(pending.path)[1] == pending.hash
        monkeypatch.setattr(
            artifact_module.Artifact, "_finish_artifact_storage", real_finish
        )
        # A row loaded from the database does not hold the writer token.
        with pytest.raises(ValueError, match="already in progress"):
            stored._finish_artifact_storage()
        stored.refresh_from_db()
        assert stored._storage_ongoing
        assert not stored.is_latest
        recovered = ln.Artifact.from_dataframe(
            df,
            key=key,
            description="pending",
            revises=first,
            recover_upload=True,
        )
        assert recovered.uid == pending.uid
        recovered.save()
        assert recovered.is_latest
        first.refresh_from_db()
        assert not first.is_latest
        # Persist the killed-upload token on the row.
        recovered._assign_storage_ongoing()
        recovered.path.unlink()
        super(ln.Artifact, recovered).save()
        assert recovered._storage_ongoing
    finally:
        monkeypatch.setattr(
            artifact_module.Artifact, "_finish_artifact_storage", real_finish
        )
        for record in ln.Artifact.objects.filter(uid__startswith=first.stem_uid):
            record.delete(permanent=True)


def test_shared_path_revision_overwrites_the_store(tmp_path):
    folder = tmp_path / "store"
    folder.mkdir()
    (folder / "a.txt").write_text("v1")
    first = ln.Artifact(folder, key="store", description="v1").save()
    try:
        (folder / "a.txt").write_text("v2")
        revised = ln.Artifact(folder, description="v2", revises=first).save()
        assert revised.stem_uid == first.stem_uid
        assert revised.path == first.path
        assert revised.is_latest
        first.refresh_from_db()
        assert not first.is_latest
    finally:
        for record in ln.Artifact.objects.filter(uid__startswith=first.stem_uid):
            record.delete(permanent=True)


def test_replace_cache_moves_pending_bytes_onto_the_key(tmp_path):
    source = tmp_path / "uid.parquet"
    dest = tmp_path / "key" / "data.parquet"
    dest.parent.mkdir()
    dest.write_text("previous")
    source.write_text("pending")
    _replace_cache(source, dest)
    assert not source.exists()
    assert dest.read_text() == "pending"
    same = tmp_path / "same.parquet"
    same.write_text("keep")
    _replace_cache(same, same)
    assert same.read_text() == "keep"
    _replace_cache(tmp_path / "missing.parquet", dest)
    assert dest.read_text() == "pending"


def test_explicit_revises_skips_key_lineage_latest_check(
    example_dataframe: pd.DataFrame,
):
    df = example_dataframe.copy()
    key = "skip-key-lineage-latest-check.parquet"
    artifact_v1 = ln.Artifact.from_dataframe(df, key=key, description="v1").save()
    df.iloc[0, 0] = 101
    artifact_v2 = ln.Artifact.from_dataframe(df, key=key, description="v2").save()
    try:
        stem_uid = artifact_v1.stem_uid
        ln.Artifact.objects.filter(uid__startswith=stem_uid).update(is_latest=False)
        artifact_v1.refresh_from_db()
        artifact_v2.refresh_from_db()
        assert not artifact_v1.is_latest
        assert not artifact_v2.is_latest

        # Key-based revises inference should now fail because no matching latest exists.
        df.iloc[0, 0] = 202
        with pytest.raises(IntegrityError) as error:
            ln.Artifact.from_dataframe(df, key=key, description="v3-inferred")
        assert "matching non-trashed artifacts exist" in str(error.value)

        # Explicit revises should bypass selecting a previous version by key during init.
        artifact_v3 = ln.Artifact.from_dataframe(
            df, key=key, description="v3-explicit", revises=artifact_v2
        )
        assert artifact_v3._revises is not None
    finally:
        for artifact in ln.Artifact.objects.filter(
            uid__startswith=artifact_v1.stem_uid
        ):
            artifact.delete(permanent=True)


def test_delete_and_restore_artifact(example_dataframe: pd.DataFrame):
    df = example_dataframe
    artifact = ln.Artifact.from_dataframe(
        df, description="My test file to delete"
    ).save()
    assert artifact.branch_id == 1
    assert artifact.key is None or artifact._key_is_virtual
    storage_path = artifact.path
    # trash behavior
    artifact.delete()
    assert storage_path.exists()
    assert artifact.branch_id == -1
    assert ln.Artifact.filter(description="My test file to delete").first() is None
    assert ln.Artifact.filter(
        description="My test file to delete", branch__name="trash"
    ).first()
    # no implicit restore from trash, we're making a new artifact
    artifact_restored = ln.Artifact.from_dataframe(
        df, description="My test file to delete"
    )
    assert artifact_restored.branch_id == 1
    assert artifact_restored != artifact
    # permanent delete
    artifact.delete(permanent=True)
    assert (
        ln.Artifact.filter(description="My test file to delete", branch_id=None).first()
        is None
    )
    assert not storage_path.exists()  # deletes from storage is key_is_virtual


def test_delete_storage():
    with pytest.raises(FileNotFoundError):
        delete_storage(ln.settings.storage.root / "test-delete-storage")


def test_recreate_after_artifact_moved_in_storage(ccaplog):
    # this needs to be in a registered storage location
    Path("./default_storage_unit_core/test_file.txt").write_text("test content")
    artifact = ln.Artifact("./default_storage_unit_core/test_file.txt").save()
    # now rename the file within the storage location
    Path("./default_storage_unit_core/test_file.txt").rename(
        "./default_storage_unit_core/moved_file.txt"
    )
    moved_artifact = ln.Artifact("./default_storage_unit_core/moved_file.txt").save()
    # existing-storage paths skip hash lookup by default; moving the file should
    # create a new record instead of updating the old key in-place
    assert moved_artifact.uid != artifact.uid
    assert "updating previous key" not in ccaplog.text
    moved_artifact.delete(permanent=True, storage=True)
    artifact.delete(permanent=True, storage=False)

    # Forcing hash lookup recognizes the moved file and points the record at it.
    Path("./default_storage_unit_core/hash_lookup_file.txt").write_text(
        "hash lookup content"
    )
    artifact = ln.Artifact("./default_storage_unit_core/hash_lookup_file.txt").save()
    old_key = artifact.key
    Path("./default_storage_unit_core/hash_lookup_file.txt").rename(
        "./default_storage_unit_core/hash_lookup_moved.txt"
    )
    assert not artifact.path.exists()
    updated = ln.Artifact(
        "./default_storage_unit_core/hash_lookup_moved.txt",
        skip_hash_lookup=False,
    )
    assert updated.uid == artifact.uid
    assert updated.key != old_key
    assert updated.path.name == "hash_lookup_moved.txt"
    assert updated.path.exists()
    assert f"updating previous key {old_key} to new key {updated.key}" in ccaplog.text
    updated.save()
    refreshed = ln.Artifact.get(updated.uid)
    assert refreshed.key == updated.key
    assert refreshed.path.exists()
    updated.delete(permanent=True, storage=True)


# -------------------------------------------------------------------------------------
# Storage
# -------------------------------------------------------------------------------------


def test_move_artifact_exception_handling():
    import lamindb.models.artifact as artifact_module

    class FakeFS:
        def __init__(
            self,
            copy_error: Exception | None = None,
            exists: bool = False,
            rm_error: Exception | None = None,
        ):
            self.copy_error = copy_error
            self._exists = exists
            self.rm_error = rm_error
            self.rm_calls = 0

        def exists(self, path: str) -> bool:
            return self._exists

        def copy(self, source: str, target: str, recursive: bool = True):
            if self.copy_error is not None:
                raise self.copy_error

        def rm(self, path: str, recursive: bool = True):
            self.rm_calls += 1
            if self.rm_error is not None:
                raise self.rm_error

    source_path = UPath("s3://lamindb-ci/source-artifact")
    storage = SimpleNamespace(path=UPath("s3://lamindb-ci"), id=42)

    # _rm_catch_error helper branches
    fs_missing = FakeFS(exists=False)
    assert (
        artifact_module._rm_catch_error(fs_missing, "s3://lamindb-ci/missing") is None
    )
    assert fs_missing.rm_calls == 0

    fs_ok = FakeFS(exists=True)
    assert artifact_module._rm_catch_error(fs_ok, "s3://lamindb-ci/target") is None
    assert fs_ok.rm_calls == 1

    rm_error = RuntimeError("rm failed")
    fs_fail = FakeFS(exists=True, rm_error=rm_error)
    returned_error = artifact_module._rm_catch_error(fs_fail, "s3://lamindb-ci/target")
    assert returned_error is rm_error
    assert fs_fail.rm_calls == 1

    # copy branch: copy fails and cleanup helper is included in the message
    artifact_copy = SimpleNamespace(path=source_path, storage_id=None)
    with (
        patch.object(
            artifact_module,
            "_s",
            return_value=SimpleNamespace(
                auto_storage_key_from_artifact=lambda _: "target-artifact"
            ),
        ),
        patch.object(
            artifact_module,
            "fs_for_moving",
            return_value=FakeFS(copy_error=ValueError("copy failed")),
        ),
        patch.object(
            artifact_module,
            "_rm_catch_error",
            return_value=RuntimeError("rm failed"),
        ) as rm_mock,
    ):
        with pytest.raises(RuntimeError, match="Failed to copy artifact"):
            artifact_module._move_artifact_to_storage(artifact_copy, storage)
        assert rm_mock.call_count == 1

    # target exists branch: raises before attempting copy
    artifact_exists = SimpleNamespace(path=source_path, storage_id=None)
    with (
        patch.object(
            artifact_module,
            "_s",
            return_value=SimpleNamespace(
                auto_storage_key_from_artifact=lambda _: "target-artifact"
            ),
        ),
        patch.object(
            artifact_module, "fs_for_moving", return_value=FakeFS(exists=True)
        ),
    ):
        with pytest.raises(FileExistsError, match="already exists"):
            artifact_module._move_artifact_to_storage(artifact_exists, storage)

    # same source and target path is rejected early
    artifact_same_path = SimpleNamespace(path=source_path, storage_id=None)
    with patch.object(
        artifact_module,
        "_s",
        return_value=SimpleNamespace(
            auto_storage_key_from_artifact=lambda _: "source-artifact"
        ),
    ):
        with pytest.raises(ValueError, match="Cannot move to the same path"):
            artifact_module._move_artifact_to_storage(artifact_same_path, storage)

    # verification branch: sorted sizes mismatch triggers cleanup helper
    artifact_mismatch = SimpleNamespace(path=source_path, storage_id=None)
    with (
        patch.object(
            artifact_module,
            "_s",
            return_value=SimpleNamespace(
                auto_storage_key_from_artifact=lambda _: "target-artifact"
            ),
        ),
        patch.object(artifact_module, "fs_for_moving", return_value=FakeFS()),
        patch.object(artifact_module, "_sorted_sizes", side_effect=[[1], [2]]),
        patch.object(
            artifact_module,
            "_rm_catch_error",
            return_value=RuntimeError("rm failed"),
        ) as rm_mock,
    ):
        with pytest.raises(RuntimeError, match="Move verification failed"):
            artifact_module._move_artifact_to_storage(artifact_mismatch, storage)
        assert rm_mock.call_count == 1

    # source-removal branch: move succeeds but rm(source) fails and is logged
    artifact_rm_fail = SimpleNamespace(path=source_path, storage_id=None)
    with (
        patch.object(
            artifact_module,
            "_s",
            return_value=SimpleNamespace(
                auto_storage_key_from_artifact=lambda _: "target-artifact"
            ),
        ),
        patch.object(
            artifact_module,
            "fs_for_moving",
            return_value=FakeFS(rm_error=RuntimeError()),
        ),
        patch.object(artifact_module, "_sorted_sizes", side_effect=[[1], [1]]),
        patch.object(artifact_module.logger, "error") as logger_error_mock,
    ):
        artifact_module._move_artifact_to_storage(artifact_rm_fail, storage)
        assert artifact_rm_fail.storage_id == storage.id
        assert logger_error_mock.call_count == 1


@pytest.mark.parametrize("suffix", [".txt", "", None])
def test_auto_storage_key_from_artifact_uid(suffix):
    test_id = "abo389f"
    if suffix is None:
        with pytest.raises(AssertionError):
            auto_storage_key_from_artifact_uid(test_id, suffix, False)
    else:
        assert AUTO_KEY_PREFIX == ".lamindb/"
        storage_key = auto_storage_key_from_artifact_uid(test_id, suffix, False)
        assert storage_key == f"{AUTO_KEY_PREFIX}{test_id}{suffix}"


def test_storage_root_upath_equivalence():
    storage_root = UPath("s3://lamindb-ci")
    filepath = UPath("s3://lamindb-ci/test-data/Species.csv")
    assert filepath.parents[-1] == storage_root


def test_get_relative_path_to_directory():
    # upath on S3
    upath_root = UPath("s3://lamindb-ci")
    upath_directory1 = UPath("s3://lamindb-ci/test-data")  # no trailing slash
    upath_directory2 = UPath("s3://lamindb-ci/test-data/")  # trailing slash
    upath_file = UPath("s3://lamindb-ci/test-data/test.csv")
    assert (
        "test-data/test.csv"
        == get_relative_path_to_directory(upath_file, upath_root).as_posix()
    )
    assert (
        "test.csv"
        == get_relative_path_to_directory(upath_file, upath_directory1).as_posix()
    )
    assert (
        "test.csv"
        == get_relative_path_to_directory(upath_file, upath_directory2).as_posix()
    )
    # local path
    root = Path("/lamindb-ci")
    upath = Path("/lamindb-ci/test-data/test.csv")
    assert (
        "test-data/test.csv"
        == get_relative_path_to_directory(upath, directory=root).as_posix()
    )
    local_upath_root = UPath(root.as_posix())
    local_upath_file = UPath(upath.as_posix())
    assert (
        "test-data/test.csv"
        == get_relative_path_to_directory(
            local_upath_file, directory=local_upath_root
        ).as_posix()
    )
    with pytest.raises(TypeError) as error:
        get_relative_path_to_directory(upath, directory=".")
    assert error.exconly() == "TypeError: Directory not of type Path or UPath"


def test_check_path_is_child_of_root():
    # str
    root = "s3://lamindb-ci"
    upath = "s3://lamindb-ci/test-data/test.csv"
    assert check_path_is_child_of_root(upath, root=root)
    # str different protocols
    root = "prot1://lamindb-ci"
    upath = "prot2://lamindb-ci/test-data/test.csv"
    assert not check_path_is_child_of_root(upath, root=root)
    # UPath
    root = UPath("s3://lamindb-ci")
    upath = UPath("s3://lamindb-ci/test-data/test.csv")
    assert check_path_is_child_of_root(upath, root=root)
    upath2 = UPath("s3://lamindb-setup/test-data/test.csv")
    assert not check_path_is_child_of_root(upath2, root=root)
    # local path
    root = Path("/lamindb-ci")
    path = Path("/lamindb-ci/test-data/test.csv")
    assert check_path_is_child_of_root(path, root=root)
    path = Path("/lamindb-other/test-data/test.csv")
    assert not check_path_is_child_of_root(path, root=root)
    # Local & UPath
    root = UPath("s3://lamindb-ci")
    path = Path("/lamindb-ci/test-data/test.csv")
    assert not check_path_is_child_of_root(path, root=root)
    # different storage_options
    upath = UPath("s3://lamindb-ci/test-data/test.csv", cache_regions=True)
    assert upath.storage_options != root.storage_options
    assert check_path_is_child_of_root(upath, root=root)
    # the second level
    root = UPath("s3://lamindb-ci/test-data/")
    upath = UPath("s3://lamindb-ci/test-data/test/test.csv")
    assert check_path_is_child_of_root(upath, root=root)
    upath2 = UPath("s3://lamindb-ci/test-data-1/test/test.csv")
    assert not check_path_is_child_of_root(upath2, root=root)
    # http
    assert check_path_is_child_of_root(
        "https://raw.githubusercontent.com/laminlabs/lamindb/refs/heads/main/README.md",
        root="https://raw.githubusercontent.com",
    )
    # s3 with endpoint
    assert not check_path_is_child_of_root(
        "s3://bucket/key?endpoint_url=http://localhost:8000",
        root="s3://bucket/",
    )
    assert not check_path_is_child_of_root(
        "s3://bucket/key/",
        root="s3://bucket/?endpoint_url=http://localhost:8000",
    )
    assert check_path_is_child_of_root(
        "s3://bucket/key?endpoint_url=http://localhost:8000",
        root="s3://bucket?endpoint_url=http://localhost:8000",
    )
    assert check_path_is_child_of_root(
        UPath("s3://bucket/key", endpoint_url="http://localhost:8000"),
        root="s3://bucket?endpoint_url=http://localhost:8000",
    )


def test_serialize_paths():
    fp_str = ln.examples.datasets.anndata_file_pbmc68k_test().as_posix()
    fp_path = Path(fp_str)

    up_str = "s3://lamindb-ci/test-unknown-storage-in-core-tests/test.csv"
    up_upath = UPath(up_str)

    storage = ln.settings.storage.record
    using_key = None

    _, filepath, _, _, _ = process_data(
        "id", fp_str, None, None, storage, using_key, skip_existence_check=True
    )
    assert isinstance(filepath, LocalPathClasses)
    _, filepath, _, _, _ = process_data(
        "id", fp_path, None, None, storage, using_key, skip_existence_check=True
    )
    assert isinstance(filepath, LocalPathClasses)

    with pytest.raises(ln.errors.UnknownStorageLocation) as err:
        _, filepath, _, _, _ = process_data(
            "id",
            up_str,
            None,
            None,
            storage,
            using_key,
            skip_existence_check=True,
        )
    assert f"Path {up_str} is not contained in any known storage" in err.exconly()
    storage = ln.Storage(
        root="s3://lamindb-ci/test-unknown-storage-in-core-tests"
    ).save()
    _, filepath, _, _, _ = process_data(
        "id", up_str, None, None, storage, using_key, skip_existence_check=True
    )
    assert isinstance(filepath, CloudPath)
    _, filepath, _, _, _ = process_data(
        "id",
        up_upath,
        None,
        None,
        storage,
        using_key,
        skip_existence_check=True,
    )
    assert isinstance(filepath, CloudPath)
    storage.delete()
    Path("pbmc68k_test.h5ad").unlink(missing_ok=True)


def _raise_storage_api_error(*args, **kwargs):
    from postgrest.exceptions import APIError

    raise APIError(
        {
            "message": 'new row violates row-level security policy "a storage can be created if the storage root is not an existing" for table "storage"',
            "code": "42501",
        }
    )


def test_cloud_storage_apierror_recommends_deeper_root(monkeypatch):
    nested = ln.Storage(root="s3://lamindb-ci/test-nested-existing-storage").save()
    monkeypatch.setattr("lamindb.models.storage.init_storage", _raise_storage_api_error)
    try:
        with pytest.raises(
            ln.errors.UnknownStorageLocation,
            match=(
                r"s3://lamindb-ci is a parent of an existing storage location; "
                r"register a more specific one instead: "
                r"ln\.Storage\(root='s3://lamindb-ci/test-sibling-unknown-storage'\)\.save\(\)"
            ),
        ):
            ln.Artifact(
                "s3://lamindb-ci/test-sibling-unknown-storage/file.csv",
                skip_check_exists=True,
            )
    finally:
        nested.delete()


def test_cloud_storage_apierror_reraise_without_children(monkeypatch):
    from postgrest.exceptions import APIError

    monkeypatch.setattr("lamindb.models.storage.init_storage", _raise_storage_api_error)
    with pytest.raises(APIError):
        ln.Artifact(
            "s3://lamindb-ci-no-child-storages/file.csv",
            skip_check_exists=True,
        )


# -------------------------------------------------------------------------------------
# Data structures in storage
# -------------------------------------------------------------------------------------


def test_data_is_anndata_paths():
    assert data_is_scversedatastructure("something.h5ad", "AnnData")
    assert data_is_scversedatastructure("something.anndata.zarr", "AnnData")
    assert data_is_scversedatastructure(
        "s3://somewhere/something.anndata.zarr", "AnnData"
    )
    assert not data_is_scversedatastructure("s3://somewhere/something.zarr", "AnnData")


def test_data_is_anndata_anndatacessor(get_small_adata):
    artifact = ln.Artifact(get_small_adata, key="test_adata.h5ad").save()

    with artifact.open(mode="r") as access:
        assert data_is_scversedatastructure(access, "AnnData")

    artifact.delete(permanent=True)


def test_data_is_mudata_paths():
    assert data_is_scversedatastructure("something.h5mu", "MuData")
    assert data_is_scversedatastructure("something.mudata.zarr", "MuData")


def test_data_is_spatialdata_paths():
    assert data_is_scversedatastructure("something.spatialdata.zarr", "SpatialData")


@pytest.mark.parametrize(
    "data,data_type,expected",
    [
        ("get_small_adata", "AnnData", True),
        ("get_small_mdata", "MuData", True),
        ("get_small_sdata", "SpatialData", True),
        ("get_small_adata", "MuData", False),
        ("get_small_mdata", "AnnData", False),
        ("get_small_sdata", "AnnData", False),
        ("get_small_adata", None, True),
        (pd.DataFrame(), "AnnData", False),
        (None, "AnnData", False),
        (None, None, False),
    ],
)
def test_data_is_scversedatastructure(request, data, data_type, expected):
    if isinstance(data, str) and data.startswith("get_small_"):
        data = request.getfixturevalue(data)

    assert data_is_scversedatastructure(data, data_type) == expected


# -------------------------------------------------------------------------------------
# Miscellaneous
# -------------------------------------------------------------------------------------


def test_load_to_memory(tsv_file, zip_file, fcs_file, yaml_file):
    # tsv
    df = load_tsv(tsv_file)
    assert isinstance(df, pd.DataFrame)
    # fcs
    adata = load_fcs(str(fcs_file))
    assert isinstance(adata, ad.AnnData)
    # error
    with pytest.raises(NotImplementedError):
        load_to_memory(zip_file)
    # check that it is a path
    assert isinstance(load_to_memory("./somefile.rds"), UPath)
    # yaml
    dct = load_to_memory(yaml_file)
    assert dct["a"] == 1
    assert dct["b"] == 2

    with pytest.raises(TypeError) as error:
        ln.Artifact(True)
    assert error.exconly() == "TypeError: data has to be a string, Path, UPath"


def test_bulk_delete():
    report_path = Path("report.html")
    report_path.write_text("a")
    environment_path = Path("environment.txt")
    environment_path.write_text("c")
    report = ln.Artifact(report_path, description="Report").save()
    report_path.unlink()
    report_path = report.path
    environment = ln.Artifact(environment_path, description="requirement.txt").save()
    environment_path.unlink()
    environment_path = environment.path

    ln.Artifact.filter(id__in=[environment.id, report.id]).delete()

    assert len(ln.Artifact.filter(id__in=[environment.id, report.id], branch_id=1)) == 0

    # the 2 artifacts are in trash now
    assert (
        len(
            ln.Artifact.filter(
                id__in=[environment.id, report.id],
                branch_id=-1,
            )
        )
        == 2
    )

    ln.Artifact.filter(id__in=[environment.id, report.id], branch_id=-1).delete(
        permanent=True
    )
    # now they're gone
    assert (
        len(
            ln.Artifact.filter(
                id__in=[environment.id, report.id],
                branch_id=None,
            )
        )
        == 0
    )

    assert not report_path.exists()
    assert not environment_path.exists()


@pytest.mark.parametrize("module_name", ["mudata", "spatialdata"])
def test_no_unnecessary_imports(
    example_dataframe: pd.DataFrame, module_name: str
) -> None:
    if module_name in sys.modules:
        del sys.modules[module_name]

    af = ln.Artifact.from_dataframe(example_dataframe, description="to delete").save()

    loaded_packages = []
    for name, module in sys.modules.items():
        if isinstance(module, ModuleType) and not name.startswith("_"):
            if "." not in name:
                loaded_packages.append(name)

    assert module_name not in sorted(loaded_packages)

    # Cleanup and restore imports to ensure that other tests still run smoothly
    af.delete(permanent=True)
    import mudata  # noqa
    import spatialdata  # noqa


def test_artifact_get_tracking(example_dataframe: pd.DataFrame):
    artifact = ln.Artifact.from_dataframe(example_dataframe, key="df.parquet").save()

    transform = ln.Transform(key="test track artifact via get").save()
    run = ln.Run(transform).save()

    assert (
        ln.Artifact.get(key="df.parquet", is_run_input=run) in run.input_artifacts.all()
    )

    artifact.delete(permanent=True)
    transform.delete(permanent=True)


def test_get_by_path(example_dataframe: pd.DataFrame):
    artifact = ln.Artifact.from_dataframe(example_dataframe, key="df.parquet").save()
    assert artifact._key_is_virtual
    artifact_path = artifact.path

    assert ln.Artifact.get(path=artifact_path) == artifact
    assert ln.Artifact.filter().get(path=artifact_path.as_posix()) == artifact
    # only partial uid in the path
    with pytest.raises(ln.errors.ObjectDoesNotExist):
        ln.Artifact.get(
            path=artifact_path.with_name(artifact_path.stem[:-4]).with_suffix(
                ".parquet"
            )
        )
    # no suffix in the path
    with pytest.raises(ln.errors.ObjectDoesNotExist):
        ln.Artifact.get(path=artifact_path.with_suffix(""))

    with pytest.raises(ln.errors.ObjectDoesNotExist):
        ln.Artifact.get(path="s3://bucket/folder/file.parquet")

    with pytest.raises(ValueError):
        ln.User.get(path="some/path")

    artifact.delete(permanent=True)

    path_str = "s3://lamindb-ci/test-data/test.csv"
    storage = ln.Storage(ln.UPath(path_str).parent).save()

    artifact = ln.Artifact(path_str, description="test get by path").save()
    assert not artifact._key_is_virtual
    assert artifact._real_key is None
    assert ln.Artifact.get(path=path_str) == artifact

    artifact.delete(permanent=True, storage=False)

    artifact = ln.Artifact(path_str, key="some_file.csv").save()
    assert artifact._key_is_virtual
    assert artifact._real_key.endswith("test.csv")
    assert ln.Artifact.get(path=path_str) == artifact

    artifact.delete(permanent=True, storage=False)

    storage.delete()


def test_update_suffix_for_registered_storage_with_real_key(
    registered_storage_file_and_folder,
):
    test_filepath, folder_path = registered_storage_file_and_folder
    assert folder_path.exists() and folder_path.is_dir()

    artifact = ln.Artifact(test_filepath, key="my_file.csv").save()
    assert artifact._real_key is not None
    assert artifact.path.suffix == ".csv"

    source_path = artifact.path
    artifact.suffix = ".tsv"
    with patch("builtins.input", return_value="y"):
        artifact.save()

    target_path = artifact.path
    assert artifact.suffix == ".tsv"
    assert artifact.key is not None
    assert artifact.key.endswith(".tsv")
    assert artifact._real_key is not None
    assert artifact._real_key.endswith(".tsv")
    assert target_path.suffix == ".tsv"
    assert target_path.exists()
    assert not source_path.exists()

    artifact.delete(permanent=True, storage=False)


def test_update_suffix_for_registered_storage_folder_artifact(
    registered_storage_file_and_folder,
):
    _, folder_path = registered_storage_file_and_folder
    artifact = ln.Artifact(folder_path, key="dataset").save()

    assert artifact._real_key is not None
    assert artifact.suffix == ""
    assert artifact.path.exists()
    assert artifact.path.is_dir()

    source_path = artifact.path
    artifact.suffix = ".zarr"
    with patch("builtins.input", return_value="y"):
        artifact.save()

    target_path = artifact.path
    assert artifact.suffix == ".zarr"
    assert artifact.key is not None
    assert artifact.key.endswith(".zarr")
    assert artifact._real_key is not None
    assert artifact._real_key.endswith(".zarr")
    assert target_path.exists()
    assert target_path.is_dir()
    assert target_path.suffix == ".zarr"
    assert not source_path.exists()

    artifact.delete(permanent=True, storage=False)


def test_update_non_virtual_key_for_registered_storage_file(
    registered_storage_file_and_folder,
):
    test_filepath, _ = registered_storage_file_and_folder
    artifact = ln.Artifact(test_filepath).save()
    assert not artifact._key_is_virtual
    assert artifact._real_key is None
    assert artifact.key is not None

    source_path = artifact.path
    source_key = artifact.key
    target_key = (
        PurePosixPath(source_key)
        .with_name("suffix_fixture_file_renamed.csv")
        .as_posix()
    )
    artifact.key = target_key
    with patch("builtins.input", return_value="n"):
        assert artifact.save() is None
    assert source_path.exists()

    artifact = ln.Artifact.get(uid=artifact.uid)
    assert artifact.key == source_key
    artifact.key = target_key
    with patch("builtins.input", return_value="y"):
        artifact.save()

    target_path = artifact.path
    assert artifact.key == target_key
    assert target_path.exists()
    assert not source_path.exists()

    artifact.delete(permanent=True, storage=False)


def test_update_non_virtual_key_for_registered_storage_file_invalid_suffix(
    registered_storage_file_and_folder,
):
    test_filepath, _ = registered_storage_file_and_folder
    artifact = ln.Artifact(test_filepath).save()
    assert artifact.key is not None

    artifact.key = PurePosixPath(artifact.key).with_suffix(".tsv").as_posix()
    with pytest.raises(InvalidArgument) as error:
        artifact.save()
    assert (
        error.exconly()
        == "lamindb.errors.InvalidArgument: The suffix '.tsv' of the provided key is incorrect, it should be '.csv'."
    )

    artifact.delete(permanent=True, storage=False)


def test_update_key_to_none_raises_invalid_argument(
    registered_storage_file_and_folder,
):
    test_filepath, _ = registered_storage_file_and_folder
    artifact = ln.Artifact(test_filepath).save()
    artifact.key = None

    with pytest.raises(InvalidArgument) as error:
        artifact.save()
    assert (
        error.exconly()
        == "lamindb.errors.InvalidArgument: Cannot update an artifact key to None."
    )

    artifact.delete(permanent=True, storage=False)


def test_update_non_virtual_key_before_save_raises_invalid_argument(tsv_file):
    artifact = ln.Artifact(tsv_file, key="before-save.tsv", key_is_virtual=False)
    artifact.key = "after-edit.tsv"

    with pytest.raises(InvalidArgument) as error:
        artifact.save()
    assert (
        error.exconly()
        == "lamindb.errors.InvalidArgument: Cannot update the key of an artifact before it is saved."
    )


def test_update_non_virtual_key_in_unmanaged_storage_raises_invalid_argument():
    url = (
        "https://raw.githubusercontent.com/laminlabs/lamindb/refs/heads/main/README.md"
    )
    artifact = ln.Artifact(url, description="test unmanaged key update").save()
    assert not artifact._key_is_virtual
    artifact.key = "laminlabs/lamindb/refs/heads/main/README-renamed.md"
    with pytest.raises(InvalidArgument) as error:
        artifact.save()
    assert (
        error.exconly()
        == "lamindb.errors.InvalidArgument: Cannot update a non-virtual key of an artifact in a storage location that is not managed by the current instance."
    )

    artifact.delete(permanent=True, storage=False)


def test_create_artifact_in_foreign_managed_storage_raises_value_error(tsv_file):
    storage = ln.settings.storage.record
    with (
        patch.object(storage, "instance_uid", "_not_exists_"),
        pytest.raises(
            ValueError,
            match=(
                "Cannot create an artifact in a storage location that is not managed by the current instance."
            ),
        ),
    ):
        ln.Artifact(tsv_file, storage=storage)


def test_save_url_with_virtual_key_and_unmanaged_suffix_update_error():
    url = (
        "https://raw.githubusercontent.com/laminlabs/lamindb/refs/heads/main/README.md"
    )
    key = "folder/file.md"
    artifact = ln.Artifact(url, key=key).save()

    assert artifact._real_key == "laminlabs/lamindb/refs/heads/main/README.md"
    assert artifact.storage.instance_uid is None

    cache_path_str = artifact._cache_path.as_posix()
    assert not cache_path_str.startswith("http")
    assert cache_path_str.endswith(key)

    artifact.suffix = ".txt"
    with pytest.raises(
        InvalidArgument,
        match=(
            "Cannot update the suffix of an artifact in a storage location "
            "that is not managed by the current instance."
        ),
    ):
        artifact.save()

    artifact.delete(permanent=True, storage=False)


def test_change_space_for_artifact_in_foreign_managed_storage_raises_value_error(
    tsv_file,
):
    artifact = ln.Artifact(tsv_file, key="space-change-foreign-storage.tsv").save()
    space = ln.Space(
        name="test space change in foreign storage", uid="foreignspace"
    ).save()
    artifact.space = space
    with (
        patch.object(artifact.storage, "instance_uid", "_not_exists_"),
        pytest.raises(
            ValueError,
            match=(
                "Cannot change the space of an artifact in a storage location that is not managed by the current instance."
            ),
        ),
    ):
        artifact.save()

    artifact.delete(permanent=True)
    space.delete(permanent=True)


def test_save_artifact_to_foreign_managed_storage_raises_value_error(tsv_file):
    artifact = ln.Artifact(tsv_file, key="save-foreign-storage.tsv")
    with (
        patch.object(artifact.storage, "instance_uid", "_not_exists_"),
        pytest.raises(
            ValueError,
            match=(
                "Cannot save an artifact to a storage location that is not managed by the current instance."
            ),
        ),
    ):
        artifact.save()


def test_artifact_space_change(tsv_file):
    artifact = ln.Artifact(tsv_file, key="test_space_change.tsv").save()
    space = ln.Space(name="test space change", uid="00000234").save()
    # test after saving
    artifact.space = space
    with pytest.raises(ValueError) as err:
        artifact.save()
    assert (
        "No local storage locations managed by the current instance found for the space"
        in err.exconly()
    )
    # test after getting from the db
    artifact = ln.Artifact.get(key="test_space_change.tsv")
    artifact.space = space
    with pytest.raises(ValueError) as err:
        artifact.save()
    assert (
        "No local storage locations managed by the current instance found for the space"
        in err.exconly()
    )

    artifact.delete(permanent=True)
    space.delete(permanent=True)


def test_artifact_storage_change_same_space(tsv_file, tmp_path):
    artifact = ln.Artifact(tsv_file, key="test_storage_change_same_space.tsv").save()
    old_path = artifact.path
    old_storage_id = artifact.storage_id
    storage_root = tmp_path / "storage-change-same-space"
    storage_root.mkdir()
    new_storage = ln.Storage(
        root=storage_root.resolve().as_posix(), type="local"
    ).save()
    assert new_storage.space_id == artifact.space_id

    artifact.storage = new_storage
    with patch("builtins.input", return_value="y"):
        artifact.save()

    assert artifact.storage_id == new_storage.id
    assert artifact.storage_id != old_storage_id
    assert not old_path.exists()
    assert artifact.path.exists()
    assert artifact.path.as_posix().startswith(artifact.storage.root)

    artifact.delete(permanent=True)
    new_storage.delete()


def test_artifact_storage_change_cancel_keeps_assignment(tsv_file, tmp_path):
    artifact = ln.Artifact(tsv_file, key="test_storage_change_cancel.tsv").save()
    old_path = artifact.path
    old_storage_id = artifact.storage_id
    storage_root = tmp_path / "storage-change-cancel"
    storage_root.mkdir()
    new_storage = ln.Storage(
        root=storage_root.resolve().as_posix(), type="local"
    ).save()

    artifact.storage = new_storage
    with patch("builtins.input", return_value="n"):
        assert artifact.save() is None

    # Cancel restores the in-memory target assignment and does not move data.
    assert artifact.storage_id == new_storage.id
    assert old_path.exists()
    artifact_db = ln.Artifact.get(id=artifact.id)
    assert artifact_db.storage_id == old_storage_id

    artifact.storage = artifact_db.storage
    artifact.delete(permanent=True)
    new_storage.delete()


def test_artifact_storage_change_different_space_raises(tsv_file, tmp_path):
    artifact = ln.Artifact(
        tsv_file, key="test_storage_change_different_space.tsv"
    ).save()
    space = ln.Space(
        name="test storage change different space", uid="storchgsp1"
    ).save()
    storage_root = tmp_path / "storage-change-different-space"
    storage_root.mkdir()
    other_storage = ln.Storage(
        root=storage_root.resolve().as_posix(), type="local"
    ).save()
    ln.Storage.filter(id=other_storage.id).update(space_id=space.id)
    other_storage = ln.Storage.get(id=other_storage.id)

    artifact.storage = other_storage
    with pytest.raises(
        ValueError,
        match=(
            "Cannot change the storage of an artifact"
            " to a storage location that is not in the same space."
        ),
    ):
        artifact.save()

    artifact.delete(permanent=True)
    other_storage.delete()
    space.delete(permanent=True)


def test_artifact_storage_and_space_change_consistent(tsv_file, tmp_path):
    artifact = ln.Artifact(
        tsv_file, key="test_storage_and_space_change_consistent.tsv"
    ).save()
    old_path = artifact.path
    space = ln.Space(
        name="test storage and space change consistent", uid="storchgsp2"
    ).save()
    storage_root = tmp_path / "storage-and-space-change-consistent"
    storage_root.mkdir()
    new_storage = ln.Storage(
        root=storage_root.resolve().as_posix(), type="local"
    ).save()
    ln.Storage.filter(id=new_storage.id).update(space_id=space.id)
    new_storage = ln.Storage.get(id=new_storage.id)

    artifact.space = space
    artifact.storage = new_storage
    # Confirm move only — space-change storage picker must not run.
    with patch("builtins.input", return_value="y") as input_mock:
        artifact.save()
    assert input_mock.call_count == 1
    assert "Continue? (y/n)" in input_mock.call_args.args[0]

    assert artifact.space_id == space.id
    assert artifact.storage_id == new_storage.id
    assert not old_path.exists()
    assert artifact.path.exists()
    assert artifact.path.as_posix().startswith(artifact.storage.root)

    artifact.delete(permanent=True)
    new_storage.delete()
    space.delete(permanent=True)


def test_artifact_storage_and_space_change_inconsistent_raises(tsv_file, tmp_path):
    artifact = ln.Artifact(
        tsv_file, key="test_storage_and_space_change_inconsistent.tsv"
    ).save()
    space_a = ln.Space(
        name="test storage and space change inconsistent a", uid="storchgsp3"
    ).save()
    space_b = ln.Space(
        name="test storage and space change inconsistent b", uid="storchgsp4"
    ).save()
    storage_root = tmp_path / "storage-and-space-change-inconsistent"
    storage_root.mkdir()
    storage_b = ln.Storage(root=storage_root.resolve().as_posix(), type="local").save()
    ln.Storage.filter(id=storage_b.id).update(space_id=space_b.id)
    storage_b = ln.Storage.get(id=storage_b.id)

    artifact.space = space_a
    artifact.storage = storage_b
    with pytest.raises(
        ValueError,
        match=(
            "Cannot change the storage of an artifact"
            " to a storage location that is not in the same space."
        ),
    ):
        artifact.save()

    artifact.delete(permanent=True)
    storage_b.delete()
    space_a.delete(permanent=True)
    space_b.delete(permanent=True)


def test_change_storage_for_artifact_in_foreign_managed_storage_raises_value_error(
    tsv_file, tmp_path
):
    source_root = tmp_path / "storage-change-foreign-source"
    target_root = tmp_path / "storage-change-foreign-target"
    source_root.mkdir()
    target_root.mkdir()
    source_storage = ln.Storage(
        root=source_root.resolve().as_posix(), type="local"
    ).save()
    target_storage = ln.Storage(
        root=target_root.resolve().as_posix(), type="local"
    ).save()
    artifact = ln.Artifact(
        tsv_file,
        key="storage-change-foreign-storage.tsv",
        storage=source_storage,
    ).save()

    ln.Storage.filter(id=source_storage.id).update(instance_uid="_not_exists_")
    artifact.storage = target_storage
    with pytest.raises(
        ValueError,
        match=(
            "Cannot change the storage of an artifact"
            " in a storage location that is not managed by the current instance."
        ),
    ):
        artifact.save()

    # Failed save leaves the rejected storage on the in-memory object; restore
    # source storage so delete removes the file from the right root.
    ln.Storage.filter(id=source_storage.id).update(
        instance_uid=lamindb_setup.settings.instance.uid
    )
    artifact.storage = source_storage
    artifact.delete(permanent=True)
    target_storage.delete()
    source_storage.delete()


def test_change_storage_to_foreign_managed_storage_raises_value_error(
    tsv_file, tmp_path
):
    source_root = tmp_path / "storage-change-to-foreign-source"
    target_root = tmp_path / "storage-change-to-foreign-target"
    source_root.mkdir()
    target_root.mkdir()
    source_storage = ln.Storage(
        root=source_root.resolve().as_posix(), type="local"
    ).save()
    target_storage = ln.Storage(
        root=target_root.resolve().as_posix(), type="local"
    ).save()
    artifact = ln.Artifact(
        tsv_file,
        key="storage-change-to-foreign-storage.tsv",
        storage=source_storage,
    ).save()

    ln.Storage.filter(id=target_storage.id).update(instance_uid="_not_exists_")
    target_storage = ln.Storage.get(id=target_storage.id)
    artifact.storage = target_storage
    with pytest.raises(
        ValueError,
        match=(
            "Cannot change the storage of an artifact"
            " to a storage location that is not managed by the current instance."
        ),
    ):
        artifact.save()

    artifact.storage = source_storage
    artifact.delete(permanent=True)
    ln.Storage.filter(id=target_storage.id).update(
        instance_uid=lamindb_setup.settings.instance.uid
    )
    target_storage.delete()
    source_storage.delete()


def test_passing_foreign_keys_ids(tsv_file):
    suffix = uuid4().hex[:8]
    transform = ln.Transform(key="test passings foreign keys ids").save()
    first_run = ln.Run(transform).save()
    second_run = ln.Run(transform).save()
    branch = ln.Branch(name=f"artifact-fk-ids-branch-{suffix}").save()
    space = ln.Space(name=f"artifact-fk-ids-space-{suffix}").save()

    # check that passing a wrong type errors
    with pytest.raises(TypeError) as err:
        ln.Artifact(tsv_file, space=transform)
    assert err.exconly() == "TypeError: Expected Space, got Transform."

    with pytest.raises(ValueError) as err:
        ln.Artifact(tsv_file, run=first_run, run_id=first_run.id)
    assert "Do not pass both Run and its id at the same time." in err.exconly()
    with pytest.raises(ValueError) as err:
        ln.Artifact(tsv_file, branch=branch, branch_id=branch.id)
    assert "Do not pass both Branch and its id at the same time." in err.exconly()
    with pytest.raises(ValueError) as err:
        ln.Artifact(tsv_file, space=space, space_id=space.id)
    assert "Do not pass both Space and its id at the same time." in err.exconly()

    artifact = ln.Artifact(tsv_file, run=first_run, key="test_fk.tsv").save()
    artifact_id = artifact.id
    assert artifact.run == first_run

    artifact = ln.Artifact(tsv_file, run_id=second_run.id)  # same hash
    assert artifact.id == artifact_id
    assert artifact._recreating_run_id == second_run.id
    assert second_run in artifact.recreating_runs.all()

    # Run-side: output_artifacts vs recreated_artifacts
    assert list(first_run.output_artifacts.all()) == [artifact]
    assert list(first_run.recreated_artifacts.all()) == []
    assert list(second_run.output_artifacts.all()) == []
    assert list(second_run.recreated_artifacts.all()) == [artifact]

    # query_output_artifacts
    assert list(first_run.query_output_artifacts(include_recreated=False)) == [artifact]
    assert list(first_run.query_output_artifacts(include_recreated=True)) == [artifact]
    assert list(second_run.query_output_artifacts(include_recreated=False)) == []
    assert list(second_run.query_output_artifacts(include_recreated=True)) == [artifact]

    artifact.delete(permanent=True)
    second_run.delete(permanent=True)
    first_run.delete(permanent=True)
    space.delete(permanent=True)
    branch.delete(permanent=True)
    transform.delete(permanent=True)


def test_recreating_run_for_path_in_registered_storage():
    # Hash lookup is skipped for a path that already lives in registered storage,
    # so save() resolves the duplicate and must still link the new run.
    suffix = uuid4().hex[:8]
    path = Path(f"./default_storage_unit_core/recreating-run-inside-{suffix}.txt")
    path.write_text("inside storage\n")
    transform = ln.Transform(key=f"recreating-run-inside-storage-{suffix}").save()
    run_1 = ln.Run(transform).save()
    run_2 = ln.Run(transform).save()
    artifact = None
    try:
        first = ln.Artifact(path, run_id=run_1.id).save()
        artifact = first
        second = ln.Artifact(path, run_id=run_2.id)
        assert second._state.adding
        assert second.uid != first.uid
        second.save()
        artifact = second

        assert first.id == second.id
        assert second.uid == first.uid
        assert not second._state.adding
        assert second._recreating_run_id == run_2.id
        assert run_2 in second.recreating_runs.all()
        assert run_1 not in second.recreating_runs.all()
        assert list(run_1.output_artifacts.all()) == [second]
        assert list(run_1.recreated_artifacts.all()) == []
        assert list(run_2.output_artifacts.all()) == []
        assert list(run_2.recreated_artifacts.all()) == [second]
        assert list(run_2.query_output_artifacts(include_recreated=False)) == []
        assert list(run_2.query_output_artifacts(include_recreated=True)) == [second]
    finally:
        if artifact is not None and artifact.pk is not None:
            artifact.delete(permanent=True, storage=True)
        if path.exists():
            path.unlink()
        run_2.delete(permanent=True)
        run_1.delete(permanent=True)
        transform.delete(permanent=True)


def test_duplicate_hash_save_inside_atomic():
    suffix = uuid4().hex[:8]
    path = Path(f"duplicate-hash-atomic-{suffix}.txt")
    path.write_text(f"same content {suffix}\n")
    key = f"duplicate-hash-atomic-{suffix}.txt"
    first = ln.Artifact(path, key=key)
    second = ln.Artifact(path, key=key)
    assert second.uid != first.uid
    try:
        with transaction.atomic():
            first.save()
            second.save()
            assert second.id == first.id
            assert second.uid == first.uid
            assert ln.Artifact.filter(key=key).count() == 1
    finally:
        if first.pk is not None and not first._state.adding:
            first.delete(permanent=True, storage=True)
        path.unlink()


def test_bulk_save_unique_conflict_inside_atomic():
    name = f"bulk-conflict-atomic-{uuid4().hex[:8]}"
    stored = ln.ULabel(name=name).save()
    stored.delete()
    duplicate = ln.ULabel(name=f"{name}-new")
    duplicate.uid = stored.uid
    try:
        with transaction.atomic():
            ln.save([duplicate])
            assert ln.ULabel.objects.get(uid=stored.uid).branch_id == 1
    finally:
        stored.delete(permanent=True)
