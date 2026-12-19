import time
from collections.abc import Iterable, Mapping, Sequence
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
from typing import Literal

import lamindb as ln
import pandas as pd
import pytest
from botocore.exceptions import NoCredentialsError
from lamindb.errors import InvalidArgument


@ln.flow(global_run="clear")
def process_chunk(
    chunk_id: int, artifact_param: ln.Artifact, records_params: Iterable[ln.Record]
) -> str:
    # Create a simple DataFrame
    df = pd.DataFrame(
        {"id": range(chunk_id * 10, (chunk_id + 1) * 10), "value": range(10)}
    )
    env_file = Path("file_with_same_hash.txt")
    env_file.write_text("1")
    ln.Artifact(env_file, description="file_with_same_hash").save()
    # Save it as an artifact
    key = f"chunk_{chunk_id}.parquet"
    artifact = ln.Artifact.from_dataframe(df, key=key).save()
    assert ln.context.run is not None
    return artifact.key


def test_flow():
    param_artifact = ln.Artifact(".gitignore", key="param_artifact").save()
    ln.Record(name="record1").save(), ln.Record(name="record2").save()
    records_params = ln.Record.filter(name__startswith="record")

    assert ln.context.run is None
    artifact_key = process_chunk(1, param_artifact, records_params)
    assert ln.context.run is None

    # Verify the artifacts and runs
    artifacts = [ln.Artifact.get(key=key) for key in [artifact_key]]
    same_hash_artifacts = ln.Artifact.filter(description="file_with_same_hash")

    runs = [artifact.run for artifact in artifacts]

    # Verify each run has the correct start and finish times
    for run in runs:
        print(f"Run details: {run}")
        assert run.started_at is not None
        assert run.finished_at is not None
        assert run.started_at < run.finished_at
        assert run.status == "completed"
        assert isinstance(run.params["chunk_id"], int)
        assert run.params["artifact_param"].startswith(
            f"Artifact[{param_artifact.uid}]"
        )
        assert run.params["records_params"] == [
            f"Record[{record.uid}]" for record in records_params
        ]

    # test error behavior
    with pytest.raises(RuntimeError) as error:
        ln.context._run = run
        process_chunk(1, param_artifact, records_params)
        ln.context._run = None
    assert str(error.exconly()).startswith(
        "RuntimeError: Please use @ln.step() or clear the global run context before using @ln.flow(): no `ln.track()` or `@ln.flow(global_run='clear')`"
    )

    # Clean up test artifacts
    runs = []
    for artifact in artifacts:
        runs.append(artifact.run)
        artifact.delete(permanent=True)
    param_artifact.delete(permanent=True)
    same_hash_artifacts[0].delete(permanent=True)
    Path("file_with_same_hash.txt").unlink()
    for run in runs:
        run.delete(permanent=True)
    ln.context._run = None


def test_flow_track_arg_aliases_implicit():
    unique = time.time_ns()
    missing_project = f"missing-flow-project-{unique}"

    @ln.flow(global_run="clear")
    def flow_with_implicit_project_alias(project: str) -> None:
        pass

    with pytest.raises(InvalidArgument) as error:
        flow_with_implicit_project_alias(project=missing_project)
    assert error.exconly().startswith(
        f"lamindb.errors.InvalidArgument: Project '{missing_project}' not found"
    )


def _delete_flow_run(run: ln.Run | None) -> None:
    if run is None:
        return
    report = run.report
    transform = run.transform
    run.delete(permanent=True)
    if report is not None:
        report.delete(permanent=True)
    if transform is not None:
        transform.delete(permanent=True)


def _storage_in_space(space: ln.Space, tmp_path: Path) -> ln.Storage:
    """A local storage location in `space` so artifacts created there can be saved."""
    root = (tmp_path / space.uid).resolve().as_posix()
    storage = ln.Storage(root).save()
    ln.Storage.filter(id=storage.id).update(
        space_id=space.id,
        instance_uid=ln.setup.settings.instance.uid,
    )
    storage.refresh_from_db()
    return storage


def _delete_space_storage(storage: ln.Storage | None) -> None:
    if storage is None:
        return
    ln.Artifact.filter(storage=storage).delete(permanent=True)
    storage.delete(permanent=True)


@pytest.mark.parametrize("pass_uid", [False, True])
def test_flow_space_hits_global_context_and_restores(pass_uid: bool, tmp_path: Path):
    suffix = time.time_ns()
    inner = ln.Space(name=f"inner-flow-space-{suffix}").save()
    storage = _storage_in_space(inner, tmp_path)
    previous = ln.context.space
    record = None
    run = None
    record_name = f"flow-space-record-{suffix}-{pass_uid}"
    try:

        @ln.flow(global_run="clear")
        def flow_with_space(space: str) -> str:
            assert ln.context.space is not None
            assert ln.context.space.uid == inner.uid
            assert ln.context.run is not None
            created = ln.Record(name=record_name).save()
            assert created.space_id == inner.id
            return ln.context.run.uid

        space_arg = inner.uid if pass_uid else inner.name
        run = ln.Run.get(uid=flow_with_space(space=space_arg))
        record = ln.Record.get(name=record_name)
        assert run.space_id == inner.id
        assert record.space_id == inner.id
        assert run.report is not None
        assert run.report.space_id == inner.id
        assert ln.context.space is previous
        assert ln.context.run is None
    finally:
        ln.context._run = None
        ln.context._space = previous
        if record is not None:
            record.delete(permanent=True)
        _delete_flow_run(run)
        _delete_space_storage(storage)
        inner.delete(permanent=True)


def test_flow_space_restores_after_error(tmp_path: Path):
    suffix = time.time_ns()
    inner = ln.Space(name=f"inner-flow-error-space-{suffix}").save()
    storage = _storage_in_space(inner, tmp_path)
    previous = ln.context.space
    run = None
    try:

        @ln.flow(global_run="clear")
        def flow_with_space(space: str) -> None:
            nonlocal run
            assert ln.context.space is not None
            assert ln.context.space.uid == inner.uid
            assert ln.context.run is not None
            run = ln.context.run
            raise RuntimeError("boom")

        with pytest.raises(RuntimeError, match="boom"):
            flow_with_space(space=inner.name)
        assert ln.context.space is previous
        assert ln.context.run is None
        saved = ln.Run.get(uid=run.uid)
        assert saved.space_id == inner.id
        assert saved.report is not None
        assert saved.report.space_id == inner.id
        run = saved
    finally:
        ln.context._run = None
        ln.context._space = previous
        if run is not None:
            run = ln.Run.get(uid=run.uid)
        _delete_flow_run(run)
        _delete_space_storage(storage)
        inner.delete(permanent=True)


def test_flow_unknown_space_leaves_global_context():
    suffix = time.time_ns()
    outer = ln.Space(name=f"outer-unknown-space-{suffix}").save()
    ln.context._space = outer
    missing = f"missing-flow-space-{suffix}"
    try:

        @ln.flow(global_run="clear")
        def flow_with_space(space: str) -> None:
            raise AssertionError("should not run")

        with pytest.raises(InvalidArgument, match=missing):
            flow_with_space(space=missing)
        assert ln.context.space is outer
        assert ln.context.run is None
    finally:
        ln.context._run = None
        ln.context._space = None
        outer.delete(permanent=True)


def test_flow_without_space_leaves_global_space():
    suffix = time.time_ns()
    # The current space manages storage, so the flow can save its source artifact.
    current = ln.setup.settings.space
    ln.context._space = current
    record = None
    run = None
    try:

        @ln.flow(global_run="clear")
        def flow_without_space() -> str:
            assert ln.context.space is not None
            assert ln.context.space.uid == current.uid
            created = ln.Record(name=f"kept-flow-space-record-{suffix}").save()
            assert created.space_id == current.id
            assert ln.context.run is not None
            return ln.context.run.uid

        run = ln.Run.get(uid=flow_without_space())
        record = ln.Record.get(name=f"kept-flow-space-record-{suffix}")
        assert record.space_id == current.id
        assert ln.context.space is current
        assert ln.context.run is None
    finally:
        ln.context._run = None
        ln.context._space = None
        if record is not None:
            record.delete(permanent=True)
        _delete_flow_run(run)


def test_flow_memorize_keeps_space_on_global_context(tmp_path: Path):
    suffix = time.time_ns()
    space = ln.Space(name=f"memorized-flow-space-{suffix}").save()
    storage = _storage_in_space(space, tmp_path)
    run = None
    try:

        @ln.flow(global_run="memorize")
        def flow_with_space(space: str) -> str:
            assert ln.context.space is not None
            assert ln.context.space.uid == ln.Space.get(name=space).uid
            assert ln.context.run is not None
            return ln.context.run.uid

        run = ln.Run.get(uid=flow_with_space(space=space.name))
        assert run.space_id == space.id
        assert ln.context.space is not None
        assert ln.context.space.uid == space.uid
        assert ln.context.run is not None
        assert ln.context.run.uid == run.uid
        assert ln.context.run.report is not None
        assert ln.context.run.report.space_id == space.id
    finally:
        ln.context._run = None
        ln.context._space = None
        _delete_flow_run(run)
        _delete_space_storage(storage)
        space.delete(permanent=True)


def test_flow_track_arg_aliases_false():
    unique = time.time_ns()
    missing_project = f"missing-flow-project-{unique}"

    @ln.flow(global_run="clear", track_arg_aliases=False)
    def flow_without_project_alias(project: str) -> str:
        assert ln.context.run is not None
        return ln.context.run.uid

    run = None
    try:
        run_uid = flow_without_project_alias(project=missing_project)
        run = ln.Run.get(uid=run_uid)
        assert run.params["project"] == missing_project
    finally:
        ln.context._run = None
        if run is not None:
            run.delete(permanent=True)
            run.transform.delete(permanent=True)


def test_flow_exception_uploads_run_report():
    run_uid: str | None = None
    run = None
    transform = None
    report = None
    try:

        @ln.flow(global_run="clear")
        def failing_flow() -> None:
            nonlocal run_uid
            assert ln.context.run is not None
            run_uid = ln.context.run.uid
            print("before flow error")
            raise ValueError("flow failed")

        with pytest.raises(ValueError, match="flow failed"):
            failing_flow()

        assert ln.context.run is None
        assert run_uid is not None
        run = ln.Run.get(uid=run_uid)
        transform = run.transform
        report = run.report
        assert run.status == "errored"
        assert report is not None
        report_text = report.cache().read_text()
        assert "before flow error" in report_text
    finally:
        ln.context._run = None
        if run is not None:
            run.delete(permanent=True)
        if report is not None:
            report.delete(permanent=True)
        if transform is not None:
            transform.delete(permanent=True)


@pytest.fixture(
    params=[PermissionError("Access Denied"), NoCredentialsError()],
    ids=["permission-error", "no-credentials"],
)
def denied_run_log_uploads(
    request: pytest.FixtureRequest, monkeypatch: pytest.MonkeyPatch
):
    import lamindb_setup as ln_setup
    from lamindb.core.storage import paths

    store_file_or_folder = paths.store_file_or_folder
    denied: list[str] = []

    def deny_run_log_upload(local_path, storage_path, *args, **kwargs):
        if Path(local_path).name.startswith("run_logs_"):
            denied.append(Path(local_path).name)
            raise request.param
        return store_file_or_folder(local_path, storage_path, *args, **kwargs)

    monkeypatch.setattr(paths, "store_file_or_folder", deny_run_log_upload)
    yield denied
    ln.context._run = None
    for name in denied:
        # a failed upload leaves the log file in the cache
        (ln_setup.settings.cache_dir / name).unlink(missing_ok=True)
        run_uid = name.removeprefix("run_logs_").removesuffix(".txt")
        run = ln.Run.filter(uid=run_uid).one_or_none()
        if run is not None:
            run.delete(permanent=True)
            run.transform.delete(permanent=True)


def test_flow_returns_result_when_run_log_upload_fails(
    denied_run_log_uploads: list[str],
):
    run_uid: str | None = None

    @ln.flow(global_run="clear")
    def succeeding_flow() -> int:
        nonlocal run_uid
        assert ln.context.run is not None
        run_uid = ln.context.run.uid
        print("flow output")
        return 42

    assert succeeding_flow() == 42

    assert denied_run_log_uploads == [f"run_logs_{run_uid}.txt"]
    run = ln.Run.get(uid=run_uid)
    assert run.status == "completed"
    assert run.report is None


def test_failing_flow_saves_errored_run_when_run_log_upload_fails(
    denied_run_log_uploads: list[str],
):
    run_uid: str | None = None

    @ln.flow(global_run="clear")
    def failing_flow() -> None:
        nonlocal run_uid
        assert ln.context.run is not None
        run_uid = ln.context.run.uid
        raise ValueError("flow failed")

    with pytest.raises(ValueError, match="flow failed"):
        failing_flow()

    assert denied_run_log_uploads == [f"run_logs_{run_uid}.txt"]
    run = ln.Run.get(uid=run_uid)
    assert run.status == "errored"
    assert run.finished_at is not None
    assert run.report is None


def test_flow_in_transaction_keeps_caller_writes_when_run_log_row_fails():
    import lamindb_setup as ln_setup
    from django.db import transaction
    from django.db.models.signals import pre_save

    def violate_run_log_uid(sender, instance, **kwargs):
        if (instance.description or "").startswith("log streams of run "):
            instance.uid = None

    pre_save.connect(violate_run_log_uid, sender=ln.Artifact)
    run_uid: str | None = None
    try:
        with transaction.atomic():
            ln.Record(name="run-log-savepoint-sentinel").save()

            @ln.flow(global_run="clear")
            def succeeding_flow() -> int:
                nonlocal run_uid
                assert ln.context.run is not None
                run_uid = ln.context.run.uid
                return 42

            assert succeeding_flow() == 42

        assert ln.Record.filter(name="run-log-savepoint-sentinel").exists()
        run = ln.Run.get(uid=run_uid)
        assert run.status == "completed"
        assert run.report is None
    finally:
        pre_save.disconnect(violate_run_log_uid, sender=ln.Artifact)
        ln.context._run = None
        ln.Record.filter(name="run-log-savepoint-sentinel").delete(permanent=True)
        if run_uid is not None:
            (ln_setup.settings.cache_dir / f"run_logs_{run_uid}.txt").unlink(
                missing_ok=True
            )
            run = ln.Run.filter(uid=run_uid).one_or_none()
            if run is not None:
                run.delete(permanent=True)
                run.transform.delete(permanent=True)


def test_flow_annotation_mismatch_skips_param():
    run = None
    try:

        @ln.flow(global_run="clear")
        def typed_flow(count: int, label: str) -> str:
            assert ln.context.run is not None
            return ln.context.run.uid

        run_uid = typed_flow("not-an-int", "ok")
        run = ln.Run.get(uid=run_uid)
        assert run.params == {"label": "ok"}
    finally:
        ln.context._run = None
        if run is not None:
            run.delete(permanent=True)


def test_flow_annotation_match_keeps_param():
    run = None
    try:

        @ln.flow(global_run="clear")
        def typed_flow(count: int, label: str) -> str:
            assert ln.context.run is not None
            return ln.context.run.uid

        run_uid = typed_flow(3, "ok")
        run = ln.Run.get(uid=run_uid)
        assert run.params == {"count": 3, "label": "ok"}
    finally:
        ln.context._run = None
        if run is not None:
            run.delete(permanent=True)


# see test_record_features_add_remove_values in test_record_basics.py
# for a similar broad dtype matrix on Record features
def test_flow_annotation_runtime_validation_type_matrix():
    run_valid = None
    run_invalid = None
    record = None
    record2 = None
    try:
        unique = time.time_ns()
        record = ln.Record(name=f"track-param-record-{unique}").save()
        record2 = ln.Record(name=f"track-param-record2-{unique}").save()

        @ln.flow(global_run="clear")
        def typed_flow(
            bool_value: bool,
            str_value: str,
            list_str_value: list[str],
            int_value: int,
            list_int_value: list[int],
            float_value: float,
            list_float_value: list[float],
            dict_value: dict,
            record_value: ln.Record,
            records_value: list[ln.Record],
        ) -> str:
            assert ln.context.run is not None
            return ln.context.run.uid

        run_uid = typed_flow(
            True,
            "alpha",
            ["a", "b"],
            42,
            [1, 2, 3],
            3.14,
            [2.71, 3.14],
            {"key": "value"},
            record,
            [record, record2],
        )
        run_valid = ln.Run.get(uid=run_uid)
        assert run_valid.params == {
            "bool_value": True,
            "str_value": "alpha",
            "list_str_value": ["a", "b"],
            "int_value": 42,
            "list_int_value": [1, 2, 3],
            "float_value": 3.14,
            "list_float_value": [2.71, 3.14],
            "dict_value": {"key": "value"},
            "record_value": f"Record[{record.uid}]",
            "records_value": [f"Record[{record.uid}]", f"Record[{record2.uid}]"],
        }

        run_uid = typed_flow(
            "not-a-bool",
            "alpha",
            ["a", "b"],
            "not-an-int",
            [1, 2, 3],
            3.14,
            [2.71, 3.14],
            {"key": "value"},
            "not-a-record",
            ["not-a-record"],
        )
        run_invalid = ln.Run.get(uid=run_uid)
        assert run_invalid.params == {
            "str_value": "alpha",
            "list_str_value": ["a", "b"],
            "list_int_value": [1, 2, 3],
            "float_value": 3.14,
            "list_float_value": [2.71, 3.14],
            "dict_value": {"key": "value"},
        }
    finally:
        ln.context._run = None
        if run_valid is not None:
            run_valid.delete(permanent=True)
        if run_invalid is not None:
            run_invalid.delete(permanent=True)
        if record is not None:
            record.delete(permanent=True)
        if record2 is not None:
            record2.delete(permanent=True)


def test_flow_annotation_validation_ignores_existing_feature_name_collision():
    feature = None
    run = None
    record_type = None
    record = None
    try:
        unique = time.time_ns()
        record_type = ln.Record(name=f"type-{unique}", is_type=True).save()
        record = ln.Record(name=f"record-{unique}", type=record_type).save()
        feature = ln.Feature(name="organism", dtype=ln.Record).save()
        dtype_annotation = f"cat[Record[{record_type.uid}]]"

        @ln.flow(global_run="clear")
        def typed_flow(organism: dtype_annotation) -> str:
            assert ln.context.run is not None
            return ln.context.run.uid

        run_uid = typed_flow(record)
        run = ln.Run.get(uid=run_uid)
        assert run.params == {"organism": f"Record[{record.uid}]"}
    finally:
        ln.context._run = None
        if run is not None:
            run.delete(permanent=True)
        if feature is not None:
            feature.delete(permanent=True)
        if record is not None:
            record.delete(permanent=True)
        if record_type is not None:
            record_type.delete(permanent=True)


def test_flow_pep604_union_annotation_keeps_valid_param():
    run_str = None
    run_list = None
    transform = None
    try:

        @ln.flow(global_run="clear")
        def typed_flow(parents: str | list[str]) -> str:
            assert ln.context.run is not None
            return ln.context.run.uid

        run_str = ln.Run.get(uid=typed_flow("root"))
        run_list = ln.Run.get(uid=typed_flow(["root", "child"]))
        transform = run_str.transform
        assert run_str.params == {"parents": "root"}
        assert run_list.params == {"parents": ["root", "child"]}
    finally:
        ln.context._run = None
        if run_str is not None:
            run_str.delete(permanent=True)
        if run_list is not None:
            run_list.delete(permanent=True)
        if transform is not None:
            transform.delete(permanent=True)


def test_flow_pep604_union_annotation_with_future_annotations(tmp_path):
    run_str = None
    run_list = None
    transform = None
    try:
        module_path = tmp_path / "future_flow_module.py"
        module_path.write_text(
            """
from __future__ import annotations
import lamindb as ln

@ln.flow(global_run="clear")
def typed_flow(parents: str | list[str]) -> str:
    assert ln.context.run is not None
    return ln.context.run.uid
""".lstrip()
        )
        spec = spec_from_file_location("future_flow_module", module_path)
        assert spec is not None and spec.loader is not None
        module = module_from_spec(spec)
        spec.loader.exec_module(module)
        run_str = ln.Run.get(uid=module.typed_flow("root"))
        run_list = ln.Run.get(uid=module.typed_flow(["root", "child"]))
        transform = run_str.transform
        assert run_str.params == {"parents": "root"}
        assert run_list.params == {"parents": ["root", "child"]}
    finally:
        ln.context._run = None
        if run_str is not None:
            run_str.delete(permanent=True)
        if run_list is not None:
            run_list.delete(permanent=True)
        if transform is not None:
            transform.delete(permanent=True)


def test_flow_pep604_union_annotation_skips_invalid_param():
    run = None
    transform = None
    try:

        @ln.flow(global_run="clear")
        def typed_flow(parents: str | list[str]) -> str:
            assert ln.context.run is not None
            return ln.context.run.uid

        run = ln.Run.get(uid=typed_flow(42))
        transform = run.transform
        assert run.params == {}
    finally:
        ln.context._run = None
        if run is not None:
            run.delete(permanent=True)
        if transform is not None:
            transform.delete(permanent=True)


def test_flow_optional_annotation():
    run_none = None
    run_str = None
    transform = None
    try:

        @ln.flow(global_run="clear")
        def typed_flow(parents: str | None = None) -> str:
            assert ln.context.run is not None
            return ln.context.run.uid

        run_none = ln.Run.get(uid=typed_flow())
        run_str = ln.Run.get(uid=typed_flow("root"))
        transform = run_str.transform
        # None-valued params are intentionally omitted from run.params.
        assert run_none.params == {}
        assert run_str.params == {"parents": "root"}
    finally:
        ln.context._run = None
        if run_none is not None:
            run_none.delete(permanent=True)
        if run_str is not None:
            run_str.delete(permanent=True)
        if transform is not None:
            transform.delete(permanent=True)


def test_flow_broad_annotation_support():
    run = None
    transform = None
    try:

        @ln.flow(global_run="clear")
        def typed_flow(
            mode: Literal["fast", "slow"],
            names: Sequence[str],
            counts: Mapping[str, int],
            mixed: list[int | str],
            optional_label: str | None = None,
        ) -> str:
            assert ln.context.run is not None
            return ln.context.run.uid

        run = ln.Run.get(
            uid=typed_flow(
                mode="fast",
                names=["a", "b"],
                counts={"a": 1, "b": 2},
                mixed=[1, "two", 3],
            )
        )
        transform = run.transform
        assert run.params == {
            "mode": "fast",
            "names": ["a", "b"],
            "counts": {"a": 1, "b": 2},
            "mixed": [1, "two", 3],
        }
    finally:
        ln.context._run = None
        if run is not None:
            run.delete(permanent=True)
        if transform is not None:
            transform.delete(permanent=True)
