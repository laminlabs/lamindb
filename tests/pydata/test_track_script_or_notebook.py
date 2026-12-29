import base64
import os
import signal
import subprocess
import sys
import time
from pathlib import Path
from string import ascii_letters, digits
from unittest.mock import MagicMock, patch

import lamindb as ln
import lamindb_setup as ln_setup
import pytest
from hypothesis import given, settings
from hypothesis import strategies as st
from lamindb.core._context import (
    LogStreamTracker,
    context,
    detect_and_process_source_code_file,
)
from lamindb.core._finish import clean_r_notebook_html, get_shortcut
from lamindb.core._secret_redaction import redact
from lamindb.errors import InvalidArgument, TrackNotCalled, ValidationError

SCRIPTS_DIR = Path(__file__).parent.resolve() / "scripts"
NOTEBOOKS_DIR = Path(__file__).parent.resolve() / "notebooks"


def test_redact_secret_assignments():
    source_code = """
api_key = "test-api-key-value"
openAIApiKey = "another-secret"
uid = "a6yhtobqTjQM6q8t"
db_url = "postgresql://db_user:db_password@db.example.com:5432/mydb"
os.environ["API_KEY"] = "sdk-key"
config = {"client_secret": "client-secret-value", "id": "abc123"}
"""
    redacted = redact(source_code, "source")
    assert redacted.count("***REDACTED***") == 5
    assert 'api_key = "***REDACTED***"' in redacted
    assert 'openAIApiKey = "***REDACTED***"' in redacted
    assert 'db_url = "***REDACTED***"' in redacted
    assert 'os.environ["API_KEY"] = "***REDACTED***"' in redacted
    assert '"client_secret": "***REDACTED***"' in redacted
    assert 'uid = "a6yhtobqTjQM6q8t"' in redacted


def test_redact_secret_assignments_keeps_env_references():
    source_code = """
api_key = os.getenv("OPENAI_API_KEY")
openAIApiKey = getenv("OPENAI_API_KEY")
model_api_key = os.environ["MODEL_API_KEY"]
provider_token = os.environ.get("PROVIDER_TOKEN")
password = (os.getenv("PASSWORD"))
token = ((existing_token))
os.putenv("API_KEY", existing_token)
os.environ.setdefault("API_KEY", existing_token)
os.putenv("MODE", "ordinary_value")
os.environ.setdefault("MODE", "ordinary_value")
"""
    redacted = redact(source_code, "source")
    # Env lookups are references, not embedded literals. Keep them for rerunnable source code.
    assert redacted == source_code
    assert 'api_key = os.getenv("OPENAI_API_KEY")' in redacted
    assert 'openAIApiKey = getenv("OPENAI_API_KEY")' in redacted
    assert 'model_api_key = os.environ["MODEL_API_KEY"]' in redacted
    assert 'provider_token = os.environ.get("PROVIDER_TOKEN")' in redacted


def test_redact_secret_assignments_in_subscripts():
    source_code = """
config["api_key"] = "config-secret"
credentials['password'] = 'credentials-secret'
cfg["db"]["password"] = "nested-secret"
self.settings["token"] = f"attribute-secret"
config["mode"] = "fast"
config["password"] = os.getenv("PASSWORD")
if config["password"] == "compared-value":
    pass
"""
    secrets: set[str] = set()
    redacted = redact(source_code, "source", _secrets=secrets)
    assert redacted.count("***REDACTED***") == 4
    assert 'config["api_key"] = "***REDACTED***"' in redacted
    assert "credentials['password'] = '***REDACTED***'" in redacted
    assert 'cfg["db"]["password"] = "***REDACTED***"' in redacted
    assert 'self.settings["token"] = f"***REDACTED***"' in redacted
    assert 'config["mode"] = "fast"' in redacted
    assert 'config["password"] = os.getenv("PASSWORD")' in redacted
    assert 'config["password"] == "compared-value"' in redacted
    # Collected so that printed copies in notebook outputs are removed too.
    assert secrets == {
        "config-secret",
        "credentials-secret",
        "nested-secret",
        "attribute-secret",
    }


def test_redact_inline_cli_secret_is_collected():
    secrets: set[str] = set()
    redacted = redact(
        'subprocess.run(["tool", "--token=cli-secret", "--mode=fast"])',
        "source",
        _secrets=secrets,
    )
    assert redacted == (
        'subprocess.run(["tool", "--token=***REDACTED***", "--mode=fast"])'
    )
    assert secrets == {"cli-secret"}


def test_redact_html_allows_safe_code_references():
    from lamindb.core._secret_redaction import _redact_html, _UnsafeRunArtifact

    def code(source):
        return f'<div class="jp-InputArea-editor"><pre><span>{source}</span><br></pre></div>'

    for safe in ['api_key = os.environ["API_KEY"]', "token = get_token()"]:
        assert _redact_html(code(safe)) == code(safe)
    for unsafe in [
        code('api_key = "hard-coded-value"'),
        code("x = 1") + "<pre>token: printed-value</pre>",
        '<div class="iopre"><span>apikey=</span><span>not-a-variable</span></div>',
        "<pre>password:<br>printed-value</pre>",
    ]:
        with pytest.raises(_UnsafeRunArtifact):
            _redact_html(unsafe)


def test_redact_html_does_not_join_text_across_blocks():
    """A redacted shell command and the following output are separate blocks.

    Joining every text node made `apikey: ***REDACTED***` run into the next
    label, so the report was skipped even though no secret remained.
    """
    from lamindb.core._secret_redaction import _redact_html

    html = (
        '<div class="io">'
        '<div class="iotag">IN</div>'
        '<div class="iopre">"apikey": ***REDACTED***</div>'
        '<div class="iotag">OUT</div>'
        '<div class="iopre">handle ada\ntoken_present True</div>'
        "</div>"
    )
    assert _redact_html(html) == html


def test_validate_jsonl_ignores_escaped_newline_before_redacted_key(tmp_path):
    """JSON `\\nAPIKEY` is a newline, not a key named nAPIKEY."""
    from lamindb.core._secret_redaction import (
        _UnsafeRunArtifact,
        _validate_run_artifact,
    )

    path = tmp_path / "trace.jsonl"
    path.write_text('{"command": "\\nAPIKEY = \\"***REDACTED***\\""}\n')
    assert _validate_run_artifact(path) == path
    path.write_text('{"command": "APIKEY = \\"real-secret\\""}\n')
    with pytest.raises(_UnsafeRunArtifact, match="detected secret"):
        _validate_run_artifact(path)


def test_validate_run_artifact_rejects_unsafe_files(tmp_path):
    from lamindb.core._secret_redaction import (
        _UnsafeRunArtifact,
        _validate_run_artifact,
    )

    folder = tmp_path / "env"
    (folder / "nested").mkdir(parents=True)
    (folder / "nested" / "pip.txt").write_text("numpy==2.0\n")
    assert _validate_run_artifact(folder) == folder
    (tmp_path / "binary.txt").write_bytes(b"\xff\xfe")
    (tmp_path / "link.txt").symlink_to(folder / "nested" / "pip.txt")
    (folder / "link.txt").symlink_to(folder / "nested" / "pip.txt")
    for unsafe in [
        "s3://bucket/report.html",
        tmp_path / "binary.txt",
        tmp_path / "link.txt",
        folder,
    ]:
        with pytest.raises(_UnsafeRunArtifact):
            _validate_run_artifact(unsafe)


def test_redact_html_and_notebook_edge_cases():
    from types import SimpleNamespace

    from lamindb.core._secret_redaction import (
        _redact_html,
        _redact_notebook,
        _UnsafeRunArtifact,
    )

    with pytest.raises(_UnsafeRunArtifact):
        _redact_html("<p>ok</p><!-- token: hidden-value -->")
    output = {
        "output_type": "display_data",
        "data": {"text/html": ["<b>", "ok</b>"], "text/plain": ["ok"]},
        "metadata": {"width": 3},
    }
    notebook = SimpleNamespace(
        cells=[SimpleNamespace(cell_type="code", source="x = 1", outputs=[output])]
    )
    _redact_notebook(notebook)
    assert output["data"]["text/html"] == "<b>ok</b>"
    assert output["metadata"] == {"width": 3}
    # A blank value picked up from odd source must not redact every space.
    output = {"output_type": "stream", "name": "stdout", "text": "a b c\n"}
    notebook = SimpleNamespace(
        cells=[
            SimpleNamespace(
                cell_type="code",
                source='run(["tool", "--token=" "value"])',
                outputs=[output],
            )
        ]
    )
    _redact_notebook(notebook)
    assert output["text"] == "a b c\n"


def test_redact_source_commands_edge_cases():
    secrets: set[str] = set()
    source = 'run([f"--token=static-value"])\n%env MODE=fast\n'
    redacted = redact(source, "source", _secrets=secrets)
    assert 'f"--token=***REDACTED***"' in redacted
    assert "%env MODE=fast" in redacted
    assert secrets == {"static-value"}
    # Unbalanced shell quotes must not break redaction.
    for source in ['!tool --token "unclosed', '%%script "bash\necho hi']:
        assert isinstance(redact(source, "source"), str)


def test_redact_text_after_log_prefix():
    assert redact("INFO: password=hunter2") == "INFO: password=***REDACTED***"
    assert redact("Error: token: abc123def") == "Error: token: ***REDACTED***"
    assert redact("a: b: api_key=x1y2z3") == "a: b: api_key=***REDACTED***"
    assert redact("INFO: mode=fast") == "INFO: mode=fast"


def test_redact_secret_assignments_ignores_annotations_and_forwarding():
    source_code = """
def run(api_key: str) -> None:
    raise RuntimeError("fail")

run_agent(
    api_key=api_key,
)
"""
    redacted = redact(source_code, "source")
    # Do not treat Python type annotations or argument forwarding as hardcoded secrets.
    assert redacted == source_code
    assert "def run(api_key: str) -> None:" in redacted
    assert "api_key=api_key," in redacted


def test_redact_secret_assignments_redacts_provider_api_key_names():
    source_code = """
LAMIN_API_KEY = "lamin-super-secret"
OPENAI_API_KEY = "openai-super-secret"
ANTHROPIC_API_KEY = "anthropic-super-secret"
GEMINI_API_KEY = "gemini-super-secret"
provider = "openai"
"""
    redacted = redact(source_code, "source")
    assert redacted.count("***REDACTED***") == 4
    assert 'LAMIN_API_KEY = "***REDACTED***"' in redacted
    assert 'OPENAI_API_KEY = "***REDACTED***"' in redacted
    assert 'ANTHROPIC_API_KEY = "***REDACTED***"' in redacted
    assert 'GEMINI_API_KEY = "***REDACTED***"' in redacted
    assert 'provider = "openai"' in redacted


@pytest.mark.parametrize(
    "assignment",
    [
        "api_key = {}",
        "client.token = {}",
        'os.environ["API_KEY"] = {}',
        '{{"client_secret": {}}}',
    ],
)
@pytest.mark.parametrize(
    "prefix", ["", "f", "b", "r", "rf", "br", "F", "t", "tr", "rt", "T"]
)
@pytest.mark.parametrize("quote", ['"', "'", '"""', "'''"])
def test_redact_secrets_literal_forms(assignment, prefix, quote):
    value = "SECRETVALUE{1 / 0}" if "f" in prefix.lower() else "SECRETVALUE"
    if len(quote) == 3:
        value += "\nsecond line"
    source = assignment.format(f"{prefix}{quote}{value}{quote}")
    expected = assignment.format(f"{prefix}{quote}***REDACTED***{quote}")
    assert redact(source, "source") == expected
    assert redact(expected, "source") == expected


@pytest.mark.parametrize(
    "literal",
    [
        r'"escaped\"SECRETVALUE"',
        "f\"SECRETVALUE{f'nested{1 / 0}'}\"",
        '"CANARY_" "TAIL"',
        "\"CANARY_\" 'TAIL'",
        '"CANARY_" \\\n"TAIL"',
        '"CANARY_" f"TAIL{1 / 0}"',
    ],
)
def test_redact_secrets_escaped_and_nested_quotes(literal):
    prefix = "f" if literal.startswith("f") else ""
    assert (
        redact(f"api_key = {literal}", "source")
        == f'api_key = {prefix}"***REDACTED***"'
    )


@pytest.mark.parametrize(
    "source, expected, secret",
    [
        (
            '{"token": "CANARY_" # comment\n "TAIL"}',
            '{"token": "***REDACTED***"}',
            "CANARY_TAIL",
        ),
        (
            'api_key = ((\n # before\n "CANARY_" # between\n "TAIL"\n # after\n))',
            'api_key = ((\n # before\n "***REDACTED***"\n # after\n))',
            "CANARY_TAIL",
        ),
        (
            'api_key = "CANARY"\n"ordinary"',
            'api_key = "***REDACTED***"\n"ordinary"',
            "CANARY",
        ),
        (
            'api_key = "CANARY"; "ordinary"',
            'api_key = "***REDACTED***"; "ordinary"',
            "CANARY",
        ),
    ],
)
def test_redact_concatenated_literal_boundaries(source, expected, secret):
    secrets = set()
    assert redact(source, "source", _secrets=secrets) == expected
    assert secrets == {secret}


@pytest.mark.skipif(sys.version_info < (3, 12), reason="PEP 701 requires Python 3.12")
def test_redact_secrets_fstring_reuses_quotes():
    source = 'api_key = f"SECRETVALUE{mapping["key"]}{f"nested{value}"}"'
    assert redact(source, "source") == 'api_key = f"***REDACTED***"'


@pytest.mark.parametrize(
    "example",
    [
        '# api_key = "unfinished\n',
        '"""Example: api_key = "unfinished\n"""\n',
        '# api_key = ("unfinished"\n',
    ],
)
def test_redact_secrets_incomplete_examples(example):
    source = example + 'api_key = "SECRETVALUE"\n'
    assert redact(source, "source") == example + 'api_key = "***REDACTED***"\n'


@pytest.mark.parametrize(
    "literal",
    ['t"SECRETVALUE{1 / 0}"', 'tr"SECRETVALUE{1 / 0}"', 't"CANARY_" t"TAIL{1 / 0}"'],
)
def test_redact_secrets_template_interpolation(literal):
    prefix = literal.split('"')[0]
    assert (
        redact(f"api_key = {literal}", "source")
        == f'api_key = {prefix}"***REDACTED***"'
    )


@pytest.mark.skipif(sys.version_info >= (3, 14), reason="Native template-string tokens")
def test_redact_secrets_template_does_not_partially_match_nested_quotes():
    source = 'api_key = t"{mapping["SECRETVALUE"]}"'
    assert redact(source, "source") == source


def test_redact_secrets_legacy_fstring_does_not_partially_match():
    source = 'api_key = f"{mapping["x"]}SECRETVALUE"'
    expected = 'api_key = f"***REDACTED***"' if sys.version_info >= (3, 12) else source
    assert redact(source, "source") == expected


def test_track_basic_invocation(monkeypatch, ccaplog):
    monkeypatch.setattr(
        type(ln_setup.settings.instance),
        "is_read_only_connection",
        property(lambda self: True),
    )
    ln.context._run = None
    ln.track()
    assert ln.context.run is None
    assert "skipping track(), connected in read-only mode" in ccaplog.text
    monkeypatch.undo()

    with pytest.raises(AssertionError, match="Project must be saved"):
        ln.track(project=ln.Project(name="unsaved-track-project"))
    with pytest.raises(AssertionError, match="Space must be saved"):
        ln.track(space=ln.Space(name="unsaved-track-space"))
    with pytest.raises(AssertionError, match="Branch must be saved"):
        ln.track(branch=ln.Branch(name="unsaved-track-branch"))
    with pytest.raises(AssertionError, match="Plan artifact must be saved"):
        ln.track(plan=ln.Artifact(".gitignore", description="unsaved plan"))
    with pytest.raises(InvalidArgument, match="Branch 'missing-track-branch'"):
        ln.track(branch="missing-track-branch")
    with pytest.raises(InvalidArgument, match="Plan artifact 'missing-plan.md'"):
        ln.track(plan="missing-plan.md")

    project = "non-existing project"
    with pytest.raises(ln.errors.InvalidArgument) as error:
        ln.track(project=project)
    assert (
        error.exconly()
        == f"lamindb.errors.InvalidArgument: Project '{project}' not found, either create it with `ln.Project(name='...').save()` or fix typos."
    )
    space = "non-existing space"
    with pytest.raises(ln.errors.InvalidArgument) as error:
        ln.track(space=space)
    assert (
        error.exconly()
        == f"lamindb.errors.InvalidArgument: Space '{space}', please check on the hub UI whether you have the correct `uid` or `name`."
    )

    test_transform = ln.Transform(key="test_transform").save()

    # first invocation using features
    kwargs = {"param1": 1, "param2": "my-string", "param3": 3.14}
    with pytest.raises(ValidationError) as exc:
        ln.track(transform=test_transform, features=kwargs)
    assert exc.exconly().startswith(
        """lamindb.errors.ValidationError: These keys could not be validated: ['param1', 'param2', 'param3']"""
    )
    feature1 = ln.Feature(name="param1", dtype=int).save()
    feature2 = ln.Feature(name="param2", dtype=str).save()
    feature3 = ln.Feature(name="param3", dtype=float).save()
    feature4 = ln.Feature(name="label_param", dtype=ln.Record).save()
    record = ln.Record(name="my_label").save()
    kwargs["label_param"] = "my_label"
    ln.track(transform=test_transform, features=kwargs)
    assert ln.context.run.features.get_values() == kwargs
    print(ln.context.run.features.describe(return_str=True))
    assert (
        ln.context.run.features.describe(return_str=True)
        == f"""\
Run: {ln.context.run.uid[:7]} ({ln.context.run.transform.key})
└── Features
    └── label_param         Record                   my_label
        param1              int                      1
        param2              str                      my-string
        param3              float                    3.14"""
    )
    # also call describe() plainly without further checks
    ln.context.run.describe()
    # second invocation
    kwargs = {"param1": 1, "param2": "my-string", "param3": 3.14, "param4": [1, 2]}
    param4 = ln.Feature(name="param4", dtype="int").save()
    with pytest.raises(ValidationError) as exc:
        ln.track(transform=test_transform, features=kwargs)
    assert "expected series 'param4' to have type int, got object" in exc.exconly()
    # fix param4 dtype
    param4.delete(permanent=True)
    param4 = ln.Feature(name="param4", dtype=list[int]).save()
    # re-run
    ln.track(transform=test_transform, features=kwargs)
    assert ln.context.run.features.get_values() == kwargs

    # now use the params arg
    ln.track(transform=test_transform, params=kwargs)
    assert ln.context.run.params == kwargs
    assert ln.Run.filter(params__param1=kwargs["param1"]).count() == 1

    # test that run populates things like records
    record = ln.Record(name="my-label-in-track")
    assert record.run == ln.context.run

    # test that we can call ln.finish() also for pipeline-like transforms
    run = ln.context.run
    assert run.finished_at is None
    assert run.status == "started"
    ln.finish()
    assert (
        run.finished_at is not None
    )  # context is cleared after finish(); use captured run
    assert run.status == "completed"

    # clean up
    run.delete(permanent=True)
    ln.models.RunJsonValue.filter(run__transform=test_transform).delete(permanent=True)
    ln.models.RunRecord.filter(run__transform=test_transform).delete(permanent=True)
    feature1.delete(permanent=True)
    feature2.delete(permanent=True)
    feature3.delete(permanent=True)
    feature4.delete(permanent=True)
    param4.delete(permanent=True)
    test_transform.delete(permanent=True)


def test_track_saved_project_space_and_branch():
    unique = time.time_ns()
    project = ln.Project(name=f"track-project-{unique}").save()
    space = ln.Space(name=f"track-space-{unique}").save()
    branch = ln.Branch(name=f"track-branch-{unique}").save()
    transform = ln.Transform(key=f"track-scope-{unique}").save()
    try:
        ln.track(transform=transform, project=project, space=space, branch=branch)
        assert ln.context.project == project
        assert ln.context.space == space
        assert ln.context.branch == branch
        ln.finish()
        ln.track(transform=transform, branch=branch.name, new_run=True)
        assert ln.context.branch.name == branch.name
        ln.finish()
    finally:
        ln.context._run = None
        ln.context._project = None
        ln.context._space = None
        ln.context._branch = None
        ln.Run.filter(transform=transform).delete(permanent=True)
        transform.delete(permanent=True)
        project.delete(permanent=True)
        branch.delete(permanent=True)
        space.delete(permanent=True)


def test_track_accepts_initiated_by_run_uid():
    unique = time.time_ns()
    parent_transform = ln.Transform(key=f"parent-run-{unique}").save()
    child_transform = ln.Transform(key=f"child-run-{unique}").save()
    parent_run = ln.Run(transform=parent_transform).save()
    try:
        ln.track(
            transform=child_transform,
            initiated_by_run=parent_run.uid,
            new_run=True,
        )
        assert ln.context.run is not None
        assert ln.context.run.initiated_by_run is not None
        assert ln.context.run.initiated_by_run.uid == parent_run.uid
        ln.finish()
        with pytest.raises(InvalidArgument) as error:
            ln.track(
                transform=child_transform,
                initiated_by_run="does-not-exist",
                new_run=True,
            )
        assert error.exconly().startswith(
            "lamindb.errors.InvalidArgument: Run 'does-not-exist' not found"
        )
    finally:
        ln.context._run = None
        ln.Run.filter(transform=child_transform).delete(permanent=True)
        parent_run.delete(permanent=True)
        child_transform.delete(permanent=True)
        parent_transform.delete(permanent=True)


def test_track_uses_initiated_by_run_uid_from_env(monkeypatch: pytest.MonkeyPatch):
    unique = time.time_ns()
    parent_transform = ln.Transform(key=f"parent-run-env-{unique}").save()
    child_transform = ln.Transform(key=f"child-run-env-{unique}").save()
    parent_run = ln.Run(transform=parent_transform).save()
    try:
        monkeypatch.setenv("LAMIN_INITIATED_BY_RUN_UID", parent_run.uid)
        ln.track(transform=child_transform, new_run=True)
        assert ln.context.run is not None
        assert ln.context.run.initiated_by_run is not None
        assert ln.context.run.initiated_by_run.uid == parent_run.uid
        ln.finish()
    finally:
        ln.context._run = None
        ln.Run.filter(transform=child_transform).delete(permanent=True)
        parent_run.delete(permanent=True)
        child_transform.delete(permanent=True)
        parent_transform.delete(permanent=True)


@pytest.mark.parametrize("pass_plan_as_key", [False, True], ids=["artifact", "key"])
def test_track_with_plan_links_run(tmp_path, pass_plan_as_key):
    unique = time.time_ns()
    plan_path = tmp_path / f"my-agent-plan-{unique}.md"
    plan_path.write_text("# Agent plan\n\n- Step 1\n")
    plan_artifact = ln.Artifact(
        plan_path,
        key=f".plans/my-agent-plan-{unique}.md",
        kind="plan",
    ).save()
    transform = ln.Transform(key=f"test-track-with-plan-{unique}").save()
    try:
        plan = plan_artifact.key if pass_plan_as_key else plan_artifact
        ln.track(transform=transform, plan=plan)
        run = ln.context.run
        assert run.plan is not None
        assert run.plan.uid == plan_artifact.uid
        run_from_db = ln.Run.get(uid=run.uid)
        assert run_from_db.plan is not None
        assert run_from_db.plan.uid == plan_artifact.uid
        ln.finish()
    finally:
        ln.context._run = None
        ln.Run.filter(transform=transform).delete(permanent=True)
        plan_artifact.delete(permanent=True)
        transform.delete(permanent=True)


def test_track_notebook_colab():
    notebook_path = "/fileId=1KskciVXleoTeS_OGoJasXZJreDU9La_l"
    ln.context._track_notebook(path_str=notebook_path)


def test_track_notebook_untitled():
    notebook_path = "Untitled.ipynb"
    with pytest.raises(RuntimeError) as error:
        ln.context._track_notebook(path_str=notebook_path)
    assert (
        "Your notebook file name is 'Untitled.ipynb', please rename it before tracking. You might have to re-start your notebook kernel."
        in error.exconly()
    )


def test_detect_and_process_source_code_file_returns_key_from_module_for_package():
    """When path is inferred from stack and caller __name__ has '.', key_from_module is module path."""
    script_path = str(SCRIPTS_DIR / "script-to-test-versioning.py")
    mock_frame = MagicMock()
    mock_frame.f_globals = {"__name__": "mypackage.mymodule"}
    with patch("inspect.stack") as mock_stack:
        mock_stack.return_value = [
            MagicMock(),
            MagicMock(),
            (
                mock_frame,
                script_path,
                MagicMock(),
                MagicMock(),
                MagicMock(),
                MagicMock(),
            ),
        ]
        path, kind, ref, ref_type, key_from_module = (
            detect_and_process_source_code_file(path=None)
        )
    assert key_from_module == "pypackages/mypackage/mymodule.py"
    assert path == Path(script_path)


def test_detect_and_process_source_code_file_returns_none_key_for_script(monkeypatch):
    """When path is inferred from stack and caller __name__ has no '.', key_from_module is None."""
    script_path = str(SCRIPTS_DIR / "script-to-test-versioning.py")
    mock_frame = MagicMock()
    mock_frame.f_globals = {"__name__": "__main__"}
    with patch("inspect.stack") as mock_stack:
        mock_stack.return_value = [
            MagicMock(),
            MagicMock(),
            (
                mock_frame,
                script_path,
                MagicMock(),
                MagicMock(),
                MagicMock(),
                MagicMock(),
            ),
        ]
        path, kind, ref, ref_type, key_from_module = (
            detect_and_process_source_code_file(path=None)
        )
    assert key_from_module is None
    assert ref is None

    monkeypatch.setattr(
        "lamindb.core._context.settings._sync_git_repo",
        "https://github.com/laminlabs/lamindb",
    )
    monkeypatch.setattr(
        "lamindb.core._context.get_transform_reference_from_git_repo",
        lambda tracked_path: f"https://github.com/laminlabs/lamindb/blob/abc/{tracked_path.name}",
    )
    path, kind, ref, ref_type, key_from_module = detect_and_process_source_code_file(
        path=script_path
    )
    assert path == Path(script_path)
    assert kind == "script"
    assert (
        ref == f"https://github.com/laminlabs/lamindb/blob/abc/{Path(script_path).name}"
    )
    assert ref_type == "url"
    assert key_from_module is None


def test_finish_before_track():
    ln.context._run = None
    with pytest.raises(TrackNotCalled) as error:
        ln.finish()
    assert "Please run `ln.track()` before `ln.finish()" in error.exconly()


def test_invalid_transform_kind():
    transform = ln.Transform(key="test transform")
    ln.track(transform=transform)
    run = ln.context.run
    ln.context._path = None
    ln.context.run.transform.kind = "script"
    with pytest.raises(ValueError) as error:
        ln.finish()
    assert "Transform type is not allowed to be" in error.exconly()
    assert run.status == "started"

    # unset to remove side effects
    ln.context._run = None


def test_finish_explicit_transform_marks_completed():
    unique = time.time_ns()
    transform = ln.Transform(
        key=f"explicit-pipeline-{unique}", version_tag="1", kind="pipeline"
    ).save()
    run = None
    try:
        ln.track(transform)
        run = ln.context.run
        assert run is not None
        assert run.finished_at is None
        assert run.status == "started"

        ln.finish()

        assert ln.context.run is None
        assert run.finished_at is not None
        assert run._status_code == 0
        assert run.status == "completed"

        reloaded = ln.Run.get(uid=run.uid)
        assert reloaded.finished_at is not None
        assert reloaded._status_code == 0
        assert reloaded.status == "completed"
    finally:
        ln.context._run = None
        ln.context._transform = None
        ln.context._uid = None
        ln.context._path = None
        if run is not None:
            run.delete(permanent=True)
        transform.delete(permanent=True)


def test_create_or_load_transform():
    title = "title"
    version = "2.0"
    uid = "NJvdsWWbJlZS0000"
    context.uid = uid
    context.version = version
    context._path = Path("my-test-transform-create-or-load.py")
    context._path.touch(exist_ok=True)
    transform, _ = ln.Transform._create_or_load_from_source(
        path=context._path,
        description=title,
        transform_kind="notebook",
        uid=context.uid,
        version=context.version,
    )
    assert transform.uid == uid
    assert transform.version_tag == version
    assert transform.description == title
    transform, _ = ln.Transform._create_or_load_from_source(
        path=context._path,
        description=title,
        uid=context.uid,
        version=context.version,
    )
    assert transform.uid == uid
    assert transform.version_tag == version
    assert transform.description == title

    # now, test an updated transform name
    transform, _ = ln.Transform._create_or_load_from_source(
        path=context._path,
        description="updated title",
        uid=context.uid,
        version=context.version,
    )
    assert transform.uid == uid
    assert transform.version_tag == version
    assert transform.description == "updated title"

    # unset to remove side effects
    ln.context._uid = None
    ln.context._run = None
    ln.context._transform = None
    ln.context._path.unlink()
    ln.context._path = None


def test_create_or_load_transform_uses_filename_when_outside_dev_dir(tmp_path):
    previous_dev_dir = ln_setup.settings.dev_dir
    path_outside_dev_dir = tmp_path / f"outside-{time.time_ns()}.py"
    path_outside_dev_dir.write_text("print('track test')\n")
    dev_dir = tmp_path / "configured-dev-dir"
    dev_dir.mkdir()
    transform: ln.Transform | None = None
    try:
        ln_setup.settings.dev_dir = dev_dir
        context._path = path_outside_dev_dir
        transform, _ = ln.Transform._create_or_load_from_source(
            path=context._path,
            description="outside dev dir test",
        )
        assert transform.key == path_outside_dev_dir.name
    finally:
        ln_setup.settings.dev_dir = previous_dev_dir
        ln.context._uid = None
        ln.context._run = None
        ln.context._transform = None
        ln.context._path = None
        if transform is not None:
            transform.delete(permanent=True)


def test_create_or_load_transform_uses_dev_dir_relative_key_for_relative_path(tmp_path):
    previous_dev_dir = ln_setup.settings.dev_dir
    previous_cwd = Path.cwd()
    path_in_dev_dir = tmp_path / "flows" / f"track-{time.time_ns()}.py"
    path_in_dev_dir.parent.mkdir(parents=True, exist_ok=True)
    path_in_dev_dir.write_text("print('track relative key test')\n")
    transform: ln.Transform | None = None
    try:
        ln_setup.settings.dev_dir = tmp_path
        os.chdir(tmp_path)
        context._path = Path("flows") / path_in_dev_dir.name
        transform, _ = ln.Transform._create_or_load_from_source(path=context._path)
        assert transform.key == f"flows/{path_in_dev_dir.name}"
    finally:
        os.chdir(previous_cwd)
        ln_setup.settings.dev_dir = previous_dev_dir
        ln.context._uid = None
        ln.context._run = None
        ln.context._transform = None
        ln.context._path = None
        if transform is not None:
            transform.delete(permanent=True)


def test_run_scripts():
    # regular execution
    result = subprocess.run(  # noqa: S602
        f"python {SCRIPTS_DIR / 'script-to-test-versioning.py --param 42'}",
        shell=True,
        capture_output=True,
    )
    assert result.returncode == 0
    assert "created Transform('Ro1gl7n8YrdH0000'" in result.stdout.decode()
    assert "started new Run(" in result.stdout.decode()
    transform = ln.Transform.get("Ro1gl7n8YrdH0000")
    assert transform.latest_run.cli_args == "--param 42"
    assert transform.source_code is not None
    assert "ln.track(" in transform.source_code

    # updated key (filename change)
    result = subprocess.run(  # noqa: S602
        f"python {SCRIPTS_DIR / 'script-to-test-filename-change.py'}",
        shell=True,
        capture_output=True,
    )
    assert result.returncode == 0
    assert "renaming transform" in result.stdout.decode()
    transform = ln.Transform.get(key__endswith="script-to-test-filename-change.py")
    assert transform.latest_run.cli_args is None

    # version already taken
    result = subprocess.run(  # noqa: S602
        f"python {SCRIPTS_DIR / 'duplicate1/script-to-test-versioning.py'}",
        shell=True,
        capture_output=True,
    )
    assert result.returncode == 1
    assert (
        "✗ version '1' is already taken by Transform('Ro1gl7n8YrdH0000'); please set another version, e.g., ln.context.version = '1.1'"
        in result.stderr.decode()
    )

    # regular version bump
    result = subprocess.run(  # noqa: S602
        f"python {SCRIPTS_DIR / 'duplicate2/script-to-test-versioning.py'}",
        shell=True,
        capture_output=True,
    )
    assert result.returncode == 0
    assert "created Transform('Ro1gl7n8YrdH0002'" in result.stdout.decode()
    assert "started new Run(" in result.stdout.decode()
    assert not ln.Transform.get("Ro1gl7n8YrdH0001").is_latest
    assert ln.Transform.get("Ro1gl7n8YrdH0002").is_latest

    # inconsistent version
    result = subprocess.run(  # noqa: S602
        f"python {SCRIPTS_DIR / 'duplicate3/script-to-test-versioning.py'}",
        shell=True,
        capture_output=True,
    )
    assert result.returncode == 1
    assert (
        "Transform is already tagged with version 2, but you passed 3"
        in result.stderr.decode()
    )

    # multiple folders, do not match the key because of the folder structure
    ln.Transform.filter(key__endswith="script-to-test-versioning.py").update(
        key="teamA/script-to-test-versioning.py"
    )

    # TODO: repurpose the two following tests because now in presence of dev-dir (August 2026),
    # they don't lead to the same transform anymore
    # this test creates a transform with key script-to-test-versioning.py at the root level
    result = subprocess.run(  # noqa: S602
        f"python {SCRIPTS_DIR / 'duplicate4/script-to-test-versioning.py'}",
        shell=True,
        capture_output=True,
    )
    assert result.returncode == 0
    transform = ln.Transform.get(
        key__endswith="duplicate4/script-to-test-versioning.py"
    )

    # multiple folders, match the key, also test is finished
    result = subprocess.run(  # noqa: S602
        f"python {SCRIPTS_DIR / 'duplicate5/script-to-test-versioning.py'}",
        shell=True,
        capture_output=True,
    )
    assert result.returncode == 0
    transform = ln.Transform.get(
        key__endswith="duplicate5/script-to-test-versioning.py"
    )
    assert transform.latest_run.finished_at is not None
    assert transform.latest_run.report is not None
    assert "finished script output" in transform.latest_run.report.path.read_text()


def test_run_external_script():
    script_path = "sub/lamin-cli/tests/scripts/run-track-and-finish-sync-git.py"
    result = subprocess.run(  # noqa: S602
        f"python {script_path}",
        shell=True,
        capture_output=True,
    )
    print(result.stdout.decode())
    print(result.stderr.decode())
    assert result.returncode == 0
    assert "created Transform" in result.stdout.decode()
    assert "started new Run" in result.stdout.decode()
    transform = ln.Transform.get(key__endswith="run-track-and-finish-sync-git.py")
    # the algorithm currently picks different commits depending on the state of the repo
    # any of these commits are valid
    assert transform.uid == "m5uCHTTpJnjQ0000"
    assert transform.reference.endswith(
        "/tests/scripts/run-track-and-finish-sync-git.py"
    )
    assert transform.reference.startswith(
        "https://github.com/laminlabs/lamin-cli/blob/"
    )
    assert transform.reference_type == "url"
    assert transform.description == "My good script"
    # ensure that the source code is not saved as an output artifact
    assert transform.latest_run.output_artifacts.count() == 0
    assert transform.runs.count() == 1
    assert transform.hash == "VC1oTPcaVSrzNrXUT9p4qw"


@pytest.mark.parametrize("type", ["notebook", "script"])
def test_track_notebook_or_script_manually(type):
    transform = ln.Transform(key="My notebook", kind=type)
    with pytest.raises(ValueError) as error:
        ln.track(transform=transform)
    assert (
        error.exconly()
        == "ValueError: Use `ln.track()` without passing transform in a notebook or script - metadata is automatically parsed"
    )


def test_clean_r_notebook_html():
    orig_notebook_path = NOTEBOOKS_DIR / "basic-r-notebook.Rmd.html"
    content = orig_notebook_path.read_text()
    orig_notebook_path.write_text(content.replace("SHORTCUT", get_shortcut()))
    comparison_path = NOTEBOOKS_DIR / "basic-r-notebook.Rmd.cleaned.html"
    compare = comparison_path.read_text()
    comparison_path.unlink()
    title_text, cleaned_path = clean_r_notebook_html(orig_notebook_path)
    assert comparison_path == cleaned_path
    assert title_text == "My exemplary R analysis"
    assert compare == cleaned_path.read_text()  # check that things have been stripped
    comparison_path.write_text(compare)
    orig_notebook_path.write_text(content.replace(get_shortcut(), "SHORTCUT"))


@pytest.mark.parametrize("inject_responsive_table_css", [False, True])
@pytest.mark.parametrize(
    "byte_secret",
    [
        b"REPORT_SECRET_BYTES",
        b"REPORT_SECRET_BYTES_\xc3\xa9\n'\"",
        b"REPORT_SECRET_BYTES_\xff",
    ],
)
def test_notebook_report_redacts_source(
    tmp_path, inject_responsive_table_css, byte_secret
):
    from html import escape

    import nbformat
    from lamindb.core._finish import notebook_to_report, notebook_to_script

    escaped_secrets = [
        "REPORT_SECRET_\nESCAPED",
        r"REPORT_SECRET_\BACKSLASH",
        "REPORT_SECRET_\t'\"<&",
    ]
    magic_values = ["CANARY_MAGIC", '"CANARY_MAGIC_QUOTED"', r"CANARY_MAGIC\RAW"]
    commands = []
    for prefix in (
        "!",
        "!!",
        "result = !",
        "%sx ",
        "result = %sx ",
        "%run ",
        "%%bash\n",
        "%%sh\n",
        "%%script bash\n",
    ):
        for argument in (
            "--token {secret}",
            "--token='{secret}'",
            '--token "{secret}"',
            "--token \\\n  {secret}",
            "https://user:{secret}@example.org/pkg",
            "{secret}",
        ):
            index = len(commands)
            secret = (
                "ghp_" + str(index).zfill(36)
                if argument == "{secret}"
                else f"CANARY_COMMAND_{index}"
            )
            commands.append((prefix + "tool " + argument.format(secret=secret), secret))
    commands.extend(
        [
            ("!export API_KEY=CANARY_EXPORT", "CANARY_EXPORT"),
            ("!API_KEY=CANARY_INLINE tool", "CANARY_INLINE"),
            ("result = !API_KEY=CANARY_CAPTURE tool", "CANARY_CAPTURE"),
            ("%%bash\nAPI_KEY=CANARY_CELL tool", "CANARY_CELL"),
            ("!export API_KEY='CANARY QUOTED'", "CANARY QUOTED"),
            (r"!API_KEY=CANARY\ ESCAPED tool", "CANARY ESCAPED"),
            (r"!tool --token CANARY\ SPACE", "CANARY SPACE"),
            (r"!tool --token=CANARY\ OPTION", "CANARY OPTION"),
            ('url = "https://user:CANARY_URL@example.org/pkg"', "CANARY_URL"),
            ("api_key = `CANARY_BACKTICK`", "CANARY_BACKTICK"),
            ('os.putenv("API_KEY", "CANARY_PUTENV")', "CANARY_PUTENV"),
            (
                'os.environ.setdefault("API_KEY", "CANARY_SETDEFAULT")',
                "CANARY_SETDEFAULT",
            ),
            ('!export API_KEY=CANARY_OPERATOR; echo "$API_KEY"', "CANARY_OPERATOR"),
            (
                '%%bash\nAPI_KEY=CANARY_CELL_OPERATOR;echo "$API_KEY"',
                "CANARY_CELL_OPERATOR",
            ),
            ('!tool --token "CANARY;QUOTED";echo done', "CANARY;QUOTED"),
            (r"!tool --token CANARY\;ESCAPED;echo done", "CANARY;ESCAPED"),
            ("%run script.py --token CANARY;ARGUMENT", "CANARY;ARGUMENT"),
        ]
    )
    for command, secret in commands:
        detected = set()
        cleaned = redact(command, "source", _secrets=detected)
        assert secret not in cleaned
        assert secret in detected
        assert redact(cleaned, "source") == cleaned
    rich_outputs = [
        "<span>REPORT_</span><span>SECRET_123</span>",
        "<span>REPORT&#95;</span><span>SECRET&#95;123</span>",
        "<span>REPORT_SECRET_</span><span>\\nESCAPED</span>",
    ]
    printed = [
        "REPORT_SECRET_123 REPORT_SECRET_789{escaped}SUFFIX ordinary_value prose_word raw_word",
        repr(byte_secret),
    ]
    try:
        printed.append(byte_secret.decode("utf-8"))
    except UnicodeDecodeError:
        pass
    notebook = nbformat.v4.new_notebook(
        cells=[
            nbformat.v4.new_markdown_cell(
                'Ordinary report text. Example: api_key = "prose_word"'
            ),
            nbformat.v4.new_raw_cell('Example: password = "raw_word"'),
            nbformat.v4.new_markdown_cell(
                'Example: `api_key = "REPORT_SECRET_MARKDOWN"`\n'
                'Use "api_key = "REPORT_SECRET_PROSE"" in the config.\n'
            ),
            nbformat.v4.new_raw_cell(
                'Use "api_key = "REPORT_SECRET_RAW"" in the config.',
                metadata={"raw_mimetype": "text/html"},
            ),
            *[
                nbformat.v4.new_code_cell(
                    f'password = "{output.output_type}"', outputs=[output]
                )
                for output in (
                    nbformat.v4.new_output("stream", name="stdout", text="stream"),
                    nbformat.v4.new_output(
                        "display_data", data={"text/plain": "display_data"}
                    ),
                    nbformat.v4.new_output(
                        "execute_result",
                        execution_count=1,
                        data={"text/plain": "execute_result"},
                    ),
                    nbformat.v4.new_output(
                        "error",
                        ename="ValueError",
                        evalue="error",
                        traceback=["error"],
                    ),
                )
            ],
            nbformat.v4.new_code_cell('api_key = "REPORT_" "SECRET_123"'),
            nbformat.v4.new_code_cell('password = """REPORT_SECRET_456"""'),
            nbformat.v4.new_code_cell(
                'access_token = f"REPORT_SECRET_789{{escaped}}" "SUFFIX"'
            ),
            nbformat.v4.new_code_cell(f"client_secret = {byte_secret!r}"),
            nbformat.v4.new_code_cell(
                "print(value)",
                outputs=[
                    nbformat.v4.new_output(
                        "stream",
                        name="stdout",
                        text="password: correct horse battery staple\n",
                    ),
                    nbformat.v4.new_output(
                        "stream", name="stdout", text="token: [BRACKET_CANARY]"
                    ),
                    *[
                        nbformat.v4.new_output(
                            "stream", name="stdout", text=f"password: {value}"
                        )
                        for value in (
                            "\n  MULTILINE_CANARY",
                            "|\n  MULTILINE_CANARY",
                            "first part\n  MULTILINE_CANARY",
                        )
                    ],
                ],
            ),
            *[
                nbformat.v4.new_code_cell(
                    command,
                    outputs=[
                        nbformat.v4.new_output("stream", name="stdout", text=secret)
                    ],
                )
                for command, secret in commands
            ],
            *[
                nbformat.v4.new_code_cell(
                    f"%env API_KEY{separator}  {secret}  ",
                    outputs=[
                        nbformat.v4.new_output("stream", name="stdout", text=secret),
                        nbformat.v4.new_output(
                            "display_data", data={"text/plain": repr(secret)}
                        ),
                    ],
                )
                for separator in ("=", " ")
                for secret in magic_values
            ],
            *[
                nbformat.v4.new_code_cell(
                    f"api_key = {secret!r}",
                    outputs=[
                        nbformat.v4.new_output(
                            "execute_result",
                            execution_count=1,
                            data={
                                "text/plain": repr(secret),
                                "text/html": escape(repr(secret)),
                            },
                        )
                    ],
                )
                for secret in escaped_secrets
            ],
            nbformat.v4.new_code_cell(
                "display(result)",
                outputs=[
                    *[
                        nbformat.v4.new_output(
                            "display_data", data={"text/html": value}
                        )
                        for value in rich_outputs
                    ],
                    nbformat.v4.new_output(
                        "display_data", data={"text/html": "<b>Safe rich output</b>"}
                    ),
                ],
            ),
            nbformat.v4.new_code_cell(
                'print("ordinary_value")',
                outputs=[
                    nbformat.v4.new_output(
                        "stream",
                        name="stdout",
                        text="\n".join(printed),
                    )
                ],
            ),
        ]
    )
    path, report = tmp_path / "report.ipynb", tmp_path / "report.html"
    nbformat.write(notebook, path)
    original = path.read_bytes()
    saved_source = redact(notebook_to_script("test", path), "source")
    assert "REPORT_SECRET_" not in saved_source
    assert all(secret not in saved_source for _, secret in commands)

    notebook_to_report(path, report, inject_responsive_table_css)

    html = report.read_text()
    assert "REPORT_SECRET_" not in html
    assert "SECRET_123" not in html and "SUFFIX" not in html
    assert "CANARY_MAGIC" not in html
    assert "horse battery staple" not in html
    assert "BRACKET_CANARY" not in html
    assert "MULTILINE_CANARY" not in html
    assert all(secret not in html for _, secret in commands)
    # Markdown may render the asterisks as emphasis.
    assert html.count("REDACTED") == (
        23
        + len(printed)
        + 2 * len(escaped_secrets)
        + len(rich_outputs)
        + 6 * len(magic_values)
        + 2 * len(commands)
    )
    assert "<b>Safe rich output</b>" in html
    assert "Ordinary report text" in html
    assert "prose_word" in html and "raw_word" in html
    assert "ordinary_value" in html
    assert path.read_bytes() == original


@pytest.mark.parametrize(
    "source, rendered, has_secret",
    [
        ('value = "ordinary_value"', 'value = "ordinary_value"', False),
        ('api_key = "REPORT_SECRET_123"', 'api_key = "REPORT_SECRET_123"', True),
        ('api_key = "REPORT_SECRET_123"', "REPORT_SECRET_123", True),
    ],
)
@pytest.mark.parametrize("existing_report", [False, True, "duplicate"])
def test_r_report_skips_secrets(
    tmp_path, monkeypatch, ccaplog, source, rendered, has_secret, existing_report
):
    from lamindb.core._finish import save_context_core

    path = tmp_path / ("report.qmd" if existing_report else "report.Rmd")
    path.write_text(f"```{{r}}\n{source}\n```\n")
    report = path.with_suffix(".html")
    report.write_text(f"<html><body><pre>{rendered}</pre></body></html>")
    original = report.read_bytes()
    run = MagicMock(
        uid="report-redaction-test", report_id=1 if existing_report else None
    )
    run.report.hash = "old-report-hash"
    old_report = run.report
    duplicate = MagicMock() if existing_report == "duplicate" else None
    old_report.replace.return_value = duplicate
    transform = MagicMock(id=1)
    transform._update_source_code_from_path.return_value = None
    monkeypatch.setattr(
        type(ln_setup.settings), "cache_dir", property(lambda _: tmp_path)
    )
    monkeypatch.setattr(ln.settings, "verbosity", ln.settings.verbosity)
    monkeypatch.setattr(
        ln.settings.creation, "artifact_silence_missing_run_warning", True
    )
    monkeypatch.setattr("builtins.input", lambda _: "y")

    with patch.object(ln, "Artifact") as artifact:
        save_context_core(run=run, transform=transform, filepath=path, from_cli=True)
        assert artifact.called is (not has_secret and not existing_report)
    assert old_report.replace.called is (not has_secret and bool(existing_report))
    if not has_secret and duplicate is not None:
        assert run.report is duplicate
    assert run.report.save.called is (not has_secret)
    assert ("skipping run attachment" in ccaplog.text) is has_secret
    transform._update_source_code_from_path.assert_called_once_with(path)
    run.save.assert_called_once()
    assert report.read_bytes() == original


def test_notebook_to_script_notebooknode_metadata(tmp_path):
    """Test that notebook_to_script handles NotebookNode metadata.

    https://github.com/laminlabs/lamindb/issues/3480
    """
    import nbformat
    from lamindb.core._finish import notebook_to_script

    nb = nbformat.v4.new_notebook()
    nb.metadata["kernelspec"] = nbformat.NotebookNode({"display_name": "python3"})
    notebook_path = tmp_path / "test.ipynb"
    nbformat.write(nb, notebook_path)

    # This would raise RepresenterError without metadata.clear()
    result = notebook_to_script("Test", notebook_path)
    assert result is not None
    assert "NotebookNode" not in result


class MockRun:
    def __init__(self, uid):
        self.uid = uid
        self.space = ln_setup.settings.instance.storage.record.space
        self.report = None
        self.saved = False

    def save(self):
        self.saved = True


def test_logstream_tracker_multiple():
    tracker1 = LogStreamTracker()
    tracker2 = LogStreamTracker()
    tracker3 = LogStreamTracker()

    try:
        # Start trackers one by one and print messages
        print("Initial stdout")

        tracker1.start(MockRun("run1"))
        print("After starting tracker1")

        tracker2.start(MockRun("run2"))
        print("After starting tracker2")

        tracker3.start(MockRun("run3"))
        print("After starting tracker3")

        print("Testing stderr", file=sys.stderr)

        time.sleep(0.1)

        # Clean up in reverse order
        tracker3.finish()
        tracker2.finish()
        tracker1.finish()

        # Verify log contents - each log should only contain messages after its start
        expected_contents = {
            1: [
                "After starting tracker1",
                "After starting tracker2",
                "After starting tracker3",
                "Testing stderr",
            ],
            2: ["After starting tracker2", "After starting tracker3", "Testing stderr"],
            3: ["After starting tracker3", "Testing stderr"],
        }

        for i in range(1, 4):
            log_path = Path(ln_setup.settings.cache_dir / f"run_logs_run{i}.txt")
            with open(log_path) as f:
                content = f.read()
                print(f"\nContents of run{i} log:")
                print(content)
                # Check each expected line is in the content
                for expected_line in expected_contents[i]:
                    assert expected_line in content, (
                        f"Expected '{expected_line}' in log {i}"
                    )

                # Check earlier messages are NOT in the content
                if i > 1:
                    assert "Initial stdout" not in content
                    assert "After starting tracker" + str(i - 1) not in content

    finally:
        # Cleanup
        for i in range(1, 4):
            log_path = Path(ln_setup.settings.cache_dir / f"run_logs_run{i}.txt")
            if log_path.exists():
                log_path.unlink()


def test_logstream_tracker_exception_handling():
    tracker = LogStreamTracker()
    original_excepthook = sys.excepthook
    run = MockRun("error")

    try:
        tracker.start(run)
        print("Before error")

        # Create and capture exception info
        exc_type = ValueError
        exc_value = ValueError("Test error")
        exc_traceback = None
        try:
            raise exc_value
        except ValueError:
            exc_traceback = sys.exc_info()[2]

        # Handle the exception - this will trigger cleanup
        tracker.handle_exception(exc_type, exc_value, exc_traceback)

        # Verify run status
        assert run.saved
        assert run.report is not None

        # Verify the content was written before cleanup
        content = run.report.cache().read_text()
        print("Log contents:", content)
        assert "Before error" in content
        assert "ValueError: Test error" in content
        assert "Traceback" in content

    finally:
        tracker.finish()
        sys.excepthook = original_excepthook
        log_path = Path(ln_setup.settings.cache_dir / f"run_logs_{run.uid}.txt")
        if log_path.exists():
            log_path.unlink()


@pytest.mark.parametrize("kind", ["logs", "report", "environment"])
def test_run_files_follow_run_space(
    tmp_path, monkeypatch, isolated_space_settings, kind
):
    from lamindb.core._finish import save_context_core, save_run_logs

    monkeypatch.setenv("LAMIN_CACHE_DIR", str(tmp_path / "cache"))
    space = ln.Space(name=f"run-files-{time.time_ns()}").save()
    storage = ln.Storage(root=tmp_path / "private").save()
    ln.Storage.filter(id=storage.id).update(space_id=space.id)
    transform = ln.Transform(key=f"run-files-{space.uid}").save()
    run = ln.Run(transform=transform)
    run.space = space
    run.save()
    source = tmp_path / "report.Rmd"
    source.write_text("# Test report")
    if kind == "logs":
        path = ln_setup.settings.cache_dir / f"run_logs_{run.uid}.txt"
    elif kind == "environment":
        path = (
            ln_setup.settings.cache_dir
            / "environments"
            / f"run_{run.uid}"
            / "run_env_pip.txt"
        )
    else:
        path = source.with_suffix(".html")
    path.parent.mkdir(parents=True, exist_ok=True)
    content = f"run file for {space.uid}"
    path.write_text(content)
    monkeypatch.setattr(transform, "_update_source_code_from_path", lambda _: None)
    field = "environment" if kind == "environment" else "report"
    try:
        if kind == "logs":
            save_run_logs(run, save_run=True)
        else:
            save_context_core(
                run=run, transform=transform, filepath=source, from_cli=True
            )
        run.refresh_from_db()
        artifact = getattr(run, field)
        assert artifact.space_id == space.id
        assert artifact.storage_id == storage.id
        assert artifact.path.read_text() == content
    finally:
        run.report = None
        run.environment = None
        run.save()
        run.delete(permanent=True)
        for artifact in ln.Artifact.filter(space=space):
            artifact.delete(permanent=True, storage=True)
        transform.delete(permanent=True)
        storage.delete()
        space.delete(permanent=True)


def test_track_environment_pixi_lock_copied_when_detected(tmp_path, monkeypatch):
    """pixi.lock is copied to cache when sys.prefix is inside .pixi/envs/; nothing
    written when sys.prefix is a normal venv or pixi.lock is absent."""
    from lamindb.core._track_environment import (
        _find_pixi_project_root,
        _track_pixi_lock,
    )

    project_root = (tmp_path / "my_project").resolve()
    (project_root / ".pixi" / "envs" / "default").mkdir(parents=True)
    (project_root / "pixi.toml").write_text("[project]\nname = 'test'\n")
    lock_content = "version: 6\nenvironments:\n  default:\n    packages: []\n"
    (project_root / "pixi.lock").write_text(lock_content)

    fake_prefix = str(project_root / ".pixi" / "envs" / "default")
    monkeypatch.setattr("lamindb.core._track_environment.sys.prefix", fake_prefix)

    # pixi env detected and lock copied
    assert _find_pixi_project_root() == project_root
    env_dir = tmp_path / "env_cache"
    assert _track_pixi_lock(env_dir) is True
    assert (env_dir / "pixi.lock").read_text() == lock_content

    # normal venv prefix → not detected, no file written
    monkeypatch.setattr(
        "lamindb.core._track_environment.sys.prefix", str(tmp_path / "venv")
    )
    monkeypatch.chdir(tmp_path)
    assert _find_pixi_project_root() is None

    # pixi detected but lock absent → not copied
    (project_root / "pixi.lock").unlink()
    monkeypatch.setattr("lamindb.core._track_environment.sys.prefix", fake_prefix)
    env_dir2 = tmp_path / "env_cache2"
    assert _track_pixi_lock(env_dir2) is False
    assert not (env_dir2 / "pixi.lock").exists()


def test_track_environment_uv_lock_copied_when_detected(tmp_path, monkeypatch):
    """uv.lock is copied when the process is a uv env. A normal venv, a missing
    lock, and an empty lock leave the cache untouched."""
    from lamindb.core._track_environment import _find_uv_lock, _track_uv_lock

    project_root = (tmp_path / "my_project").resolve()
    venv = project_root / ".venv"
    (venv / "bin").mkdir(parents=True)
    (venv / "pyvenv.cfg").write_text("home = /usr/bin\nuv = 0.7.19\n")
    lock_content = "version = 1\nrequires-python = '>=3.12'\n"
    (project_root / "uv.lock").write_text(lock_content)

    monkeypatch.setattr("lamindb.core._track_environment.sys.prefix", str(venv))
    monkeypatch.setattr(
        "lamindb.core._track_environment.sys.executable",
        str(venv / "bin" / "python"),
    )
    # Activated uv envs do not set UV. The lock is the parent of `.venv`.
    monkeypatch.delenv("UV", raising=False)
    monkeypatch.chdir(tmp_path)

    assert _find_uv_lock() == project_root / "uv.lock"
    env_dir = tmp_path / "env_cache"
    assert _track_uv_lock(env_dir) is True
    assert (env_dir / "uv.lock").read_text() == lock_content

    # `uv run` sets UV to the uv binary, which is not inside the project.
    # The lock is still found from the project virtualenv.
    monkeypatch.setenv("UV", "/opt/uv/bin/uv")
    assert _find_uv_lock() == project_root / "uv.lock"

    # UV itself lives in the project environment: parents[2] is the project.
    monkeypatch.setattr(
        "lamindb.core._track_environment.sys.prefix", str(tmp_path / "custom-env")
    )
    monkeypatch.setattr(
        "lamindb.core._track_environment.sys.executable",
        str(tmp_path / "custom-env" / "bin" / "python"),
    )
    monkeypatch.setenv("UV", str(venv / "bin" / "uv"))
    assert _find_uv_lock() == project_root / "uv.lock"

    # normal venv, UV unset → not detected, even with a lock above cwd
    monkeypatch.delenv("UV", raising=False)
    monkeypatch.chdir(project_root)
    monkeypatch.setattr(
        "lamindb.core._track_environment.sys.prefix", str(tmp_path / "venv")
    )
    monkeypatch.setattr(
        "lamindb.core._track_environment.sys.executable",
        str(tmp_path / "venv" / "bin" / "python"),
    )
    assert _find_uv_lock() is None

    # uv env but lock absent or empty → not copied
    (project_root / "uv.lock").unlink()
    monkeypatch.setenv("UV", "/opt/uv/bin/uv")
    monkeypatch.setattr("lamindb.core._track_environment.sys.prefix", str(venv))
    env_dir2 = tmp_path / "env_cache2"
    assert _track_uv_lock(env_dir2) is False
    assert not (env_dir2 / "uv.lock").exists()
    (project_root / "uv.lock").write_text("")
    assert _track_uv_lock(env_dir2) is False
    assert not (env_dir2 / "uv.lock").exists()


def test_track_environment_pip_freeze_no_empty_file_on_failure(tmp_path, monkeypatch):
    """No empty file is written when pip freeze fails (non-zero exit) or
    returns blank output — both would otherwise produce the empty-MD5 hash.
    The failure is a UserWarning, not a log line."""
    import subprocess as _subprocess

    from lamindb.core._track_environment import (
        _track_pip_freeze,
        track_python_environment,
    )

    env_dir = tmp_path / "env_cache"

    # case 1: pip missing (non-zero exit)
    def pip_missing(cmd, **kwargs):
        r = _subprocess.CompletedProcess(cmd, returncode=1)
        r.stdout = ""
        r.stderr = "No module named pip"
        return r

    with patch(
        "lamindb.core._track_environment.subprocess.run", side_effect=pip_missing
    ):
        error = _track_pip_freeze(env_dir)
    assert error is not None
    assert "No module named pip" in error
    assert not (env_dir / "run_env_pip.txt").exists()

    # case 2: pip exits 0 but blank output (empty env)
    def pip_blank(cmd, **kwargs):
        r = _subprocess.CompletedProcess(cmd, returncode=0)
        r.stdout = "   \n"
        r.stderr = ""
        return r

    with patch("lamindb.core._track_environment.subprocess.run", side_effect=pip_blank):
        error = _track_pip_freeze(env_dir)
    assert error is not None
    assert "empty output" in error
    assert not (env_dir / "run_env_pip.txt").exists()

    # the user-facing entry point warns through the warnings module
    monkeypatch.delenv("UV", raising=False)
    monkeypatch.setattr(
        "lamindb.core._track_environment.sys.prefix", str(tmp_path / "venv")
    )
    monkeypatch.chdir(tmp_path)
    monkeypatch.setenv("LAMIN_CACHE_DIR", str(tmp_path / "cache"))
    run = type("Run", (), {"uid": "pipfail"})()
    with (
        patch(
            "lamindb.core._track_environment.subprocess.run", side_effect=pip_missing
        ),
        pytest.warns(UserWarning, match="could not track Python environment"),
    ):
        track_python_environment(run)
    assert not (
        tmp_path / "cache" / "environments" / "run_pipfail" / "run_env_pip.txt"
    ).exists()


def test_logstream_tracker_cleanup_sigint_chains_to_keyboard_interrupt():
    tracker = LogStreamTracker()
    run = MockRun("sigint")
    original_excepthook = sys.excepthook

    def raising_sigint_handler(signum, frame):
        raise KeyboardInterrupt

    try:
        with (
            patch(
                "signal.getsignal",
                side_effect=[signal.SIG_DFL, raising_sigint_handler],
            ),
            patch("signal.signal"),
            patch("lamindb.core._finish.save_run_logs"),
        ):
            tracker.start(run)
            with pytest.raises(KeyboardInterrupt):
                tracker.cleanup(signo=signal.SIGINT, frame=None)
    finally:
        tracker.finish()
        sys.excepthook = original_excepthook
        log_path = Path(ln_setup.settings.cache_dir / f"run_logs_{run.uid}.txt")
        if log_path.exists():
            log_path.unlink()


# Generate from token shapes, independently of the detector's regexes.
@settings(max_examples=50, deadline=None)
@given(
    secret=st.one_of(
        st.builds(
            "{}{}".format,
            st.sampled_from(["AKIA", "ASIA"]),
            st.text("ABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789", min_size=16, max_size=16),
        ),
        st.builds(
            "{}{}".format,
            st.sampled_from(["ghp_", "gho_", "ghu_", "ghs_", "ghr_"]),
            st.text(ascii_letters + digits, min_size=36, max_size=36),
        ),
        st.text(ascii_letters + digits, min_size=22, max_size=40).map(
            "github_pat_{}".format
        ),
        st.builds(
            "{}{}".format,
            st.sampled_from(["sk-", "sk-proj-", "sk-svcacct-", "xoxb-", "xoxp-"]),
            st.text(ascii_letters + digits, min_size=24, max_size=40),
        ),
        st.text(ascii_letters, min_size=1, max_size=20).map(
            lambda subject: "eyJhbGciOiJIUzI1NiJ9."
            + base64.urlsafe_b64encode(('{"sub":"' + subject + '"}').encode())
            .decode()
            .rstrip("=")
            + ".c2lnbmF0dXJl"
        ),
        st.binary(min_size=24, max_size=48).map(
            lambda body: "-----BEGIN {0}-----\n{1}\n-----END {0}-----".format(
                "PRIVATE KEY", base64.b64encode(body).decode()
            )
        ),
        st.text(ascii_letters + digits, min_size=16, max_size=30).map(
            "https://user:{}@example.org/pkg".format
        ),
    ),
    source_context=st.booleans(),
    safe_value=st.text(ascii_letters + digits, max_size=30),
)
def test_redact_secret_formats(secret, source_context, safe_value):
    import ast

    from lamindb.core._secret_redaction import redact

    source = f"x = {secret!r}" if source_context else f"printed: {secret}"
    kind = "source" if source_context else "text"
    result = redact(source, kind)
    # Checking both representations covers escaped newlines in Python source.
    assert secret not in result and repr(secret)[1:-1] not in result
    assert redact(result, kind) == result
    if source_context:
        ast.parse(result)
    safe_source = f"ordinary_value = {safe_value!r}"
    assert redact(safe_source, "source") == safe_source


@pytest.mark.parametrize(
    "html",
    [
        "<pre>api_key &lt;- &quot;CANARY&quot;</pre>",
        '<pre><span class=kw>api_key</span> <span class=op>&lt;-</span> <span class=st>"CANARY"</span></pre>',
        "<p>" + "ghp_" + "a" * 36 + "</p>",
        "<pre><span>password=</span><span>CANARY</span></pre>",
        "<pre>password:\n  CANARY</pre>",
        "<pre>password: |\n  CANARY</pre>",
    ],
)
def test_redact_stale_r_html(html, tmp_path):
    from lamindb.core._secret_redaction import (
        _UnsafeRunArtifact,
        _validate_run_artifact,
    )

    path = tmp_path / "stale.html"
    path.write_text(html)
    with pytest.raises(_UnsafeRunArtifact, match="rendered HTML"):
        _validate_run_artifact(path)
    assert path.read_text() == html


@pytest.mark.parametrize(
    "source, kind",
    [
        ('API_KEY: str = "CANARY"', "source"),
        ('API_KEY: dict[str, str] = "CANARY"', "source"),
        ('API_KEY: Literal["="] = "CANARY"', "source"),
        ('API_KEY: (\n str\n) = "CANARY"', "source"),
        ('API_KEY = (\n    "CANARY"\n)', "source"),
        ('API_KEY: str = (("CANARY"))', "source"),
        ('client.token = (f"CANARY")', "source"),
        ('os.environ["API_KEY"] = (b"CANARY")', "source"),
        ('os.putenv("API_KEY", "CANARY")', "source"),
        ('os.environ.setdefault("API_KEY", "CANARY")', "source"),
        ('{"client_secret": (r"CANARY")}', "source"),
        ('api_key <- "CANARY"', "source"),
        ('["--token", "CANARY"]', "source"),
        ('["--token=CANARY"]', "source"),
        ("!tool --token CANARY", "source"),
        ("!!tool --token=CANARY", "source"),
        ("%run script.py --token CANARY", "source"),
        ("# !tool --token CANARY", "source"),
        ("# %run script.py --token CANARY", "source"),
        ("# !tool --token \\\n#   CANARY", "source"),
        *[
            (f"!tool --token CANARY{operator}echo done", "source")
            for operator in (";", "&&", "||", "|", ">")
        ],
        ('!export API_KEY=CANARY;echo "$API_KEY"', "source"),
        ("!tool --token=CANARY;echo done", "source"),
        ("api_key = `CANARY`", "source"),
        ("password=CANARY", "text"),
        ("token: CANARY", "text"),
        ("INFO client_secret = CANARY, count=3", "text"),
        ('{"api_key": CANARY}', "text"),
    ],
)
def test_redact_assignment_contexts(source, kind):
    from lamindb.core._secret_redaction import redact

    result = redact(source, kind)
    assert result == source.replace("CANARY", "***REDACTED***")
    assert redact(result, kind) == result
    if kind == "text":
        assert redact({"message": source}) == {"message": result}
        for secret in (
            "CANARY,SUFFIX",
            "CANARY;SUFFIX",
            "correct horse battery staple",
            "CANARY, with punctuation; and spaces",
        ):
            for text in (
                f"password={secret}",
                f"password: {secret}\ncount=3",
                f"count=3 password={secret}, name=example",
            ):
                cleaned = redact(text)
                assert cleaned == text.replace(secret, "***REDACTED***")
                assert redact(cleaned) == cleaned
        for secret in (
            "{CANARY}",
            "[CANARY]",
            "<CANARY>",
            "[{\nCANARY\n}]",
            "[CANARY",
            "\n  CANARY",
            "\nCANARY",
            "|\n  CANARY",
            ">-\n  CANARY",
            "|2+\r\n  CANARY",
            "first\n  CANARY",
            '"first"\n  CANARY',
            "first\r\n\r\n\tCANARY",
            "\r\tCANARY",
        ):
            # No structural guess: the rest of this text value is removed.
            text = f'metadata={{"password": {secret}}}\nremaining output'
            cleaned = redact(text)
            assert cleaned == 'metadata={"password": ***REDACTED***'
            assert redact(cleaned) == cleaned
        assert redact("metadata={ordinary}") == "metadata={ordinary}"
        assert (
            redact("message: |\n  ordinary output") == "message: |\n  ordinary output"
        )
        assert redact("count=3\nname: example\npassword=\n") == (
            "count=3\nname: example\npassword=\n"
        )
        assert redact("api_key: str\napi_key=api_key", "source") == (
            "api_key: str\napi_key=api_key"
        )


@pytest.mark.parametrize(
    "name", ["uv.lock", "pixi.lock", "requirements.txt", "logs.txt"]
)
@pytest.mark.parametrize("folder", [False, True])
@pytest.mark.parametrize(
    "original",
    [
        b"pkg @ https://user:CANARY@example.org/pkg\r\n",
        b"password=CANARY\r\n",
        b"token: CANARY\r\n",
        b"password=CANARY,SUFFIX\r\n",
        b"password: correct horse battery staple\r\n",
        b"password={CANARY}\r\n",
        b"token: [CANARY]\r\n",
        b"password:\r\n  CANARY\r\n",
        b"password: |\n  CANARY\n",
        b"password: first\n  CANARY\n",
    ],
)
def test_run_text_attachment_preserves_original(
    tmp_path, name, folder, original, monkeypatch, ccaplog
):
    from lamindb.core._secret_redaction import (
        _save_run_artifact,
        _validate_run_artifact,
    )

    # Neither checking nor rejecting an existing file should create a staging copy.
    def no_staging(*args, **kwargs):
        pytest.fail("redaction must not create temporary copies")

    monkeypatch.setattr("tempfile.TemporaryDirectory", no_staging)
    source = tmp_path / name
    source.write_bytes(original)
    path = tmp_path if folder else source
    assert _save_run_artifact(path, description="unsafe attachment") is None
    assert "existing file contains a detected secret" in ccaplog.text
    assert source.read_bytes() == original
    source.write_bytes(b"ordinary content\r\n")
    assert _validate_run_artifact(path) == path
    assert source.read_bytes() == b"ordinary content\r\n"


def test_redact_source_preserves_token_like_identifier():
    import ast

    from lamindb.core._secret_redaction import redact

    source = "ghp_" + "a" * 36 + ' = "ordinary_value"'
    source += (
        '\nexample = """\n!tool --token ordinary_value\n%run tool --token example\n'
        'result = !tool --token example\n%%bash\ntool --token example\n"""'
    )
    source += '\n# %% language="bash"\n# echo ordinary_value\n# %%\n'
    source += "value = ghp_" + "b" * 36 + "\nassert 3 % 2 != 0\n"
    assert redact(source, "source") == source
    ast.parse(source)


@pytest.mark.parametrize(
    "arguments", [["--token", "CANARY with spaces"], ["--token=CANARY with spaces"]]
)
def test_cli_redacts_before_joining_arguments(monkeypatch, arguments):
    from lamindb.core import _context

    argv = ["script.py", *arguments, "--count", "3"]
    monkeypatch.setattr(sys, "argv", argv)
    monkeypatch.setattr(_context, "is_run_from_ipython", False)
    name, stored = _context.get_cli_call()
    assert name == "script.py"
    assert "CANARY" not in stored and "with spaces" not in stored
    assert "--count 3" in stored
    assert argv == ["script.py", *arguments, "--count", "3"]


@pytest.mark.parametrize("from_path", [False, True])
@pytest.mark.parametrize("value", ["ordinary_value", "ghp_" + "A" * 36])
def test_redact_transform_source(tmp_path, ccaplog, from_path, value):
    source = f'x = "{value}"'
    path = tmp_path / "redact-transform.py"
    path.write_text(source)
    if from_path:
        transform = ln.Transform.from_path(path)
    else:
        transform, _ = ln.Transform._create_or_load_from_source(
            key=path.name, source_code=source, transform_kind="script"
        )
    try:
        assert transform.source_code == redact(source, "source")
        assert ("redacted secret-looking values" in ccaplog.text) is (
            value != "ordinary_value"
        )
        assert path.read_text() == source
    finally:
        transform.delete(permanent=True)
