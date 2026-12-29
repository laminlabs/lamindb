import re
import textwrap
from contextlib import contextmanager
from types import SimpleNamespace
from unittest.mock import patch

import bionty as bt
import lamindb as ln
import pytest
from django.core.exceptions import FieldError
from django.db import connections
from django.db.models import JSONField, Value
from lamindb.base.users import current_user_id
from lamindb.errors import InvalidArgument
from lamindb.models import ArtifactSet, BasicQuerySet, QuerySet
from lamindb.models.query_set import (
    SQLRecordList,
    _db_is_current_instance,
    get_default_branch_ids,
    get_feature_annotate_kwargs,
)


# please also see the test_curate_df.py tests
def test_to_dataframe():
    project_label = ln.Record(name="project").save()
    project_names = [f"Project {i}" for i in range(3)]
    labels = ln.Record.from_values(project_names, create=True).save()
    labels_df = labels.to_dataframe()
    assert "_state" not in labels_df.columns
    assert set(labels_df["name"]) == set(project_names)
    assert SQLRecordList([]).to_dataframe().empty
    assert SQLRecordList([labels[0]]).one() == labels[0]
    with pytest.warns(DeprecationWarning, match="to_dataframe"):
        assert set(labels.df()["name"]) == set(project_names)
    project_label.children.add(*labels)
    df = ln.Record.to_dataframe(include="parents__name")
    assert df.columns[2] == "parents__name"
    assert df["parents__name"].iloc[0] == {project_label.name}
    df = ln.Record.to_dataframe(include=["parents__name", "parents__created_by_id"])
    assert df.columns[3] == "parents__created_by_id"
    assert df["parents__name"].iloc[0] == {project_label.name}
    assert set(df["parents__created_by_id"].iloc[0]) == {current_user_id()}

    # for other models
    feature_names = [f"Feature {i}" for i in range(3)]
    features = [ln.Feature(name=name, dtype=int) for name in feature_names]
    ln.save(features)
    feature_df = ln.Feature.filter(name__in=feature_names).to_dataframe()
    assert "_dtype_str" in feature_df.columns
    assert "_ounit_str" not in feature_df.columns
    feature_privates_df = ln.Feature.filter(name__in=feature_names).to_dataframe(
        include="privates"
    )
    assert "_ounit_str" in feature_privates_df.columns
    schema = ln.Schema(features, name="my schema").save()
    schema.features.set(features)

    df = ln.Schema.filter(name="my schema").to_dataframe(include="features__name")
    assert df.columns[2] == "features__name"
    # order is not conserved
    assert set(df["features__name"].iloc[0]) == set(feature_names)
    # pass a list
    df = ln.Schema.filter(name="my schema").to_dataframe(
        include=["features__name", "features__created_by_id"]
    )
    assert df.columns[3] == "features__created_by_id"
    assert set(df["features__name"].iloc[0]) == set(feature_names)
    assert set(df["features__created_by_id"].iloc[0]) == {current_user_id()}

    # inner join parents on features
    df = ln.Schema.filter().to_dataframe(
        include=["features__name", "features__created_by_id"]
    )
    assert set(df["features__name"].iloc[0]) == set(feature_names)
    assert set(df["features__created_by_id"].iloc[0]) == {current_user_id()}

    # raise error for non many-to-many
    df = ln.Record.filter(name="Project 0").to_dataframe(include="created_by__name")
    assert df["created_by__name"].iloc[0] == ln.setup.settings.user.name
    with pytest.warns(DeprecationWarning, match="to_dataframe"):
        df = ln.Record.filter(name="Project 0").df(include="created_by__name")
    assert df["created_by__name"].iloc[0] == ln.setup.settings.user.name

    # do not return fields with no data in the registry
    # does not make sense in Alex's opinion
    # too much magic; got removed in https://github.com/laminlabs/lamindb/pull/2238
    # df = (
    #     ln.Artifact.connect("laminlabs/cellxgene")
    #     .filter(suffix=".h5ad")
    #     .to_dataframe(include=["tissues__name", "pathways__name"])
    # )
    # assert "tissues__name" in df.columns
    # assert "pathways__name" not in df.columns
    # assert df.shape[0] > 0

    # clean up
    project_label.delete(permanent=True)
    for label in labels:
        label.delete(permanent=True)

    schema.delete(permanent=True)
    for feature in features:
        feature.delete(permanent=True)

    # call it from a non-select-derived queryset
    qs = ln.User.objects.all()
    assert ln.setup.settings.user.handle in set(qs.to_dataframe()["handle"])


def test_complex_df_with_features():
    # should not fail
    ln.Artifact.connect("laminlabs/lamindata").to_dataframe(include="features")
    ln.Run.connect("laminlabs/lamindata").to_dataframe(include="features")


def test_to_dataframe_truncation_warning_only_for_default_limit(monkeypatch):
    prefix = "test_to_dataframe_truncation_warning"
    labels = [ln.ULabel(name=f"{prefix}_{i}").save() for i in range(21)]
    warnings = []
    monkeypatch.setattr(
        "lamindb.models.query_set.logger.warning",
        lambda message: warnings.append(message),
    )

    try:
        qs = ln.ULabel.filter(name__startswith=prefix).order_by("name")
        qs.to_dataframe()
        assert any("truncated query result" in warning for warning in warnings)

        warnings.clear()
        qs.to_dataframe(limit=7)
        assert not any("truncated query result" in warning for warning in warnings)
    finally:
        for label in labels:
            label.delete(permanent=True)


def test_run_to_dataframe_includes_json_features():
    transform = ln.Transform(key="test_run_to_dataframe_includes_json_features").save()
    run = ln.Run(transform=transform).save()
    feature = ln.Feature(name="run_json_feature", dtype=str).save()
    score = ln.Feature(name="run_json_score", dtype=int).save()
    dict_feature = ln.Feature(name="run_json_dict_feature", dtype=dict).save()
    dict_as_string_feature = ln.Feature(
        name="run_json_dict_as_string_feature", dtype=dict
    ).save()

    run.features.set_values(
        {
            "run_json_feature": "hello",
            dict_feature: {"key": "value"},
            dict_as_string_feature: "{'external': True}",
            score: 2,
        }
    )
    df = ln.Run.filter(id=run.id).to_dataframe(include="features")

    assert "run_json_feature" in df.columns
    assert df["run_json_feature"].iloc[0] == "hello"
    assert df[dict_feature.name].iloc[0] == {"key": "value"}
    assert df[dict_as_string_feature.name].iloc[0] == {"external": True}

    second = ln.Run(transform=transform).save()
    missing = ln.Run(transform=transform).save()
    second.features.set_values({feature: "world", score: 10})
    subset = ln.Run.filter(id__in=[run.id, second.id, missing.id])
    ascending = (
        [second, run] if connections[subset.db].vendor == "sqlite" else [run, second]
    )
    assert list(subset.order_by(score)) == ascending
    assert subset.order_by(-score).first() == ascending[-1]
    ordered_frame = subset.order_by(score).to_dataframe(include="features", limit=None)
    assert ordered_frame.index.tolist() == [record.id for record in ascending]

    if connections[subset.db].vendor == "postgresql":
        stored_null = ln.Run(transform=transform).save()
        try:
            stored_null.json_values.add(
                ln.models.JsonValue.objects.create(
                    feature=score, value=Value(None, output_field=JSONField())
                )
            )
            with_null = ln.Run.filter(
                id__in=[run.id, second.id, missing.id, stored_null.id]
            )
            assert list(with_null.order_by(score)) == [stored_null, *ascending]
            assert list(with_null.order_by(-score)) == [
                *reversed(ascending),
                stored_null,
            ]
            assert list(with_null.filter(score < 1).order_by(score)) == [stored_null]
            assert list(with_null.filter(score.is_null()).order_by(score)) == []
            assert list(with_null.filter(score.is_null(False)).order_by(score)) == [
                stored_null,
                *ascending,
            ]
        finally:
            stored_null.delete(permanent=True)

    missing.delete(permanent=True)
    second.delete(permanent=True)
    run.delete(permanent=True)
    transform.delete(permanent=True)
    feature.delete(permanent=True)
    score.delete(permanent=True)
    dict_feature.delete(permanent=True)
    dict_as_string_feature.delete(permanent=True)


def test_to_dataframe_include_features_uses_queryset_measured_features():
    measured_feature = ln.Feature(
        name="to_dataframe_queryset_measured_feature", dtype=ln.ULabel
    ).save()
    unmeasured_feature = ln.Feature(
        name="to_dataframe_queryset_unmeasured_feature", dtype=ln.ULabel
    ).save()
    label = ln.ULabel(name="to_dataframe_queryset_measured_label").save()
    measured_artifact = ln.Artifact(
        ".gitignore",
        key="test_to_dataframe_queryset_measured_artifact",
        skip_hash_lookup=True,
    ).save()
    empty_artifact = ln.Artifact(
        ".gitignore",
        key="test_to_dataframe_queryset_empty_artifact",
        skip_hash_lookup=True,
    ).save()

    try:
        measured_artifact.features.set_values({measured_feature: label.name})

        df = ln.Artifact.filter(id=measured_artifact.id).to_dataframe(
            include="features"
        )
        assert measured_feature.name in df.columns
        assert df[measured_feature.name].iloc[0] == label.name
        assert unmeasured_feature.name not in df.columns

        empty_df = ln.Artifact.filter(id=empty_artifact.id).to_dataframe(
            include="features"
        )
        assert measured_feature.name not in empty_df.columns
        assert unmeasured_feature.name not in empty_df.columns

        _, feature_qs, _ = get_feature_annotate_kwargs(
            ln.Artifact,
            "queryset",
            ln.Artifact.filter(id=empty_artifact.id),
        )
        assert feature_qs.count() == 0
    finally:
        measured_artifact.delete(permanent=True)
        empty_artifact.delete(permanent=True)
        measured_feature.delete(permanent=True)
        unmeasured_feature.delete(permanent=True)
        label.delete(permanent=True)


def test_to_dataframe_features_true_deprecation_warning():
    feature = ln.Feature(
        name="to_dataframe_features_true_deprecated_feature", dtype=str
    ).save()
    artifact = ln.Artifact(
        ".gitignore", key="test_to_dataframe_features_true_deprecated"
    ).save()

    try:
        artifact.features.set_values({feature: "measured"})

        with pytest.warns(
            DeprecationWarning,
            match='`features=True` is deprecated, pass `include="features"` instead.',
        ):
            df = ln.Artifact.filter(id=artifact.id).to_dataframe(features=True)

        assert feature.name in df.columns
        assert df[feature.name].iloc[0] == "measured"
    finally:
        artifact.delete(permanent=True)
        feature.delete(permanent=True)


def test_to_dataframe_features_list_raises_on_ambiguous_duplicate_names():
    feature_name = "to_dataframe_duplicate_name_ambiguous"
    feature_type_a = ln.Feature(
        name="to_dataframe_duplicate_type_a", is_type=True
    ).save()
    feature_type_b = ln.Feature(
        name="to_dataframe_duplicate_type_b", is_type=True
    ).save()
    feature_str = ln.Feature(name=feature_name, dtype=str, type=feature_type_a).save()
    feature_cat = ln.Feature(
        name=feature_name, dtype=ln.ULabel, type=feature_type_b
    ).save()
    transform = ln.Transform(
        key="test_to_dataframe_features_list_raises_on_ambiguous_duplicate_names"
    ).save()
    run = ln.Run(transform=transform).save()

    with pytest.raises(ValueError, match="Ambiguous feature names passed"):
        ln.Run.filter(id=run.id).to_dataframe(features=[feature_name])

    run.delete(permanent=True)
    transform.delete(permanent=True)
    feature_str.delete(permanent=True)
    feature_cat.delete(permanent=True)
    feature_type_a.delete(permanent=True)
    feature_type_b.delete(permanent=True)


def test_to_dataframe_include_features_prefers_relational_duplicates():
    feature_name = "to_dataframe_duplicate_name_relational_priority"
    feature_type_a = ln.Feature(
        name="to_dataframe_relational_priority_type_a", is_type=True
    ).save()
    feature_type_b = ln.Feature(
        name="to_dataframe_relational_priority_type_b", is_type=True
    ).save()
    feature_str = ln.Feature(name=feature_name, dtype=str, type=feature_type_a).save()
    feature_cat = ln.Feature(
        name=feature_name, dtype=ln.ULabel, type=feature_type_b
    ).save()
    str_only_name = "to_dataframe_duplicate_name_str_only"
    feature_str_a = ln.Feature(
        name=str_only_name, dtype=str, type=feature_type_a
    ).save()
    feature_str_b = ln.Feature(
        name=str_only_name, dtype=str, type=feature_type_b
    ).save()
    unique_feature = ln.Feature(
        name="to_dataframe_unique_name_alongside_duplicates", dtype=str
    ).save()
    artifact = ln.Artifact(
        ".gitignore", key="test_to_dataframe_relational_priority"
    ).save()
    label = ln.ULabel(name="to_dataframe_duplicate_relational_label").save()

    artifact.features.set_values({feature_cat: label.name})
    artifact.features.add_values({feature_str: "plain-text"})
    artifact.features.add_values({feature_str_a: "first-str"})
    artifact.features.add_values({feature_str_b: "second-str"})
    artifact.features.add_values({unique_feature: "unique-value"})
    df = ln.Artifact.filter(id=artifact.id).to_dataframe(include="features")

    assert feature_name in df.columns
    assert df[feature_name].iloc[0] == label.name
    assert str_only_name in df.columns
    assert df[str_only_name].iloc[0] == "first-str"
    assert unique_feature.name in df.columns
    assert df[unique_feature.name].iloc[0] == "unique-value"

    artifact.delete(permanent=True)
    feature_str.delete(permanent=True)
    feature_cat.delete(permanent=True)
    feature_str_a.delete(permanent=True)
    feature_str_b.delete(permanent=True)
    unique_feature.delete(permanent=True)
    feature_type_a.delete(permanent=True)
    feature_type_b.delete(permanent=True)
    label.delete(permanent=True)


def test_one_first():
    qs = ln.User.filter(uid=ln.setup.settings.user.uid)
    assert qs.one().handle == ln.setup.settings.user.handle
    assert qs.first().handle == ln.setup.settings.user.handle
    assert qs.one_or_none().handle == ln.setup.settings.user.handle

    description = textwrap.dedent("""\
    User
      Simple fields
    """).strip()
    assert qs.describe(return_str=True).startswith(description)

    qs = ln.User.filter(handle="test")
    with pytest.raises(ln.errors.ObjectDoesNotExist):
        qs.one()
    qs = bt.Source.filter()
    with pytest.raises(ln.errors.MultipleObjectsReturned):
        qs.one()
    with pytest.raises(ln.errors.MultipleObjectsReturned):
        qs.one_or_none()


def test_filter_related_field_name():
    with pytest.raises(
        FieldError,
        match=re.escape(
            "Invalid lookup 'somelabel' for records. Did you mean records__name?"
        ),
    ):
        ln.Artifact.filter(records="somelabel")


def test_filter_unknown_field():
    with pytest.raises(InvalidArgument) as e:
        ln.Artifact.filter(nonexistent="value")
    assert "You can query either by available fields" in str(e)

    with pytest.raises(FieldError) as e:
        ln.User.filter(nonexistent="value")
    assert "Unknown field 'nonexistent'. Available fields:" in str(e)

    feature = ln.Feature(name="filter_predicate_on_user", dtype=str).save()
    try:
        with pytest.raises(
            FieldError,
            match="Feature predicates are only supported for Artifact, Run, and Record, not User.",
        ):
            ln.User.filter(feature == "hello")
    finally:
        feature.delete(permanent=True)


def test_filter_status_field():
    transform = ln.Transform(key="test_filter_status_field").save()
    run = ln.Run(transform).save()
    run._status_code = 0
    run.save(update_fields=["_status_code"])
    assert ln.Run.filter(status="completed").count() >= 1
    record = ln.Record(name="test_filter_status_record").save()
    record.runs.add(run)
    assert record.runs.filter(status="completed").count() == 1
    assert record.runs.filter(status__in=["completed"]).count() == 1

    branch = ln.Branch(name="test_filter_status_branch").save()
    branch.status = "review"
    branch.save()
    assert ln.Branch.filter(status="review").count() >= 1

    project = ln.Project(name="test_filter_status_project").save()
    assert project.status == "planned"
    project._status_code = -1
    project.save(update_fields=["_status_code"])
    assert ln.Project.filter(status=-1).count() >= 1
    assert ln.Project.filter(status="active").count() >= 1
    assert ln.Project.filter(status__in=["active", "planned"]).count() >= 1
    project.status = "up-next"
    project.save(update_fields=["_status_code"])
    assert project.status == "up-next"
    with pytest.raises(
        ValueError,
        match=re.escape(
            "Invalid Project status 'not-a-status'. Expected one of: 'planned', 'up-next', 'active', 'completed', 'paused', 'background', 'canceled', 'archived'."
        ),
    ):
        ln.Project.filter(status="not-a-status")

    run.delete(permanent=True)
    transform.delete(permanent=True)
    record.delete(permanent=True)
    project.delete(permanent=True)
    branch.delete()


def test_get_id_type_error():
    with pytest.raises(
        ValueError, match=re.escape("Field 'id' expected a number but got 'abc'.")
    ):
        ln.Artifact.get(id="abc")


def test_get_related_field_name():
    with pytest.raises(
        FieldError,
        match=re.escape(
            "Invalid lookup 'somelabel' for records. Did you mean records__name?"
        ),
    ):
        ln.Artifact.get(records="somelabel")


def test_get_unknown_field():
    with pytest.raises(FieldError) as e:
        ln.Artifact.get(nonexistent="value")
    assert "Unknown field 'nonexistent'. Available fields:" in str(e)

    with pytest.raises(FieldError) as e:
        ln.User.get(nonexistent="value")
    assert "Unknown field 'nonexistent'. Available fields:" in str(e)

    with pytest.raises(ValueError, match="only possible for artifacts"):
        ln.User.get(path="some/path")


def test_search():
    label_names = [f"Record {i}" for i in range(3)]
    labels = [ln.Record(name=name) for name in label_names]
    ln.save(labels)
    qs = ln.Record.filter(name__startswith="Record")
    assert qs.search("Record 1")[0].name == "Record 1"
    assert qs.search("Record 1", field=ln.Record.name)[0].name == "Record 1"
    for label in labels:
        label.delete(permanent=True)


def test_lookup():
    qs = ln.User.filter(handle="testuser1")
    # pass str to field
    lookup = qs.lookup(field="handle")
    assert lookup.testuser1.handle == "testuser1"
    # pass StrField to field
    lookup = qs.lookup(field=ln.User.handle)
    assert lookup.testuser1.handle == "testuser1"
    # manager, default field
    qsm = ln.User.filter(handle="testuser1")
    lookup = qsm.lookup()
    assert lookup.testuser1.handle == "testuser1"


def test_inspect():
    qs = ln.User.filter(handle="testuser1")
    assert qs.inspect(["user1", "user2"], "name")["validated"] == []
    assert ln.User.inspect(["user1", "user2"], "name")["validated"] == []
    assert ln.User.inspect(["user1", "user2"], ln.User.name)["validated"] == []
    assert ln.User.inspect("user1", "name")["validated"] == []


def test_validate():
    qs = ln.User.filter(handle="testuser1")
    assert qs.validate(["testuser1", "Test User1"], "handle").tolist() == [True, False]
    assert ln.User.validate(["testuser1", "Test User1"], "handle").tolist() == [
        True,
        False,
    ]
    assert ln.User.validate(["testuser1", "Test User1"], ln.User.handle).tolist() == [
        True,
        False,
    ]
    # returns True
    assert ln.User.validate("testuser1", ln.User.handle)


def test_standardize():
    qs = ln.User.filter(handle="testuser1")
    assert qs.standardize(["user1", "user2"]) == ["user1", "user2"]


def test_get_doesnotexist_error():
    non_existent_label = "some-label-name"

    with pytest.raises(ln.errors.ObjectDoesNotExist) as excinfo:
        ln.Record.get(non_existent_label)

    error_message = str(excinfo.value)
    assert f"No record found with uid '{non_existent_label}'" in error_message
    assert (
        f"Did you forget a keyword as in Record.get(name='{non_existent_label}')?"
        in error_message
    )


@contextmanager
def set_branch(branch: ln.Branch):
    try:
        ln.setup.settings.branch = branch
        yield branch
    finally:
        ln.setup.settings._branch = None
        ln.setup.settings._branch_path.unlink(missing_ok=True)


def test_get_filter_branch():
    branch = ln.Branch(name="test_branch").save()

    artifact = ln.Artifact.from_dataframe(
        ln.User.to_dataframe(), key="df_test_get.parquet"
    )
    artifact.branch = branch
    artifact.save()

    # switch to branch "test_branch"
    with set_branch(branch):
        # errors if doesn't find or multiple records found
        ln.Artifact.get(key="df_test_get.parquet")
        assert ln.Artifact.filter(key="df_test_get.parquet").count() == 1

    # back to main branch
    with pytest.raises(ln.errors.ObjectDoesNotExist):
        ln.Artifact.get(key="df_test_get.parquet")
    assert ln.Artifact.filter(key="df_test_get.parquet").count() == 0
    # test by passing branch directly
    assert (
        ln.Artifact.filter(
            branch=branch,
            key="df_test_get.parquet",
        ).count()
        == 1
    )
    assert (
        ln.Artifact.filter(branch_id=branch.id, key="df_test_get.parquet").count() == 1
    )
    assert (
        ln.Artifact.filter(ln.Q(branch=branch), key="df_test_get.parquet").count() == 1
    )
    assert (
        ln.Artifact.filter(ln.Q(branch_id=branch.id), key="df_test_get.parquet").count()
        == 1
    )
    # Q(branch=...) | Q(key=...) nests Q children; without walking them the
    # default branch_id filter would hide this feature-branch artifact
    assert (
        ln.Artifact.filter(
            ln.Q(branch=branch) | ln.Q(key="df_test_get.parquet")
        ).count()
        == 1
    )

    # errors if doesn't find or multiple records found
    ln.Artifact.get(key="df_test_get.parquet", branch=branch)
    ln.Artifact.get(key="df_test_get.parquet", branch_id=branch.id)
    ln.Artifact.get(key="df_test_get.parquet", branch__in=[branch])
    ln.Artifact.get(key="df_test_get.parquet", branch_id__in=[branch.id])
    ln.Artifact.get(key="df_test_get.parquet", branch=None)
    ln.Artifact.get(key="df_test_get.parquet", branch_id=None)

    ln.Artifact.get(artifact.id)
    ln.Artifact.get(id=artifact.id)
    ln.Artifact.get(id__in=[artifact.id])

    ln.Artifact.get(artifact.uid[:5])
    ln.Artifact.get(uid=artifact.uid)
    ln.Artifact.get(uid__in=[artifact.uid])

    ln.Artifact.get(hash=artifact.hash)
    ln.Artifact.get(hash__in=[artifact.hash])

    assert ln.Artifact.get(path=artifact.path, branch=branch) == artifact

    transform = ln.Transform(key="test_get_filter_branch_is_run_input").save()
    run = ln.Run(transform).save()
    tracked = ln.Artifact.get(
        key="df_test_get.parquet", branch=branch, is_run_input=run
    )
    assert tracked in run.input_artifacts.all()

    assert get_default_branch_ids(branch) == [branch.id, 1]
    assert get_default_branch_ids(ln.Branch.get(name="main")) == [1]

    # Feature ordering preserves the same default and explicit branch scope,
    # including exclusion of archived and trashed artifacts.
    score = ln.Feature(name="branch_order_score", dtype=int).save()
    artifact.features.set_values({score: 22})
    scoped_artifacts = []
    for label, branch_id in (("main", 1), ("trash", -1), ("archive", 0)):
        scoped = ln.Artifact(
            ".gitignore", key=f"df_test_get_order_{label}", skip_hash_lookup=True
        ).save()
        scoped.features.set_values({score: 22})
        ln.Artifact.objects.filter(pk=scoped.id).update(branch_id=branch_id)
        scoped_artifacts.append(scoped)
    subset = ln.Artifact.filter(key__startswith="df_test_get")
    assert list(subset.order_by(score)) == [scoped_artifacts[0]]
    assert list(subset.order_by(-score)) == [scoped_artifacts[0]]
    assert list(
        ln.Artifact.filter(key__startswith="df_test_get", branch=branch).order_by(score)
    ) == [artifact]
    with set_branch(branch):
        assert set(
            ln.Artifact.filter(key__startswith="df_test_get").order_by(score)
        ) == {artifact, scoped_artifacts[0]}

    artifact.delete(permanent=True)
    for scoped in scoped_artifacts:
        scoped.delete(permanent=True)
    score.delete(permanent=True)
    run.delete(permanent=True)
    transform.delete(permanent=True)
    branch.delete()


def test_db_is_current_instance():
    instance = ln.setup.settings.instance
    url = f"https://lamin.ai/{instance.owner}/{instance.name}"

    assert _db_is_current_instance(None)
    assert _db_is_current_instance("default")
    assert _db_is_current_instance(instance.slug)
    assert _db_is_current_instance(url)
    assert not _db_is_current_instance("other-owner/other-name")

    with patch.object(ln.setup.settings.user, "handle", instance.owner):
        assert _db_is_current_instance(instance.name)

    with patch("lamindb.models.query_set.logger.warning") as warning:
        assert not _db_is_current_instance("https://lamin.ai/owner/name/extra")
    warning.assert_called_once()
    message = warning.call_args.args[0]
    assert "could not resolve database identifier" in message
    assert "https://lamin.ai/owner/name/extra" in message

    with patch(
        "lamindb.models.query_set.connections",
        SimpleNamespace(databases={url: {}}),
    ):
        assert not _db_is_current_instance(url)

    class RaisingDatabases:
        def __contains__(self, key: object) -> bool:
            raise RuntimeError("aliases unavailable")

    with (
        patch(
            "lamindb.models.query_set.connections",
            SimpleNamespace(databases=RaisingDatabases()),
        ),
        patch("lamindb.models.query_set.logger.warning") as warning,
    ):
        assert _db_is_current_instance(url)
    warning.assert_called_once()
    message = warning.call_args.args[0]
    assert "could not check database connection aliases" in message
    assert "aliases unavailable" in message

    branch = ln.Branch(name="test_current_instance_alias").save()
    try:
        with set_branch(branch):
            assert get_default_branch_ids(db=url) == [branch.id, 1]
            assert get_default_branch_ids(db=instance.slug) == [branch.id, 1]
            assert get_default_branch_ids(db="other-owner/other-name") == [1]
            with patch.object(ln.setup.settings.user, "handle", instance.owner):
                assert get_default_branch_ids(db=instance.name) == [branch.id, 1]
    finally:
        branch.delete()


def test_to_class():
    qs = ln.Artifact.filter()
    assert isinstance(qs, QuerySet)
    assert isinstance(qs, ArtifactSet)

    qs_copy = qs._to_non_basic(copy=True)
    assert isinstance(qs_copy, QuerySet)
    assert isinstance(qs_copy, ArtifactSet)

    qs_basic = qs._to_basic(copy=True)
    assert isinstance(qs_basic, BasicQuerySet)
    assert isinstance(qs_basic, ArtifactSet)
    assert not isinstance(qs_basic, QuerySet)

    qs_basic._to_non_basic(copy=False)
    assert isinstance(qs_basic, QuerySet)
    assert isinstance(qs_basic, ArtifactSet)


def test_queryset_soft_delete_error():
    with pytest.raises(ValueError):
        ln.Storage.filter().delete(permanent=False)

    with pytest.raises(ValueError):
        ln.Branch.filter().delete(permanent=False)


def test_encode_lamindb_fields_as_columns():
    from lamindb.models.query_set import encode_lamindb_fields_as_columns

    assert encode_lamindb_fields_as_columns(
        ln.Artifact, ["uid", "name", "created_by", "key", "tissues"]
    ) == {
        "uid": "__lamindb_artifact_uid__",
        "created_by": "__lamindb_artifact_created_by__",
        "key": "__lamindb_artifact_key__",
    }
    assert encode_lamindb_fields_as_columns(
        ln.Record, ["uid", "name", "created_by", "key", "tissues"]
    ) == {
        "uid": "__lamindb_record_uid__",
        "name": "__lamindb_record_name__",
        "created_by": "__lamindb_record_created_by__",
    }


# def test_connect_public_clone_instance():
#     # become an anonymous user
#     ln_setup.logout()

#     try:
#         from django.db import connections

#         connections.databases.pop("laminlabs/arc-virtual-cell-atlas", None)

#         qs = ln.Artifact.connect("laminlabs/arc-virtual-cell-atlas")

#         assert qs.db == "laminlabs/arc-virtual-cell-atlas"

#         # Verify the connection is SQLite, not Postgres
#         assert (
#             "sqlite"
#             in connections.databases["laminlabs/arc-virtual-cell-atlas"]["ENGINE"]
#         )

#         # Verify we can actually query it
#         result = qs.filter().first()
#         assert result is not None
#     finally:
#         # log back in to ensure that other tests do not break
#         login_testuser2(session=None)
#         login_testuser1(session=None)
#         ln_setup.connect("lamindb-unit-tests-core")


@pytest.mark.parametrize("host_kind", ["artifact", "run"])
@pytest.mark.parametrize("is_list", [False, True])
def test_artifact_feature_export_uses_outgoing_values(tmp_path, host_kind, is_list):
    import pandas as pd
    from lamindb.errors import ValidationError

    files = []
    for index in range(4):
        path = tmp_path / f"outgoing-{index}.txt"
        path.write_text(f"outgoing artifact content {index}")
        options = (
            {"description": "keyless outgoing value"}
            if index == 2
            else {"key": path.name}
        )
        files.append(ln.Artifact(path, **options).save())
    artifact_host, keyed, keyless, incoming = files
    transform = None
    if host_kind == "run":
        transform = ln.Transform(key="outgoing-artifact-export").save()
        host = ln.Run(transform).save()
    else:
        host = artifact_host
    key_feature = ln.Feature(
        name="outgoing_files", dtype=list[ln.Artifact] if is_list else ln.Artifact.key
    ).save()
    uid_feature = ln.Feature(
        name="outgoing_file_uids",
        dtype=list[ln.Artifact.uid] if is_list else ln.Artifact.uid,
    ).save()
    try:
        if host_kind == "artifact":
            incoming.features.set_values({key_feature: [host] if is_list else host})
            empty = type(host).filter(id=host.id).to_dataframe(include="features")
            assert key_feature.name not in empty.columns
        host.features.set_values(
            {
                key_feature: [keyed] if is_list else keyed,
                uid_feature: [keyed] if is_list else keyed,
            }
        )
        connections.close_all()
        host = type(host).get(host.uid)
        subset = type(host).filter(id=host.id)
        valid = subset.to_dataframe(include="features")
        assert valid[key_feature.name].iloc[0] == (
            [keyed.key] if is_list else keyed.key
        )
        assert valid[uid_feature.name].iloc[0] == (
            [keyed.uid] if is_list else keyed.uid
        )
        values = [keyed, keyless] if is_list else keyless
        host.features.set_values({key_feature: values, uid_feature: values})
        connections.close_all()
        for options in ({"include": "features"}, {"features": [key_feature.name]}):
            with pytest.raises(ValidationError, match="Artifact.key") as error:
                subset.to_dataframe(**options)
            assert key_feature.name in str(error.value)
            assert str(host.id) in str(error.value)
        selected = subset.to_dataframe(features=[uid_feature.name])
        expected_uids = {keyed.uid, keyless.uid} if is_list else {keyless.uid}
        observed = selected[uid_feature.name].iloc[0]
        assert (set(observed) if is_list else {observed}) == expected_uids
        ln.Artifact.objects.filter(id=keyless.id).update(branch_id=-1)
        filtered = subset.to_dataframe(include="features")
        observed = filtered[key_feature.name].iloc[0]
        if is_list:
            assert observed == [keyed.key]
        else:
            assert pd.isna(observed)
    finally:
        if host_kind == "run":
            host.delete(permanent=True)
            transform.delete(permanent=True)
        for artifact in files:
            artifact.delete(permanent=True)
        key_feature.delete(permanent=True)
        uid_feature.delete(permanent=True)


def test_feature_export_leaves_out_incoming_run_links(tmp_path):
    import pandas as pd

    artifacts = []
    for name, options in (
        ("value", {"key": "incoming/value.txt"}),
        ("host", {"key": "incoming/host.txt"}),
        ("keyless", {"description": "keyless incoming host"}),
    ):
        path = tmp_path / f"{name}.txt"
        path.write_text(f"incoming artifact {name}")
        artifacts.append(ln.Artifact(path, **options).save())
    value, host, keyless = artifacts
    transform = ln.Transform(key="incoming-links").save()
    run_with_value = ln.Run(transform).save()
    run_as_value = ln.Run(transform).save()
    source = ln.Feature(name="incoming_source", dtype=ln.Artifact).save()
    made_by = ln.Feature(name="incoming_made_by", dtype=ln.Run.uid).save()
    either = ln.Feature(name="incoming_either", dtype=[ln.Artifact, ln.Run]).save()
    try:
        run_with_value.features.set_values({source: value})
        host.features.set_values({made_by: run_as_value})
        keyless.features.set_values({either: run_as_value})
        runs = ln.Run.filter(id__in=[run_with_value.id, run_as_value.id])
        df = runs.to_dataframe(include="features")
        assert df.loc[run_with_value.id, source.name] == value.key
        assert pd.isna(df.loc[run_as_value.id, source.name])
        assert not {made_by.name, either.name} & set(df.columns)
        df = ln.Artifact.filter(id__in=[value.id, host.id]).to_dataframe(
            include="features"
        )
        assert df.loc[host.id, made_by.name] == run_as_value.uid
        assert pd.isna(df.loc[value.id, made_by.name])
        assert source.name not in df.columns
    finally:
        for artifact in artifacts:
            artifact.delete(permanent=True)
        run_with_value.delete(permanent=True)
        run_as_value.delete(permanent=True)
        transform.delete(permanent=True)
        for feature in (source, made_by, either):
            feature.delete(permanent=True)


def test_keyless_link_under_same_named_feature_does_not_block_export(tmp_path):
    artifacts = []
    for name, options in (
        ("keyed", {"key": "same-name/keyed.txt"}),
        ("keyless", {"description": "keyless same-named value"}),
    ):
        path = tmp_path / f"{name}.txt"
        path.write_text(f"same-named value {name}")
        artifacts.append(ln.Artifact(path, **options).save())
    keyed, keyless = artifacts
    feature_types = [
        ln.Feature(name=name, is_type=True).save() for name in ("ByKey", "ByUid")
    ]
    by_key, by_uid = (
        ln.Feature(name="same_name_file", dtype=dtype, type=feature_type).save()
        for dtype, feature_type in zip(
            (ln.Artifact.key, ln.Artifact.uid), feature_types, strict=True
        )
    )
    records = [
        ln.Record(name="by-key", features={by_key: keyed}).save(),
        ln.Record(name="by-uid", features={by_uid: keyless}).save(),
    ]
    try:
        df = ln.Record.filter(id__in=[record.id for record in records]).to_dataframe(
            include="features"
        )
        assert df[by_key.name].dropna().tolist() == [keyed.key]
    finally:
        for item in (*records, *artifacts, by_key, by_uid, *feature_types):
            item.delete(permanent=True)
