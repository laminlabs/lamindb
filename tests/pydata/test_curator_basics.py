import re
import textwrap
from datetime import UTC, date, datetime

import bionty as bt
import lamindb as ln
import pandas as pd
import pytest
from lamindb.errors import ValidationError


def _strip_ansi(text: str) -> str:
    """Remove ANSI escape sequences from a string."""
    ansi_escape = re.compile(r"\x1B(?:[@-Z\\-_]|\[[0-?]*[ -/]*[@-~])")
    return ansi_escape.sub("", text)


@pytest.fixture
def df() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "sample_id": ["sample1", "sample2"],
            "sample_name": ["Sample 1", "Sample 2"],
            "sample_type": ["Type A", "Type B"],
        }
    )


@pytest.fixture
def df_missing_sample_type_column() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "sample_id": ["sample1", "sample2"],
            "sample_name": ["Sample 1", "Sample 2"],
        }
    )


@pytest.fixture
def df_missing_sample_name_column() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "sample_id": ["sample1", "sample2"],
            "sample_type": ["Type A", "Type B"],
        }
    )


@pytest.fixture
def df_changed_col_order() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "sample_name": ["Sample 1", "Sample 2"],
            "sample_type": ["Type A", "Type B"],
            "sample_id": ["sample1", "sample2"],
        }
    )


@pytest.fixture
def df_extra_column() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "sample_id": ["sample1", "sample2"],
            "sample_name": ["Sample 1", "Sample 2"],
            "sample_type": ["Type A", "Type B"],
            "extra_column": ["Extra 1", "Extra 2"],
        }
    )


@pytest.fixture
def df_disease() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "disease": pd.Categorical(
                [
                    # Only after 2025 mondo
                    "HDAC4-related haploinsufficiency syndrome",
                    "SAMD9L-related spectrum and myeloid neoplasm risk",
                    # Already before 2025 mondo
                    "essential hypertension",
                    "essential hypertension",
                    "asthma",
                ]
            ),
        }
    )


@pytest.fixture
def disease_ontology_old() -> bt.Source:
    return bt.Disease.add_source(
        bt.Source.connect("laminlabs/bionty-assets")
        .get(entity="bionty.Disease", version="2024-08-06", organism="all")
        .save()
    )


@pytest.fixture(scope="module")
def lists_df():
    return pd.DataFrame(
        {
            "sample_id": [["sample1", "sample2"], ["sample2"], ["sample3"]],
            "dose": [[1.2, 2.3], [1.2], [2.3]],
            "cell_type": [["B cell", "T cell"], ["B cell"], ["T cell"]],
            "tissue": [["blood", "pulmo"], ["blood"], ["lung"]],
        }
    )


@pytest.fixture(scope="module")
def cat_df():
    return pd.DataFrame(
        {
            "sample_id": [["sample1", "sample2"], ["sample2"], ["sample3"]],
            "dose": [[1.2, 2.3], [1.2], [2.3]],
            "cell_type": [["B cell", "T cell"], ["B cell"], ["T cell"]],
            "tissue": ["blood", "blood", "lung"],
        }
    )


def test_curator_df_multivalue(lists_df, cat_df):
    feature1 = ln.Feature(name="sample_id", dtype=list[str]).save()
    feature2 = ln.Feature(name="dose", dtype=list[float]).save()
    feature3 = ln.Feature(name="cell_type", dtype=list[str]).save()
    feature4 = ln.Feature(name="tissue", dtype=list[bt.Tissue]).save()
    schema = ln.Schema(
        name="lists schema cat",
        features=[
            feature1,
            feature2,
            feature3,
            feature4,
        ],
    ).save()

    curator = ln.curators.DataFrameCurator(lists_df, schema)
    with pytest.raises(ValidationError):
        curator.validate()
    assert curator.cat._cat_vectors.keys() == {"columns", "tissue"}
    assert curator.cat._cat_vectors["tissue"]._validated == ["blood", "lung"]
    assert curator.cat._cat_vectors["tissue"]._non_validated == ["pulmo"]
    assert curator.cat._cat_vectors["tissue"]._synonyms == {"pulmo": "lung"}

    curator.cat.standardize("tissue")
    assert curator.cat._cat_vectors["tissue"]._non_validated == []
    assert lists_df["tissue"].tolist() == [["blood", "lung"], ["blood"], ["lung"]]

    assert curator.validate() is None

    # test with cat_df which has a non-list tissue
    curator = ln.curators.DataFrameCurator(cat_df, schema)
    with pytest.raises(ValidationError):
        curator.validate()

    schema.delete(permanent=True)
    feature1.delete(permanent=True)
    feature2.delete(permanent=True)
    feature3.delete(permanent=True)
    feature4.delete(permanent=True)


def test_curators_list_feature_nullable_empty_list():
    """Test that a list feature that is nullable can accept empty lists."""
    feature_list = ln.Feature(
        name="list_tissue", dtype=list[bt.Tissue.ontology_id], nullable=True
    ).save()
    feature_int = ln.Feature(name="feature int", dtype=int, nullable=True).save()
    schema = ln.Schema(
        name="test_list_feature_schema",
        features=[feature_list, feature_int],
        coerce=True,
    ).save()

    df = pd.DataFrame({"list_tissue": [], "feature int": []})
    ln.curators.DataFrameCurator(df, schema).validate()

    # clean up
    schema.delete(permanent=True)
    feature_list.delete(permanent=True)
    feature_int.delete(permanent=True)


def test_curator__repr__(df):
    feature = ln.Feature(name="sample_id", dtype="str").save()
    schema = ln.Schema(
        name="sample schema",
        features=[feature],
    ).save()
    curator = ln.curators.DataFrameCurator(df, schema)

    expected_repr = textwrap.dedent("""\
    DataFrameCurator(Schema: sample schema, unvalidated)
    """).strip()

    actual_repr = _strip_ansi(repr(curator))
    print(actual_repr)
    assert actual_repr.strip() == expected_repr.strip()

    schema.delete(permanent=True)
    feature.delete(permanent=True)


@pytest.mark.parametrize(
    "model_class",
    [ln.ULabel, ln.Record],
)
def test_df_curator_typed_categorical(model_class):
    # root level
    sample_root_type = model_class(name="Sample", is_type=True).save()
    for name in ["s1", "s2"]:
        model_class(name=name, type=sample_root_type).save()

    # lab A level
    lab_a_type = model_class(name="LabA", is_type=True).save()
    sample_a_type = model_class(name="Sample", is_type=True, type=lab_a_type).save()
    for name in ["s3", "s4"]:
        model_class(name=name, type=sample_a_type).save()

    # lab B level
    lab_b_type = model_class(name="LabB", is_type=True).save()
    sample_b_type = model_class(name="Sample", is_type=True, type=lab_b_type).save()
    for name in ["s5", "s6"]:
        model_class(name=name, type=sample_b_type).save()

    df = pd.DataFrame(
        {
            "biosample_name": pd.Categorical(["s1", "s2", "s3", "s4", "s5", "s6"]),
        }
    )

    my_features = ln.examples.schemas._a_feature_type()
    feature_type = ln.Feature.get(name="My features", is_type=True)
    feature = ln.Feature(
        name="biosample_name", dtype=sample_a_type, type=feature_type
    ).save()
    curator = ln.curators.DataFrameCurator(df, my_features)
    with pytest.raises(ln.errors.ValidationError) as error:
        curator.validate()
    assert "4 terms not validated in feature 'biosample_name':" in error.exconly()
    assert set(curator.cat._cat_vectors["biosample_name"]._validated) == {
        "s3",
        "s4",
    }
    assert set(curator.cat._cat_vectors["biosample_name"]._non_validated) == {
        "s1",
        "s2",
        "s5",
        "s6",
    }

    # Move LabB under LabA
    lab_b_type.type = lab_a_type
    lab_b_type.save()
    feature.delete(permanent=True)  # re-create the feature with the new dtype
    feature = ln.Feature(
        name="biosample_name", dtype=lab_a_type, type=feature_type
    ).save()
    curator = ln.curators.DataFrameCurator(df, my_features)
    with pytest.raises(ln.errors.ValidationError) as error:
        curator.validate()
    assert set(curator.cat._cat_vectors["biosample_name"]._validated) == {
        "s3",
        "s4",
        "s5",
        "s6",
    }
    assert set(curator.cat._cat_vectors["biosample_name"]._non_validated) == {
        "s1",
        "s2",
    }

    # Lab at the root
    feature.delete(permanent=True)  # re-create the feature with the new dtype
    feature = ln.Feature(
        name="biosample_name", dtype=sample_root_type, type=feature_type
    ).save()
    curator = ln.curators.DataFrameCurator(df, my_features)
    with pytest.raises(ln.errors.ValidationError) as error:
        curator.validate()
    assert set(curator.cat._cat_vectors["biosample_name"]._validated) == {
        "s1",
        "s2",
    }
    assert set(curator.cat._cat_vectors["biosample_name"]._non_validated) == {
        "s3",
        "s4",
        "s5",
        "s6",
    }

    attribute = model_class.__name__.lower() + "s"
    getattr(sample_a_type, attribute).all().delete(permanent=True)
    getattr(sample_b_type, attribute).all().delete(permanent=True)
    getattr(lab_b_type, attribute).all().delete(permanent=True)
    getattr(lab_a_type, attribute).all().delete(permanent=True)
    lab_a_type.delete(permanent=True)
    lab_b_type.delete(permanent=True)
    getattr(sample_root_type, attribute).all().delete(permanent=True)
    sample_root_type.delete(permanent=True)
    feature.delete(permanent=True)
    ln.examples.schemas._delete_a_feature_type()


def test_df_curator_same_name_at_different_levels_involving_root():
    s1_root = ln.Record(name="s1").save()
    lab_a_type = ln.Record(name="LabA", is_type=True).save()
    s1_lab_a = ln.Record(name="s1", type=lab_a_type).save()
    df = pd.DataFrame({"biosample_name": pd.Categorical(["s1"])})

    # feature constraining to lab_a_type
    my_features = ln.examples.schemas._a_feature_type()
    feature_type = ln.Feature.get(name="My features", is_type=True)
    feature = ln.Feature(
        name="biosample_name", dtype=lab_a_type, type=feature_type
    ).save()
    curator = ln.curators.DataFrameCurator(df, my_features)
    curator.validate()
    cat_vector = curator._atomic_curator.cat._cat_vectors["biosample_name"]
    assert cat_vector._validated == ["s1"]
    assert len(cat_vector.records) == 1
    assert cat_vector.records[0] == s1_lab_a

    # feature constraining to root
    feature.delete(permanent=True)
    feature = ln.Feature(
        name="biosample_name", dtype=ln.Record, type=feature_type
    ).save()
    curator = ln.curators.DataFrameCurator(df, my_features)
    curator.validate()
    cat_vector = curator._atomic_curator.cat._cat_vectors["biosample_name"]
    assert cat_vector._validated == ["s1"]
    assert len(cat_vector.records) == 1
    assert cat_vector.records[0] == s1_root

    feature.delete(permanent=True)
    s1_root.delete(permanent=True)
    s1_lab_a.delete(permanent=True)
    lab_a_type.delete(permanent=True)
    ln.examples.schemas._delete_a_feature_type()


def test_df_curator_same_name_at_different_levels_below_root():
    department_a_type = ln.Record(name="DepartmentA", is_type=True).save()
    s1_department_a = ln.Record(name="s1", type=department_a_type).save()
    lab_a_type = ln.Record(name="LabA", is_type=True, type=department_a_type).save()
    s1_lab_a = ln.Record(name="s1", type=lab_a_type).save()
    df = pd.DataFrame({"biosample_name": pd.Categorical(["s1"])})

    # feature constraining to lab_a_type
    my_features = ln.examples.schemas._a_feature_type()
    feature_type = ln.Feature.get(name="My features", is_type=True)
    feature = ln.Feature(
        name="biosample_name", dtype=lab_a_type, type=feature_type
    ).save()
    curator = ln.curators.DataFrameCurator(df, my_features)
    curator.validate()
    cat_vector = curator._atomic_curator.cat._cat_vectors["biosample_name"]
    assert cat_vector._validated == ["s1"]
    assert len(cat_vector.records) == 1
    assert cat_vector.records[0] == s1_lab_a

    # feature constraining to department_a_type
    feature.delete(permanent=True)
    feature = ln.Feature(
        name="biosample_name", dtype=department_a_type, type=feature_type
    ).save()
    curator = ln.curators.DataFrameCurator(df, my_features)
    curator.validate()
    cat_vector = curator._atomic_curator.cat._cat_vectors["biosample_name"]
    assert cat_vector._validated == ["s1"]
    assert len(cat_vector.records) == 1
    assert cat_vector.records[0] == s1_department_a

    feature.delete(permanent=True)
    s1_department_a.delete(permanent=True)
    s1_lab_a.delete(permanent=True)
    lab_a_type.delete(permanent=True)
    department_a_type.delete(permanent=True)
    ln.examples.schemas._delete_a_feature_type()


def test_df_curator_same_name_at_same_level():
    # below root level
    lab_a_type = ln.Record(name="LabA", is_type=True).save()
    record_1 = ln.Record(name="s1", type=lab_a_type).save()
    lab_b_type = ln.Record(name="LabB", is_type=True).save()
    record_2 = ln.Record(name="s1", type=lab_b_type).save()
    df = pd.DataFrame({"biosample_name": pd.Categorical(["s1"])})
    my_features = ln.examples.schemas._a_feature_type()
    feature_type = ln.Feature.get(name="My features", is_type=True)
    feature = ln.Feature(
        name="biosample_name", dtype=ln.Record, type=feature_type
    ).save()
    curator = ln.curators.DataFrameCurator(df, my_features)
    with pytest.raises(ln.errors.ValidationError) as error:
        curator.validate()
    assert (
        "Ambiguous match for Record 's1': found 2 records at depth 1 (under types: ['LabA', 'LabB'])"
        in error.exconly()
    )

    # at root level
    record_1.type = None
    record_1.save()
    record_2.type = None
    record_2.save()
    curator = ln.curators.DataFrameCurator(df, ln.examples.schemas._a_feature_type())
    with pytest.raises(ln.errors.ValidationError) as error:
        curator.validate()
    assert (
        "Ambiguous match for Record 's1': found 2 root-level records" in error.exconly()
    )

    feature.delete(permanent=True)
    record_1.delete(permanent=True)
    lab_a_type.delete(permanent=True)
    record_2.delete(permanent=True)
    lab_b_type.delete(permanent=True)
    ln.examples.schemas._delete_a_feature_type()


# also see test_features_name_duplicates_across_equal_levels
def test_curator_schema_feature_mapping():
    lab_a_type = ln.Feature(name="LabA", is_type=True).save()
    feature1 = ln.Feature(name="sample_name", dtype="str", type=lab_a_type).save()
    lab_b_type = ln.Feature(name="LabB", is_type=True).save()
    feature2 = ln.Feature(name="sample_name", dtype="str", type=lab_b_type).save()
    schema = ln.Schema([feature1], name="Lab A schema").save()
    df = pd.DataFrame({"sample_name": ["s1", "s2"]})
    curator = ln.curators.DataFrameCurator(df, schema)
    curator.validate()
    cat_vector = curator._atomic_curator.cat._cat_vectors["columns"]
    assert len(cat_vector.records) == 1
    assert len(cat_vector._validated) == 1

    # Without schema members, ambiguous column names keep their original error.
    unscoped = ln.Schema(itype=ln.Feature).save()
    curator = ln.curators.DataFrameCurator(df, unscoped)
    with pytest.raises(ValidationError, match="Ambiguous match for Feature") as error:
        curator.validate()
    assert "record object" not in str(error.value)

    schema.delete(permanent=True)
    unscoped.delete(permanent=True)
    feature1.delete(permanent=True)
    feature2.delete(permanent=True)
    lab_a_type.delete(permanent=True)
    lab_b_type.delete(permanent=True)


def test_flexible_feature_type_schema_scopes_same_named_features():
    lab_a_type = ln.Feature(name="ScopeA", is_type=True).save()
    feature1 = ln.Feature(name="sample_name", dtype="str", type=lab_a_type).save()
    lab_b_type = ln.Feature(name="ScopeB", is_type=True).save()
    feature2 = ln.Feature(name="sample_name", dtype="str", type=lab_b_type).save()
    schema = ln.Schema(itype=lab_a_type).save()
    df = pd.DataFrame({"sample_name": ["s1", "s2"]})
    curator = ln.curators.DataFrameCurator(df, schema)
    curator.validate()
    cat_vector = curator._atomic_curator.cat._cat_vectors["columns"]
    assert cat_vector.records == [feature1]

    schema.delete(permanent=True)
    feature1.delete(permanent=True)
    feature2.delete(permanent=True)
    lab_a_type.delete(permanent=True)
    lab_b_type.delete(permanent=True)


def test_dtypes_at_different_levels(ccaplog):
    sample_type_root = ln.Record(name="Sample", is_type=True).save()
    lab_a_type = ln.Record(name="LabA", is_type=True).save()
    sample_type_a = ln.Record(name="Sample", is_type=True, type=lab_a_type).save()
    s1_lab_a = ln.Record(name="s1", type=sample_type_a).save()
    df = pd.DataFrame({"biosample_name": pd.Categorical(["s1"])})
    my_features = ln.examples.schemas._a_feature_type()
    feature_type = ln.Feature.get(name="My features", is_type=True)
    feature = ln.Feature(
        name="biosample_name", dtype=sample_type_root, type=feature_type
    ).save()
    schema = ln.Schema(features=[feature]).save()
    sample_type_root.delete()
    df = pd.DataFrame({"biosample_name": pd.Categorical(["s1"])})
    # UID-based lookup can find records in trash, so curator creation should succeed
    # but a warning should be printed
    curator = ln.curators.DataFrameCurator(df, schema)
    assert "from trash" in ccaplog.text
    schema.delete(permanent=True)
    sample_type_root.restore()
    curator = ln.curators.DataFrameCurator(df, my_features)
    with pytest.raises(ln.errors.ValidationError) as error:
        curator.validate()
    assert "1 term not validated in feature 'biosample_name': 's1'" in error.exconly()
    s1_root = ln.Record(name="s1", type=sample_type_root).save()
    curator.validate()
    cat_vector = curator._atomic_curator.cat._cat_vectors["biosample_name"]
    assert cat_vector._validated == ["s1"]
    assert len(cat_vector.records) == 1
    assert cat_vector.records[0] == s1_root
    # update feature dtype
    feature.delete(permanent=True)
    feature = ln.Feature(
        name="biosample_name", dtype=sample_type_a, type=feature_type
    ).save()
    curator = ln.curators.DataFrameCurator(df, my_features)
    curator.validate()
    cat_vector = curator._atomic_curator.cat._cat_vectors["biosample_name"]
    assert cat_vector._validated == ["s1"]
    assert len(cat_vector.records) == 1
    assert cat_vector.records[0] == s1_lab_a
    feature.delete(permanent=True)
    s1_lab_a.delete(permanent=True)
    sample_type_a.delete(permanent=True)
    lab_a_type.delete(permanent=True)
    s1_root.delete(permanent=True)
    sample_type_root.delete(permanent=True)
    ln.examples.schemas._delete_a_feature_type()


def test_nullable():
    from lamindb.curators.core import DictCurator

    disease = ln.Feature(name="disease", dtype=ln.ULabel, nullable=False).save()
    schema = ln.Schema(features=[disease]).save()
    dataset = {"disease": pd.Categorical([pd.NA, "asthma"])}
    df = pd.DataFrame(dataset)
    curator = ln.curators.DataFrameCurator(df, schema)
    with pytest.raises(ln.errors.ValidationError) as err:
        curator.validate()
    assert "non-nullable series 'disease' contains null values" in err.exconly()
    # make feature nullable
    # (needs to throw an error if already datasets were validated with it)
    disease.nullable = True
    disease.save()
    curator = ln.curators.DataFrameCurator(df, schema)
    with pytest.raises(
        ValidationError,
        # match=re.escape("1 term is not validated: 'asthma'"),  # TODO: need the message
    ):
        curator.validate()

    schema.delete(permanent=True)
    disease.delete(permanent=True)

    when = ln.Feature(name="nullable_datetime", dtype=datetime, nullable=True).save()
    try:
        datetime_schema = ln.Schema([when])
        # A dictionary has no datetime dtype to infer from a null value.
        for value in (None, pd.NaT):
            assert DictCurator({when.name: value}, datetime_schema).validate() is None
        # Django stores aware timestamps. dtype datetime is naive datetime64[ns].
        for value in (
            datetime(2024, 1, 1),
            datetime(2024, 1, 1, tzinfo=UTC),
        ):
            assert DictCurator({when.name: value}, datetime_schema).validate() is None
        # Null normalization must not enable coercion of non-null strings.
        with pytest.raises(ValidationError, match="WRONG_DATATYPE"):
            DictCurator({when.name: "2024-01-01"}, datetime_schema).validate()
        when.nullable = False
        with pytest.raises(ValidationError):
            DictCurator({when.name: None}, datetime_schema).validate()
    finally:
        when.delete(permanent=True)


def _datetime_series(series_dtype: str) -> pd.Series:
    if series_dtype == "Europe/Berlin":
        return pd.Series([pd.Timestamp("2026-11-27 15:40:50", tz="Europe/Berlin")])
    stamp = pd.Timestamp("2026-11-27 15:40:50", tz="UTC")
    if ", UTC" in series_dtype:
        return pd.Series([stamp], dtype=series_dtype)
    return pd.Series([pd.Timestamp("2026-11-27")], dtype=series_dtype)


@pytest.mark.parametrize(
    ("feature_dtype", "series_dtype", "accepts", "on_index", "coerce"),
    [
        ("datetime[UTC]", "datetime64[us, UTC]", True, False, False),
        ("datetime[UTC]", "datetime64[ns, UTC]", True, False, False),
        ("datetime[UTC]", "datetime64[ns]", False, False, False),
        ("datetime[UTC]", "Europe/Berlin", False, False, False),
        ("datetime64[ns, UTC]", "datetime64[ns, UTC]", True, False, False),
        ("datetime64[ns, UTC]", "datetime64[us, UTC]", False, False, False),
        ("datetime64[us, UTC]", "datetime64[us, UTC]", True, False, False),
        ("datetime64[us, UTC]", "datetime64[ns, UTC]", False, False, False),
        ("datetime64[ns]", "datetime64[ns]", True, False, False),
        ("datetime64[ns]", "datetime64[us]", False, False, False),
        ("datetime64[us]", "datetime64[us]", True, False, False),
        ("datetime64[us]", "datetime64[ns]", False, False, False),
        ("datetime", "datetime64[us]", True, False, False),
        ("datetime", "datetime64[ns]", True, False, False),
        ("datetime", "datetime64[ns]", True, True, False),
        ("datetime[UTC]", "datetime64[us, UTC]", True, True, False),
        ("datetime64[ns, UTC]", "datetime64[ns, UTC]", True, True, False),
        ("datetime64[us]", "datetime64[us]", True, True, False),
        ("datetime[UTC]", "datetime64[us, UTC]", True, False, True),
        ("datetime", "datetime64[us]", True, True, True),
    ],
)
def test_datetime_resolution(feature_dtype, series_dtype, accepts, on_index, coerce):
    """Columns and indexes accept a unit only when the feature names that unit."""
    slug = feature_dtype.replace("[", "").replace("]", "").replace(", ", "-")
    where = "idx" if on_index else "col"
    mode = "coerce" if coerce else "check"
    series_slug = series_dtype.replace("[", "").replace("]", "").replace(", ", "-")
    name = f"when-{slug}-{where}-{mode}-{series_slug}"
    feature = ln.Feature(name=name, dtype=feature_dtype, coerce=coerce).save()
    value = ln.Feature(name=f"{name}-value", dtype=str).save() if on_index else None
    schema = None
    artifact = None
    series = _datetime_series(series_dtype)
    try:
        if on_index:
            schema = ln.Schema(
                features=[value], index=feature, otype="DataFrame"
            ).save()
            frame = pd.DataFrame(
                {value.name: ["a"]}, index=pd.Index(series, name=feature.name)
            )
        else:
            schema = ln.Schema(features=[feature], otype="DataFrame").save()
            frame = pd.DataFrame({feature.name: series})
        curator = ln.curators.DataFrameCurator(frame, schema)
        if accepts:
            curator.validate()
            if not coerce:
                observed = frame.index if on_index else frame[feature.name]
                assert str(observed.dtype) == str(series.dtype)
        else:
            with pytest.raises(ValidationError, match="WRONG_DATATYPE"):
                curator.validate()
        if (
            accepts
            and not on_index
            and not coerce
            and feature_dtype == "datetime[UTC]"
            and series_dtype == "datetime64[us, UTC]"
        ):
            artifact = ln.Artifact.from_dataframe(
                frame,
                schema=schema,
                description="utc datetime keeps its unit",
            ).save()
            loaded = artifact.load()
            assert str(loaded[feature.name].dtype) == "datetime64[us, UTC]"
            assert loaded[feature.name].iloc[0] == series.iloc[0]
    finally:
        if artifact is not None:
            artifact.delete(permanent=True)
        if schema is not None:
            schema.delete(permanent=True)
        feature.delete(permanent=True)
        if value is not None:
            value.delete(permanent=True)


def test_curator_partial_null_bool_int():
    flag = ln.Feature(name="cur-flag", dtype=bool, nullable=True).save()
    count = ln.Feature(name="cur-count", dtype=int, nullable=True).save()
    schema = ln.Schema(features=[flag, count]).save()

    # Case 1: properly-typed nullable columns -> should PASS
    # This is what a well-behaved user supplies, and what our _feature_manager fix
    # produces after the cast. We are asserting the curator accepts these dtypes.
    df_good = pd.DataFrame(
        {
            "cur-flag": pd.array([True, None, False], dtype="boolean"),
            "cur-count": pd.array([1, None, 3], dtype="Int64"),
        }
    )
    assert ln.curators.DataFrameCurator(df_good, schema).validate() is None

    # Case 2: degraded dtypes (what pd.DataFrame(prepared_rows) produces internally)
    # bool + null -> object, int + null -> float64.
    # Should FAIL — this is correct curator behaviour, not a bug.
    df_degraded = pd.DataFrame(
        {
            "cur-flag": [True, None, False],  # object
            "cur-count": [1, None, 3],  # float64
        }
    )
    with pytest.raises(ln.errors.ValidationError) as excinfo:
        ln.curators.DataFrameCurator(df_degraded, schema).validate()
    assert "Column 'cur-flag' failed dtype check for 'bool': got object" in str(
        excinfo.value
    )
    assert "expected series 'cur-count' to have type int, got float64" in str(
        excinfo.value
    )

    schema.delete(permanent=True)
    flag.delete(permanent=True)
    count.delete(permanent=True)


def test_flexible_schema_schema_feature_takes_precedence():
    """Schema-defined features must win over flexible-fetched duplicates.

    When a flexible schema has an explicit member (e.g. nucleus_count, nullable=True)
    and a duplicate feature with the same name but different settings exists in the DB
    (e.g. nucleus_count, nullable=False), the curator must use the schema's version for
    validation — not whichever duplicate the broad name-only flexible fetch returns first.
    """
    # Schema feature: nucleus_count is int and nullable
    nucleus_count = ln.Feature(name="nucleus_count", dtype=int, nullable=True).save()

    # Create a duplicate root-level feature with same name but nullable=False.
    # We bypass the constructor's "existing record" lookup via _skip_validation,
    # but still go through normal field assignment.
    duplicate = ln.Feature(
        name="nucleus_count", dtype=int, nullable=False, _skip_validation=True
    ).save()

    # Sanity check: we truly have two distinct Feature rows with different nullable settings.
    features = ln.Feature.filter(name="nucleus_count").to_list()
    nullable_values = {f.nullable for f in features}
    assert nullable_values == {True, False}

    schema = ln.Schema(
        features=[nucleus_count],
        flexible=True,
    ).save()

    # Data has a null in nucleus_count — valid only if nullable=True (schema feature) wins
    df = pd.DataFrame(
        {
            "nucleus_count": pd.array([1, None, 3], dtype="Int64"),
            "extra_col": ["a", "b", "c"],
        }
    )

    curator = ln.curators.DataFrameCurator(df, schema)
    # Should pass: the schema feature (nullable=True) must take precedence over the
    # duplicate (nullable=False) that the flexible fetch also returns.
    curator.validate()

    # Clean up
    schema.delete(permanent=True)
    nucleus_count.delete(permanent=True)
    duplicate.delete(permanent=True)


def test_pandera_dataframe_schema(
    df,
    df_missing_sample_type_column,
    df_changed_col_order,
    df_extra_column,
    df_missing_sample_name_column,
):
    # schemas
    schema_all_required = ln.Schema(
        name="my-schema all required",
        features=[
            ln.Feature(name="sample_id", dtype=str, regex=r"sample[0-9]+").save(),
            ln.Feature(name="sample_name", dtype=str).save(),
            ln.Feature(name="sample_type", dtype=str).save(),
        ],
    ).save()
    schema_maximal_set = ln.Schema(
        name="my-schema maximal_set",
        features=[
            ln.Feature(name="sample_id", dtype=str).save(),
            ln.Feature(name="sample_name", dtype=str).save(),
            ln.Feature(name="sample_type", dtype=str).save(),
        ],
        minimal_set=False,
        maximal_set=True,
    ).save()
    schema_ordered_set = ln.Schema(
        name="my-schema ordered_set",
        features=[
            ln.Feature(name="sample_id", dtype=str).save(),
            ln.Feature(name="sample_name", dtype=str).save(),
            ln.Feature(name="sample_type", dtype=str).save(),
        ],
        ordered_set=True,
    ).save()

    # minimal_set=True, all three columns are required
    ln.curators.DataFrameCurator(df, schema=schema_all_required).validate()
    ln.curators.DataFrameCurator(
        df.assign(sample_id=pd.Categorical(["sample1", None])),
        schema=schema_all_required,
    ).validate()
    with pytest.raises(ValidationError, match="regex"):
        ln.curators.DataFrameCurator(
            df.assign(sample_id="sample!"), schema=schema_all_required
        ).validate()
    # can't miss a required column
    with pytest.raises(ValidationError):
        ln.curators.DataFrameCurator(
            df_missing_sample_type_column, schema=schema_all_required
        ).validate()
    # doesn't care about order
    ln.curators.DataFrameCurator(
        df_changed_col_order, schema=schema_all_required
    ).validate()
    # extra column is fine
    ln.curators.DataFrameCurator(df_extra_column, schema=schema_all_required).validate()

    # maximal_set=True, extra column is *not* allowed
    # check that __lamindb values are OK
    df["__lamindb_record_uid__"] = "some_value"
    ln.curators.DataFrameCurator(df, schema=schema_maximal_set).validate()
    del df["__lamindb_record_uid__"]
    with pytest.raises(ValidationError):
        ln.curators.DataFrameCurator(
            df_extra_column,
            schema=schema_maximal_set,  # extra column is not allowed
        ).validate()
    # minimal_set=False, missing column is allowed
    ln.curators.DataFrameCurator(
        df_missing_sample_type_column, schema=schema_maximal_set
    ).validate()

    # ordered_set=True, order matters
    with pytest.raises(ValidationError):
        ln.curators.DataFrameCurator(
            df_changed_col_order, schema=schema_ordered_set
        ).validate()

    # a feature is optional
    schema_optional_sample_name = ln.Schema(
        name="my-schema optional sample_name",
        features=[
            ln.Feature(name="sample_id", dtype=str).save(),
            ln.Feature(name="sample_name", dtype=str).save().with_config(optional=True),
            ln.Feature(name="sample_type", dtype=str).save(),
        ],
    ).save()
    # missing required "sample_type" column raises an error
    with pytest.raises(ValidationError):
        ln.curators.DataFrameCurator(
            df_missing_sample_type_column,
            schema=schema_optional_sample_name,
        ).validate()
    # missing optional column "sample_name" is fine
    ln.curators.DataFrameCurator(
        df_missing_sample_name_column, schema=schema_optional_sample_name
    ).validate()

    # clean up
    ln.Schema.filter().delete(permanent=True)
    ln.Feature.filter(is_type=False).delete(permanent=True)
    ln.Feature.filter(is_type=True).delete(permanent=True)


def test_pandera_column_rules():
    import pyarrow.parquet as pq

    schema = ln.Schema(
        features=[
            ln.Feature(
                name="rule_id",
                dtype=str,
                unique=True,
            ).save(),
            ln.Feature(name="rule_group", dtype=str, nullable=True).save(),
            ln.Feature(name="rule_rank", dtype=int).save(),
        ],
        unique=["rule_group", "rule_rank"],
        sorted_by=["rule_group", ("rule_rank", False)],
    ).save()
    df = pd.DataFrame(
        {
            "rule_id": [None, "ID-2", "ID-3", "ID-4"],
            "rule_group": ["a", "a", "b", "b"],
            "rule_rank": [2, 1, 2, 1],
        }
    )
    curator = ln.curators.DataFrameCurator(df, schema)
    curator.validate()
    options = {"row_group_size": 2}
    artifact = curator.save_artifact(
        key="curation/rules-pandas.parquet",
        parquet_kwargs=options,
    )
    metadata = pq.ParquetFile(artifact.path).metadata
    assert options == {"row_group_size": 2}
    assert metadata.num_row_groups == 2
    artifact.delete(permanent=True)

    with pytest.raises(ValidationError, match=r"\['rule_id'\] must be unique"):
        ln.curators.DataFrameCurator(
            df.assign(rule_id=["ID-1", "ID-1", "ID-3", "ID-4"]), schema
        ).validate()
    with pytest.raises(ValidationError, match=r"\['rule_id'\] must be unique"):
        ln.curators.DataFrameCurator(
            df.assign(rule_id=[None, "ID-2", None, "ID-4"]), schema
        ).validate()
    duplicate_combination = pd.DataFrame(
        {
            "rule_id": ["ID-5", "ID-6", "ID-7"],
            "rule_group": ["a", "a", "a"],
            "rule_rank": [2, 2, 1],
        }
    )
    with pytest.raises(
        ValidationError, match=r"\['rule_group', 'rule_rank'\] must be unique"
    ):
        ln.curators.DataFrameCurator(duplicate_combination, schema).validate()
    with pytest.raises(
        ValidationError, match=r"\['rule_group', 'rule_rank'\] must be unique"
    ):
        ln.curators.DataFrameCurator(
            df.assign(rule_group=["a", "a", None, None], rule_rank=[2, 1, 2, 2]),
            schema,
        ).validate()
    with pytest.raises(ValidationError, match="not sorted"):
        ln.curators.DataFrameCurator(
            df.assign(rule_rank=[1, 2, 2, 1]), schema
        ).validate()


@pytest.mark.parametrize("descending", [False, True])
def test_pandas_list_sort(descending):
    import pyarrow.parquet as pq

    feature = ln.Feature(name="pd_sort_list", dtype=list[int], nullable=True).save()
    rank = ln.Feature(name="pd_sort_list_rank", dtype=int).save()
    schema = ln.Schema(
        features=[feature, rank],
        sorted_by=[("pd_sort_list", not descending), ("pd_sort_list_rank", False)],
        sort_order="ieee",
    ).save()
    prefix = [
        ([], 9),
        ([1], 9),
        ([1, 2], 2),
        ([1, 2], 1),
        ([1, None], 9),
        ([2, 0], 9),
    ]
    if descending:
        prefix = [prefix[i] for i in [5, 2, 3, 4, 1, 0]]
    df = pd.DataFrame(
        [*prefix, (None, 2), (None, 1)], columns=[feature.name, rank.name]
    )
    curator = ln.curators.DataFrameCurator(df, schema)
    curator.validate()
    artifact = curator.save_artifact(
        key=f"curation/pandas-list-sort-{descending}.parquet"
    )
    assert pq.read_table(artifact.path).column(feature.name).to_pylist() == [
        row[0] for row in [*prefix, (None, 2), (None, 1)]
    ]
    artifact.delete(permanent=True)

    for rows in [
        [([1, None], 0), ([1, 2], 0)],
        [([1, 2], 1), ([1, 2], 2)],
        [(None, 0), ([1], 0)],
    ]:
        with pytest.raises(ValidationError, match="not sorted"):
            ln.curators.DataFrameCurator(
                pd.DataFrame(rows, columns=df.columns), schema
            ).validate()
    with pytest.raises(ValidationError):
        ln.curators.DataFrameCurator(
            pd.DataFrame([(["not an int"], 0)], columns=df.columns), schema
        ).validate()


def test_pandas_list_sort_requires_nonnullable_list():
    feature = ln.Feature(
        name="pd_required_list", dtype=list[int], nullable=False
    ).save()
    schema = ln.Schema(features=[feature], sorted_by=[feature.name]).save()
    with pytest.raises(ValidationError):
        ln.curators.DataFrameCurator(
            pd.DataFrame({feature.name: [[1], None]}), schema
        ).validate()


@pytest.mark.parametrize("descending", [False, True])
def test_pandas_struct_sort_with_nested_lists(descending):
    feature = ln.Feature(name="pd_struct_sort", dtype=dict, nullable=True).save()
    rank = ln.Feature(name="pd_struct_rank", dtype=int).save()
    schema = ln.Schema(
        [feature, rank],
        sorted_by=[(feature.name, not descending), (rank.name, False)],
        sort_order="ieee",
    ).save()
    first, second = ([2], [1]) if descending else ([1], [2])
    rows = [
        ({"x": 1, "n": {"items": first}}, 0),
        ({"x": 1, "n": {"items": second}}, 0),
        ({"x": None, "n": {"items": [1]}}, 0),
        ({"x": None, "n": None}, 2),
        (None, 1),
    ]
    frame = pd.DataFrame(rows, columns=[feature.name, rank.name])
    curator = ln.curators.DataFrameCurator(frame, schema)
    curator.validate()
    artifact = curator.save_artifact(key=f"curation/pandas-struct-{descending}.parquet")
    assert artifact.load()[feature.name].tolist() == [row[0] for row in rows]
    artifact.delete(permanent=True)

    invalid_rows = [
        [(rows[2][0], 0), (rows[0][0], 0)],
        [({"x": 1, "n": {"items": [None]}}, 0), (rows[0][0], 0)],
        [(None, 1), ({"x": None, "n": None}, 2)],
    ]
    for invalid in invalid_rows:
        with pytest.raises(ValidationError, match="not sorted"):
            ln.curators.DataFrameCurator(
                pd.DataFrame(invalid, columns=frame.columns), schema
            ).validate()


@pytest.mark.parametrize("arrow_backed", [False, True])
def test_pandas_nested_compound_unique_and_roundtrip(arrow_backed):
    import numpy as np
    import pyarrow as pa

    feature = ln.Feature(name="pd_unique_list", dtype=list[float]).save()
    group = ln.Feature(name="pd_unique_group", dtype=str).save()
    schema = ln.Schema([feature, group], unique=[feature.name, group.name]).save()
    values = [[1.0, None], [1.0, float("nan")]]
    series = (
        pd.Series(values, dtype=pd.ArrowDtype(pa.list_(pa.float64())))
        if arrow_backed
        else pd.Series([np.array(value, dtype=object) for value in values])
    )
    frame = pd.DataFrame({feature.name: series, group.name: ["a", "b"]})
    ln.curators.DataFrameCurator(frame, schema).validate()
    same_group = frame.assign(**{group.name: ["a", "a"]})
    if arrow_backed:
        ln.curators.DataFrameCurator(same_group, schema).validate()
    else:
        with pytest.raises(ValidationError, match="must be unique"):
            ln.curators.DataFrameCurator(same_group, schema).validate()
    with pytest.raises(ValidationError, match="must be unique"):
        ln.curators.DataFrameCurator(
            same_group.iloc[[0, 0]].reset_index(drop=True), schema
        ).validate()

    artifact = ln.curators.DataFrameCurator(frame, schema).save_artifact(
        key=f"curation/pandas-unique-list-{arrow_backed}.parquet"
    )
    read_kwargs = {"dtype_backend": "pyarrow"} if arrow_backed else {}
    ln.curators.DataFrameCurator(
        pd.read_parquet(artifact.path, **read_kwargs), schema
    ).validate()
    artifact.delete(permanent=True)


def test_pandas_unique_treats_none_and_nan_as_missing():
    import numpy as np

    feature = ln.Feature(
        name="pd_unique_missing", dtype=str, nullable=True, unique=True
    ).save()
    schema = ln.Schema([feature]).save()
    frame = pd.DataFrame({feature.name: pd.Series([None, np.nan], dtype=object)})
    with pytest.raises(ValidationError, match="must be unique"):
        ln.curators.DataFrameCurator(frame, schema).validate()


def test_pandas_index_feature_rules_validation():
    column = ln.Feature(name="pd_index_rule_column", dtype=int).save()
    index = ln.Feature(
        name="pd_index_rules", dtype=int, unique=True, min_value=1, max_value=3
    ).save()
    schema = ln.Schema([column], index=index).save()

    def frame(values):
        return pd.DataFrame(
            {column.name: [1, 2]}, index=pd.Index(values, name=index.name)
        )

    ln.curators.DataFrameCurator(frame([1, 2]), schema).validate()
    for values in ([1, 1], [0, 2], [1, 4]):
        with pytest.raises(ValidationError):
            ln.curators.DataFrameCurator(frame(values), schema).validate()


@pytest.mark.parametrize("rule", ["unique", "bounds"])
def test_pandas_curator_rechecks_mutated_feature_rules_on_save(rule):
    feature = ln.Feature(
        name=f"pd_mutated_{rule}",
        dtype=int,
        unique=rule == "unique",
        min_value=0 if rule == "bounds" else None,
    ).save()
    schema = ln.Schema([feature]).save()
    curator = ln.curators.DataFrameCurator(pd.DataFrame({feature.name: [1, 2]}), schema)
    curator.validate()
    curator.dataset.iloc[0, 0] = 2 if rule == "unique" else -1
    with pytest.raises(ValidationError):
        curator.save_artifact(key=f"curation/mutated-{rule}.parquet")


@pytest.mark.parametrize(
    "dtype,values,lower,upper",
    [
        (int, [0, 5, 10], 0, 10),
        (float, [0.0, 5.5, 10.0], 0.0, 10.0),
        ("num", [0, 5.5, 10], 0, 10),
    ],
)
def test_pandera_numeric_feature_bounds(dtype, values, lower, upper):
    feature_name = (
        f"bounded_numeric_{dtype.__name__ if isinstance(dtype, type) else dtype}"
    )
    feature = ln.Feature(
        name=feature_name,
        dtype=dtype,
        min_value=lower,
        max_value=upper,
    ).save()
    schema = ln.Schema(features=[feature]).save()
    assert feature.min_value == lower
    assert feature.max_value == upper
    ln.curators.DataFrameCurator(
        pd.DataFrame({feature_name: values}), schema
    ).validate()

    for invalid_values in ([lower - 1, upper], [lower, upper + 1]):
        with pytest.raises(ValidationError):
            ln.curators.DataFrameCurator(
                pd.DataFrame({feature_name: invalid_values}), schema
            ).validate()


def test_numeric_feature_bounds_validate_configuration():
    with pytest.raises(ln.errors.InvalidArgument, match="only valid"):
        ln.Feature(name="bounded_text", dtype=str, min_value=0)
    with pytest.raises(ln.errors.InvalidArgument, match="cannot be greater"):
        ln.Feature(name="inverted_bounds", dtype=int, min_value=10, max_value=0)
    with pytest.raises(TypeError, match="finite number"):
        ln.Feature(name="boolean_bound", dtype=int, min_value=True)
    ln.Feature(name="moved_bounds", dtype=int, min_value=0, max_value=1).save()
    feature = ln.Feature(name="moved_bounds", dtype=int, min_value=5, max_value=10)
    assert (feature.min_value, feature.max_value) == (5, 10)
    feature.delete(permanent=True)


def test_pandas_index_feature_rules():
    index_feature = ln.Feature(
        name="rule_index", dtype=int, unique=True, min_value=0, max_value=10
    ).save()
    value = ln.Feature(name="rule_index_value", dtype=str).save()
    schema = ln.Schema(features=[value], index=index_feature, otype="DataFrame").save()

    def frame(index):
        return pd.DataFrame(
            {"rule_index_value": ["a", "b"]}, index=pd.Index(index, name="rule_index")
        )

    ln.curators.DataFrameCurator(frame([0, 10]), schema).validate()
    for index in ([0, 0], [-1, 1], [1, 11]):
        with pytest.raises(ValidationError):
            ln.curators.DataFrameCurator(frame(index), schema).validate()
    schema.delete(permanent=True)
    value.delete(permanent=True)
    index_feature.delete(permanent=True)


def test_schema_not_saved(df):
    """Attempting to validate an unsaved Schema must error."""
    feature = ln.Feature(name="cell_type", dtype=str).save()
    schema = ln.Schema(features=[feature])

    with pytest.raises(ValueError) as excinfo:
        ln.curators.DataFrameCurator(df, schema)
    assert excinfo.exconly() == (
        "ValueError: Schema must be saved before curation. Please save it using '.save()'."
    )


def test_schema_artifact_annotated(df):
    """A passed Artifact should be annotated with a Schema if successfully curated."""
    af = ln.Artifact.from_dataframe(df, key="test.parquet").save()
    schema = ln.Schema(
        name="sample schema",
        features=[ln.Feature(name="sample_id", dtype="str").save()],
    ).save()
    curator = ln.curators.DataFrameCurator(af, schema)
    curator.validate()
    curator.save_artifact()
    af_queried = ln.Artifact.filter(key="test.parquet").one()
    assert af_queried.schema is not None

    # clean up
    af.delete(permanent=True)
    ln.Schema.filter().delete(permanent=True)
    ln.Feature.filter(is_type=False).delete(permanent=True)
    ln.Feature.filter(is_type=True).delete(permanent=True)


@pytest.mark.parametrize(
    "suffix,options",
    [
        ("h5ad", {"h5ad_kwargs": {"compression": "gzip"}}),
        ("zarr", {"zarr_kwargs": {"chunks": (1, 1)}}),
    ],
)
def test_generic_curator_save_artifact(suffix, options):
    from inspect import signature

    import numpy as np
    from anndata import AnnData

    dataframe_parameters = signature(
        ln.curators.DataFrameCurator.save_artifact
    ).parameters
    assert "parquet_kwargs" in dataframe_parameters

    feature = ln.Feature(name="generic_save_sample", dtype=str).save()
    obs_schema = ln.Schema(features=[feature]).save()
    schema = ln.Schema(otype="AnnData", slots={"obs": obs_schema}).save()
    data = AnnData(
        X=np.array([[1, 2], [3, 4]]),
        obs=pd.DataFrame(
            {"generic_save_sample": ["sample1", "sample2"]},
            index=["cell1", "cell2"],
        ),
    )
    artifact = ln.curators.AnnDataCurator(data, schema).save_artifact(
        key=f"curation/generic-save.{suffix}", **options
    )
    assert artifact.otype == "AnnData"
    assert artifact.schema == schema
    assert artifact.load().obs["generic_save_sample"].tolist() == ["sample1", "sample2"]
    if suffix == "h5ad":
        import h5py

        with h5py.File(str(artifact.path)) as file:
            assert file["X"].compression == "gzip"
    else:
        import zarr

        assert zarr.open_group(str(artifact.path), mode="r")["X"].chunks == (1, 1)
    with pytest.raises(ln.errors.InvalidArgument, match="existing artifact"):
        ln.curators.AnnDataCurator(artifact, schema).save_artifact(**options)
    with pytest.raises(ln.errors.InvalidArgument, match="schema and features"):
        ln.curators.AnnDataCurator(data, schema).save_artifact(schema=schema)
    artifact.delete(permanent=True)
    schema.delete(permanent=True)
    obs_schema.delete(permanent=True)
    feature.delete(permanent=True)


@pytest.mark.parametrize("replace_slot", [False, True])
@pytest.mark.parametrize("validate_directly", [False, True])
def test_generic_curator_rechecks_mutated_feature_rules(
    replace_slot, validate_directly
):
    from anndata import AnnData

    feature = ln.Feature(name="generic_unique_obs", dtype=str, unique=True).save()
    obs_schema = ln.Schema([feature]).save()
    schema = ln.Schema(otype="AnnData", slots={"obs": obs_schema}).save()
    data = AnnData(
        obs=pd.DataFrame({feature.name: ["a", "b"]}, index=["cell1", "cell2"])
    )
    curator = ln.curators.AnnDataCurator(data, schema)
    curator.validate()
    if replace_slot:
        data.obs = data.obs.copy()
    data.obs.loc["cell2", feature.name] = "a"
    with pytest.raises(ValidationError, match="must be unique"):
        if validate_directly:
            curator.validate()
        else:
            curator.save_artifact(key="curation/generic-mutated.h5ad")
    assert "unvalidated" in repr(curator)
    schema.delete(permanent=True)
    obs_schema.delete(permanent=True)
    feature.delete(permanent=True)


def test_generic_curator_rechecks_modified_dict_slot():
    from anndata import AnnData

    feature = ln.Feature(name="generic_uns_min", dtype=int, min_value=1).save()
    uns_schema = ln.Schema([feature]).save()
    schema = ln.Schema(otype="AnnData", slots={"uns": uns_schema}).save()
    data = AnnData(uns={feature.name: 2})
    curator = ln.curators.AnnDataCurator(data, schema)
    curator.validate()
    data.uns[feature.name] = 0
    with pytest.raises(ValidationError):
        curator.save_artifact(key="curation/generic-mutated-uns.h5ad")
    schema.delete(permanent=True)
    uns_schema.delete(permanent=True)
    feature.delete(permanent=True)


def test_refreshed_composite_slot_keeps_categorical_validation():
    from anndata import AnnData

    label = ln.ULabel(name="refreshed slot label").save()
    identifier = ln.Feature(name="refreshed_slot_id", dtype=int, unique=True).save()
    category = ln.Feature(name="refreshed_slot_category", dtype=ln.ULabel).save()
    component = ln.Schema([identifier, category]).save()
    schema = ln.Schema(otype="AnnData", slots={"obs": component}).save()
    data = AnnData(
        obs=pd.DataFrame(
            {
                identifier.name: [1, 2],
                category.name: pd.Categorical(
                    [label.name, label.name],
                    categories=[label.name, "unknown slot label"],
                ),
            },
            index=["cell1", "cell2"],
        )
    )
    curator = ln.curators.AnnDataCurator(data, schema)
    vector = curator.slots["obs"].cat._cat_vectors[category.name]
    curator.validate()
    data.obs = data.obs.copy()
    data.obs.loc["cell2", category.name] = "unknown slot label"
    with pytest.raises(ValidationError, match="not validated"):
        curator.validate()
    assert curator.slots["obs"].cat._cat_vectors[category.name] is vector
    schema.delete(permanent=True)
    component.delete(permanent=True)
    identifier.delete(permanent=True)
    category.delete(permanent=True)
    label.delete(permanent=True)


def test_generic_curator_rechecks_transposed_var():
    from anndata import AnnData

    first = ln.Feature(name="rule_var_first", dtype=int, min_value=1).save()
    second = ln.Feature(name="rule_var_second", dtype=int, min_value=1).save()
    component = ln.Schema([first, second]).save()
    schema = ln.Schema(otype="AnnData", slots={"var.T": component}).save()
    data = AnnData(
        obs=pd.DataFrame(index=["cell1"]),
        var=pd.DataFrame({"assay": [1, 2]}, index=[first.name, second.name]),
    )
    curator = ln.curators.AnnDataCurator(data, schema)
    curator.validate()
    data.var = data.var.copy()
    data.var.loc[first.name, "assay"] = 0
    with pytest.raises(ValidationError):
        curator.validate()
    schema.delete(permanent=True)
    component.delete(permanent=True)
    first.delete(permanent=True)
    second.delete(permanent=True)


@pytest.mark.parametrize("kind", ["mudata", "spatialdata", "tiledbsoma"])
def test_composite_curator_rechecks_current_slot(kind):
    from anndata import AnnData

    if kind == "mudata":
        MuData = pytest.importorskip("mudata").MuData
    feature = ln.Feature(name=f"{kind}_rule_unique", dtype=str, unique=True).save()
    component = ln.Schema([feature]).save()
    frame = pd.DataFrame({feature.name: ["a", "b"]}, index=["cell1", "cell2"])

    if kind == "mudata":
        data = MuData({"rna": AnnData(obs=frame.copy())})
        slot = "rna:obs"
        curator_type = ln.curators.MuDataCurator
    elif kind == "spatialdata":

        class SpatialData:
            def __init__(self):
                self.tables = {"table": AnnData(obs=frame.copy())}
                self.attrs = {}

        data = SpatialData()
        slot = "tables:table:obs"
        curator_type = ln.curators.SpatialDataCurator
    else:

        class Table:
            def __init__(self):
                self.frame = frame.copy()

            def read(self):
                return self

            def concat(self):
                return self

            def to_pandas(self):
                return self.frame.copy()

        class Experiment:
            def __init__(self):
                self.obs = Table()

        data = Experiment()
        slot = "obs"
        curator_type = ln.curators.TiledbsomaExperimentCurator

    schema = ln.Schema(
        otype=kind
        if kind == "tiledbsoma"
        else {
            "mudata": "MuData",
            "spatialdata": "SpatialData",
        }[kind],
        slots={slot: component},
    ).save()
    curator = curator_type(data, schema)
    curator.validate()
    changed = frame.copy()
    changed.loc["cell2", feature.name] = "a"
    if kind == "mudata":
        data["rna"].obs = changed
    elif kind == "spatialdata":
        data.tables["table"].obs = changed
    else:
        data.obs.frame = changed
    with pytest.raises(ValidationError, match="must be unique"):
        curator.validate()
    schema.delete(permanent=True)
    component.delete(permanent=True)
    feature.delete(permanent=True)


def test_dataframe_curator_rechecks_modified_attrs():
    column = ln.Feature(name="attrs_rule_column", dtype=int).save()
    feature = ln.Feature(name="attrs_rule_min", dtype=int, min_value=1).save()
    attrs_schema = ln.Schema([feature]).save()
    schema = ln.Schema(
        [column], otype="DataFrame", slots={"attrs": attrs_schema}
    ).save()
    frame = pd.DataFrame({column.name: [1]})
    frame.attrs[feature.name] = 2
    curator = ln.curators.DataFrameCurator(frame, schema)
    curator.validate()
    frame.attrs[feature.name] = 0
    with pytest.raises(ValidationError):
        curator.save_artifact(key="curation/dataframe-mutated-attrs.parquet")
    schema.delete(permanent=True)
    attrs_schema.delete(permanent=True)
    feature.delete(permanent=True)
    column.delete(permanent=True)


def test_dataframe_curator_forwards_csv_options():
    first = ln.Feature(name="csv_option_first", dtype=int).save()
    second = ln.Feature(name="csv_option_second", dtype=int).save()
    schema = ln.Schema([first, second]).save()
    frame = pd.DataFrame({first.name: [1], second.name: [2]})
    artifact = ln.curators.DataFrameCurator(frame, schema).save_artifact(
        key="curation/options.csv", csv_kwargs={"sep": ";", "index": False}
    )
    assert artifact.path.read_text().splitlines() == [
        "csv_option_first;csv_option_second",
        "1;2",
    ]
    artifact.delete(permanent=True)


def test_schema_optionals():
    schema = ln.Schema(
        name="my-schema",
        features=[
            ln.Feature(name="sample_id", dtype=str).save(),
            ln.Feature(name="sample_name", dtype=str).save().with_config(optional=True),
            ln.Feature(name="sample_type", dtype=str).save(),
        ],
    ).save()
    assert schema.optionals.get().to_list("name") == [
        "sample_name",
    ]

    # set sample_type to optional
    with pytest.raises(
        TypeError,
        match=re.escape("features must be a list of Feature records!"),
    ):
        schema.optionals.set("test")
    schema.optionals.set([ln.Feature.get(name="sample_type")])
    assert schema.optionals.get().to_list("name") == ["sample_type"]
    # add sample_name to optionals
    with pytest.raises(
        TypeError,
        match=re.escape("features must be a list of Feature records!"),
    ):
        schema.optionals.add("test")
    schema.optionals.add(ln.Feature.get(name="sample_name"))
    assert schema.optionals.get().to_list("name") == ["sample_name", "sample_type"]
    extra = ln.Feature(name="sample_extra", dtype=int).save()
    with pytest.raises(
        ValueError,
        match=re.escape(
            "Feature not part of the schema, please use schema.add() instead."
        ),
    ):
        schema.optionals.add(extra)
    assert extra not in schema.features.all()
    assert schema.optionals.get().to_list("name") == ["sample_name", "sample_type"]

    # clean up
    ln.Schema.filter().delete(permanent=True)
    ln.Feature.filter(is_type=False).delete(permanent=True)
    ln.Feature.filter(is_type=True).delete(permanent=True)


def test_schema_ordered_set(df):
    # create features with a different order so that sample_id is not the first
    ln.Feature(name="sample_name", dtype=str).save()
    ln.Feature(name="sample_type", dtype=str).save()
    ln.Feature(name="sample_id", dtype=str).save()

    # create an ordered schema with sample_id as the first feature
    schema = ln.Schema(
        name="my-schema",
        features=[
            ln.Feature(name="sample_id", dtype=str).save(),
            ln.Feature(name="sample_name", dtype=str).save(),
            ln.Feature(name="sample_type", dtype=str).save(),
        ],
        ordered_set=True,
    ).save()

    assert ln.curators.DataFrameCurator(df, schema=schema).validate() is None

    artifact = ln.Artifact.from_dataframe(
        df, key="test_ordered.parquet", schema=schema
    ).save()
    # Inferred members come from an unordered query, so the slot schema does not
    # require column order.
    assert artifact.features.slots["columns"].ordered_set is False
    artifact.delete(permanent=True)

    # clean up
    ln.Schema.filter().delete(permanent=True)
    ln.Feature.filter(is_type=False).delete(permanent=True)
    ln.Feature.filter(is_type=True).delete(permanent=True)


@pytest.mark.parametrize("minimal_set", [True, False])
def test_schema_minimal_set_var_allowed(minimal_set):
    """Independent of the value of minimal_set, invalid ensembl gene IDs are allowed."""
    adata = ln.examples.datasets.mini_immuno.get_dataset1(otype="AnnData")
    adata.var_names = [adata.var_names[0], adata.var_names[1], "NOT_VALID_ENSEMBL"]

    var_schema = ln.Schema(
        itype=bt.Gene.ensembl_gene_id,
        minimal_set=minimal_set,
    ).save()
    schema = ln.Schema(otype="AnnData", slots={"var.T": var_schema}).save()
    curator = ln.curators.AnnDataCurator(adata, schema)
    curator.validate()

    # clean up
    schema.delete(permanent=True)


def test_schema_maximal_set_var():
    """If maximal_set is True, invalid ensembl gene IDs are not allowed."""
    adata = ln.examples.datasets.mini_immuno.get_dataset1(otype="AnnData")
    adata.var_names = [adata.var_names[0], adata.var_names[1], "NOT_VALID_ENSEMBL"]

    var_schema = ln.Schema(itype=bt.Gene.ensembl_gene_id, maximal_set=True).save()
    schema = ln.Schema(otype="AnnData", slots={"var.T": var_schema}).save()

    curator = ln.curators.AnnDataCurator(adata, schema)
    with pytest.raises(ValidationError) as error:
        curator.validate()
    assert error.exconly() == (
        "lamindb.errors.ValidationError: 1 term not validated in columns in slot 'var.T': 'NOT_VALID_ENSEMBL'\n"
        "    → fix typos, remove non-existent values, or create objects via:\n"
        "\n"
        "  objects = bionty.Gene.from_values(['NOT_VALID_ENSEMBL'], field='ensembl_gene_id').save()"
    )

    # clean up
    schema.delete(permanent=True)


def test_feature_dtype_path():
    df = pd.DataFrame(
        {
            "sample": ["Sample_X", "Sample_Y", "Sample_Y"],
            "fastq_1": [
                "https://raw.githubusercontent.com/nf-core/test-datasets/scrnaseq/testdata/cellranger/Sample_X_S1_L001_R1_001.fastq.gz",
                "https://raw.githubusercontent.com/nf-core/test-datasets/scrnaseq/testdata/cellranger/Sample_Y_S1_L001_R1_001.fastq.gz",
                "https://raw.githubusercontent.com/nf-core/test-datasets/scrnaseq/testdata/cellranger/Sample_Y_S1_L002_R1_001.fastq.gz",
            ],
            "fastq_2": [
                "https://raw.githubusercontent.com/nf-core/test-datasets/scrnaseq/testdata/cellranger/Sample_X_S1_L001_R2_001.fastq.gz",
                "https://raw.githubusercontent.com/nf-core/test-datasets/scrnaseq/testdata/cellranger/Sample_Y_S1_L001_R2_001.fastq.gz",
                "https://raw.githubusercontent.com/nf-core/test-datasets/scrnaseq/testdata/cellranger/Sample_Y_S1_L002_R2_001.fastq.gz",
            ],
            "expected_cells": [5000, 5000, 5000],
        }
    )

    nextflow_schema = ln.Schema(
        name="nf-core/scrnaseq pipeline - params.input schema",
        description="https://github.com/nf-core/scrnaseq/blob/4.0.0/assets/schema_input.json",
        features=[
            ln.Feature(
                name="sample",
                dtype="str",
                nullable=False,
                description="Custom sample name. This entry will be identical for multiple sequencing libraries/runs from the same sample. Spaces in sample names are automatically converted to underscores (_).",
            ).save(),
            ln.Feature(
                name="fastq_1",
                dtype="path",
                nullable=False,
                description="Full path to FastQ file for Illumina short reads 1. File has to be gzipped and have the extension “.fastq.gz” or “.fq.gz”.",
            ).save(),
            ln.Feature(
                name="fastq_2",
                dtype="path",
                description="Full path to FastQ file for Illumina short reads 2. File has to be gzipped and have the extension “.fastq.gz” or “.fq.gz”.",
            ).save(),
            ln.Feature(
                name="expected_cells",
                dtype=int,
                description="Number of cells expected for a sample. Must be an integer. If multiple rows are provided for the same sample, this must be the same number for all rows, i.e. the total number of expected cells for the sample.",
            ).save(),
            ln.Feature(
                name="seq_center",
                dtype=str,
                description="Sequencing center for the sample. If multiple rows are provided for the same sample, this must be the same string for all rows. Samples sequenced at different centers are considered different samples and must have different identifiers.",
            ).save(),
            ln.Feature(
                name="sample_type",
                dtype=str,
                description='"atac", "gex"',
            ).save(),
            ln.Feature(
                name="feature_type",
                dtype=str,
                description='"gex", "vdj", "ab", "crispr", "cmo"',
            ).save(),
        ],
    ).save()

    nextflow_schema.optionals.set(
        [
            ln.Feature.get(name="expected_cells"),
            ln.Feature.get(name="seq_center"),
            ln.Feature.get(name="sample_type"),
            ln.Feature.get(name="feature_type"),
        ]
    )

    curator = ln.curators.DataFrameCurator(df, schema=nextflow_schema)
    assert curator.validate() is None

    # clean up
    nextflow_schema.delete(permanent=True)
    ln.Feature.filter(is_type=False).delete(permanent=True)
    ln.Feature.filter(is_type=True).delete(permanent=True)


def test_cat_filters_specific_source_uid(df_disease, disease_ontology_old):
    """Specific source_uid passed to the `cat_filters`"""
    feature = ln.Feature(
        name="disease",
        dtype=bt.Disease,
        cat_filters={"source__uid": disease_ontology_old.uid},
    ).save()
    schema = ln.Schema([feature], name="test schema").save()
    curator = ln.curators.DataFrameCurator(df_disease, schema)
    try:
        curator.validate()
    except ln.errors.ValidationError as error:
        assert (
            "2 terms not validated in feature 'disease': 'HDAC4-related haploinsufficiency syndrome', 'SAMD9L-related spectrum and myeloid neoplasm risk'"
            in str(error)
        )
    schema.delete(permanent=True)
    feature.delete(permanent=True)


def test_cat_filters_specific_source(df_disease, disease_ontology_old):
    """Specific Source record passed to the `cat_filters`"""
    feature = ln.Feature(
        name="disease",
        dtype=bt.Disease,
        cat_filters={"source": disease_ontology_old},
    ).save()
    schema = ln.Schema([feature], name="test schema").save()
    curator = ln.curators.DataFrameCurator(df_disease, schema)
    try:
        curator.validate()
    except ln.errors.ValidationError as error:
        assert (
            "2 terms not validated in feature 'disease': 'HDAC4-related haploinsufficiency syndrome', 'SAMD9L-related spectrum and myeloid neoplasm risk'"
            in str(error)
        )

    schema.delete(permanent=True)
    feature.delete(permanent=True)


def test_cat_filters_multiple_relation_filters(df_disease, disease_ontology_old):
    """Multiple relation filters in cat_filters"""
    # TODO: needs to also work if both filters are from the same related model!!!
    feature = ln.Feature(
        name="disease",
        dtype=bt.Disease,
        cat_filters={
            "source__uid": disease_ontology_old.uid,
            "created_by__handle": ln.setup.settings.user.handle,
        },
    ).save()
    schema = ln.Schema([feature], name="test schema").save()
    curator = ln.curators.DataFrameCurator(df_disease, schema)
    try:
        curator.validate()
    except ln.errors.ValidationError as error:
        assert (
            "2 terms not validated in feature 'disease': 'HDAC4-related haploinsufficiency syndrome', 'SAMD9L-related spectrum and myeloid neoplasm risk'"
            in str(error)
        )
    schema.delete(permanent=True)
    feature.delete(permanent=True)


def test_cat_filters_record_schema_validation():
    parent_type = ln.Record(name="Samples", is_type=True).save()
    other_parent_type = ln.Record(name="OtherSamples", is_type=True).save()
    sampleschema = ln.Schema(
        name="sampleschema",
        features=[ln.Feature(name="sample_id", dtype=str).save()],
    ).save()
    otherschema = ln.Schema(
        name="otherschema",
        features=[ln.Feature(name="sample_label", dtype=str).save()],
    ).save()
    valid_sheet = ln.Record(
        name="samplesheet-valid",
        type=parent_type,
        is_type=True,
        schema=sampleschema,
    ).save()
    ln.Record(
        name="samplesheet-wrong-schema",
        type=parent_type,
        is_type=True,
        schema=otherschema,
    ).save()
    ln.Record(
        name="samplesheet-wrong-parent",
        type=other_parent_type,
        is_type=True,
        schema=sampleschema,
    ).save()
    feature = ln.Feature(
        name="samplesheet",
        dtype=parent_type,
        cat_filters={"type": parent_type, "is_type": True, "schema": sampleschema},
    ).save()
    schema = ln.Schema([feature], name="samplesheet validation schema").save()
    df = pd.DataFrame(
        {
            "samplesheet": pd.Categorical(
                [
                    valid_sheet.name,
                    "samplesheet-wrong-schema",
                    "samplesheet-wrong-parent",
                ]
            )
        }
    )
    curator = ln.curators.DataFrameCurator(df, schema)
    with pytest.raises(ln.errors.ValidationError) as error:
        curator.validate()
    error_message = str(error.value)
    assert "2 terms not validated in feature 'samplesheet':" in error_message
    assert "'samplesheet-wrong-schema'" in error_message
    assert "'samplesheet-wrong-parent'" in error_message

    schema.delete(permanent=True)
    feature.delete(permanent=True)
    ln.Record.filter(type=other_parent_type).delete(permanent=True)
    other_parent_type.delete(permanent=True)
    ln.Record.filter(type=parent_type).delete(permanent=True)
    parent_type.delete(permanent=True)
    sampleschema.delete(permanent=True)
    otherschema.delete(permanent=True)
    ln.Feature.filter(name__in=["sample_id", "sample_label"]).delete(permanent=True)


def test_curate_columns(df):
    """Test that columns can be curated."""
    schema = ln.Schema(
        name="sample schema",
        features=[
            ln.Feature(name="sample_id", dtype="str").save(),
            ln.Feature(name="sample_name", dtype="str").save(),
            ln.Feature(name="sample_type", dtype="str").save(),
        ],
    ).save()

    # make one column name invalid
    df.rename(columns={"sample_name": "sample_name_name"}, inplace=True)

    curator = ln.curators.DataFrameCurator(df, schema)
    try:
        curator.validate()
    except ln.errors.ValidationError as error:
        assert "column 'sample_name' not in dataframe" in str(error)

    # now fix the column
    df.rename(columns={"sample_name_name": "sample_name"}, inplace=True)
    curator.validate()

    schema.delete(permanent=True)
    ln.Feature.filter(is_type=False).delete(permanent=True)
    ln.Feature.filter(is_type=True).delete(permanent=True)


_COERCE_INT_FLOAT_CASES = {
    "int_from_str": {
        "test_int_feature": ["1", "2", "3"],
        "test_float_feature": [1.1, 2.2, 3.3],
    },
    "int_from_float": {
        "test_int_feature": [1.0, 2.0, 3.0],
        "test_float_feature": [1.1, 2.2, 3.3],
    },
    "float_from_str": {
        "test_int_feature": [1, 2, 3],
        "test_float_feature": ["1.1", "2.2", "3.3"],
    },
    "float_from_int": {
        "test_int_feature": [1, 2, 3],
        "test_float_feature": [1, 2, 3],
    },
}


def _int_float_schema(coerce_level: str | None):
    """Build an int/float schema with coerce on the feature, the schema, or neither."""
    feature_coerce = True if coerce_level == "feature" else None
    schema_coerce = True if coerce_level == "schema" else None
    f_int = ln.Feature(name="test_int_feature", dtype=int, coerce=feature_coerce).save()
    f_float = ln.Feature(
        name="test_float_feature", dtype=float, coerce=feature_coerce
    ).save()
    schema = ln.Schema(
        name="coerce_test_schema",
        features=[f_int, f_float],
        otype="DataFrame",
        coerce=schema_coerce,
    ).save()
    return f_int, f_float, schema


def _delete_coerce_schema(schema, *features):
    schema.delete(permanent=True)
    for feature in features:
        feature.delete(permanent=True)


@pytest.mark.parametrize(
    "data", _COERCE_INT_FLOAT_CASES.values(), ids=_COERCE_INT_FLOAT_CASES.keys()
)
@pytest.mark.parametrize("coerce_level", ["feature", "schema"])
def test_coerce_int_float_lossless(coerce_level, data):
    """Either coerce flag is enough for a lossless int/float conversion.

    This is pandera's rule, not a Lamin-specific fallback. Pandera coerces a
    column when `Column.coerce` is true or when `DataFrameSchema.coerce` is
    true. `Schema.coerce=True` therefore coerces every column and the index,
    including features whose own `coerce` is left unset. `Feature.coerce=True`
    coerces that column even when the schema leaves `coerce` unset. Setting
    both does not change the result, so this test checks each switch on its own.
    A feature with `coerce=False` does not turn schema-level coercion off.
    """
    f_int, f_float, schema = _int_float_schema(coerce_level)
    try:
        if coerce_level == "feature":
            assert schema.coerce is None
            assert f_int.coerce is f_float.coerce is True
        else:
            assert schema.coerce is True
            assert f_int.coerce is f_float.coerce is None
        df = pd.DataFrame(data)
        dtypes_before = df.dtypes.copy()
        ln.curators.DataFrameCurator(df, schema).validate()
        pd.testing.assert_series_equal(df.dtypes, dtypes_before)
    finally:
        _delete_coerce_schema(schema, f_int, f_float)


@pytest.mark.parametrize(
    "data", _COERCE_INT_FLOAT_CASES.values(), ids=_COERCE_INT_FLOAT_CASES.keys()
)
def test_coerce_int_float_requires_a_flag(data):
    """Conversions fail when neither the feature nor the schema sets coerce."""
    f_int, f_float, schema = _int_float_schema(None)
    try:
        assert schema.coerce is None
        assert f_int.coerce is f_float.coerce is None
        with pytest.raises(ln.errors.ValidationError):
            ln.curators.DataFrameCurator(pd.DataFrame(data), schema).validate()
    finally:
        _delete_coerce_schema(schema, f_int, f_float)


@pytest.mark.parametrize("coerce_level", ["feature", "schema"])
def test_coerce_rejects_lossy_float_to_int(coerce_level):
    """1.1 is not an int under either coerce flag.

    Same pandera OR as `test_coerce_int_float_lossless`: each flag is tested
    alone, and neither one makes a lossy cast succeed.
    """
    feature_coerce = True if coerce_level == "feature" else None
    schema_coerce = True if coerce_level == "schema" else None
    f_int = ln.Feature(name="test_int_feature", dtype=int, coerce=feature_coerce).save()
    schema = ln.Schema(features=[f_int], otype="DataFrame", coerce=schema_coerce).save()
    try:
        with pytest.raises(ln.errors.ValidationError):
            ln.curators.DataFrameCurator(
                pd.DataFrame({"test_int_feature": [1.1, 2.2, 3.3]}), schema
            ).validate()
    finally:
        _delete_coerce_schema(schema, f_int)


def test_int_float_any_width():
    """int and float accept any width, and coerce does not recast it."""
    f_int = ln.Feature(name="width_int", dtype=int).save()
    f_uint = ln.Feature(name="width_uint", dtype=int).save()
    f_float = ln.Feature(name="width_float", dtype=float).save()
    schema = ln.Schema(features=[f_int, f_uint, f_float], otype="DataFrame").save()
    schema_coerce = ln.Schema(
        features=[f_int, f_uint, f_float], otype="DataFrame", coerce=True
    ).save()
    df = pd.DataFrame(
        {
            "width_int": pd.Series([1, 2, 3], dtype="int32"),
            "width_uint": pd.Series([1, 2, 3], dtype="uint16"),
            "width_float": pd.Series([1.5, 2.5, 3.5], dtype="float32"),
        }
    )
    try:
        assert schema.coerce is None
        ln.curators.DataFrameCurator(df, schema).validate()
        coerced = df.copy()
        ln.curators.DataFrameCurator(coerced, schema_coerce).validate()
        for frame in (df, coerced):
            assert str(frame["width_int"].dtype) == "int32"
            assert str(frame["width_uint"].dtype) == "uint16"
            assert str(frame["width_float"].dtype) == "float32"
    finally:
        schema_coerce.delete(permanent=True)
        schema.delete(permanent=True)
        f_float.delete(permanent=True)
        f_uint.delete(permanent=True)
        f_int.delete(permanent=True)


def test_float_index_any_width():
    idx = ln.Feature(name="width_float_index", dtype=float).save()
    val = ln.Feature(name="width_float_value", dtype=str).save()
    schema = ln.Schema(features=[val], index=idx, otype="DataFrame").save()
    df = pd.DataFrame(
        {"width_float_value": ["a", "b"]},
        index=pd.Index([1.5, 2.5], dtype="float32", name="width_float_index"),
    )
    try:
        ln.curators.DataFrameCurator(df, schema).validate()
        assert str(df.index.dtype) == "float32"
    finally:
        schema.delete(permanent=True)
        val.delete(permanent=True)
        idx.delete(permanent=True)


def test_list_bool_accepts_bool_lists_and_rejects_a_scalar():
    feature = ln.Feature(name="flags", dtype=list[bool]).save()
    schema = ln.Schema(features=[feature], otype="DataFrame").save()
    ok = pd.DataFrame({"flags": [[True, False], [False]]})
    mixed = pd.DataFrame({"flags": [[True, False], True]})
    try:
        ln.curators.DataFrameCurator(ok, schema).validate()
        with pytest.raises(ValidationError):
            ln.curators.DataFrameCurator(mixed, schema).validate()
    finally:
        schema.delete(permanent=True)
        feature.delete(permanent=True)


def test_curator_rejects_a_non_schema():
    with pytest.raises(
        ln.errors.InvalidArgument, match="schema argument must be a Schema"
    ):
        ln.curators.DataFrameCurator(pd.DataFrame({"a": [1]}), schema="not-a-schema")


def test_int_index_any_width_and_rejects_lossy():
    """An int index uses AnyInt: int32 passes, and 1.1 is not truncated."""
    idx = ln.Feature(name="width_index", dtype=int).save()
    val = ln.Feature(name="width_value", dtype=str).save()
    schema = ln.Schema(features=[val], index=idx, otype="DataFrame").save()
    schema_coerce = ln.Schema(
        features=[val], index=idx, otype="DataFrame", coerce=True
    ).save()
    df = pd.DataFrame(
        {"width_value": ["a", "b"]},
        index=pd.Index([1, 2], dtype="int32", name="width_index"),
    )
    lossy = pd.DataFrame(
        {"width_value": ["a", "b"]},
        index=pd.Index([1.1, 2.2], name="width_index"),
    )
    try:
        ln.curators.DataFrameCurator(df, schema).validate()
        assert str(df.index.dtype) == "int32"
        with pytest.raises(ln.errors.ValidationError):
            ln.curators.DataFrameCurator(lossy, schema_coerce).validate()
    finally:
        schema_coerce.delete(permanent=True)
        schema.delete(permanent=True)
        val.delete(permanent=True)
        idx.delete(permanent=True)


@pytest.mark.parametrize(
    ("dtype", "values"),
    [
        (bool, [1, 0]),
        ("str", [1, 2]),
        ("path", [1, 2]),
        ("url", [1, 2]),
        ("num", ["1", "2"]),
        ("list[int]", [["1"], ["2"]]),
    ],
)
def test_dtype_none_coerce_is_noop(dtype, values):
    """Feature.coerce does not convert dtypes that still use a pandera Check."""
    name = f"noop_{dtype if isinstance(dtype, str) else dtype.__name__}"
    feature = ln.Feature(name=name, dtype=dtype, coerce=True).save()
    schema = ln.Schema(features=[feature], otype="DataFrame").save()
    try:
        assert schema.coerce is None
        assert feature.coerce is True
        with pytest.raises(ln.errors.ValidationError):
            ln.curators.DataFrameCurator(
                pd.DataFrame({name: values}), schema
            ).validate()
    finally:
        _delete_coerce_schema(schema, feature)


def test_wrong_datatype(df):
    feature = ln.Feature(name="sample_id", dtype=ln.ULabel).save()
    schema = ln.Schema(features=[feature]).save()

    curator = ln.curators.DataFrameCurator(df, schema)
    with pytest.raises(ln.errors.ValidationError) as excinfo:
        curator.validate()

    error_msg = str(excinfo.value)
    assert "WRONG_DATATYPE" in error_msg
    assert "sample_id" in error_msg
    assert (
        "Hint: Consider setting `feature.coerce = True` to attempt coercing values during validation to the required dtype."
        in error_msg
    )

    schema.delete(permanent=True)
    feature.delete(permanent=True)


def test_hash_index_feature(df):
    df_index = df.set_index("sample_id")
    sample_name = ln.Feature(name="sample_name", dtype="str").save()
    sample_name.uid = "OpQAD5Ifu89t"
    sample_name.save()
    sample_type = ln.Feature(name="sample_type", dtype="str").save()
    sample_type.uid = "7I4u69RiCAVy"
    sample_type.save()
    sample_id = ln.Feature(name="sample_id", dtype="str").save()
    sample_id.uid = "uValv1YfEQib"
    sample_id.save()
    schema_index = ln.Schema(
        name="sample schema with index",
        features=[
            sample_name,
            sample_type,
        ],
        index=sample_id,
    ).save()
    assert schema_index.hash == "drtQMP4N4xEebS49DO-9Jw"

    schema = ln.Schema(
        name="sample schema",
        features=[
            sample_id,
            sample_name,
            sample_type,
        ],
    ).save()
    assert schema.hash == "Z_dmk1WendD15s2FyBW1HA"

    df_null_index = df_index.copy()
    df_null_index.index = pd.Index(["sample1", None], name="sample_id")
    with pytest.raises(ValidationError) as before_regex:
        ln.curators.DataFrameCurator(df_null_index, schema_index).validate()
    sample_id.regex = r"sample[0-9]+"
    sample_id.save()
    with pytest.raises(ValidationError) as with_regex:
        ln.curators.DataFrameCurator(df_null_index, schema_index).validate()
    assert str(with_regex.value) == str(before_regex.value)

    df_categorical_index = df_index.iloc[:1].copy()
    df_categorical_index.index = pd.CategoricalIndex(df_categorical_index.index)
    ln.curators.DataFrameCurator(df_categorical_index, schema_index).validate()

    artifact = ln.Artifact.from_dataframe(
        df_index, key="curated_df.parquet", schema=schema_index
    ).save()
    assert artifact.schemas.all().one() == schema_index

    # clean up
    artifact.delete(permanent=True)
    schema_index.delete(permanent=True)
    schema.delete(permanent=True)
    ln.Feature.filter(is_type=False).delete(permanent=True)
    ln.Feature.filter(is_type=True).delete(permanent=True)


def test_add_new_from_subtype(df, isolated_space_settings):
    """Test that add_new_from works with subtypes."""
    space = ln.Space(name="curator-type-space").save()
    sample_type = ln.Record(name="SampleType", is_type=True, space=space).save()
    ln.Record(name="Type A", type=sample_type).save()
    schema = ln.Schema(
        name="sample schema",
        features=[
            ln.Feature(name="sample_id", dtype="str").save(),
            ln.Feature(name="sample_name", dtype="str").save(),
            ln.Feature(name="sample_type", dtype=sample_type).save(),
        ],
        coerce=True,
    ).save()

    curator = ln.curators.DataFrameCurator(df, schema)
    try:
        curator.validate()
    except ln.errors.ValidationError as error:
        assert "1 term not validated in feature 'sample_type': 'Type B'" in str(error)

    # add new from subtype
    curator.cat.non_validated["sample_type"]
    curator.cat.add_new_from("sample_type")
    curator.validate()
    assert sample_type.records.to_list("name") == ["Type A", "Type B"]
    assert ln.Record.get(name="Type B", type=sample_type).space_id == space.id

    # clean up
    schema.delete(permanent=True)
    ln.Feature.filter(is_type=False).delete(permanent=True)
    ln.Feature.filter(is_type=True).delete(permanent=True)
    ln.Record.filter().update(type=None)
    ln.Record.filter().delete(permanent=True)
    space.delete(permanent=True)


def test_index_feature_exclusion_from_categoricals(df):
    df_indexed = df.set_index("sample_id")

    sample_type_feature = ln.Feature(name="sample_type", dtype="cat[ULabel]").save()
    sample_id_feature = ln.Feature(name="sample_id", dtype="cat[ULabel]").save()

    # schema with sample_id as index (not in features)
    schema = ln.Schema(features=[sample_type_feature], index=sample_id_feature).save()

    curator = ln.curators.DataFrameCurator(df_indexed, schema)

    # Verify that only sample_type is in categoricals, not sample_id (index)
    categoricals_names = [
        f.name for f in curator._atomic_curator._cat_manager._categoricals
    ]
    assert "sample_type" in categoricals_names
    assert "sample_id" not in categoricals_names

    # Verify the cat_vectors do not include the index feature
    cat_vector_keys = list(curator.cat._cat_vectors.keys())
    assert "sample_type" in cat_vector_keys
    assert "sample_id" not in cat_vector_keys
    assert "columns" in cat_vector_keys

    # clean up
    schema.delete(permanent=True)
    ln.Feature.filter(is_type=False).delete(permanent=True)
    ln.Feature.filter(is_type=True).delete(permanent=True)


def test_coerced_values_are_stored_in_artifact_pandas():
    feature = ln.Feature(name="stored_coerce_int", dtype=int, coerce=True).save()
    schema = ln.Schema(features=[feature], otype="DataFrame").save()
    df = pd.DataFrame({"stored_coerce_int": ["1", "2"]})
    artifact = ln.Artifact.from_dataframe(
        df, key="stored_coerce/from_dataframe.parquet", schema=schema
    ).save()
    assert not pd.api.types.is_integer_dtype(
        df["stored_coerce_int"]
    )  # input is not mutated
    assert pd.read_parquet(artifact.path)["stored_coerce_int"].tolist() == [1, 2]

    curator = ln.curators.DataFrameCurator(
        pd.DataFrame({"stored_coerce_int": ["3", "4"]}), schema
    )
    artifact2 = curator.save_artifact(key="stored_coerce/curator.parquet")
    assert pd.read_parquet(artifact2.path)["stored_coerce_int"].tolist() == [3, 4]
    artifact.delete(permanent=True)
    artifact2.delete(permanent=True)
    schema.delete(permanent=True)
    feature.delete(permanent=True)


@pytest.mark.parametrize("coerce_level", ["feature", "schema"])
def test_coerced_dates_keep_values_when_dtype_is_unchanged(coerce_level):
    feature_coerce = True if coerce_level == "feature" else None
    schema_coerce = True if coerce_level == "schema" else None
    feature = ln.Feature(
        name="stored_coerce_date", dtype=date, coerce=feature_coerce
    ).save()
    schema = ln.Schema(
        features=[feature], otype="DataFrame", coerce=schema_coerce
    ).save()
    df = pd.DataFrame({"stored_coerce_date": ["2024-01-01", "2024-01-02"]})
    try:
        curator = ln.curators.DataFrameCurator(df, schema)
        curator.validate()
        assert df["stored_coerce_date"].tolist() == ["2024-01-01", "2024-01-02"]
        assert curator.dataset["stored_coerce_date"].tolist() == [
            date(2024, 1, 1),
            date(2024, 1, 2),
        ]
        artifact = ln.Artifact.from_dataframe(
            df, key=f"stored_coerce/dates_{coerce_level}.parquet", schema=schema
        ).save()
        assert pd.read_parquet(artifact.path)["stored_coerce_date"].tolist() == [
            date(2024, 1, 1),
            date(2024, 1, 2),
        ]
        artifact.delete(permanent=True)
    finally:
        schema.delete(permanent=True)
        feature.delete(permanent=True)


def test_noop_coercion_keeps_caller_frame_for_inplace_edits():
    number = ln.Feature(name="keep_frame_num", dtype="num", coerce=True).save()
    ln.ULabel(name="keep frame known").save()
    ln.ULabel(name="keep frame canonical").save()
    label = ln.Feature(name="keep_frame_label", dtype=ln.ULabel).save()
    schema = ln.Schema(features=[number, label], otype="DataFrame").save()
    df = pd.DataFrame(
        {
            "keep_frame_num": [1, 2],
            "keep_frame_label": pd.Categorical(["keep frame known", "keep frame typo"]),
        }
    )
    curator = ln.curators.DataFrameCurator(df, schema)
    try:
        with pytest.raises(ln.errors.ValidationError, match="keep frame typo"):
            curator.validate()
        assert curator.dataset is df
        df["keep_frame_label"] = df["keep_frame_label"].cat.rename_categories(
            {"keep frame typo": "keep frame canonical"}
        )
        curator.validate()
        assert df["keep_frame_label"].tolist() == [
            "keep frame known",
            "keep frame canonical",
        ]
    finally:
        schema.delete(permanent=True)
        number.delete(permanent=True)
        label.delete(permanent=True)
        ln.ULabel.filter(name__in=["keep frame known", "keep frame canonical"]).delete(
            permanent=True
        )


def test_standardize_fills_categorical_default_by_feature_uid():
    feature = ln.Feature(
        name="std-cat-default", dtype=ln.ULabel, default_value="fallback"
    ).save()
    schema = ln.Schema([feature], itype=ln.Feature.uid).save()
    df = pd.DataFrame({feature.uid: pd.Categorical(["known", None])})
    curator = ln.curators.DataFrameCurator(df, schema)
    try:
        curator.standardize()
        assert curator.dataset[feature.uid].tolist() == ["known", "fallback"]
    finally:
        schema.delete(permanent=True)
        feature.delete(permanent=True)
