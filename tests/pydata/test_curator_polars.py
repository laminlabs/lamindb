from datetime import date, datetime

import bionty as bt
import lamindb as ln
import pandas as pd
import pytest
from django.db import transaction
from lamindb.errors import InvalidArgument, ValidationError
from upath import UPath

pl = pytest.importorskip("polars")
pa = pytest.importorskip("pandera.polars")


@pytest.fixture(autouse=True)
def isolate_records():
    with transaction.atomic():
        yield
        transaction.set_rollback(True)


@pytest.fixture(params=[False, True], ids=["dataframe", "lazyframe"])
def as_frame(request):
    return lambda df: df.lazy() if request.param else df


def make_schema(features, **kwargs):
    return ln.Schema(
        features=[
            ln.Feature(name=name, dtype=dtype, **options).save()
            for name, dtype, options in features
        ],
        **kwargs,
    ).save()


def eager(frame):
    return frame.collect() if isinstance(frame, pl.LazyFrame) else frame


def test_polars_scalar_and_nested_dtypes(as_frame):
    schema = make_schema(
        [
            ("pl_int", int, {}),
            ("pl_float", float, {}),
            ("pl_str", str, {}),
            ("pl_bool", bool, {}),
            ("pl_num", "num", {}),
            ("pl_list", list[str], {}),
            ("pl_list_int", list[int], {}),
            ("pl_list_float", list[float], {}),
            ("pl_dict", dict, {}),
            ("pl_date", date, {}),
            ("pl_datetime", datetime, {}),
        ],
        maximal_set=True,
        ordered_set=True,
    )
    df = pl.DataFrame(
        {
            "pl_int": pl.Series([1, 2], dtype=pl.Int16),
            "pl_float": pl.Series([1.0, 2.0], dtype=pl.Float32),
            "pl_str": ["a", "b"],
            "pl_bool": [True, False],
            "pl_num": [1, 2],
            "pl_list": [["a"], ["b"]],
            "pl_list_int": pl.Series([[1], [2]], dtype=pl.List(pl.Int16)),
            "pl_list_float": pl.Series([[1.0], [2.0]], dtype=pl.List(pl.Float32)),
            "pl_dict": [{"a": 1}, {"a": 2}],
            "pl_date": [date(2024, 1, 1)] * 2,
            "pl_datetime": [datetime(2024, 1, 1)] * 2,
        }
    )
    curator = ln.curators.DataFrameCurator(as_frame(df), schema)
    assert type(curator.dataset) is type(as_frame(df))
    assert isinstance(curator._atomic_curator._pandera_schema, pa.DataFrameSchema)
    curator.validate()
    assert type(curator.dataset) is type(as_frame(df))
    assert eager(curator.dataset).equals(df)
    assert curator.dataset.collect_schema()["pl_int"] == pl.Int16
    assert curator.dataset.collect_schema()["pl_float"] == pl.Float32
    assert curator.dataset.collect_schema()["pl_list_int"] == pl.List(pl.Int16)
    assert curator.dataset.collect_schema()["pl_list_float"] == pl.List(pl.Float32)


@pytest.mark.parametrize(
    "dtype,values",
    [
        (int, ["a"]),
        (float, [1]),
        (str, [1]),
        (bool, [1]),
        (list[str], [[1]]),
        (list[int], [["a"]]),
        (list[float], [["a"]]),
        (dict, ["a"]),
        ("list[object]", [["a"]]),
        (datetime, [1]),
        ("datetime[UTC]", [1]),
    ],
)
@pytest.mark.parametrize("regex", [None, "a+"])
def test_polars_invalid_dtype(as_frame, dtype, values, regex):
    features = [("pl_invalid", dtype, {"regex": regex} if dtype is str else {})]
    data = {"pl_invalid": values}
    if regex is not None:
        features.append(("pl_regex", str, {"regex": regex}))
        data["pl_regex"] = ["b"]
    schema = make_schema(features)
    curator = ln.curators.DataFrameCurator(as_frame(pl.DataFrame(data)), schema)
    with pytest.raises(ValidationError) as error:
        curator.validate()
    assert "must fully match regex" not in str(error.value)
    assert not curator._is_validated


@pytest.mark.parametrize("coerce_on", ["feature", "schema"])
@pytest.mark.parametrize(
    "dtype,values,expected_dtype,expected_values",
    [
        (int, ["1", "2"], pl.Int64, [1, 2]),
        (float, ["1", "2"], pl.Float64, [1.0, 2.0]),
        (float, pl.Series([1.0, 2.0], dtype=pl.Float32), pl.Float32, [1.0, 2.0]),
    ],
    ids=["int-from-str", "float-from-str", "float32-preserved"],
)
def test_polars_coercion(
    as_frame, coerce_on, dtype, values, expected_dtype, expected_values
):
    schema = make_schema(
        [("pl_coerce", dtype, {"coerce": coerce_on == "feature"})],
        coerce=coerce_on == "schema",
    )
    df = pl.DataFrame({"pl_coerce": values})
    curator = ln.curators.DataFrameCurator(as_frame(df), schema)
    curator.validate()
    assert type(curator.dataset) is type(as_frame(df))
    assert curator.dataset.collect_schema()["pl_coerce"] == expected_dtype
    assert eager(curator.dataset)["pl_coerce"].to_list() == expected_values


def test_polars_coercion_is_lossless(as_frame):
    schema = make_schema([("pl_lossless", int, {"coerce": True})])
    curator = ln.curators.DataFrameCurator(
        as_frame(pl.DataFrame({"pl_lossless": [1.5]})), schema
    )
    with pytest.raises(ValidationError):
        curator.validate()


@pytest.mark.parametrize("nullable", [True, False])
@pytest.mark.parametrize("value", ["a", "b"])
def test_polars_nullability(as_frame, nullable, value):
    schema = make_schema([("pl_nullable", str, {"nullable": nullable, "regex": "a+"})])
    curator = ln.curators.DataFrameCurator(
        as_frame(pl.DataFrame({"pl_nullable": [value, None]})), schema
    )
    if nullable and value == "a":
        curator.validate()
    else:
        with pytest.raises(
            ValidationError, match="regex" if nullable else "non-nullable"
        ):
            curator.validate()


def test_polars_column_constraints(as_frame):
    schema = make_schema(
        [("pl_first", int, {}), ("pl_second", str, {"regex": "a+"})],
        maximal_set=True,
        ordered_set=True,
    )
    for df in [
        pl.DataFrame({"pl_first": [1]}),
        pl.DataFrame({"pl_second": ["a"], "pl_first": [1]}),
        pl.DataFrame({"pl_first": [1], "pl_second": ["a"], "extra": [1]}),
        pl.DataFrame({"pl_first": [1], "pl_second": ["ab"]}),
    ]:
        with pytest.raises(ValidationError):
            ln.curators.DataFrameCurator(as_frame(df), schema).validate()
    ln.curators.DataFrameCurator(
        as_frame(
            pl.DataFrame(
                {"pl_first": [1], "pl_second": ["a"], "__lamindb_record_uid__": ["x"]}
            )
        ),
        schema,
    ).validate()


def test_polars_optional_column(as_frame):
    required = ln.Feature(name="pl_required", dtype=int).save()
    optional = ln.Feature(name="pl_optional", dtype=str, regex="a+").save()
    schema = ln.Schema(features=[required, optional]).save()
    schema.optionals.add(optional)
    ln.curators.DataFrameCurator(
        as_frame(pl.DataFrame({"pl_required": [1]})), schema
    ).validate()


@pytest.mark.parametrize(
    "dtype",
    [pl.String, pl.Categorical, pl.Enum(["ID-12", "ID-12\n", "prefixID-12", "ID-١٢"])],
)
@pytest.mark.parametrize("pattern", [r"^ID-[0-9]+$", r"ID-[0-9]+"])
def test_polars_regex_native_fullmatch(as_frame, monkeypatch, dtype, pattern):
    from lamindb.curators import _polars

    def unexpected_fallback(*args):
        pytest.fail("A compatible pattern should not invoke the Python matcher")

    monkeypatch.setattr(_polars, "_matches_regex", unexpected_fallback)
    schema = make_schema([("pl_id", str, {"regex": pattern, "nullable": True})])
    for value, valid in [
        ("ID-12", True),
        ("ID-12\n", False),
        ("prefixID-12", False),
        ("ID-١٢", False),
        (None, True),
    ]:
        polars = as_frame(
            pl.DataFrame({"pl_id": pl.Series([value, None], dtype=dtype)})
        )
        pandas = pd.DataFrame({"pl_id": pd.Series([value, None], dtype="string")})
        for frame in (polars, pandas):
            curator = ln.curators.DataFrameCurator(frame, schema)
            if valid:
                curator.validate()
            else:
                with pytest.raises(ValidationError, match="must fully match regex"):
                    curator.validate()


@pytest.mark.parametrize(
    "pattern,valid,invalid",
    [
        (r"(?=ID-)[A-Z]+-[0-9]+", "ID-12", "XX-12"),
        (r"(a+)-\1", "aa-aa", "aa-a"),
        (r"(?P<key>[a-z]+)-(?P=key)", "ab-ab", "ab-ba"),
        (r"(?i)id-[0-9]+", "ID-12", "ID-12\n"),
        (r"\w+", "abc١", "abc!"),
        (r"\s+", "\x1c", "a"),
        (r"[^a]", "&", "a"),
        (r"ID-[0-9]{2}", "ID-12", "ID-123"),
    ],
)
def test_polars_regex_python_fallback(as_frame, monkeypatch, pattern, valid, invalid):
    from lamindb.curators import _polars

    original = _polars._matches_regex
    calls = []

    def track_match(value, compiled):
        calls.append(value)
        return original(value, compiled)

    monkeypatch.setattr(_polars, "_matches_regex", track_match)
    schema = make_schema([("pl_id", str, {"regex": pattern, "nullable": True})])
    for value in (valid, invalid):
        calls.clear()
        for frame in (
            as_frame(pl.DataFrame({"pl_id": [value, None]})),
            pd.DataFrame({"pl_id": [value, None]}),
        ):
            curator = ln.curators.DataFrameCurator(frame, schema)
            if value == valid:
                curator.validate()
            else:
                with pytest.raises(ValidationError, match="must fully match regex"):
                    curator.validate()
        assert value in calls


@pytest.mark.parametrize("dtype", [pl.String, pl.Categorical])
def test_polars_registry_validation(as_frame, dtype):
    ln.ULabel(name="polars known label").save()
    schema = make_schema([("pl_label", ln.ULabel, {})])
    df = pl.DataFrame(
        {"pl_label": pl.Series(["polars known label", "polars new label"], dtype=dtype)}
    )
    curator = ln.curators.DataFrameCurator(as_frame(df), schema)
    with pytest.raises(ValidationError):
        curator.validate()
    assert curator.cat.non_validated == {"pl_label": ["polars new label"]}
    curator.cat.add_new_from("pl_label")
    curator.validate()
    assert curator.cat.non_validated == {}


def test_polars_list_registry_validation(as_frame):
    ln.ULabel(name="polars list label").save()
    schema = make_schema([("pl_labels", list[ln.ULabel], {})])
    curator = ln.curators.DataFrameCurator(
        as_frame(pl.DataFrame({"pl_labels": [["polars list label"]]})), schema
    )
    curator.validate()


@pytest.mark.parametrize("inner_dtype", [pl.String, pl.Categorical])
def test_polars_distinct_registry_lists_keep_their_shape(as_frame, inner_dtype):
    ln.ULabel(name="polars distinct a").save()
    ln.ULabel(name="polars distinct b").save()
    schema = make_schema(
        [
            ("pl_list_a", list[ln.ULabel], {"nullable": True}),
            ("pl_list_b", list[ln.ULabel], {"nullable": True}),
            ("pl_scalar", ln.ULabel, {}),
        ]
    )
    frame = pl.DataFrame(
        {
            "pl_list_a": pl.Series(
                [["polars distinct a"], ["polars distinct a"], [], None],
                dtype=pl.List(inner_dtype),
            ),
            "pl_list_b": pl.Series(
                [["polars distinct b", "polars distinct a"], [], [], None],
                dtype=pl.List(inner_dtype),
            ),
            "pl_scalar": ["polars distinct a", "polars distinct b"] * 2,
        }
    )
    curator = ln.curators.DataFrameCurator(as_frame(frame), schema)
    curator.validate()
    values = curator.cat._get_unique_values()

    def as_tuples(series):
        return {None if item is None else tuple(item) for item in series}

    assert as_tuples(values["pl_list_a"]) == {("polars distinct a",), (), None}
    assert as_tuples(values["pl_list_b"]) == {
        ("polars distinct b", "polars distinct a"),
        (),
        None,
    }
    assert set(values["pl_scalar"]) == {"polars distinct a", "polars distinct b"}


def test_polars_sorted_list_registry_validation(as_frame):
    ln.ULabel(name="polars list a").save()
    ln.ULabel(name="polars list b").save()
    name = "pl_sorted_registry_list"
    schema = make_schema([(name, list[ln.ULabel], {})], sorted_by=[name])
    frame = pl.DataFrame({name: [["polars list a"], ["polars list b"]]})
    ln.curators.DataFrameCurator(as_frame(frame), schema).validate()
    with pytest.raises(ValidationError, match="not sorted"):
        ln.curators.DataFrameCurator(as_frame(frame.reverse()), schema).validate()


def test_polars_standardize(as_frame):
    schema = make_schema(
        [
            ("pl_default", str, {"default_value": "filled"}),
            ("pl_missing", int, {"nullable": True}),
        ]
    )
    curator = ln.curators.DataFrameCurator(
        as_frame(pl.DataFrame({"pl_default": ["a", None]})), schema
    )
    curator.standardize()
    assert type(curator.dataset) is type(as_frame(pl.DataFrame()))
    assert eager(curator.dataset)["pl_default"].to_list() == ["a", "filled"]
    assert eager(curator.dataset)["pl_missing"].to_list() == [None, None]
    curator.validate()

    required = make_schema([("pl_required_missing", int, {"nullable": False})])
    with pytest.raises(ValidationError, match="pl_required_missing"):
        ln.curators.DataFrameCurator(
            as_frame(pl.DataFrame({"other": [1]})), required
        ).standardize()


@pytest.mark.parametrize(
    "dtype,expected",
    [
        (date, pl.Date),
        (datetime, pl.Datetime()),
        ("datetime[UTC]", pl.Datetime(time_zone="UTC")),
        ("datetime64[ns, UTC]", pl.Datetime(time_unit="ns", time_zone="UTC")),
        ("datetime64[us]", pl.Datetime(time_unit="us")),
    ],
)
def test_polars_standardize_nullable_temporal_column(as_frame, dtype, expected):
    schema = make_schema([("pl_missing_temporal", dtype, {"nullable": True})])
    curator = ln.curators.DataFrameCurator(
        as_frame(pl.DataFrame({"pl_other": [1]})), schema
    )
    curator.standardize()
    assert curator.dataset.collect_schema()["pl_missing_temporal"] == expected
    assert eager(curator.dataset)["pl_missing_temporal"].to_list() == [None]
    curator.validate()


def test_polars_index_not_supported(as_frame):
    index = ln.Feature(name="pl_index", dtype=str).save()
    schema = ln.Schema(itype=ln.Feature, index=index).save()
    with pytest.raises(InvalidArgument, match="do not have an index"):
        ln.curators.DataFrameCurator(as_frame(pl.DataFrame({"a": [1]})), schema)


def test_polars_save_artifact(as_frame):
    schema = make_schema([("pl_saved", int, {})])
    df = pl.DataFrame({"pl_saved": [1, 2]})
    curator = ln.curators.DataFrameCurator(as_frame(df), schema)
    artifact = curator.save_artifact(key="polars/curated.parquet")
    assert artifact.schema == schema
    assert artifact.n_observations == 2
    assert eager(artifact.load())["pl_saved"].to_list() == [1, 2]
    assert ln.Artifact.get(uid=artifact.uid).load()["pl_saved"].tolist() == [1, 2]
    with artifact.open(engine="polars") as lazy:
        ln.curators.DataFrameCurator(lazy, schema).validate()


def test_polars_artifact_constructor(as_frame):
    schema = make_schema([("pl_constructor", int, {})])
    df = pl.DataFrame({"pl_constructor": [1, 2]})
    artifact = ln.Artifact.from_dataframe(
        as_frame(df), key="polars/constructor.parquet", schema=schema
    )
    assert isinstance(
        artifact._curator._atomic_curator._pandera_schema, pa.DataFrameSchema
    )
    artifact.save()
    assert artifact.n_observations == 2
    assert eager(artifact.load())["pl_constructor"].to_list() == [1, 2]
    with pytest.raises(ValidationError):
        ln.Artifact.from_dataframe(
            as_frame(pl.DataFrame({"pl_constructor": ["invalid"]})),
            key="polars/invalid.parquet",
            schema=schema,
        )


def test_lazyframe_construction_does_not_execute(monkeypatch, tmp_path):
    schema = make_schema([("pl_scanned", int, {})])
    path = tmp_path / "lazy.parquet"
    pl.DataFrame({"pl_scanned": [1, 2]}).write_parquet(path)
    lazy = pl.scan_parquet(path)

    def unexpected_collect(*args, **kwargs):
        pytest.fail("Constructing the curator must not execute the LazyFrame")

    with monkeypatch.context() as context:
        context.setattr(pl.LazyFrame, "collect", unexpected_collect)
        curator = ln.curators.DataFrameCurator(lazy, schema)
        assert curator.dataset is lazy
    curator.validate()
    assert isinstance(curator.dataset, pl.LazyFrame)
    assert "Parquet SCAN" in curator.dataset.explain()


@pytest.mark.parametrize("dtype", [int, float, str, bool, list[str]])
@pytest.mark.parametrize("values", [[], [None, None]])
def test_polars_empty_nullable_columns(as_frame, dtype, values):
    schema = make_schema([("pl_empty", dtype, {"nullable": True})])
    ln.curators.DataFrameCurator(
        as_frame(pl.DataFrame({"pl_empty": values})), schema
    ).validate()


def test_polars_empty_lists(as_frame):
    schema = make_schema([("pl_empty_list", list[str], {})])
    ln.curators.DataFrameCurator(
        as_frame(pl.DataFrame({"pl_empty_list": [[], []]})), schema
    ).validate()


@pytest.mark.parametrize("dtype", [int, float])
def test_polars_invalid_coercion(as_frame, dtype):
    schema = make_schema([("pl_bad_cast", dtype, {"coerce": True})])
    with pytest.raises(ValidationError):
        ln.curators.DataFrameCurator(
            as_frame(pl.DataFrame({"pl_bad_cast": ["not a number"]})), schema
        ).validate()


def test_polars_standardize_column_synonym(as_frame):
    feature = ln.Feature(name="pl_canonical_col", dtype=int).save()
    feature.add_synonym("pl_alias_col")
    schema = ln.Schema(features=[feature]).save()
    curator = ln.curators.DataFrameCurator(
        as_frame(pl.DataFrame({"pl_alias_col": [1]})), schema
    )
    curator.cat.standardize("columns")
    assert list(curator.dataset.collect_schema().names()) == ["pl_canonical_col"]


def test_polars_biorecord_source_filter():
    from lamindb.curators.core import DataFrameCatManager

    source = bt.Source(
        entity="bionty.CellType", organism="all", name="polars-cl", version="1"
    ).save()
    schema = make_schema([("pl_cell_source", bt.CellType, {})])
    manager = DataFrameCatManager(
        pl.DataFrame({"pl_cell_source": ["T cell"]}),
        categoricals=list(schema.members),
        sources={"pl_cell_source": source},
        schema=schema,
    )
    assert manager._cat_vectors["pl_cell_source"]._filter_kwargs["source"] == source


def test_polars_unique_values_without_registry_columns():
    schema = make_schema([("pl_no_cat", int, {})])
    curator = ln.curators.DataFrameCurator(pl.DataFrame({"pl_no_cat": [1]}), schema)
    assert curator.cat._get_unique_values() == {}


@pytest.mark.parametrize("list_values", [False, True])
def test_polars_registry_synonyms(as_frame, list_values):
    label = bt.CellType(name="polars canonical", synonyms="polars synonym").save()
    dtype = list[bt.CellType] if list_values else bt.CellType
    schema = make_schema([("pl_synonym", dtype, {})])
    values = [["polars synonym"]] if list_values else ["polars synonym"]
    curator = ln.curators.DataFrameCurator(
        as_frame(pl.DataFrame({"pl_synonym": values})), schema
    )
    with pytest.raises(ValidationError):
        curator.validate()
    curator.cat.standardize("pl_synonym")
    assert type(curator.dataset) is type(as_frame(pl.DataFrame()))
    expected = [[label.name]] if list_values else [label.name]
    assert eager(curator.dataset)["pl_synonym"].to_list() == expected
    curator.validate()


@pytest.mark.parametrize("list_values", [False, True])
def test_polars_enum_synonyms(as_frame, list_values):
    label = bt.CellType(
        name="polars enum canonical", synonyms="polars enum synonym"
    ).save()
    dtype = list[bt.CellType] if list_values else bt.CellType
    schema = make_schema([("pl_enum_synonym", dtype, {})])
    values = ["polars enum synonym"]
    enum = pl.Enum(values)
    series_dtype = pl.List(enum) if list_values else enum
    series_values = [["polars enum synonym"]] if list_values else values
    curator = ln.curators.DataFrameCurator(
        as_frame(
            pl.DataFrame(
                {"pl_enum_synonym": pl.Series(series_values, dtype=series_dtype)}
            )
        ),
        schema,
    )
    with pytest.raises(ValidationError):
        curator.validate()
    curator.cat.standardize("pl_enum_synonym")
    expected = [[label.name]] if list_values else [label.name]
    assert eager(curator.dataset)["pl_enum_synonym"].to_list() == expected
    restored = curator.dataset.collect_schema()["pl_enum_synonym"]
    restored_enum = restored.inner if list_values else restored
    assert isinstance(restored_enum, pl.Enum)
    assert list(restored_enum.categories) == ["polars enum synonym", label.name]
    curator.validate()


def test_polars_standardize_missing_registry_column(as_frame):
    schema = make_schema(
        [
            ("pl_present", int, {}),
            (
                "pl_missing_label",
                ln.ULabel,
                {"default_value": "unregistered polars label"},
            ),
        ]
    )
    curator = ln.curators.DataFrameCurator(
        as_frame(pl.DataFrame({"pl_present": [1]})), schema
    )
    curator.standardize()
    with pytest.raises(ValidationError, match="unregistered polars label"):
        curator.validate()


def test_polars_revalidate_after_filling_unregistered_default(as_frame):
    ln.ULabel(name="polars cached label").save()
    schema = make_schema(
        [
            (
                "pl_cached_label",
                ln.ULabel,
                {
                    "nullable": True,
                    "default_value": "unregistered cached default",
                },
            )
        ]
    )
    curator = ln.curators.DataFrameCurator(
        as_frame(pl.DataFrame({"pl_cached_label": ["polars cached label", None]})),
        schema,
    )
    curator.validate()
    assert curator.cat._unique_values is not None
    curator.standardize()
    assert curator.cat._unique_values is None
    with pytest.raises(ValidationError, match="unregistered cached default"):
        curator.validate()
    assert not ln.ULabel.filter(name="unregistered cached default").exists()


def test_polars_revalidate_after_adding_categorical_column(as_frame):
    known = ln.ULabel(name="polars present label").save()
    present = ln.Feature(name="pl_present_label", dtype=ln.ULabel).save()
    missing = ln.Feature(
        name="pl_added_label",
        dtype=ln.ULabel,
        nullable=True,
        default_value="unregistered added label",
    ).save()
    schema = ln.Schema(
        features=[present, missing.with_config(optional=True)],
    ).save()
    curator = ln.curators.DataFrameCurator(
        as_frame(pl.DataFrame({"pl_present_label": [known.name]})),
        schema,
    )
    curator.validate()
    curator.standardize()
    assert "pl_added_label" in curator.dataset.collect_schema().names()
    with pytest.raises(ValidationError, match="unregistered added label"):
        curator.validate()


def test_polars_csv_artifact(as_frame):
    schema = make_schema([("pl_csv", int, {"coerce": True})])
    frame = as_frame(pl.DataFrame({"pl_csv": ["1", "2"]}))
    artifact = ln.Artifact.from_dataframe(
        frame, schema=schema, key="polars/coerced.csv"
    ).save()
    assert pl.read_csv(artifact.path)["pl_csv"].to_list() == [1, 2]


def test_polars_coercion_persisted(as_frame):
    schema = make_schema([("pl_persisted", int, {"coerce": True})])
    curator = ln.curators.DataFrameCurator(
        as_frame(pl.DataFrame({"pl_persisted": ["1", "2"]})), schema
    )
    artifact = curator.save_artifact(key="polars/coerced.parquet")
    assert pl.read_parquet(artifact.path)["pl_persisted"].dtype == pl.Int64
    assert isinstance(curator.dataset, type(as_frame(pl.DataFrame())))


def test_polars_attrs_not_supported(as_frame):
    attrs = ln.Schema(itype=ln.Feature).save()
    schema = make_schema(
        [("pl_no_attrs", int, {})], slots={"attrs": attrs}, otype="DataFrame"
    )
    with pytest.raises(InvalidArgument, match="do not have an attrs slot"):
        ln.curators.DataFrameCurator(
            as_frame(pl.DataFrame({"pl_no_attrs": [1]})), schema
        )


def test_polars_flexible_schema_is_rejected(as_frame):
    ln.Feature(name="pl_flexible", dtype=int).save()
    schema = ln.Schema(itype=ln.Feature).save()
    with pytest.raises(InvalidArgument, match="flexible schema"):
        ln.curators.DataFrameCurator(
            as_frame(pl.DataFrame({"pl_flexible": [1], "unregistered_column": ["a"]})),
            schema,
        )


def test_polars_schema_coerce_with_check_columns(as_frame):
    schema = make_schema(
        [("pl_cast_int", int, {}), ("pl_no_cast_str", str, {})], coerce=True
    )
    curator = ln.curators.DataFrameCurator(
        as_frame(pl.DataFrame({"pl_cast_int": ["1"], "pl_no_cast_str": ["a"]})),
        schema,
    )
    curator.validate()
    assert curator.dataset.collect_schema()["pl_cast_int"] == pl.Int64
    assert curator.dataset.collect_schema()["pl_no_cast_str"] == pl.String


def test_lazyframe_validation_reads_source_once():
    ln.ULabel(name="polars single query label").save()
    schema = make_schema(
        [
            ("pl_once_id", str, {"unique": True, "regex": "ID-\\d"}),
            ("pl_once_value", float, {"min_value": 0}),
            ("pl_once_count", int, {"coerce": True, "nullable": False}),
            ("pl_once_label", ln.ULabel, {}),
        ],
        sorted_by=["pl_once_id"],
    )
    reads = []

    def source(frame):
        reads.append(len(frame))
        return frame

    lazy = pl.LazyFrame(
        {
            "pl_once_id": ["ID-1", "ID-2"],
            "pl_once_value": [0.5, None],
            "pl_once_count": [1.0, 2.0],
            "pl_once_label": ["polars single query label"] * 2,
        }
    ).map_batches(source)
    curator = ln.curators.DataFrameCurator(lazy, schema)
    curator.validate()
    assert reads == [2]
    assert curator.dataset.collect_schema()["pl_once_count"] == pl.Int64

    reads.clear()
    with pytest.raises(ValidationError, match="Dataframe is not sorted"):
        ln.curators.DataFrameCurator(lazy.reverse(), schema).validate()
    # The sort error needs no follow-up query.
    assert reads == [2]

    reads.clear()
    duplicates = lazy.with_columns(pl.lit("ID-1").alias("pl_once_id"))
    with pytest.raises(ValidationError, match="must be unique"):
        ln.curators.DataFrameCurator(duplicates, schema).validate()
    assert reads == [2]

    reads.clear()
    negative = lazy.with_columns(pl.col("pl_once_value") * -1)
    with pytest.raises(ValidationError, match="min_value=0"):
        ln.curators.DataFrameCurator(negative, schema).validate()
    # Only the failed check is queried again. Pandera reads the source for the
    # check and for its failure cases.
    assert reads[0] == 2 and len(reads) <= 3


@pytest.mark.parametrize(
    "dtype,values,expected",
    [
        (int, ["1", "2"], [1, 2]),
        (float, ["1.5", "2.5"], [1.5, 2.5]),
        (
            date,
            [datetime(2024, 1, 1), datetime(2024, 1, 2)],
            [date(2024, 1, 1), date(2024, 1, 2)],
        ),
    ],
)
def test_lazyframe_coercion_reads_source_once(dtype, values, expected):
    schema = make_schema(
        [("pl_once_coerce", dtype, {"coerce": True})],
        sorted_by=["pl_once_coerce"],
    )
    reads = []

    def source(frame):
        reads.append(len(frame))
        return frame

    curator = ln.curators.DataFrameCurator(
        pl.LazyFrame({"pl_once_coerce": values}).map_batches(source), schema
    )
    curator.validate()
    assert reads == [2]
    assert curator.dataset.collect()["pl_once_coerce"].to_list() == expected


def test_lazyframe_list_sort_key_reads_source_once():
    schema = make_schema(
        [("pl_once_list", list[int], {}), ("pl_once_rank", int, {})],
        sorted_by=["pl_once_list", "pl_once_rank"],
    )
    reads = []

    def source(frame):
        reads.append(len(frame))
        return frame

    lazy = pl.LazyFrame(
        {
            "pl_once_list": [[1], [1], [1, None], [2], None],
            "pl_once_rank": [1, 2, 0, 0, 0],
        }
    ).map_batches(source)
    ln.curators.DataFrameCurator(lazy, schema).validate()
    assert reads == [5]

    reads.clear()
    with pytest.raises(ValidationError, match="Dataframe is not sorted"):
        ln.curators.DataFrameCurator(lazy.reverse(), schema).validate()
    assert reads == [5]


@pytest.mark.parametrize("rule", ["unique", "sorted_by"])
def test_missing_optional_dataframe_rule_column(as_frame, rule):
    feature = ln.Feature(name="pl_missing_rule", dtype=int).save()
    schema = ln.Schema(features=[feature], **{rule: [feature.name]}).save()
    schema.optionals.add(feature)
    frame = as_frame(pl.DataFrame({"other": [1]}))
    with pytest.raises(ValidationError, match="Missing dataframe rule columns"):
        ln.curators.DataFrameCurator(frame, schema).validate()


def test_lazyframe_query_error_is_not_reported_as_sort_error(monkeypatch):
    from lamindb.curators import core

    schema = make_schema([("pl_query_error", int, {})], sorted_by=["pl_query_error"])
    curator = ln.curators.DataFrameCurator(
        pl.LazyFrame({"pl_query_error": [1, 2]}), schema
    )

    def fail_collect(query):
        raise pl.exceptions.ComputeError("source read failed")

    monkeypatch.setattr(core, "_polars_collect_streaming", fail_collect)
    with pytest.raises(pl.exceptions.ComputeError, match="source read failed"):
        curator.validate()


def test_lazyframe_invalid_cast_with_sort_reports_coercion():
    schema = make_schema(
        [("pl_bad_cast_sorted", int, {"coerce": True})],
        sorted_by=["pl_bad_cast_sorted"],
    )
    with pytest.raises(ValidationError, match="coerce|coerc"):
        ln.curators.DataFrameCurator(
            pl.LazyFrame({"pl_bad_cast_sorted": ["not a number"]}), schema
        ).validate()


def test_lazyframe_failure_reports_only_failed_check():
    schema = make_schema([("pl_target_check", int, {"min_value": 0, "max_value": 10})])
    curator = ln.curators.DataFrameCurator(
        pl.LazyFrame({"pl_target_check": [-1]}), schema
    )
    column = curator._atomic_curator._pandera_schema.columns["pl_target_check"]

    def unexpected_check(data):
        pytest.fail("A passing check must not run again when reporting a failure")

    column.checks[1] = pa.Check(unexpected_check, error="max_value=10")
    with pytest.raises(ValidationError, match="min_value=0"):
        curator.validate()


@pytest.mark.parametrize("descending", [False, True])
@pytest.mark.parametrize(
    "values,dtype",
    [
        ([], pl.List(pl.Int64)),
        ([[], [1], [1, None], None], pl.List(pl.Int64)),
        ([[], [[1]], [[1], [2]], None], pl.List(pl.List(pl.Int64))),
        (
            [{"x": 1, "items": []}, {"x": 1, "items": [None]}, None],
            pl.Struct({"x": pl.Int64, "items": pl.List(pl.Int64)}),
        ),
    ],
)
def test_lazyframe_list_sort_expression_matches_existing(values, dtype, descending):
    from lamindb.curators.core import (
        _polars_collect_streaming,
        _polars_compare_values,
        _polars_sorted_check,
    )

    frame = pl.DataFrame({"value": pl.Series(values, dtype=dtype)}).lazy()
    value = pl.col("value")
    difference = _polars_compare_values(value.shift(1), value, dtype, not descending)
    combined = frame.select(
        (
            pl.when(pl.int_range(0, pl.len()) == 0).then(0).otherwise(difference) <= 0
        ).all()
    )
    expected = (
        _polars_sorted_check(frame, [("value", not descending)], "ieee")
        .collect()
        .item()
    )
    assert _polars_collect_streaming(combined).item() == expected


def test_polars_column_rules(as_frame):
    schema = make_schema(
        [
            ("pl_rule_id", str, {"unique": True}),
            ("pl_rule_group", str, {"nullable": True}),
            ("pl_rule_rank", int, {}),
        ],
        unique=["pl_rule_group", "pl_rule_rank"],
        sorted_by=["pl_rule_group", ("pl_rule_rank", False)],
    )
    df = pl.DataFrame(
        {
            "pl_rule_id": [None, "ID-2", "ID-3", "ID-4"],
            "pl_rule_group": ["a", "a", "b", "b"],
            "pl_rule_rank": [2, 1, 2, 1],
        }
    )
    curator = ln.curators.DataFrameCurator(as_frame(df), schema)
    curator.validate()
    assert isinstance(curator.dataset, type(as_frame(df)))
    artifact = curator.save_artifact(
        key=f"polars/rules-{type(curator.dataset).__name__}.parquet",
    )
    artifact.delete(permanent=True)

    invalid_cases = [
        (
            df.with_columns(pl.Series("pl_rule_id", ["ID-1", "ID-1", None, "ID-4"])),
            r"\['pl_rule_id'\] must be unique",
        ),
        (
            df.with_columns(pl.Series("pl_rule_id", [None, "ID-2", None, "ID-4"])),
            r"\['pl_rule_id'\] must be unique",
        ),
        (
            df.with_columns(pl.Series("pl_rule_rank", [2, 2, 2, 1])),
            r"\['pl_rule_group', 'pl_rule_rank'\] must be unique",
        ),
        (
            df.with_columns(
                pl.Series("pl_rule_group", ["a", "a", None, None]),
                pl.Series("pl_rule_rank", [2, 1, 2, 2]),
            ),
            r"\['pl_rule_group', 'pl_rule_rank'\] must be unique",
        ),
        (df.with_columns(pl.Series("pl_rule_rank", [1, 2, 2, 1])), "not sorted"),
    ]
    for invalid, match in invalid_cases:
        with pytest.raises(ValidationError, match=match):
            ln.curators.DataFrameCurator(as_frame(invalid), schema).validate()


def test_polars_rule_column_names_are_literal(as_frame):
    schema = make_schema(
        [
            ("^literal_rule$", int, {"min_value": 2, "unique": True}),
            ("literal_rule", int, {}),
        ],
        sorted_by=["^literal_rule$"],
    )
    valid = pl.DataFrame({"^literal_rule$": [2, 3], "literal_rule": [0, 0]})
    ln.curators.DataFrameCurator(as_frame(valid), schema).validate()
    invalid_cases = [
        pl.DataFrame({"^literal_rule$": [2, 2], "literal_rule": [2, 3]}),
        pl.DataFrame({"^literal_rule$": [3, 2], "literal_rule": [2, 3]}),
        pl.DataFrame({"^literal_rule$": [1, 3], "literal_rule": [2, 3]}),
    ]
    for frame in invalid_cases:
        with pytest.raises(ValidationError):
            ln.curators.DataFrameCurator(as_frame(frame), schema).validate()


def test_polars_categorical_rule_column_name_is_literal(as_frame):
    label = bt.CellType(name="literal canonical", synonyms="literal synonym").save()
    schema = make_schema(
        [("^literal_cat$", bt.CellType, {"unique": True}), ("literal_cat", str, {})]
    )
    curator = ln.curators.DataFrameCurator(
        as_frame(
            pl.DataFrame(
                {"^literal_cat$": ["literal synonym"], "literal_cat": ["unrelated"]}
            )
        ),
        schema,
    )
    with pytest.raises(ValidationError):
        curator.validate()
    curator.cat.standardize("^literal_cat$")
    assert eager(curator.dataset)["^literal_cat$"].to_list() == [label.name]
    assert eager(curator.dataset)["literal_cat"].to_list() == ["unrelated"]
    curator.validate()


@pytest.mark.parametrize("list_field", [False, True])
def test_polars_rule_struct_field_names_are_literal(as_frame, list_field):
    name = f"pl_literal_struct_{list_field}"
    schema = make_schema([(name, dict, {})], sorted_by=[name])
    item_type = pl.List(pl.Int64) if list_field else pl.Int64
    dtype = pl.Struct({"^x$": item_type, "x": item_type})
    first, second = ([1], [2]) if list_field else (1, 2)
    frame = pl.DataFrame(
        {
            name: pl.Series(
                [{"^x$": first, "x": second}, {"^x$": second, "x": first}],
                dtype=dtype,
            )
        }
    )
    ln.curators.DataFrameCurator(as_frame(frame), schema).validate()
    with pytest.raises(ValidationError, match="not sorted"):
        ln.curators.DataFrameCurator(as_frame(frame.reverse()), schema).validate()


def test_polars_unique_struct_field_names_are_literal(as_frame):
    name = "pl_literal_unique_struct"
    schema = make_schema([(name, dict, {"unique": True})])
    dtype = pl.Struct({"^x$": pl.Float64, "x": pl.Float64})
    frame = pl.DataFrame(
        {
            name: pl.Series(
                [{"^x$": None, "x": 1.0}, {"^x$": float("nan"), "x": 1.0}],
                dtype=dtype,
            )
        }
    )
    ln.curators.DataFrameCurator(as_frame(frame), schema).validate()


@pytest.mark.parametrize(
    "feature_dtype,polars_dtype,values",
    [
        (float, pl.Float64, [None, float("nan")]),
        (list[float], pl.List(pl.Float64), [[None], [float("nan")]]),
    ],
)
def test_polars_unique_distinguishes_nan_from_null(
    as_frame, feature_dtype, polars_dtype, values
):
    feature = ln.Feature(
        name=f"pl_unique_missing_{polars_dtype}",
        dtype=feature_dtype,
        nullable=True,
        unique=True,
    ).save()
    schema = ln.Schema([feature]).save()
    frame = pl.DataFrame({feature.name: pl.Series(values, dtype=polars_dtype)})
    ln.curators.DataFrameCurator(as_frame(frame), schema).validate()


@pytest.mark.parametrize("backend", ["pandas", "polars", "lazyframe"])
def test_sorted_categories_use_value_order_rules(backend):
    import pandas as pd
    from lamindb.curators.core import _is_sorted

    if backend == "pandas":
        frame = pd.DataFrame(
            {"x": pd.Categorical(["a", "b"], categories=["b", "a"], ordered=True)}
        )
    else:
        frame = pl.DataFrame({"x": pl.Series(["a", "b"], dtype=pl.Enum(["b", "a"]))})
        if backend == "lazyframe":
            frame = frame.lazy()
    assert _is_sorted(frame, [("x", True)], backend != "pandas")
    assert not _is_sorted(frame, [("x", False)], backend != "pandas")


@pytest.mark.parametrize("backend", ["pandas", "pandas-arrow", "polars", "lazyframe"])
@pytest.mark.parametrize(
    "rows, expected",
    [
        ([], True),
        ([(1.0, 1)], True),
        ([(1.0, 2), (1.0, 2), (1.0, 1), (2.0, 3), (float("nan"), 2), (None, 1)], True),
        ([(1.0, 1), (1.0, 2)], False),
        ([(2.0, 3), (1.0, 2)], False),
        ([(None, 2), (1.0, 1)], False),
        ([(float("nan"), 1), (2.0, 1)], False),
        # NumPy NaN is missing and written as null; Arrow keeps NaN as a value.
        ([(None, 2), (float("nan"), 1)], "pandas"),
    ],
)
def test_sort_order_adjacent_rows(backend, rows, expected):
    import pandas as pd
    import pyarrow as pa
    from lamindb.curators.core import _is_sorted

    if isinstance(expected, str):
        expected = backend == expected
    if backend == "pandas":
        frame = pd.DataFrame(rows, columns=["a", "b"], index=[0] * len(rows))
    elif backend == "pandas-arrow":
        a = pa.array([row[0] for row in rows], type=pa.float64(), from_pandas=False)
        frame = pd.DataFrame(
            {
                "a": pd.Series(a, dtype=pd.ArrowDtype(pa.float64())),
                "b": [row[1] for row in rows],
            }
        )
    else:
        frame = pl.DataFrame(
            rows, schema={"a": pl.Float64, "b": pl.Int64}, orient="row"
        )
        if backend == "lazyframe":
            frame = frame.lazy()
    assert (
        _is_sorted(frame, [("a", True), ("b", False)], not backend.startswith("pandas"))
        is expected
    )


@pytest.mark.parametrize(
    "backend", ["pandas-arrow", "struct", "list", "polars", "lazyframe"]
)
@pytest.mark.parametrize("width", [32, 64])
@pytest.mark.parametrize("descending", [False, True])
def test_float_total_order_bit_patterns(backend, width, descending):
    import numpy as np
    import pandas as pd
    import pyarrow as pa
    from lamindb.curators.core import _is_sorted

    if width == 32:
        bits = [
            0xFFC00001,
            0xFFC00000,
            0xFF800001,
            0xFF800000,
            0xBF800000,
            0x80000000,
            0,
            0x3F800000,
            0x7F800000,
            0x7F800001,
            0x7FC00000,
            0x7FC00001,
        ]
        uint_dtype, float_dtype, arrow_dtype = np.uint32, np.float32, pa.float32()
    else:
        bits = [
            0xFFF8000000000001,
            0xFFF8000000000000,
            0xFFF0000000000001,
            0xFFF0000000000000,
            0xBFF0000000000000,
            0x8000000000000000,
            0,
            0x3FF0000000000000,
            0x7FF0000000000000,
            0x7FF0000000000001,
            0x7FF8000000000000,
            0x7FF8000000000001,
        ]
        uint_dtype, float_dtype, arrow_dtype = np.uint64, np.float64, pa.float64()
    if descending:
        bits.reverse()

    def frame(patterns):
        floats = np.array(patterns, dtype=uint_dtype).view(float_dtype)
        values = pa.concat_arrays(
            [pa.array(floats, from_pandas=False), pa.array([None], type=arrow_dtype)]
        )
        if backend == "struct":
            values = pa.StructArray.from_arrays([values], names=["field"])
        elif backend == "list":
            offsets = pa.array(range(len(values) + 1), type=pa.int32())
            values = pa.ListArray.from_arrays(offsets, values)
        if backend in {"pandas-arrow", "struct", "list"}:
            return pd.DataFrame(
                {"x": pd.Series(values, dtype=pd.ArrowDtype(values.type))}
            )
        frame = pl.from_arrow(pa.table({"x": values}))
        return frame.lazy() if backend == "lazyframe" else frame

    is_polars = backend in {"polars", "lazyframe"}
    assert _is_sorted(frame(bits), [("x", not descending)], is_polars)
    for index in (0, 1, 5, 9, 10):
        invalid = bits.copy()
        invalid[index], invalid[index + 1] = invalid[index + 1], invalid[index]
        assert not _is_sorted(frame(invalid), [("x", not descending)], is_polars)


@pytest.mark.parametrize("descending", [False, True])
@pytest.mark.parametrize("dtype", [float, object])
def test_pandas_numpy_signed_zero_total_order(descending, dtype):
    import pandas as pd
    from lamindb.curators.core import _is_sorted

    values = [0.0, -0.0] if descending else [-0.0, 0.0]
    assert _is_sorted(
        pd.DataFrame({"x": pd.Series(values, dtype=dtype)}),
        [("x", not descending)],
        False,
    )
    assert not _is_sorted(
        pd.DataFrame({"x": pd.Series(values[::-1], dtype=dtype)}),
        [("x", not descending)],
        False,
    )


@pytest.mark.parametrize("backend", ["pandas", "polars", "lazyframe"])
def test_sorted_categories_use_value_order(backend):
    import pandas as pd
    from lamindb.curators.core import _is_sorted

    if backend == "pandas":
        frame = pd.DataFrame(
            {"c": pd.Categorical(["a", "b"], categories=["b", "a"], ordered=True)}
        )
    else:
        frame = pl.DataFrame({"c": pl.Series(["a", "b"], dtype=pl.Enum(["b", "a"]))})
        if backend == "lazyframe":
            frame = frame.lazy()
    assert _is_sorted(frame, [("c", True)], backend != "pandas")
    assert not _is_sorted(frame, [("c", False)], backend != "pandas")


@pytest.mark.parametrize("kind", ["large_list", "fixed_list", "list_view", "map"])
def test_pandas_arrow_nested_float_total_order(kind):
    import pandas as pd
    import pyarrow as pa
    from lamindb.curators.core import _is_sorted

    if kind == "list_view" and not hasattr(pa, "list_view"):
        pytest.skip("PyArrow does not provide list views")
    if kind == "map":
        dtype = pa.map_(pa.string(), pa.float64())
        values = [[("a", -0.0)], [("a", 0.0)]]
    else:
        dtype = {
            "large_list": lambda: pa.large_list(pa.float64()),
            "fixed_list": lambda: pa.list_(pa.float64(), 1),
            "list_view": lambda: pa.list_view(pa.float64()),
        }[kind]()
        values = [[-0.0], [0.0]]

    def frame(items):
        array = pa.array(items, type=dtype, from_pandas=False)
        return pd.DataFrame({"x": pd.Series(array, dtype=pd.ArrowDtype(dtype))})

    assert _is_sorted(frame(values), [("x", True)], False)
    assert not _is_sorted(frame(values[::-1]), [("x", True)], False)


def test_lazyframe_default_sorted_save_uses_native_sink(monkeypatch):
    import pyarrow.parquet as pq

    schema = make_schema([("lazy_sort_value", int, {})], sorted_by=["lazy_sort_value"])
    curator = ln.curators.DataFrameCurator(
        pl.DataFrame({"lazy_sort_value": [1, 2, 3]}).lazy(), schema
    )
    calls = []
    sink = pl.LazyFrame.sink_parquet

    def record_sink(self, path, **kwargs):
        calls.append(path)
        return sink(self, path, **kwargs)

    def no_rewrite(*args, **kwargs):
        raise AssertionError("Default save must not rewrite the Parquet file")

    monkeypatch.setattr(pl.LazyFrame, "sink_parquet", record_sink)
    monkeypatch.setattr(pq, "ParquetWriter", no_rewrite)
    artifact = curator.save_artifact(key="polars/native-sorted.parquet")
    assert len(calls) == 2
    assert not pq.ParquetFile(artifact.path).metadata.row_group(0).sorting_columns
    artifact.delete(permanent=True)


def test_polars_struct_sort_by_leaves(as_frame):
    schema = make_schema(
        [
            ("pl_sort_struct_group", str, {}),
            ("pl_sort_struct", dict, {"nullable": True}),
            ("pl_sort_struct_rank", int, {}),
        ],
        sorted_by=["pl_sort_struct_group", "pl_sort_struct", "pl_sort_struct_rank"],
        sort_order="ieee",
    )
    dtype = pl.Struct({"x": pl.Int64, "n": pl.Struct({"y": pl.Int64})})

    def frame(structs, ranks):
        return pl.DataFrame(
            {
                "pl_sort_struct_group": ["a"] * len(ranks),
                "pl_sort_struct": structs,
                "pl_sort_struct_rank": ranks,
            },
            schema={
                "pl_sort_struct_group": pl.String,
                "pl_sort_struct": dtype,
                "pl_sort_struct_rank": pl.Int64,
            },
        )

    # Leaves x, n.y are compared with nulls last; ancestor nulls are null leaves.
    df = frame(
        [{"x": 1, "n": {"y": 2}}, {"x": 1, "n": None}, {"x": None, "n": {"y": 1}}],
        [1, 1, 1],
    )
    curator = ln.curators.DataFrameCurator(as_frame(df), schema)
    artifact = curator.save_artifact(
        key=f"polars/struct-sort-{type(curator.dataset).__name__}.parquet",
    )
    artifact.delete(permanent=True)

    invalid_cases = [
        frame([{"x": 1, "n": None}, {"x": 1, "n": {"y": 2}}], [1, 1]),
        frame([None, {"x": 1, "n": None}], [1, 1]),
        # A null struct and an all-null struct tie on every leaf.
        frame([{"x": None, "n": None}, None], [2, 1]),
    ]
    for invalid in invalid_cases:
        with pytest.raises(ValidationError, match="not sorted"):
            ln.curators.DataFrameCurator(as_frame(invalid), schema).validate()


@pytest.mark.parametrize("descending", [False, True])
def test_polars_list_sort(as_frame, descending, tmp_path):
    import pyarrow.parquet as pq

    schema = make_schema(
        [
            ("pl_sort_list", list[int], {"nullable": True}),
            ("pl_sort_list_rank", int, {}),
        ],
        sorted_by=[("pl_sort_list", not descending), ("pl_sort_list_rank", False)],
        sort_order="ieee",
    )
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
    rows = [*prefix, (None, 2), (None, 1)]
    df = pl.DataFrame(
        rows,
        schema={"pl_sort_list": pl.List(pl.Int64), "pl_sort_list_rank": pl.Int64},
        orient="row",
    )
    curator = ln.curators.DataFrameCurator(as_frame(df), schema)
    curator.validate()
    artifact = curator.save_artifact(
        key=f"polars/list-sort-{descending}-{type(curator.dataset).__name__}.parquet"
    )
    assert not pq.ParquetFile(artifact.path).metadata.row_group(0).sorting_columns
    assert pl.read_parquet(artifact.path).to_dicts() == df.to_dicts()
    artifact.delete(permanent=True)

    for bad_rows in [
        [([1, None], 0), ([1, 2], 0)],
        [([1, 2], 1), ([1, 2], 2)],
        [(None, 0), ([1], 0)],
    ]:
        bad = pl.DataFrame(bad_rows, schema=df.schema, orient="row")
        with pytest.raises(ValidationError, match="not sorted"):
            ln.curators.DataFrameCurator(as_frame(bad), schema).validate()


@pytest.mark.parametrize("descending", [False, True])
def test_polars_list_inside_struct_sort(as_frame, descending, tmp_path):
    import pyarrow.parquet as pq

    schema = make_schema(
        [("pl_list_struct", dict, {"nullable": True}), ("pl_list_rank", int, {})],
        sorted_by=[("pl_list_struct", not descending), "pl_list_rank"],
        sort_order="ieee",
    )
    dtype = pl.Struct(
        {
            "x": pl.Int64,
            "nested": pl.Struct({"items": pl.List(pl.Int64), "tail": pl.Int64}),
        }
    )
    df = pl.DataFrame(
        {
            "pl_list_struct": [
                {"x": 0, "nested": {"items": [2], "tail": 7}},
                {"x": 1, "nested": {"items": [1, 2], "tail": 0}},
                {"x": 1, "nested": {"items": [1, 2], "tail": 1}},
                {"x": 1, "nested": {"items": [1, None], "tail": 0}},
                {"x": 1, "nested": {"items": None, "tail": 0}},
                {"x": None, "nested": {"items": [1], "tail": 0}},
                None,
                {"x": None, "nested": None},
            ],
            "pl_list_rank": [0, 0, 0, 0, 0, 0, 1, 2],
        },
        schema={"pl_list_struct": dtype, "pl_list_rank": pl.Int64},
    )
    if descending:
        df = df[[2, 1, 3, 4, 0, 5, 6, 7]]
    curator = ln.curators.DataFrameCurator(as_frame(df), schema)
    curator.validate()
    artifact = curator.save_artifact(
        key=f"polars/list-in-struct-{descending}-{type(curator.dataset).__name__}.parquet"
    )
    assert not pq.ParquetFile(artifact.path).metadata.row_group(0).sorting_columns
    assert pl.read_parquet(artifact.path).to_dicts() == df.to_dicts()
    artifact.delete(permanent=True)

    invalid_rows = [2, 1, 0, 3, 4, 5, 6, 7] if descending else [0, 3, 1, 2, 4, 5, 6, 7]
    invalid = df[invalid_rows]
    with pytest.raises(ValidationError, match="not sorted"):
        ln.curators.DataFrameCurator(as_frame(invalid), schema).validate()


@pytest.mark.parametrize("backend", ["pandas", "polars", "lazyframe"])
@pytest.mark.parametrize(
    "rows, expected",
    [
        ([], True),
        ([([], 1)], True),
        ([(None, 1), (None, 2)], False),
        ([([1.0, 3.0], 2), ([1.0, float("nan")], 2), ([1.0, None], 1)], True),
        # Polars orders NaN before null; pandas lists treat NaN as missing.
        ([([1.0, 3.0], 2), ([1.0, float("nan")], 1), ([1.0, None], 2)], "polars"),
        ([([1.0, None], 1), ([1.0, 3.0], 1)], False),
        ([([], 1), ([1.0], 1), ([1.0, 2.0], 1), (None, 1)], True),
        ([([1.0, 2.0], 1), ([1.0], 1)], False),
    ],
)
def test_list_sort_adjacent_rows(backend, rows, expected):
    import pandas as pd
    from lamindb.curators.core import _is_sorted

    if isinstance(expected, str):
        expected = backend != "pandas"
    if backend == "pandas":
        frame = pd.DataFrame(rows, columns=["a", "b"], index=[0] * len(rows))
    else:
        frame = pl.DataFrame(
            rows, schema={"a": pl.List(pl.Float64), "b": pl.Int64}, orient="row"
        )
        if backend == "lazyframe":
            frame = frame.lazy()
    assert (
        _is_sorted(frame, [("a", True), ("b", False)], backend != "pandas") is expected
    )


@pytest.mark.parametrize("descending", [False, True])
def test_polars_untyped_empty_lists_sort(as_frame, descending):
    schema = make_schema(
        [("pl_empty_list_sort", list[int], {"nullable": True})],
        sorted_by=[("pl_empty_list_sort", not descending)],
    )
    df = pl.DataFrame({"pl_empty_list_sort": [[], [], None]})
    assert df.schema["pl_empty_list_sort"] == pl.List(pl.Null)
    ln.curators.DataFrameCurator(as_frame(df), schema).validate()


@pytest.mark.parametrize("backend", ["pandas", "polars", "lazyframe"])
@pytest.mark.parametrize("descending", [False, True])
@pytest.mark.parametrize(
    "element_type, polars_type, values",
    [
        (str, pl.String, [[], ["a"], ["a", "b"], ["a", None], ["b"]]),
        (
            bool,
            pl.Boolean,
            [[], [False], [False, True], [False, None], [True]],
        ),
    ],
)
def test_scalar_list_sort(backend, descending, element_type, polars_type, values):
    import pandas as pd

    name = f"scalar_list_sort_{element_type.__name__}"
    schema = make_schema(
        [(name, list[element_type], {"nullable": True})],
        sorted_by=[(name, not descending)],
        sort_order="ieee",
    )

    def frame(values):
        if backend == "pandas":
            return pd.DataFrame({name: values})
        data = pl.DataFrame(
            {name: values},
            schema={name: pl.List(polars_type)},
        )
        return data.lazy() if backend == "lazyframe" else data

    invalid = [values[3], values[2]]
    if descending:
        values = [values[i] for i in [4, 2, 3, 1, 0]]
    ln.curators.DataFrameCurator(frame([*values, None]), schema).validate()
    with pytest.raises(ValidationError, match="not sorted"):
        ln.curators.DataFrameCurator(frame(invalid), schema).validate()


@pytest.mark.parametrize("descending", [False, True])
@pytest.mark.parametrize(
    "dtype, values",
    [
        (
            pl.List(pl.List(pl.Int64)),
            [[], [[1], [2]], [[1], [None]], [[1], None], None],
        ),
        (
            pl.List(pl.Struct({"x": pl.Int64, "y": pl.Int64})),
            [
                [],
                [{"x": 1, "y": 3}],
                [{"x": 1, "y": None}],
                [None],
                [{"x": None, "y": None}],
                None,
            ],
        ),
    ],
)
def test_polars_nested_list_values(as_frame, descending, dtype, values):
    from lamindb.curators.core import _is_sorted

    if descending:
        values = [*values[1:-1], values[0], values[-1]]
    frame = as_frame(pl.DataFrame({"value": pl.Series("value", values, dtype=dtype)}))
    assert _is_sorted(frame, [("value", not descending)], True)
    invalid = pl.DataFrame({"value": pl.Series("value", values[::-1], dtype=dtype)})
    assert not _is_sorted(as_frame(invalid), [("value", not descending)], True)


def test_list_key_after_preceding_sort_key(as_frame):
    from lamindb.curators.core import _is_sorted

    df = pl.DataFrame({"group": ["a", "a", "b", "b"], "values": [[2], [3], [0], [1]]})
    assert _is_sorted(as_frame(df), [("group", True), ("values", True)], True)
    invalid = df[[1, 0, 2, 3]]
    assert not _is_sorted(as_frame(invalid), [("group", True), ("values", True)], True)


def test_lazyframe_failed_sorted_save_does_not_leave_curator_validated():
    schema = make_schema(
        [("invalid_streamed_sort", int, {})], sorted_by=["invalid_streamed_sort"]
    )
    curator = ln.curators.DataFrameCurator(
        pl.LazyFrame({"invalid_streamed_sort": [2, 1]}), schema
    )
    with pytest.raises(ValidationError, match="not sorted"):
        curator.save_artifact()
    assert not curator._is_validated
    assert not curator._atomic_curator._is_validated
    with pytest.raises(ValidationError, match="not sorted"):
        curator.validate()


@pytest.mark.parametrize(
    "suffix,keyword",
    [
        (".parquet", "_lamindb_sorted_by"),
        (".csv", "_lamindb_sorted_by"),
    ],
)
def test_lazyframe_sorted_write_executes_source_once(tmp_path, suffix, keyword):
    from lamindb.core.storage.objects import write_to_disk
    from packaging.version import Version

    if keyword == "_lamindb_sorted_by" and Version(pl.__version__) < Version("1.36"):
        pytest.skip("Polars shares sink sources from 1.36")
    rows = []

    def count(batch):
        rows.append(batch.height)
        return batch

    def source(values):
        return pl.LazyFrame({"value": values}).map_batches(
            count, schema={"value": pl.Int64}, streamable=True
        )

    path = tmp_path / f"sorted{suffix}"
    write_to_disk(source([1, 2, 2, 3]), path, **{keyword: [("value", True)]})
    assert sum(rows) == 4
    existing = tmp_path / f"existing{suffix}"
    existing.write_bytes(b"existing file")
    with pytest.raises(ValidationError, match="not sorted"):
        write_to_disk(source([1, 3, 2]), existing, **{keyword: [("value", True)]})
    assert existing.read_bytes() == b"existing file"
    assert sorted(p.name for p in tmp_path.iterdir()) == sorted(
        [path.name, existing.name]
    )


@pytest.mark.parametrize(
    "suffix,keyword",
    [
        (".parquet", "_lamindb_sorted_by"),
        (".csv", "_lamindb_sorted_by"),
    ],
)
def test_lazyframe_sorted_write_requires_ordered_sink(tmp_path, suffix, keyword):
    from lamindb.core.storage.objects import write_to_disk

    path = tmp_path / f"existing{suffix}"
    path.write_bytes(b"existing file")
    with pytest.raises(InvalidArgument, match="maintain_order=True"):
        write_to_disk(
            pl.LazyFrame({"value": [1, 2, 3]}),
            path,
            maintain_order=False,
            **{keyword: [("value", True)]},
        )
    assert path.read_bytes() == b"existing file"


@pytest.mark.parametrize(
    "dtype,values,lower,upper",
    [
        (int, [0, 5, 10, None], 0, 10),
        (float, [0.0, 5.5, 10.0, float("nan")], 0.0, 10.0),
        ("num", [0.0, 5.5, 10.0, None], 0, 10),
    ],
)
def test_polars_numeric_feature_bounds(as_frame, dtype, values, lower, upper):
    schema = make_schema(
        [
            (
                "pl_bounded_numeric",
                dtype,
                {"min_value": lower, "max_value": upper},
            )
        ]
    )
    ln.curators.DataFrameCurator(
        as_frame(pl.DataFrame({"pl_bounded_numeric": values})), schema
    ).validate()
    for invalid_values, match in (
        ([lower - 1, upper], "min_value"),
        ([lower, upper + 1], "max_value"),
    ):
        with pytest.raises(ValidationError, match=match):
            ln.curators.DataFrameCurator(
                as_frame(pl.DataFrame({"pl_bounded_numeric": invalid_values})),
                schema,
            ).validate()


def test_polars_external_features(as_frame):
    external = ln.Feature(name="pl_external", dtype=str).save()
    external_schema = ln.Schema(features=[external]).save()
    schema = make_schema(
        [("pl_internal", int, {})],
        slots={"__external__": external_schema},
        otype="DataFrame",
    )
    curator = ln.curators.DataFrameCurator(
        as_frame(pl.DataFrame({"pl_internal": [1]})),
        schema,
        features={"pl_external": "external value"},
    )
    artifact = curator.save_artifact(key="polars/external.parquet")
    assert artifact.features.get_values()["pl_external"] == "external value"


def test_polars_null_lists_do_not_match_scalar_string(as_frame):
    schema = make_schema([("pl_wrong_list", str, {})])
    with pytest.raises(ValidationError):
        ln.curators.DataFrameCurator(
            as_frame(pl.DataFrame({"pl_wrong_list": [[], []]})), schema
        ).validate()


def test_polars_standardize_empty_frame_preserves_rows(as_frame):
    schema = make_schema([("pl_empty_default", str, {"default_value": "filled"})])
    curator = ln.curators.DataFrameCurator(as_frame(pl.DataFrame()), schema)
    curator.standardize()
    assert eager(curator.dataset).height == 0
    curator.validate()


@pytest.mark.parametrize("suffix", [".parquet", ".csv", ".tsv"])
def test_from_dataframe_path_validates_lazily(monkeypatch, tmp_path, suffix):
    schema = make_schema([("pl_file", int, {})])
    path = tmp_path / f"file{suffix}"
    frame = pl.DataFrame({"pl_file": [1, 2, 3]})
    if suffix == ".parquet":
        frame.write_parquet(path)
    else:
        frame.write_csv(path, separator="\t" if suffix == ".tsv" else ",")

    def unexpected_load(*args, **kwargs):
        pytest.fail("The file must be scanned lazily, not loaded")

    with monkeypatch.context() as context:
        context.setattr(pl.LazyFrame, "collect", unexpected_load)
        context.setattr(ln.Artifact, "load", unexpected_load)
        artifact = ln.Artifact.from_dataframe(
            str(path), key=f"polars/scan{suffix}", schema=schema
        )
    assert isinstance(artifact._curator.dataset, pl.LazyFrame)
    artifact.save()
    assert artifact.schema == schema
    assert artifact.path.read_bytes() == path.read_bytes()

    bad = tmp_path / f"bad{suffix}"
    bad_frame = pl.DataFrame({"pl_file": ["x"]})
    if suffix == ".parquet":
        bad_frame.write_parquet(bad)
    else:
        bad_frame.write_csv(bad, separator="\t" if suffix == ".tsv" else ",")
    with pytest.raises(ValidationError):
        ln.Artifact.from_dataframe(str(bad), key=f"polars/bad{suffix}", schema=schema)


def test_registry_checks_use_one_batched_query(as_frame):
    labels = [ln.ULabel(name=f"pl_batch_{i}").save() for i in range(2)]
    schema = make_schema(
        [
            ("pl_batch_a", ln.ULabel, {}),
            ("pl_batch_b", ln.ULabel, {}),
        ]
    )
    names = [label.name for label in labels]
    frame = as_frame(
        pl.DataFrame(
            {
                "pl_batch_a": names * 50,
                "pl_batch_b": names[::-1] * 50,
            }
        )
    )
    curator = ln.curators.DataFrameCurator(frame, schema)
    curator.validate()
    manager = curator._atomic_curator.cat
    values = manager._get_unique_values()
    assert sorted(values["pl_batch_a"]) == names
    assert len(values["pl_batch_a"]) == 2


@pytest.mark.parametrize("suffix", [".parquet", ".csv"])
def test_from_dataframe_path_stores_coerced_values(tmp_path, suffix):
    schema = make_schema([("pl_file_coerce", int, {"coerce": True})])
    path = tmp_path / f"coerce{suffix}"
    frame = pl.DataFrame({"pl_file_coerce": ["1", "2"]})
    # string dtype is kept in the source file, the CSV reader would infer ints
    frame.write_parquet(path) if suffix == ".parquet" else frame.write_csv(path)
    artifact = ln.Artifact.from_dataframe(
        str(path), key=f"polars/coerce{suffix}", schema=schema
    ).save()
    assert artifact.suffix == suffix
    assert (
        pl.scan_parquet(artifact.path).collect_schema()["pl_file_coerce"] == pl.Int64
        if suffix == ".parquet"
        else True
    )
    stored = (
        pl.read_parquet(artifact.path)
        if suffix == ".parquet"
        else pl.read_csv(artifact.path)
    )
    assert stored["pl_file_coerce"].to_list() == [1, 2]
    assert stored["pl_file_coerce"].dtype == pl.Int64


def test_flexible_schema_path_uses_pandas(tmp_path):
    ln.Feature(name="pl_flexible_file", dtype=int).save()
    schema = ln.Schema(itype=ln.Feature).save()
    path = tmp_path / "flexible.parquet"
    pl.DataFrame({"pl_flexible_file": [1], "extra": ["a"]}).write_parquet(path)
    artifact = ln.Artifact.from_dataframe(
        str(path), key="polars/flexible.parquet", schema=schema
    )
    assert not isinstance(artifact._curator.dataset, (pl.DataFrame, pl.LazyFrame))
    artifact.save()
    assert artifact.schema == schema
    assert artifact.path.read_bytes() == path.read_bytes()


def test_scan_dataframe_file_falls_back_on_failure(tmp_path):
    from lamindb.models.artifact import _scan_dataframe_file

    assert _scan_dataframe_file(UPath(tmp_path / "missing.parquet")) is None


def test_remote_paths_are_scannable(monkeypatch):
    from lamindb.models.artifact import _can_scan_lazily

    schema = make_schema([("pl_remote", int, {})])
    assert _can_scan_lazily("s3://bucket/data.parquet", schema)
    assert _can_scan_lazily("gs://bucket/data.csv", schema)
    assert _can_scan_lazily("s3://bucket/data.tsv", schema)
    assert not _can_scan_lazily("s3://bucket/data.h5ad", schema)
    assert not _can_scan_lazily("ftp://host/data.parquet", schema)

    coercing = make_schema([("pl_remote_coerce", int, {"coerce": True})])
    assert not _can_scan_lazily("s3://bucket/data.tsv", coercing)

    index = ln.Feature(name="pl_scan_index", dtype=str).save()
    indexed = ln.Schema(itype=ln.Feature, index=index).save()
    assert not _can_scan_lazily("s3://bucket/data.parquet", indexed)

    flexible = ln.Schema(itype=ln.Feature).save()
    assert not _can_scan_lazily("s3://bucket/data.parquet", flexible)

    monkeypatch.setattr(
        "lamindb.models.artifact.is_package_installed", lambda _name: False
    )
    assert not _can_scan_lazily("s3://bucket/data.parquet", schema)
