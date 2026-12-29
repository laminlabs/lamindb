import os
import re
from datetime import UTC, date, datetime

import bionty as bt
import lamindb as ln
import pandas as pd
import pytest
from django.core.exceptions import FieldError
from django.db import IntegrityError, ProgrammingError, connections, transaction
from django.db.models import JSONField, Value
from lamindb.errors import FieldValidationError
from lamindb.models.record import IMPORTS_UID, SCHEMA_IMPORTS_UID


def test_record_docstring_examples():
    # create a feature if you don't yet have one
    gc_content = ln.Feature(name="gc_content", dtype=float).save()

    # create a data record to track a sample
    sample1 = ln.Record(name="Sample 1", features={"gc_content": 0.5}).save()

    # describe the data record
    sample1.describe()

    # create an Experiments record page
    experiments = ln.Record(name="Experiments", is_type=True).save()
    experiment1 = ln.Record(name="Experiment 1", type=experiments).save()

    # create a feature to link experiments
    experiment = ln.Feature(name="experiment", dtype=experiments).save()

    # create a record frame by constraining a record page with a schema
    schema = ln.Schema(
        [experiment, gc_content.with_config(optional=True)], name="sample_schema"
    ).save()
    samplesheet = ln.Record(name="Samples", is_type=True, schema=schema).save()

    # experiment is required, so moving sample1 in with only gc_content fails
    with pytest.raises(ln.errors.ValidationError, match="missing required features"):
        sample1.type = samplesheet
    assert sample1.type is None

    # set the required feature, then move the data record into the record frame
    sample1.features.set_values(
        {
            gc_content: 0.5,
            experiment: "Experiment 1",  # automatically resolves by name, also accepts the experiment1 object
        }
    )
    sample1.type = samplesheet
    sample1.save()

    # Export all data records under a type to a dataframe
    df = experiments.to_dataframe()
    assert "Experiment 1" in df["__lamindb_record_name__"].values

    # Use Schema.index on a record frame schema to define row keys
    sample_id = ln.Feature(name="sample_id", dtype=str).save()
    score = ln.Feature(name="score", dtype=float).save()
    indexed_schema = ln.Schema(features=[score], index=sample_id).save()
    indexed_frame = ln.Record(
        name="Indexed samples", is_type=True, schema=indexed_schema
    ).save()
    indexed_record = ln.Record(
        type=indexed_frame, features={"sample_id": "S-001", "score": 1.5}
    ).save()
    assert indexed_record.name == "S-001"
    indexed_df = indexed_frame.to_dataframe()
    assert indexed_df.index.name == "sample_id"
    assert "sample_id" not in indexed_df.columns

    # Import data records from a dataframe
    records = ln.Record.from_dataframe(
        pd.DataFrame({"gc_content": [0.1, 0.2]}),
        type="my_df",
    ).save()
    assert len(records) == 2

    # replacing the feature values with an incomplete set also fails
    with pytest.raises(ln.errors.ValidationError):
        sample1.features.set_values({gc_content: 0.6})

    # Query data records by features
    assert ln.Record.filter(gc_content == 0.5).one() == sample1
    assert ln.Record.filter(gc_content > 0.5).one_or_none() is None
    assert ln.Record.filter(type=samplesheet).count() >= 1

    # Clean up
    my_df_type = ln.Record.filter(name="my_df", is_type=True).one()
    my_df_schema = my_df_type.schema
    ln.Record.filter(type=my_df_type).delete(permanent=True)
    my_df_type.delete(permanent=True)
    if my_df_schema is not None:
        my_df_schema.delete(permanent=True)
    sample1.delete(permanent=True)
    experiment1.delete(permanent=True)
    samplesheet.delete(permanent=True)
    schema.delete(permanent=True)
    experiments.delete(permanent=True)
    gc_content.delete(permanent=True)
    experiment.delete(permanent=True)
    indexed_record.delete(permanent=True)
    indexed_frame.delete(permanent=True)
    indexed_schema.delete(permanent=True)
    sample_id.delete(permanent=True)
    score.delete(permanent=True)


def test_record_initialization():
    with pytest.raises(
        FieldValidationError,
        match=re.escape(
            "Only name, type, is_type, features, extra_data, description, schema, reference, reference_type, branch, space are valid keyword arguments"
        ),
    ):
        ln.Record(x=1)

    with pytest.raises(ValueError) as error:
        ln.Record(1)
    assert error.exconly() == "ValueError: Only one non-keyword arg allowed"


def test_record_page_frame_data_properties():
    page = ln.Record(name="KindTestExperiments", is_type=True).save()
    score = ln.Feature(name="kind_test_score", dtype=float).save()
    schema = ln.Schema([score], name="kind_test_samplesheet_schema").save()
    frame = ln.Record(name="KindTestSamples", is_type=True, schema=schema).save()
    data = ln.Record(
        name="KindTestSample1",
        type=frame,
        features={score: 1.0},
        extra_data={"source": "manual"},
    ).save()

    assert page.is_page is True
    assert page.is_frame is False
    assert page.is_data is False
    assert page.is_type is True
    assert page.schema is None

    assert frame.is_page is False
    assert frame.is_frame is True
    assert frame.is_data is False
    assert frame.is_type is True
    assert frame.schema is not None

    assert data.is_page is False
    assert data.is_frame is False
    assert data.is_data is True
    assert data.is_type is False
    assert data.extra_data == {"source": "manual"}

    with pytest.warns(DeprecationWarning, match="Use is_frame instead of is_sheet"):
        assert frame.is_sheet is True
    with pytest.warns(DeprecationWarning, match="Use is_frame instead of is_sheet"):
        assert page.is_sheet is False
    with pytest.warns(DeprecationWarning, match="Use is_frame instead of is_sheet"):
        assert data.is_sheet is False

    data.delete(permanent=True)
    frame.delete(permanent=True)
    schema.delete(permanent=True)
    score.delete(permanent=True)
    page.delete(permanent=True)


@pytest.mark.parametrize(
    ("field_name", "dtype", "required"),
    [
        ("description", str, True),
        ("created_at", "datetime[UTC]", False),
        ("updated_at", "datetime[UTC]", False),
    ],
)
def test_record_type_assignment_requires_schema_features(field_name, dtype, required):
    experiment_type = ln.Record(name="TypeAssignExperiments", is_type=True).save()
    experiment = ln.Feature(name="type_assign_experiment", dtype=experiment_type).save()
    gc_content = ln.Feature(name="type_assign_gc_content", dtype=float).save()
    optional_note = ln.Feature(name="type_assign_note", dtype=str).save()
    schema = ln.Schema(
        [experiment, gc_content.with_config(optional=True)],
        name="type_assign_schema",
    ).save()
    samplesheet = ln.Record(
        name="TypeAssignSamples", is_type=True, schema=schema
    ).save()
    experiment1 = ln.Record(name="TypeAssignExperiment1", type=experiment_type).save()
    sample = ln.Record(name="TypeAssignSample1", features={gc_content: 0.5}).save()

    with pytest.raises(ln.errors.ValidationError, match="type_assign_experiment"):
        sample.type = samplesheet
    assert sample.type is None

    sample.features.set_values({gc_content: 0.5, experiment: experiment1})
    sample.type = samplesheet
    sample.save()
    assert sample.type == samplesheet

    with pytest.raises(ln.errors.ValidationError, match="missing required features"):
        ln.Record(name="TypeAssignSample2", type=samplesheet)

    complete = ln.Record(
        name="TypeAssignSample3",
        type=samplesheet,
        features={experiment: experiment1, gc_content: 0.2},
    ).save()
    assert complete.type == samplesheet

    optional_schema = ln.Schema(
        [optional_note.with_config(optional=True)],
        name="type_assign_optional_schema",
    ).save()
    optional_sheet = ln.Record(
        name="TypeAssignOptional", is_type=True, schema=optional_schema
    ).save()
    blank = ln.Record(name="TypeAssignBlank", type=optional_sheet).save()
    assert blank.type == optional_sheet
    assert blank.features.get_values() == {}
    blank.features.set_values({optional_note: None})
    assert blank.features.get_values() == {}
    with pytest.raises(ln.errors.ValidationError):
        blank.features.set_values({optional_note: 42})
    assert blank.features.get_values() == {}

    # Required keys must be present, but nullable values can round-trip without
    # storing a separate annotation for None.
    null_sample = ln.Record(
        name="TypeAssignNull",
        type=samplesheet,
        features={experiment: None},
    ).save()
    null_values = ln.Record.get(null_sample.uid).features.get_values()
    assert null_values == {experiment.name: None}
    assert null_sample.features.get_values(external_only=True) == null_values
    assert complete.features.get_values()[gc_content.name] == 0.2
    null_copy = ln.Record(
        name="TypeAssignNullCopy", type=samplesheet, features=null_values
    ).save()
    assert ln.Record.get(null_copy.uid).features.get_values() == null_values

    page = ln.Record(name="TypeAssignPage", is_type=True).save()
    untyped = ln.Record(name="TypeAssignPageRow", type=page).save()
    assert untyped.type == page

    # A feature stored on a record field is visible before save.
    # description is required. created_at and updated_at are database defaults:
    # unset until insert, then timezone-aware.
    feature_name = f"type_assign_{field_name}"
    stored_field = ln.Feature(
        name=feature_name, dtype=dtype, values_through=field_name
    ).save()
    schema_kwargs = {"name": "type_assign_note_schema"}
    if not required:
        schema_kwargs["minimal_set"] = False
    note_schema = ln.Schema([stored_field], **schema_kwargs).save()
    note_sheet = ln.Record(
        name="TypeAssignNotes", is_type=True, schema=note_schema
    ).save()
    if required:
        with pytest.raises(ln.errors.ValidationError, match=feature_name):
            ln.Record(name="TypeAssignNoNote", type=note_sheet)
    noted_kwargs = {"description": "has a note"} if required else {}
    noted = ln.Record(name="TypeAssignNoted", type=note_sheet, **noted_kwargs).save()
    assert noted.type == note_sheet
    if required:
        assert noted.description == "has a note"
        assert noted.features.get_values()[feature_name] == "has a note"
    else:
        noted.refresh_from_db()
        timestamp = getattr(noted, field_name)
        assert isinstance(timestamp, datetime)
        assert timestamp.tzinfo is not None
    saved_kwargs = {"description": "saved note"} if required else {}
    saved_note = ln.Record(name="TypeAssignSavedNote", **saved_kwargs).save()
    if not required:
        saved_note.refresh_from_db()
    saved_note.type = note_sheet
    assert saved_note.type == note_sheet

    # The same feature name under two types is two features. Saving that schema
    # is allowed. Using it as a record frame is not: validation stops before
    # reading any values.
    scope_a = ln.Feature(name="TypeAssignScopeA", is_type=True).save()
    scope_b = ln.Feature(name="TypeAssignScopeB", is_type=True).save()
    conc_a = ln.Feature(name="type_assign_conc", dtype=float, type=scope_a).save()
    conc_b = ln.Feature(name="type_assign_conc", dtype=int, type=scope_b).save()
    clash_schema = ln.Schema([conc_a, conc_b], name="type_assign_clash_schema").save()
    clash_sheet = ln.Record(
        name="TypeAssignClash", is_type=True, schema=clash_schema
    ).save()
    with pytest.raises(
        ln.errors.ValidationError, match="type_assign_conc"
    ) as pending_clash:
        ln.Record(
            name="TypeAssignClashPending",
            type=clash_sheet,
            features={conc_a: 1.5},
        )
    assert "share a name" in str(pending_clash.value)
    saved = ln.Record(name="TypeAssignClashSaved", features={conc_a: 1.5}).save()
    with pytest.raises(ln.errors.ValidationError, match="share a name"):
        saved.type = clash_sheet

    complete.delete(permanent=True)
    null_copy.delete(permanent=True)
    null_sample.delete(permanent=True)
    blank.delete(permanent=True)
    sample.delete(permanent=True)
    untyped.delete(permanent=True)
    noted.delete(permanent=True)
    saved_note.delete(permanent=True)
    note_sheet.delete(permanent=True)
    note_schema.delete(permanent=True)
    stored_field.delete(permanent=True)
    optional_sheet.delete(permanent=True)
    optional_schema.delete(permanent=True)
    samplesheet.delete(permanent=True)
    schema.delete(permanent=True)
    page.delete(permanent=True)
    experiment1.delete(permanent=True)
    experiment_type.delete(permanent=True)
    optional_note.delete(permanent=True)
    gc_content.delete(permanent=True)
    experiment.delete(permanent=True)
    saved.delete(permanent=True)
    clash_sheet.delete(permanent=True)
    clash_schema.delete(permanent=True)
    conc_a.delete(permanent=True)
    conc_b.delete(permanent=True)
    scope_a.delete(permanent=True)
    scope_b.delete(permanent=True)


def test_record_annotation_schema_validation_boundaries():
    feature = ln.Feature(
        name="record_optional_schema_ph", dtype=float, nullable=True
    ).save()
    schema = ln.Schema([feature.with_config(optional=True)]).save()
    frame = ln.Record(name="OptionalSchemaFrame", schema=schema).save()
    pending = ln.Record(name="existing_optional_schema_row", features={feature: 7.0})
    try:
        feature.nullable = False
        feature.save()
        # Reading a type or constructing its rows does not recheck its definition.
        assert ln.Record.get(frame.uid).schema == schema
        assert (
            ln.Record(
                name="new_optional_schema_row", type=frame, features={feature: 7.0}
            ).type
            == frame
        )
        with pytest.raises(ln.errors.ValidationError):
            ln.Record(type=frame, features={feature: "not-a-float"})
        # Creating a new type still checks its annotation schema definition.
        with pytest.raises(
            ln.errors.InvalidArgument, match="record_optional_schema_ph"
        ):
            ln.Record(name="invalid_optional_schema_type", is_type=True, schema=schema)
        batch = ln.Record.from_dataframe(
            pd.DataFrame({feature.name: [7.0]}), type=frame
        )
        with pytest.raises(
            ln.errors.InvalidArgument, match="record_optional_schema_ph"
        ):
            batch.save()
        assert not ln.Record.filter(type=frame).exists()
        # Assigning a type to a record also checks values without its definition.
        pending.type = frame
        assert pending.type == frame
        feature.default_value = 0.0
        feature.save()
        assert ln.Record(name="default_optional_schema_row", schema=schema).is_type
    finally:
        frame.delete(permanent=True)
        schema.delete(permanent=True)
        feature.delete(permanent=True)


@pytest.mark.parametrize("is_type", [False, True])
def test_record_type_checks_annotation_schema_once(is_type, monkeypatch):
    from unittest.mock import Mock

    from lamindb.curators import core as curator_module

    feature = ln.Feature(name="type_schema_check", dtype=float).save()
    schema = ln.Schema([feature]).save()
    check = Mock(wraps=curator_module.validate_external_schema)
    monkeypatch.setattr(curator_module, "validate_external_schema", check)
    try:
        # Passing schema also implies is_type=True when the flag is omitted.
        frame = ln.Record(name="CheckedSchemaType", is_type=is_type, schema=schema)
        assert frame.is_type
        check.assert_called_once_with(schema)
        frame.save()
        check.assert_called_once_with(schema)

        check.reset_mock()
        record = ln.Record(type=frame, features={feature: 1.0})
        assert record.type == frame
        with pytest.raises(ln.errors.ValidationError):
            ln.Record(type=frame, features={feature: "not-a-float"})
        with pytest.raises(ln.errors.ValidationError, match="missing required"):
            ln.Record(type=frame)
        check.assert_not_called()
    finally:
        frame.delete(permanent=True)
        schema.delete(permanent=True)
        feature.delete(permanent=True)


@pytest.mark.parametrize("valid", [False, True])
def test_record_batch_checks_schema_once_and_values_in_bulk(valid, monkeypatch):
    from unittest.mock import Mock

    from django.db import transaction
    from lamindb.curators import core as curator_module
    from lamindb.curators.core import DataFrameCurator

    feature = ln.Feature(name="batch_schema_check", dtype=float, nullable=False).save()
    schema = ln.Schema([feature]).save()
    frame = ln.Record(name="BatchCheckedSchemaType", is_type=True, schema=schema).save()
    check = Mock(wraps=curator_module.validate_external_schema)
    monkeypatch.setattr(curator_module, "validate_external_schema", check)
    validated_sizes = []
    original_validate = DataFrameCurator.validate

    def validate(curator):
        validated_sizes.append(len(curator.dataset))
        return original_validate(curator)

    monkeypatch.setattr(DataFrameCurator, "validate", validate)
    try:
        values = [1.0, 2.0, 3.0] if valid else [1.0, None, 3.0]
        batch = ln.Record.from_dataframe(
            pd.DataFrame({feature.name: values}), type=frame
        )
        check.assert_not_called()
        if valid:
            saved = batch.save()
            assert len(saved) == 3
            assert [
                record.features.get_values()[feature.name] for record in saved
            ] == values
        else:
            with pytest.raises(ln.errors.ValidationError), transaction.atomic():
                batch.save()
            assert not frame.records.exists()
        check.assert_called_once()
        assert check.call_args.args == (schema,)
        assert [member.uid for member in check.call_args.kwargs["members"]] == [
            feature.uid
        ]
        assert validated_sizes == [3]
    finally:
        frame.records.all().delete(permanent=True)
        frame.delete(permanent=True)
        schema.delete(permanent=True)
        feature.delete(permanent=True)


def test_loading_record_does_not_revalidate_stored_type():
    experiment_type = ln.Record(name="LoadTypeExperiments", is_type=True).save()
    # Missing nullable values are valid and are returned as None by get_values().
    # Use a non-nullable feature so removing its value makes this record invalid.
    experiment = ln.Feature(
        name="load_type_experiment", dtype=experiment_type, nullable=False
    ).save()
    schema = ln.Schema([experiment], name="load_type_schema").save()
    samplesheet = ln.Record(name="LoadTypeSamples", is_type=True, schema=schema).save()
    other_sheet = ln.Record(name="LoadTypeOther", is_type=True, schema=schema).save()
    experiment1 = ln.Record(name="LoadTypeExperiment1", type=experiment_type).save()
    sample = ln.Record(
        name="LoadTypeSample",
        type=samplesheet,
        features={experiment: experiment1},
    ).save()
    sample.features.remove_values(experiment)

    loaded = list(samplesheet.records.all())
    assert [record.name for record in loaded] == ["LoadTypeSample"]
    assert loaded[0].type == samplesheet
    loaded[0].type = samplesheet

    with pytest.raises(ln.errors.ValidationError, match="load_type_experiment"):
        loaded[0].type = other_sheet
    assert loaded[0].type == samplesheet

    sample.delete(permanent=True)
    other_sheet.delete(permanent=True)
    samplesheet.delete(permanent=True)
    schema.delete(permanent=True)
    experiment1.delete(permanent=True)
    experiment_type.delete(permanent=True)
    experiment.delete(permanent=True)


def test_record_lazy_features_on_save():
    score_feature = ln.Feature(name="lazy_score", dtype=float).save()
    record = ln.Record(name="lazy-record", features={"lazy_score": 0.7}).save()

    assert not hasattr(record, "_features")
    assert ln.Record.filter(lazy_score=0.7).one().id == record.id

    record.delete(permanent=True)
    score_feature.delete(permanent=True)


def test_project_initialization_accepts_description():
    project = ln.Project(name="project-with-description", description="hello")
    assert project.description == "hello"


def test_record_from_dataframe_empty_batch():
    feature = ln.Feature(name="empty_batch_required_feature", dtype=str).save()
    schema = ln.Schema([feature]).save()
    frame = ln.Record(name="EmptyBatchFrame", schema=schema).save()
    try:
        # No rows means no annotations to validate, even without required columns.
        batch = ln.Record.from_dataframe(pd.DataFrame(), type=frame)
        assert len(batch) == 0
        assert list(batch.save()) == []
        assert not frame.records.exists()
    finally:
        frame.delete(permanent=True)
        schema.delete(permanent=True)
        feature.delete(permanent=True)


@pytest.mark.parametrize("itype", [ln.Feature, ln.Feature.uid])
def test_record_from_dataframe_partial_null_bool_int(itype):
    """Partial-null bool/int features survive the from_dataframe save round-trip.

    The user supplies correctly-typed nullable columns (boolean / Int64). On
    .save(), _build_records chops the frame into per-row dicts (dropping null
    cells) and bulk_set_features_in_records rebuilds it. Building each column with
    its declared dtype (via convert_to_pandas_dtype) instead of letting
    pd.DataFrame re-infer keeps bool/int from degrading to object/float64, so
    validation passes and the values round-trip.
    """
    flag = ln.Feature(name="from-df-flag", dtype=bool).save()
    count = ln.Feature(name="from-df-count", dtype=int).save()
    label = ln.Feature(name="from-df-label", dtype=str).save()
    empty = ln.Feature(name="from-df-empty", dtype=str).save()
    schema = ln.Schema(
        [flag, count, label, empty],
        name="from-df-bool-int-schema",
        minimal_set=False,
        itype=itype,
    ).save()
    sheet = ln.Record(name="from-df-bool-int-sheet", is_type=True, schema=schema).save()

    def key(feature):
        return feature.uid if itype is ln.Feature.uid else feature.name

    names = ["from-df-a", "from-df-b", "from-df-c"]

    df = pd.DataFrame(
        {
            "__lamindb_record_name__": names,
            key(flag): pd.array([True, None, False], dtype="boolean"),
            key(count): pd.array([1, None, 3], dtype="Int64"),
            key(label): ["a", "b", "c"],
            key(empty): pd.array([None, None, None], dtype="object"),
        }
    )

    # the supplied dtypes are genuinely correct/nullable
    assert df[key(flag)].dtype.name == "boolean"
    assert df[key(count)].dtype.name == "Int64"
    assert df[key(empty)].isna().all()

    records = ln.Record.from_dataframe(df, type=sheet)
    assert len(records) == 3
    records.save()

    # non-null values round-trip
    assert ln.Record.get(name=names[0]).features.get_values()[key(flag)] is True
    assert ln.Record.get(name=names[0]).features.get_values()[key(count)] == 1
    # the None row drops the fragile keys entirely
    assert key(flag) not in ln.Record.get(name=names[1]).features.get_values()
    assert key(count) not in ln.Record.get(name=names[1]).features.get_values()
    assert ln.Record.get(name=names[2]).features.get_values()[key(flag)] is False
    assert ln.Record.get(name=names[2]).features.get_values()[key(count)] == 3

    # dtypes survive the export round-trip: the columns come back as the nullable
    # extension dtypes, not degraded object / float64
    exported = sheet.to_dataframe()
    assert exported[key(flag)].dtype.name == "boolean"
    assert exported[key(count)].dtype.name == "Int64"

    # entirely-null column: present in export but nothing stored in RecordJson
    from lamindb.models.record import RecordJson

    assert key(empty) in exported.columns
    assert exported[key(empty)].isna().all()
    assert RecordJson.objects.filter(feature=empty).count() == 0

    ln.Record.filter(name__in=names).delete(permanent=True)
    ln.Record.filter(name="from-df-bool-int-sheet").delete(permanent=True)
    schema.delete(permanent=True)
    flag.delete(permanent=True)
    count.delete(permanent=True)
    label.delete(permanent=True)
    empty.delete(permanent=True)


@pytest.mark.parametrize("minimal_set", [False, True])
def test_record_from_dataframe_partial_null_float_and_other_dtypes(minimal_set):
    """Partial-null scalar features survive the from_dataframe save round-trip.

    Plain `None` in a float column is stored as `NaN` on `float64`.
    Rebuilding that column with `pd.NA` raises `TypeError` because numpy
    floats cannot cast `NAType`. `num` uses the same numpy float dtype.
    `str` / `int` / `bool` use nullable extension dtypes, and
    `datetime` / `date` / `dict` accept `pd.NA`.

    Required nullable features must retain supplied nulls during validation.
    """
    label = ln.Feature(name="from-df-na-label", dtype=str).save()
    score = ln.Feature(name="from-df-na-score", dtype=float).save()
    amount = ln.Feature(name="from-df-na-amount", dtype="num").save()
    count = ln.Feature(name="from-df-na-count", dtype=int).save()
    flag = ln.Feature(name="from-df-na-flag", dtype=bool).save()
    when = ln.Feature(name="from-df-na-when", dtype=datetime).save()
    day = ln.Feature(name="from-df-na-day", dtype=date).save()
    payload = ln.Feature(name="from-df-na-payload", dtype=dict).save()
    empty_float = ln.Feature(name="from-df-na-empty-float", dtype=float).save()
    schema = ln.Schema(
        [label, score, amount, count, flag, when, day, payload, empty_float],
        name="from-df-na-schema",
        minimal_set=minimal_set,
    ).save()
    sheet = ln.Record(name="from-df-na-sheet", is_type=True, schema=schema).save()

    # None, not an explicit nullable dtype: this is the reported float64 failure.
    df = pd.DataFrame(
        {
            "__lamindb_record_name__": ["from-df-na-a", "from-df-na-b", "from-df-na-c"],
            "from-df-na-label": ["a", None, "c"],
            "from-df-na-score": [1.1, None, None],
            "from-df-na-amount": [1, None, 2.5],
            "from-df-na-count": [1, None, 3],
            "from-df-na-flag": [True, None, False],
            "from-df-na-when": [datetime(2024, 1, 1), None, datetime(2024, 1, 3)],
            "from-df-na-day": [date(2024, 1, 1), None, date(2024, 1, 3)],
            "from-df-na-payload": [{"k": 1}, None, {"k": 3}],
            "from-df-na-empty-float": [None, None, None],
        }
    )
    assert df["from-df-na-score"].dtype.name == "float64"

    records = ln.Record.from_dataframe(df, type=sheet)
    assert len(records) == 3
    records.save()

    values_a = ln.Record.get(name="from-df-na-a").features.get_values()
    values_b = ln.Record.get(name="from-df-na-b").features.get_values()
    values_c = ln.Record.get(name="from-df-na-c").features.get_values()

    assert values_a["from-df-na-label"] == "a"
    assert values_b.get("from-df-na-label") is None
    assert values_c["from-df-na-label"] == "c"
    assert values_a["from-df-na-score"] == 1.1
    assert values_b.get("from-df-na-score") is None
    assert values_c.get("from-df-na-score") is None
    assert values_a["from-df-na-amount"] == 1
    assert values_b.get("from-df-na-amount") is None
    assert values_c["from-df-na-amount"] == 2.5
    assert values_a["from-df-na-count"] == 1
    assert values_b.get("from-df-na-count") is None
    assert values_c["from-df-na-count"] == 3
    assert values_a["from-df-na-flag"] is True
    assert values_b.get("from-df-na-flag") is None
    assert values_c["from-df-na-flag"] is False
    assert values_a["from-df-na-when"] == datetime(2024, 1, 1)
    assert values_b.get("from-df-na-when") is None
    assert values_c["from-df-na-when"] == datetime(2024, 1, 3)
    assert values_a["from-df-na-day"] == date(2024, 1, 1)
    assert values_b.get("from-df-na-day") is None
    assert values_c["from-df-na-day"] == date(2024, 1, 3)
    assert values_a["from-df-na-payload"] == {"k": 1}
    assert values_b.get("from-df-na-payload", {}) == {}
    assert values_c["from-df-na-payload"] == {"k": 3}
    if minimal_set:
        # Required nulls are reconstructed by get_values(), including empty dicts.
        assert values_b == {
            feature.name: {} if feature == payload else None
            for feature in (
                label,
                score,
                amount,
                count,
                flag,
                when,
                day,
                payload,
                empty_float,
            )
        }
        assert "from-df-na-score" in values_c
    else:
        assert values_b == {}
        assert "from-df-na-score" not in values_c
    for values in (values_a, values_b, values_c):
        assert values.get("from-df-na-empty-float") is None
        assert ("from-df-na-empty-float" in values) == minimal_set

    exported = sheet.to_dataframe()
    assert exported["from-df-na-score"].dtype.name == "float64"
    assert exported["from-df-na-amount"].dtype.name == "float64"
    assert exported["from-df-na-count"].dtype.name == "Int64"
    assert exported["from-df-na-flag"].dtype.name == "boolean"
    assert exported["from-df-na-empty-float"].isna().all()
    assert exported["from-df-na-empty-float"].dtype.name == "float64"

    from lamindb.models.record import RecordJson

    assert RecordJson.objects.filter(feature=empty_float).count() == 0

    if minimal_set:
        with pytest.raises(
            ln.errors.ValidationError,
            match="missing required features 'from-df-na-label'",
        ):
            ln.Record.from_dataframe(df.drop(columns=label.name), type=sheet).save()

    # Keeping null keys must not allow nulls for non-nullable features.
    from django.db import transaction

    score.nullable = False
    score.save()
    with (
        pytest.raises(ln.errors.ValidationError, match="non-nullable"),
        transaction.atomic(),
    ):
        ln.Record.from_dataframe(df, type=sheet).save()

    ln.Record.filter(name__in=["from-df-na-a", "from-df-na-b", "from-df-na-c"]).delete(
        permanent=True
    )
    ln.Record.filter(name="from-df-na-sheet").delete(permanent=True)
    schema.delete(permanent=True)
    for feature in (
        label,
        score,
        amount,
        count,
        flag,
        when,
        day,
        payload,
        empty_float,
    ):
        feature.delete(permanent=True)


def test_record_from_dataframe_bulk_save_paths():
    import numpy as np

    score = ln.Feature(name="from-df-score", dtype=float).save()
    kind_type = ln.Record(name="from-df-kind-type", is_type=True).save()
    beta = ln.Record(name="from-df-beta", type=kind_type).save()
    alpha = ln.Record(name="from-df-alpha", type=kind_type).save()
    kind = ln.Feature(name="from-df-kind", dtype=kind_type).save()
    kinds = ln.Feature(name="from-df-kinds", dtype=list[kind_type]).save()
    schema = ln.Schema([score, kind, kinds], name="from-df-schema").save()
    sheet = ln.Record(name="from-df-sheet", is_type=True, schema=schema).save()
    df = pd.DataFrame(
        {
            "__lamindb_record_name__": ["from-df-a", "from-df-b"],
            "from-df-score": [1.0, 2.0],
            "from-df-kind": ["from-df-beta", "from-df-alpha"],
            # Reverse of creation order, with a numpy scalar, so list links
            # follow the supplied values rather than registry order.
            "from-df-kinds": [
                ["from-df-beta", "from-df-alpha"],
                [np.str_("from-df-alpha"), np.str_("from-df-beta")],
            ],
        }
    )

    records = ln.Record.from_dataframe(df, type=sheet)
    assert len(records) == 2
    records.save()
    assert ln.Record.get(name="from-df-a").features.get_values() == {
        "from-df-score": 1.0,
        "from-df-kind": "from-df-beta",
        "from-df-kinds": ["from-df-beta", "from-df-alpha"],
    }
    assert ln.Record.get(name="from-df-b").features.get_values() == {
        "from-df-score": 2.0,
        "from-df-kind": "from-df-alpha",
        "from-df-kinds": ["from-df-alpha", "from-df-beta"],
    }

    df2 = pd.DataFrame(
        {
            "__lamindb_record_name__": ["from-df-c"],
            "from-df-score": [3.0],
            "from-df-kind": ["from-df-alpha"],
            "from-df-kinds": [["from-df-beta"]],
        }
    )
    records_2 = ln.Record.from_dataframe(df2, type=sheet)
    records_2.save()
    assert ln.Record.get(name="from-df-c").features.get_values()["from-df-score"] == 3.0

    ln.Record.filter(name__in=["from-df-a", "from-df-b", "from-df-c"]).delete(
        permanent=True
    )
    ln.Record.filter(name="from-df-sheet").delete(permanent=True)
    schema.delete(permanent=True)
    kinds.delete(permanent=True)
    kind.delete(permanent=True)
    alpha.delete(permanent=True)
    beta.delete(permanent=True)
    kind_type.delete(permanent=True)
    score.delete(permanent=True)


def test_record_schema_index_stored_on_name():
    """Schema.index is stored on Record.name and surfaced on df.index / get_values."""
    from lamindb.models.record import (
        _export_row_records,
        apply_schema_index_to_export_dataframe,
        coerce_index_value_to_record_name,
        pop_index_from_feature_dictionary,
    )

    sample_id = ln.Feature(name="sample_id", dtype=str).save()
    score = ln.Feature(name="score", dtype=float).save()
    schema = ln.Schema(
        features=[score],
        index=sample_id,
        name="index-on-name-schema",
    ).save()
    # Story 1: constructor with index adds it to schema members
    assert schema.index == sample_id
    assert sample_id in schema.features.all()
    assert score in schema.features.all()
    sheet = ln.Record(name="index-sheet", is_type=True, schema=schema).save()

    # index helper functions
    with pytest.raises(TypeError, match="must be a string"):
        coerce_index_value_to_record_name({"bad": "dict"}, sample_id)
    with pytest.raises(TypeError, match="must be a string"):
        coerce_index_value_to_record_name(7, sample_id)
    assert coerce_index_value_to_record_name(None, sample_id) is None
    assert coerce_index_value_to_record_name(pd.NA, sample_id) is None

    name, features = pop_index_from_feature_dictionary(
        {"sample_id": "S-001", "score": 1.5},
        schema,
    )
    assert name == "S-001"
    assert features == {"score": 1.5}

    # create: index value -> Record.name, not RecordJson
    record = ln.Record(type=sheet, features={"sample_id": "S-001", "score": 1.5}).save()
    assert record.name == "S-001"
    assert ln.models.RecordJson.filter(record=record, feature=sample_id).count() == 0
    assert record.features.get_values() == {"sample_id": "S-001", "score": 1.5}
    assert record.features["score"] == 1.5

    # export: index on df.index, omitted from columns
    df = sheet.to_dataframe()
    assert df.index.name == "sample_id"
    assert "sample_id" not in df.columns
    assert "__lamindb_record_name__" not in df.columns
    assert df.index.tolist() == ["S-001"]
    assert not any(col.startswith("__lamindb_record_") for col in df.columns)

    partial_df = sheet.to_dataframe(features=["score"])
    assert partial_df.index.name == "sample_id"
    assert partial_df.index.tolist() == ["S-001"]
    assert partial_df["score"].tolist() == [1.5]
    assert not any(col.startswith("__lamindb_record_") for col in partial_df.columns)

    # import: index on df.index
    batch = ln.Record.from_dataframe(
        pd.DataFrame({"score": [2.5]}, index=pd.Index(["S-002"], name="sample_id")),
        type=sheet,
    )
    batch.save()
    record2 = ln.Record.get(name="S-002")
    assert record2.features["score"] == 2.5

    # import: index as a regular column
    batch_col = ln.Record.from_dataframe(
        pd.DataFrame({"sample_id": ["S-003"], "score": [3.5]}),
        type=sheet,
    )
    batch_col.save()
    record3 = ln.Record.get(name="S-003")
    assert record3.features["score"] == 3.5

    # import: multi-row batch (bulk validation path)
    batch_bulk = ln.Record.from_dataframe(
        pd.DataFrame(
            {"score": [4.0, 5.0]},
            index=pd.Index(["S-004", "S-005"], name="sample_id"),
        ),
        type=sheet,
    )
    batch_bulk.save()
    assert ln.Record.get(name="S-004").features["score"] == 4.0
    assert ln.Record.get(name="S-005").features["score"] == 5.0

    # rename: Record.name update reflected in get_values index feature
    record2.name = "S-002-renamed"
    ln.models.record.persist_record_name(record2)
    record2.refresh_from_db()
    assert record2.features.get_values() == {
        "sample_id": "S-002-renamed",
        "score": 2.5,
    }

    # export helper: fall back to __lamindb_record_name__ column
    raw_df = pd.DataFrame(
        {"score": [1.5], "__lamindb_record_name__": ["S-001"]},
        index=[record.id],
    )
    exported = apply_schema_index_to_export_dataframe(
        raw_df,
        sample_id,
        encoded_id="__lamindb_record_id__",
        encoded_name="__lamindb_record_name__",
    )
    assert exported.index.tolist() == ["S-001"]
    assert exported.loc["S-001", "score"] == 1.5

    encoded_id = "__lamindb_record_id__"
    encoded_name = "__lamindb_record_name__"
    export_records = [record]
    assert _export_row_records(
        pd.DataFrame({encoded_id: [record.id]}),
        export_records,
        encoded_id=encoded_id,
        encoded_name=encoded_name,
    ) == [record]
    assert _export_row_records(
        pd.DataFrame({"id": [record.id]}),
        export_records,
        encoded_id=encoded_id,
        encoded_name=encoded_name,
    ) == [record]
    assert _export_row_records(
        pd.DataFrame({"name": [record.name]}),
        export_records,
        encoded_id=encoded_id,
        encoded_name=encoded_name,
    ) == [record]
    assert _export_row_records(
        pd.DataFrame({encoded_name: [record.name]}),
        export_records,
        encoded_id=encoded_id,
        encoded_name=encoded_name,
    ) == [record]
    assert _export_row_records(
        pd.DataFrame({"score": [1.5]}, index=pd.Index([record.name], name="name")),
        export_records,
        encoded_id=encoded_id,
        encoded_name=encoded_name,
    ) == [record]

    # artifact export/load round-trip with index in CSV
    artifact = sheet.to_artifact()
    assert artifact.path.read_text().startswith("sample_id,score\n")
    loaded = artifact.load()
    assert loaded.index.name == "sample_id"
    assert set(loaded.index) == {"S-001", "S-002-renamed", "S-003", "S-004", "S-005"}
    artifact.delete(permanent=True)

    # non-str index features are rejected for record frames
    row_id = ln.Feature(name="row_id", dtype=int).save()
    int_schema = ln.Schema(
        features=[score],
        index=row_id,
        name="int-index-schema",
    ).save()
    with pytest.raises(ValueError, match="must have dtype str"):
        ln.Record(name="int-index-sheet", is_type=True, schema=int_schema).save()
    int_schema.delete(permanent=True)
    row_id.delete(permanent=True)

    # Story 1b: symmetric setter only marks index; add member separately
    setter_index = ln.Feature(name="setter_index", dtype=str).save()
    setter_schema = ln.Schema(features=[score], name="setter-index-schema").save()
    unsaved_score = ln.Feature(name="unsaved_score_for_index", dtype=float).save()
    unsaved_schema = ln.Schema(features=[unsaved_score], name="unsaved-index-schema")
    assert unsaved_schema._state.adding
    with pytest.raises(
        AssertionError,
        match="Cannot set index on unsaved schema, pass index to constructor instead",
    ):
        unsaved_schema.index = setter_index
    setter_schema.features.add(setter_index)
    setter_schema.index = setter_index
    setter_schema.save()
    setter_sheet = ln.Record(
        name="setter-index-sheet", is_type=True, schema=setter_schema
    ).save()
    assert setter_schema.index == setter_index
    assert setter_index in setter_schema.features.all()
    setter_record = ln.Record(
        type=setter_sheet,
        features={"setter_index": "S-setter", "score": 2.0},
    ).save()
    assert setter_record.name == "S-setter"
    assert (
        ln.models.RecordJson.filter(record=setter_record, feature=setter_index).count()
        == 0
    )

    ln.Record.filter(type=setter_sheet).delete(permanent=True)
    setter_sheet.delete(permanent=True)
    setter_schema.delete(permanent=True)
    setter_index.delete(permanent=True)
    unsaved_score.delete(permanent=True)

    # migration on save: set index when feature is already a schema member
    migration_sample_id = ln.Feature(name="migration_sample_id", dtype=str).save()
    migration_score = ln.Feature(name="migration_score", dtype=float).save()
    migration_schema = ln.Schema(
        features=[migration_sample_id, migration_score],
        name="migration-schema",
    ).save()
    migration_sheet = ln.Record(
        name="migration-sheet", is_type=True, schema=migration_schema
    ).save()
    migration_record = ln.Record(
        type=migration_sheet,
        features={"migration_sample_id": "S-migrate", "migration_score": 3.0},
    ).save()
    assert migration_record.name is None
    assert (
        ln.models.RecordJson.filter(
            record=migration_record, feature=migration_sample_id
        ).count()
        == 1
    )

    migration_schema.index = migration_sample_id
    migration_record.refresh_from_db()
    assert migration_record.name is None

    migration_schema.save()
    migration_record.refresh_from_db()
    assert migration_record.name == "S-migrate"
    assert (
        ln.models.RecordJson.filter(
            record=migration_record, feature=migration_sample_id
        ).count()
        == 0
    )
    migration_df = migration_sheet.to_dataframe()
    assert migration_df.index.tolist() == ["S-migrate"]

    migration_schema.index = None
    migration_schema.save()
    migration_record.refresh_from_db()
    assert migration_record.name is None
    assert (
        ln.models.RecordJson.get(
            record=migration_record, feature=migration_sample_id
        ).value
        == "S-migrate"
    )
    assert migration_sample_id in migration_schema.features.all()

    ln.Record.filter(type=migration_sheet).delete(permanent=True)
    migration_sheet.delete(permanent=True)
    migration_schema.delete(permanent=True)
    migration_sample_id.delete(permanent=True)
    migration_score.delete(permanent=True)

    ln.Record.filter(type=sheet).delete(permanent=True)
    sheet.delete(permanent=True)
    schema.delete(permanent=True)
    sample_id.delete(permanent=True)
    score.delete(permanent=True)

    # An index marker that is not a schema member is still required, even when
    # minimal_set is false and the other columns are not.
    bare_key = ln.Feature(name="bare_row_key", dtype=str, regex=r"row-\d+").save()
    bare_score = ln.Feature(name="bare_score", dtype=float).save()
    bare_schema = ln.Schema(
        features=[bare_score],
        minimal_set=False,
        name="bare-index-schema",
    ).save()
    bare_schema.index = bare_key
    bare_schema.save()
    assert bare_key not in bare_schema.members.all()
    bare_sheet = ln.Record(
        name="bare-index-sheet", is_type=True, schema=bare_schema
    ).save()
    with pytest.raises(ln.errors.ValidationError, match="bare_row_key"):
        ln.Record(type=bare_sheet, features={"bare_score": 1.0})
    bare_record = ln.Record(
        type=bare_sheet,
        features={"bare_row_key": "row-1", "bare_score": 1.0},
    ).save()
    assert bare_record.name == "row-1"

    # Index-only frames must validate even though they have no feature columns.
    for value in ("invalid", None):
        with pytest.raises(
            ln.errors.ValidationError,
            match="regex" if value is not None else "bare_row_key",
        ):
            ln.Record.from_dataframe(
                pd.DataFrame(index=pd.Index([value], name=bare_key.name)),
                type=bare_sheet,
            ).save()
    assert bare_sheet.records.count() == 1
    saved = ln.Record.from_dataframe(
        pd.DataFrame(index=pd.Index(["row-2", "row-3"], name=bare_key.name)),
        type=bare_sheet,
    ).save()
    assert [record.name for record in saved] == ["row-2", "row-3"]

    ln.Record.filter(type=bare_sheet).delete(permanent=True)
    bare_sheet.delete(permanent=True)
    bare_schema.delete(permanent=True)
    bare_key.delete(permanent=True)
    bare_score.delete(permanent=True)


def test_record_schema_index_name_conflict_resolution():
    """When Record.name and index feature values differ, user can choose which to keep."""
    sample_id = ln.Feature(name="conflict_sample_id", dtype=str).save()
    score = ln.Feature(name="conflict_score", dtype=float).save()
    schema = ln.Schema(
        features=[sample_id, score],
        name="conflict-schema",
    ).save()
    sheet = ln.Record(name="conflict-sheet", is_type=True, schema=schema).save()
    record = ln.Record(
        name="manual-name",
        type=sheet,
        features={"conflict_sample_id": "feature-value", "conflict_score": 1.0},
    ).save()
    assert (
        ln.models.RecordJson.get(record=record, feature=sample_id).value
        == "feature-value"
    )

    schema.index = sample_id
    schema.save(index_name_conflict="keep_name")
    record.refresh_from_db()
    assert record.name == "manual-name"
    assert ln.models.RecordJson.filter(record=record, feature=sample_id).count() == 0
    assert record.features.get_values()["conflict_sample_id"] == "manual-name"

    schema.index = None
    schema.save()
    record.refresh_from_db()
    record.name = "manual-name"
    record.save()
    ln.models.RecordJson.filter(record=record, feature=sample_id).update(
        value="feature-value"
    )
    schema.index = sample_id
    schema.save(index_name_conflict="keep_feature")
    record.refresh_from_db()
    assert record.name == "feature-value"
    assert ln.models.RecordJson.filter(record=record, feature=sample_id).count() == 0

    schema.index = None
    schema.save()
    record.refresh_from_db()
    record.name = "manual-name"
    record.save()
    ln.models.RecordJson.filter(record=record, feature=sample_id).update(
        value="feature-value"
    )
    schema.index = sample_id
    prompt_messages: list[str] = []

    def capture_input(_: str) -> str:
        return "n"

    with pytest.MonkeyPatch.context() as monkeypatch:
        monkeypatch.setattr(
            "builtins.input",
            lambda msg: prompt_messages.append(msg) or capture_input(msg),
        )
        monkeypatch.delenv("LAMIN_TESTING", raising=False)
        schema.save()
    assert "record frame conflict-sheet" in prompt_messages[0]
    record.refresh_from_db()
    assert record.name == "feature-value"

    ln.Record.filter(type=sheet).delete(permanent=True)
    sheet.delete(permanent=True)
    schema.delete(permanent=True)
    sample_id.delete(permanent=True)
    score.delete(permanent=True)


@pytest.mark.parametrize("itype", [ln.Feature, ln.Feature.uid])
def test_set_values_does_not_warn_for_schema_index_feature_on_record(ccaplog, itype):
    sample_id = ln.Feature(name="no_warn_sample_id", dtype=str).save()
    score = ln.Feature(name="no_warn_score", dtype=float).save()
    schema = ln.Schema(
        features=[score],
        index=sample_id,
        name="no-warn-schema",
        itype=itype,
    ).save()
    sheet = ln.Record(name="no-warn-sheet", is_type=True, schema=schema).save()

    def key(feature):
        return feature.uid if itype is ln.Feature.uid else feature.name

    record = ln.Record(
        type=sheet,
        features={key(sample_id): "S-001", key(score): 1.0},
    ).save()
    ccaplog.clear()
    record.features.set_values({key(sample_id): "S-001", key(score): 2.0})
    assert f"no feature '{sample_id.name}' found on record" not in ccaplog.text
    assert record.name == "S-001"
    assert record.features[score.name] == 2.0
    assert record.features.get_values() == {key(sample_id): "S-001", key(score): 2.0}

    # Feature objects identify the feature; the stored key follows itype.
    record.features.update_values({score: 3.0})
    assert record.features.get_values()[key(score)] == 3.0

    exported = sheet.to_dataframe()
    assert exported.index.name == key(sample_id)
    assert key(sample_id) not in exported.columns
    assert exported[key(score)].tolist() == [3.0]

    batch = ln.Record.from_dataframe(
        pd.DataFrame(
            {key(score): [4.0]},
            index=pd.Index(["S-002"], name=key(sample_id)),
        ),
        type=sheet,
    )
    batch.save()
    assert ln.Record.get(name="S-002").features.get_values()[key(score)] == 4.0

    if itype is ln.Feature.uid:
        with pytest.raises(
            ln.errors.ValidationError, match=f"column '{score.uid}' not in dataframe"
        ):
            record.features.add_values({score.name: 5.0})
        with pytest.raises(
            ln.errors.ValidationError, match="not in the provided schema"
        ):
            ln.Record.from_dataframe(
                pd.DataFrame(
                    {
                        key(score): [6.0],
                        score.name: ["name-keyed"],
                        key(sample_id): ["S-003"],
                    }
                ),
                type=sheet,
            ).save()

    ln.Record.filter(type=sheet).delete(permanent=True)
    sheet.delete(permanent=True)
    schema.delete(permanent=True)
    sample_id.delete(permanent=True)
    score.delete(permanent=True)


@pytest.mark.parametrize(
    ("case", "dtype", "link_model_name"),
    [
        ("artifact", ln.Artifact, "ArtifactRecord"),
        ("run", ln.Run.uid, "RunRecord"),
    ],
)
def test_set_values_writes_backward_feature(case, dtype, link_model_name):
    commits = ln.Record(name=f"backward-set-commits-{case}", is_type=True).save()
    source = ln.Feature(name=f"backward-set-source-{case}", dtype=commits).save()
    derived = ln.Feature(
        name=f"backward-set-derived-{case}", dtype=dtype, values_through=source
    ).save()
    score = ln.Feature(name=f"backward-set-score-{case}", dtype=float).save()
    record = ln.Record(name=f"backward-set-row-{case}", type=commits).save()
    other = ln.Record(name=f"backward-set-other-{case}", type=commits).save()
    transform = None
    labels: list = []
    try:
        if case == "artifact":
            first = ln.Artifact.from_dataframe(
                pd.DataFrame({"x": [1]}), description=f"backward-blank-{case}"
            ).save()
            second = ln.Artifact.from_dataframe(
                pd.DataFrame({"x": [2]}), key=f"backward-keyed-{case}.parquet"
            ).save()
            first_label, second_label = first.uid, second.key
            link_filter = {"artifact": first, "feature": source, "record": record}
        else:
            transform = ln.Transform(key=f"backward-set-transform-{case}").save()
            first = ln.Run(transform).save()
            second = ln.Run(transform).save()
            first_label, second_label = first.uid, second.uid
            link_filter = {"run": first, "feature": source, "record": record}
        labels = [first, second]

        record.features.set_values({score: 0.5, derived: first})
        link_model = getattr(ln.models, link_model_name)
        assert link_model.filter(**link_filter).exists()
        assert record.features.get_values()[score.name] == 0.5
        assert record.features.get_values()[derived.name] == first_label
        assert record.features[derived.name] == first_label
        assert first.features.get_values()[source.name] == record.name

        record.features.update_values({score: 0.9, derived: second_label})
        assert not link_model.filter(**link_filter).exists()
        assert record.features.get_values()[derived.name] == second_label
        assert record.features.get_values()[score.name] == 0.9

        rows = ln.Record.filter(type=commits)
        assert rows.filter(derived.is_null()).get() == other
        assert rows.filter(derived.is_null(False)).get() == record
        assert rows.filter(derived == second).get() == record
        assert rows.filter(derived == second_label).get() == record
        with pytest.raises(ln.errors.DoesNotExist):
            rows.filter(derived == "missing-backward-label")
        with pytest.raises(NotImplementedError):
            rows.filter(derived == 1)
        exported = rows.to_dataframe(include="features").set_index(
            "__lamindb_record_name__"
        )
        assert exported.loc[record.name, derived.name] == second_label
        assert pd.isna(exported.loc[other.name, derived.name])
    finally:
        for label in labels:
            label.delete(permanent=True)
        if transform is not None:
            transform.delete(permanent=True)
        other.delete(permanent=True)
        record.delete(permanent=True)
        commits.delete(permanent=True)
        derived.delete(permanent=True)
        source.delete(permanent=True)
        score.delete(permanent=True)


@pytest.mark.parametrize("missing_key", [None, "", "  "])
def test_reverse_artifact_feature_export_uses_one_identifier(tmp_path, missing_key):
    tag = ln.Feature(name="reverse-report-sample", dtype=ln.Record).save()
    reports = ln.Feature(
        name="reverse-reports", dtype=list[ln.Artifact], values_through=tag
    ).save()
    note = ln.Feature(name="reverse-note", dtype=str).save()
    description = ln.Feature(
        name="reverse-description", dtype=str, values_through="description"
    ).save()
    schema = ln.Schema(
        features=[
            reports.with_config(optional=True),
            description.with_config(optional=True),
            note,
        ]
    ).save()
    sheet = ln.Record(name="reverse-sheet", is_type=True, schema=schema).save()
    row = ln.Record(
        name="sample", type=sheet, description="first", features={note: "control"}
    ).save()
    source = tmp_path / "report.txt"
    source.write_text("first report")
    keyed = ln.Artifact(source, key="reverse/report.txt").save()
    source = tmp_path / "unkeyed"
    source.write_text("second report")
    keyless = ln.Artifact(source, key=missing_key, description="reverse report").save()
    try:
        keyed.features.set_values({tag: row})
        keyless.features.set_values({tag: row})
        assert row.features.get_values()[reports.name] == [keyed.key, keyless.uid]
        run_count = ln.Run.objects.count()
        for export in (
            lambda: sheet.to_dataframe(),
            lambda: sheet.to_artifact(key="rejected-reverse.csv"),
        ):
            with pytest.raises(ln.errors.ValidationError) as error:
                export()
            assert reports.name in str(error.value)
            assert f"Artifact ID {keyless.id} on row ID {row.id}" in str(error.value)
        assert ln.Run.objects.count() == run_count
        assert not ln.Artifact.objects.filter(key="rejected-reverse.csv").exists()
        selected = sheet.to_dataframe(features=[note.name])
        assert selected[note.name].tolist() == ["control"]
        assert selected[description.name].tolist() == ["first"]
        assert reports.name not in selected.columns
        ln.Artifact.objects.filter(id=keyless.id).update(branch_id=-1)
        assert sheet.to_dataframe()[reports.name].tolist() == [[keyed.key]]
    finally:
        keyless.delete(permanent=True)
        keyed.delete(permanent=True)
        row.delete(permanent=True)
        sheet.delete(permanent=True)
        schema.delete(permanent=True)
        reports.delete(permanent=True)
        tag.delete(permanent=True)
        note.delete(permanent=True)
        description.delete(permanent=True)


def test_scalar_reverse_artifact_export_checks_only_exported_link(tmp_path):
    tag = ln.Feature(name="scalar-report-sample", dtype=ln.Record).save()
    report = ln.Feature(
        name="scalar-report", dtype=ln.Artifact, values_through=tag
    ).save()
    schema = ln.Schema(features=[report.with_config(optional=True)]).save()
    sheet = ln.Record(name="scalar-report-sheet", is_type=True, schema=schema).save()
    row = ln.Record(name="sample", type=sheet).save()
    artifacts = []
    for name, options in (
        ("keyed", {"key": "scalar/keyed.txt"}),
        ("keyless", {"description": "keyless scalar report"}),
    ):
        path = tmp_path / f"{name}.txt"
        path.write_text(f"scalar report {name}")
        artifacts.append(ln.Artifact(path, **options).save())
        artifacts[-1].features.set_values({tag: row})
    keyed, keyless = artifacts
    try:
        assert sheet.to_dataframe()[report.name].tolist() == [keyed.key]
        ln.Artifact.objects.filter(id=keyed.id).update(branch_id=-1)
        with pytest.raises(ln.errors.ValidationError, match=f"ID {keyless.id} on row"):
            sheet.to_dataframe()
    finally:
        for artifact in artifacts:
            artifact.delete(permanent=True)
        row.delete(permanent=True)
        sheet.delete(permanent=True)
        schema.delete(permanent=True)
        report.delete(permanent=True)
        tag.delete(permanent=True)


def test_set_values_ignores_artifact_label_links(ccaplog):
    labeled = ln.Record(name="artifact-label-type", is_type=True).save()
    label_feature = ln.Feature(name="artifact-label-feature", dtype=labeled).save()
    score = ln.Feature(name="artifact-label-score", dtype=float).save()
    record = ln.Record(name="artifact-label-row", type=labeled).save()
    artifact = ln.Artifact(".gitignore", key="artifact-label-link").save()
    artifact.features.set_values({label_feature: record})
    try:
        ccaplog.clear()
        record.features.set_values({score: 1.5})
        assert f"no feature '{label_feature.name}' found on record" not in ccaplog.text
        assert record.features.get_values()[score.name] == 1.5
    finally:
        artifact.delete(permanent=True)
        record.delete(permanent=True)
        labeled.delete(permanent=True)
        label_feature.delete(permanent=True)
        score.delete(permanent=True)


def test_record_schema_index_with_name_feature_export():
    """Keep a regular name feature separate from the schema index on Record.name."""
    sample_id = ln.Feature(name="name_export_sample_id", dtype=str).save()
    name_feature = ln.Feature(name="name", dtype=str).save()
    schema = ln.Schema(
        features=[name_feature], index=sample_id, name="name-feature-export-schema"
    ).save()
    sheet = ln.Record(
        name="name-feature-export-sheet", is_type=True, schema=schema
    ).save()
    expected = pd.DataFrame(
        {"name": ["antibody-A", "antibody-B"]},
        index=pd.Index(["sample-1", "sample-2"], name=sample_id.name),
    )
    records = ln.Record.from_dataframe(expected, type=sheet)
    records.save()

    try:
        pd.testing.assert_frame_equal(sheet.to_dataframe(), expected)
        pd.testing.assert_frame_equal(
            ln.Record.filter(type=sheet).to_dataframe(include="features"), expected
        )
    finally:
        ln.Record.filter(type=sheet).delete(permanent=True)
        sheet.delete(permanent=True)
        schema.delete(permanent=True)
        sample_id.delete(permanent=True)
        name_feature.delete(permanent=True)


def test_record_schema_index_stored_on_name_with_link_feature_export_bug():
    """Export works for index-on-name schema with linked features."""
    sample_name = ln.Feature(name="sample_name", dtype=str).save()
    project_feature = ln.Feature(name="project", dtype=ln.Project).save()
    schema = ln.Schema(
        features=[project_feature],
        index=sample_name,
        name="index-on-name-with-link-schema",
    ).save()
    sheet = ln.Record(
        name="index-on-name-with-link-sheet", is_type=True, schema=schema
    ).save()
    project = ln.Project(name="index-export-project").save()

    records = ln.Record.from_dataframe(
        pd.DataFrame(
            {"project": [project.name, project.name]},
            index=pd.Index(["sample-1", "sample-2"], name="sample_name"),
        ),
        type=sheet,
    )
    records.save()

    df = sheet.to_dataframe()
    assert df.index.name == "sample_name"
    assert df.index.tolist() == ["sample-1", "sample-2"]
    assert "sample_name" not in df.columns
    assert "__lamindb_record_name__" not in df.columns
    assert df["project"].tolist() == [project.name, project.name]

    ln.Record.filter(type=sheet).delete(permanent=True)
    project.delete(permanent=True)
    sheet.delete(permanent=True)
    schema.delete(permanent=True)
    sample_name.delete(permanent=True)
    project_feature.delete(permanent=True)


def test_record_feature_values_through_store_on_record_columns():
    mapped_created_at = ln.Feature(
        name="source_created_at",
        dtype="datetime[UTC]",
        values_through="created_at",
    ).save()
    mapped_created_by = ln.Feature(
        name="source_created_by", dtype=ln.User, values_through="created_by"
    ).save()
    mapped_reference = ln.Feature(
        name="source_reference", dtype=str, values_through="reference"
    ).save()
    mapped_reference_type = ln.Feature(
        name="source_reference_type", dtype=str, values_through="reference_type"
    ).save()
    mapped_name = ln.Feature(
        name="source_name", dtype=str, values_through="name"
    ).save()
    mapped_description = ln.Feature(
        name="source_description", dtype=str, values_through="description"
    ).save()
    score = ln.Feature(name="field-map-score", dtype=float).save()
    assert mapped_created_at._aux["sf"] == "created_at"
    assert mapped_created_at._aux.get("vf") is None
    current_user = ln.User.filter(id=ln.setup.settings.user.id).one()
    ts = datetime(2026, 1, 2, 3, 4, tzinfo=UTC)

    record = ln.Record(
        features={
            "field-map-score": 7.5,
            "source_created_at": ts,
            "source_created_by": current_user,
            "source_reference": "https://example.org/records/123",
            "source_reference_type": "url",
            "source_name": "mapped-record-1",
            "source_description": "row description",
        },
    ).save()
    record.refresh_from_db()

    assert record.name == "mapped-record-1"
    assert record.description == "row description"
    assert record.created_by_id == current_user.id
    assert record.created_at == ts
    assert record.reference == "https://example.org/records/123"
    assert record.reference_type == "url"
    # Mapped values can be ordered as registry fields, but not as features.
    with pytest.raises(FieldError, match="values_through"):
        ln.Record.filter(id=record.id).order_by(mapped_reference)
    assert list(ln.Record.filter(id=record.id).order_by("reference")) == [record]
    assert (
        ln.models.RecordJson.filter(record=record, feature=mapped_created_at).count()
        == 0
    )
    assert (
        ln.models.RecordUser.filter(record=record, feature=mapped_created_by).count()
        == 0
    )
    assert (
        ln.models.RecordJson.filter(record=record, feature=mapped_reference).count()
        == 0
    )
    assert (
        ln.models.RecordJson.filter(
            record=record, feature=mapped_reference_type
        ).count()
        == 0
    )

    created_by_field = ln.models.feature.parse_dtype(mapped_created_by._dtype_str)[0][
        "field_str"
    ]
    expected_created_by = getattr(current_user, created_by_field)
    values = record.features.get_values()
    assert values["source_created_at"] == ts
    assert values["source_created_by"] == expected_created_by
    assert values["source_reference"] == "https://example.org/records/123"
    assert values["source_reference_type"] == "url"
    assert values["source_name"] == "mapped-record-1"
    assert values["source_description"] == "row description"
    assert values["field-map-score"] == 7.5
    assert record.features["source_created_at"] == ts
    assert record.features["source_created_by"] == expected_created_by
    assert record.features["source_reference"] == "https://example.org/records/123"
    assert record.features["source_reference_type"] == "url"
    assert record.features["source_name"] == "mapped-record-1"
    assert record.features["source_description"] == "row description"
    assert record.features["field-map-score"] == 7.5

    describe_str = record.describe(return_str=True)
    assert "source_created_at" in describe_str
    assert "source_created_by" in describe_str
    assert "source_reference" in describe_str
    assert "source_name" in describe_str
    assert "source_description" in describe_str
    assert "mapped-record-1" in describe_str
    assert "row description" in describe_str
    assert str(expected_created_by) in describe_str

    ts_2 = datetime(2026, 1, 3, 3, 4, tzinfo=UTC)
    record.features.set_values(
        {
            "source_created_at": ts_2,
            "source_created_by": current_user,
            "source_reference": "doi:10.1000/demo",
            "source_reference_type": "doi",
            "source_name": "mapped-record-2",
            "source_description": "updated description",
            "field-map-score": 8.5,
        }
    )
    record.refresh_from_db()
    assert record.name == "mapped-record-2"
    assert record.description == "updated description"
    assert record.created_at == ts_2
    assert record.created_by_id == current_user.id
    assert record.reference == "doi:10.1000/demo"
    assert record.reference_type == "doi"
    assert ln.Record.filter(created_at=ts_2).one().id == record.id
    assert record.features.get_values()["field-map-score"] == 8.5
    assert record.features["source_created_at"] == ts_2
    assert record.features["source_name"] == "mapped-record-2"
    assert record.features["source_description"] == "updated description"
    assert record.features["field-map-score"] == 8.5

    unset_record = ln.Record(name="mapped-record-unset").save()
    assert unset_record.description is None
    assert unset_record.features["source_description"] == {}
    unset_record.delete(permanent=True)

    empty_registry = ln.Record(name="mapped-empty-registry", is_type=True).save()
    empty_df = empty_registry.to_dataframe()
    assert empty_df.empty
    assert "source_description" in empty_df.columns
    empty_registry.delete(permanent=True)

    record.delete(permanent=True)
    score.delete(permanent=True)
    mapped_created_at.delete(permanent=True)
    mapped_created_by.delete(permanent=True)
    mapped_reference.delete(permanent=True)
    mapped_reference_type.delete(permanent=True)
    mapped_name.delete(permanent=True)
    mapped_description.delete(permanent=True)


def test_record_feature_values_through_store_run_and_type():
    mapped_run = ln.Feature(
        name="source_run", dtype=ln.Run.uid, values_through="run"
    ).save()
    mapped_created_at = ln.Feature(
        name="source_created_at", dtype="datetime[UTC]", values_through="created_at"
    ).save()
    schema = ln.Schema([mapped_run], name="field-map-run-schema").save()
    sheet = ln.Record(name="field-map-run-sheet", is_type=True, schema=schema).save()
    transform = ln.Transform(key="field-map-transform").save()
    run = ln.Run(transform, name="field-map-run").save()
    run_record = ln.Record(type=sheet, features={"source_run": run}).save()
    run_record.refresh_from_db()
    assert run_record.run_id == run.id
    assert (
        ln.models.RecordRun.filter(record=run_record, feature=mapped_run).count() == 0
    )
    run_field = ln.models.feature.parse_dtype(mapped_run._dtype_str)[0]["field_str"]
    run_values = run_record.features.get_values()
    assert run_values["source_run"] == getattr(run, run_field)
    assert "source_created_at" not in run_values
    assert run_record.features["source_run"] == getattr(run, run_field)
    exported = sheet.to_dataframe()
    assert exported.loc[run_record.id, "source_run"] == run.uid
    assert isinstance(exported["source_run"].dtype, pd.CategoricalDtype)

    mapped_type = ln.Feature(
        name="source_type", dtype=ln.Record, values_through="type"
    ).save()
    source_type = ln.Record(name="field-map-source-type", is_type=True).save()
    target_type = ln.Record(name="field-map-target-type", is_type=True).save()
    type_record = ln.Record(name="field-map-type-record", type=source_type).save()

    type_record.features.set_values({"source_type": target_type})
    type_record.refresh_from_db()
    assert type_record.type_id == target_type.id
    assert (
        ln.models.RecordRecord.filter(record=type_record, feature=mapped_type).count()
        == 0
    )
    type_field = ln.models.feature.parse_dtype(mapped_type._dtype_str)[0]["field_str"]
    assert type_record.features.get_values()["source_type"] == getattr(
        target_type, type_field
    )
    assert type_record.features["source_type"] == getattr(target_type, type_field)

    run_record.delete(permanent=True)
    type_record.delete(permanent=True)
    sheet.delete(permanent=True)
    schema.delete(permanent=True)
    run.delete(permanent=True)
    transform.delete(permanent=True)
    source_type.delete(permanent=True)
    target_type.delete(permanent=True)
    mapped_run.delete(permanent=True)
    mapped_created_at.delete(permanent=True)
    mapped_type.delete(permanent=True)


def test_record_feature_values_through_validation():
    with pytest.raises(
        ValueError, match="Unsupported feature field mapping 'extra_data'"
    ):
        ln.Feature(
            name="source_invalid_field", dtype=str, values_through="extra_data"
        ).save()

    with pytest.raises(
        ValueError,
        match="Feature\\(\\.\\.\\., values_through='run'\\) requires a non-list categorical dtype",
    ):
        ln.Feature(name="source_invalid_run", dtype=str, values_through="run").save()

    with pytest.raises(
        ValueError,
        match="Feature\\(\\.\\.\\., values_through='run'\\) requires a categorical dtype pointing to Run",
    ):
        ln.Feature(
            name="source_run_wrong_registry", dtype=ln.User, values_through="run"
        ).save()

    with pytest.raises(
        ValueError,
        match="Feature\\(\\.\\.\\., values_through='created_at'\\) requires feature dtype 'datetime\\[UTC\\]'",
    ):
        ln.Feature(
            name="source_created_at_wrong_dtype",
            dtype=str,
            values_through="created_at",
        ).save()

    with pytest.raises(
        ValueError,
        match="Feature\\(\\.\\.\\., values_through='created_at'\\) requires feature dtype 'datetime\\[UTC\\]'",
    ):
        ln.Feature(
            name="source_created_at_naive",
            dtype=datetime,
            values_through="created_at",
        ).save()

    with pytest.raises(
        ValueError,
        match="Feature\\(\\.\\.\\., values_through='updated_at'\\) requires feature dtype 'datetime\\[UTC\\]'",
    ):
        ln.Feature(
            name="source_updated_at_naive",
            dtype=datetime,
            values_through="updated_at",
        ).save()

    with pytest.raises(
        ValueError,
        match="Feature\\(\\.\\.\\., values_through='name'\\) requires feature dtype 'str'",
    ):
        ln.Feature(
            name="source_name_wrong_dtype", dtype=int, values_through="name"
        ).save()

    idx = ln.Feature(name="validation_index_name", dtype=str).save()
    mapped_name = ln.Feature(
        name="validation_name_mapping", dtype=str, values_through="name"
    ).save()
    with pytest.raises(
        ValueError,
        match="schema.index is set: the index feature is already stored on Record.name automatically",
    ):
        ln.Schema(
            [idx, mapped_name],
            index=idx,
            name="invalid-name-with-index",
        ).save()

    index_with_name = ln.Feature(
        name="validation_index_values_through_name", dtype=str, values_through="name"
    ).save()
    compatible_schema = ln.Schema(
        features=[],
        index=index_with_name,
        name="valid-index-values-from-name",
    ).save()
    compatible_schema.delete(permanent=True)

    index_with_description = ln.Feature(
        name="validation_index_other_field",
        dtype=str,
        values_through="description",
    ).save()
    with pytest.raises(
        ValueError,
        match="A schema index feature cannot map to a record field other than 'name'",
    ):
        ln.Schema(
            features=[],
            index=index_with_description,
            name="invalid-index-other-field",
        ).save()

    duplicate_target_feature_1 = ln.Feature(
        name="source_reference_a", dtype=str, values_through="reference"
    ).save()
    duplicate_target_feature_2 = ln.Feature(
        name="source_reference_b", dtype=str, values_through="reference"
    ).save()
    with pytest.raises(
        ValueError,
        match="Multiple features map to record field 'reference'",
    ):
        ln.Schema(
            [
                duplicate_target_feature_1,
                duplicate_target_feature_2,
            ]
        ).save()

    idx.delete(permanent=True)
    mapped_name.delete(permanent=True)
    index_with_name.delete(permanent=True)
    index_with_description.delete(permanent=True)
    duplicate_target_feature_1.delete(permanent=True)
    duplicate_target_feature_2.delete(permanent=True)


def test_record_feature_values_through_reads_reverse_links():
    attendees_feature = ln.Feature(name="attendees", dtype=list[ln.Record]).save()
    attended_meetings_feature = ln.Feature(
        name="attended_meetings",
        dtype=list[ln.Record],
        values_through=attendees_feature,
    ).save()
    meetings_schema = ln.Schema(
        features=[attendees_feature],
        name="values-from-meetings-schema",
    ).save()
    meetings_sheet = ln.Record(
        name="values-from-meetings-sheet", is_type=True, schema=meetings_schema
    ).save()
    people_schema = ln.Schema(
        features=[attended_meetings_feature.with_config(optional=True)],
        name="values-from-people-schema",
    ).save()
    people_sheet = ln.Record(
        name="values-from-people-sheet", is_type=True, schema=people_schema
    ).save()
    empty_people_df = people_sheet.to_dataframe(features=["attended_meetings"])
    assert empty_people_df.empty
    assert "attended_meetings" in empty_people_df.columns

    alice = ln.Record(name="values-from-alice", type=people_sheet).save()
    bob = ln.Record(name="values-from-bob", type=people_sheet).save()
    carol = ln.Record(name="values-from-carol", type=people_sheet).save()
    meeting_1 = ln.Record(
        name="values-from-meeting-1",
        type=meetings_sheet,
        features={"attendees": [alice, bob]},
    ).save()
    meeting_2 = ln.Record(
        name="values-from-meeting-2",
        type=meetings_sheet,
        features={"attendees": [alice]},
    ).save()

    alice_values = alice.features.get_values()
    bob_values = bob.features.get_values()

    assert attended_meetings_feature._aux["vf"] == attendees_feature.uid
    assert attended_meetings_feature.values_through.uid == attendees_feature.uid
    assert attended_meetings_feature.related_feature.uid == attendees_feature.uid
    assert attendees_feature.related_feature.uid == attended_meetings_feature.uid
    assert alice_values["attended_meetings"] == [
        "values-from-meeting-1",
        "values-from-meeting-2",
    ]
    assert bob_values["attended_meetings"] == ["values-from-meeting-1"]
    assert alice.features["attended_meetings"] == alice_values["attended_meetings"]
    assert bob.features["attended_meetings"] == bob_values["attended_meetings"]
    alice_describe = alice.describe(return_str=True)
    assert "attended_meetings" in alice_describe
    assert "values-from-meeting-1" in alice_describe
    bob_describe = bob.describe(return_str=True)
    assert "attended_meetings" in bob_describe
    assert "values-from-meeting-1" in bob_describe
    assert (
        ln.models.RecordRecord.filter(
            record=alice, feature=attended_meetings_feature
        ).count()
        == 0
    )
    assert (
        ln.models.RecordRecord.filter(
            record=bob, feature=attended_meetings_feature
        ).count()
        == 0
    )
    people = ln.Record.filter(type=people_sheet)
    assert set(
        people.filter(attended_meetings_feature.is_null()).values_list(
            "name", flat=True
        )
    ) == {"values-from-carol"}
    assert set(
        people.filter(attended_meetings_feature.is_null(False)).values_list(
            "name", flat=True
        )
    ) == {"values-from-alice", "values-from-bob"}
    assert set(
        people.filter(attended_meetings_feature == meeting_1).values_list(
            "name", flat=True
        )
    ) == {"values-from-alice", "values-from-bob"}
    assert set(
        people.filter(attended_meetings_feature == "values-from-meeting-2").values_list(
            "name", flat=True
        )
    ) == {"values-from-alice"}

    people_df = people_sheet.to_dataframe(features=["attended_meetings"])
    people_by_name = people_df.set_index("__lamindb_record_name__")
    assert set(people_by_name.loc["values-from-alice", "attended_meetings"]) == {
        "values-from-meeting-1",
        "values-from-meeting-2",
    }
    assert people_by_name.loc["values-from-bob", "attended_meetings"] == [
        "values-from-meeting-1"
    ]
    people_qs_df = ln.Record.filter(type=people_sheet).to_dataframe(
        include="features", features=["attended_meetings"]
    )
    people_qs_by_name = people_qs_df.set_index("__lamindb_record_name__")
    assert set(people_qs_by_name.loc["values-from-alice", "attended_meetings"]) == {
        "values-from-meeting-1",
        "values-from-meeting-2",
    }

    meetings_df = meetings_sheet.to_dataframe(features=["attendees"])
    meetings_by_name = meetings_df.set_index("__lamindb_record_name__")
    assert set(meetings_by_name.loc["values-from-meeting-1", "attendees"]) == {
        "values-from-alice",
        "values-from-bob",
    }
    assert meetings_by_name.loc["values-from-meeting-2", "attendees"] == [
        "values-from-alice"
    ]

    alice.features.set_values({"attended_meetings": [meeting_1]})
    assert alice.features.get_values()["attended_meetings"] == ["values-from-meeting-1"]
    assert (
        ln.models.RecordRecord.filter(
            record=alice, feature=attended_meetings_feature
        ).count()
        == 0
    )
    assert (
        ln.models.RecordRecord.filter(
            record=meeting_1, feature=attendees_feature, value=alice
        ).count()
        == 1
    )
    assert (
        ln.models.RecordRecord.filter(
            record=meeting_2, feature=attendees_feature, value=alice
        ).count()
        == 0
    )
    assert "values-from-alice" in meeting_1.features.get_values()["attendees"]
    assert meeting_2.features.get_values()["attendees"] == []

    # Joining a frame that requires the reverse feature uses links that already exist.
    required_people_schema = ln.Schema(
        features=[attended_meetings_feature],
        name="values-from-people-required-schema",
    ).save()
    required_people_sheet = ln.Record(
        name="values-from-people-required-sheet",
        is_type=True,
        schema=required_people_schema,
    ).save()
    unlinked = ln.Record(name="values-from-unlinked").save()
    with pytest.raises(ln.errors.ValidationError, match="attended_meetings"):
        unlinked.type = required_people_sheet
    alice.type = required_people_sheet
    assert alice.type == required_people_sheet

    meeting_1.delete(permanent=True)
    meeting_2.delete(permanent=True)
    alice.delete(permanent=True)
    bob.delete(permanent=True)
    carol.delete(permanent=True)
    unlinked.delete(permanent=True)
    meetings_sheet.delete(permanent=True)
    people_sheet.delete(permanent=True)
    required_people_sheet.delete(permanent=True)
    meetings_schema.delete(permanent=True)
    people_schema.delete(permanent=True)
    required_people_schema.delete(permanent=True)
    attendees_feature.delete(permanent=True)
    attended_meetings_feature.delete(permanent=True)


def test_record_feature_values_through_scalar_to_list_relation():
    author_feature = ln.Feature(name="author", dtype=ln.Record).save()
    books_feature = ln.Feature(
        name="books", dtype=list[ln.Record], values_through=author_feature
    ).save()
    books_schema = ln.Schema(
        features=[author_feature],
        name="values-from-books-schema",
    ).save()
    books_sheet = ln.Record(
        name="values-from-books-sheet", is_type=True, schema=books_schema
    ).save()
    authors_schema = ln.Schema(
        features=[books_feature.with_config(optional=True)],
        name="values-from-authors-schema",
    ).save()
    authors_sheet = ln.Record(
        name="values-from-authors-sheet", is_type=True, schema=authors_schema
    ).save()

    author_a = ln.Record(name="values-from-author-a", type=authors_sheet).save()
    author_b = ln.Record(name="values-from-author-b", type=authors_sheet).save()
    book_1 = ln.Record(
        name="values-from-book-1", type=books_sheet, features={"author": author_a}
    ).save()
    book_2 = ln.Record(
        name="values-from-book-2", type=books_sheet, features={"author": author_a}
    ).save()
    book_3 = ln.Record(
        name="values-from-book-3", type=books_sheet, features={"author": author_b}
    ).save()

    author_a_values = author_a.features.get_values()
    author_b_values = author_b.features.get_values()

    assert books_feature._aux["vf"] == author_feature.uid
    assert books_feature.values_through.uid == author_feature.uid
    assert books_feature.related_feature.uid == author_feature.uid
    assert author_feature.related_feature.uid == books_feature.uid
    assert author_a_values["books"] == ["values-from-book-1", "values-from-book-2"]
    assert author_b_values["books"] == ["values-from-book-3"]
    assert author_a.features["books"] == author_a_values["books"]
    assert author_b.features["books"] == author_b_values["books"]
    assert book_1.features["author"].name == book_1.features.get_values()["author"]
    assert book_2.features["author"].name == book_2.features.get_values()["author"]
    assert book_3.features["author"].name == book_3.features.get_values()["author"]
    assert (
        ln.models.RecordRecord.filter(record=author_a, feature=books_feature).count()
        == 0
    )
    assert (
        ln.models.RecordRecord.filter(record=author_b, feature=books_feature).count()
        == 0
    )

    authors_df = authors_sheet.to_dataframe(features=["books"])
    authors_by_name = authors_df.set_index("__lamindb_record_name__")
    assert set(authors_by_name.loc["values-from-author-a", "books"]) == {
        "values-from-book-1",
        "values-from-book-2",
    }
    assert authors_by_name.loc["values-from-author-b", "books"] == [
        "values-from-book-3"
    ]
    authors_qs_df = ln.Record.filter(type=authors_sheet).to_dataframe(
        include="features", features=["books"]
    )
    authors_qs_by_name = authors_qs_df.set_index("__lamindb_record_name__")
    assert set(authors_qs_by_name.loc["values-from-author-a", "books"]) == {
        "values-from-book-1",
        "values-from-book-2",
    }

    books_df = books_sheet.to_dataframe(features=["author"])
    books_by_name = books_df.set_index("__lamindb_record_name__")
    assert books_by_name.loc["values-from-book-1", "author"] == "values-from-author-a"
    assert books_by_name.loc["values-from-book-2", "author"] == "values-from-author-a"
    assert books_by_name.loc["values-from-book-3", "author"] == "values-from-author-b"

    book_1.delete(permanent=True)
    book_2.delete(permanent=True)
    book_3.delete(permanent=True)
    author_a.delete(permanent=True)
    author_b.delete(permanent=True)
    books_sheet.delete(permanent=True)
    authors_sheet.delete(permanent=True)
    books_schema.delete(permanent=True)
    authors_schema.delete(permanent=True)
    author_feature.delete(permanent=True)
    books_feature.delete(permanent=True)


def test_record_feature_values_through_with_index_exports_contract():
    author_feature = ln.Feature(name="values-index-author", dtype=ln.Record).save()
    books_schema = ln.Schema(
        features=[author_feature],
        name="values-index-books-schema",
    ).save()
    books_sheet = ln.Record(
        name="values-index-books-sheet", is_type=True, schema=books_schema
    ).save()

    author_id_feature = ln.Feature(name="author_id", dtype=str).save()
    books_feature = ln.Feature(
        name="values-index-books", dtype=list[ln.Record], values_through=author_feature
    ).save()
    author_url_feature = ln.Feature(
        name="values-index-url", dtype=str, values_through="reference"
    ).save()
    authors_schema = ln.Schema(
        features=[
            books_feature.with_config(optional=True),
            author_url_feature.with_config(optional=True),
        ],
        index=author_id_feature,
        name="values-index-authors-schema",
    ).save()
    authors_sheet = ln.Record(
        name="values-index-authors-sheet", is_type=True, schema=authors_schema
    ).save()

    author_a = ln.Record(name="AUTHOR-A", type=authors_sheet).save()
    author_b = ln.Record(name="AUTHOR-B", type=authors_sheet).save()
    author_a.features.set_values(
        {
            "author_id": "AUTHOR-A",
            "values-index-url": "https://authors.example/a",
        }
    )
    author_b.features.set_values(
        {
            "author_id": "AUTHOR-B",
            "values-index-url": "https://authors.example/b",
        }
    )
    book_1 = ln.Record(
        name="values-index-book-1",
        type=books_sheet,
        features={"values-index-author": author_a},
    ).save()
    book_2 = ln.Record(
        name="values-index-book-2",
        type=books_sheet,
        features={"values-index-author": author_a},
    ).save()
    book_3 = ln.Record(
        name="values-index-book-3",
        type=books_sheet,
        features={"values-index-author": author_b},
    ).save()

    assert author_a.features.get_values()["author_id"] == "AUTHOR-A"
    assert author_b.features.get_values()["author_id"] == "AUTHOR-B"
    assert author_a.features["values-index-url"] == "https://authors.example/a"
    assert set(author_a.features["values-index-books"]) == {
        "values-index-book-1",
        "values-index-book-2",
    }
    assert (
        book_1.features["values-index-author"].name
        == book_1.features.get_values()["values-index-author"]
    )
    assert (
        book_2.features["values-index-author"].name
        == book_2.features.get_values()["values-index-author"]
    )
    assert (
        book_3.features["values-index-author"].name
        == book_3.features.get_values()["values-index-author"]
    )

    authors_df = authors_sheet.to_dataframe(
        features=["values-index-books", "values-index-url"]
    )
    assert authors_df.index.name == "author_id"
    assert "author_id" not in authors_df.columns
    assert "__lamindb_record_name__" not in authors_df.columns
    assert "__lamindb_record_uid__" not in authors_df.columns
    assert "values-index-books" in authors_df.columns
    assert "values-index-url" in authors_df.columns
    assert authors_df.loc["AUTHOR-A", "values-index-url"] == "https://authors.example/a"
    assert authors_df.loc["AUTHOR-B", "values-index-url"] == "https://authors.example/b"
    assert set(authors_df.loc["AUTHOR-A", "values-index-books"]) == {
        "values-index-book-1",
        "values-index-book-2",
    }
    assert set(authors_df.loc["AUTHOR-B", "values-index-books"]) == {
        "values-index-book-3"
    }

    authors_qs_df = ln.Record.filter(type=authors_sheet).to_dataframe(
        include="features", features=["values-index-books", "values-index-url"]
    )
    assert authors_qs_df.index.name == "author_id"
    assert authors_qs_df.loc["AUTHOR-A", "values-index-url"] == (
        "https://authors.example/a"
    )
    assert set(authors_qs_df.loc["AUTHOR-A", "values-index-books"]) == {
        "values-index-book-1",
        "values-index-book-2",
    }

    books_df = books_sheet.to_dataframe(features=["values-index-author"])
    assert "__lamindb_record_name__" in books_df.columns
    assert "__lamindb_record_uid__" in books_df.columns
    books_by_name = books_df.set_index("__lamindb_record_name__")
    assert books_by_name.loc["values-index-book-1", "values-index-author"] == "AUTHOR-A"
    assert books_by_name.loc["values-index-book-2", "values-index-author"] == "AUTHOR-A"
    assert books_by_name.loc["values-index-book-3", "values-index-author"] == "AUTHOR-B"

    book_1.delete(permanent=True)
    book_2.delete(permanent=True)
    book_3.delete(permanent=True)
    author_a.delete(permanent=True)
    author_b.delete(permanent=True)
    books_sheet.delete(permanent=True)
    authors_sheet.delete(permanent=True)
    books_schema.delete(permanent=True)
    authors_schema.delete(permanent=True)
    author_feature.delete(permanent=True)
    books_feature.delete(permanent=True)
    author_url_feature.delete(permanent=True)
    author_id_feature.delete(permanent=True)


def test_record_feature_values_through_self_referential_relation():
    reports_to_feature = ln.Feature(name="reports_to", dtype=ln.Record).save()
    manages_feature = ln.Feature(
        name="manages", dtype=list[ln.Record], values_through=reports_to_feature
    ).save()
    people_schema = ln.Schema(
        features=[
            reports_to_feature.with_config(optional=True),
            manages_feature.with_config(optional=True),
        ],
        name="values-from-self-people-schema",
    ).save()
    people_sheet = ln.Record(
        name="values-from-self-people-sheet", is_type=True, schema=people_schema
    ).save()

    manager = ln.Record(name="values-from-self-manager", type=people_sheet).save()
    report_a = ln.Record(name="values-from-self-report-a", type=people_sheet).save()
    report_b = ln.Record(name="values-from-self-report-b", type=people_sheet).save()

    report_a.features.set_values({"reports_to": manager})
    report_b.features.set_values({"reports_to": manager})

    manager_values = manager.features.get_values()
    report_a_values = report_a.features.get_values()

    assert manages_feature._aux["vf"] == reports_to_feature.uid
    assert reports_to_feature.related_feature.uid == manages_feature.uid
    assert manager_values["manages"] == [
        "values-from-self-report-a",
        "values-from-self-report-b",
    ]
    assert report_a_values["manages"] == []
    assert manager.features["manages"] == manager_values["manages"]
    assert report_a.features["manages"] == []
    assert report_a.features["reports_to"].name == "values-from-self-manager"
    assert (
        ln.models.RecordRecord.filter(record=manager, feature=manages_feature).count()
        == 0
    )

    people_df = people_sheet.to_dataframe(features=["reports_to", "manages"])
    people_by_name = people_df.set_index("__lamindb_record_name__")
    assert set(people_by_name.loc["values-from-self-manager", "manages"]) == {
        "values-from-self-report-a",
        "values-from-self-report-b",
    }
    assert people_by_name.loc["values-from-self-report-a", "manages"] == []
    assert (
        people_by_name.loc["values-from-self-report-a", "reports_to"]
        == "values-from-self-manager"
    )
    people_qs_df = ln.Record.filter(type=people_sheet).to_dataframe(
        include="features", features=["reports_to", "manages"]
    )
    people_qs_by_name = people_qs_df.set_index("__lamindb_record_name__")
    assert set(people_qs_by_name.loc["values-from-self-manager", "manages"]) == {
        "values-from-self-report-a",
        "values-from-self-report-b",
    }

    manager.features.set_values({"manages": [report_a]})
    assert manager.features.get_values()["manages"] == ["values-from-self-report-a"]
    assert report_a.features["reports_to"].name == "values-from-self-manager"
    assert "reports_to" not in report_b.features.get_values()
    report_a.features.set_values({"reports_to": manager, "manages": [report_b]})
    assert report_a.features["reports_to"].name == "values-from-self-manager"
    assert report_b.features["reports_to"].name == "values-from-self-report-a"
    assert report_a.features.get_values()["manages"] == ["values-from-self-report-b"]
    assert (
        ln.models.RecordRecord.filter(record=report_a, feature=manages_feature).count()
        == 0
    )

    report_b.delete(permanent=True)
    report_a.delete(permanent=True)
    manager.delete(permanent=True)
    people_sheet.delete(permanent=True)
    people_schema.delete(permanent=True)
    reports_to_feature.delete(permanent=True)
    manages_feature.delete(permanent=True)


def test_record_feature_values_through_writes_by_name_and_add_values():
    attendees = ln.Feature(name="vt-write-attendees", dtype=list[ln.Record]).save()
    attended = ln.Feature(
        name="vt-write-attended",
        dtype=list[ln.Record],
        values_through=attendees,
    ).save()
    meetings_schema = ln.Schema(
        features=[attendees.with_config(optional=True)],
        name="vt-write-meetings-schema",
    ).save()
    people_schema = ln.Schema(
        features=[attended.with_config(optional=True)],
        name="vt-write-people-schema",
    ).save()
    meetings = ln.Record(
        name="vt-write-meetings", is_type=True, schema=meetings_schema
    ).save()
    people = ln.Record(
        name="vt-write-people", is_type=True, schema=people_schema
    ).save()
    alice = ln.Record(name="vt-write-alice", type=people).save()
    meeting_1 = ln.Record(name="vt-write-meeting-1", type=meetings).save()
    meeting_2 = ln.Record(name="vt-write-meeting-2", type=meetings).save()

    alice.features.set_values({"vt-write-attended": ["vt-write-meeting-1"]})
    assert alice.features.get_values()["vt-write-attended"] == ["vt-write-meeting-1"]
    alice.features.set_values({"vt-write-attended": ["vt-write-meeting-1"]})
    assert (
        ln.models.RecordRecord.filter(
            record=meeting_1, feature=attendees, value=alice
        ).count()
        == 1
    )
    alice.features.add_values({"vt-write-attended": [meeting_2]})
    assert set(alice.features.get_values()["vt-write-attended"]) == {
        "vt-write-meeting-1",
        "vt-write-meeting-2",
    }
    alice.features.set_values({"vt-write-attended": []})
    assert alice.features.get_values().get("vt-write-attended") in (None, [])

    meeting_1.delete(permanent=True)
    meeting_2.delete(permanent=True)
    alice.delete(permanent=True)
    meetings.delete(permanent=True)
    people.delete(permanent=True)
    meetings_schema.delete(permanent=True)
    people_schema.delete(permanent=True)
    attendees.delete(permanent=True)
    attended.delete(permanent=True)


def test_record_feature_values_through_validation_no_symmetric_config():
    source = ln.Feature(name="values-source", dtype=ln.Record).save()
    target = ln.Feature(name="values-target", dtype=list[ln.Record]).save()
    related = ln.Feature(name="values-related", dtype=list[ln.Record]).save()
    self_pointing = ln.Feature(
        name="values-self-pointing", dtype=list[ln.Record]
    ).save()

    plain = ln.Feature(name="values-plain", dtype=str).save()
    with pytest.raises(AssertionError, match="Record, Artifact, or Run"):
        ln.Feature(
            name="values-not-a-link", dtype=ln.Artifact, values_through=plain
        ).save()
    with pytest.raises(AssertionError, match="list\\[Record\\]"):
        ln.Feature(
            name="values-scalar-record", dtype=ln.Record, values_through=source
        ).save()

    with pytest.raises(
        AssertionError,
        match="cannot point to itself",
    ):
        self_pointing.values_through = self_pointing
        self_pointing.save()

    target.values_through = source
    target.save()
    assert source.related_feature.uid == target.uid

    with pytest.raises(
        AssertionError,
        match="already related to another feature",
    ):
        related.values_through = source
        related.save()

    symmetric_a = ln.Feature(name="values-symmetric-a", dtype=list[ln.Record]).save()
    symmetric_b = ln.Feature(name="values-symmetric-b", dtype=list[ln.Record]).save()
    symmetric_b.values_through = symmetric_a
    symmetric_b.save()
    with pytest.raises(
        AssertionError,
        match="already has a values_through relationship",
    ):
        symmetric_a.values_through = symmetric_b
        symmetric_a.save()

    symmetric_b.delete(permanent=True)
    symmetric_a.delete(permanent=True)
    self_pointing.delete(permanent=True)
    related.delete(permanent=True)
    target.delete(permanent=True)
    source.delete(permanent=True)
    plain.delete(permanent=True)


def test_record_from_dataframe_requires_named_type():
    df = pd.DataFrame({"__lamindb_record_name__": ["x"], "score": [1.0]})
    non_type_record = ln.Record(name="from-df-non-type").save()
    unnamed_type = ln.Record(name="from-df-temp-type", is_type=True)
    unnamed_type.name = None

    with pytest.raises(ValueError, match="is_type=True"):
        ln.Record.from_dataframe(df, type=non_type_record)
    with pytest.raises(ValueError, match="non-null `name`"):
        ln.Record.from_dataframe(df, type=unnamed_type)

    non_type_record.delete(permanent=True)


def test_record_from_dataframe_with_string_type_creates_import_type():
    score = ln.Feature(name="from-df-str-score", dtype=float).save()
    df = pd.DataFrame(
        {
            "__lamindb_record_name__": ["from-df-str-a", "from-df-str-b"],
            "from-df-str-score": [11.0, 12.0],
        }
    )
    imports_type = ln.Record.filter(uid=IMPORTS_UID).one_or_none()
    original_imports_name = None
    if imports_type is not None:
        original_imports_name = imports_type.name
        imports_type.name = "from-df-renamed-imports-parent"
        imports_type.save()

    try:
        records = ln.Record.from_dataframe(df, type="from-df-str-type")
        created_type = ln.Record.get(name="from-df-str-type", is_type=True)
        imports_type = ln.Record.get(uid=IMPORTS_UID)

        assert len(records) == 2
        assert records.type.id == created_type.id
        assert created_type.type_id == imports_type.id
        assert created_type.schema.type is not None
        assert created_type.schema.type.uid == SCHEMA_IMPORTS_UID
        assert created_type.schema_id is not None

        records.save()
        assert (
            ln.Record.get(name="from-df-str-a").features.get_values()[
                "from-df-str-score"
            ]
            == 11.0
        )
    finally:
        created_type = ln.Record.filter(
            name="from-df-str-type", is_type=True
        ).one_or_none()
        ln.Record.filter(name__in=["from-df-str-a", "from-df-str-b"]).delete(
            permanent=True
        )
        ln.Record.filter(name="from-df-str-type").delete(permanent=True)
        if created_type is not None and created_type.schema_id is not None:
            ln.Schema.filter(id=created_type.schema_id).delete(permanent=True)
        if original_imports_name is not None:
            imports_type = ln.Record.get(uid=IMPORTS_UID)
            imports_type.name = original_imports_name
            imports_type.save()
        score.delete(permanent=True)


def test_record_from_dataframe_with_string_type_duplicate_name_errors():
    score = ln.Feature(name="from-df-dup-score", dtype=float).save()
    schema = ln.Schema([score], name="from-df-dup-schema").save()
    imports_type = ln.Record.filter(uid=IMPORTS_UID).one_or_none()
    if imports_type is None:
        imports_type = ln.Record(name="Imports", is_type=True)
        imports_type.uid = IMPORTS_UID
        imports_type = imports_type.save()
    ln.Record(
        name="from-df-dup-type", is_type=True, schema=schema, type=imports_type
    ).save()
    df = pd.DataFrame(
        {
            "__lamindb_record_name__": ["from-df-dup-a"],
            "from-df-dup-score": [21.0],
        }
    )

    with pytest.raises(ValueError, match="already exists"):
        ln.Record.from_dataframe(df, type="from-df-dup-type")

    ln.Record.filter(name="from-df-dup-type").delete(permanent=True)
    schema.delete(permanent=True)
    score.delete(permanent=True)


def test_feature_manager_raise_not_validated_values():
    from lamindb.models._feature_manager import FeatureManager

    assert FeatureManager._raise_not_validated_values({}) is None

    with pytest.raises(ln.errors.ValidationError) as error:
        FeatureManager._raise_not_validated_values(
            {
                "Record": ("name", ["missing-record"]),
                "bionty.Gene": ("symbol", ["missing-gene"]),
            }
        )
    message = str(error.value)
    assert "These values could not be validated" in message
    assert (
        "objects = ln.Record.from_values(['missing-record'], field='name', create=True).save()"
        in message
    )
    assert (
        "objects = bionty.Gene.from_values(['missing-gene'], field='symbol').save()"
        in message
    )


def test_name_lookup():
    my_type = ln.Record(name="MyType", is_type=True).save()
    label1 = ln.Record(name="label 1", type=my_type).save()
    # same type → returns existing typed record
    label2 = ln.Record(name="label 1", type=my_type)
    assert label2 == label1
    # no type passed, only typed record exists → fallback returns the typed one
    label2 = ln.Record(name="label 1")
    assert label2 == label1
    # explicit type=None → root-level dedup: label1 is typed so not found → new record
    label_new = ln.Record(name="label 1", type=None)
    assert label_new != label1
    assert label_new._state.adding  # not yet saved, truly a new record
    # explicit type=None, root-level record exists → root-level dedup finds it → returns it
    root_label = ln.Record(name="root label 1").save()
    label3 = ln.Record(name="root label 1", type=None)
    assert label3 == root_label
    # no type passed (UNSET) → search all → finds the existing root-level record
    label4 = ln.Record(name="root label 1")
    assert label4 == root_label
    root_label.delete(permanent=True)
    label1.delete(permanent=True)
    my_type.delete(permanent=True)


@pytest.mark.skipif(
    os.getenv("LAMINDB_TEST_DB_VENDOR") == "sqlite", reason="Postgres-only"
)
def test_invalid_type_record_with_schema():
    schema = ln.Schema(name="test_schema", itype=ln.Feature).save()

    record_type_with_schema = ln.Record(
        name="TypeWithSchema", is_type=True, schema=schema
    ).save()

    with pytest.raises(IntegrityError) as error:
        ln.Record(name="InvalidType", is_type=True, type=record_type_with_schema).save()
    assert "record_type_is_valid_fk" in error.exconly()

    record_type_with_schema.delete(permanent=True)
    schema.delete(permanent=True)


@pytest.mark.parametrize("policy", [False, True, "specific"])
@pytest.mark.parametrize("default_source", ["unset", "context", "settings", "all"])
@pytest.mark.parametrize("method", ["direct", "dataframe"])
def test_record_creation_space_precedence(
    policy, default_source, method, monkeypatch, isolated_space_settings
):
    suffix = f"{method}-{default_source}-{policy}"
    space = ln.Space(name=f"type-space-{suffix}").save()
    current_space = ln.Space(name=f"current-space-{suffix}").save()
    record_type = ln.Record(name=f"type-{suffix}", is_type=True, space=space).save()
    policy_space = ln.Space.get(id=1) if policy == "specific" else space
    record_type.settings.single_space = policy_space if policy == "specific" else policy
    record_type.save()
    settings = isolated_space_settings
    records = []
    try:
        expected_space = policy_space
        if default_source == "context":
            # A different settings value verifies that context takes precedence.
            settings.space = "all"
            monkeypatch.setattr(ln.context, "_space", current_space)
        elif default_source == "settings":
            settings.space = current_space
        elif default_source == "all":
            settings.space = "all"
        if policy is False:
            if default_source in {"context", "settings"}:
                expected_space = current_space
            elif default_source == "all":
                expected_space = ln.Space.get(id=1)
        if method == "direct":
            records = [ln.Record(name=f"child-{suffix}", type=record_type).save()]
        else:
            records = ln.Record.from_dataframe(
                pd.DataFrame({"name": [f"child-{suffix}"]}), type=record_type
            ).save()
        for record in records:
            record.refresh_from_db()
            assert record.space_id == expected_space.id
    finally:
        monkeypatch.setattr(ln.context, "_space", None)
        for record in records:
            record.delete(permanent=True)
        record_type.delete(permanent=True)
        current_space.delete(permanent=True)
        space.delete(permanent=True)


def test_constructor_reuse_preserves_space_with_type_fallback(isolated_space_settings):
    type_space = ln.Space(name="reuse-type-fallback-space").save()
    record_type = ln.Record(
        name="ReuseTypeFallback", is_type=True, space=type_space
    ).save()
    original = ln.Record(
        name="reuse-type-fallback-record", type=record_type, space_id=1
    ).save()
    try:
        reused = ln.Record(
            name=original.name, type=record_type, description="updated description"
        ).save()
        original.refresh_from_db()
        assert reused.pk == original.pk
        assert reused.space_id == original.space_id == 1
        assert original.description == "updated description"
    finally:
        original.delete(permanent=True)
        record_type.delete(permanent=True)
        type_space.delete(permanent=True)


@pytest.mark.skipif(
    os.getenv("LAMINDB_TEST_DB_VENDOR") == "sqlite", reason="Postgres-only"
)
def test_single_space_enforces_type_space_or_specific_space(isolated_space_settings):
    restricted_space = ln.Space(name="other-space").save()
    assert restricted_space.id != 1
    constrained_type = ln.Record(
        name="LockedType", is_type=True, space=restricted_space
    ).save()
    assert constrained_type.settings.single_space is False
    assert constrained_type._aux is None

    unconstrained_record = ln.Record(
        name="different_space_allowed", type=constrained_type
    ).save()
    assert unconstrained_record.space_id == constrained_type.space_id

    explicit_record = ln.Record(
        name="explicit_different_space", type=constrained_type, space_id=1
    ).save()
    explicit_record.refresh_from_db()
    assert explicit_record.space_id == 1

    constrained_type.settings.single_space = True
    constrained_type.save()
    constrained_type.refresh_from_db()
    assert constrained_type.settings.single_space is True
    assert constrained_type._aux is not None
    assert constrained_type._aux.get("ss") == 1

    # Reuse preserves the old space even if a later policy makes it invalid.
    reused = ln.Record(name=explicit_record.name, type=constrained_type)
    assert reused.pk == explicit_record.pk
    assert reused.space_id == explicit_record.space_id
    with pytest.raises(
        ProgrammingError, match="record space must match locked type space"
    ):
        with transaction.atomic():
            reused.save()

    # Without an explicit space, default to the type's owning space.
    auto_type_space_record = ln.Record(
        name="auto_type_space_record", type=constrained_type
    ).save()
    assert auto_type_space_record.space_id == constrained_type.space_id

    constrained_type.settings.single_space = restricted_space
    constrained_type.save()
    constrained_type.refresh_from_db()
    single_space_setting = constrained_type.settings.single_space
    assert isinstance(single_space_setting, ln.Space)
    assert single_space_setting.id == restricted_space.id
    assert constrained_type._aux is not None
    assert constrained_type._aux.get("ss") == restricted_space.uid

    # Exact-space policy also defaults when space is omitted.
    auto_exact_space_record = ln.Record(
        name="auto_exact_space_record", type=constrained_type
    ).save()
    assert auto_exact_space_record.space_id == restricted_space.id

    valid_record = ln.Record(
        name="same_space_record", type=constrained_type, space=restricted_space
    ).save()
    assert valid_record.space_id == constrained_type.space_id

    with pytest.raises(ProgrammingError) as error:
        ln.Record.objects.filter(id=valid_record.id).update(space_id=1)
    assert "record space must match locked type space" in error.exconly()

    with pytest.raises(ProgrammingError) as error:
        ln.Record(
            name="different_space_record",
            type=constrained_type,
            space=ln.Space.get(1),
        ).save()
    assert "record space must match locked type space" in error.exconly()

    constrained_type.settings.single_space = True
    constrained_type.save()
    constrained_type.refresh_from_db()
    assert constrained_type.settings.single_space is True
    assert constrained_type._aux is not None
    assert constrained_type._aux.get("ss") == 1

    with pytest.raises(ProgrammingError) as error:
        ln.Record(
            name="different_space_record_type_space_only",
            type=constrained_type,
            space=ln.Space.get(1),
        ).save()
    assert "record space must match locked type space" in error.exconly()

    constrained_type.settings.single_space = False
    constrained_type.save()
    constrained_type.refresh_from_db()
    assert constrained_type.settings.single_space is False
    assert constrained_type._aux is None

    unconstrained_record_2 = ln.Record(
        name="different_space_allowed_again", type=constrained_type
    ).save()
    assert unconstrained_record_2.space_id == constrained_type.space_id

    explicit_record.delete(permanent=True)
    unconstrained_record.delete(permanent=True)
    unconstrained_record_2.delete(permanent=True)
    auto_type_space_record.delete(permanent=True)
    auto_exact_space_record.delete(permanent=True)
    valid_record.delete(permanent=True)
    constrained_type.delete(permanent=True)
    restricted_space.delete(permanent=True)


@pytest.mark.parametrize("skip_validation", [False, True])
def test_single_space_inheritance_preserves_aux(skip_validation):
    parent = ln.Record(name="SharedAuxParent", is_type=True).save()
    parent.settings.single_space = True
    metadata = {"foo": "bar"}
    children = [
        ln.Record(
            name=f"SharedAuxChild-{index}",
            type=parent,
            is_type=True,
            _aux=metadata,
            _skip_validation=skip_validation,
        )
        for index in range(2)
    ]

    assert metadata == {"foo": "bar"}
    assert children[0]._aux == children[1]._aux == {"foo": "bar", "ss": 1}
    children[0].settings.single_space = False
    assert children[0]._aux == {"foo": "bar"}
    assert children[1].settings.single_space is True
    assert parent.settings.single_space is True
    parent.delete(permanent=True)


def test_single_space_getter_setter_paths():
    suffix = datetime.now(UTC).strftime("%Y%m%d%H%M%S%f")
    constrained_type = ln.Record(name=f"SingleSpaceType-{suffix}", is_type=True).save()
    restricted_space = ln.Space(name=f"single-space-{suffix}").save()

    assert constrained_type.settings.single_space is False
    assert constrained_type._aux is None

    # Assigning a space before any aux exists has to create `_aux`.
    fresh = ln.Record(name=f"DirectSpace-{suffix}", is_type=True).save()
    fresh.settings.single_space = restricted_space
    assert fresh._aux == {"ss": restricted_space.uid}
    fresh.delete(permanent=True)

    constrained_type._aux = {"foo": "bar"}
    assert constrained_type.settings.single_space is False

    constrained_type.settings.single_space = True
    assert constrained_type.settings.single_space is True
    assert constrained_type._aux is not None
    assert constrained_type._aux.get("ss") == 1
    assert constrained_type._aux.get("foo") == "bar"

    child_type = ln.Record(
        name=f"ChildType-{suffix}", type=constrained_type, is_type=True
    )
    assert child_type.settings.single_space is True
    explicit_child = ln.Record(
        name=f"ExplicitChild-{suffix}",
        type=constrained_type,
        is_type=True,
        _aux={"ss": restricted_space.uid},
    )
    assert explicit_child.settings.single_space == restricted_space

    constrained_type.settings.single_space = restricted_space
    single_space_setting = constrained_type.settings.single_space
    assert isinstance(single_space_setting, ln.Space)
    assert single_space_setting.id == restricted_space.id
    assert constrained_type._aux is not None
    assert constrained_type._aux.get("ss") == restricted_space.uid

    with pytest.raises(AssertionError, match="single_space must be a bool or a Space"):
        constrained_type.settings.single_space = "invalid"  # type: ignore[assignment]

    with pytest.raises(
        AssertionError, match="Space passed to single_space must be saved"
    ):
        constrained_type.settings.single_space = ln.Space(
            name=f"unsaved-space-{suffix}"
        )

    constrained_type.settings.single_space = False
    assert constrained_type._aux == {"foo": "bar"}

    constrained_type._aux = None
    constrained_type.settings.single_space = True
    constrained_type.settings.single_space = False
    assert constrained_type._aux is None

    # A new record inherits .emoji unless it already has one.
    constrained_type.space = restricted_space
    constrained_type.settings.single_space = True
    assert constrained_type.emoji is None
    constrained_type.emoji = None
    assert constrained_type._aux == {"ss": 1}
    no_emoji = ln.Record(name=f"NoEmoji-{suffix}", type=constrained_type)
    assert no_emoji.space_id == restricted_space.id
    assert no_emoji.emoji is None
    constrained_type.emoji = " 🧬 "
    assert constrained_type.emoji == "🧬"
    assert constrained_type._aux["ss"] == 1
    constrained_type.save()
    constrained_type.refresh_from_db()
    assert constrained_type.emoji == "🧬"
    child = ln.Record(name=f"InheritedEmoji-{suffix}", type=constrained_type)
    assert child.space_id == restricted_space.id
    assert child.emoji == "🧬"
    explicit = ln.Record(
        name=f"ExplicitEmoji-{suffix}",
        type=constrained_type,
        _aux={"ei": "🧪", "foo": 1},
    )
    assert explicit.emoji == "🧪"
    assert explicit._aux["foo"] == 1
    constrained_type.emoji = "🧪"
    assert constrained_type.emoji == "🧪"
    assert constrained_type._aux["ss"] == 1
    constrained_type.emoji = None
    assert constrained_type.emoji is None
    assert constrained_type._aux == {"ss": 1}
    child.emoji = None
    assert child.emoji is None
    assert child._aux is None
    with pytest.raises(ValueError, match="emoji must be a str or None"):
        constrained_type.emoji = 1  # type: ignore[assignment]
    child.save()
    child.delete(permanent=True)

    constrained_type.delete(permanent=True)
    restricted_space.delete(permanent=True)


# see test_artifact_features_add_remove_query in test_artifact_external_features_annotations.py for similar test for Artifacts (populate and query by features)
def test_record_features_add_remove_values():
    record_type1 = ln.Record(name="RecordType1", is_type=True).save()
    record_entity1 = ln.Record(name="entity1", type=record_type1).save()
    record_entity2 = ln.Record(name="entity2", type=record_type1).save()
    ulabel = ln.ULabel(name="test-ulabel").save()
    artifact = ln.Artifact(".gitignore", key="test-artifact").save()
    collection = ln.Collection(artifact, key="test-collection").save()
    transform = ln.Transform(key="test-transform").save()
    run = ln.Run(transform, name="test-run").save()

    feature_bool = ln.Feature(name="feature_bool", dtype=bool).save()
    feature_str = ln.Feature(name="feature_str", dtype=str).save()
    feature_list_str = ln.Feature(name="feature_list_str", dtype=list[str]).save()
    feature_int = ln.Feature(name="feature_int", dtype=int).save()
    feature_list_int = ln.Feature(name="feature_list_int", dtype=list[int]).save()
    feature_float = ln.Feature(name="feature_float", dtype=float).save()
    feature_list_float = ln.Feature(name="feature_list_float", dtype=list[float]).save()
    feature_num = ln.Feature(name="feature_num", dtype="num").save()
    feature_url = ln.Feature(name="feature_url", dtype="url").save()
    feature_list_num = ln.Feature(name="feature_list_num", dtype="list[num]").save()
    feature_datetime = ln.Feature(name="feature_datetime", dtype=datetime).save()
    feature_date = ln.Feature(name="feature_date", dtype=datetime.date).save()
    feature_dict = ln.Feature(name="feature_dict", dtype=dict).save()
    feature_type1 = ln.Feature(name="feature_type1", dtype=record_type1).save()
    feature_type1s = ln.Feature(name="feature_type1s", dtype=list[record_type1]).save()
    feature_user = ln.Feature(name="feature_user", dtype=ln.User).save()
    feature_ulabel = ln.Feature(name="feature_ulabel", dtype=ln.ULabel).save()
    feature_project = ln.Feature(name="feature_project", dtype=ln.Project).save()
    feature_artifact = ln.Feature(name="feature_artifact", dtype=ln.Artifact).save()
    feature_collection = ln.Feature(
        name="feature_collection", dtype=ln.Collection
    ).save()
    feature_run = ln.Feature(name="feature_run", dtype=ln.Run.uid).save()
    feature_cell_line = ln.Feature(name="feature_cell_line", dtype=bt.CellLine).save()
    feature_cell_lines = ln.Feature(
        name="feature_cell_lines", dtype=list[bt.CellLine]
    ).save()
    feature_cl_ontology_id = ln.Feature(
        name="feature_cl_ontology_id", dtype=bt.CellLine.ontology_id
    ).save()
    feature_gene = ln.Feature(name="feature_gene", dtype=bt.Gene).save()
    feature_reference = ln.Feature(
        name="feature_reference", dtype=str, values_through="reference"
    ).save()
    feature_description = ln.Feature(
        name="feature_description", dtype=str, values_through="description"
    ).save()

    test_record = ln.Record(name="test_record").save()
    test_project = ln.Project(name="test_project").save()
    hek293 = bt.CellLine.from_source(name="HEK293").save()
    a549 = bt.CellLine.from_source(name="A-549").save()
    tmem276 = bt.Gene.from_source(symbol="Tmem276", organism="mouse").save()

    # test feature.dtype_as_object
    assert feature_bool.dtype_as_object is bool
    assert feature_str.dtype_as_object is str
    assert feature_list_str.dtype_as_object == list[str]
    assert feature_int.dtype_as_object is int
    assert feature_list_int.dtype_as_object == list[int]
    assert feature_float.dtype_as_object is float
    assert feature_list_float.dtype_as_object == list[float]
    assert feature_num.dtype_as_object is float
    assert feature_url.dtype_as_object is str
    assert feature_list_num.dtype_as_object == list[float]
    assert feature_datetime.dtype_as_object == datetime
    assert feature_date.dtype_as_object == date
    assert feature_dict.dtype_as_object is dict
    assert feature_type1.dtype_as_object == record_type1
    assert feature_type1s.dtype_as_object == list[record_type1]
    assert feature_user.dtype_as_object == ln.User.handle
    assert feature_ulabel.dtype_as_object == ln.ULabel.name
    assert feature_project.dtype_as_object == ln.Project.name
    assert feature_artifact.dtype_as_object == ln.Artifact.key
    assert feature_collection.dtype_as_object == ln.Collection.key
    assert feature_run.dtype_as_object == ln.Run.uid
    assert feature_cell_line.dtype_as_object == bt.CellLine.name
    assert feature_cell_lines.dtype_as_object == list[bt.CellLine.name]
    assert feature_cl_ontology_id.dtype_as_object == bt.CellLine.ontology_id
    assert feature_gene.dtype_as_object == bt.Gene.symbol

    # no schema validation
    test_values = {
        "feature_bool": True,
        "feature_str": "00810702-0006",  # this string value could be cast to datetime! don't change!
        "feature_list_str": ["a", "list", "of", "strings"],
        "feature_int": 42,
        "feature_list_int": [1, 2, 3],
        "feature_num": 3.14,
        "feature_url": "https://lamin.ai/docs",
        "feature_list_num": [2.71, 3.14, 1.61],
        "feature_float": 3.14,
        "feature_list_float": [2.71, 3.14, 1.61],
        "feature_datetime": datetime(2024, 1, 1, 12, 0, 0),
        "feature_date": date(2024, 1, 1),
        "feature_dict": {"key": "value"},
        "feature_type1": "entity1",
        "feature_type1s": ["entity1", "entity2"],
        "feature_ulabel": "test-ulabel",
        "feature_user": ln.setup.settings.user.handle,
        "feature_project": "test_project",
        "feature_cell_line": "HEK293",
        "feature_cell_lines": ["HEK293", "A-549"],
        "feature_gene": "Tmem276",
        "feature_cl_ontology_id": "CVCL_0045",
        "feature_artifact": "test-artifact",
        "feature_collection": "test-collection",
        "feature_run": run.uid,
        "feature_reference": "https://lamin.ai/docs/records/test",
        "feature_description": "row stored on Record.description",
    }

    test_record.features.set_values(test_values)
    assert test_record.features.get_values() == test_values

    # --- Query by features (same data as above) ---
    # Equality
    assert ln.Record.filter(feature_str=test_values["feature_str"]).one() == test_record
    assert ln.Record.filter(feature_int=42).one() == test_record
    assert ln.Record.filter(feature_type1="entity1").one() == test_record
    assert ln.Record.filter(feature_cell_line="HEK293").one() == test_record
    assert ln.Record.filter(feature_url="https://lamin.ai/docs").one() == test_record
    assert (
        ln.Record.filter(feature_str=test_values["feature_str"], feature_int=42).one()
        == test_record
    )
    # Datetime and date are stored as ISO strings; date and datetime objects match too
    assert ln.Record.filter(feature_datetime="2024-01-01T12:00:00").one() == test_record
    assert (
        ln.Record.filter(feature_datetime=datetime(2024, 1, 1, 12, 0, 0)).one()
        == test_record
    )
    assert ln.Record.filter(feature_date="2024-01-01").one() == test_record
    assert ln.Record.filter(feature_date=date(2024, 1, 1)).one() == test_record
    assert ln.Record.filter(feature_date == date(2024, 1, 1)).one() == test_record
    # __contains (categorical)
    assert ln.Record.filter(feature_cell_line__contains="HEK").one() == test_record
    assert ln.Record.filter(feature_type1__contains="entity").one() == test_record
    # Invalid field
    with pytest.raises(ln.errors.InvalidArgument) as error:
        ln.Record.filter(feature_str_typo="x", feature_int=42).one()
    assert error.exconly().startswith(
        "lamindb.errors.InvalidArgument: You can query either by available fields:"
    )
    # DoesNotExist (no Record named "nonexistent_entity" exists)
    with pytest.raises(ln.errors.ObjectDoesNotExist) as error:
        ln.Record.filter(feature_type1="nonexistent_entity").one()
    assert "Did not find" in error.exconly()

    # Combined filter (3 keys)
    assert (
        ln.Record.filter(
            feature_str=test_values["feature_str"],
            feature_int=42,
            feature_type1="entity1",
        ).one()
        == test_record
    )
    # Bionty: filter by record
    assert ln.Record.filter(feature_cell_line=hek293).one() == test_record
    # Bionty: filter by ontology_id string
    assert ln.Record.filter(feature_cl_ontology_id="CVCL_0045").one() == test_record
    # Bionty __contains (ontology_id)
    assert (
        ln.Record.filter(feature_cl_ontology_id__contains="0045").one() == test_record
    )
    # DoesNotExist (Record not found: feature_project)
    with pytest.raises(ln.errors.ObjectDoesNotExist) as error:
        ln.Record.filter(feature_project="nonexistent_project").one()
    assert "Did not find" in error.exconly()
    # __contains returns multiple (add second record, assert, then remove)
    value_record = ln.Record(name="query_test_value_record").save()
    value_record.features.set_values({"feature_type1": "entity2"})
    assert len(ln.Record.filter(feature_type1__contains="entity")) == 2
    value_record.features.remove_values("feature_type1")
    value_record.delete(permanent=True)
    # Numeric comparators __lt, __gt (int, float, num)
    assert ln.Record.filter(feature_int__lt=21).one_or_none() is None
    assert len(ln.Record.filter(feature_int__gt=21)) >= 1
    # int __lt/__gt that would fail with string comparison (42 vs 5, 42 vs 100)
    assert ln.Record.filter(feature_int__lt=5).one_or_none() is None
    assert ln.Record.filter(feature_int__gt=100).one_or_none() is None
    # float/num __lt/__gt (numeric comparison on SQLite via json_extract + CAST)
    assert ln.Record.filter(feature_float__lt=5.0).one() == test_record
    assert ln.Record.filter(feature_float__gt=1.0).one() == test_record
    assert ln.Record.filter(feature_float__gt=10.0).one_or_none() is None
    assert ln.Record.filter(feature_num__lt=5.0).one() == test_record
    assert ln.Record.filter(feature_num__gt=1.0).one() == test_record
    assert ln.Record.filter(feature_num__gt=10.0).one_or_none() is None
    # Date and datetime comparators (ISO strings)
    assert ln.Record.filter(feature_date__lt="2024-01-02").one() == test_record
    assert ln.Record.filter(feature_date__lt=date(2024, 1, 2)).one() == test_record
    assert ln.Record.filter(feature_date__gt="2023-12-31").one() == test_record
    assert ln.Record.filter(feature_date__gt="2024-01-02").one_or_none() is None
    assert (
        ln.Record.filter(feature_datetime__lt="2024-01-01T13:00:00").one()
        == test_record
    )
    assert (
        ln.Record.filter(feature_datetime__gt="2024-01-01T11:00:00").one()
        == test_record
    )
    assert (
        ln.Record.filter(feature_datetime__lt="2024-01-01T11:00:00").one_or_none()
        is None
    )

    # ManyToMany accesors

    assert set(test_record.linked_records.to_list()) == {record_entity1, record_entity2}
    assert test_record.linked_in_records.count() == 0
    assert set(record_entity1.linked_in_records.to_list()) == {test_record}
    assert set(record_entity2.linked_in_records.to_list()) == {test_record}
    assert record_entity1.linked_records.count() == 0
    assert record_entity2.linked_records.count() == 0

    # all empty sheet

    schema = ln.Schema(
        [
            feature_bool,
            feature_str,
            feature_int,
            feature_list_str,
            feature_list_int,
            feature_num,
            feature_url,
            feature_float,
            feature_list_float,
            feature_list_num,
            feature_datetime,
            feature_date,
            feature_dict,
            feature_type1,
            feature_type1s,
            feature_ulabel,
            feature_user,
            feature_project,
            feature_cell_line,
            feature_cell_lines,
            feature_cl_ontology_id,
            feature_gene,
            feature_artifact,
            feature_collection,
            feature_run,
            feature_reference,
            feature_description,
        ],
        name="test_schema",
        minimal_set=False,
    ).save()
    sheet = ln.Record(name="Sheet", is_type=True, schema=schema).save()
    empty_record = ln.Record(name="empty_record", type=sheet).save()
    df_empty = sheet.to_dataframe()

    assert df_empty["feature_bool"].isnull().all()
    assert df_empty["feature_bool"].dtype.name == "boolean"
    assert df_empty["feature_str"].isnull().all()
    assert df_empty["feature_str"].dtype.name == "string"
    assert df_empty["feature_int"].isnull().all()
    assert df_empty["feature_int"].dtype.name == "Int64"
    assert df_empty["feature_float"].isnull().all()
    assert df_empty["feature_float"].dtype.name == "float64"
    assert df_empty["feature_num"].isnull().all()
    assert df_empty["feature_num"].dtype.name == "float64"
    assert df_empty["feature_url"].isnull().all()
    assert df_empty["feature_url"].dtype.name == "string"
    assert df_empty["feature_list_str"].isnull().all()
    assert df_empty["feature_list_str"].dtype.name == "object"
    assert df_empty["feature_list_int"].isnull().all()
    assert df_empty["feature_list_int"].dtype.name == "object"
    assert df_empty["feature_datetime"].isnull().all()
    assert df_empty["feature_datetime"].dtype.name == "datetime64[ns]"
    assert df_empty["feature_date"].isnull().all()
    assert df_empty["feature_date"].dtype.name == "object"
    assert df_empty["feature_dict"].isnull().all()
    assert df_empty["feature_dict"].dtype.name == "object"
    assert df_empty["feature_type1"].isnull().all()
    assert df_empty["feature_type1"].dtype.name == "category"
    assert df_empty["feature_type1s"].isnull().all()
    assert df_empty["feature_type1s"].dtype.name == "object"
    assert df_empty["feature_ulabel"].isnull().all()
    assert df_empty["feature_ulabel"].dtype.name == "category"
    assert df_empty["feature_user"].isnull().all()
    assert df_empty["feature_user"].dtype.name == "category"
    assert df_empty["feature_project"].isnull().all()
    assert df_empty["feature_project"].dtype.name == "category"
    assert df_empty["feature_cell_line"].isnull().all()
    assert df_empty["feature_cell_line"].dtype.name == "category"
    assert df_empty["feature_cell_lines"].isnull().all()
    assert df_empty["feature_cell_lines"].dtype.name == "object"
    assert df_empty["feature_cl_ontology_id"].isnull().all()
    assert df_empty["feature_cl_ontology_id"].dtype.name == "category"
    assert df_empty["feature_artifact"].isnull().all()
    assert df_empty["feature_artifact"].dtype.name == "category"
    assert df_empty["feature_collection"].isnull().all()
    assert df_empty["feature_collection"].dtype.name == "category"
    assert df_empty["feature_run"].isnull().all()
    assert df_empty["feature_run"].dtype.name == "category"
    assert df_empty["feature_reference"].isnull().all()
    assert df_empty["feature_reference"].dtype.name == "string"
    assert df_empty["feature_description"].isnull().all()
    assert df_empty["feature_description"].dtype.name == "string"

    # remove empty record from sheet
    empty_record.type = None
    empty_record.save()
    empty_sheet_df = sheet.to_dataframe()
    assert empty_sheet_df.empty
    assert "feature_reference" in empty_sheet_df.columns
    assert empty_sheet_df["feature_reference"].dtype.name == "string"
    assert "feature_description" in empty_sheet_df.columns
    assert empty_sheet_df["feature_description"].dtype.name == "string"

    # sheet with values

    test_record.type = sheet
    test_record.save()
    df = sheet.to_dataframe()
    target_result = {
        "feature_bool": True,
        "feature_str": "00810702-0006",  # this string value could be cast to datetime!
        "feature_list_str": ["a", "list", "of", "strings"],
        "feature_int": 42,
        "feature_list_int": [1, 2, 3],
        "feature_float": 3.14,
        "feature_list_float": [2.71, 3.14, 1.61],
        "feature_num": 3.14,
        "feature_url": "https://lamin.ai/docs",
        "feature_list_num": [2.71, 3.14, 1.61],
        "feature_datetime": pd.Timestamp("2024-01-01 12:00:00"),
        "feature_date": date(2024, 1, 1),
        "feature_dict": {"key": "value"},
        "feature_type1": "entity1",
        "feature_ulabel": "test-ulabel",
        "feature_user": ln.setup.settings.user.handle,
        "feature_project": "test_project",
        "feature_cell_line": "HEK293",
        "feature_cl_ontology_id": "CVCL_0045",
        "feature_gene": "Tmem276",
        "feature_artifact": "test-artifact",
        "feature_collection": "test-collection",
        "feature_run": run.uid,
        "feature_reference": "https://lamin.ai/docs/records/test",
        "feature_description": "row stored on Record.description",
        "__lamindb_record_uid__": test_record.uid,
        "__lamindb_record_name__": "test_record",
    }
    result = df.to_dict(orient="records")[0]
    # need to handle categorical lists differently because
    # we don't yet respect ordering
    result_feature_type1s = result.pop("feature_type1s")
    assert set(result_feature_type1s) == {"entity1", "entity2"}
    assert isinstance(result_feature_type1s, list)
    result_feature_cell_lines = result.pop("feature_cell_lines")
    assert set(result_feature_cell_lines) == {"HEK293", "A-549"}
    assert isinstance(result_feature_cell_lines, list)
    assert result == target_result
    queryset_df = ln.Record.filter(type=sheet).to_dataframe(include="features")
    queryset_result = queryset_df.to_dict(orient="records")[0]
    queryset_result.pop("feature_type1s")
    queryset_result.pop("feature_cell_lines")
    assert queryset_result["feature_reference"] == target_result["feature_reference"]
    assert (
        queryset_result["feature_description"] == target_result["feature_description"]
    )
    assert queryset_result["feature_str"] == target_result["feature_str"]

    # export to artifact to trigger validation -- this will raise many errors if anything is inconsistent

    sheet_as_artifact = sheet.to_artifact()

    # could devise a test for get_values or features.describe()
    # but this is extensively tested elsewhere
    # print(sheet_as_artifact.features.get_values())
    # assert sheet_as_artifact.features.get_values()

    sheet_as_artifact.delete(permanent=True)

    # add the empty record back to the sheet and export again

    empty_record.type = sheet
    empty_record.save()
    df = sheet.to_dataframe()
    sheet_as_artifact = sheet.to_artifact()
    sheet_as_artifact.delete(permanent=True)

    # test passing ISO-format date string for date

    test_record2 = ln.Record(name="test_record_2").save()
    # we could also test different ways of formatting but don't yet do that
    # in to_dataframe() we enforce ISO format already
    feature_date = ln.Feature.get(name="feature_date")
    feature_date.coerce = True  # have to allow coercion because we're passing a string
    feature_date.save()
    test_values["feature_date"] = "2024-01-02"
    test_record2.features.set_values(test_values)
    test_record2.type = sheet
    test_record2.save()
    test_values["feature_date"] = date(2024, 1, 2)
    assert test_record2.features.get_values() == test_values
    assert test_record.features.get_values() != test_values

    # also test export to artifact again
    sheet_as_artifact = sheet.to_artifact()
    sheet_as_artifact.delete(permanent=True)
    test_record2.delete(permanent=True)
    empty_record.delete(permanent=True)

    # test move a value into the trash

    record_entity1.delete()
    test_values.pop("feature_type1")
    test_values["feature_type1s"] = ["entity2"]
    test_values["feature_date"] = date(2024, 1, 1)
    assert test_record.features.get_values() == test_values

    df = sheet.to_dataframe()
    result = df.to_dict(orient="records")[0]
    result_feature_type1s = result.pop("feature_type1s")
    assert set(result_feature_type1s) == {"entity2"}
    assert isinstance(result_feature_type1s, list)
    result_feature_cell_lines = result.pop("feature_cell_lines")
    assert set(result_feature_cell_lines) == {"HEK293", "A-549"}
    assert isinstance(result_feature_cell_lines, list)
    target_result.pop("feature_type1")
    assert pd.isna(result.pop("feature_type1"))
    assert result == target_result

    record_entity1.restore()
    test_values["feature_type1"] = "entity1"
    restored_values = test_record.features.get_values()
    assert restored_values["feature_type1"] == "entity1"
    assert set(restored_values["feature_type1s"]) == {"entity1", "entity2"}
    test_values["feature_type1s"] = restored_values["feature_type1s"]

    # remove values

    test_record.features.remove_values("feature_int")
    test_values.pop("feature_int")
    assert test_record.features.get_values() == test_values

    test_record.features.remove_values("feature_date")
    test_values.pop("feature_date")
    assert test_record.features.get_values() == test_values

    test_record.features.remove_values("feature_type1")
    test_values.pop("feature_type1")
    assert test_record.features.get_values() == test_values

    test_record.features.remove_values("feature_type1s")
    test_values.pop("feature_type1s")
    assert test_record.features.get_values() == test_values

    test_record.features.remove_values("feature_ulabel")
    test_values.pop("feature_ulabel")
    assert test_record.features.get_values() == test_values

    test_record.features.remove_values("feature_cell_line")
    test_values.pop("feature_cell_line")
    assert test_record.features.get_values() == test_values

    test_record.features.remove_values("feature_user")
    test_values.pop("feature_user")
    assert test_record.features.get_values() == test_values

    test_record.features.remove_values("feature_artifact")
    test_values.pop("feature_artifact")
    assert test_record.features.get_values() == test_values

    test_record.features.remove_values("feature_collection")
    test_values.pop("feature_collection")
    assert test_record.features.get_values() == test_values

    test_record.features.remove_values("feature_run")
    test_values.pop("feature_run")
    assert test_record.features.get_values() == test_values

    # None is skipped for both scalar and list features without changing annotations.

    sheet.schema = None
    sheet.save()
    schema.delete(permanent=True)

    test_record.features.add_values(
        {"feature_int": None, "feature_type1": None, "feature_list_int": None}
    )
    assert test_record.features.get_values() == test_values

    # schema validation

    feature_str = ln.Feature.get(name="feature_str")
    feature_int = ln.Feature.get(name="feature_int")
    schema = ln.Schema([feature_str, feature_int], name="test_schema").save()
    test_form = ln.Record(name="TestForm", is_type=True, schema=schema).save()
    test_record_in_form = ln.Record(
        name="test_record_in_form",
        type=test_form,
        features={"feature_str": "abc", "feature_int": 1},
    ).save()
    with pytest.raises(ln.errors.ValidationError) as error:
        test_record_in_form.features.set_values({"feature_type1": "entity1"})
    assert "not in the provided schema" in error.exconly()
    assert "feature_type1" in error.exconly()
    assert test_record_in_form.features.get_values() == {
        "feature_str": "abc",
        "feature_int": 1,
    }
    test_record_in_form.delete(permanent=True)
    test_form.delete(permanent=True)
    schema.delete(permanent=True)

    # test with list of strings

    schema = ln.Schema([feature_cell_lines], name="test_schema2").save()
    test_form = ln.Record(name="TestForm", is_type=True, schema=schema).save()
    test_record_in_form = ln.Record(
        name="test_record_in_form",
        type=test_form,
        features={"feature_cell_lines": ["HEK293", "A-549"]},
    ).save()
    test_record_in_form.features.add_values({"feature_cell_lines": ["HEK293", "A-549"]})
    test_record_in_form.delete(permanent=True)
    test_form.delete(permanent=True)
    schema.delete(permanent=True)

    # test with list of records (rather than passing strings)

    schema = ln.Schema([feature_cell_lines], name="test_schema2").save()
    test_form = ln.Record(name="TestForm", is_type=True, schema=schema).save()
    test_record_in_form = ln.Record(
        name="test_record_in_form",
        type=test_form,
        features={"feature_cell_lines": [a549, hek293]},
    ).save()
    test_record_in_form.features.add_values({"feature_cell_lines": [a549, hek293]})
    test_record_in_form.delete(permanent=True)
    test_form.delete(permanent=True)
    schema.delete(permanent=True)

    # clean up rest
    test_record_id = test_record.id
    assert ln.models.RecordJson.filter(record_id=test_record_id).count() > 0
    test_record.delete(permanent=True)
    # test CASCADE deletion of RecordJson
    assert ln.models.RecordJson.filter(record_id=test_record_id).count() == 0
    sheet.delete(permanent=True)
    feature_str.delete(permanent=True)
    feature_list_str.delete(permanent=True)
    feature_int.delete(permanent=True)
    feature_list_int.delete(permanent=True)
    feature_datetime.delete(permanent=True)
    feature_date.delete(permanent=True)
    feature_type1.delete(permanent=True)
    feature_type1s.delete(permanent=True)
    feature_ulabel.delete(permanent=True)
    feature_user.delete(permanent=True)
    feature_project.delete(permanent=True)
    feature_dict.delete(permanent=True)
    feature_artifact.delete(permanent=True)
    feature_run.delete(permanent=True)
    feature_cell_lines.delete(permanent=True)
    record_entity1.delete(permanent=True)
    record_entity2.delete(permanent=True)
    record_type1.delete(permanent=True)
    test_project.delete(permanent=True)
    feature_cell_line.delete(permanent=True)
    feature_cl_ontology_id.delete(permanent=True)
    feature_collection.delete(permanent=True)
    feature_gene.delete(permanent=True)
    hek293.delete(permanent=True)
    a549.delete(permanent=True)
    tmem276.delete(permanent=True)
    ulabel.delete(permanent=True)
    collection.delete(permanent=True)
    artifact.delete(permanent=True)
    run.delete(permanent=True)
    transform.delete(permanent=True)
    feature_num.delete(permanent=True)
    feature_url.delete(permanent=True)
    feature_reference.delete(permanent=True)
    feature_description.delete(permanent=True)


def test_date_and_datetime_corruption():
    feature_datetime = ln.Feature(
        name="feature_datetime", dtype=datetime, coerce=True
    ).save()
    feature_date = ln.Feature(
        name="feature_date", dtype=datetime.date, coerce=True
    ).save()
    schema = ln.Schema(
        [feature_datetime, feature_date], name="test_schema_date_datetime"
    ).save()
    test_sheet = ln.Record(name="TestSheet", is_type=True).save()
    record = ln.Record(name="test_record", type=test_sheet).save()

    # pass values with Z suffix
    test_values = {
        "feature_datetime": "2024-01-01T12:00:00Z",
        "feature_date": "2025-01-17",
    }
    record.features.set_values(test_values)
    date_value = ln.models.RecordJson.get(record=record, feature=feature_date)
    # manually corrupt the value
    date_value.value = "2025-01-17T00:00:00.000Z"
    date_value.save()
    assert record.features.get_values() == {
        "feature_datetime": pd.Timestamp("2024-01-01 12:00:00", tz="UTC"),
        "feature_date": date(2025, 1, 17),
    }
    record.schema = schema
    record.save()

    df = test_sheet.to_dataframe()
    result = df.to_dict(orient="records")[0]
    # because in a dataframe we'll hit pandera and pandera expects naive
    # timestamps, to_dataframe() converts to naive by removing timezone info
    assert result["feature_datetime"] == pd.Timestamp("2024-01-01 12:00:00")
    assert result["feature_date"] == date(2025, 1, 17)

    record.delete(permanent=True)
    test_sheet.delete(permanent=True)
    schema.delete(permanent=True)
    feature_datetime.delete(permanent=True)
    feature_date.delete(permanent=True)


@pytest.mark.parametrize(
    ("dtype", "timestamp", "expected_dtype"),
    [
        (
            "datetime64[ns, UTC]",
            datetime(2024, 1, 1, 12, 0, 0, tzinfo=UTC),
            "datetime64[ns, UTC]",
        ),
        ("datetime64[us]", datetime(2024, 1, 1, 12, 0, 0), "datetime64[us]"),
    ],
)
def test_timezone_aware_datetime_feature(dtype, timestamp, expected_dtype):
    slug = dtype.replace("[", "").replace("]", "").replace(", ", "-")
    feature = ln.Feature(name=f"feature_datetime_{slug}", dtype=dtype).save()
    schema = ln.Schema([feature], name=f"test_schema_datetime_{slug}").save()
    sheet = ln.Record(
        name=f"TestSheetDatetime{slug}", is_type=True, schema=schema
    ).save()
    record = ln.Record(
        name=f"test_record_datetime_{slug}",
        type=sheet,
        features={feature.name: timestamp},
    ).save()
    assert record.features.get_values() == {feature.name: timestamp}

    df = sheet.to_dataframe()
    assert str(df[feature.name].dtype) == expected_dtype
    assert df.to_dict(orient="records")[0][feature.name] == pd.Timestamp(timestamp)

    record.delete(permanent=True)
    sheet.delete(permanent=True)
    schema.delete(permanent=True)
    feature.delete(permanent=True)


def test_only_list_type_features_and_field_qualifiers():
    # this test is necessary because the logic for adding link tables
    # to the query previously only fired when a non-list cat feature of the same type was present
    feature_cell_lines = ln.Feature(
        name="feature_cell_lines", dtype=list[bt.CellLine]
    ).save()
    feature_list_ontology_id = ln.Feature(
        name="feature_list_ontology_id", dtype=list[bt.Tissue.ontology_id]
    ).save()
    schema = ln.Schema(
        [feature_cell_lines, feature_list_ontology_id], name="test_schema2"
    ).save()
    # create a feature with the same name to test robustness w.r.t. to this
    feature_type = ln.Feature(name="FeatureTypeX", is_type=True).save()
    feature_cell_lines_duplicate = ln.Feature(
        name="feature_cell_lines", dtype=bt.CellLine, type=feature_type
    ).save()

    test_sheet = ln.Record(name="TestSheet", is_type=True, schema=schema).save()
    hek293 = bt.CellLine.from_source(name="HEK293").save()
    a549 = bt.CellLine.from_source(name="A-549").save()
    uberon2369 = bt.Tissue.from_source(ontology_id="UBERON:0002369").save()
    uberon5172 = bt.Tissue.from_source(ontology_id="UBERON:0005172").save()

    test_values = {
        "feature_cell_lines": ["HEK293", "A-549"],
        "feature_list_ontology_id": ["UBERON:0002369", "UBERON:0005172"],
    }

    record = ln.Record(name="test_record", features=test_values).save()
    record.type = test_sheet
    record.save()
    assert record.features.get_values() == test_values

    df = test_sheet.to_dataframe()
    result = df.to_dict(orient="records")[0]
    assert isinstance(result["feature_cell_lines"], list)
    assert isinstance(result["feature_list_ontology_id"], list)
    assert set(result["feature_cell_lines"]) == {"HEK293", "A-549"}
    assert set(result["feature_list_ontology_id"]) == {
        "UBERON:0002369",
        "UBERON:0005172",
    }

    # add another record
    test_values2 = {
        "feature_cell_lines": ["HEK293"],
        "feature_list_ontology_id": ["UBERON:0005172"],
    }
    record2 = ln.Record(name="test_record2", features=test_values2).save()
    record2.type = test_sheet
    record2.save()

    # trigger validation of the case that has two and a single record
    # this tests type casting in list-like values
    artifact = test_sheet.to_artifact()
    assert (
        len(artifact.schemas.first().members) == 2
    )  # this requires top most match filtering during validation

    record.delete(permanent=True)
    record2.delete(permanent=True)
    test_sheet.delete(permanent=True)
    inferred_schema = artifact.schemas.first()
    artifact.delete(permanent=True)
    inferred_schema.delete(permanent=True)
    schema.delete(permanent=True)
    feature_cell_lines.delete(permanent=True)
    feature_cell_lines_duplicate.delete(permanent=True)
    feature_type.delete(permanent=True)
    hek293.delete(permanent=True)
    a549.delete(permanent=True)
    uberon2369.delete(permanent=True)
    uberon5172.delete(permanent=True)


def test_record_feature_predicate_query(ccaplog):
    age = ln.Feature(name="pred_record_age", dtype=int).save()
    record_type = ln.Record(name="PredRecordType", is_type=True).save()
    record_a = ln.Record(name="pred_record_a", type=record_type).save()
    record_b = ln.Record(name="pred_record_b", type=record_type).save()
    record_c = ln.Record(name="pred_record_c", type=record_type).save()
    record_a.features.set_values({"pred_record_age": 42})
    record_b.features.set_values({"pred_record_age": 10})

    assert ln.Record.filter(age > 40).one() == record_a
    assert ln.Record.filter(age <= 10).one() == record_b
    neq_results = ln.Record.filter(age != 42)
    assert record_b in neq_results
    assert record_a not in neq_results

    assert record_a in ln.Record.filter(age.is_null(False))
    assert record_b in ln.Record.filter(age.is_null(False))
    assert record_c not in ln.Record.filter(age.is_null(False))
    assert record_c in ln.Record.filter(age.is_null())
    assert record_a not in ln.Record.filter(age.is_null())
    assert record_b not in ln.Record.filter(age.is_null())

    # Reuse the same records to check ordering after values have changed.
    record_a.features.set_values({age: 2})
    subset = ln.Record.filter(type=record_type)
    ascending = (
        [record_b, record_a]
        if connections[subset.db].vendor == "sqlite"
        else [record_a, record_b]
    )
    assert list(subset.order_by(age)) == ascending
    assert list(subset.order_by(-age)) == list(reversed(ascending))
    assert list(subset.filter(age > 5).order_by(age)) == [record_b]
    frame = subset.order_by(age).to_dataframe(include="features", limit=None)
    assert "falling back to generic Record queryset export" not in ccaplog.text
    assert frame.index.tolist() == [record.id for record in ascending]
    assert frame.loc[record_a.id, age.name] == 2

    if connections[subset.db].vendor == "postgresql":
        stored_null = ln.Record(name="pred_record_json_null", type=record_type).save()
        try:
            ln.models.RecordJson.objects.create(
                record=stored_null,
                feature=age,
                value=Value(None, output_field=JSONField()),
            )
            assert list(subset.order_by(age)) == [stored_null, *ascending]
            assert list(subset.order_by(-age)) == [*reversed(ascending), stored_null]
            assert list(subset.filter(age < 1).order_by(age)) == [stored_null]
            assert list(subset.filter(age.is_null()).order_by(age)) == []
            assert list(subset.filter(age.is_null(False)).order_by(age)) == [
                stored_null,
                *ascending,
            ]
        finally:
            stored_null.delete(permanent=True)

    record_a.delete(permanent=True)
    record_b.delete(permanent=True)
    record_c.delete(permanent=True)
    record_type.delete(permanent=True)
    age.delete(permanent=True)


def test_record_features_accept_feature_object_keys():
    feature_score = ln.Feature(name="record_feature_object_score", dtype=int).save()
    feature_tag = ln.Feature(
        name="record_feature_object_tag", dtype=str, regex="[a-z]+"
    ).save()
    record = ln.Record(name="record_feature_object_test").save()

    record.features.set_values({feature_score: 7, "record_feature_object_tag": "a"})
    record.features.add_values({feature_score: None, "record_feature_object_tag": None})
    assert record.features.get_values() == {
        "record_feature_object_score": 7,
        "record_feature_object_tag": "a",
    }

    # set_values should also accept Feature objects as dictionary keys.
    record.features.set_values({feature_tag: "b"})
    assert record.features.get_values() == {"record_feature_object_tag": "b"}

    expected_error = (
        "Cannot use add_values() for to-one features on a Record: "
        f"{[feature_score.name]}. Use set_values() to replace all feature annotations."
    )
    for feature_key in (feature_score, feature_score.name):
        with pytest.raises(ln.errors.ValidationError) as error:
            record.features.add_values({feature_key: 9})
        assert str(error.value) == expected_error
        assert record.features.get_values() == {"record_feature_object_tag": "b"}

    current_values = record.features.get_values()
    current_values[feature_score] = 9
    record.features.set_values(current_values)
    assert record.features.get_values() == {
        "record_feature_object_score": 9,
        "record_feature_object_tag": "b",
    }

    # remove_values supports dictionary inputs with Feature keys.
    record.features.remove_values({feature_score: 9, feature_tag: None})
    assert record.features.get_values() == {}

    # test empty dict input
    record.features.set_values({feature_score: 9, feature_tag: "b"})
    assert record.features.get_values() == {
        "record_feature_object_score": 9,
        "record_feature_object_tag": "b",
    }
    # An empty dictionary adds nothing and preserves existing annotations.
    record.features.add_values({})
    assert ln.Record.get(id=record.id).features.get_values() == {
        "record_feature_object_score": 9,
        "record_feature_object_tag": "b",
    }
    # An empty dictionary clears all existing feature annotations.
    record.features.set_values({})
    assert ln.Record.get(id=record.id).features.get_values() == {}

    # update_values replaces only the supplied features and preserves the rest.
    feature_numbers = ln.Feature(
        name="record_feature_object_numbers", dtype=list[int]
    ).save()
    record.features.set_values({feature_score: 1, feature_tag: "keep"})
    record.features.update_values({feature_score: 2, feature_numbers: [3]})
    assert record.features.get_values() == {
        "record_feature_object_score": 2,
        "record_feature_object_tag": "keep",
        "record_feature_object_numbers": [3],
    }
    record.features.update_values({})
    with pytest.raises(ln.errors.ValidationError, match="regex"):
        record.features.update_values({feature_tag: "keep!"})
    assert record.features.get_values()["record_feature_object_tag"] == "keep"
    record.features.update_values({feature_score: None, feature_numbers: []})
    assert record.features.get_values() == {
        "record_feature_object_tag": "keep",
    }

    record.delete(permanent=True)
    feature_score.delete(permanent=True)
    feature_tag.delete(permanent=True)
    feature_numbers.delete(permanent=True)


def test_update_values_accepts_empty_lists():
    value_type = ln.Record(name="empty-list-type", is_type=True).save()
    label = ln.Record(name="empty-list-label", type=value_type).save()
    categories = ln.Feature(name="empty_cat_list", dtype=list[value_type]).save()
    numbers = ln.Feature(name="empty_int_list", dtype=list[int]).save()
    record = ln.Record(name="empty-list-record").save()
    try:
        record.features.set_values({categories: [label], numbers: [1]})
        record.features.update_values({categories: [], numbers: []})
        values = record.features.get_values()
        assert categories.name not in values
        assert numbers.name not in values
    finally:
        record.delete(permanent=True)
        label.delete(permanent=True)
        value_type.delete(permanent=True)
        categories.delete(permanent=True)
        numbers.delete(permanent=True)


def test_update_values_validates_inherited_schema_state():
    # An inherited schema reads every member before replacing the supplied keys.
    from lamindb.base.dtypes import is_iterable_of_sqlrecord

    assert is_iterable_of_sqlrecord([]) is False
    assert is_iterable_of_sqlrecord(()) is False

    index = ln.Feature(name="update_cov_index", dtype=str).save()
    score = ln.Feature(name="update_cov_score", dtype=int).save()
    note = ln.Feature(
        name="update_cov_note", dtype=str, values_through="description"
    ).save()
    reference = ln.Feature(
        name="update_cov_reference", dtype=str, values_through="reference"
    ).save()
    when = ln.Feature(name="update_cov_when", dtype=datetime).save()
    day = ln.Feature(name="update_cov_day", dtype=date).save()
    tag = ln.Feature(name="update_cov_tag", dtype=str).save()
    unused = ln.Feature(name="update_cov_unused", dtype=float).save()
    label_type = ln.Record(name="update-cov-label-type", is_type=True).save()
    label = ln.Record(name="update-cov-label", type=label_type).save()
    labels = ln.Feature(name="update_cov_labels", dtype=label_type).save()
    missing_labels = ln.Feature(
        name="update_cov_missing_labels", dtype=list[label_type]
    ).save()
    author = ln.Feature(name="update_cov_author", dtype=ln.Record).save()
    books = ln.Feature(
        name="update_cov_books", dtype=list[ln.Record], values_through=author
    ).save()
    schema = ln.Schema(
        features=[
            score,
            note.with_config(optional=True),
            reference.with_config(optional=True),
            when.with_config(optional=True),
            day.with_config(optional=True),
            tag.with_config(optional=True),
            unused.with_config(optional=True),
            labels.with_config(optional=True),
            missing_labels.with_config(optional=True),
            books.with_config(optional=True),
        ],
        index=index,
        name="update-cov-schema",
    ).save()
    sheet = ln.Record(name="update-cov-sheet", is_type=True, schema=schema).save()
    record = ln.Record(
        type=sheet,
        description="keep this note",
        features={
            index: "COV-1",
            score: 1,
            when: datetime(2024, 1, 2, 3, 4, 5),
            day: date(2024, 1, 2),
            tag: "keep",
            labels: label,
        },
    ).save()
    book_1 = ln.Record(name="update-cov-book-1").save()
    book_2 = ln.Record(name="update-cov-book-2").save()
    book_1.features.set_values({author: record})
    book_2.features.set_values({author: record})
    try:
        record.features.update_values({score: 2, tag: None, books: None})
        values = record.features.get_values()
        assert values[index.name] == "COV-1"
        assert values[score.name] == 2
        assert values[note.name] == "keep this note"
        assert values[when.name] == datetime(2024, 1, 2, 3, 4, 5)
        assert values[day.name] == date(2024, 1, 2)
        assert values[labels.name] == label.name
        assert tag.name not in values
        assert values[books.name] == []
        assert reference.name not in values
        assert ln.models.RecordRecord.filter(feature=author, value=record).count() == 0
    finally:
        book_1.delete(permanent=True)
        book_2.delete(permanent=True)
        record.delete(permanent=True)
        sheet.delete(permanent=True)
        schema.delete(permanent=True)
        label.delete(permanent=True)
        label_type.delete(permanent=True)
        for feature in (
            books,
            author,
            missing_labels,
            labels,
            unused,
            tag,
            day,
            when,
            reference,
            note,
            score,
            index,
        ):
            feature.delete(permanent=True)


@pytest.mark.parametrize("method", ["add_values", "set_values"])
@pytest.mark.parametrize("inherited_schema", [False, True])
def test_record_empty_feature_values_respect_schema(method, inherited_schema):
    feature = ln.Feature(name="empty_values_required", dtype="list[int]").save()
    schema = ln.Schema([feature]).save()
    record_type = ln.Record(
        name="empty-values-type", is_type=True, schema=schema
    ).save()
    # A typed record has to satisfy required features when it joins the frame.
    # The empty-dictionary check below starts from a record that already does.
    record_kwargs = {"name": "empty-values-record"}
    if inherited_schema:
        record_kwargs["type"] = record_type
        record_kwargs["features"] = {feature: [1, 2]}
    record = ln.Record(**record_kwargs).save()
    kwargs = {} if inherited_schema else {"schema": schema}
    try:
        record.features.set_values({feature: [1, 2]}, **kwargs)
        with pytest.raises(ln.errors.ValidationError, match="COLUMN_NOT_IN_DATAFRAME"):
            getattr(record.features, method)({}, **kwargs)
        assert ln.Record.get(id=record.id).features.get_values() == {
            feature.name: [1, 2]
        }
    finally:
        record.delete(permanent=True)
        record_type.delete(permanent=True)
        schema.delete(permanent=True)
        feature.delete(permanent=True)


def _feature_name_lookup(queries) -> bool:
    """Whether a query resolves features by name rather than by the passed object."""
    return any('"lamindb_feature"."name" IN' in query["sql"] for query in queries)


def test_set_values_feature_objects_skip_name_lookup():
    from django.db import connection
    from django.test.utils import CaptureQueriesContext

    feature = ln.Feature(name="set_values_skip_lookup", dtype=float).save()
    record = ln.Record(name="set-values-skip-lookup").save()
    other_type = ln.Record(name="ordered_string_other_type", is_type=True).save()
    other_first = ln.Record(name="ordered_string_first", type=other_type).save()
    other_second = ln.Record(name="ordered_string_second", type=other_type).save()
    record_type = ln.Record(name="ordered_string_values_type", is_type=True).save()
    first = ln.Record(name="ordered_string_first", type=record_type).save()
    second = ln.Record(name="ordered_string_second", type=record_type).save()
    categories = ln.Feature(
        name="ordered_string_values", dtype=list[record_type]
    ).save()
    index = ln.Feature(name="ordered_string_index", dtype=str).save()
    schema = ln.Schema([categories], index=index).save()
    sheet = ln.Record(name="ordered_string_sheet", is_type=True, schema=schema).save()
    try:
        with CaptureQueriesContext(connection) as feature_keys:
            record.features.set_values({feature: 1.5})
        assert not _feature_name_lookup(feature_keys.captured_queries)
        assert record.features.get_values()[feature.name] == 1.5

        with CaptureQueriesContext(connection) as string_keys:
            record.features.set_values({feature.name: 2.5})
        assert _feature_name_lookup(string_keys.captured_queries)
        assert record.features.get_values()[feature.name] == 2.5

        # Same-name records outside the dtype must not be linked or cause ambiguity.
        for update_values in (record.features.set_values, record.features.add_values):
            with CaptureQueriesContext(connection) as queries:
                update_values({categories: [second.name, first.name]})
            # Curation resolves the records once; persistence must reuse them.
            record_lookups = [
                query["sql"]
                for query in queries.captured_queries
                if '"lamindb_record"."name" IN' in query["sql"]
            ]
            assert len(record_lookups) == 1, record_lookups
            assert {value.uid for value in record.features[categories.name]} == {
                first.uid,
                second.uid,
            }
            assert record.features.get_values()[categories.name] == [
                second.name,
                first.name,
            ]

        # Indexed validation can return all old links when replacing only a subset.
        record.features.set_values(
            {index: record.name, categories: [second, first]}, schema=schema
        )
        record.type = sheet
        record.save()
        record.features.update_values({categories: [first.name]})
        assert record.features[categories.name] == first
        assert record.features.get_values()[categories.name] == [first.name]
    finally:
        record.delete(permanent=True)
        sheet.delete(permanent=True)
        schema.delete(permanent=True)
        index.delete(permanent=True)
        feature.delete(permanent=True)
        categories.delete(permanent=True)
        second.delete(permanent=True)
        first.delete(permanent=True)
        record_type.delete(permanent=True)
        other_second.delete(permanent=True)
        other_first.delete(permanent=True)
        other_type.delete(permanent=True)


@pytest.mark.parametrize("optionality", ["required", "optional", "minimal_set_false"])
def test_record_construction_reuses_warm_schema_members(optionality):
    from django.db import connection
    from django.test.utils import CaptureQueriesContext

    index = ln.Feature(name="warm_cache_id", dtype=str).save()
    feature = ln.Feature(name="warm_cache_value", dtype=float, nullable=True).save()
    configured = (
        feature.with_config(optional=True) if optionality == "optional" else feature
    )
    schema = ln.Schema(
        [configured], index=index, minimal_set=optionality != "minimal_set_false"
    ).save()
    frame = ln.Record(name="WarmCacheFrame", schema=schema).save()
    try:
        ln.Record(type=frame, features={index: "first", feature: 1.0})
        with CaptureQueriesContext(connection) as queries:
            ln.Record(type=frame, features={index: "second", feature: 2.0})
        member_queries = [
            query["sql"]
            for query in queries
            if 'FROM "lamindb_schemafeature"' in query["sql"]
        ]
        assert not member_queries

        batch = ln.Record.from_dataframe(
            pd.DataFrame({index.name: ["third"], feature.name: [3.0]}), type=frame
        )
        with CaptureQueriesContext(connection) as queries:
            assert len(batch._build_records()) == 1
        assert len(queries) == 0, [query["sql"] for query in queries]
    finally:
        frame.delete(permanent=True)
        schema.delete(permanent=True)
        index.delete(permanent=True)
        feature.delete(permanent=True)


@pytest.mark.parametrize("optionality", ["required", "optional", "minimal_set_false"])
def test_from_dataframe_save_query_count_is_not_n_plus_one(optionality):
    """Query count must stay O(1) — not grow with row count — when saving a batch."""
    from django.db import connection
    from django.test.utils import CaptureQueriesContext

    id_feat = ln.Feature(name="qcount-id", dtype=str).save()
    val_feat = ln.Feature(name="qcount-val", dtype=str, nullable=True).save()
    configured = (
        val_feat.with_config(optional=True) if optionality == "optional" else val_feat
    )
    schema = ln.Schema(
        [configured],
        index=id_feat,
        name="qcount-schema",
        minimal_set=optionality != "minimal_set_false",
    ).save()
    sheet = ln.Record(name="qcount-sheet", is_type=True, schema=schema).save()

    def make_df(n: int) -> pd.DataFrame:
        return pd.DataFrame(
            {"qcount-val": [f"v{i}" for i in range(n)]},
            index=pd.Index([f"id{i}" for i in range(n)], name="qcount-id"),
        )

    with CaptureQueriesContext(connection) as ctx_10:
        saved_10 = ln.Record.from_dataframe(make_df(10), type=sheet).save()
    q_10 = len(ctx_10.captured_queries)

    with CaptureQueriesContext(connection) as ctx_100:
        saved_100 = ln.Record.from_dataframe(make_df(100), type=sheet).save()
    q_100 = len(ctx_100.captured_queries)

    # Allow a small constant tolerance for Django bulk_create batching differences.
    # A true N+1 would produce ~10x more queries for 10x more rows.
    assert abs(q_100 - q_10) <= 5, (
        f"N+1 query regression: 10 rows fired {q_10} queries, "
        f"100 rows fired {q_100} queries — count must not grow with row count"
    )

    for r in saved_10 + saved_100:
        r.delete(permanent=True)
    sheet.delete(permanent=True)
    schema.delete(permanent=True)
    id_feat.delete(permanent=True)
    val_feat.delete(permanent=True)


def test_categorical_value_stored_as_json_raises_on_read():
    # A categorical (cat[...]) feature value belongs in a relational link table
    # such as RecordRecord, never in the JSON link table (RecordJson). If it ends
    # up in RecordJson -- e.g. by bypassing the validated API as could happen when
    # validation fails -- reading the record must surface the invalid entry loudly
    # instead of silently displaying it (which is what the Hub UI hides).
    from lamindb.models.record import RecordJson

    species_type = ln.Record(name="SpeciesTypeForJsonGuard", is_type=True).save()
    human = ln.Record(name="HumanForJsonGuard", type=species_type).save()
    species = ln.Feature(name="species_json_guard", dtype=species_type).save()
    assert species.dtype_as_str.startswith("cat[Record[")

    sample = ln.Record(name="SampleForJsonGuard").save()

    # bypass the validated API: write the categorical value straight into the JSON
    # link table as a bare string, the way the reported corruption was created
    RecordJson(record=sample, feature=species, value="HumanForJsonGuard").save()

    expected_error = (
        "invalid entry for feature 'species_json_guard': it has the categorical "
        "dtype 'cat[Record[SpeciesTypeForJsonGuard]]', so its value must be stored "
        "as a relational link (in a link table such as RecordRecord), but the value "
        "'HumanForJsonGuard' was found stored as raw JSON in the RecordJson link "
        "table. This typically happens when a value is written without going through "
        "the validated API. Fix it by re-writing the value via the validated API, "
        "e.g.\n    record.features.set_values({'species_json_guard': <value>})"
    )

    # validation-on-read: get_values() must raise rather than return the bad value
    with pytest.raises(ln.errors.ValidationError) as exc_info:
        sample.features.get_values()
    assert str(exc_info.value) == expected_error

    # describe() reads the same path and must also raise the same error
    with pytest.raises(ln.errors.ValidationError) as exc_info:
        sample.describe(return_str=True)
    assert str(exc_info.value) == expected_error

    sample.delete(permanent=True)
    species.delete(permanent=True)
    human.delete(permanent=True)
    species_type.delete(permanent=True)


def test_sqlrecord_type_mismatch_raises_validation_error():
    """Reject wrong-type records and ambiguous names within a declared type."""
    type_a = ln.Record(name="TypeA_mismatch", is_type=True).save()
    type_b = ln.Record(name="TypeB_mismatch", is_type=True).save()
    record_b = ln.Record(name="record_b_mismatch", type=type_b).save()
    feature = ln.Feature(name="feature_mismatch", dtype=type_a).save()
    sample = ln.Record(name="sample_mismatch").save()

    # single SQLRecord of wrong type → ValidationError
    with pytest.raises(
        ln.errors.ValidationError, match="Expected a record of type 'TypeA_mismatch'"
    ):
        sample.features.set_values({feature: record_b})

    # list of SQLRecords containing a wrong-type record → ValidationError
    record_a = ln.Record(name="record_a_mismatch", type=type_a).save()
    with pytest.raises(
        ln.errors.ValidationError, match="Expected a record of type 'TypeA_mismatch'"
    ):
        sample.features.set_values({feature: [record_a, record_b]})

    # An unsaved record has no primary key, so it cannot be resolved through a sheet.
    unsaved_b = ln.Record(name="unsaved_b_mismatch", type=type_b)
    mismatch_schema = ln.Schema([feature], name="mismatch_schema").save()
    with pytest.raises(
        ln.errors.ValidationError, match="Expected a record of type 'TypeA_mismatch'"
    ):
        sample.features.set_values({feature: [unsaved_b]}, schema=mismatch_schema)

    # Registries without query_<registry>s cannot match a record under a subtype.
    from lamindb.curators.core import _sqlrecord_matches_feature_type

    assert not _sqlrecord_matches_feature_type(
        record_b, ln.User.get(id=ln.setup.settings.user.id)
    )

    # Sibling types can share names, making a string ambiguous under their parent.
    parent_type = ln.Record(name="TypeParent_mismatch", is_type=True).save()
    type_a.type = parent_type
    type_a.save()
    type_b.type = parent_type
    type_b.save()
    feature_many = ln.Feature(
        name="feature_many_mismatch", dtype=list[parent_type]
    ).save()
    inherited_schema = ln.Schema([feature_many]).save()
    sample_type = ln.Record(
        name="SampleType_mismatch", is_type=True, schema=inherited_schema
    ).save()
    sample.features.set_values({feature_many: [record_a]})
    sample.type = sample_type
    sample.save()
    try:
        record_b.name = record_a.name
        record_b.save()
        with pytest.raises(
            ln.errors.ValidationError, match="(?i)ambig.*object"
        ) as error:
            sample.features.set_values({feature_many: [record_a.name]})
        assert feature_many.name in str(error.value)
        assert record_a.name in str(error.value)
        assert sample.features[feature_many.name] == record_a
        sample.features.set_values({feature_many: [record_a]})
        assert sample.features[feature_many.name] == record_a

        with pytest.raises(
            ln.errors.ValidationError, match="(?i)ambig.*object"
        ) as error:
            sample.features.add_values({feature_many: [record_a.name]})
        assert feature_many.name in str(error.value)
        assert record_a.name in str(error.value)
        assert sample.features[feature_many.name] == record_a
        sample.features.add_values({feature_many: [record_a]})
        assert sample.features[feature_many.name] == record_a
    finally:
        sample.delete(permanent=True)
        sample_type.delete(permanent=True)
        inherited_schema.delete(permanent=True)
        feature_many.delete(permanent=True)
        record_a.delete(permanent=True)
        record_b.delete(permanent=True)
        mismatch_schema.delete(permanent=True)
        feature.delete(permanent=True)
        type_a.delete(permanent=True)
        type_b.delete(permanent=True)
        parent_type.delete(permanent=True)


@pytest.mark.parametrize("method", ["set_values", "add_values", "update_values"])
def test_record_features_validate_dtype_without_schema(method):
    feature = ln.Feature(name=f"{method}_no_schema_numbers", dtype="list[int]").save()
    record = ln.Record(name=f"{method}-no-schema").save()
    try:
        update_values = getattr(record.features, method)
        update_values({feature: [1, 2]})

        with pytest.raises(ln.errors.ValidationError):
            update_values({feature: ["wrong"]})

        assert record.features.get_values() == {feature.name: [1, 2]}
    finally:
        record.delete(permanent=True)
        feature.delete(permanent=True)


@pytest.mark.parametrize("method", ["set_values", "add_values", "update_values"])
def test_record_features_validate_record_dtype_without_schema(method):
    expected_type = ln.Record(name=f"{method}_expected_type", is_type=True).save()
    other_type = ln.Record(name=f"{method}_other_type", is_type=True).save()
    valid_value = ln.Record(name=f"{method}_valid_value", type=expected_type).save()
    invalid_value = ln.Record(name=f"{method}_invalid_value", type=other_type).save()
    feature = ln.Feature(
        name=f"{method}_no_schema_records", dtype=list[expected_type]
    ).save()
    record = ln.Record(name=f"{method}-record-dtype-no-schema").save()
    try:
        update_values = getattr(record.features, method)
        update_values({feature: [valid_value]})

        with pytest.raises(
            ln.errors.ValidationError,
            match=f"Expected a record of type '{expected_type.name}'",
        ):
            update_values({feature: [valid_value, invalid_value]})

        assert record.features.get_values() == {feature.name: [valid_value.name]}
    finally:
        record.delete(permanent=True)
        feature.delete(permanent=True)
        valid_value.delete(permanent=True)
        invalid_value.delete(permanent=True)
        expected_type.delete(permanent=True)
        other_type.delete(permanent=True)


def test_set_values_accepts_user_records_for_user_dtype():
    user_feature = ln.Feature(
        name="feature_user_record_input", dtype=list[ln.User]
    ).save()
    schema = ln.Schema([user_feature], name="schema_user_record_input").save()
    record_type = ln.Record(
        name="RecordTypeUserRecordInput",
        is_type=True,
        schema=schema,
    ).save()
    current_user = ln.User.get(id=ln.setup.settings.user.id)
    record = ln.Record(
        name="record_user_record_input",
        type=record_type,
        features={user_feature: [current_user]},
    ).save()

    record.features.set_values({user_feature: [current_user]})

    links = ln.models.RecordUser.filter(record=record, feature=user_feature)
    assert links.count() == 1
    assert links.one().value_id == current_user.id

    record.delete(permanent=True)
    record_type.delete(permanent=True)
    schema.delete(permanent=True)
    user_feature.delete(permanent=True)


def test_set_values_with_duplicate_feature_names_does_not_crash_remove_phase():
    duplicate_type = ln.Feature(name="dup_feature_scope", is_type=True).save()
    global_feature = ln.Feature(name="dup_feature_value", dtype=str).save()
    typed_feature = ln.Feature(
        name="dup_feature_value", dtype=str, type=duplicate_type
    ).save()
    record = ln.Record(name="dup_feature_record").save()

    record.features.set_values({typed_feature: "first"})
    record.features.set_values({typed_feature: "second"})

    assert record.features.get_values() == {"dup_feature_value": "second"}
    assert record.features["dup_feature_value"] == "second"

    record.delete(permanent=True)
    typed_feature.delete(permanent=True)
    global_feature.delete(permanent=True)
    duplicate_type.delete(permanent=True)


def test_record_features_getitem_missing_and_empty_values():
    missing_feature_name = "record-feature-getitem-missing"
    existing_feature = ln.Feature(name="record-feature-getitem-empty", dtype=str).save()
    record = ln.Record(name="record-feature-getitem-empty-record").save()

    with pytest.raises(
        ln.errors.ValidationError,
        match=f"Feature with name {missing_feature_name} not found",
    ):
        record.features[missing_feature_name]

    assert record.features["record-feature-getitem-empty"] == {}

    record.delete(permanent=True)
    existing_feature.delete(permanent=True)


def test_feature_rejects_builtin_scalar_for_record_dtype():
    """Assigning a raw int/str to a cat[Record[...]] feature.

    Counterpart to the wrong-record-type case: instead of a record of the
    wrong type, we hand the record-typed ``foo`` feature a plain builtin
    scalar (an int, then a str). lamindb treats the scalar as a *name lookup*
    into the feature's record type; since no record has that name, it raises
    ValidationError. (A wrong-typed record slips through precisely because it
    *is* a real record to link to.)
    """
    foo_type = ln.Record(name="FooType", is_type=True).save()
    foo_feature = ln.Feature(name="foo", dtype=foo_type).save()
    schema = ln.Schema(name="foo_sheet_schema", features=[foo_feature]).save()
    sheet = ln.Record(name="FooSheet", is_type=True, schema=schema).save()

    # A raw int for a record-typed feature.
    with pytest.raises(
        ln.errors.ValidationError, match="not validated in feature 'foo'"
    ):
        ln.Record(name="row_int", type=sheet, features={"foo": 123}).save()

    # A raw str for a record-typed feature.
    with pytest.raises(
        ln.errors.ValidationError, match="not validated in feature 'foo'"
    ):
        ln.Record(name="row_str", type=sheet, features={"foo": "123"}).save()

    # cleanup — row_int / row_str are saved before the feature ValidationError fires,
    # so they must be deleted before sheet (which they reference via type_id).
    ln.Record.filter(type=sheet).delete(permanent=True)
    sheet.delete(permanent=True)
    schema.delete(permanent=True)
    foo_feature.delete(permanent=True)
    foo_type.delete(permanent=True)


@pytest.mark.parametrize(
    "explicit_key, is_list, missing_key",
    [
        (False, False, None),
        (False, True, None),
        (True, False, None),
        (True, True, None),
        (False, False, ""),
        (True, True, "  "),
    ],
)
def test_record_export_rejects_keyless_artifact(
    tmp_path, explicit_key, is_list, missing_key
):
    import ast

    from lamindb.errors import ValidationError

    dtype = ln.Artifact.key if explicit_key else ln.Artifact
    if is_list:
        dtype = list[dtype]
    feature = ln.Feature(name="export_files", dtype=dtype).save()
    uid_feature = ln.Feature(
        name="export_file_uids", dtype=list[ln.Artifact.uid]
    ).save()
    text_feature = ln.Feature(name="export_note", dtype=str).save()
    schema = ln.Schema(
        features=[
            feature.with_config(optional=True),
            uid_feature.with_config(optional=True),
            text_feature,
        ]
    ).save()
    sheet = ln.Record(name="keyless-export-sheet", is_type=True, schema=schema).save()
    artifacts = []
    for index in range(2):
        path = tmp_path / f"export-file-{index}"
        path.write_text(f"export content {index}")
        options = (
            {"key": missing_key, "description": "keyless export file"}
            if index
            else {"key": path.name}
        )
        artifacts.append(ln.Artifact(path, **options).save())
    keyed, keyless = artifacts
    for name, values in (
        ("keyed", [keyed]),
        ("keyless", [keyless]),
        ("mixed", artifacts),
        ("empty", []),
    ):
        if not is_list and name == "mixed":
            continue
        values_dict = {text_feature: name}
        if values:
            values_dict[feature] = values if is_list else values[0]
            values_dict[uid_feature] = values
        ln.Record(name=name, type=sheet, features=values_dict).save()
    exported = None
    try:
        connections.close_all()
        sheet = ln.Record.get(sheet.uid)
        bad_row = sheet.records.get(name="keyless")
        assert bad_row.values_artifact.filter(
            feature=feature, value_id=keyless.id
        ).exists()
        bad_row_ids = set(
            sheet.records.filter(name__in=["keyless", "mixed"]).values_list(
                "id", flat=True
            )
        )
        for export in (
            lambda: sheet.to_dataframe(is_run_input=False),
            lambda: sheet.records.to_dataframe(features=[feature.name]),
            lambda: sheet.to_artifact(key="keyless-export.csv", is_run_input=False),
        ):
            with pytest.raises(ValidationError) as error:
                export()
            message = str(error.value)
            assert feature.name in message
            assert int(re.search(r"on row ID (\d+)\.", message).group(1)) in bad_row_ids
            assert f"Artifact ID {keyless.id} on row ID " in message
            assert "Artifact.key" in message
        safe = (
            sheet.records.filter(name__in=["keyed", "empty"])
            .to_dataframe(include="features", is_run_input=False)
            .set_index("__lamindb_record_name__")
        )
        assert safe.at["keyed", feature.name] == ([keyed.key] if is_list else keyed.key)
        assert pd.isna(safe.at["empty", feature.name])
        selected = sheet.to_dataframe(
            features=[uid_feature.name, text_feature.name], is_run_input=False
        ).set_index("__lamindb_record_name__")
        assert selected.at["keyless", uid_feature.name] == [keyless.uid]
        assert selected.at["keyless", text_feature.name] == "keyless"
        assert pd.isna(selected.at["empty", uid_feature.name])
        exported = sheet.to_artifact(
            key="keyless-uids.csv",
            features=[uid_feature.name, text_feature.name],
            is_run_input=False,
        )
        csv = pd.read_csv(
            ln.Artifact.get(exported.uid).path, keep_default_na=False
        ).set_index("__lamindb_record_name__")
        assert ast.literal_eval(csv.at["keyless", uid_feature.name]) == [keyless.uid]
        assert csv.at["empty", uid_feature.name] == ""
        ln.Artifact.objects.filter(id=keyless.id).update(branch_id=-1)
        filtered = sheet.to_dataframe(is_run_input=False).set_index(
            "__lamindb_record_name__"
        )
        assert pd.isna(filtered.at["keyless", feature.name])
        if is_list:
            assert filtered.at["mixed", feature.name] == [keyed.key]
    finally:
        if exported is not None:
            inferred_schemas = list(exported.schemas.all())
            exported.delete(permanent=True)
            for inferred_schema in inferred_schemas:
                if inferred_schema.id != schema.id:
                    inferred_schema.delete(permanent=True)
        ln.Record.filter(type=sheet).delete(permanent=True)
        sheet.delete(permanent=True)
        schema.delete(permanent=True)
        for item in (feature, uid_feature, text_feature):
            item.delete(permanent=True)
        for artifact in artifacts:
            artifact.delete(permanent=True)
