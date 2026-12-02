from __future__ import annotations

import os
from typing import TYPE_CHECKING, Any, Literal, get_args, overload

import pgtrigger
from django.conf import settings as django_settings
from django.db import models
from django.db.models import CASCADE, PROTECT
from lamindb_setup import logger

from lamindb.base.fields import (
    CharField,
    DateTimeField,
    ForeignKey,
    JSONField,
    TextField,
)
from lamindb.base.types import SQLRecordFieldName
from lamindb.base.utils import class_and_instance_method, deprecated, strict_classmethod
from lamindb.errors import FieldValidationError, InvalidArgument

from ..base.uids import base62_16
from ..errors import ValidationError
from .artifact import Artifact
from .can_curate import CanCurate
from .collection import Collection
from .feature import Feature, _normalize_feature_value, parse_dtype
from .has_parents import HasParents, _query_relatives
from .query_set import (
    QuerySet,
    encode_lamindb_fields_as_columns,
    get_default_branch_ids,
)
from .run import Run, TracksRun, TracksUpdates, User, current_run, current_user_id
from .sqlrecord import (
    UNSET,
    BaseSQLRecord,
    Branch,
    HasType,
    IsLink,
    Space,
    SQLRecord,
    _get_record_kwargs,
    pop_space_branch_kwargs,
)
from .transform import Transform
from .ulabel import ULabel

if TYPE_CHECKING:
    import builtins
    from collections.abc import Iterable
    from datetime import datetime

    import pandas as pd

    from lamindb.base.types import Unset

    from ._feature_manager import FeatureManager
    from .block import RecordBlock
    from .project import Project, RecordProject, RecordReference, Reference
    from .query_manager import RelatedManager
    from .query_set import SQLRecordList
    from .schema import Schema


# API walkthrough lives in docs/manage-records.md.
# test_record_docstring_examples covers that same flow.
IMPORTS_UID = "W3WdiFRZTvTJajNp"
SCHEMA_IMPORTS_UID = "DGZkj4yhGWMJE5fu"
ALLOWED_RECORD_FEATURE_FIELDS = set(get_args(SQLRecordFieldName))


def get_type_schema_index(record_type: Record | None) -> Feature | None:
    """Return the index feature for a record frame, if configured."""
    if record_type is None or not record_type.is_type:
        return None
    schema = record_type.schema
    if schema is None:
        return None
    return schema.index


def validate_record_sheet_index_feature(index_feature: Feature) -> None:
    """Ensure a record frame index feature can be stored on `Record.name`."""
    if index_feature.dtype_as_str != "str":
        raise ValueError(
            f"schema index feature '{index_feature.name}' must have dtype str "
            f"because it is stored on Record.name, not {index_feature.dtype_as_str!r}"
        )


def validate_record_type_schema_index(schema: Schema | None) -> None:
    if schema is None:
        return
    index_feature = schema.index
    if index_feature is not None:
        validate_record_sheet_index_feature(index_feature)


def _missing_feature_value(value: Any) -> bool:
    """Whether a stored annotation or index key is absent."""
    return _normalize_feature_value(value) is None


def _with_index_feature(
    features: list[Feature], index_feature: Feature | None
) -> list[Feature]:
    """Append the index feature when it is not already a schema member."""
    if index_feature is None or any(
        feature.uid == index_feature.uid for feature in features
    ):
        return features
    return [*features, index_feature]


def _schema_features(schema: Schema) -> tuple[Feature | None, list[Feature]]:
    """Index feature and schema members, fetched once per schema instance.

    ``schema.index`` queries ``Feature`` and ``schema.members`` queries the link
    table. Batch import checks one record per row. The cache is dropped when the
    index uid changes; adding a member on this same instance does not.
    """
    index_uid = schema._index_feature_uid
    cached = schema.__dict__.get("_type_check_features")
    if cached is not None and cached[0] == index_uid:
        return cached[1], cached[2]
    index_feature = schema.index
    features = _with_index_feature(list(schema.members), index_feature)
    schema._type_check_features = (index_uid, index_feature, features)
    return index_feature, features


def _required_schema_features(
    schema: Schema, features: list[Feature], index_feature: Feature | None
) -> list[Feature]:
    """Features a data record must already have to join this record frame.

    The index feature is the row key stored on ``Record.name``, so it stays
    required when ``minimal_set`` is false.
    """
    if schema.minimal_set:
        optional_uids = set(schema.optionals.get_uids())
        required = [feature for feature in features if feature.uid not in optional_uids]
    else:
        required = []
    return _with_index_feature(required, index_feature)


def _duplicate_feature_names(features: list[Feature]) -> list[str]:
    """Names used by more than one feature in this list."""
    counts: dict[str, int] = {}
    for feature in features:
        counts[feature.name] = counts.get(feature.name, 0) + 1
    return [name for name, count in counts.items() if count > 1]


def _record_type_assignment_label(record: Record) -> str:
    if record.name:
        return f"Record {record.name!r}"
    return f"Record uid={record.uid}"


def _overlay_values_through_features(
    record: Record, features: list[Feature], values_by_uid: dict[str, Any]
) -> None:
    """Fill schema features stored on record fields.

    Reverse ``values_through`` links are already included by ``get_values()``
    once a record is saved. Unsaved records have no primary key, so they have
    no reverse links yet.
    """
    features_by_uid = {feature.uid: feature for feature in features}
    for feature_uid, field_name in get_feature_record_field_mappings(features).items():
        feature = features_by_uid[feature_uid]
        if feature.uid in values_by_uid:
            continue
        value = _feature_value_from_mapped_record_field(record, feature, field_name)
        if not _missing_feature_value(value):
            values_by_uid[feature.uid] = value


def _assign_name_keyed_values(
    name_values: dict[str, Any],
    features_by_name: dict[str, Feature],
    values_by_uid: dict[str, Any],
    extra_by_name: dict[str, Any],
    *,
    allow_nulls: bool = True,
) -> None:
    """Apply values keyed by feature name.

    A name that belongs to a schema feature is stored on that feature. Any other
    name stays available for schema-level validation.

    Only explicit input nulls count as present keys. Empty reverse relations
    returned by `get_values()` represent absent stored links.
    """
    for name, value in name_values.items():
        value = _normalize_feature_value(value)
        feature = features_by_name.get(name)
        if not allow_nulls and _missing_feature_value(value):
            continue
        if feature is not None:
            values_by_uid[feature.uid] = value
        else:
            extra_by_name[name] = value


def _feature_values_for_type_assignment(
    record: Record,
    features: list[Feature],
    index_feature: Feature | None,
    schema: Schema,
) -> tuple[dict[str, Any], dict[str, Any]]:
    """Schema-feature values keyed by uid, plus other values keyed by name.

    Feature names on a record frame are unique. Callers pass `Feature` objects
    through `_features`. String keys and `get_values()` use the schema
    identifier.
    """
    from lamindb.curators.core import feature_identifier

    features_by_name = {
        feature_identifier(feature, schema): feature for feature in features
    }
    values_by_uid: dict[str, Any] = {}
    extra_by_name: dict[str, Any] = {}
    state = getattr(record, "_state", None)
    saved = (
        state is not None
        and not state.adding
        and getattr(record, "pk", None) is not None
    )
    if saved:
        _assign_name_keyed_values(
            record.features.get_values(),
            features_by_name,
            values_by_uid,
            extra_by_name,
            allow_nulls=False,
        )
    pending = getattr(record, "_features", None)
    if pending:
        named: dict[str, Any] = {}
        for key, value in pending.items():
            value = _normalize_feature_value(value)
            if isinstance(key, Feature):
                values_by_uid[key.uid] = value
            elif isinstance(key, str):
                named[key] = value
        if named:
            _assign_name_keyed_values(
                named,
                features_by_name,
                values_by_uid,
                extra_by_name,
            )
    if (
        index_feature is not None
        and index_feature.uid not in values_by_uid
        and record.name is not None
    ):
        values_by_uid[index_feature.uid] = index_value_from_record_name(
            record.name, index_feature
        )
    _overlay_values_through_features(record, features, values_by_uid)
    return values_by_uid, extra_by_name


def _assigns_stored_type(record: Record, record_type: Record | None) -> bool:
    """Whether ``record_type`` is the type already stored on this row.

    Queryset iteration assigns that object through ``__setattr__`` to fill the
    relation cache. That is not a new assignment.
    """
    if record_type is None or getattr(record._state, "adding", True):
        return False
    type_id = record.__dict__.get("type_id")
    type_pk = getattr(record_type, "pk", None)
    return type_id is not None and type_pk is not None and type_id == type_pk


def validate_data_record_type_assignment(
    record: Record, record_type: Record | None
) -> None:
    """Reject a data record joining a record frame it does not already satisfy.

    Blank rows fail when the schema has required features. Schemas with no
    required features, and record pages without a schema, are unchanged.
    """
    if record_type is None or not getattr(record_type, "is_type", False):
        return
    if getattr(record, "is_type", False):
        return
    schema = record_type.schema
    if schema is None:
        return
    index_feature, features = _schema_features(schema)
    label = _record_type_assignment_label(record)
    type_name = record_type.name
    duplicates = _duplicate_feature_names(features)
    if duplicates:
        rendered = ", ".join(repr(name) for name in duplicates)
        raise ValidationError(
            f"Cannot set type to {type_name!r} on {label}: "
            f"features {rendered} share a name"
        )
    values_by_uid, extra_by_name = _feature_values_for_type_assignment(
        record, features, index_feature, schema
    )
    missing = [
        feature
        for feature in _required_schema_features(schema, features, index_feature)
        if feature.uid not in values_by_uid
        or (
            index_feature is not None
            and feature.uid == index_feature.uid
            and _missing_feature_value(values_by_uid[feature.uid])
        )
    ]
    if missing:
        rendered = ", ".join(repr(feature.name) for feature in missing)
        raise ValidationError(
            f"Cannot set type to {type_name!r} on {label}: "
            f"missing required features {rendered}"
        )
    if (not values_by_uid and not extra_by_name) or getattr(
        record, "_skip_type_curator", False
    ):
        return
    from lamindb.curators.core import DictCurator, feature_identifier
    from lamindb.models._feature_manager import FeatureManager

    # User objects are stored by handle. set_values normalizes them before the
    # curator; do the same here so assignment accepts the same values.
    # Member order is the column order an ordered schema compares against.
    # Keys are the schema identifier, matching DictCurator.
    dictionary = {
        feature_identifier(feature, schema): values_by_uid[feature.uid]
        for feature in features
        if feature.uid in values_by_uid
    }
    dictionary.update(extra_by_name)
    FeatureManager._normalize_user_feature_values(features, dictionary, {}, schema)
    try:
        # An unsaved record still points at the default connection. The schema
        # may already live on another instance when the caller will save(using=...).
        schema_db = getattr(getattr(schema, "_state", None), "db", None)
        DictCurator(
            dictionary,
            schema,
            using=schema_db,
            members=features,
            index=index_feature,
        ).validate()
    except ValidationError as error:
        raise ValidationError(
            f"Cannot set type to {type_name!r} on {label}: {error}"
        ) from error


def coerce_index_value_to_record_name(value: Any, feature: Feature) -> str | None:
    """Convert an index feature value to a `Record.name` string."""
    import pandas as pd

    if value is None or (pd.api.types.is_scalar(value) and pd.isna(value)):
        return None
    if isinstance(value, str):
        return value
    raise TypeError(
        f"index feature '{feature.name}' value must be a string, not {type(value).__name__}"
    )


def index_value_from_record_name(name: str | None, feature: Feature) -> str | None:
    """Convert `Record.name` back to the index feature value."""
    return name


def apply_index_feature_to_record(
    record: Record,
    feature: Feature,
    value: Any,
) -> None:
    """Set `record.name` from an index feature value."""
    record.name = coerce_index_value_to_record_name(value, feature)


def persist_record_name(record: Record) -> None:
    """Persist `Record.name` without re-entering lazy `features` saving."""
    SQLRecord.save(record, update_fields=["name"])


def get_mappable_record_feature_fields() -> dict[str, models.Field]:
    """Record fields that can be targets for `Feature(..., values_through=...)`."""
    fields = {field.name: field for field in Record._meta.concrete_fields}
    return {
        name: fields[name]
        for name in sorted(ALLOWED_RECORD_FEATURE_FIELDS)
        if name in fields
    }


def validate_record_feature_field_mapping(feature: Feature, field_name: str) -> None:
    """Validate feature<->Record-field compatibility for `values_through` field mapping."""
    fields = get_mappable_record_feature_fields()
    if field_name not in fields:
        allowed = ", ".join(sorted(fields))
        raise ValueError(
            f"Unsupported feature field mapping '{field_name}'. "
            f"Allowed values are: {allowed}"
        )
    record_field = fields[field_name]
    dtype = feature.dtype_as_str or ""

    if isinstance(record_field, models.ForeignKey):
        parsed = parse_dtype(feature._dtype_str)
        if len(parsed) != 1 or parsed[0].get("list", False):
            raise ValueError(
                f"Feature(..., values_through='{field_name}') requires a "
                "non-list categorical dtype"
            )
        registry = parsed[0]["registry"]
        remote_model = record_field.remote_field.model
        if registry is not remote_model:
            raise ValueError(
                f"Feature(..., values_through='{field_name}') requires a categorical "
                f"dtype pointing to {remote_model.__name__}"
            )
    elif isinstance(record_field, models.DateTimeField):
        # created_at and updated_at are timezone-aware database timestamps.
        # Postgres stores microseconds. The dtype does not pin a resolution.
        from lamindb.base.dtypes import is_utc_datetime_dtype

        if not is_utc_datetime_dtype(dtype):
            raise ValueError(
                f"Feature(..., values_through='{field_name}') requires feature dtype "
                "'datetime[UTC]'"
            )
    elif isinstance(record_field, (models.CharField, models.TextField)):
        if dtype != "str":
            raise ValueError(
                f"Feature(..., values_through='{field_name}') requires feature dtype 'str'"
            )


def get_feature_sqlrecord_field(feature: Feature) -> str | None:
    """Return the SQLRecord field name configured on a feature, if any."""
    pending = getattr(feature, "_values_through_input", UNSET)
    if isinstance(pending, str):
        return pending
    if isinstance(feature._aux, dict):
        stored = feature._aux.get("sf")
        if isinstance(stored, str) and stored in ALLOWED_RECORD_FEATURE_FIELDS:
            return stored
    return None


def get_feature_values_through_source_uid(feature: Feature) -> str | None:
    """Return the source feature uid for a reverse `values_through` feature."""
    pending = getattr(feature, "_values_through_input", UNSET)
    if isinstance(pending, Feature):
        return pending.uid
    if isinstance(feature._aux, dict):
        source_uid = feature._aux.get("vf")
        if isinstance(source_uid, str):
            return source_uid
    return None


def get_feature_record_field_mappings(features: list[Feature]) -> dict[str, str]:
    """Return feature uid -> concrete Record field for field-mapped features."""
    mappings: dict[str, str] = {}
    for feature in features:
        field_name = get_feature_sqlrecord_field(feature)
        if field_name is not None:
            mappings[feature.uid] = field_name
    return mappings


def get_feature_values_through_uids(features: list[Feature]) -> dict[str, str]:
    """Return derived feature uid -> source feature uid."""
    values_feature_uids: dict[str, str] = {}
    for feature in features:
        source_uid = get_feature_values_through_source_uid(feature)
        if source_uid is not None:
            values_feature_uids[feature.uid] = source_uid
    return values_feature_uids


def load_values_through_features(*, using: str | None = None) -> list[Feature]:
    """Load features that store or read values through a Record field or relation."""
    features: list[Feature] = []
    queryset = (
        Feature.objects.using(using)
        .exclude(_aux=None)
        .only("id", "uid", "name", "_aux", "_dtype_str")
    )
    for feature in queryset:
        if get_feature_sqlrecord_field(feature) is not None:
            features.append(feature)
        elif get_feature_values_through_source_uid(feature) is not None:
            features.append(feature)
    return features


def _coerce_feature_value_for_record_field(
    value: Any, feature: Feature, record_field: models.Field
) -> Any:
    import pandas as pd

    if value is None or (pd.api.types.is_scalar(value) and pd.isna(value)):
        return None
    if isinstance(record_field, models.ForeignKey):
        remote_model = record_field.remote_field.model
        if isinstance(value, remote_model):
            if value._state.adding:
                raise ValidationError(f"Please save {value} before annotation.")
            return value
        parsed = parse_dtype(feature._dtype_str)
        field_str = parsed[0]["field_str"] if parsed else "name"
        if isinstance(value, str):
            matches = remote_model.filter(**{field_str: value})
            if matches.count() == 1:
                return matches.one()
            if matches.count() == 0:
                raise ValidationError(
                    f"No {remote_model.__name__} matches {field_str}={value!r} "
                    f"for feature '{feature.name}'"
                )
            raise ValidationError(
                f"Multiple {remote_model.__name__} records match {field_str}={value!r} "
                f"for feature '{feature.name}'"
            )
        raise TypeError(
            f"feature '{feature.name}' mapped to {record_field.name} expects a "
            f"{remote_model.__name__} record (or uniquely-resolving string), "
            f"not {type(value).__name__}"
        )
    if isinstance(record_field, models.DateTimeField):
        timestamp = pd.to_datetime(value, utc=True)
        return timestamp.to_pydatetime()
    return value


def _feature_value_from_mapped_record_field(
    record: Record, feature: Feature, field_name: str
) -> Any:
    from django.db.models.expressions import DatabaseDefault

    record_fields = get_mappable_record_feature_fields()
    record_field = record_fields.get(field_name)
    value = getattr(record, field_name)
    # DateTimeField(db_default=Now()) stays a sentinel until insert. It is not
    # a timestamp, and pandas would store it as object.
    if value is None or isinstance(value, DatabaseDefault):
        return None
    if isinstance(record_field, models.ForeignKey):
        parsed = parse_dtype(feature._dtype_str)
        field_str = parsed[0]["field_str"] if parsed else "name"
        return getattr(value, field_str)
    return value


def _reverse_values_through_link(
    feature: Feature,
) -> tuple[type[BaseSQLRecord], str, str] | None:
    """Return how a reverse `values_through` feature is stored.

    The tuple is `(link_model, host_field, label_attr)`.
    `host_field` is the link column holding the record on screen.
    `label_attr` is the related record, artifact, or run.

    Record links live on `RecordRecord` (`value` is the record on screen).
    Artifact and Run links live on the annotation link (`record` is the record
    on screen).
    """
    dtype_str = feature._dtype_str
    if not dtype_str:
        return None
    parsed = parse_dtype(dtype_str)
    if len(parsed) != 1:
        return None
    registry = parsed[0].get("registry_str")
    if registry == "Record":
        return RecordRecord, "value_id", "record"
    if registry == "Artifact":
        return ArtifactRecord, "record_id", "artifact"
    if registry == "Run":
        return RunRecord, "record_id", "run"
    return None


def _reverse_link_label(related: Any, field_name: str) -> Any:
    """Label for a linked record, using `uid` when the dtype field is blank."""
    value = getattr(related, field_name)
    if value is None or (isinstance(value, str) and value.strip() == ""):
        uid = getattr(related, "uid", None)
        if isinstance(uid, str) and uid.strip() != "":
            return uid
    return value
def _backward_link_fields(registry: str) -> tuple[type[SQLRecord], str, str] | None:
    """Link model, related-object field, and field that stores this record.

    `books.values_through=author` stores `RecordRecord(record=book, feature=author, value=author)`.
    `coverage_report.values_through=commit_hash16` stores
    `ArtifactRecord(artifact=report, feature=commit_hash16, record=commit)`.
    """
    if registry == "Record":
        return RecordRecord, "record", "value"
    if registry == "Artifact":
        return ArtifactRecord, "artifact", "record"
    if registry == "Run":
        return RunRecord, "run", "record"
    return None


def _backward_related_objects(
    record: Record, feature: Feature, source_feature: Feature
) -> list[SQLRecord]:
    """Objects that point at `record` through `source_feature`."""
    parsed_target = parse_dtype(feature._dtype_str)
    if len(parsed_target) != 1:
        return []
    link_fields = _backward_link_fields(parsed_target[0].get("registry_str"))
    if link_fields is None:
        return []
    link_model, related_field, host_field = link_fields
    links = (
        link_model.objects.using(record._state.db)
        .filter(feature_id=source_feature.id, **{f"{host_field}_id": record.id})
        .select_related(related_field)
        .order_by("id")
    )
    return [getattr(link, related_field) for link in links]


def _feature_value_from_backward_record_links(
    record: Record, feature: Feature, source_feature: Feature
) -> Any:
    spec = _reverse_values_through_link(feature)
    if spec is None:
    parsed_target = parse_dtype(feature._dtype_str)
    if len(parsed_target) != 1:
        return None
    registry = parsed_target[0].get("registry_str")
    if registry not in {"Record", "Artifact", "Run"}:
        return None
    parsed_source = parse_dtype(source_feature._dtype_str)
    if len(parsed_source) != 1 or parsed_source[0].get("registry_str") not in {
        "Record",
        "Artifact",
        "Run",
    }:
        return None
    link_model, host_field, label_attr = spec
    parsed_target = parse_dtype(feature._dtype_str)
    target_field = parsed_target[0]["field_str"]
    links = (
        link_model.objects.using(record._state.db)
        .filter(feature_id=source_feature.id, **{host_field: record.id})
        .select_related(label_attr)
        .order_by("id")
    )
    values = []
    for link in links:
        related = getattr(link, label_attr)
        if related is None:
            continue
        label = _reverse_link_label(related, target_field)
        if label is not None:
            values.append(label)
    if (feature.dtype_as_str or "").startswith("list["):
    values = [
        getattr(related, target_field)
        for related in _backward_related_objects(record, feature, source_feature)
    ]
    values = [value for value in values if value is not None]
    if feature.dtype_as_str.startswith("list[cat"):
        return values
    if len(values) == 0:
        return None
    if len(values) == 1:
        return values[0]
    return set(values)


def inject_index_into_feature_dict(record: Record, dictionary: dict[str, Any]) -> None:
    """Expose index + `values_through` features in `get_values()` dictionaries."""
    index_feature = get_type_schema_index(record.type)
    if index_feature is None or record.name is None:
        pass
    else:
        dictionary[index_feature.name] = index_value_from_record_name(
            record.name, index_feature
        )
    features = load_values_through_features(using=record._state.db)
    if not features:
        return
    mapped_fields = get_feature_record_field_mappings(features)
    values_feature_uids = get_feature_values_through_uids(features)
    features_by_uid = {feature.uid: feature for feature in features}
    for feature_uid, field_name in mapped_fields.items():
        feature = features_by_uid[feature_uid]
        value = _feature_value_from_mapped_record_field(record, feature, field_name)
        if value is not None:
            dictionary[feature.name] = value
    if values_feature_uids:
        source_features = {
            feature.uid: feature
            for feature in Feature.objects.using(record._state.db).filter(
                uid__in=set(values_feature_uids.values())
            )
        }
        for target_uid, source_uid in values_feature_uids.items():
            target_feature = features_by_uid[target_uid]
            source_feature = source_features[source_uid]
            value = _feature_value_from_backward_record_links(
                record, target_feature, source_feature
            )
            if value is not None:
                dictionary[target_feature.name] = value


def _export_row_records(
    df: pd.DataFrame,
    records: list[Record],
    *,
    encoded_id: str,
    encoded_name: str,
) -> list[Record | None]:
    records_by_id = {record.id: record for record in records}
    records_by_name = {
        record.name: record for record in records if record.name is not None
    }
    if df.index.name in {encoded_id, "id"}:
        return [records_by_id.get(record_id) for record_id in df.index]
    if encoded_id in df.columns:
        return [records_by_id.get(record_id) for record_id in df[encoded_id]]
    if "id" in df.columns:
        return [records_by_id.get(record_id) for record_id in df["id"]]
    if "name" in df.columns:
        return [records_by_name.get(name) for name in df["name"]]
    if encoded_name in df.columns:
        return [records_by_name.get(name) for name in df[encoded_name]]
    if df.index.name == "name":
        return [records_by_name.get(name) for name in df.index]
    return [records_by_name.get(name) for name in df.index]


def fill_values_through_in_export_dataframe(
    df: pd.DataFrame,
    records: Iterable[Record],
    features: Iterable[Feature],
    *,
    encoded_id: str,
    encoded_name: str,
) -> pd.DataFrame:
    """Fill `values_through` columns from Record fields and reverse links."""
    import pandas as pd

    feature_list = list(features)
    field_features = [
        (feature, field_name)
        for feature in feature_list
        if (field_name := get_feature_sqlrecord_field(feature)) is not None
    ]
    reverse_features = [
        (feature, source_uid)
        for feature in feature_list
        if (source_uid := get_feature_values_through_source_uid(feature)) is not None
    ]
    if not field_features and not reverse_features:
        return df
    if df.empty:
        for feature, _ in (*field_features, *reverse_features):
            if feature.name not in df.columns:
                df[feature.name] = pd.Series(dtype="object")
        return df

    records_list = list(records)
    row_records = _export_row_records(
        df, records_list, encoded_id=encoded_id, encoded_name=encoded_name
    )
    for feature, field_name in field_features:
        values = [
            _feature_value_from_mapped_record_field(record, feature, field_name)
            for record in row_records
        ]
        _assign_export_feature_column(df, feature.name, values)

    if reverse_features:
        source_features = {
            feature.uid: feature
            for feature in Feature.objects.filter(
                uid__in={source_uid for _, source_uid in reverse_features}
            )
        }
        for feature, source_uid in reverse_features:
            source_feature = source_features[source_uid]
            values = [
                _feature_value_from_backward_record_links(
                    record, feature, source_feature
                )
                for record in row_records
            ]
            _assign_export_feature_column(df, feature.name, values)

    return df


def _assign_export_feature_column(
    df: pd.DataFrame, column: str, values: list[Any]
) -> None:
    import pandas as pd

    series = pd.Series(
        [value if value is not None else pd.NA for value in values],
        index=df.index,
    )
    if column not in df.columns:
        df[column] = series
        return
    target = df[column].dtype
    # Placeholder cat columns are created with categories=[].
    # astype(that dtype) turns every new label into NA.
    if isinstance(target, pd.CategoricalDtype):
        df[column] = series.astype("category")
        return
    df[column] = series.astype(target, copy=False)


def pop_index_from_feature_dictionary(
    dictionary: dict[str, Any],
    schema: Schema,
    index_feature: Feature | None = None,
) -> tuple[str | None, dict[str, Any]]:
    """Extract index value for `record.name` and remove it from feature payload."""
    from lamindb.curators.core import feature_identifier

    if index_feature is None:
        index_feature = schema.index
    if index_feature is None:
        return None, dictionary
    index_key = feature_identifier(index_feature, schema)
    if index_key not in dictionary:
        return None, dictionary
    value = dictionary.pop(index_key)
    return coerce_index_value_to_record_name(value, index_feature), dictionary


def export_includes_record_metadata(schema: Schema | None) -> bool:
    """Whether record frame export includes encoded `__lamindb_record_*` columns."""
    return schema is None or schema.index is None


def drop_record_metadata_columns(df: pd.DataFrame) -> pd.DataFrame:
    """Drop encoded Record metadata columns from an export dataframe."""
    metadata_cols = [
        col
        for col in df.columns
        if col.startswith("__lamindb_record_") and col.endswith("__")
    ]
    if metadata_cols:
        df = df.drop(columns=metadata_cols)
    encoded_id = encode_lamindb_fields_as_columns(Record, "id")
    if isinstance(encoded_id, str) and df.index.name == encoded_id:
        df = df.reset_index(drop=True)
    return df


def apply_schema_index_to_export_dataframe(
    df: pd.DataFrame,
    index_feature: Feature,
    *,
    encoded_id: str,
    encoded_name: str,
    include_record_metadata: bool = True,
    schema: Schema | None = None,
) -> pd.DataFrame:
    """Move the schema index feature from columns to `DataFrame.index`."""
    from lamindb.curators.core import feature_identifier

    index_col = feature_identifier(index_feature, schema)
    lamin_record_ids = df.index.to_series()
    if index_col in df.columns:
        index_values = df[index_col]
        df = df.drop(columns=[index_col])
    elif "name" in df.columns:
        index_values = df["name"]
        df = df.drop(columns=["name"])
    elif encoded_name in df.columns:
        index_values = df[encoded_name]
        df = df.drop(columns=[encoded_name])
    else:
        raise ValueError(
            f"could not find values for schema index feature '{index_col}' in export dataframe"
        )

    df = df.copy()
    if include_record_metadata:
        df[encoded_id] = lamin_record_ids.values
    df = df.set_index(index_values)
    df.index.name = index_col
    if not include_record_metadata:
        df = drop_record_metadata_columns(df)
    return df


def rename_export_columns_to_itype(
    df: pd.DataFrame,
    schema: Schema,
    features: list[Feature],
    index_feature: Feature | None,
) -> pd.DataFrame:
    """Rename exported feature columns to the schema identifier.

    Queryset export labels columns by feature name. `itype="Feature"` keeps
    those names. `itype="Feature.uid"` renames them to feature uids, including
    the index name.
    """
    from lamindb.curators.core import _feature_column_field, feature_identifier

    if _feature_column_field(schema) == "name":
        return df
    rename = {
        feature.name: feature_identifier(feature, schema)
        for feature in features
        if feature.name in df.columns
    }
    if rename:
        df = df.rename(columns=rename)
    if index_feature is not None and df.index.name == index_feature.name:
        df = df.copy()
        df.index.name = feature_identifier(index_feature, schema)
    return df


def dataframe_for_record_batch(
    df: pd.DataFrame,
    index_feature: Feature | None,
    schema: Schema | None = None,
) -> pd.DataFrame:
    """Normalize a batch dataframe so the schema index is a column for row iteration."""
    import pandas as pd

    from lamindb.curators.core import feature_identifier

    if index_feature is None:
        return df
    index_key = feature_identifier(index_feature, schema)
    if df.index.name == index_key and not isinstance(df.index, pd.RangeIndex):
        return df.reset_index()
    return df


def move_schema_index_column_to_dataframe_index(
    df: pd.DataFrame, schema: Schema
) -> pd.DataFrame:
    """Align a validation dataframe with `Schema.index` (index on `df.index`)."""
    from lamindb.curators.core import feature_identifier

    index_feature = schema.index
    index_key = (
        feature_identifier(index_feature, schema) if index_feature is not None else None
    )
    if index_feature is None or index_key not in df.columns:
        return df
    df = df.copy()
    df = df.set_index(index_key)
    df.index.name = index_key
    return df


def _resolve_backward_label(item: Any, *, model: type[SQLRecord], feature: Feature):
    if isinstance(item, model):
        return item
    if isinstance(item, str):
        # Record relations are addressed by name. Artifact and Run use the dtype field.
        if model is Record:
            return Record.get(name=item)
        parsed = parse_dtype(feature._dtype_str)
        field = parsed[0]["field_str"] if parsed else model._name_field
        return model.get(**{field: item})
    if model is Record:
        return item
    raise ValidationError(
        f"Cannot write backward feature '{feature.name}' from {type(item).__name__}. "
        f"Expected {model.__name__}."
    )


def _labels_from_backward_value(
    value: Any, *, model: type[SQLRecord], feature: Feature
) -> list:
    """Normalize a reverse `values_through` payload to label objects."""
    if value is None:
        return []
    if isinstance(value, model) or isinstance(value, str):
        items = [value]
    else:
        try:
            items = list(value)
        except TypeError as error:
            raise ValidationError(
                f"Cannot write backward feature '{feature.name}' from "
                f"{type(value).__name__}. Expected {model.__name__}."
            ) from error
    return [
        _resolve_backward_label(item, model=model, feature=feature) for item in items
    ]


def apply_inverted_values_through_writes(
    host: Record,
    writes: list[tuple[Feature, Feature, Any]],
    *,
    replace: bool,
) -> None:
    """Write reverse `values_through` values as inverted source-feature links.

    For `books.values_through=author`, setting `author.books = [book]` stores
    `RecordRecord(record=book, feature=author, value=author_record)`.
    Artifact and Run relations use the same inversion: the related object is the
    annotated host, and this record is the label.
    """
    from .save import save as ln_save

    db = host._state.db
    for derived_feature, source_feature, value in writes:
        parsed = parse_dtype(derived_feature._dtype_str or "")
        registry = parsed[0].get("registry_str") if len(parsed) == 1 else None
        model = {"Record": Record, "Artifact": Artifact, "Run": Run}.get(registry)
        link_fields = _backward_link_fields(registry) if registry else None
        if model is None or link_fields is None:
            raise ValidationError(
                f"Cannot write backward feature '{derived_feature.name}' "
                f"with dtype {derived_feature.dtype_as_str!r}."
            )
        link_model, related_field, host_field = link_fields
        related_labels = _labels_from_backward_value(
            value, model=model, feature=derived_feature
        )
        desired_ids = {related.id for related in related_labels}
        existing = link_model.objects.using(db).filter(
            feature_id=source_feature.id, **{f"{host_field}_id": host.id}
        )
        existing_by_related_id = {
            getattr(link, f"{related_field}_id"): link for link in existing
        }
        if replace:
            stale_ids = [
                link.id
                for related_id, link in existing_by_related_id.items()
                if related_id not in desired_ids
            ]
            if stale_ids:
                link_model.objects.using(db).filter(id__in=stale_ids).delete()
        source_is_list = (source_feature.dtype_as_str or "").startswith("list[")
        to_create: list[SQLRecord] = []
        for related in related_labels:
            if related.id in existing_by_related_id:
                continue
            if not source_is_list:
                link_model.objects.using(db).filter(
                    **{
                        f"{related_field}_id": related.id,
                        "feature_id": source_feature.id,
                    }
                ).exclude(**{f"{host_field}_id": host.id}).delete()
            kwargs = {
                f"{related_field}_id": related.id,
                "feature_id": source_feature.id,
                f"{host_field}_id": host.id,
            }
            # Bulk create does not apply Python defaults such as created_by.
            if any(field.name == "created_by" for field in link_model._meta.fields):
                kwargs["created_by_id"] = current_user_id()
            to_create.append(link_model(**kwargs))
        if to_create:
            ln_save(to_create, ignore_conflicts=True, using=db)


def strip_index_for_record_persistence(
    record: Record,
    schema: Schema | None,
    dictionary: dict[str, Any],
    feature_objects: list[Feature],
    *,
    values_by_feature_uid: dict[str, Any] | None = None,
    index_feature: Feature | None = None,
    replace: bool = False,
) -> tuple[dict[str, Any], list[Feature], list[tuple[Feature, Feature, Any]]]:
    """Move `values_through` and schema-index values off the forward write path."""
    from lamindb.curators.core import feature_identifier

    if index_feature is None and schema is not None:
        index_feature = schema.index
    record_field_mappings = get_feature_record_field_mappings(feature_objects)
    values_feature_uids = get_feature_values_through_uids(feature_objects)
    if index_feature is None and not record_field_mappings and not values_feature_uids:
        return dictionary, feature_objects, []

    def feature_key(feature: Feature) -> str:
        return feature_identifier(feature, schema)

    index_value = None
    index_key = feature_key(index_feature) if index_feature is not None else None
    if index_feature is not None:
        if (
            values_by_feature_uid is not None
            and index_feature.uid in values_by_feature_uid
        ):
            index_value = values_by_feature_uid[index_feature.uid]

        if index_value is not None or (replace and index_key in dictionary):
            apply_index_feature_to_record(record, index_feature, index_value)

    dictionary = dict(dictionary)
    update_fields = set(getattr(record, "_mapped_feature_update_fields", set()))
    if index_feature is not None:
        dictionary.pop(index_key, None)
        feature_objects = [
            feature for feature in feature_objects if feature.uid != index_feature.uid
        ]
        update_fields.add("name")
    mapped_feature_uids = set(record_field_mappings.keys())
    if mapped_feature_uids:
        record_fields = get_mappable_record_feature_fields()
        filtered_features: list[Feature] = []
        for feature in feature_objects:
            field_name = record_field_mappings.get(feature.uid)
            if field_name is None:
                filtered_features.append(feature)
                continue
            record_field = record_fields[field_name]
            feature_ident = feature_key(feature)
            value = values_by_feature_uid[feature.uid]
            coerced = _coerce_feature_value_for_record_field(
                value, feature, record_field
            )
            if coerced is not None or replace:
                setattr(record, field_name, coerced)
                update_fields.add(field_name)
            dictionary.pop(feature_ident, None)
        feature_objects = filtered_features
    inverted_writes: list[tuple[Feature, Feature, Any]] = []
    if values_feature_uids:
        source_features = {
            feature.uid: feature
            for feature in Feature.objects.using(record._state.db).filter(
                uid__in=set(values_feature_uids.values())
            )
        }
        values_target_feature_uids = set(values_feature_uids.keys())
        filtered_features = []
        for feature in feature_objects:
            if feature.uid not in values_target_feature_uids:
                filtered_features.append(feature)
                continue
            feature_ident = feature_key(feature)
            value = values_by_feature_uid[feature.uid]
            source_uid = values_feature_uids[feature.uid]
            inverted_writes.append((feature, source_features[source_uid], value))
            dictionary.pop(feature_ident, None)
        feature_objects = filtered_features
    if update_fields:
        record._mapped_feature_update_fields = update_fields
    return dictionary, feature_objects, inverted_writes


IndexNameConflict = Literal["keep_name", "keep_feature"]


def _record_sheet_label(record: Record) -> str:
    if record.type_id is None:
        return "unknown record frame"
    sheet = record.type
    if sheet is None:
        return f"type_id={record.type_id}"
    if sheet.name:
        return f"{sheet.name} ({sheet.uid})"
    return sheet.uid


def _collect_promote_index_name_conflicts(
    json_links: list[tuple[int, int, Any]],
    records_by_id: dict[int, Record],
    feature: Feature,
) -> list[tuple[int, str, str, str]]:
    conflicts: list[tuple[int, str, str, str]] = []
    for _, record_id, value in json_links:
        record = records_by_id.get(record_id)
        if record is None:
            continue
        feature_name = coerce_index_value_to_record_name(value, feature)
        if feature_name is not None and record.name and record.name != feature_name:
            conflicts.append(
                (record_id, _record_sheet_label(record), record.name, feature_name)
            )
    return conflicts


def _resolve_index_name_conflict(
    conflicts: list[tuple[int, str, str, str]],
    feature: Feature,
    resolution: IndexNameConflict | None,
) -> IndexNameConflict:
    if not conflicts:
        return "keep_name"
    if resolution is not None:
        return resolution
    if os.getenv("LAMIN_TESTING") == "true":
        return "keep_name"

    feature_name = feature.name
    n = len(conflicts)
    example_lines = "\n".join(
        f"  record frame {sheet_label}, data record {record_id}: Record.name={name!r}, {feature_name}={feature_value!r}"
        for record_id, sheet_label, name, feature_value in conflicts[:3]
    )
    if n > 3:
        example_lines += f"\n  ... and {n - 3} more"
    response = input(
        f"{n} data record(s) have both Record.name and '{feature_name}' values that differ.\n"
        f"{example_lines}\n"
        "Keep Record.name (y) or use feature values (n)? "
    )
    if response == "y":
        return "keep_name"
    if response == "n":
        return "keep_feature"
    raise ValueError("schema save cancelled: index name conflict not resolved")


def migrate_record_sheet_index_on_schema_save(
    schema: Schema,
    *,
    old_index_uid: str | None,
    new_index_uid: str | None,
    using: str | None = None,
    index_name_conflict: IndexNameConflict | None = None,
) -> None:
    """Migrate data-record row keys when ``schema.index`` changes on save."""
    if (
        old_index_uid == new_index_uid
        or schema.is_type
        or schema.itype != "Feature"
        or schema.otype == "Composite"
    ):
        return

    from django.db import transaction

    from .save import bulk_create

    db = using or schema._state.db
    sheet_type_ids = (
        Record.objects.using(db)
        .filter(is_type=True, schema_id=schema.id)
        .values_list("id", flat=True)
    )
    if not sheet_type_ids:
        return

    row_ids = (
        Record.objects.using(db)
        .filter(is_type=False, type_id__in=sheet_type_ids)
        .values_list("id", flat=True)
    )

    with transaction.atomic(using=db):
        if old_index_uid is not None:
            old_feature = Feature.objects.using(db).get(uid=old_index_uid)
            rows_with_name = (
                Record.objects.using(db)
                .filter(
                    id__in=row_ids,
                    name__isnull=False,
                )
                .exclude(name="")
            )
            json_to_create = [
                RecordJson(record_id=record_id, feature=old_feature, value=name)
                for record_id, name in rows_with_name.values_list("id", "name")
                if name
            ]
            if json_to_create:
                bulk_create(json_to_create, ignore_conflicts=True)
            rows_with_name.update(name=None)

        if new_index_uid is not None:
            new_feature = Feature.objects.using(db).get(uid=new_index_uid)
            validate_record_sheet_index_feature(new_feature)
            json_links = (
                RecordJson.objects.using(db)
                .filter(
                    record_id__in=row_ids,
                    feature=new_feature,
                )
                .values_list("id", "record_id", "value")
            )
            if not json_links:
                return

            records_by_id = {
                record.id: record
                for record in Record.objects.using(db)
                .filter(id__in={record_id for _, record_id, _ in json_links})
                .select_related("type")
            }
            conflicts = _collect_promote_index_name_conflicts(
                list(json_links), records_by_id, new_feature
            )
            resolution = _resolve_index_name_conflict(
                conflicts, new_feature, index_name_conflict
            )
            records_to_update: list[Record] = []
            json_ids_to_delete: list[int] = []
            for link_id, record_id, value in json_links:
                record = records_by_id.get(record_id)
                if record is None:
                    json_ids_to_delete.append(link_id)
                    continue
                name = coerce_index_value_to_record_name(value, new_feature)
                if name is not None:
                    if not record.name:
                        record.name = name
                        records_to_update.append(record)
                    elif record.name != name and resolution == "keep_feature":
                        record.name = name
                        records_to_update.append(record)
                json_ids_to_delete.append(link_id)

            if records_to_update:
                Record.objects.using(db).bulk_update(records_to_update, ["name"])
            if json_ids_to_delete:
                RecordJson.objects.using(db).filter(id__in=json_ids_to_delete).delete()


class RecordBatch:
    """DataFrame-backed batch created by :meth:`Record.from_dataframe`."""

    def __init__(
        self,
        *,
        cls: type[Record],
        df: pd.DataFrame,
        resolved_type: Record,
        name_field: str,
    ) -> None:
        self._cls = cls
        self._df = df
        self._resolved_type = resolved_type
        self._name_field = name_field
        self._records: list[Record] | None = None

    def __len__(self) -> int:
        return len(self._df)

    @property
    def type(self) -> Record:
        return self._resolved_type

    def _build_records(self) -> list[Record]:
        import pandas as pd

        from lamindb.curators.core import (
            ComponentCurator,
            feature_identifier,
            validate_external_schema,
        )

        if len(self._df) == 0:
            return []
        schema = self._resolved_type.schema
        index_feature = None
        if schema is not None:
            index_feature, members = _schema_features(schema)
            validate_external_schema(schema, members=members)
        records: list[Record] = []
        index_only_names: list[str | None] = []
        work_df = dataframe_for_record_batch(self._df, index_feature, schema)
        row_dicts = work_df.to_dict(orient="records")
        for row in row_dicts:
            row = dict(row)
            name = None
            index_key = (
                feature_identifier(index_feature, schema)
                if index_feature is not None
                else None
            )
            if index_feature is not None and index_key in row:
                value = row.pop(index_key)
                if not (pd.api.types.is_scalar(value) and pd.isna(value)):
                    name = coerce_index_value_to_record_name(value, index_feature)
            if name is None:
                if self._name_field in row:
                    name = row.pop(self._name_field)
                elif "name" in row:
                    name = row.pop("name")
                else:
                    name = None
                if pd.api.types.is_scalar(name) and pd.isna(name):
                    name = None

            features = dict(row)

            if index_feature is not None and self._resolved_type.schema is not None:
                name_from_features, features = pop_index_from_feature_dictionary(
                    features, self._resolved_type.schema, index_feature=index_feature
                )
                if name is None:
                    name = name_from_features

            record_kwargs: dict[str, Any] = {
                "type": self._resolved_type,
                "_search_names": False,
                # The batch save validates the whole frame once. Per-row curator
                # checks would query the schema again for every record.
                "_skip_type_curator": True,
            }
            if features:
                record_kwargs["features"] = features
            record = self._cls(name=name, **record_kwargs)
            records.append(record)
            if not features and index_feature is not None:
                index_only_names.append(record.name)
        if index_only_names:
            # Rows without feature annotations skip bulk feature validation.
            index_df = pd.DataFrame(
                index=pd.Index(
                    index_only_names,
                    name=feature_identifier(index_feature, schema),
                )
            )
            ComponentCurator(
                index_df,
                schema,
                members=[],
                index=index_feature,
                using=schema._state.db,
            ).validate()
        return records

    def save(self, using: str | None = None) -> SQLRecordList[Record]:
        """Persist all records and their feature values.

        Args:
            using: Optional slug of a target instance to write the whole batch
                (records, to-one feature values, and to-many link rows) to, with
                the same semantics as ``ln.save(..., using=...)``. The batch's
                record type must already exist on that instance.
        """
        from .query_set import SQLRecordList
        from .save import save as ln_save

        # primary keys are per-instance; a cross-instance write reuses the
        # resolved type's in-memory pk as `type_id`, so the type must already
        # live on the target instance (`from_dataframe(type="...")` creates it on
        # the default instance). Refuse rather than write a dangling FK.
        if using is not None and using != "default":
            type_db = self._resolved_type._state.db
            if type_db != using:
                type_location = (
                    "the default instance"
                    if type_db in (None, "default")
                    else f"instance '{type_db}'"
                )
                raise InvalidArgument(
                    f"Cannot save this batch to instance '{using}' because its "
                    f"record type '{self._resolved_type.name}' lives on "
                    f"{type_location}. Pass a type that exists on '{using}' — "
                    f"e.g. `type=ln.DB('{using}').Record.get(name=...)` — or "
                    f"create the type on '{using}' first."
                )

        if self._records is None:
            self._records = self._build_records()
        ln_save(self._records, using=using)
        return SQLRecordList(self._records)


def _default_record_export_key(record: Record, suffix: str) -> str:
    """Default artifact key for a record-type export.

    The path is the type chain from the root type through `record`, so two
    types that share a name under different parents do not export to the same key.
    """
    # query_types() is nearest-first and excludes the record itself.
    type_chain = [*reversed(record.query_types()), record]
    type_path = "/".join(node.name if node.name else node.uid for node in type_chain)
    return f"lamindb_record_exports/{type_path}{suffix}"


class Record(SQLRecord, HasType, HasParents, CanCurate, TracksRun, TracksUpdates):
    """Notes and structured metadata.

    Useful for managing notes, experiments, samples, donors, cells, compounds, sequences,
    and other custom entities.

    Any `Record` object represents either a notes page, a record frame, or a data record:

    - `record.is_page` — a notes page in a hierarchy, which can act like a folder for other records
    - `record.is_frame` — a schema-validated collection of data records
    - `record.is_data` — a simple data record

    Notes pages and frames are record types, in analogy to all other entities that inherit from :class:`~lamindb.models.HasType`.

    Args:
        name: `str | None = None` A name.
        description: `str | None = None` A description.
        type: `Record | None = None` The type of this record.
        is_type: `bool = False` Whether this record is a type.
        features: `dict[str | Feature, Any] | None = None` Feature annotations.
        extra_data: `dict | None = None` Extra data in JSON format, not validated as features.
        schema: `Schema | None = None` A schema defining allowed features for data records of this type. Only applicable when `is_type=True`; turns the type into a record frame.
        reference: `str | None = None` For instance, an external ID or a URL.
        reference_type: `str | None = None` For instance, `"url"`.
        branch: `Branch | None = None` A branch. If `None`, uses the current branch.
        space: `Space | None = None` A space. If omitted, follows the selection order below.

    See Also:
        :class:`~lamindb.Feature`
            Dataset dimensions.
        :class:`~lamindb.Schema`
            Constrain features.
        :class:`~lamindb.ULabel`
            Universal labels.

    Examples
    --------

    Create a data record with one feature::

        gc_content = ln.Feature(name="gc_content", dtype=float).save()
        sample1 = ln.Record(features={gc_content: 0.5}).save()

    A record frame only accepts a data record that satisfies its schema::

        experiment = ln.Feature(name="experiment", dtype=str).save()
        schema = ln.Schema(
            [experiment, gc_content.with_config(optional=True)],
        ).save()
        samples = ln.Record(name="Samples", is_type=True, schema=schema).save()

        sample1.type = samples  # ValidationError: missing required feature 'experiment'

        sample1.features.set_values({experiment: "exp1"})
        sample1.type = samples
        sample1.save()

        ln.Record(name="Sample 2", type=samples)  # ValidationError: no required features

    A schema with no required features::

        optional = ln.Schema([gc_content], minimal_set=False).save()
        sheet = ln.Record(name="Optional", is_type=True, schema=optional).save()
        ln.Record(name="blank", type=sheet).save()

    For more examples, see :doc:`/manage-records`.

    Notes
    -----

    .. dropdown:: How is the space selected?

        The first applicable option is used:

        1. Explicit `space` or `space_id`, subject to policy enforcement.
        2. If enabled, the type's `single_space` policy: `True` enforces
           the type's space; a `Space` value enforces that specific space.
        3. `ln.context.space`, for example the space selected for a run with
           `ln.track(space="Analysis")`.
        4. An explicitly configured `ln.setup.settings.space`.
        5. The immediate type's space, if a type is provided.
        6. `all`.

    .. dropdown:: An index feature maps onto the name field of a data record.

        When a record frame schema defines :attr:`~lamindb.Schema.index`, the
        index feature is stored on :attr:`~lamindb.Record.name`:

        - **Write**: `Record(features=...)`, `features.add_values()`, and
          :meth:`~lamindb.Record.from_dataframe` route the index feature to
          :attr:`~lamindb.Record.name` and do not write it to link tables.
        - **Read**: `features.get_values()` injects the index from `Record.name`.
        - **Export**: :meth:`~lamindb.Record.to_dataframe` puts the index on `df.index`
          (named after the index feature) and omits encoded metadata columns
          (`__lamindb_record_id__`, `__lamindb_record_uid__`, `__lamindb_record_name__`, etc.).
          Record frames without `index` keep the previous export behavior.
        - **Import**: :meth:`~lamindb.Record.from_dataframe` accepts a dataframe whose index
          matches the schema index feature (or the index feature as a column).
        - **CSV**: :meth:`~lamindb.Record.to_artifact` writes with `index=True` when an index
          is configured.

    .. dropdown:: What is the difference between `Record` and `SQLRecord`?

        The features of a `Record` are flexible: you can dynamically define features and add features to a record.
        The fields of a `SQLRecord` are static: you need to define them in code and then migrate the underlying database.

        In complete analogy to this: A **record type** can model a registry dynamically, whereas a :class:`~lamindb.models.Registry` has to be
        defined as a static Python class together with its SQL database migration:  `lamin migrate create` and `lamin migrate deploy`.

        See :class:`~lamindb.models.SQLRecord` or the glossary for more information: :term:`docs:record`.

    """

    class Meta(SQLRecord.Meta, TracksRun.Meta, TracksUpdates.Meta):
        abstract = False
        app_label = "lamindb"
        if (
            django_settings.DATABASES.get("default", {}).get("ENGINE")
            == "django.db.backends.postgresql"
        ):
            triggers = [
                pgtrigger.Trigger(
                    name="prevent_record_type_cycle",
                    operation=pgtrigger.Update | pgtrigger.Insert,
                    when=pgtrigger.Before,
                    condition=pgtrigger.Condition("NEW.type_id IS NOT NULL"),
                    func="""
                        -- Enforce that records typed by a single-space type stay in the same space
                        IF EXISTS (
                            SELECT 1
                            FROM lamindb_record r
                            WHERE r.id = NEW.type_id
                              AND (
                                (
                                  r._aux->>'ss' = '1'
                                  AND r.space_id IS DISTINCT FROM NEW.space_id
                                )
                                OR (
                                  r._aux ? 'ss'
                                  AND r._aux->>'ss' <> '1'
                                  AND (
                                      SELECT sp.uid
                                      FROM lamindb_space sp
                                      WHERE sp.id = NEW.space_id
                                  ) IS DISTINCT FROM r._aux->>'ss'
                                )
                              )
                        ) THEN
                            RAISE EXCEPTION 'Cannot set type: record space must match locked type space';
                        END IF;

                        -- Check for direct self-reference
                        IF NEW.type_id = NEW.id THEN
                            RAISE EXCEPTION 'Cannot set type: record cannot be its own type';
                        END IF;

                        -- Check for cycles in the type chain
                        IF EXISTS (
                            WITH RECURSIVE type_chain AS (
                                SELECT type_id, 1 as depth
                                FROM lamindb_record
                                WHERE id = NEW.type_id

                                UNION ALL

                                SELECT r.type_id, tc.depth + 1
                                FROM lamindb_record r
                                INNER JOIN type_chain tc ON r.id = tc.type_id
                                WHERE tc.depth < 100
                            )
                            SELECT 1 FROM type_chain WHERE type_id = NEW.id
                        ) THEN
                            RAISE EXCEPTION 'Cannot set type: would create a cycle';
                        END IF;

                        RETURN NEW;
                    """,
                ),
            ]
        # also see raw SQL constraints for `is_type` and `type` FK validity in migrations

    _name_field: str = "name"

    id: int = models.AutoField(primary_key=True)
    """Internal id, valid only in one DB instance."""
    uid: str = CharField(
        editable=False, unique=True, db_index=True, max_length=16, default=base62_16
    )
    """A universal random id, valid across DB instances."""
    name: str = CharField(max_length=150, db_index=True, null=True)
    """Name or title of record (optional)."""
    type: Record | None = ForeignKey("self", PROTECT, null=True, related_name="records")
    """Type of record, e.g., `Sample`, `Donor`, `Cell`, `Compound`, `Sequence` ← :attr:`~lamindb.Record.records`.

    Allows to group data records by type, e.g., all samples, all donors, all cells, all compounds, all sequences.
    """
    records: RelatedManager[Record]
    """If a record type (`is_type=True`), the data records of this type."""
    description: str | None = TextField(null=True)
    """A description."""
    reference: str | None = CharField(max_length=255, db_index=True, null=True)
    """A simple reference like a URL or external ID."""
    reference_type: str | None = CharField(max_length=25, db_index=True, null=True)
    """Type of simple reference."""
    extra_data: dict | None = models.JSONField(null=True)
    """Extra data in JSON format, not validated as features."""
    schema: Schema | None = ForeignKey(
        "Schema", CASCADE, null=True, related_name="records"
    )
    """A schema to enforce for a record type ← :attr:`~lamindb.Schema.records`.

    This is analogous to the `schema` attribute of an `Artifact`.
    If `is_type` is `True` and a schema is set, this record is a record frame and the schema
    is used to validate the features of each data record of this type.
    """
    linked_records: RelatedManager[Record] = models.ManyToManyField(
        "Record",
        through="RecordRecord",
        symmetrical=False,
        related_name="linked_in_records",
    )
    """Records linked in this record as a value ← :attr:`~lamindb.Record.linked_in_records`."""
    linked_in_records: RelatedManager[Record]
    """Records linking this record as a value. Is reverse accessor for `linked_records`."""
    parents: RelatedManager[Record] = models.ManyToManyField(
        "self", symmetrical=False, related_name="children"
    )
    """Ontological parents of this record ← :attr:`~lamindb.Record.children`.

    You can build an ontology under a given `type`. For example, introduce a type `CellType` and model the hiearchy of cell types under it via `parents` and `children`.
    """
    children: RelatedManager[Record]
    """Ontological children of this record. Is reverse accessor for `parents`."""
    # this is handled manually here because we want to se the related_name attribute
    # (this doesn't happen via inheritance of TracksRun, everything else is the same)
    run: Run | None = ForeignKey(
        Run,
        PROTECT,
        related_name="output_records",
        null=True,
        default=current_run,
        editable=False,
    )
    """Run that created the record ← :attr:`~lamindb.Run.output_records`."""
    input_of_runs: RelatedManager[Run] = models.ManyToManyField(
        Run, related_name="input_records"
    )
    """Runs that use this record as an input ← :attr:`~lamindb.Run.input_records`."""
    artifacts: RelatedManager[Artifact] = models.ManyToManyField(
        Artifact, through="ArtifactRecord", related_name="records"
    )
    """Artifacts annotated by this record ← :attr:`~lamindb.Artifact.records`."""
    runs: RelatedManager[Run] = models.ManyToManyField(
        Run, through="RunRecord", related_name="records"
    )
    """Runs annotated by this record ← :attr:`~lamindb.Run.records`."""
    transforms: RelatedManager[Transform] = models.ManyToManyField(
        Transform, through="TransformRecord", related_name="records"
    )
    """Transforms annotated by this record ← :attr:`~lamindb.Transform.records`."""
    collections: RelatedManager[Collection] = models.ManyToManyField(
        Collection, through="CollectionRecord", related_name="records"
    )
    """Collections annotated by this record ← :attr:`~lamindb.Collection.records`."""
    projects: RelatedManager[Project]
    """Projects that annotate this record ← :attr:`~lamindb.Project.records`."""
    references: RelatedManager[Reference]
    """References that annotate this record ← :attr:`~lamindb.Reference.records`."""
    linked_transforms: RelatedManager[Transform]
    """Transforms linked in this record as values ← :attr:`~lamindb.Transform.linked_in_records`."""
    linked_runs: RelatedManager[Run]
    """Runs linked in this record as values ← :attr:`~lamindb.Run.linked_in_records`."""
    linked_ulabels: RelatedManager[ULabel]
    """ULabels linked in this record as values ← :attr:`~lamindb.ULabel.linked_in_records`."""
    linked_artifacts: RelatedManager[Artifact]
    """Artifacts linked in this record as values ← :attr:`~lamindb.Artifact.linked_in_records`."""
    linked_projects: RelatedManager[Project]
    """Projects linked in this record as values ← :attr:`~lamindb.Project.linked_in_records`."""
    linked_references: RelatedManager[Reference]
    """References linked in this record as values ← :attr:`~lamindb.Reference.linked_in_records`."""
    linked_collections: RelatedManager[Collection]
    """Collections linked in this record as values ← :attr:`~lamindb.Collection.linked_in_records`."""
    linked_users: RelatedManager[User]
    """Users linked in this record as values ← :attr:`~lamindb.User.linked_in_records`."""
    ablocks: RelatedManager[RecordBlock]
    """Attached blocks ← :attr:`~lamindb.RecordBlock.record`."""
    values_json: RelatedManager[RecordJson]
    """JSON values `(record_id, feature_id, value)`."""
    values_record: RelatedManager[RecordRecord]
    """Record values with their features `(record_id, feature_id, value_id)`."""
    values_ulabel: RelatedManager[RecordULabel]
    """ULabel values with their features `(record_id, feature_id, value_id)`."""
    values_user: RelatedManager[RecordUser]
    """User values with their features `(record_id, feature_id, value_id)`."""
    values_transform: RelatedManager[RecordTransform]
    """Transform values with their features `(record_id, feature_id, value_id)`."""
    values_run: RelatedManager[RecordRun]
    """Run values with their features `(record_id, feature_id, value_id)`."""
    values_artifact: RelatedManager[RecordArtifact]
    """Artifact values with their features `(record_id, feature_id, value_id)`."""
    values_collection: RelatedManager[RecordCollection]
    """Collection values with their features `(record_id, feature_id, value_id)`."""
    values_reference: RelatedManager[RecordReference]
    """Reference values with their features `(record_id, feature_id, value_id)`."""
    values_project: RelatedManager[RecordProject]
    """Project values with their features `(record_id, feature_id, value_id)`."""

    @overload
    def __init__(
        self,
        name: str | None = None,
        type: Record | None | Unset = UNSET,
        is_type: bool = False,
        features: dict[str | Feature, Any] | None = None,
        extra_data: dict | None = None,
        description: str | None = None,
        schema: Schema | None = None,
        reference: str | None = None,
        reference_type: str | None = None,
        branch: Branch | None = None,
        space: Space | None = None,
    ): ...

    @overload
    def __init__(
        self,
        *db_args,
    ): ...

    def __init__(
        self,
        *args,
        **kwargs,
    ):
        if len(args) == len(self._meta.concrete_fields):
            super().__init__(*args, **kwargs)
            return None
        if len(args) > 0:
            raise ValueError("Only one non-keyword arg allowed")
        name: str = kwargs.pop("name", None)
        type: Record | None | Unset = kwargs.pop("type", UNSET)
        is_type: bool = kwargs.pop("is_type", False)
        features: dict[str | Feature, Any] | None = kwargs.pop("features", None)
        extra_data: dict | None = kwargs.pop("extra_data", None)
        description: str | None = kwargs.pop("description", None)
        schema: Schema | None = kwargs.pop("schema", None)
        reference: str | None = kwargs.pop("reference", None)
        reference_type: str | None = kwargs.pop("reference_type", None)
        space_branch_kwargs = pop_space_branch_kwargs(kwargs)
        _skip_validation = kwargs.pop("_skip_validation", False)
        _skip_type_curator = kwargs.pop("_skip_type_curator", False)
        _aux = kwargs.pop("_aux", None)
        _search_names = kwargs.pop("_search_names", None)
        if len(kwargs) > 0:
            valid_keywords = ", ".join([val[0] for val in _get_record_kwargs(Record)])
            raise FieldValidationError(
                f"Only {valid_keywords} are valid keyword arguments"
            )
        if schema and not is_type:
            logger.important("passing schema, treating as type")
            is_type = True
        if schema is not None:
            from lamindb.curators.core import validate_external_schema

            validate_external_schema(schema)
        super_kwargs: dict[str, Any] = dict(
            name=name,
            type=type,
            is_type=is_type,
            description=description,
            extra_data=extra_data,
            reference=reference,
            reference_type=reference_type,
            schema=schema,
            _skip_validation=_skip_validation,
            _aux=_aux,
            **space_branch_kwargs,
        )
        if _search_names is not None:
            super_kwargs["_search_names"] = _search_names
        # `type` is assigned before `description` / `reference` during Django init.
        # Defer the schema check until those fields and `_features` are populated.
        self._defer_type_schema_check = True
        try:
            if features is not None:
                self._features = features
            if _skip_type_curator:
                self._skip_type_curator = True
            super().__init__(**super_kwargs)
            validate_data_record_type_assignment(self, self.type)
        finally:
            self._defer_type_schema_check = False

    def __setattr__(self, name: str, value: Any) -> None:
        if (
            name == "type"
            and not self.__dict__.get("_defer_type_schema_check", False)
            and not _assigns_stored_type(self, value)
        ):
            validate_data_record_type_assignment(self, value)
        super().__setattr__(name, value)

    def save(self, *args, **kwargs) -> Record:
        """Save.

        Args:
            transfer: If the object lives on a different database, dictates behavior of sync. See :func:`~lamindb.core.sync`.
            depth: How many levels of records under a type to transfer. See :func:`~lamindb.core.sync`.
            limit: Maximum number of records to transfer at each type level when
                `depth > 0`. Defaults to 20. Pass `None` to transfer every record
                at each level. See :func:`~lamindb.core.sync`.
        """
        if self.is_type:
            validate_record_type_schema_index(self.schema)
        super().save(*args, **kwargs)
        if hasattr(self, "_features"):
            pending_features = self._features
            self.features.set_values(pending_features)
            del self._features
        return self

    @strict_classmethod
    def from_dataframe(
        cls: builtins.type[Record],
        df: pd.DataFrame,
        *,
        type: Record | str,
        name_field: str = "__lamindb_record_name__",
    ) -> RecordBatch:
        """Construct a dataframe-backed batch of records for bulk saving.

        Returns a :class:`RecordBatch`. Follow with `records.save()`.

        Space is inferred in this order: the type's enforced space,
        `ln.context.space`, an explicitly configured `ln.setup.settings.space`,
        and finally the type's own space.

        When the target record frame schema defines :attr:`~lamindb.Schema.index`, the index
        feature may be passed on `df.index` (named after the feature) or as a column.

        Args:
            df: A dataframe where rows represent data records.
            type: Record page or record frame for all rows as either a `Record` object or a
                string. If passing a string, a new record frame with that name is created
                under `Imports` with an inferred schema from the dataframe.
                If that type name already exists, raise an error and pass an
                existing `Record` object for reuse.
            name_field: Column used for data record names when no schema index is configured.
                Falls back to `name` if absent. If neither exists, data records are created
                without names.

        Examples:

            Create a new record frame and import data records::

                records = ln.Record.from_dataframe(df, type="my_df").save()

            Import data records into an existing record frame::

                records = ln.Record.from_dataframe(df, type=samplesheet).save()

        """
        import pandas as pd

        from .schema import Schema

        if not isinstance(df, pd.DataFrame):
            raise TypeError("`df` needs to be a pandas DataFrame.")
        resolved_type: Record
        if isinstance(type, str):
            imports_type = cls.filter(uid=IMPORTS_UID).one_or_none()
            if imports_type is None:
                imports_type = cls(name="Imports", is_type=True)
                imports_type.uid = IMPORTS_UID
                imports_type = imports_type.save()
            existing_type = cls.filter(
                name=type, is_type=True, type=imports_type
            ).one_or_none()
            if existing_type is not None:
                raise ValueError(
                    f"type '{type}' already exists under 'Imports', please pass it as a Record object to reuse."
                )
            imports_schema = Schema.filter(uid=SCHEMA_IMPORTS_UID).one_or_none()
            if imports_schema is None:
                imports_schema = Schema(name="Imports", is_type=True)
                imports_schema.uid = SCHEMA_IMPORTS_UID
                imports_schema = imports_schema.save()
            inferred_schema = Schema.from_dataframe(df, name=type)
            if inferred_schema is None:
                raise ValueError(
                    "Could not infer a schema from dataframe columns. "
                    "Ensure dataframe columns map to existing Features, or pass an existing Record type object."
                )
            inferred_schema.type = imports_schema
            inferred_schema = inferred_schema.save()
            resolved_type = cls(
                name=type,
                is_type=True,
                type=imports_type,
                schema=inferred_schema,
            ).save()
        else:
            resolved_type = type
        if not resolved_type.is_type:
            raise ValueError("`type` needs to be a record type (`is_type=True`).")
        if resolved_type.name is None:
            raise ValueError("`type` needs to have a non-null `name`.")

        return RecordBatch(
            cls=cls,
            df=df,
            resolved_type=resolved_type,
            name_field=name_field,
        )

    @property
    def features(self) -> FeatureManager:
        """Manage the linked feature values.

        For examples, see :class:`~lamindb.Record`.
        """
        from ._feature_manager import FeatureManager

        return FeatureManager(self)

    @property
    def is_page(self) -> bool:
        """Whether this object is a record page (`is_type` and no schema)."""
        return bool(self.is_type) and self.schema is None

    @property
    def is_frame(self) -> bool:
        """Whether this object is a record frame (`is_type` and `schema` is set)."""
        return bool(self.is_type) and self.schema is not None

    @property
    def is_data(self) -> bool:
        """Whether this object is a data record (`not is_type`)."""
        return not bool(self.is_type)

    @property
    @deprecated("is_frame")
    def is_sheet(self) -> bool:
        """Deprecated. Use :attr:`~lamindb.Record.is_frame`."""
        return self.is_frame

    def query_parents(self) -> QuerySet:
        """Query all parents of a record recursively.

        While `.parents` retrieves the direct parents, this method
        retrieves all ancestors of the current record.
        """
        return _query_relatives([self], "parents")  # type: ignore

    def query_children(self) -> QuerySet:
        """Query all children of a record recursively.

        While `.children` retrieves the direct children, this method
        retrieves all descendants of a parent.
        """
        return _query_relatives([self], "children")  # type: ignore

    def query_records(self, depth: int | None = None) -> QuerySet:
        """Query records of sub types.

        While `.records` retrieves the records with the current type, this method
        also retrieves sub types and the records with sub types of the current type.

        Args:
            depth: How many type hops to follow. ``None`` walks the whole subtree.
                ``1`` returns only the direct records of this type.
        """
        return _query_relatives([self], "records", depth=depth)  # type: ignore

    def _set_export_run(
        self,
        is_run_input: bool | Run | None = None,
        *,
        use_export_run: bool = True,
    ) -> None:
        from lamindb.core._context import context
        from lamindb.models import Run, Transform

        if isinstance(is_run_input, Run):
            run = is_run_input
        elif is_run_input in {True, None}:
            if use_export_run:
                # If there is an active run context, link it as initiator of the
                # internal record export run.
                initiated_by_run = context.run
                # Compatibility path for older instances:
                # historically, "__lamindb_record_export__" transforms could have
                # arbitrary UIDs. We now standardize on a fixed UID to make creation
                # idempotent under concurrency and to avoid duplicate internal
                # transforms. This follows the fixed-UID pattern already used by
                # "save_vitessce_config" (integrations/_vitessce.py) and
                # "__lamindb_transfer__/{instance_uid}" (models/sqlrecord.py).
                # After a few lamindb release cycles (once legacy UIDs are no
                # longer expected), this normalization branch can be removed.
                export_transform_uid = "v6KpQx9mRt2B0000"
                transform = Transform.objects.filter(uid=export_transform_uid).first()
                if transform is None:
                    transform = (
                        Transform.objects.filter(
                            key="__lamindb_record_export__", kind="function"
                        )
                        .order_by("created_at")
                        .first()
                    )
                if transform is None:
                    transform, _ = Transform.objects.get_or_create(
                        uid=export_transform_uid,
                        defaults={
                            "key": "__lamindb_record_export__",
                            "kind": "function",
                        },
                    )
                elif transform.uid != export_transform_uid:
                    transform.uid = export_transform_uid
                    transform.save()
                # Export is a discrete user action, so always create a new run.
                # Repeated `.save()` transfers share one bookkeeping run.
                # `sync()` creates its own run per call.
                run = Run(
                    transform=transform,
                    initiated_by_run=initiated_by_run,
                    status="started",
                )
                run.space = self.space
                run.save()  # type: ignore
                run.initiated_by_run = initiated_by_run  # available in memory
            else:
                run = context.run
        else:
            run = None
        self._export_run = run

    @class_and_instance_method
    def to_dataframe(
        cls_or_self,
        recurse: bool = False,
        is_run_input: bool | Run | None = None,
        link_individual_inputs: bool = True,
        use_export_run: bool = False,
        **kwargs,
    ) -> pd.DataFrame:
        """Export to a pandas DataFrame.

        This is roughly equivalent to::

            ln.Record.filter(type=sample_type).to_dataframe(include="features")

        `to_dataframe()` ensures that the columns are ordered according to the schema of the type and encodes fields like `uid` and `name`.

        When the record frame schema defines :attr:`~lamindb.Schema.index`, the index feature is
        placed on `df.index` (named after the feature) and encoded metadata columns
        (`__lamindb_record_id__`, `__lamindb_record_uid__`, `__lamindb_record_name__`, etc.)
        are omitted. Record frames without `index` keep the previous export behavior.

        Example:

            Export all data records in a record frame::

                samplesheet.to_dataframe()

        Args:
            recurse: Whether to include data records of sub-types recursively.
            is_run_input: Whether to track the record as a run input.
            link_individual_inputs: Whether to link all exported data records as
                inputs of the run. If `False`, only links the record page or record frame.
            use_export_run: Whether to create and use a mediating
                `__lamindb_record_export__` run for lineage.
            **kwargs: Keyword arguments passed to :meth:`~lamindb.models.QuerySet.to_dataframe`.
        """
        if isinstance(cls_or_self, type):
            return type(cls_or_self).to_dataframe(cls_or_self, **kwargs)  # type: ignore
        if not cls_or_self.is_type:
            raise TypeError(
                "to_dataframe() can only be called on the class or on record type instance."
            )
        self = cls_or_self
        assert self.is_type, "Only types can be exported as dataframes"  # noqa: S101

        branch_ids = get_default_branch_ids(db=self._state.db)
        qs = (
            self.query_records()
            if recurse
            else self.records.filter(branch_id__in=branch_ids)
        )
        kwargs.setdefault("include", "features")
        df = qs.to_dataframe(
            is_run_input=is_run_input,
            link_individual_inputs=link_individual_inputs,
            _record_type=self,
            use_export_run=use_export_run,
            **kwargs,
        )
        self._export_run = getattr(qs, "_record_export_run", None)
        return df

    def to_artifact(
        self,
        key: str | None = None,
        suffix: str | None = None,
        is_run_input: bool | Run | None = None,
        link_individual_inputs: bool = True,
        **kwargs,
    ) -> Artifact:
        """Calls `to_dataframe()` to create an artifact.

        The format defaults to `.csv` unless `suffix` is passed or `key` specifies another format.

        The `key` defaults to `lamindb_record_exports/{type_path}{suffix}` unless a
        `key` is passed. `type_path` is this record's full type hierarchy from the
        root type to this record, joined by `/`.

        When the record frame schema defines :attr:`~lamindb.Schema.index`, the CSV is written
        with `index=True` so the index feature is preserved on export.

        Example:

            Export all data records in a record frame to an artifact::

                recordframe.to_artifact()

        Args:
            key: The artifact key.
            suffix: The suffix to append to the default key if no key is passed.
            is_run_input: Whether to track the record as a run input.
            link_individual_inputs: Whether to link all exported data records as
                inputs of the export run. If `False`, only links the record page or record frame.
            **kwargs: Keyword arguments passed to :meth:`~lamindb.models.Record.to_dataframe`.
        """
        assert self.is_type, "Only types can be exported as artifacts."
        assert key is None or suffix is None, "Only one of key or suffix can be passed."
        if key is None:
            suffix = ".csv" if suffix is None else suffix
            key = _default_record_export_key(self, suffix)
        description = f": {self.description}" if self.description is not None else ""
        return Artifact.from_dataframe(
            self.to_dataframe(
                is_run_input=is_run_input,
                link_individual_inputs=link_individual_inputs,
                use_export_run=True,
                **kwargs,
            ),
            key=key,
            description=f"Export of record type {self.uid}{description}",
            schema=self.schema,
            csv_kwargs={
                "index": self.schema is not None and self.schema.index is not None
            },
            run=self._export_run,
            space=self.space,
        ).save()


# for storing JSON values in records
class RecordJson(BaseSQLRecord, IsLink):
    id: int = models.BigAutoField(primary_key=True)
    record: Record = ForeignKey(Record, CASCADE, related_name="values_json")
    feature: Feature = ForeignKey(Feature, PROTECT, related_name="links_recordjson")
    value: Any = JSONField(default=None, db_default=None)

    class Meta:
        app_label = "lamindb"
        # a list is modeled as a list in json, hence no multi-value association for the same feature unlike for
        # categorical/relational values
        unique_together = ("record", "feature")


# for storing record-like values in records
class RecordRecord(BaseSQLRecord, IsLink):
    id: int = models.BigAutoField(primary_key=True)
    record: Record = ForeignKey(Record, CASCADE, related_name="values_record")
    feature: Feature = ForeignKey(Feature, PROTECT, related_name="links_recordrecord")
    value: Record = ForeignKey(Record, PROTECT, related_name="links_record")

    class Meta:
        app_label = "lamindb"
        unique_together = ("record", "feature", "value")


# for storing ulabel-like values in records
class RecordULabel(BaseSQLRecord, IsLink):
    id: int = models.BigAutoField(primary_key=True)
    record: Record = ForeignKey(Record, CASCADE, related_name="values_ulabel")
    feature: Feature = ForeignKey(Feature, PROTECT, related_name="links_recordulabel")
    value: ULabel = ForeignKey(ULabel, PROTECT, related_name="links_record")

    class Meta:
        # allows linking exactly one record to one ulabel per feature, because we likely don't want to have Many
        app_label = "lamindb"
        unique_together = ("record", "feature", "value")


# for storing user-like values in records
class RecordUser(BaseSQLRecord, IsLink):
    id: int = models.BigAutoField(primary_key=True)
    record: Record = ForeignKey(Record, CASCADE, related_name="values_user")
    feature: Feature = ForeignKey(Feature, PROTECT, related_name="links_recorduser")
    value: User = ForeignKey(User, PROTECT, related_name="links_record")

    class Meta:
        # allows linking exactly one record to one user per feature, because we likely don't want to have Many
        app_label = "lamindb"
        unique_together = ("record", "feature", "value")


# for storing run-like values in records
class RecordRun(BaseSQLRecord, IsLink):
    id: int = models.BigAutoField(primary_key=True)
    record: Record = ForeignKey(Record, CASCADE, related_name="values_run")
    feature: Feature = ForeignKey(Feature, PROTECT, related_name="links_recordrun")
    value: Run = ForeignKey(Run, PROTECT, related_name="links_in_record")

    class Meta:
        # allows linking several records to a single run for the same feature because we'll likely need this
        app_label = "lamindb"
        unique_together = ("record", "feature", "value")


# for annotating runs with records
class RunRecord(BaseSQLRecord, IsLink):
    id: int = models.BigAutoField(primary_key=True)
    run: Run = ForeignKey(Run, CASCADE, related_name="links_record")
    record: Record = ForeignKey(Record, PROTECT, related_name="links_run")
    feature: Feature = ForeignKey(
        Feature, PROTECT, null=True, related_name="links_runrecord"
    )
    created_at: datetime = DateTimeField(
        editable=False, db_default=models.functions.Now(), db_index=True
    )
    created_by: User = ForeignKey(
        "lamindb.User", PROTECT, default=current_user_id, related_name="+"
    )

    class Meta:
        app_label = "lamindb"
        constraints = [
            models.UniqueConstraint(
                fields=["run", "record", "feature"],
                condition=models.Q(feature__isnull=False),
                name="unique_runrecord",
            ),
            models.UniqueConstraint(
                fields=["run", "record"],
                condition=models.Q(feature__isnull=True),
                name="unique_runrecord_null_feature",
            ),
        ]


# for storing artifact-like values in records
class RecordArtifact(BaseSQLRecord, IsLink):
    id: int = models.BigAutoField(primary_key=True)
    record: Record = ForeignKey(Record, CASCADE, related_name="values_artifact")
    feature: Feature = ForeignKey(Feature, PROTECT, related_name="links_recordartifact")
    value: Artifact = ForeignKey(Artifact, PROTECT, related_name="links_in_record")

    class Meta:
        app_label = "lamindb"
        unique_together = ("record", "feature", "value")


# for annotating artifacts with records
class ArtifactRecord(BaseSQLRecord, IsLink, TracksRun):
    id: int = models.BigAutoField(primary_key=True)
    artifact: Artifact = ForeignKey(Artifact, CASCADE, related_name="links_record")
    record: Record = ForeignKey(Record, PROTECT, related_name="links_artifact")
    feature: Feature = ForeignKey(
        Feature, PROTECT, null=True, related_name="links_artifactrecord"
    )

    class Meta:
        app_label = "lamindb"
        constraints = [
            models.UniqueConstraint(
                fields=["artifact", "record", "feature"],
                condition=models.Q(feature__isnull=False),
                name="unique_artifactrecord",
            ),
            models.UniqueConstraint(
                fields=["artifact", "record"],
                condition=models.Q(feature__isnull=True),
                name="unique_artifactrecord_null_feature",
            ),
        ]


# for storing collection-like values in records
class RecordCollection(BaseSQLRecord, IsLink):
    id: int = models.BigAutoField(primary_key=True)
    record: Record = ForeignKey(Record, CASCADE, related_name="values_collection")
    feature: Feature = ForeignKey(
        Feature, PROTECT, related_name="links_recordcollection"
    )
    value: Collection = ForeignKey(Collection, PROTECT, related_name="links_in_record")

    class Meta:
        app_label = "lamindb"
        unique_together = ("record", "feature", "value")


# for annotating collections with records
class CollectionRecord(BaseSQLRecord, IsLink, TracksRun):
    id: int = models.BigAutoField(primary_key=True)
    collection: Collection = ForeignKey(
        Collection, CASCADE, related_name="links_record"
    )
    record: Record = ForeignKey(Record, PROTECT, related_name="links_collection")
    feature: Feature = ForeignKey(
        Feature, PROTECT, null=True, related_name="links_collectionrecord"
    )

    class Meta:
        app_label = "lamindb"
        constraints = [
            models.UniqueConstraint(
                fields=["collection", "record", "feature"],
                condition=models.Q(feature__isnull=False),
                name="unique_collectionrecord",
            ),
            models.UniqueConstraint(
                fields=["collection", "record"],
                condition=models.Q(feature__isnull=True),
                name="unique_collectionrecord_null_feature",
            ),
        ]


# for storing transform-like values in records
class RecordTransform(BaseSQLRecord, IsLink):
    id: int = models.BigAutoField(primary_key=True)
    record: Record = ForeignKey(Record, CASCADE, related_name="values_transform")
    feature: Feature = ForeignKey(
        Feature, PROTECT, related_name="links_recordtransform"
    )
    value: Transform = ForeignKey(Transform, PROTECT, related_name="links_in_record")

    class Meta:
        app_label = "lamindb"
        unique_together = ("record", "feature", "value")


# for annotating transforms with records
class TransformRecord(BaseSQLRecord, IsLink, TracksRun):
    id: int = models.BigAutoField(primary_key=True)
    transform: Transform = ForeignKey(Transform, CASCADE, related_name="links_record")
    record: Record = ForeignKey(Record, PROTECT, related_name="links_transform")
    feature: Feature = ForeignKey(
        Feature, PROTECT, null=True, related_name="links_transformrecord"
    )
    created_at: datetime = DateTimeField(
        editable=False, db_default=models.functions.Now()
    )
    created_by: User = ForeignKey(
        "lamindb.User", PROTECT, default=current_user_id, related_name="+"
    )

    class Meta:
        app_label = "lamindb"
        constraints = [
            models.UniqueConstraint(
                fields=["transform", "record", "feature"],
                condition=models.Q(feature__isnull=False),
                name="unique_transformrecord",
            ),
            models.UniqueConstraint(
                fields=["transform", "record"],
                condition=models.Q(feature__isnull=True),
                name="unique_transformrecord_null_feature",
            ),
        ]
