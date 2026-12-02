# ruff: noqa: TC004
from __future__ import annotations

from collections import defaultdict
from collections.abc import Iterable
from datetime import date, datetime
from itertools import compress
from pathlib import Path
from typing import TYPE_CHECKING, Any, cast

from django.contrib.postgres.aggregates import ArrayAgg
from django.db import connections, transaction
from django.db.models import Aggregate, JSONField, Subquery
from django.db.models.expressions import OrderBy, RawSQL
from django.db.utils import IntegrityError
from lamindb_setup import logger
from lamindb_setup.core.upath import UPath
from lamindb_setup.errors import ModuleWasntConfigured
from rich.table import Column, Table
from rich.text import Text
from rich.tree import Tree

from lamindb.base.dtypes import (
    UTC_DATETIME_DTYPE,
    is_datetime_dtype,
    is_exact_datetime_dtype,
)
from lamindb.base.utils import concrete_model, get_registry_name
from lamindb.errors import DoesNotExist, InvalidArgument, ValidationError
from lamindb.models._from_values import (
    _format_values,
    build_not_validated_values_message,
)
from lamindb.models._transfer import (
    REGISTRY_UNIQUE_FIELD,
    transfer_fk_to_default_db_bulk,
    transfer_to_default_db,
)
from lamindb.models.feature import (
    _normalize_feature_value,
    serialize_pandas_dtype,
    suggest_categorical_for_str_iterable,
)
from lamindb.models.has_parents import keep_topmost_matches
from lamindb.models.save import save
from lamindb.models.schema import Schema, external_slot_schema
from lamindb.models.sqlrecord import get_name_field

from ._describe import (
    NAME_WIDTH,
    TYPE_WIDTH,
    VALUES_WIDTH,
    describe_header,
    format_rich_tree,
)
from ._django import SCHEMA_MEMBER_PREVIEW_LIMIT, get_artifact_or_run_with_related
from ._label_manager import _get_labels
from ._relations import (
    dict_related_model_to_related_name,
)
from .feature import Feature, FeaturePredicate, JsonValue, parse_dtype
from .sqlrecord import BaseSQLRecord, SQLRecord

if TYPE_CHECKING:
    from rich.tree import Tree

    from lamindb.base.types import FieldAttr
    from lamindb.curators.core import CatVector
    from lamindb.models import (
        Artifact,
        Collection,
        IsLink,
    )
    from lamindb.models.query_set import BasicQuerySet, SQLRecordList

    from ..base.types import SimpleDvalue
    from .record import Record
    from .run import Run


def get_accessor_by_registry_(host: Artifact | Collection) -> dict:
    dictionary = {
        field.related_model.__get_name_with_module__(): field.name
        for field in host._meta.related_objects
    }
    dictionary["Feature"] = "features"
    dictionary["ULabel"] = "ulabels"
    dictionary["Record"] = "records"
    return dictionary


def get_schema_by_slot_(host: Artifact) -> dict[str, Schema]:
    if host._state.adding:
        return {}
    host_db = host._state.db
    kwargs = {"artifact_id": host.id}
    # otherwise, we need a query
    links_schema = (
        host.schemas.through.objects.using(host_db)
        .filter(**kwargs)
        .select_related("schema")
    )
    return {fsl.slot: fsl.schema for fsl in links_schema}


def get_label_links(
    host: Artifact | Collection, registry: str, feature: Feature
) -> BasicQuerySet:
    kwargs = {"artifact_id": host.id, "feature_id": feature.id}
    link_records = (
        getattr(host, host.features._accessor_by_registry[registry])  # type: ignore
        .through.objects.using(host._state.db)
        .filter(**kwargs)
    )
    return link_records


def get_schema_links(host: Artifact | Collection) -> BasicQuerySet:
    kwargs = {"artifact_id": host.id}
    links_schema = host.schemas.through.objects.filter(**kwargs)
    return links_schema


def get_link_attr(
    link: IsLink | type[IsLink],
    data: Artifact | Collection | Run | type,
) -> str:
    link_model_name = link.__class__.__name__
    if link_model_name in {"Registry", "ModelBase"}:  # we passed the type of the link
        link_model_name = link.__name__  # type: ignore
    if link_model_name.startswith("Record") or link_model_name == "ArtifactArtifact":
        return "value"
    host_name = get_registry_name(data)
    return link_model_name.replace(host_name, "").lower()


def get_categorical_link_info(
    host_class: type[SQLRecord],
    label_registry: type[SQLRecord],
    instance: str | None = None,
) -> tuple[type[SQLRecord], str, str]:
    """Resolve (link_model, value_field_name, filter_accessor_name) for (host_class, label_registry).

    Used by filter_base (categorical path) and _add_label_feature_links.
    """
    host_name = get_registry_name(host_class).lower()
    host_model = concrete_model(host_class)
    # Keep the passed class name for the error. Link resolution uses the concrete
    # registries, so a proxy label matches the FK target it shares a table with.
    label_name = label_registry.__name__
    label_registry = concrete_model(label_registry)

    if host_name == "record":
        d = dict_related_model_to_related_name(
            host_model, links=True, instance=instance
        )
        for rel in host_model._meta.related_objects:
            link_model = rel.related_model
            key = link_model.__get_name_with_module__()
            if key not in d:
                continue
            if not hasattr(link_model, "feature_id") or not hasattr(
                link_model, "value"
            ):
                continue
            value_fk = link_model._meta.get_field("value")
            if (
                value_fk.remote_field is None
                or concrete_model(value_fk.remote_field.model) is not label_registry
            ):
                continue
            accessor = d[key]
            return (link_model, "value", accessor)
        raise ValueError(
            f"No categorical link model for Record + {label_name}. "
            "Ensure the label registry has a Record* link model (e.g. RecordRecord, RecordULabel) "
            "or a bionty link model (e.g. RecordCellLine) in loaded schema modules."
        )

    # Artifact, Run, or Collection
    attr_map = {
        "artifact": "artifacts",
        "run": "runs",
        "collection": "collections",
    }
    attr = attr_map.get(host_name)
    if not attr or not hasattr(label_registry, attr):
        raise ValueError(
            f"{label_registry.__name__} has no {attr or host_name!r} relation; "
            "cannot resolve categorical link for this host."
        )
    through = getattr(label_registry, attr).through
    link_model = through
    host_fk = host_name  # "artifact", "run", "collection"
    value_field = get_link_attr(link_model, host_class)
    filter_accessor = getattr(link_model, host_fk).field._related_name
    return (link_model, value_field, filter_accessor)


def strip_cat(feature_dtype: str | None) -> str:
    # Feature-type schemas leave `schema.dtype` unset when member dtypes differ.
    if not feature_dtype or "cat[" not in feature_dtype:
        return feature_dtype or ""
    parts = feature_dtype.split("cat[")
    return "".join(part[:-1] if i != 0 else part for i, part in enumerate(parts))


def _normalize_user_records_for_field_value(
    value: Any,
    *,
    field_name: str,
    feature_name: str,
) -> Any:
    from .run import User

    def _normalize_one(item: Any) -> Any:
        if isinstance(item, User):
            field_value = getattr(item, field_name, None)
            if field_value is None or (
                isinstance(field_value, str) and field_value.strip() == ""
            ):
                raise ValidationError(
                    f"Cannot annotate feature '{feature_name}' with User lacking "
                    f"a non-empty '{field_name}' value."
                )
            return field_value
        return item

    if isinstance(value, (list, tuple, set)):
        normalized = [_normalize_one(item) for item in value]
        if isinstance(value, tuple):
            return tuple(normalized)
        if isinstance(value, set):
            return set(normalized)
        return normalized
    return _normalize_one(value)


def _link_relation_annotates_host(rel: Any) -> bool:
    """Whether this reverse relation is the annotated object, not the label.

    `RecordArtifact.record` is the annotated record and `value` is the artifact.
    `ArtifactRecord.record` is the label on an artifact. Both foreign keys are
    named `record_id`, so filtering every `record_id` treats the artifact's
    feature as a feature of the record.
    """
    field_name = rel.field.name
    if field_name == "value":
        return False
    field_names = {field.name for field in rel.related_model._meta.fields}
    if "value" not in field_names and field_name in {"record", "ulabel"}:
        return False
    return True


def _host_feature_objects_from_links(host: Any) -> list[Feature]:
    """Features that annotate `host`, identified by link rows rather than name."""
    host_db = host._state.db
    host_id = host.id
    if host_id is None:
        return []
    feature_ids: set[int] = set()
    for rel in host._meta.related_objects:
        link_model = rel.related_model
        if not hasattr(link_model, "feature_id"):
            continue
        if not _link_relation_annotates_host(rel):
            continue
        feature_ids.update(
            link_model.objects.using(host_db)
            .filter(**{rel.field.attname: host_id})
            .values_list("feature_id", flat=True)
        )
    json_values = getattr(host, "json_values", None)
    if json_values is not None:
        feature_ids.update(json_values.values_list("feature_id", flat=True))
    feature_ids.discard(None)
    if not feature_ids:
        return []
    return list(Feature.objects.using(host_db).filter(id__in=feature_ids))


def _record_feature_objects_from_links(record: Any) -> list[Feature]:
    return _host_feature_objects_from_links(record)


def format_dtype_for_display(dtype_str: str) -> str:
    """Format dtype string for display, replacing Record[uid] or ULabel[uid] with Record[TypeName] or ULabel[TypeName]."""
    from .feature import parse_dtype
    from .record import Record
    from .ulabel import ULabel

    # Check if this is a Record[uid] or ULabel[uid] format
    if ("Record[" in dtype_str or "ULabel[" in dtype_str) and "]" in dtype_str:
        try:
            parsed = parse_dtype(dtype_str)
            if parsed and parsed[0].get("type_uid"):
                type_uid = parsed[0]["type_uid"]
                registry_str = parsed[0].get("registry_str", "")
                try:
                    # Determine which registry to use
                    if registry_str == "Record":
                        record_type = Record.get(uid=type_uid)
                        # Replace Record[uid] with Record[TypeName]
                        dtype_str = dtype_str.replace(
                            f"Record[{type_uid}]", f"Record[{record_type.name}]"
                        )
                    elif registry_str == "ULabel":
                        record_type = ULabel.get(uid=type_uid)
                        # Replace ULabel[uid] with ULabel[TypeName]
                        dtype_str = dtype_str.replace(
                            f"ULabel[{type_uid}]", f"ULabel[{record_type.name}]"
                        )
                except Exception as e:
                    # If we can't find the record, just return the original
                    logger.debug(
                        f"Could not find {registry_str} with uid '{type_uid}' for display formatting: {e}"
                    )
        except Exception as e:
            # If parsing fails, return the original
            logger.debug(
                f"Could not parse dtype string '{dtype_str}' for display formatting: {e}"
            )
    return dtype_str


# Custom aggregation for SQLite
class JsonGroupArray(Aggregate):
    function = "JSON_GROUP_ARRAY"
    template = "%(function)s(JSON(%(expressions)s))"
    output_field = JSONField()


def custom_aggregate(field, using: str):
    if connections[using].vendor == "postgresql":
        return ArrayAgg(field)
    else:
        return JsonGroupArray(field)


def get_categoricals_postgres(
    self: Artifact | Collection | Run,
    related_data: dict | None = None,
) -> dict[tuple[str, str], set[str]]:
    """Get categorical features and their values using PostgreSQL-specific optimizations."""
    if related_data is None:
        if get_registry_name(self) in {"Artifact", "Run", "Record"}:
            artifact_meta = get_artifact_or_run_with_related(
                self, include_feature_link=True, include_m2m=True
            )
            related_data = artifact_meta.get("related_data", {})
        else:
            related_data = {}

    # Process m2m data
    m2m_data = related_data.get("m2m", {}) if related_data else {}
    # e.g. m2m_data = {'tissues': {1: {'id': 1, 'uid': '1fIFAQJY', 'abbr': None, 'name': 'brain', 'tissue': 1, 'feature': 1, 'ontology_id': 'UBERON:0000955', 'tissue_display': 'brain'}, 10: {'id': 2, 'uid': '7Tt4iEKc', 'abbr': None, 'name': 'lung', 'tissue': 10, 'feature': 1, 'ontology_id': 'UBERON:0002048', 'tissue_display': 'lung'}}, 'cell_types': {1: {'id': 1, 'uid': '3QnZfoBk', 'abbr': None, 'name': 'neuron', 'feature': 2, 'celltype': 1, 'ontology_id': 'CL:0000540', 'celltype_display': 'neuron'}}}
    # e.g. {'tissue': {1: {'id': 1, 'uid': '1fIFAQJY', 'abbr': None, 'name': 'brain', 'tissue': 1, 'feature': 1, 'ontology_id': 'UBERON:0000955', 'tissue_display': 'brain'}, 10: {'id': 2, 'uid': '7Tt4iEKc', 'abbr': None, 'name': 'lung', 'tissue': 10, 'feature': 1, 'ontology_id': 'UBERON:0002048', 'tissue_display': 'lung'}}, 'celltype': {1: {'id': 1, 'uid': '3QnZfoBk', 'abbr': None, 'name': 'neuron', 'feature': 2, 'celltype': 1, 'ontology_id': 'CL:0000540', 'celltype_display': 'neuron'}}}
    # integers are the ids of the related labels
    m2m_name = {}
    if not get_registry_name(self) == "Record":
        for related_name, values in m2m_data.items():
            link_model = getattr(self.__class__, related_name).through
            related_model_name = link_model.__name__.replace(
                get_registry_name(self), "", 1
            ).lower()
            if related_model_name == "artifact":
                related_model_name = "value"
            m2m_name[related_model_name] = values
    else:
        m2m_name = related_data.get("m2m", {})

    # Get feature information
    links_data = related_data.get("link", {}) if related_data else {}
    # e.g. feature_dict = {1: ('tissue', 'cat[bionty.Tissue.ontology_id]'), 2: ('cell_type', 'cat[bionty.CellType]')}
    feature_dict = {
        id: (name, dtype)
        for id, name, dtype in Feature.connect(self._state.db).values_list(
            "id", "name", "_dtype_str"
        )
    }

    # Build result dictionary
    result = {}  # type: ignore
    for link_name, link_values in links_data.items():
        related_name = link_name.removeprefix("links_").replace("_", "")
        if not link_values:
            continue
        # sort by the order on the link table, important for list dtypes
        for link_value in sorted(link_values, key=lambda x: x.get("id")):
            feature_id = link_value.get("feature")
            if feature_id is None:
                continue
            feature_name, feature_dtype = feature_dict.get(feature_id)
            feature_field = parse_dtype(feature_dtype)[0]["field_str"]
            if not get_registry_name(self) == "Record":
                label_id = link_value.get(related_name)
                label_name = (
                    m2m_name.get(related_name, {}).get(label_id, {}).get(feature_field)
                )
            else:
                label_name = link_value.get(feature_field)
            if label_name:
                dict_key = (feature_name, feature_dtype)
                if dict_key not in result:
                    result[dict_key] = (
                        set() if not feature_dtype.startswith("list[cat") else []
                    )
                if feature_dtype.startswith("list[cat"):
                    result[dict_key].append(label_name)
                else:
                    result[dict_key].add(label_name)
    return dict(result)


def _python_scalar(value: Any) -> Any:
    """Unwrap a numpy scalar so it matches the string or number that was passed in."""
    import numpy as np

    if isinstance(value, np.generic):
        return value.item()
    return value


def _label_records_in_value_order(label_records, values, field_name: str) -> list:
    """Order label records to follow ``values``.

    ``from_values`` and ``__in`` filters return database order. PostgreSQL does
    not promise that order, so a list feature was stored in whatever order the
    lookup happened to return.
    """
    records = list(label_records)
    if isinstance(values, (str, bytes)) or not hasattr(values, "__iter__"):
        return records
    buckets: dict[Any, list] = defaultdict(list)
    for record in records:
        buckets[_python_scalar(getattr(record, field_name, None))].append(record)
    ordered: list = []
    for value in values:
        bucket = buckets.get(_python_scalar(value))
        if bucket:
            ordered.append(bucket.pop(0))
    for bucket in buckets.values():
        ordered.extend(bucket)
    return ordered


def get_categoricals_sqlite(
    self: Artifact | Collection,
) -> dict[tuple[str, str], set[str]]:
    """Get categorical features and their values using the default approach."""
    from .query_set import get_default_branch_ids

    result = {}  # type: ignore
    for _, links in _get_labels(self, links=True, instance=self._state.db).items():
        # Link-table pk order is the order the list was written in.
        if hasattr(links, "order_by"):
            links = links.order_by("pk")
        for link in links:
            link_name = link.__class__.__name__
            if link_name == "RecordJson":
                continue
            # ArtifactRecord and RunRecord point at this record as a label.
            # The feature belongs to the artifact or run. Postgres skips these
            # link models when the host is a record; SQLite has to do the same.
            if get_registry_name(self) == "Record" and not link_name.startswith(
                "Record"
            ):
                continue
            if hasattr(link, "feature_id") and link.feature_id is not None:
                feature = Feature.objects.using(self._state.db).get(id=link.feature_id)
                dtype_str = feature._dtype_str
                parsed = parse_dtype(dtype_str)[0]
                feature_field = parsed["field_str"]
                link_attr = get_link_attr(link, self)
                label = getattr(link, link_attr)
                # Annotation links such as ArtifactRecord are visible from the
                # record, but the feature belongs to the artifact or run.
                # Reverse values_through reads those links separately.
                registry = parsed.get("registry")
                if isinstance(registry, type) and not isinstance(label, registry):
                    continue
                if hasattr(label, "branch_id"):
                    if label.branch_id not in get_default_branch_ids(db=self._state.db):
                        continue
                label_name = getattr(label, feature_field)
                dict_key = (feature.name, dtype_str)
                if dict_key not in result:
                    result[dict_key] = (
                        set() if not dtype_str.startswith("list[cat") else []
                    )
                if dtype_str.startswith("list[cat"):
                    result[dict_key].append(label_name)
                else:
                    result[dict_key].add(label_name)
    return dict(result)


def get_non_categoricals(
    self,
) -> dict[tuple[str, str], set[Any]]:
    """Get non-categorical features and their values."""
    import pandas as pd

    from .artifact import Artifact
    from .record import Record
    from .run import Run

    non_categoricals = {}

    if self.id is not None and isinstance(self, (Artifact, Run, Record)):
        if isinstance(self, Record):
            json_values = self.values_json.values(
                "feature__name", "feature___dtype_str", "value"
            ).order_by("feature__name")
        else:
            json_values = (
                self.json_values.values("feature__name", "feature___dtype_str")
                .annotate(values=custom_aggregate("value", self._state.db))
                .order_by("feature__name")
            )

        for fv in json_values:
            feature_name = fv["feature__name"]
            feature_dtype = fv["feature___dtype_str"]
            if isinstance(self, Record):
                values = fv["value"]
            else:
                values = fv["values"]

            # A JSON link table (e.g. RecordJson) must only hold non-categorical
            # (scalar/JSON) values. A categorical dtype here means the value was
            # written to the wrong link table -- it belongs in a relational link
            # table such as RecordRecord -- e.g. by bypassing the validated API.
            # Surface it loudly instead of silently displaying an invalid entry.
            if feature_dtype is not None and (
                feature_dtype.startswith("cat") or feature_dtype.startswith("list[cat")
            ):
                raise ValidationError(
                    f"invalid entry for feature {feature_name!r}: it has the "
                    f"categorical dtype {format_dtype_for_display(feature_dtype)!r}, so "
                    f"its value must be stored as a relational link (in a link table "
                    f"such as RecordRecord), but the value {values!r} was found stored "
                    f"as raw JSON in the RecordJson link table. This typically happens "
                    f"when a value is written without going through the validated API. "
                    f"Fix it by re-writing the value via the validated API, e.g.\n"
                    f"    record.features.set_values({{{feature_name!r}: <value>}})"
                )

            # Aggregation wraps Artifact and Run JSON values in a list.
            # Scalars are converted to sets below; dict and list features must be
            # unwrapped here instead. Records store one JSON value directly, so a
            # one-element list such as [3] is the annotation, not an aggregate wrapper.
            if (
                not isinstance(self, Record)
                and isinstance(values, list)
                and len(values) == 1
                and (feature_dtype == "dict" or feature_dtype.startswith("list"))
            ):
                values = values[0]

            # Convert single values to sets
            if not isinstance(values, (list, dict, set)):
                values = {values}
            elif (
                isinstance(values, list)
                and feature_dtype != "dict"
                and not feature_dtype.startswith("list")
            ):
                try:
                    values = set(values)
                except TypeError:
                    # TypeError: unhashable type: 'list' if values is list[list]
                    pass

            # Handle special datetime types
            if is_datetime_dtype(feature_dtype):
                values = {datetime.fromisoformat(value) for value in values}
            if feature_dtype == "date":
                # date.fromisoformat() cannot handle cases like 2025-01-17T00:00:00.000Z
                values = {
                    pd.to_datetime(value, format="ISO8601").date() for value in values
                }
            non_categoricals[(feature_name, feature_dtype)] = values

    return non_categoricals


def create_feature_table(
    name: str, registry_str: str, data: list, show_header: bool = False
) -> Table:
    """Create a Rich table for a feature group."""
    table = Table(
        Column(name, style="", no_wrap=True, width=NAME_WIDTH),
        Column(registry_str, style="dim", no_wrap=True, width=TYPE_WIDTH),
        Column("", width=VALUES_WIDTH, no_wrap=True),
        show_header=show_header,
        box=None,
        pad_edge=False,
    )
    for feature_name, dtype, values in data:
        table.add_row(Text(feature_name), dtype, Text(values))
    return table


def get_features_data(
    self: Artifact | Run | Record,
    related_data: dict | None = None,
    to_dict: bool = False,
    external_only: bool = False,
    schema_member_preview_limit: int = SCHEMA_MEMBER_PREVIEW_LIMIT,
):
    from .artifact import Artifact

    dictionary: dict[str, Any] = {}

    if self._state.adding:
        if to_dict:
            return dictionary
        else:
            raise NotImplementedError

    # feature sets
    schema_data: dict[str, tuple[str, list[str]]] = {}
    feature_data: dict[str, tuple[str, list[str]]] = {}
    if not to_dict and isinstance(self, Artifact):
        if self.id is not None and connections[self._state.db].vendor == "postgresql":
            if not related_data:
                artifact_meta = get_artifact_or_run_with_related(
                    self,
                    include_schema=True,
                    include_m2m=True,
                    include_feature_link=True,
                )
                related_data = artifact_meta.get("related_data", {})
            fs_data = related_data.get("m2m_schemas", {}) if related_data else {}
            for fs_id, (slot, data) in fs_data.items():
                for registry_str, feature_names in data.items():
                    # prevent projects show up as features
                    if registry_str == "Project":
                        continue
                    schema = Schema.objects.using(self._state.db).get(id=fs_id)
                    schema_data[slot] = (schema, feature_names)
                    for feature_name in feature_names:
                        feature_data[feature_name] = (slot, registry_str)
            schema_data.update(
                {
                    slot: (schema, schema.n_members)  # type: ignore
                    for slot, schema in get_schema_by_slot_(self).items()
                    if slot not in schema_data
                }
            )
        else:
            for slot, schema in get_schema_by_slot_(self).items():
                features = schema.members
                if features.exists():
                    # features.first() is a lot slower than features[0] here
                    name_field = get_name_field(features[0])
                    feature_names = list(
                        features.values_list(name_field, flat=True)[
                            :schema_member_preview_limit
                        ]
                    )
                    schema_data[slot] = (schema, feature_names)
                    for feature_name in feature_names:
                        feature_data[feature_name] = (slot, schema.itype)
                else:
                    schema_data[slot] = (schema, schema.n_members)

    internal_feature_names = {}
    if isinstance(self, Artifact):
        # `itype="Feature"` and feature-type scopes (`Feature[<uid>]`).
        # Both store a dtype on each member; `schema.dtype` stays None.
        inferred_schemas = self.schemas.filter(itype__startswith="Feature")
        if len(inferred_schemas) > 0:
            for schema in inferred_schemas:
                # Use _dtype_str instead of dtype, and format for display
                feature_dtypes = dict(schema.members.values_list("name", "_dtype_str"))
                # Format Record[uid] to Record[TypeName] for display
                formatted_dtypes = {
                    name: format_dtype_for_display(dtype_str) if dtype_str else ""
                    for name, dtype_str in feature_dtypes.items()
                }
                internal_feature_names.update(formatted_dtypes)

    # categorical feature values
    # Get the categorical data using the appropriate method
    # e.g. categoricals = {('tissue', 'cat[bionty.Tissue.ontology_id]'): {'brain'}, ('cell_type', 'cat[bionty.CellType]'): {'neuron'}}
    if not self._state.adding and connections[self._state.db].vendor == "postgresql":
        categoricals = get_categoricals_postgres(
            self,
            related_data=related_data,
        )
    else:
        categoricals = get_categoricals_sqlite(
            self,
        )

    # Get non-categorical features
    non_categoricals = get_non_categoricals(
        self,
    )

    internal_feature_labels = {}
    external_data = []
    for features, is_categoricals in [(categoricals, True), (non_categoricals, False)]:
        for (feature_name, feature_dtype), values in sorted(features.items()):
            # Handle dictionary conversion
            if feature_dtype.startswith(("list", "dict")):
                converted_values = values
            else:
                converted_values = values if len(values) > 1 else next(iter(values))
            if to_dict:
                dictionary[feature_name] = converted_values
                continue

            # Format message
            if is_categoricals and isinstance(converted_values, set):
                printed_values = _format_values(
                    sorted(converted_values), n=10, quotes=False
                )
            elif (
                not is_categoricals
                and not feature_dtype.startswith(("list", "dict"))
                and isinstance(converted_values, set)
            ):
                printed_values = _format_values(
                    sorted(converted_values), n=10, quotes=False
                )
            else:
                printed_values = str(converted_values)

            # Format dtype for display (replace Record[uid] with Record[TypeName])
            display_dtype = format_dtype_for_display(feature_dtype)

            # Sort into internal/external
            feature_info = (
                feature_name,
                Text(strip_cat(display_dtype), style="dim"),
                printed_values,
            )
            if feature_name in internal_feature_names:
                internal_feature_labels[feature_name] = feature_info
            else:
                external_data.append(feature_info)

    if to_dict:
        if get_registry_name(self) == "Record":
            from .record import inject_index_into_feature_dict

            inject_index_into_feature_dict(self, dictionary)
        if external_only:
            return {
                k: v for k, v in dictionary.items() if k not in internal_feature_names
            }
        else:
            return dictionary
    if get_registry_name(self) == "Record":
        _append_values_through_describe_rows(
            self, external_data, internal_feature_labels
        )
    return (
        internal_feature_labels,
        feature_data,
        schema_data,
        internal_feature_names,
        external_data,
    )


def _append_values_through_describe_rows(
    record: Record,
    external_data: list,
    internal_feature_labels: dict,
) -> None:
    """Add `values_through` features to describe rows.

    `get_values()` already calls `inject_index_into_feature_dict` for both reverse
    relations and Record-field mappings. Describe used the same `get_features_data`
    function but skipped that injection.
    """
    from .record import inject_index_into_feature_dict, load_values_through_features

    derived: dict[str, Any] = {}
    inject_index_into_feature_dict(record, derived)
    already = {row[0] for row in external_data} | set(internal_feature_labels)
    features_by_name = {
        feature.name: feature
        for feature in load_values_through_features(using=record._state.db)
    }
    for name, value in derived.items():
        if name in already or name not in features_by_name:
            continue
        if value is None or value == [] or value == set():
            continue
        feature = features_by_name[name]
        display_dtype = format_dtype_for_display(feature._dtype_str or "")
        printed_values = (
            _format_values(sorted(value), n=10, quotes=False)
            if isinstance(value, set)
            else str(value)
        )
        external_data.append(
            (
                name,
                Text(strip_cat(display_dtype), style="dim"),
                printed_values,
            )
        )


def describe_features(
    self: Artifact | Run | Record,
    related_data: dict | None = None,
    schema_member_preview_limit: int = SCHEMA_MEMBER_PREVIEW_LIMIT,
) -> tuple[Tree | None, Tree | None]:
    """Describe features of an artifact or collection."""
    if self._state.adding:
        return None, None
    (
        internal_feature_labels,
        feature_data,
        schema_data,
        internal_feature_names,
        external_data,
    ) = get_features_data(
        self,
        related_data=related_data,
        schema_member_preview_limit=schema_member_preview_limit,
    )

    # Dataset features section
    # internal features that contain labels (only `Feature` features contain labels)
    internal_feature_labels_slot: dict[str, list] = {}
    skipped_internal_feature_labels: list[str] = []
    for feature_name, feature_row in internal_feature_labels.items():
        slot_and_dtype = feature_data.get(feature_name)
        if slot_and_dtype is None:
            # Internal categorical values can exist for features omitted from the
            # schema-member preview (`schema_member_preview_limit`).
            skipped_internal_feature_labels.append(feature_name)
            continue
        slot, _ = slot_and_dtype
        internal_feature_labels_slot.setdefault(slot, []).append(feature_row)
    if skipped_internal_feature_labels:
        skipped_preview = _format_values(
            sorted(skipped_internal_feature_labels),
            n=5,
            quotes=False,
        )
        logger.warning(
            "Skipping values for "
            f"{len(skipped_internal_feature_labels)} internal feature(s) in "
            f"describe(): {skipped_preview}. "
            "These features are outside the schema preview limit "
            f"({schema_member_preview_limit})."
        )

    dataset_features_tree_children = []
    for slot, (schema, feature_names_or_n) in schema_data.items():
        if feature_names_or_n is None or isinstance(feature_names_or_n, int):
            feature_rows = []
        else:
            feature_names = feature_names_or_n
            if slot in internal_feature_labels_slot:
                # add internal Feature features with labels
                feature_rows = internal_feature_labels_slot[slot]
                # add internal Feature features without labels
                feature_rows += [
                    (
                        feature_name,
                        Text(
                            strip_cat(internal_feature_names.get(feature_name)),
                            style="dim",
                        ),
                        "",
                    )
                    for feature_name in feature_names
                    if feature_name and feature_name not in internal_feature_labels
                ]
            else:
                # add internal non-Feature features without labels
                feature_rows = [
                    (
                        feature_name,
                        Text(
                            strip_cat(
                                internal_feature_names.get(feature_name)
                                if feature_name in internal_feature_names
                                else schema.dtype
                            ),
                            style="dim",
                        ),
                        "",
                    )
                    for feature_name in feature_names
                    if feature_name
                ]
            feature_rows.sort(key=lambda x: x[0])
        schema_itype = f" {schema.itype}" if schema.itype != "Feature" else ""
        dataset_features_tree_children.append(
            create_feature_table(
                Text.assemble(
                    (slot, "violet"),
                    (f" ({schema.n_members}{schema_itype})", "dim"),
                ),
                "",
                feature_rows,
                show_header=True,
            )
        )
    # external features
    external_features_tree_children = []
    if external_data:
        external_features_tree_children.append(
            create_feature_table(
                "",
                "",
                external_data,
            )
        )

    # trees
    dataset_features_tree = None
    if dataset_features_tree_children:
        dataset_features_tree = Tree(
            Text("Dataset features", style="bold bright_magenta")
        )
        for child in dataset_features_tree_children:
            dataset_features_tree.add(child)
    external_features_tree = None
    if external_features_tree_children:
        has_external_slot = (
            get_registry_name(self) == "Artifact"
            and self.schema is not None
            and external_slot_schema(self.schema) is not None
        )
        external_features_text = (
            "External features"
            if (
                get_registry_name(self) == "Artifact"
                and (dataset_features_tree_children or has_external_slot)
            )
            else "Features"
        )
        external_features_tree = Tree(
            Text(external_features_text, style="bold dark_orange")
        )
        for child in external_features_tree_children:
            external_features_tree.add(child)
    return dataset_features_tree, external_features_tree


def infer_convert_dtype_key_value(
    key: str, value: Any, mute: bool = False, dtype_str: str | None = None
) -> tuple[str, Any, str]:
    import numpy as np
    import pandas as pd

    from lamindb.base.dtypes import is_valid_datetime_str

    message = ""
    if isinstance(value, bool):
        return "bool", value, message
    elif isinstance(value, int):
        return "int", value, message
    elif isinstance(value, float):
        return "float", value, message
    elif isinstance(value, datetime):
        return (
            UTC_DATETIME_DTYPE if value.tzinfo is not None else "datetime",
            value.isoformat(),
            message,
        )
    elif isinstance(value, date):
        return "date", value.isoformat(), message
    elif isinstance(value, str):
        if (dtype_str in {None, "date"} or is_datetime_dtype(dtype_str)) and (
            datetime_str := is_valid_datetime_str(value)
        ):
            dt_type = (
                "date"
                if len(value) == 10
                else (dtype_str if is_datetime_dtype(dtype_str) else "datetime")
            )  # YYYY-MM-DD is exactly 10 characters
            sanitized_value = datetime_str[:10] if dt_type == "date" else datetime_str  # type: ignore
            return dt_type, sanitized_value, message  # type: ignore
        else:
            return "cat ? str", value, message
    elif isinstance(value, SQLRecord):
        # SQLRecord is not converted to JSON
        return (f"cat[{value.__class__.__get_name_with_module__()}]", value, message)
    elif isinstance(value, (Path, UPath)):
        return "path", value.as_posix().rstrip("/"), message
    elif isinstance(value, Iterable) and not isinstance(value, (str, bytes)):
        if isinstance(value, (pd.Series, np.ndarray, pd.Categorical)):
            dtype = serialize_pandas_dtype(value.dtype)
            if dtype == "str":
                # ndarray doesn't know categorical, so there was no conscious choice
                # offer both options
                if isinstance(value, np.ndarray):
                    dtype = "cat ? str"
                else:
                    # suggest to create a categorical if there are few unique values
                    message = suggest_categorical_for_str_iterable(value, key)
                    if message:
                        message = f"  # {message}"
            return dtype, list(value), message
        if isinstance(value, dict):
            return "dict", value, message
        if (
            len(value) == 0
            and dtype_str
            and (  # type: ignore
                dtype_str.startswith("list") or dtype_str == "dict"
            )
        ):
            return dtype_str, value, message
        if len(value) > 0:  # type: ignore
            first_element = next(iter(value))
            first_element_type = type(first_element)
            # check that all elements are of the same type
            if all(isinstance(elem, first_element_type) for elem in value):
                if first_element_type is bool:
                    return "list[bool]", value, message
                elif first_element_type is int:
                    return "list[int]", value, message
                elif first_element_type is float:
                    return "list[float]", value, message
                elif first_element_type is str:
                    return ("list[cat ? str]", value, message)
                elif isinstance(first_element, SQLRecord):
                    return (
                        f"list[cat[{first_element_type.__get_name_with_module__()}]]",
                        value,
                        message,
                    )
    if not mute:
        logger.warning(f"cannot infer feature type of: {value}, returning '?'")
    return "?", value, message


def _json_temporal_lookup_value(value: Any, dtype_str: str, feature_name: str) -> Any:
    """Serialize date and datetime lookups to the ISO strings stored in JSON."""
    if not isinstance(value, date):
        return value
    if dtype_str != "date" and not is_datetime_dtype(dtype_str):
        return value
    _, converted, _ = infer_convert_dtype_key_value(
        key=feature_name, value=value, dtype_str=dtype_str
    )
    return converted


def _filter_reverse_values_through_clause(
    queryset: BasicQuerySet,
    feature: Feature,
    comparator: str,
    value: Any,
) -> BasicQuerySet | None:
    """Filter records by a reverse `values_through` feature.

    Links are stored under the source feature. Record values use `RecordRecord`.
    Artifact and Run values use the annotation link, where `record` is the
    record being filtered.
    """
    from lamindb.models.record import (
        Record,
        _reverse_values_through_link,
        get_feature_values_through_source_uid,
    )

    source_uid = get_feature_values_through_source_uid(feature)
    if source_uid is None or concrete_model(queryset.model) is not Record:
        return None
    spec = _reverse_values_through_link(feature)
    if spec is None:
        return None
    link_model, host_field, label_attr = spec
    source = Feature.objects.using(feature._state.db).get(uid=source_uid)

    def linked_record_ids(**extra: Any):
        return (
            link_model.objects.using(queryset.db)
            .filter(feature=source, **extra)
            .values(host_field)
        )

    if comparator == "__isnull":
        if not isinstance(value, bool):
            raise TypeError("Feature.is_null() expects a bool value.")
        linked = Subquery(linked_record_ids())
        if value:
            return queryset.exclude(id__in=linked)
        return queryset.filter(id__in=linked)

    if isinstance(value, str):
        parsed = parse_dtype(feature._dtype_str)[0]
        field_name = parsed["field"].field.name
        if comparator in {"__startswith", "__contains"}:
            logger.important(
                f"currently not supporting `{comparator}`, using `__icontains` instead"
            )
            comparator = "__icontains"
        label_registry = parsed["registry"]
        labels = label_registry.connect(queryset.db).filter(
            **{f"{field_name}{comparator}": value}
        )
        if len(labels) == 0:
            raise DoesNotExist(
                f"Did not find a {label_registry.__name__} matching "
                f"`{field_name}{comparator}={value}`"
            )
        if len(labels) == 1:
            extra = {label_attr: labels[0]}
        else:
            extra = {f"{label_attr}__in": labels}
        return queryset.filter(id__in=Subquery(linked_record_ids(**extra)))

    if isinstance(value, SQLRecord):
        return queryset.filter(
            id__in=Subquery(linked_record_ids(**{label_attr: value}))
        )
    raise NotImplementedError


def _filter_one_feature_clause(
    queryset: BasicQuerySet,
    feature: Feature,
    comparator: str,
    value: Any,
) -> BasicQuerySet:
    from lamindb.models import Artifact
    from lamindb.models.record import Record, RecordJson
    from lamindb.models.run import Run

    reverse_queryset = _filter_reverse_values_through_clause(
        queryset, feature, comparator, value
    )
    if reverse_queryset is not None:
        return reverse_queryset

    model = concrete_model(queryset.model)
    dtype_str = feature._dtype_str
    # non-categorical features
    if not dtype_str.startswith("cat") and not dtype_str.startswith("list[cat"):
        if comparator == "__isnull":
            if model is Artifact:
                from .artifact import ArtifactJsonValue

                value_subquery = ArtifactJsonValue.objects.filter(
                    jsonvalue__feature=feature
                ).values("artifact_id")
            elif model is Run:
                from .run import RunJsonValue

                value_subquery = RunJsonValue.objects.filter(
                    jsonvalue__feature=feature
                ).values("run_id")
            elif model is Record:
                value_subquery = RecordJson.objects.filter(feature=feature).values(
                    "record_id"
                )
            else:
                raise NotImplementedError
            if value:  # True
                return queryset.exclude(id__in=Subquery(value_subquery))
            else:
                return queryset.filter(id__in=Subquery(value_subquery))

        if comparator in {"__startswith", "__contains"}:
            logger.important(
                f"currently not supporting `{comparator}`, using `__icontains` instead"
            )
            comparator = "__icontains"
        use_numeric_sqlite = (
            connections[feature._state.db].vendor == "sqlite"
            and comparator in {"__gt", "__lt", "__gte", "__lte"}
            and dtype_str in ("int", "float", "num")
        )
        if use_numeric_sqlite:
            # Numeric comparison via json_extract + CAST (avoids lexicographic comparison)
            num_val_raw = RawSQL("CAST(json_extract(value, '$') AS REAL)", ())
            if model is Record:
                value_qs = (
                    RecordJson.objects.using(queryset.db)
                    .filter(feature=feature)
                    .annotate(num_val=num_val_raw)
                    .filter(**{f"num_val{comparator}": value})
                )
                return queryset.filter(values_json__id__in=value_qs)
            else:
                json_values = (
                    JsonValue.objects.using(queryset.db)
                    .filter(feature=feature)
                    .annotate(num_val=num_val_raw)
                    .filter(**{f"num_val{comparator}": value})
                )
                accessor = "json_values" if model in {Artifact, Run} else "values_json"
                return queryset.filter(**{f"{accessor}__id__in": json_values})
        else:
            value = _json_temporal_lookup_value(value, dtype_str, feature.name)
            if connections[feature._state.db].vendor == "sqlite" and comparator in {
                "__gt",
                "__lt",
                "__gte",
                "__lte",
            }:
                # SQLite: lexicographic comparison for non-numeric dtypes (date, datetime, str)
                value = str(value)
            filter_expr = {"feature": feature, f"value{comparator}": value}
            if model is Record:
                value_qs = RecordJson.objects.using(queryset.db).filter(**filter_expr)
                return queryset.filter(values_json__id__in=value_qs)
            else:
                json_values = JsonValue.objects.using(queryset.db).filter(**filter_expr)
                accessor = "json_values" if model in {Artifact, Run} else "values_json"
                return queryset.filter(**{f"{accessor}__id__in": json_values})
    # categorical features
    elif isinstance(value, (str, SQLRecord, bool)):
        result = parse_dtype(dtype_str)[0]
        label_registry = result["registry"]
        _, value_field_name, filter_accessor_name = get_categorical_link_info(
            queryset.model, label_registry, instance=queryset.db
        )
        if comparator == "__isnull":
            kwargs = {f"{filter_accessor_name}__feature": feature}
            if value:  # True
                return queryset.exclude(**kwargs)
            else:
                return queryset.filter(**kwargs)
        # because SQL is sensitive to whether querying with __in or not
        # and might return multiple equivalent records for the latter
        # we distinguish cases in which we have multiple label matches vs. one
        label = None
        labels = None
        if isinstance(value, str):
            field_name = result["field"].field.name
            # users might query like so:
            # ln.Artifact.filter(experiment__contains="Experi")
            expression = {f"{field_name}{comparator}": value}
            labels = result["registry"].connect(queryset.db).filter(**expression)
            if len(labels) == 0:
                raise DoesNotExist(
                    f"Did not find a {label_registry.__name__} matching `{field_name}{comparator}={value}`"
                )
            elif len(labels) == 1:
                label = labels[0]
        elif isinstance(value, SQLRecord):
            label = value
        new_expression = {f"{filter_accessor_name}__feature": feature}
        if label is not None:
            new_expression[f"{filter_accessor_name}__{value_field_name}"] = label
        else:
            new_expression[f"{filter_accessor_name}__{value_field_name}__in"] = labels
        return queryset.filter(**new_expression)
    raise NotImplementedError


def filter_with_feature_predicates(
    queryset: BasicQuerySet,
    predicates: list[FeaturePredicate],
) -> BasicQuerySet:
    qs = queryset
    pk_name = qs.model._meta.pk.name
    for predicate in predicates:
        feature = predicate.feature
        if qs.db is not None and feature._state.db != qs.db:
            feature = Feature.connect(qs.db).get(uid=feature.uid)
        if predicate.comparator == "__ne":
            subset = _filter_one_feature_clause(
                qs, feature=feature, comparator="", value=predicate.value
            )
            qs = qs.exclude(**{f"{pk_name}__in": Subquery(subset.values(pk_name))})
        else:
            qs = _filter_one_feature_clause(
                qs,
                feature=feature,
                comparator=predicate.comparator,
                value=predicate.value,
            )
    return qs


# Supported scalar dtypes; values retain their native database JSON ordering.
_ORDERABLE_FEATURE_DTYPES = {
    "int",
    "float",
    "num",
    "str",
    "bool",
    "datetime",
    "datetime[UTC]",
    "date",
    "path",
    "url",
}


def _feature_on_queryset_db(queryset: BasicQuerySet, feature: Feature) -> Feature:
    if queryset.db is not None and feature._state.db != queryset.db:
        return Feature.connect(queryset.db).get(uid=feature.uid)
    return feature


def _positive_filter_clauses(where):
    """Yield conjunctive restrictions, without borrowing joins from exclusions."""
    from django.db.models.sql.where import WhereNode

    if where.negated or where.connector != "AND":
        return
    for child in where.children:
        if isinstance(child, WhereNode):
            yield from _positive_filter_clauses(child)
        else:
            yield child


def _feature_order_column(query, feature: Feature, accessor: str, value_model):
    """Reuse the annotation rows selected by an existing feature filter."""
    from django.db.models.lookups import Exact, In
    from django.db.models.sql.query import Query

    feature_field = value_model._meta.get_field("feature")
    value_field = value_model._meta.get_field("value")
    column = None
    matching_filters = []
    for clause in _positive_filter_clauses(query.where):
        lhs = getattr(clause, "lhs", None)
        if isinstance(clause, Exact) and getattr(lhs, "target", None) is feature_field:
            if clause.rhs == feature.pk:
                column = value_field.get_col(lhs.alias)
        elif (
            isinstance(clause, In)
            and isinstance(clause.rhs, Query)
            and clause.rhs.model is value_model
            and getattr(lhs, "target", None) is not None
            and (
                lhs.target is value_model._meta.pk
                or lhs.target.related_model is value_model
            )
        ):
            for restriction in _positive_filter_clauses(clause.rhs.where):
                if (
                    isinstance(restriction, Exact)
                    and getattr(restriction.lhs, "target", None) is feature_field
                    and restriction.rhs == feature.pk
                ):
                    matching_filters.append(clause)
                    break
    if matching_filters:
        first = matching_filters[0]
        for clause in matching_filters[1:]:
            if clause.lhs.alias != first.lhs.alias:
                # Chained filters can use separate annotation joins. The value
                # used for ordering must satisfy every filter on this feature.
                restriction = In(first.lhs, clause.rhs)
                if restriction not in query.where.children:
                    query.where.add(restriction, "AND")
        # Artifact/Run filters can reference the through-table FK without
        # joining JsonValue itself. Resolve from that exact annotation join.
        column = query.resolve_ref(f"{accessor}__value", reuse={first.lhs.alias})
    return column


class FeatureValueOrder(OrderBy):
    """Ordering bound to a particular annotation join."""

    def for_dataframe(self, queryset: BasicQuerySet) -> OrderBy:
        """Preserve the first matching value when export rebuilds the query."""
        from django.db.models import Case, IntegerField, OuterRef, When

        from lamindb.models import BasicQuerySet

        if queryset.query.is_sliced:
            # Correlating a sliced query would change the meaning of its offset.
            # Preserve the first occurrence of each selected record instead.
            ids = dict.fromkeys(queryset.values_list("pk", flat=True))
            return OrderBy(
                Case(
                    *[When(pk=pk, then=position) for position, pk in enumerate(ids)],
                    output_field=IntegerField(),
                ),
                # Positions already reflect reverse(); export copies its flag.
                descending=not queryset.query.standard_ordering,
            )
        matching = BasicQuerySet.filter(queryset, pk=OuterRef("pk")).annotate(
            _feature_order_value=self.expression
        )
        return OrderBy(
            Subquery(matching.values("_feature_order_value")[:1]),
            descending=self.descending,
        )


def feature_order_expressions(
    queryset: BasicQuerySet,
    items: list[Any],
) -> tuple[BasicQuerySet, list[Any]]:
    """Join JSON annotations, reusing feature filters when already present."""
    from django.core.exceptions import FieldError
    from django.db.models import F

    from lamindb.models import Artifact, BasicQuerySet, Run
    from lamindb.models.record import Record, RecordJson

    from .feature import FeatureOrder

    model = concrete_model(queryset.model)
    if model not in {Artifact, Run, Record}:
        raise FieldError(
            "Feature ordering is only supported for Artifact, Run, and Record, "
            f"not {model.__name__}."
        )
    accessor = "values_json" if model is Record else "json_values"
    value_model = RecordJson if model is Record else JsonValue
    queryset = queryset.all()
    expressions: list[Any] = []
    for item in items:
        if not isinstance(item, FeatureOrder):
            expressions.append(item)
            continue
        feature = _feature_on_queryset_db(queryset, item.feature)
        if feature.values_through is not None:
            raise FieldError(
                f"Cannot order by feature '{feature.name}' configured with values_through. "
                "Ordering features with values_through is not supported."
            )
        if (
            feature._dtype_str not in _ORDERABLE_FEATURE_DTYPES
            and not is_exact_datetime_dtype(feature._dtype_str)
        ):
            raise FieldError(
                f"Cannot order by feature '{feature.name}' with dtype {feature._dtype_str!r}. "
                "Ordering supports scalar non-categorical features only."
            )
        column = _feature_order_column(queryset.query, feature, accessor, value_model)
        if column is None:
            # Require an annotation row, not a non-null JSON value. Stored JSON
            # null participates in ordering; an absent annotation does not.
            queryset = BasicQuerySet.filter(
                queryset, **{f"{accessor}__feature": feature}
            )
            column = _feature_order_column(
                queryset.query, feature, accessor, value_model
            )
        # Named expressions are relabeled by Django when this query becomes a
        # subquery. A bare Col in order_by would retain its outer table alias.
        alias = f"_feature_order_{feature.uid}"
        queryset = queryset.alias(**{alias: column})
        expressions.append(FeatureValueOrder(F(alias), descending=item.descending))
    return queryset, expressions


def filter_base(
    queryset: BasicQuerySet,
    _skip_validation: bool = True,
    **expression,
) -> BasicQuerySet:
    from lamindb.models import BasicQuerySet, QuerySet

    assert isinstance(queryset, BasicQuerySet) and not isinstance(queryset, QuerySet)  # noqa: S101
    keys_normalized = [key.split("__")[0] for key in expression]
    if not _skip_validation:
        validated = Feature.connect(queryset.db).validate(
            keys_normalized, field="name", mute=True
        )
        if sum(validated) != len(keys_normalized):
            invalid = [key for key, ok in zip(keys_normalized, validated) if not ok]
            raise ValidationError(
                "Some keys in the filter expression are not registered as features: "
                + ", ".join(invalid)
            )
    features = Feature.connect(queryset.db).filter(name__in=keys_normalized).distinct()
    qs = queryset
    for key, value in expression.items():
        split_key = key.split("__")
        normalized_key = split_key[0]
        comparator = ""
        if len(split_key) == 2:
            comparator = f"__{split_key[1]}"
        feature = features.get(name=normalized_key)
        qs = _filter_one_feature_clause(
            qs, feature=feature, comparator=comparator, value=value
        )
    if qs is queryset:
        raise NotImplementedError
    return qs


def filter_with_features(
    queryset: BasicQuerySet, *queries, **expressions
) -> BasicQuerySet:
    from lamindb.models import BasicQuerySet, QuerySet

    feature_predicates = [q for q in queries if isinstance(q, FeaturePredicate)]
    non_feature_queries = [q for q in queries if not isinstance(q, FeaturePredicate)]

    if isinstance(queryset, QuerySet):
        # need to avoid infinite recursion because
        # filter_with_features is called in queryset.filter otherwise
        filter_kwargs = {"_skip_filter_with_features": True}
    else:
        filter_kwargs = {}
    registry = queryset.model
    qs = queryset
    if expressions:
        keys_normalized = [key.split("__")[0] for key in expressions]
        field_or_feature = keys_normalized[0]
        if field_or_feature in registry.__get_available_fields__():
            qs = queryset.filter(*non_feature_queries, **expressions, **filter_kwargs)
        elif all(
            features_validated := Feature.objects.using(queryset.db).validate(
                keys_normalized, field="name", mute=True
            )
        ):
            # filter_base requires qs to be BasicQuerySet
            qs = filter_base(
                queryset._to_class(BasicQuerySet, copy=True),
                _skip_validation=True,
                **expressions,
            )._to_class(type(queryset), copy=False)
            qs = qs.filter(*non_feature_queries, **filter_kwargs)
        else:
            invalid = [
                key for key, ok in zip(keys_normalized, features_validated) if not ok
            ]
            features = ", ".join(sorted(invalid))
            message = f"feature names: {features}"
            avail_fields = registry.__get_available_fields__()
            fields = ", ".join(sorted(avail_fields))
            raise InvalidArgument(
                f"You can query either by available fields: {fields}\n"
                f"Or fix invalid {message}"
            )
    else:
        # Always route through `.filter()` here (even when empty) so the
        # standard QuerySet path can inject default branch constraints.
        qs = queryset.filter(*non_feature_queries, **filter_kwargs)
    if feature_predicates:
        qs = filter_with_feature_predicates(
            qs._to_class(BasicQuerySet, copy=True),
            feature_predicates,
        )._to_class(type(qs), copy=False)
    return qs


def _index_feature_from_members(
    schema: Schema, members: list[Feature]
) -> Feature | None:
    """Index feature from members already loaded, without querying ``schema.index``."""
    index_uid = schema._index_feature_uid
    if index_uid is None:
        return None
    for feature in members:
        if feature.uid == index_uid:
            return feature
    return schema.index


def _features_for_identifier(
    features: list[Feature], index_feature: Feature | None
) -> list[Feature]:
    keyed = list(features)
    if index_feature is not None and all(
        feature.uid != index_feature.uid for feature in keyed
    ):
        keyed.append(index_feature)
    return keyed


def _identifier_keyed_dictionary(
    dictionary: dict[str, Any],
    values_by_feature_uid: dict[str, Any],
    features: list[Feature],
    schema: Schema | None,
) -> dict[str, Any]:
    """Key feature values by the schema identifier.

    Feature objects are read from `values_by_feature_uid`. String keys are
    kept only when they already are the identifier. A name is not copied onto
    a `Feature.uid` schema. Unrecognized keys stay so validation can reject
    them.
    """
    from lamindb.curators.core import feature_identifier

    keyed: dict[str, Any] = {}
    consumed: set[str] = set()
    for feature in features:
        ident = feature_identifier(feature, schema)
        if feature.uid in values_by_feature_uid:
            value = values_by_feature_uid[feature.uid]
            keyed[ident] = value
            consumed.add(ident)
            if ident != feature.name:
                consumed.add(feature.name)
        elif ident in dictionary:
            value = dictionary[ident]
            values_by_feature_uid[feature.uid] = value
            keyed[ident] = value
            consumed.add(ident)
    for key, value in dictionary.items():
        if key not in consumed and key not in keyed:
            keyed[key] = value
    return keyed


def _rekey_name_dict_to_identifier(
    dictionary: dict[str, Any],
    features: list[Feature],
    schema: Schema,
) -> dict[str, Any]:
    """Translate a name-keyed read-back dictionary to schema identifiers."""
    from lamindb.curators.core import _feature_column_field, feature_identifier

    if _feature_column_field(schema) == "name":
        return dictionary
    keyed: dict[str, Any] = {}
    for feature in features:
        ident = feature_identifier(feature, schema)
        if feature.name in dictionary:
            keyed[ident] = dictionary.pop(feature.name)
        elif ident in dictionary:
            keyed[ident] = dictionary[ident]
    keyed.update(dictionary)
    return keyed


def _schema_for_feature_keys(host: Artifact | Run | Record) -> Schema | None:
    """Schema whose `itype` chooses the keys of `get_values()`."""
    from .record import Record
    from .schema import external_slot_schema

    if isinstance(host, Record):
        record_type = host.type
        if record_type is None:
            return None
        return record_type.schema
    schema = getattr(host, "schema", None)
    if schema is None:
        return None
    external = external_slot_schema(schema)
    if external is not None:
        return external
    return schema


def _unknown_feature_keys(
    string_key_values: dict[str, Any],
    members: list[Feature],
    index_feature: Feature | None,
    schema: Schema | None,
) -> list[str]:
    from lamindb.curators.core import feature_identifier

    if not string_key_values:
        return []
    allowed = {feature_identifier(feature, schema) for feature in members}
    if index_feature is not None:
        allowed.add(feature_identifier(index_feature, schema))
    return [key for key in string_key_values if key not in allowed]


def _feature_dict_value(values_by_feature_uid: dict[str, Any], feature: Feature) -> Any:
    """Value already resolved onto the feature uid."""
    return values_by_feature_uid[feature.uid]


class FeatureManager:
    """Feature manager."""

    def __init__(self, sqlrecord: Artifact | Run | Record):
        # host is the sqlrecord that the label manager is attached to
        # we might rename _host to _sqlrecord in the future
        self._host = sqlrecord
        self._slots: dict[str, Schema] | None = None
        self._accessor_by_registry_ = None

    def __repr__(self) -> str:
        return self.describe(return_str=True)  # type: ignore

    def describe(self, return_str: bool = False) -> str | None:
        """Pretty print features.

        This is what `artifact.describe()` calls under the hood.
        """
        dataset_features_tree, external_features_tree = describe_features(self._host)  # type: ignore
        tree = describe_header(self._host)
        if dataset_features_tree:
            tree.add(dataset_features_tree)
        if external_features_tree:
            tree.add(external_features_tree)
        return format_rich_tree(tree, return_str=return_str)

    def get_values(self, external_only: bool = False) -> dict[str, Any]:
        """Get features as a dictionary.

        Includes internal and external feature values.
        For records with a type schema, required nullable features are returned
        even when their values are null.
        Null values are returned as `[]` for lists, `{}` for dictionaries,
        and `None` for other types.

        Keys are feature names, or feature uids when the record type schema or
        the artifact schema has `itype` `Feature.uid`.

        Args:
            external_only: If `True`, only return external feature annotations.
        """
        dictionary = get_features_data(
            self._host, to_dict=True, external_only=external_only
        )
        from .record import Record, _required_schema_features

        schema = _schema_for_feature_keys(self._host)
        if isinstance(self._host, Record) and schema is not None:
            members = list(schema.members)
            index_feature = schema.index
            for feature in _required_schema_features(schema, members, index_feature):
                if not feature.nullable:
                    continue
                if feature.dtype_as_str.startswith("list["):
                    dictionary.setdefault(feature.name, [])
                elif feature.dtype_as_str == "dict":
                    dictionary.setdefault(feature.name, {})
                else:
                    dictionary.setdefault(feature.name, None)
            features = _features_for_identifier(members, index_feature)
        elif schema is not None:
            features = _features_for_identifier(list(schema.members), schema.index)
        else:
            features = None
        if schema is not None and features is not None:
            dictionary = _rekey_name_dict_to_identifier(dictionary, features, schema)
        return dictionary

    def __getitem__(
        self, feature: str
    ) -> (
        SimpleDvalue
        | BasicQuerySet
        | SQLRecord
        | SQLRecordList
        | dict[str, SimpleDvalue | BasicQuerySet | SQLRecord | SQLRecordList]
    ):
        """Get values by feature name.

        Args:
            feature: Feature name.

        Returns:
            - For categorical features, return value records.
            - For non-categorical features, return values.

        Example::

            artifact.features['tissue']
            #> Tissue(id=1, name='brain', ...)
        """
        from collections import defaultdict

        import pandas as pd

        from .query_set import SQLRecordList

        host_name = get_registry_name(self._host)
        host_id = self._host.id
        host_db = self._host._state.db
        feature_records = list(Feature.objects.using(host_db).filter(name=feature))
        if not feature_records:
            raise ValidationError(f"Feature with name {feature} not found")

        if host_name == "Record":
            from .record import (
                _feature_value_from_backward_record_links,
                _feature_value_from_mapped_record_field,
                get_feature_sqlrecord_field,
                get_feature_values_through_source_uid,
            )

            for feature_record in feature_records:
                field_name = get_feature_sqlrecord_field(feature_record)
                if field_name is not None:
                    value = _feature_value_from_mapped_record_field(
                        self._host, feature_record, field_name
                    )
                    if value is not None:
                        return value
                elif (
                    source_uid := get_feature_values_through_source_uid(feature_record)
                ) is not None:
                    source_feature = Feature.objects.using(host_db).get(uid=source_uid)
                    value = _feature_value_from_backward_record_links(
                        self._host, feature_record, source_feature
                    )
                    if value is not None:
                        return value

        # group cat feature_records by their registry
        registry_to_features = defaultdict(list)
        for feature_record in feature_records:
            parsed_dtype = parse_dtype(feature_record._dtype_str)
            if len(parsed_dtype) > 0:  # categorical features
                registry = parsed_dtype[0]["registry"]
                registry_name = registry.__get_name_with_module__()
                registry_to_features[(registry, registry_name)].append(
                    feature_record.id
                )
            else:  # non-categorical features
                registry_to_features[(JsonValue, "JsonValue")].append(feature_record.id)

        value_records = {}

        # query once per registry with all feature_ids
        for (registry, registry_name), feature_ids in registry_to_features.items():
            if registry_name == "JsonValue":
                # for non-categorical features
                if host_name == "Record":
                    from lamindb.models.record import RecordJson

                    dtype_values = (
                        RecordJson.objects.using(host_db)
                        .filter(record_id=host_id, feature_id__in=feature_ids)
                        .values_list("feature___dtype_str", "value")
                    )
                else:
                    filters = {
                        "feature_id__in": feature_ids,
                        f"links_{host_name.lower()}__{host_name.lower()}_id": host_id,
                    }
                    dtype_values = (
                        registry.objects.using(host_db)
                        .filter(**filters)
                        .distinct()
                        .values_list("feature___dtype_str", "value")
                    )
                feature_values_qs = []
                for dtype, value in dtype_values:
                    if dtype == "date":
                        value = pd.to_datetime(value, format="ISO8601").date()
                    elif is_datetime_dtype(dtype):
                        value = datetime.fromisoformat(value)
                    feature_values_qs.append(value)
            else:
                # determine links name once per registry
                if registry_name == host_name and host_name == "Record":
                    links_value_name = "links_record"
                else:
                    links_value_name = (
                        "links_value"
                        if registry_name == host_name
                        else f"links_{host_name.lower()}"
                    )

                filters = {
                    f"{links_value_name}__feature_id__in": feature_ids,
                    f"{links_value_name}__{host_name.lower()}_id": host_id,
                }

                feature_values_qs = (
                    registry.objects.using(host_db).filter(**filters).distinct()
                )

            if len(feature_values_qs) == 1:
                value_records[registry_name] = feature_values_qs[0]
            elif len(feature_values_qs) > 1:
                if feature_record.dtype_as_str.startswith("list["):
                    value_records[registry_name] = SQLRecordList(feature_values_qs)
                else:
                    value_records[registry_name] = feature_values_qs

        return (
            next(iter(value_records.values()))
            if len(value_records) == 1
            else value_records
        )

    @property
    def slots(self) -> dict[str, Schema]:
        """Features by schema slot.

        Example::

            artifact.features.slots
            #> {'var': <Schema: var>, 'obs': <Schema: obs>}
        """
        if self._slots is None:
            self._slots = get_schema_by_slot_(self._host)
        return self._slots

    @property
    def _accessor_by_registry(self):
        """Accessor by registry."""
        if self._accessor_by_registry_ is None:
            self._accessor_by_registry_ = get_accessor_by_registry_(self._host)
        return self._accessor_by_registry_

    def _add_label_feature_links(
        self,
        features_labels,
    ):
        host_name = get_registry_name(self._host).lower()
        host_is_record = host_name == "record"
        instance = getattr(self._host._state, "db", None)
        for class_name, registry_features_labels in features_labels.items():
            if not host_is_record and class_name == "Collection":
                continue
            registry_features_labels[0][0]
            label_registry = registry_features_labels[0][1].__class__
            link_model, value_field_name, _ = get_categorical_link_info(
                self._host.__class__, label_registry, instance=instance
            )
            field_name = f"{value_field_name}_id"
            host_fk = f"{host_name}_id"
            links = [
                link_model(
                    **{
                        host_fk: self._host.id,
                        "feature_id": ftr.id,
                        field_name: label.id,
                    }
                )
                for (ftr, label) in registry_features_labels
            ]
            try:
                with transaction.atomic(using=instance):
                    save(links, ignore_conflicts=False, using=instance)
            except Exception:
                save(links, ignore_conflicts=True, using=instance)

    def _get_feature_objects(self, dictionary, feature_field):
        from ..core._functions import get_current_tracked_run

        registry = feature_field.field.model
        keys = list(dictionary.keys())
        feature_objects = registry.from_values(keys, field=feature_field, mute=True)
        feature_objects = keep_topmost_matches(feature_objects)
        if len(feature_objects) != len(keys):
            not_validated_keys = [
                key for key in keys if key not in feature_objects.to_list("name")
            ]
            not_validated_keys_dtype_message = [
                (key, infer_convert_dtype_key_value(key, dictionary[key]))
                for key in not_validated_keys
            ]
            run = get_current_tracked_run()
            if run is not None:
                name = f"{run.transform.kind}[{run.transform.key}]"
                type_hint = f"""  feature_type = ln.Feature(name='{name}', is_type=True).save()"""
                elements = [type_hint]
                type_kwarg = ", type=feature_type"
            else:
                elements = []
                type_kwarg = ""
            elements += [
                f"  ln.Feature(name='{key}', dtype='{dtype}'{type_kwarg}).save(){message}"
                for key, (dtype, _, message) in not_validated_keys_dtype_message
            ]
            hint = "\n".join(elements)
            msg = (
                f"These keys could not be validated: {not_validated_keys}\n"
                f"Here is how to create a feature:\n\n{hint}"
            )
            raise ValidationError(msg)
        return feature_objects

    def _resolve_feature_value_dictionary(
        self,
        values: dict[str | Feature, Any],
    ) -> tuple[dict[str, Any], dict[str, Any], list[Feature], dict[str, Any]]:
        """Normalize a feature-value dictionary to support `str` and `Feature` keys.

        Returns:
            normalized_values: Values keyed by the passed string, or by feature name
                for `Feature` objects. Callers rekey this to the schema identifier
                before validation.
            string_key_values: Subset of values that came from string keys only.
            explicit_features: Resolved Feature objects passed explicitly as keys.
            values_by_feature_uid: Values keyed by feature uid (used for exact lookup).
        """
        host_db = self._host._state.db
        normalized_values: dict[str, Any] = {}
        string_key_values: dict[str, Any] = {}
        explicit_features: list[Feature] = []
        values_by_feature_uid: dict[str, Any] = {}
        seen_explicit_uids: set[str] = set()

        for key, value in values.items():
            value = _normalize_feature_value(value)
            if isinstance(key, Feature):
                if key._state.adding:
                    raise ValidationError(
                        f"Please save feature '{key.name}' before annotation."
                    )
                feature = key
                # Mirror feature predicate resolution: resolve Feature objects on active DB.
                if host_db is not None and feature._state.db != host_db:
                    feature = Feature.connect(host_db).get(uid=feature.uid)
                if feature.uid in values_by_feature_uid and (
                    values_by_feature_uid[feature.uid] != value
                ):
                    raise ValidationError(
                        f"Conflicting values for feature '{feature.name}'."
                    )
                values_by_feature_uid[feature.uid] = value
                if feature.uid not in seen_explicit_uids:
                    explicit_features.append(feature)
                    seen_explicit_uids.add(feature.uid)
                if (
                    feature.name in normalized_values
                    and normalized_values[feature.name] != value
                ):
                    raise ValidationError(
                        f"Conflicting values for feature name '{feature.name}'."
                    )
                normalized_values[feature.name] = value
            elif isinstance(key, str):
                if key in normalized_values and normalized_values[key] != value:
                    raise ValidationError(
                        f"Conflicting values for feature name '{key}'."
                    )
                normalized_values[key] = value
                string_key_values[key] = value
            else:
                raise TypeError(
                    "Feature-value dictionary keys must be `str` or `Feature`, "
                    f"got {type(key)}"
                )

        return (
            normalized_values,
            string_key_values,
            explicit_features,
            values_by_feature_uid,
        )

    @staticmethod
    def _normalize_user_feature_values(
        feature_objects: list[Feature],
        dictionary: dict[str, Any],
        values_by_feature_uid: dict[str, Any],
        schema: Schema | None = None,
    ) -> None:
        from lamindb.curators.core import feature_identifier

        for feature in feature_objects:
            dtype = getattr(feature, "_dtype_str", None)
            if not isinstance(dtype, str) or "User" not in dtype:
                continue
            parsed = parse_dtype(dtype)
            if len(parsed) != 1 or parsed[0].get("registry_str") != "User":
                continue
            field_name = parsed[0].get("field_str") or "name"
            ident = feature_identifier(feature, schema)
            value_set = False
            if feature.uid in values_by_feature_uid:
                raw_value = values_by_feature_uid[feature.uid]
                value_set = True
            elif ident in dictionary:
                raw_value = dictionary[ident]
                value_set = True
            else:
                continue
            if not value_set:
                continue
            normalized_value = _normalize_user_records_for_field_value(
                raw_value,
                field_name=field_name,
                feature_name=feature.name,
            )
            dictionary[ident] = normalized_value
            if feature.uid in values_by_feature_uid:
                values_by_feature_uid[feature.uid] = normalized_value

    @staticmethod
    def _resolve_categorical_feature_values(
        dictionary: dict[str, Any],
        values_by_feature_uid: dict[str, Any],
        cat_vectors: dict[str, CatVector],
        schema: Schema | None = None,
    ) -> None:
        """Reuse validated records, preserving the order of supplied values."""
        from lamindb.curators.core import feature_identifier

        for vector in cat_vectors.values():
            feature = vector.feature
            if feature is None:
                continue
            ident = feature_identifier(feature, schema)
            if feature.uid not in values_by_feature_uid and ident not in dictionary:
                continue
            value = values_by_feature_uid.get(feature.uid, dictionary[ident])
            items = [value] if isinstance(value, str) else value
            if not isinstance(items, Iterable):
                continue
            items = list(items)
            strings = {item for item in items if isinstance(item, str)}
            if not strings:
                continue

            resolved: dict[str, BaseSQLRecord] = {}
            for parsed in parse_dtype(feature._dtype_str):
                for record in vector.records or []:
                    if not isinstance(record, parsed["registry"]):
                        continue
                    key = getattr(record, parsed["field_str"])
                    if key not in strings:
                        continue
                    if key in resolved and resolved[key] != record:
                        raise ValidationError(
                            f"Cannot unambiguously resolve {key!r} for feature "
                            f"{feature.name!r}. Pass the intended record object "
                            "instead of a string."
                        )
                    resolved[key] = record
            values_by_feature_uid[feature.uid] = (
                resolved[value]
                if isinstance(value, str)
                else [
                    resolved[item] if isinstance(item, str) else item for item in items
                ]
            )

    @staticmethod
    def _merge_feature_objects(
        explicit_features: list[Feature],
        looked_up_features,
    ) -> list[Feature]:
        merged: list[Feature] = []
        seen_uids: set[str] = set()
        for feature in explicit_features:
            if feature.uid not in seen_uids:
                merged.append(feature)
                seen_uids.add(feature.uid)
        for feature in looked_up_features:
            if feature.uid not in seen_uids:
                merged.append(feature)
                seen_uids.add(feature.uid)
        return merged

    @staticmethod
    def _raise_not_validated_values(
        not_validated_values: dict[str, tuple[str, list[str]]],
    ) -> None:
        if not not_validated_values:
            return None
        msg = build_not_validated_values_message(not_validated_values)
        raise ValidationError(msg)

    def _collect_record_feature_writes(
        self,
        *,
        record,
        feature_objects: list[Feature],
        dictionary: dict[str, Any],
        values_by_feature_uid: dict[str, Any] | None,
        feature_json_values: list,
        links_by_model: dict,
        not_validated_values: dict[str, tuple[str, list[str]]],
        resolved_records_by_feature_id: dict[int, dict[Any, list[SQLRecord]]]
        | None = None,
        schema: Schema | None = None,
    ) -> None:
        import numpy as np

        from ..base.dtypes import is_iterable_of_sqlrecord
        from .can_curate import CanCurate
        from .record import RecordJson

        for feature in feature_objects:
            value = _feature_dict_value(values_by_feature_uid, feature)
            if value is None:
                continue
            if not (
                feature.dtype_as_str.startswith("cat")
                or feature.dtype_as_str.startswith("list[cat")
            ):
                _, converted_value, _ = infer_convert_dtype_key_value(
                    key=feature.name, value=value, dtype_str=feature.dtype_as_str
                )
                feature_json_values.append(
                    RecordJson(record=record, feature=feature, value=converted_value)
                )
                continue

            # An empty collection has no labels to link. Existing links were
            # already removed by the caller.
            if isinstance(value, (list, tuple, set)) and not value:
                continue
            if isinstance(value, BaseSQLRecord) or is_iterable_of_sqlrecord(value):
                if isinstance(value, BaseSQLRecord):
                    label_records = [value]
                else:
                    label_records = value  # type: ignore
            else:
                if isinstance(value, str):
                    values = [value]  # type: ignore
                else:
                    values = value  # type: ignore
                result = parse_dtype(feature._dtype_str)[0]
                # Fast path for dataframe-originated record batches:
                # `bulk_set_features_in_records()` now runs a single `DataFrameCurator`
                # pass and pre-resolves categorical values to label records.
                #
                # The cache key is feature.id and the nested key is the normalized
                # raw value found in the dataframe. Using this cache here avoids
                # running per-row `validate()` + `from_values()` calls, which used
                # to duplicate work already done by the curator.
                cached_records = None
                if (
                    resolved_records_by_feature_id is not None
                    and feature.id in resolved_records_by_feature_id
                ):
                    cached_records = resolved_records_by_feature_id[feature.id]
                if cached_records is not None:
                    if isinstance(value, str):
                        values_for_lookup = [value]
                    else:
                        values_for_lookup = value  # type: ignore
                    if isinstance(values_for_lookup, (list, tuple, np.ndarray, set)):
                        values_for_lookup = list(values_for_lookup)
                    else:
                        values_for_lookup = [values_for_lookup]
                    label_records = []
                    not_validated_for_feature = []
                    for lookup_value in values_for_lookup:
                        normalized_lookup = (
                            lookup_value.item()
                            if isinstance(lookup_value, np.generic)
                            else lookup_value
                        )
                        mapped_records = cached_records.get(normalized_lookup)
                        if mapped_records is None:
                            # Keep the same error aggregation behavior as before:
                            # unresolved categorical values are collected and raised
                            # in one ValidationError after all records are processed.
                            not_validated_for_feature.append(normalized_lookup)
                        else:
                            label_records.extend(mapped_records)
                    if not_validated_for_feature:
                        not_validated_values[result["registry_str"]] = (  # type: ignore
                            result["field_str"],
                            not_validated_for_feature,
                        )
                elif issubclass(result["registry"], CanCurate):  # type: ignore
                    # Fallback path for non-batch callers (e.g. direct
                    # `record.features.add_values()` on an individual record).
                    #
                    # Those flows do not build dataframe-level caches, so we keep
                    # the original registry-backed validation and resolution logic.
                    # This branch should not be hot for the dataframe batch import
                    # path because that path provides `resolved_records_by_feature_id`.
                    validated = result["registry"].validate(  # type: ignore
                        values, field=result["field"], mute=True
                    )
                    values_array = np.array(values)
                    validated_values = values_array[validated]
                    if validated.sum() != len(values):
                        not_validated_values[result["registry_str"]] = (  # type: ignore
                            result["field_str"],
                            values_array[~validated].tolist(),
                        )
                    label_records = result["registry"].from_values(  # type: ignore
                        validated_values, field=result["field"], mute=True
                    )
                else:
                    label_records = result["registry"].filter(  # type: ignore
                        **{f"{result['field_str']}__in": values}
                    )
                if feature._dtype_str.startswith("list[cat"):
                    label_records = _label_records_in_value_order(
                        label_records, values, cast("str", result["field_str"])
                    )
            for label_record in label_records:
                link_model, value_field_name, _ = get_categorical_link_info(
                    record.__class__,
                    label_record.__class__,
                    instance=getattr(record._state, "db", None),
                )
                links_by_model[link_model].append(
                    link_model(
                        record_id=record.id,
                        feature_id=feature.id,
                        **{f"{value_field_name}_id": label_record.id},
                    )
                )
        return None

    def _curation_features(
        self,
        *,
        schema: Schema | None,
        explicit_features: list[Feature],
        string_key_values: dict[str, Any],
        feature_field,
    ) -> tuple[Schema, list[Feature], list[Feature], Feature | None]:
        """Return the schema, the features to write, the member list, and the index.

        Keys that are already `Feature` objects are not looked up by name. String
        keys are. A schema's members are loaded once and reused for both the
        membership check and `DictCurator`.
        """
        if schema is not None:
            members = list(schema.members)
            member_ids = {feature.id for feature in members}
            # `schema.index` is part of the schema even when assigning it did not
            # add the feature to `schema.members`.
            index_feature = _index_feature_from_members(schema, members)
            allowed_ids = set(member_ids)
            if index_feature is not None:
                allowed_ids.add(index_feature.id)
            features_not_in_schema = [
                feature.name
                for feature in explicit_features
                if feature.id not in allowed_ids
            ]
            if features_not_in_schema:
                raise ValidationError(
                    "These feature keys are not in the provided schema: "
                    f"{features_not_in_schema}"
                )
            from lamindb.curators.core import feature_identifier

            looked_up = (
                [
                    feature
                    for feature in members
                    if feature_identifier(feature, schema) in string_key_values
                ]
                if string_key_values
                else []
            )
            return (
                schema,
                self._merge_feature_objects(explicit_features, looked_up),
                members,
                index_feature,
            )
        looked_up = (
            self._get_feature_objects(string_key_values, feature_field)
            if string_key_values
            else []
        )
        feature_objects = self._merge_feature_objects(explicit_features, looked_up)
        # String keys still need the hash lookup so an equivalent saved schema is
        # reused. Feature keys already identify the columns, so validation uses
        # them directly.
        if string_key_values:
            schema = Schema(feature_objects)
        else:
            schema = Schema(feature_objects, skip_hash_lookup=True)
        return (
            schema,
            feature_objects,
            feature_objects,
            _index_feature_from_members(schema, feature_objects),
        )

    def _validate_feature_values(
        self,
        dictionary,
        feature_objects,
        values_by_feature_uid,
        schema,
        members,
        index_feature,
        *,
        action: str,
        validation_dictionary: dict[str, Any] | None = None,
    ) -> None:
        """Share value normalization, validation, and categorical resolution."""
        from lamindb.curators.core import DictCurator

        self._normalize_user_feature_values(
            feature_objects,
            dictionary,
            values_by_feature_uid,
            schema,
        )
        if validation_dictionary is not None:
            validation_dictionary.update(dictionary)
            self._normalize_user_feature_values(
                members, validation_dictionary, {}, schema
            )
        try:
            curator = DictCurator(
                dictionary if validation_dictionary is None else validation_dictionary,
                schema,
                require_saved_schema=False,
                using=self._host._state.db,
                members=members,
                index=index_feature,
            )
            curator.validate()
            self._resolve_categorical_feature_values(
                dictionary, values_by_feature_uid, curator.cat._cat_vectors, schema
            )
        except ValidationError as error:
            raise ValidationError(
                self._feature_validation_message(
                    dictionary, feature_objects, error, action=action
                )
            ) from error

    def add_values(
        self,
        values: dict[str | Feature, Any],
        feature_field: FieldAttr = Feature.name,
        schema: Schema = None,
    ) -> None:
        """Add values for features.

        Like `set_values()`, but slightly more performant because it does not remove previously-existing feature annotations

        On a `Record`, `add_values()` accepts to-many features, declared with a
        `list[...]` dtype. Values of `None` are skipped for all features.

        To annotate to-one features, use `set_values()` instead.

        On an `Artifact` or `Run`, `add_values()` also accepts to-one features,
        allowing multiple values to represent aggregated measurements.

        Each categorical string must resolve to one record within the declared
        type and categorical filters. If the match is still ambiguous, pass the
        intended record object instead of a string.

        An empty dictionary leaves annotations unchanged, subject to any supplied
        or inherited schema's validation requirements.

        Args:
            values: A dictionary of keys (features) & values (labels, strings, numbers, booleans, datetimes, etc.).
                String keys are the schema identifier: feature names, or feature uids when the schema `itype` is `Feature.uid`. `Feature` objects are also accepted.
                Values of `None` are skipped, including for to-one features, and leave
                existing annotations unchanged. Feature keys are still resolved and validated.
            feature_field: The field of a registry to map the keys of the `values` dictionary in case strings are passed.

        Examples::

            # Aggregate values from a dataset's to-one cell_type feature.
            artifact.features.add_values({"cell_type": "B cell"})
            artifact.features.add_values({"cell_type": "T cell"})

            # Annotate a Record's to-many cell_types feature.
            record.features.add_values({"cell_types": ["B cell", "T cell"]})
        """
        host_is_record = get_registry_name(self._host) == "Record"
        host_is_artifact = get_registry_name(self._host) == "Artifact"
        # rename to distinguish from the values inside the dict
        (
            dictionary,
            string_key_values,
            explicit_features,
            values_by_feature_uid,
        ) = self._resolve_feature_value_dictionary(values)
        if (
            host_is_record
            and self._host.type is not None
            and self._host.type.schema is not None  # type: ignore
        ):
            assert schema is None, "Cannot pass schema if record.type has schema."
            schema = self._host.type.schema  # type: ignore
        if host_is_artifact:
            if self._get_external_schema():
                raise ValueError("Cannot add values if artifact has external schema.")
        if not dictionary and schema is None:
            return None
        schema, feature_objects, members, index_feature = self._curation_features(
            schema=schema,
            explicit_features=explicit_features,
            string_key_values=string_key_values,
            feature_field=feature_field,
        )
        dictionary = _identifier_keyed_dictionary(
            dictionary,
            values_by_feature_uid,
            _features_for_identifier(feature_objects, index_feature),
            schema,
        )
        if host_is_record:
            scalar_features = [
                feature.name
                for feature in feature_objects
                if (
                    feature.dtype_as_str is None
                    or not feature.dtype_as_str.startswith("list[")
                )
                and _feature_dict_value(values_by_feature_uid, feature) is not None
            ]
            if scalar_features:
                raise ValidationError(
                    "Cannot use add_values() for to-one features on a Record: "
                    f"{scalar_features}. Use set_values() to replace all feature annotations."
                )
        self._validate_feature_values(
            dictionary,
            feature_objects,
            values_by_feature_uid,
            schema,
            members,
            index_feature,
            action="add",
        )
        if host_is_record:
            from .record import (
                apply_inverted_values_through_writes,
                strip_index_for_record_persistence,
            )

            dictionary, feature_objects, inverted_writes = (
                strip_index_for_record_persistence(
                    self._host,
                    schema,
                    dictionary,
                    feature_objects,
                    values_by_feature_uid=values_by_feature_uid,
                )
            )
            apply_inverted_values_through_writes(
                self._host, inverted_writes, replace=False
            )
        return self._add_values(
            feature_objects,
            dictionary,
            values_by_feature_uid=values_by_feature_uid,
            schema=schema,
        )

    def _add_values(
        self,
        feature_objects,
        dictionary,
        *,
        values_by_feature_uid: dict[str, Any] | None = None,
        schema: Schema | None = None,
    ):
        from ..base.dtypes import is_iterable_of_sqlrecord

        host_db = self._host._state.db
        host_is_record = get_registry_name(self._host) == "Record"
        if host_is_record:
            feature_json_values: list[SQLRecord] = []
            links_by_model: dict[type[SQLRecord], list[SQLRecord]] = defaultdict(list)
            record_not_validated_values: dict[str, tuple[str, list[str]]] = {}
            self._collect_record_feature_writes(
                record=self._host,
                feature_objects=feature_objects,
                dictionary=dictionary,
                values_by_feature_uid=values_by_feature_uid,
                feature_json_values=feature_json_values,
                links_by_model=links_by_model,
                not_validated_values=record_not_validated_values,
                schema=schema,
            )
            self._raise_not_validated_values(record_not_validated_values)
            if feature_json_values:
                save(feature_json_values, using=host_db)
            for links in links_by_model.values():
                try:
                    with transaction.atomic(using=host_db):
                        save(links, ignore_conflicts=False, using=host_db)
                except Exception:
                    save(links, ignore_conflicts=True, using=host_db)
            from .record import get_type_schema_index

            if self._host.pk is not None:
                update_fields = set(
                    getattr(self._host, "_mapped_feature_update_fields", set())
                )
                if get_type_schema_index(self._host.type) is not None:  # type: ignore
                    update_fields.add("name")
                if update_fields:
                    SQLRecord.save(self._host, update_fields=sorted(update_fields))
                    del self._host._mapped_feature_update_fields
            return None

        features_labels = defaultdict(list)
        feature_json_values = []
        for feature in feature_objects:
            value = _feature_dict_value(values_by_feature_uid, feature)
            if value is None:
                continue
            if not (
                feature.dtype_as_str.startswith("cat")
                or feature.dtype_as_str.startswith("list[cat")
            ):
                _, converted_value, _ = infer_convert_dtype_key_value(
                    key=feature.name, value=value, dtype_str=feature.dtype_as_str
                )
                filter_kwargs = {"feature": feature, "value": converted_value}
                feature_value, _ = JsonValue.get_or_create(**filter_kwargs)
                feature_json_values.append(feature_value)
            else:
                # An empty collection has no labels to link. Existing links were
                # already removed by the caller.
                if isinstance(value, (list, tuple, set)) and not value:
                    continue
                if isinstance(value, BaseSQLRecord) or is_iterable_of_sqlrecord(value):
                    if isinstance(value, BaseSQLRecord):
                        label_records = [value]
                    else:
                        label_records = value  # type: ignore
                    for record in label_records:
                        if record._state.adding:
                            raise ValidationError(
                                f"Please save {record} before annotation."
                            )
                        features_labels[
                            record.__class__.__get_name_with_module__()
                        ].append((feature, record))
                else:
                    raise ValidationError(
                        f"Categorical value for feature {feature.name!r} must already "
                        "be a saved record."
                    )
        if features_labels:
            self._add_label_feature_links(features_labels)
        if feature_json_values:
            to_insertjson_values = [
                record for record in feature_json_values if record._state.adding
            ]
            if to_insertjson_values:
                save(to_insertjson_values)
            links = [
                self._host.json_values.through(
                    **{
                        f"{get_registry_name(self._host).lower()}_id": self._host.id,
                        "jsonvalue_id": json_value.id,
                    }
                )
                for json_value in feature_json_values
            ]
            # a link might already exist, hence ignore_conflicts is needed
            save(links, ignore_conflicts=True)

    def set_values(
        self,
        values: dict[str | Feature, Any],
        feature_field: FieldAttr = Feature.name,
        schema: Schema = None,
    ) -> None:
        """Set values for features.

        Note that, in the context of annotating an `Artifact`, this does **not** affect the annotations derived from the artifact's dataset features. It only sets
        the artifact's external feature annotations.

        A call replaces those external annotations with `values`. Annotations for
        features omitted from `values` are removed. When a schema applies (an
        artifact's external schema, a record type schema, or `schema`), every key
        must be a member of that schema. String keys and `Feature` objects that
        are not members raise `ValidationError` before any annotation is removed.

        Feature values of `None`, `[]`, or `{}` are validated as nulls before
        annotations are removed; no links are stored for these values.
        An empty input dictionary clears external feature annotations, subject to any
        supplied or inherited schema's validation requirements.

        Each categorical string must resolve to one record within the declared
        type and categorical filters. If the match is still ambiguous, pass the
        intended record object instead of a string.

        Args:
            values: A dictionary of keys (features) & values (labels, strings, numbers, booleans, datetimes, etc.).
                String keys are the schema identifier: feature names, or feature uids when the schema `itype` is `Feature.uid`. `Feature` objects are also accepted.
            feature_field: The field of a registry to map the keys of the `values` dictionary in case strings are passed.
            schema: Schema to validate against.

        Examples:

            You can use `set_values()` in combination with the `.features` attribute of three entities. For examples, see:

            - artifacts: :meth:`~lamindb.Artifact.features`
            - records: :meth:`~lamindb.Record.features`
            - runs: :meth:`~lamindb.Run.features`

            You can pass a schema to validate the dictionary::

                species = ln.Feature(name="species", dtype=str).save()
                schema = ln.Schema([species]).save()
                artifact.features.set_values({species: "bird"}, schema=schema)
        """
        with transaction.atomic(using=self._host._state.db):
            self._set_values(values, feature_field, schema, replace_all=True)

    def update_values(
        self,
        values: dict[str | Feature, Any],
        feature_field: FieldAttr = Feature.name,
        schema: Schema = None,
    ) -> None:
        """Replace values of the supplied features, preserving all other features.

        Supports to-one and to-many features on Records, Artifacts, and Runs.
        Missing annotations are added. Feature values of `None`, `[]`, or `{}`
        are validated as nulls and remove a feature's values. An empty input
        dictionary does nothing. A supplied or inherited schema validates
        the complete resulting annotations before any values are replaced.

        Artifact annotations derived from dataset features cannot be updated.
        Keys and values are resolved and validated as in `set_values()`.
        The replacement, including inverse relationships, is transactional.

        Args:
            values: Schema identifiers, or saved `Feature` objects, mapped to new values.
                String keys are feature names, or feature uids when the schema `itype` is `Feature.uid`.
                Lists replace the entire value collection rather than append to it.
            feature_field: Field used to resolve string feature keys.
            schema: Schema to validate against.

        Examples:

            Replace a score and a list of cell types while preserving other annotations::

                record.features.update_values({score: 2.0, cell_types: [b_cell, t_cell]})
        """
        if not values:
            return None
        with transaction.atomic(using=self._host._state.db):
            self._set_values(values, feature_field, schema, replace_all=False)

    def _current_values_for_validation(
        self, members, index_feature, schema: Schema
    ) -> dict[str, Any]:
        """Read schema features by identity, retaining categorical record objects."""
        from lamindb.curators.core import feature_identifier

        dictionary = self.get_values(external_only=True)
        features = _features_for_identifier(list(members), index_feature)
        dictionary = _rekey_name_dict_to_identifier(dictionary, features, schema)
        host_name = get_registry_name(self._host).lower()
        if host_name == "record" and index_feature is not None:
            dictionary[feature_identifier(index_feature, schema)] = self._host.name
        for feature in members:
            ident = feature_identifier(feature, schema)
            if (
                host_name == "record"
                and index_feature is not None
                and feature.uid == index_feature.uid
            ):
                continue
            if host_name == "record":
                from .record import (
                    _backward_related_objects,
                    get_feature_sqlrecord_field,
                    get_feature_values_through_source_uid,
                )

                field_name = get_feature_sqlrecord_field(feature)
                if field_name is not None:
                    value = getattr(self._host, field_name)
                    if value is not None:
                        dictionary[ident] = value
                    else:
                        dictionary.pop(ident, None)
                    continue
                source_uid = get_feature_values_through_source_uid(feature)
                if source_uid is not None:
                    source_feature = Feature.objects.using(self._host._state.db).get(
                        uid=source_uid
                    )
                    related = _backward_related_objects(
                        self._host, feature, source_feature
                    )
                    # A reverse values_through feature is always list[Record].
                    dictionary[ident] = [link.record for link in links]
                    continue
            if not feature.dtype_as_str.startswith(("cat", "list[cat")):
                json_values = (
                    self._host.values_json
                    if host_name == "record"
                    else self._host.json_values
                )
                values = list(
                    json_values.filter(feature_id=feature.id).values_list(
                        "value", flat=True
                    )
                )
                if is_datetime_dtype(feature.dtype_as_str):
                    values = [datetime.fromisoformat(value) for value in values]
                elif feature.dtype_as_str == "date":
                    values = [date.fromisoformat(value) for value in values]
                if values:
                    dictionary[ident] = values[0] if len(values) == 1 else values
                else:
                    dictionary.pop(ident, None)
                continue
            records: list[SQLRecord] = []
            for parsed in parse_dtype(feature._dtype_str):
                link_model, value_field, _ = get_categorical_link_info(
                    self._host.__class__, parsed["registry"], self._host._state.db
                )
                links = (
                    link_model.objects.using(self._host._state.db)
                    .filter(
                        **{f"{host_name}_id": self._host.id, "feature_id": feature.id}
                    )
                    .select_related(value_field)
                    .order_by("id")
                )
                records.extend(getattr(link, value_field) for link in links)
            if records:
                dictionary[ident] = (
                    records
                    if feature.dtype_as_str.startswith("list[") or len(records) > 1
                    else records[0]
                )
            else:
                dictionary.pop(ident, None)
        # Cleared nullable annotations have no stored links. Reconstruct their
        # null values only for validation of later partial updates.
        for feature in members:
            if feature.nullable and (
                index_feature is None or feature.uid != index_feature.uid
            ):
                ident = feature_identifier(feature, schema)
                dictionary[ident] = _normalize_feature_value(dictionary.get(ident))
        return dictionary

    def _set_values(self, values, feature_field, schema, *, replace_all: bool):
        host_is_record = get_registry_name(self._host) == "Record"
        host_is_artifact = get_registry_name(self._host) == "Artifact"
        # rename to distinguish from the values inside the dict
        (
            dictionary,
            string_key_values,
            explicit_features,
            values_by_feature_uid,
        ) = self._resolve_feature_value_dictionary(values)
        if (
            host_is_record
            and self._host.type is not None
            and self._host.type.schema is not None  # type: ignore
        ):
            assert schema is None, "Cannot pass schema if record.type has schema."
            schema = self._host.type.schema  # type: ignore
        if host_is_artifact:
            external_schema = self._get_external_schema()
            schema = external_schema if replace_all else external_schema or schema
        if not dictionary and schema is None:
            self._remove_values()
            return None
        validate_complete = not replace_all and schema is not None
        schema, feature_objects, members, index_feature = self._curation_features(
            schema=schema,
            explicit_features=explicit_features,
            string_key_values=string_key_values,
            feature_field=feature_field,
        )
        # `_curation_features` only resolves string keys that are schema members.
        # Reject the rest before `_remove_values()`, which would otherwise delete
        # those annotations and never write them back.
        missing_keys = _unknown_feature_keys(
            string_key_values, members, index_feature, schema
        )
        if missing_keys:
            raise ValidationError(
                f"These feature keys are not in the provided schema: {missing_keys}"
            )
        dictionary = _identifier_keyed_dictionary(
            dictionary,
            values_by_feature_uid,
            _features_for_identifier(feature_objects, index_feature),
            schema,
        )
        validation_dictionary = None
        if validate_complete:
            validation_dictionary = self._current_values_for_validation(
                members, index_feature, schema
            )
        self._validate_feature_values(
            dictionary,
            feature_objects,
            values_by_feature_uid,
            schema,
            members,
            index_feature,
            action="set" if replace_all else "update",
            validation_dictionary=validation_dictionary,
        )
        if host_is_record:
            from .record import (
                apply_inverted_values_through_writes,
                strip_index_for_record_persistence,
            )

            dictionary, feature_objects, inverted_writes = (
                strip_index_for_record_persistence(
                    self._host,
                    schema,
                    dictionary,
                    feature_objects,
                    values_by_feature_uid=values_by_feature_uid,
                    replace=True,
                )
            )
        else:
            inverted_writes = []
        features_to_remove: list[str | Feature] | None = (
            None if replace_all else list(feature_objects)
        )
        self._remove_values(features_to_remove, missing_ok=not replace_all)
        self._add_values(
            feature_objects,
            dictionary=dictionary,
            values_by_feature_uid=values_by_feature_uid,
            schema=schema,
        )
        if host_is_record:
            apply_inverted_values_through_writes(
                self._host, inverted_writes, replace=True
            )

    def _feature_validation_message(
        self,
        values: dict[str, Any],
        features: list[Feature],
        error: BaseException,
        *,
        action: str = "set",
    ) -> str:
        """Name the host record and each feature assignment that failed validation."""
        host_kind = get_registry_name(self._host)
        name = getattr(self._host, "name", None)
        identity = f"{host_kind} {name!r}" if name else host_kind
        qualifiers: list[str] = []
        uid = getattr(self._host, "uid", None)
        if uid:
            qualifiers.append(f"uid={uid}")
        type_name = getattr(getattr(self._host, "type", None), "name", None)
        if type_name:
            qualifiers.append(f"type={type_name!r}")
        if qualifiers:
            identity += f" ({', '.join(qualifiers)})"
        dtype_by_name = {
            feature.name: feature._dtype_str
            for feature in features
            if isinstance(getattr(feature, "_dtype_str", None), str)
        }
        assignments = []
        for key, value in values.items():
            dtype = dtype_by_name.get(key)
            dtype_label = f" ({dtype})" if dtype else ""
            assignments.append(f"{key!r}{dtype_label}={value!r}")
        feature_text = ", ".join(assignments) if assignments else "(none)"
        return f"Failed to {action} features on {identity}: {feature_text}. {error}"

    def _get_external_schema(self) -> Schema | None:
        schema = self._host.schema
        if schema is None:
            return None
        # The external slot wins for every otype, including unstructured files.
        slot_schema = external_slot_schema(schema)
        if slot_schema is not None:
            return slot_schema
        # A flat schema on an unstructured artifact is itself the external schema.
        if self._host.otype is None and not schema.slots:
            return schema
        return None

    def remove_values(
        self,
        feature: (
            str | Feature | list[str | Feature] | dict[str | Feature, Any | None] | None
        ) = None,
        *,
        value: Any | None = None,
    ) -> None:
        """Remove values for features.

        Args:
            feature: Indicate one or several features for which to remove values.
                If `None`, values for all external features will be removed.
                Also supports a dictionary mapping feature keys to values to remove,
                e.g. `{feature: value}`.
            value: An optional value to restrict removal to a single value.
        """
        host_name = get_registry_name(self._host).lower()
        host_is_artifact = host_name == "artifact"

        if host_is_artifact:
            external_schema = self._get_external_schema()
            if external_schema is not None:
                raise ValueError(
                    "Cannot remove values if artifact has external schema."
                )
        return self._remove_values(
            feature,
            value=value,
        )

    def _features_to_remove(self, feature_input: str | Feature) -> list[Feature]:
        """Resolve a remove_values argument to feature rows.

        A string matches the features already linked on this object. That avoids
        `Feature.get(name=...)` when several features share a name. An unlinked
        name uses the same lookup as `add_values` / `set_values`.
        """
        if isinstance(feature_input, str):
            linked = [
                feature
                for feature in _host_feature_objects_from_links(self._host)
                if feature.name == feature_input
            ]
            if linked:
                return linked
            return list(self._get_feature_objects({feature_input: None}, Feature.name))
        feature_record: Feature = feature_input
        if feature_record._state.adding:
            raise ValidationError(
                f"Please save feature '{feature_record.name}' before annotation."
            )
        if (
            self._host._state.db is not None
            and feature_record._state.db != self._host._state.db
        ):
            feature_record = Feature.connect(self._host._state.db).get(
                uid=feature_record.uid
            )
        return [feature_record]

    def _remove_values(
        self,
        feature: (
            str | Feature | list[str | Feature] | dict[str | Feature, Any | None] | None
        ) = None,
        *,
        value: Any | None = None,
        missing_ok: bool = False,
    ) -> None:
        host_name = get_registry_name(self._host).lower()
        host_is_record = host_name == "record"
        host_is_artifact = host_name == "artifact"

        if isinstance(feature, dict):
            if value is not None:
                raise ValueError(
                    "Pass either `value=` or per-feature values via a dictionary, not both."
                )
            for one_feature, one_value in feature.items():
                self._remove_values(one_feature, value=one_value, missing_ok=missing_ok)
            return
        if feature is None:
            linked_features = _host_feature_objects_from_links(self._host)
            if host_is_artifact:
                dataset_feature_ids = {
                    feature_id
                    for schema in self.slots.values()
                    for feature_id in schema.members.values_list("id", flat=True)
                }
                linked_features = [
                    feature_record
                    for feature_record in linked_features
                    if feature_record.id not in dataset_feature_ids
                ]
            feature_inputs: list[str | Feature] = list(linked_features)
        elif not isinstance(feature, list):
            feature_inputs = [feature]
        else:
            feature_inputs = feature
        resolved_features: list[Feature] = []
        for feature_input in feature_inputs:
            resolved_features.extend(self._features_to_remove(feature_input))
        for feature_record in resolved_features:
            if host_is_record and value is None:
                from .record import get_type_schema_index

                index_feature = get_type_schema_index(self._host.type)
                if (
                    index_feature is not None
                    and feature_record.uid == index_feature.uid
                ):
                    # Record sheet index values persist on Record.name, not values_json.
                    continue
            if host_is_artifact:
                for schema in self.slots.values():
                    if feature_record in schema.members:
                        raise ValueError("Cannot remove values for dataset features.")
            filter_kwargs = {"feature": feature_record}
            none_message = f"with value {value!r} " if value is not None else ""
            if feature_record._dtype_str.startswith(("cat[", "list[cat")):  # type: ignore
                if value is not None:
                    if not isinstance(value, SQLRecord):
                        raise TypeError(
                            f"Expected a record for removing categorical feature value, "
                            f"got {value} of type {type(value)}"
                        )
                    assert not host_is_record, "Only artifacts support passing a value."
                found = False
                for parsed in parse_dtype(feature_record._dtype_str):
                    if value is not None and not isinstance(value, parsed["registry"]):
                        continue
                    link_model, value_field, _ = get_categorical_link_info(
                        self._host.__class__, parsed["registry"], self._host._state.db
                    )
                    link_filters = {
                        "feature_id": feature_record.id,
                        f"{get_registry_name(self._host).lower()}_id": self._host.id,
                    }
                    if value is not None:
                        link_filters[f"{value_field}_id"] = value.id
                    link_records = link_model.objects.using(
                        self._host._state.db
                    ).filter(**link_filters)
                    if link_records.exists():
                        found = True
                        link_records.delete()
                if not found and not missing_ok:
                    logger.warning(
                        f"no feature '{feature_record.name}' {none_message}found on "
                        f"{get_registry_name(self._host).lower()} '{self._host.uid}'!"
                    )
            else:
                if value is not None:
                    filter_kwargs["value"] = value
                if host_is_record:
                    feature_values = self._host.values_json.filter(**filter_kwargs)
                else:
                    feature_values = self._host.json_values.filter(**filter_kwargs)
                if not feature_values.exists():
                    if not missing_ok:
                        logger.warning(
                            f"no feature '{feature_record.name}' {none_message}found on {self._host.__class__.__name__.lower()} '{self._host.uid}'!"
                        )
                    continue
                if host_is_record:
                    feature_values.delete(permanent=True)
                else:
                    # the below might leave a dangling feature_value record
                    # but we don't want to pay the price of making another query just to remove this annotation
                    # we can clean the JsonValue registry periodically if we want to
                    self._host.json_values.remove(*feature_values)

    def _add_schema(self, schema: Schema, slot: str) -> None:
        """Annotate artifact with a schema.

        Args:
            schema: `Schema` A schema record.
            slot: `str` The slot that marks where the schema is stored in
                the artifact.
        """
        # TODO: deprecate as soon as we have the Schema-based curators
        if self._host._state.adding:
            raise ValueError(
                "Please save the artifact or collection before adding a feature set!"
            )
        host_db = self._host._state.db
        schema.save(using=host_db)
        kwargs = {
            "artifact_id": self._host.id,
            "schema": schema,
            "slot": slot,
        }
        link_record = (
            self._host.schemas.through.objects.using(host_db)
            .filter(**kwargs)
            .one_or_none()
        )
        if link_record is None:
            self._host.schemas.through(**kwargs).save(using=host_db)
            if slot in self.slots:
                logger.debug(f"replaced existing {slot} feature set")
            self._slots[slot] = schema  # type: ignore

    def _add_from(self, data: Artifact | Collection, transfer_logs: dict = None):
        """Transfer features from a artifact or collection."""
        # This only covers feature sets
        if transfer_logs is None:
            transfer_logs = {"mapped": [], "transferred": [], "run": None}
        from lamindb import settings

        for slot, schema in data.features.slots.items():  # type: ignore
            try:
                members = schema.members
            except ModuleWasntConfigured as err:
                raise ValueError(
                    f"cannot transfer schema slot {slot!r}: {err} "
                    'Pass transfer="sqlrecord" to sync the object without annotations.'
                ) from err
            # Package installed, but this instance was not initialized with the
            # module: `.members` falls back to `.features`.
            # `core.Feature` has no related-name entry, so a missing related name
            # alone is not a missing module.
            if schema.itype and schema.itype != "Composite" and not schema.is_type:
                from lamindb.models.feature import parse_cat_dtype

                from ._relations import get_schema_modules

                registry_str = parse_cat_dtype(schema.itype, is_itype=True)[
                    "registry_str"
                ]
                module_name = (
                    registry_str.split(".", 1)[0] if "." in registry_str else "core"
                )
                if module_name not in get_schema_modules(schema._state.db):
                    raise ValueError(
                        f"cannot transfer schema slot {slot!r} ({schema.itype}): "
                        "the target instance does not have the required schema module loaded "
                        "(e.g. run: lamin settings modules set bionty). "
                        'Pass transfer="sqlrecord" to sync the object without annotations.'
                    )
            if len(members) == 0:
                continue
            if len(members) > settings.annotation.n_max_records:
                logger.warning(
                    f"skipping creating {len(members)} > {settings.annotation.n_max_records} new {members[0].__class__.__name__} records"
                )
                schema_self = schema
                schema_exists = (
                    Schema.filter(hash=schema_self.hash).order_by("id").first()
                )
                if schema_exists is not None:
                    schema_self = schema_exists
                else:
                    schema_self.save()
            else:
                registry = members[0].__class__
                # note here the features are transferred based on an unique field
                field = REGISTRY_UNIQUE_FIELD.get(
                    get_registry_name(registry).lower(), "uid"
                )
                # this will be e.g. be a list of ontology_ids or uids
                member_uids = list(members.values_list(field, flat=True))
                validated = registry.validate(member_uids, field=field, mute=True)
                new_members_uids = list(compress(member_uids, ~validated))
                new_members = members.filter(**{f"{field}__in": new_members_uids})
                n_new_members = len(new_members)
                if len(members) > settings.annotation.n_max_records:
                    logger.warning(
                        f"skipping creating {n_new_members} > {settings.annotation.n_max_records} new {registry.__name__} records"
                    )
                if n_new_members > 0:
                    # transfer foreign keys needs to be run before transfer to default db
                    transfer_fk_to_default_db_bulk(
                        new_members, None, transfer_logs=transfer_logs
                    )
                    for feature in new_members:
                        # not calling save=True here as in labels, because want to
                        # bulk save below
                        # transfer_fk is set to False because they are already transferred
                        # in the previous step transfer_fk_to_default_db_bulk
                        transfer_to_default_db(
                            feature,
                            None,
                            transfer_fk=False,
                            transfer_logs=transfer_logs,
                        )
                    save(
                        new_members, ignore_conflicts=True
                    )  # conflicts arising from existing records are ignored

                # create a new feature set from feature values using the same uid
                schema_self = Schema.from_values(
                    member_uids, field=getattr(registry, field)
                )
                if schema_self is None:
                    if hasattr(registry, "organism_id"):
                        logger.warning(
                            f"Schema is not transferred, check if organism is set correctly: {schema}"
                        )
                    continue
                # Preserve reused records; only new equivalent schemas take the source UID.
                if schema_self._state.adding and schema_self.hash == schema.hash:
                    schema_self.uid = schema.uid
                logger.info(f"saving {slot} schema: {schema_self}")
            try:
                self._host.features._add_schema(schema_self, slot)
            except IntegrityError:
                logger.warning(
                    f"updating annotation of artifact {self._host.uid} with feature set for slot: {slot}"
                )
                self._host.schemas.through.objects.get(
                    artifact_id=self._host.id, slot=slot
                ).delete()
                self._host.features._add_schema(schema_self, slot)


def _null_sentinel_for_pandas_dtype(dtype: Any) -> Any:
    """Missing value accepted by `pd.Series(..., dtype=dtype)`.

    Extension dtypes (`string`, `boolean`, `Int64`) accept `pd.NA` and reject
    `None`. Numpy floating dtypes accept `NaN` and reject `pd.NA`.
    """
    import numpy as np
    import pandas as pd

    if isinstance(dtype, pd.api.extensions.ExtensionDtype):
        return pd.NA
    resolved = dtype
    if not isinstance(resolved, np.dtype):
        try:
            resolved = pd.api.types.pandas_dtype(dtype)
        except (TypeError, ValueError):
            return pd.NA
    if isinstance(resolved, np.dtype) and resolved.kind == "f":
        return np.nan
    return pd.NA


def bulk_set_features_in_records(
    records: Iterable[Record], using: str | None = None
) -> None:
    import numpy as np

    """Bulk-set lazy feature dictionaries for records.

    Intended for records created via `Record(features=...)` and persisted with
    `ln.save([...])`.
    """
    import pandas as pd

    from lamindb.curators.core import (
        DataFrameCurator,
        _feature_column_field,
        feature_identifier,
    )

    records_with_features = [
        record
        for record in records
        if hasattr(record, "_features") and record._features is not None
    ]
    if len(records_with_features) == 0:
        return None

    using = using if using not in (None, "default") else None

    batch_schema: Schema | None = None
    batch_schema_index: Feature | None = None
    # string_key_values is only needed while rows are still keyed by the caller.
    keyed_records: list[
        tuple[
            Record,
            FeatureManager,
            dict[str, Any],
            dict[str, Any],
            list[Feature],
            dict[str, Any],
        ]
    ] = []
    prepared_rows: list[dict[str, Any]] = []
    for record in records_with_features:
        schema = None
        if record.type is not None and record.type.schema is not None:
            schema = record.type.schema
        if schema is None:
            raise ValidationError(
                "Bulk setting features in records requires all records to have the same non-null type schema."
            )
        if batch_schema is None:
            batch_schema = schema
            batch_schema_index = batch_schema.index  # one DB query for the whole batch
        elif schema.id != batch_schema.id:
            raise ValidationError(
                "Bulk setting features in records requires all records to have the same type schema."
            )
        manager = record.features
        (
            dictionary,
            string_key_values,
            explicit_features,
            values_by_feature_uid,
        ) = manager._resolve_feature_value_dictionary(record._features)

        if (
            batch_schema_index is not None
            and record.name is not None
            and batch_schema_index.uid not in values_by_feature_uid
        ):
            dictionary[feature_identifier(batch_schema_index, schema)] = record.name
        keyed_records.append(
            (
                record,
                manager,
                dictionary,
                string_key_values,
                explicit_features,
                values_by_feature_uid,
            )
        )

    assert batch_schema is not None  # noqa: S101
    schema_features = list(batch_schema.members.all())
    from .feature import convert_to_pandas_dtype
    from .record import move_schema_index_column_to_dataframe_index

    features_for_keys = _features_for_identifier(schema_features, batch_schema_index)
    prepared_rows = []
    prepared_records: list[
        tuple[Record, FeatureManager, dict[str, Any], list[Feature], dict[str, Any]]
    ] = []
    for (
        record,
        manager,
        dictionary,
        string_key_values,
        explicit_features,
        values_by_feature_uid,
    ) in keyed_records:
        if _feature_column_field(batch_schema) != "name":
            missing_keys = _unknown_feature_keys(
                string_key_values, schema_features, batch_schema_index, batch_schema
            )
            if missing_keys:
                raise ValidationError(
                    f"These feature keys are not in the provided schema: {missing_keys}"
                )
        dictionary = _identifier_keyed_dictionary(
            dictionary, values_by_feature_uid, features_for_keys, batch_schema
        )
        prepared_rows.append(dictionary)
        prepared_records.append(
            (record, manager, dictionary, explicit_features, values_by_feature_uid)
        )

    # Build the validation dataframe column-by-column with the dtype declared by
    # each schema feature, instead of calling pd.DataFrame(prepared_rows) and
    # letting pandas re-infer dtypes. A naive pd.DataFrame would widen partial-null
    # columns (bool -> object, int -> float64), failing validation for valid input.
    # Supplying each column's declared pandas dtype up front propagates the type
    # correctly through construction and removes the need for per-type casting.
    # Note: benchmark this when modifying, for reference -> https://lamin.ai/laminlabs/lamindata/transform/JuJZZEsit1KV
    feature_dtype_by_key = {
        feature_identifier(feature, batch_schema): convert_to_pandas_dtype(
            feature.dtype_as_str
        )
        for feature in schema_features
    }
    # single pass to discover which columns actually appear across all rows
    # (explicitly supplied feature dictionaries may have different keys)
    present_columns: set[str] = set()
    for row in prepared_rows:
        present_columns.update(row)

    # schema features first (stable, declared order), then any extra injected
    # columns (e.g. the index/name), sorted for determinism
    ordered_columns = [
        feature_identifier(feature, batch_schema)
        for feature in schema_features
        if feature_identifier(feature, batch_schema) in present_columns
    ]
    ordered_columns += sorted(
        column for column in present_columns if column not in feature_dtype_by_key
    )

    data: dict[str, pd.Series] = {}
    multivalued_columns: list[str] = []
    for column in ordered_columns:
        target_dtype = feature_dtype_by_key.get(column)
        # Normalized null values and missing keys need a dtype-specific sentinel.
        # Extension dtypes need pd.NA. Numpy floats reject pd.NA
        # (`float() argument must be a ... number, not 'NAType'`), so those
        # columns use NaN, which is also what a nullable float64 frame stores.
        missing = (
            _null_sentinel_for_pandas_dtype(target_dtype)
            if target_dtype is not None
            else pd.NA
        )
        values = [
            missing if v is None or v is pd.NA else v
            for v in (row.get(column, missing) for row in prepared_rows)
        ]
        is_multivalued = any(
            isinstance(v, (list, tuple, set, np.ndarray)) for v in values
        )
        if target_dtype is not None and not is_multivalued:
            data[column] = pd.Series(values, dtype=target_dtype)
        else:
            data[column] = pd.Series(values, dtype="object")
        if is_multivalued:
            multivalued_columns.append(column)
    if data:
        dataframe = pd.DataFrame(data)
    else:
        dataframe = pd.DataFrame(index=range(len(prepared_rows)))

    dataframe = move_schema_index_column_to_dataframe_index(dataframe, batch_schema)
    # set after the index move, which does not preserve `.attrs`
    for column in multivalued_columns:
        dataframe.attrs[column] = "list_of_categories"
    # Single-pass dataframe curation:
    # validate schema and resolve categoricals once for the entire batch.
    #
    # The resolved label records are then reused below when creating per-record
    # link rows, avoiding repeated registry calls for each row.
    # Column keys are the schema identifier (feature name, or uid when itype is Feature.uid).
    curator = DataFrameCurator(dataframe, batch_schema, using=using)
    curator.validate()

    members_by_key: dict[str, list[Feature]] = defaultdict(list)
    schema_member_ids: set[int] = set()
    resolved_records_by_feature_id: dict[int, dict[Any, list[SQLRecord]]] = {}
    for feature in schema_features:
        members_by_key[feature_identifier(feature, batch_schema)].append(feature)
        schema_member_ids.add(feature.id)
        if not (
            feature.dtype_as_str.startswith("cat")
            or feature.dtype_as_str.startswith("list[cat")
        ):
            continue
        cat_vector = curator.cat._cat_vectors.get(
            feature_identifier(feature, batch_schema)
        )
        if cat_vector is None or cat_vector.records is None:
            continue
        # Build lookup cache:
        #   feature.id -> raw value -> [resolved label records]
        #
        # We intentionally keep a list of records per value to support
        # list-categorical and potential multi-match cases consistently with
        # existing link creation semantics.
        cache_for_feature: dict[Any, list[SQLRecord]] = defaultdict(list)
        for label_record in cat_vector.records:
            key = getattr(label_record, cat_vector._field_name)
            normalized_key = key.item() if isinstance(key, np.generic) else key
            cache_for_feature[normalized_key].append(label_record)
        resolved_records_by_feature_id[feature.id] = dict(cache_for_feature)

    feature_json_values: list[SQLRecord] = []
    links_by_model: dict[type[SQLRecord], list[SQLRecord]] = defaultdict(list)
    not_validated_values: dict[str, tuple[str, list[str]]] = {}
    for (
        record,
        manager,
        dictionary,
        explicit_features,
        values_by_feature_uid,
    ) in prepared_records:
        keys = list(dictionary.keys())
        features_not_in_schema = [
            feature.name
            for feature in explicit_features
            if feature.id not in schema_member_ids
        ]
        if features_not_in_schema:
            raise ValidationError(
                "These feature keys are not in the provided schema: "
                f"{features_not_in_schema}"
            )
        looked_up_features = [
            feature for key in keys for feature in members_by_key.get(key, [])
        ]
        feature_objects = manager._merge_feature_objects(
            explicit_features, looked_up_features
        )
        from .record import (
            apply_inverted_values_through_writes,
            strip_index_for_record_persistence,
        )

        dictionary, feature_objects, inverted_writes = (
            strip_index_for_record_persistence(
                record,
                batch_schema,
                dictionary,
                feature_objects,
                values_by_feature_uid=values_by_feature_uid,
                index_feature=batch_schema_index,
            )
        )
        apply_inverted_values_through_writes(record, inverted_writes, replace=True)
        manager._collect_record_feature_writes(
            record=record,
            feature_objects=feature_objects,
            dictionary=dictionary,
            values_by_feature_uid=values_by_feature_uid,
            feature_json_values=feature_json_values,
            links_by_model=links_by_model,
            not_validated_values=not_validated_values,
            resolved_records_by_feature_id=resolved_records_by_feature_id,
            schema=batch_schema,
        )
    FeatureManager._raise_not_validated_values(not_validated_values)
    if feature_json_values:
        save(feature_json_values, using=using)
    for links in links_by_model.values():
        try:
            save(links, ignore_conflicts=False, using=using)
        except Exception:
            save(links, ignore_conflicts=True, using=using)
    from .save import bulk_update

    update_fields = set()
    if batch_schema_index is not None:
        update_fields.add("name")
    for record in records_with_features:
        update_fields.update(getattr(record, "_mapped_feature_update_fields", set()))
    if update_fields:
        # keep bulk update narrow to fields touched through mapped schema features
        bulk_update(
            records_with_features, update_fields=sorted(update_fields), using=using
        )
    for record in records_with_features:
        if hasattr(record, "_mapped_feature_update_fields"):
            del record._mapped_feature_update_fields
        del record._features
    return None
