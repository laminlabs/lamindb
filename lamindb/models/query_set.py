from __future__ import annotations

import ast
import warnings
from collections import UserList, defaultdict
from collections.abc import Iterable
from collections.abc import Iterable as IterableType
from typing import TYPE_CHECKING, Any, Generic, NamedTuple, TypeVar, cast

from django.core.exceptions import FieldError
from django.db import connections, models, transaction
from django.db.models import (
    Case,
    F,
    FilteredRelation,
    ForeignKey,
    IntegerField,
    ManyToManyField,
    Q,
    Subquery,
    When,
)
from django.db.models.fields.related import ForeignObjectRel
from lamindb_setup import logger
from lamindb_setup import settings as setup_settings
from lamindb_setup.core import deprecated
from lamindb_setup.core._docs import doc_args

from ..base.dtypes import (
    is_exact_datetime_dtype,
    is_utc_datetime_dtype,
    parse_exact_datetime_dtype,
)
from ..base.types import (
    BRANCH_STATUS_TO_CODE,
    PROJECT_STATUS_TO_CODE,
    RUN_STATUS_TO_CODE,
)
from ..base.utils import concrete_model, get_registry_name
from ..errors import DoesNotExist, MultipleResultsFound, ValidationError
from ._is_versioned import IsVersioned, _adjust_is_latest_when_deleting_is_versioned
from .can_curate import CanCurate, _inspect, _standardize, _validate
from .query_manager import SEARCH_QUERY_DEFAULT_LIMIT, _lookup, _search
from .sqlrecord import Registry, SQLRecord

if TYPE_CHECKING:
    import pandas as pd

    from lamindb.base.types import ListLike, StrField
    from lamindb.models import (
        Branch,
        Feature,
        Schema,
    )

T = TypeVar("T")


def _db_is_current_instance(db: str | None) -> bool:
    """Whether `db` is the connected instance rather than a remote database.

    `None`, `"default"`, and the instance slug are local. A bare name,
    `owner/name`, or `https://lamin.ai/owner/name` is local when it resolves to
    the same owner and name as `SQLRecord.connect()`. An existing Django
    connection alias stays remote unless it is the slug, because `connect()`
    uses that alias as-is.
    """
    instance = setup_settings.instance
    if db is None or db == "default" or db == instance.slug:
        return True
    # A registered alias is a Model.connect() database, not an unresolved name.
    try:
        if db in connections.databases:
            return False
    except Exception as e:
        logger.warning(f"could not check database connection aliases: {e}")
    from lamindb_setup._connect_instance import get_owner_name_from_identifier

    try:
        owner, name = get_owner_name_from_identifier(db)
    except Exception as e:
        logger.warning(f"could not resolve database identifier {db!r}: {e}")
        return False
    return owner == instance.owner and name == instance.name


def get_default_branch_ids(
    branch: Branch | None = None, db: str | None = None
) -> list[int]:
    """Return branch IDs to include in default queries.

    By default, queries include records on the main branch (branch_id=1) but exclude trashed (branch_id=-1)
    and archived records (branch_id=0). This matches behavior of familiar tools like GitHub, Slack, and
    email clients.

    If a user switches to another branch via `lamin switch branch`, the main branch will still be included.

    Returns:
        List containing the default branch and current branch if different.
    """
    if branch is None:
        # Remote Model.connect() queries only include main. Current-instance
        # aliases (short name, URL, slug) follow the local branch.
        if not _db_is_current_instance(db):
            return [1]
        branch_id = setup_settings.branch.id
    else:
        branch_id = branch.id
    branch_ids = [branch_id]
    if branch_id != 1:  # add the main branch by default
        branch_ids.append(1)
    return branch_ids


def one_helper(
    self: QuerySet | SQLRecordList,
    does_not_exist_msg: str | None = None,
    raise_doesnotexist: bool = True,
    not_exists: bool | None = None,
    raise_multipleresultsfound: bool = True,
):
    # LIMIT 2 distinguishes 0, 1, and many without fetching the whole queryset
    records = self[:2]
    if not_exists is None:
        not_exists = len(records) == 0
    if not_exists:
        if raise_doesnotexist:
            raise DoesNotExist(does_not_exist_msg)
        else:
            return None
    elif len(records) > 1:
        if raise_multipleresultsfound:
            raise MultipleResultsFound(self)
        else:
            return records[0]
    else:
        return records[0]


def map_query_kwargs(queryset, expressions):
    from lamindb.models import (
        Artifact,
        Branch,
        Feature,
        Project,
        Run,
    )

    model = concrete_model(queryset.model)
    if issubclass(model, IsVersioned):
        name_mappings = {
            "version": "version_tag",
        }
    else:
        name_mappings = {}

    if model is Artifact:
        # backward compatibility with old conventions
        name_mappings.update(
            {
                "transform": "run__transform",
                "feature_sets": "schemas",
            }
        )
    if model is Feature:
        name_mappings.update(
            {
                "dtype": "_dtype_str",
                "dtype_as_str": "_dtype_str",
            }
        )
    if model in {Run, Branch, Project}:
        name_mappings.update(
            {
                "status": "_status_code",
            }
        )

    # If no mappings to apply, return expressions as-is
    if not name_mappings:
        return expressions
    was_list = False
    if isinstance(expressions, list):
        was_list = True
        expressions = {field: True for field in expressions}
    mapped = {}
    status_mapping = None
    if model is Run:
        status_mapping = RUN_STATUS_TO_CODE
    elif model is Branch:
        status_mapping = BRANCH_STATUS_TO_CODE
    elif model is Project:
        status_mapping = PROJECT_STATUS_TO_CODE

    def _map_status_value(value):
        if isinstance(value, str):
            if value not in status_mapping:
                expected = ", ".join(f"'{status}'" for status in status_mapping)
                raise ValueError(
                    f"Invalid {queryset.model.__name__} status '{value}'. "
                    f"Expected one of: {expected}."
                )
            return status_mapping[value]
        if isinstance(value, IterableType) and not isinstance(value, str):
            return [
                status_mapping[v] if isinstance(v, str) and v in status_mapping else v
                for v in value
            ]
        return value

    for field, value in expressions.items():
        parts = field.split("__")
        if parts[0] in name_mappings:
            # Issue deprecation warnings
            if model is Artifact and parts[0] == "feature_sets":
                warnings.warn(
                    "Querying Artifact by `feature_sets` is deprecated. Use `schemas` instead.",
                    DeprecationWarning,
                    stacklevel=4,
                )
            elif model is Feature and parts[0] == "dtype":
                warnings.warn(
                    "Querying Feature by `dtype` is deprecated. Use `dtype_as_str` instead. "
                    "Notice the new dtype encoding format for Record and ULabel subtypes.",
                    DeprecationWarning,
                    stacklevel=4,
                )
            new_field = name_mappings[parts[0]] + (
                "__" + "__".join(parts[1:]) if len(parts) > 1 else ""
            )
            mapped[new_field] = (
                _map_status_value(value) if parts[0] == "status" else value
            )
        else:
            mapped[field] = value
    return list(mapped.keys()) if was_list else mapped


def process_expressions(queryset: QuerySet, queries: tuple, expressions: dict) -> dict:
    def _map_databases(value: Any, key: str, target_db: str) -> tuple[str, Any]:
        if isinstance(value, SQLRecord):
            if value._state.db != target_db:
                logger.warning(
                    f"passing record from database {value._state.db} to query {target_db}, matching on uid '{value.uid}'"
                )
                return f"{key}__uid", value.uid
            return key, value

        if (
            key.endswith("__in")
            and isinstance(value, IterableType)
            and not isinstance(value, str)
        ):
            if any(
                isinstance(v, SQLRecord) and v._state.db != target_db for v in value
            ):
                logger.warning(
                    f"passing records from another database to query {target_db}, matching on uids"
                )
                return key.replace("__in", "__uid__in"), [
                    v.uid if isinstance(v, SQLRecord) else v for v in value
                ]
            return key, value

        return key, value

    branch_fields = {"branch", "branch_id"}
    branch_prefixes = ("branch__", "branch_id__")

    def queries_contain_branch(queries: tuple) -> bool:
        """Check if any Q object in queries references branch or branch_id."""

        def check_q_object(q: Q) -> bool:
            # Q objects store their conditions in q.children
            for child in q.children:
                if isinstance(child, tuple) and len(child) == 2:
                    # Normal condition: (key, value)
                    key = child[0]
                    if key in branch_fields or key.startswith(branch_prefixes):
                        return True
                elif isinstance(child, Q):
                    # Q(branch=...) | Q(key=...) stores nested Q children; skip
                    # that and the default branch_id filter would hide other branches
                    if check_q_object(child):
                        return True
            return False

        return any(check_q_object(q) for q in queries if isinstance(q, Q))

    expressions = map_query_kwargs(
        queryset,
        expressions,
    )
    model_has_branch = any(
        field.name == "branch" for field in queryset.model._meta.concrete_fields
    )
    if issubclass(queryset.model, SQLRecord) or model_has_branch:
        # branch_id is set to 1 unless expressions contains id, uid or hash
        id_uid_hash = {"id", "uid", "hash", "id__in", "uid__in", "hash__in"}
        if not any(expression in id_uid_hash for expression in expressions):
            expressions_have_branch = False
            for expression in expressions:
                if expression in branch_fields or expression.startswith(
                    branch_prefixes
                ):
                    expressions_have_branch = True
                    break
            if not expressions_have_branch and not queries_contain_branch(queries):
                expressions["branch_id__in"] = get_default_branch_ids(db=queryset.db)
            else:
                # if branch_id is None, do not apply a filter
                # otherwise, it would mean filtering for NULL values, which doesn't make
                # sense for a non-NULLABLE column
                if "branch_id" in expressions and expressions["branch_id"] is None:
                    expressions.pop("branch_id")
                if "branch" in expressions and expressions["branch"] is None:
                    expressions.pop("branch")

    if queryset._db is not None:
        # only check for database mismatch if there is a defined database on the
        # queryset
        return dict(
            (
                _map_databases(value, key, queryset._db)
                for key, value in expressions.items()
            )
        )
    else:
        return expressions


def get(
    queryset: BasicQuerySet,
    idlike: int | str | None = None,
    **expressions,
) -> SQLRecord:
    # QuerySet.get() always converts to BasicQuerySet before calling this
    assert not isinstance(queryset, QuerySet)
    qs = queryset
    registry = qs.model

    if isinstance(idlike, int):
        return qs.get(id=idlike)
    elif isinstance(idlike, str):
        NAME_FIELD = (
            registry._name_field if hasattr(registry, "_name_field") else "name"
        )
        DOESNOTEXIST_MSG = f"No record found with uid '{idlike}'. Did you forget a keyword as in {registry.__name__}.get({NAME_FIELD}='{idlike}')?"
        # this is the case in which the user passes an under-specified uid
        if issubclass(registry, IsVersioned) and len(idlike) <= registry._len_stem_uid:
            new_qs = qs.filter(uid__startswith=idlike, is_latest=True)
            not_exists = None
            if not new_qs.exists():
                # also try is_latest is False due to nothing found
                new_qs = qs.filter(uid__startswith=idlike, is_latest=False)
            else:
                not_exists = False
            # it doesn't make sense to raise MultipleResultsFound when querying with an
            # underspecified uid
            return one_helper(
                new_qs,
                DOESNOTEXIST_MSG,
                not_exists=not_exists,
                raise_multipleresultsfound=False,
            )
        else:
            qs = qs.filter(uid__startswith=idlike)
            return one_helper(qs, DOESNOTEXIST_MSG)
    else:
        assert idlike is None
        expressions = process_expressions(qs, [], expressions)
        # inject is_latest for consistency with idlike
        is_latest_was_not_in_expressions = "is_latest" not in expressions
        if issubclass(registry, IsVersioned) and is_latest_was_not_in_expressions:
            expressions["is_latest"] = True
        try:
            return qs.get(**expressions)
        except registry.DoesNotExist as e:
            # handle the case in which the is_latest injection led to a missed query
            if "is_latest" in expressions and is_latest_was_not_in_expressions:
                expressions.pop("is_latest")
                # Skip an upload that has not finished. It is not latest yet,
                # and its file may still be missing.
                for result in qs.filter(**expressions).order_by("-created_at"):
                    if getattr(result, "_storage_ongoing", False):
                        continue
                    return result
            raise e


class SQLRecordList(UserList, Generic[T]):
    """Is ordered, can't be queried, but has `.to_dataframe()`."""

    def __init__(self, records: Iterable[T]):
        if isinstance(records, list):
            self.data = records  # Direct assignment if already a list, no copy
        else:
            super().__init__(records)  # Let UserList handle the conversion

    def to_dataframe(self) -> pd.DataFrame:
        import pandas as pd

        if not self.data:
            return pd.DataFrame()
        keys = [key for key in self.data[0].__dict__ if key != "_state"]
        values = [record.__dict__ for record in self.data]
        return pd.DataFrame(values, columns=keys)

    @deprecated(new_name="to_dataframe")
    def df(self) -> pd.DataFrame:
        return self.to_dataframe()

    def to_list(
        self, field: str | None = None
    ) -> list[str]:  # meaningful to be parallel with to_list() in QuerySet
        if field is None:
            return self.data
        return [getattr(record, field) for record in self.data]

    def one(self) -> T:
        """Exactly one result. Throws error if there are more or none."""
        return one_helper(self)

    def save(self) -> SQLRecordList[T]:
        """Save all records to the database."""
        from lamindb.models.save import save

        save(self)
        return self


def get_basic_field_names(
    qs: QuerySet,
    include: list[str],
    features_input: list[str] | str,
    record_metadata: bool = True,
) -> list[str]:
    exclude_field_names = ["updated_at"]
    include_private_fields = False
    if "privates" in include:
        include_private_fields = True
        include.remove("privates")
    field_names = [
        field.name
        for field in qs.model._meta.fields
        if (
            not isinstance(field, models.ForeignKey)
            and field.name not in exclude_field_names
            and (
                not field.name.startswith("_")
                or include_private_fields
                or (
                    field.name == "_dtype_str"
                    and get_registry_name(qs.model) == "Feature"
                )
            )
        )
    ]
    # TODO: harmonize with L1023 in sqlrecord.py
    for field_name in [
        "version_tag",
        "is_latest",
        "is_locked",
        "is_type",
        "created_at",
        "updated_at",
        "created_on",
    ]:
        if field_name in field_names:
            field_names.append(field_names.pop(field_names.index(field_name)))
    field_names += [
        f"{field.name}_id"
        for field in qs.model._meta.fields
        if isinstance(field, models.ForeignKey)
    ]
    # move uid to first position if present
    if "uid" in field_names:
        field_names.insert(0, field_names.pop(field_names.index("uid")))

    # move primary key to second position if present
    pk = qs.model._meta.pk.name if qs.model._meta.pk else None
    if pk and pk in field_names:
        field_names.insert(1, field_names.pop(field_names.index(pk)))
    if include or features_input:
        if record_metadata:
            # if there is features_input, reduce fields to just the first 3
            subset_field_names = field_names[:3]
        else:
            # schema.index export: keep Record.name and id for index resolution / joins
            subset_field_names = []
            if "name" in field_names:
                subset_field_names.append("name")
            if "id" in field_names:
                subset_field_names.append("id")
        intersection = set(field_names) & set(include)
        subset_field_names += list(intersection)
        field_names = subset_field_names
    return field_names


class FeatureLinks(NamedTuple):
    """Links of one link model that fill the column of a feature."""

    prefix: str
    """Prefix of the annotations `feature_id`, `id` and `value_id` of the link."""
    value_col: str
    artifact_id_col: str | None
    """Annotation set for artifact keys. It is null for artifacts that the export leaves out."""
    feature_ids: set[int]
    is_schema_feature: bool
    """Whether the sheet's schema has the feature, whose links then replace the others."""


def get_exported_fields(registry: Registry, feature: Feature) -> dict[str, str]:
    """Map the registries whose linked values `registry` exports to the dtype's fields.

    An empty field stands for the default field of the registry.
    """
    from lamindb.models import Artifact, Run
    from lamindb.models.feature import parse_nested_brackets

    dtype_str = feature._dtype_str
    if dtype_str.startswith("list["):
        dtype_str = dtype_str[5:-1]
    if not (dtype_str.startswith("cat[") and dtype_str.endswith("]")):
        return {}
    fields: dict[str, str] = {}
    for component in dtype_str[4:-1].split("|"):
        parsed = parse_nested_brackets(component)
        fields.setdefault(parsed["registry"], parsed["field"])
    if "Artifact" in fields and "Run" in fields:
        # `ArtifactRun` doesn't store whether a value was set on the artifact or the run
        if registry is Run:
            del fields["Artifact"]
        elif registry is Artifact and next(iter(fields)) != "Run":
            del fields["Run"]
    return fields


def get_feature_annotate_kwargs(
    registry: Registry,
    features: list[str] | str | None,
    qs: QuerySet,
    schema: Schema | None = None,
) -> tuple[dict[str, Any], QuerySet, dict[str, Any], dict[str, list[FeatureLinks]]]:
    from lamindb.models import (
        Artifact,
        ArtifactJsonValue,
        Feature,
        Record,
        RecordJson,
        Run,
        RunJsonValue,
        ULabel,
    )

    registry = concrete_model(registry)
    assert registry in {Artifact, Record, Run}, (
        f'include="features" is only applicable for Artifact, Record, and Run, not {registry.__name__}'
    )

    feature_ids: Any = []
    artifact_run_feature_ids: set[int] = set()
    if features == "queryset":
        ids_list = qs.values_list("id", flat=True)
        for obj in registry._meta.related_objects:
            related_name_attr = getattr(registry, obj.related_name, None)
            if related_name_attr is None or not hasattr(related_name_attr, "through"):
                continue
            link_model = related_name_attr.through
            if not hasattr(link_model, "feature") or link_model.__name__ in {
                "Record_parents",
                "ArtifactRun",
            }:
                continue
            filter_field = get_registry_name(registry).lower()
            if not hasattr(link_model, filter_field):
                continue
            links = link_model.objects.using(qs.db).filter(
                **{filter_field + "_id__in": ids_list}
            )
            feature_ids_for_link_model = links.values_list("feature__id", flat=True)
            feature_ids += feature_ids_for_link_model
        if registry is Artifact:
            feature_ids += (
                ArtifactJsonValue.objects.using(qs.db)
                .filter(artifact_id__in=ids_list)
                .values_list("jsonvalue__feature_id", flat=True)
            )
        elif registry is Run:
            feature_ids += (
                RunJsonValue.objects.using(qs.db)
                .filter(run_id__in=ids_list)
                .values_list("jsonvalue__feature_id", flat=True)
            )
        elif registry is Record:
            # this request is not strictly necessary, but it makes the resulting reshaped
            # dataframe consistent
            feature_ids += (
                RecordJson.objects.using(qs.db)
                .filter(record_id__in=ids_list)
                .values_list("feature__id", flat=True)
            )
        if registry is not Record:
            linked_registry = "Run" if registry is Artifact else "Artifact"
            artifact_run_feature_ids = {
                feature.id
                for feature in Feature.objects.using(qs.db)
                .filter(
                    **{
                        f"links_artifactrun__{registry.__name__.lower()}_id__in": ids_list
                    },
                    _dtype_str__isnull=False,
                )
                .distinct()
                if linked_registry in get_exported_fields(registry, feature)
            }
        # public SQLite clones store nullable foreign keys as text
        feature_ids = {int(id) for id in feature_ids if id is not None}
        artifact_run_feature_ids -= feature_ids
        feature_ids |= artifact_run_feature_ids

    feature_qs = Feature.connect(qs.db).filter(_dtype_str__isnull=False)
    explicit_feature_names = None
    if isinstance(features, list) or (
        isinstance(features, str) and features != "queryset"
    ):
        explicit_feature_names = features if isinstance(features, list) else [features]
        feature_qs = feature_qs.filter(name__in=explicit_feature_names)
        if len(explicit_feature_names) != feature_qs.count():
            logger.warning(
                f"found features and passed features differ:\n - passed: {explicit_feature_names}\n - found: {feature_qs.to_list('name')}"
            )
    else:
        assert features == "queryset"
        feature_qs = feature_qs.filter(id__in=feature_ids)
    schema_feature_ids = set()
    if schema is not None:
        names = dict(feature_qs.values_list("id", "name"))
        schema_feature_ids = {
            feature.id
            for feature in schema.members.filter(name__in=names.values())
            if feature.id in names or get_exported_fields(registry, feature)
        }
        if features == "queryset":
            feature_qs = Feature.connect(qs.db).filter(
                id__in=names.keys() | schema_feature_ids
            )

    # Duplicate feature names map to ambiguous dataframe columns.
    # - for explicit user-provided lists, fail fast and ask for disambiguation
    # - for implicit feature inclusion, choose deterministically and warn
    feature_name_to_features: dict[str, list[Feature]] = defaultdict(list)
    for feature in feature_qs.order_by("id"):
        feature_name_to_features[feature.name].append(feature)
    duplicate_feature_names = {
        name: [feature.id for feature in records]
        for name, records in feature_name_to_features.items()
        if len(records) > 1
    }
    if duplicate_feature_names:
        if explicit_feature_names is not None:
            duplicate_features_requested = {
                name: ids
                for name, ids in duplicate_feature_names.items()
                if name in explicit_feature_names
            }
            if duplicate_features_requested:
                raise ValueError(
                    "Ambiguous feature names passed in `features`: "
                    f"{duplicate_features_requested}. "
                    "Pass disambiguated feature names or avoid duplicate feature names."
                )
        logger.warning(
            "detected duplicate feature names while building dataframe features; "
            "keeping one feature per name (preferring the schema's feature, then "
            "relational dtypes, then the first by ascending id). "
            f"duplicates: {duplicate_feature_names}"
        )
        unique_feature_ids = [
            min(
                records,
                key=lambda feature: (
                    feature.id not in schema_feature_ids,
                    feature.id in artifact_run_feature_ids and registry is Run,
                    not feature._dtype_str.startswith(("cat[", "list[cat[")),
                    feature.id,
                ),
            ).id
            for records in feature_name_to_features.values()
        ]
        feature_qs = feature_qs.filter(id__in=unique_feature_ids)
    # Get the categorical features, the registries they link and the fields to annotate
    exported_fields = {}
    schema_names = set()
    for feature in feature_qs:
        if fields := get_exported_fields(registry, feature):
            exported_fields[feature.name] = fields
            if feature.id in schema_feature_ids:
                schema_names.add(feature.name)
    # `objects` includes the trash: rows can link a feature that was replaced and deleted
    same_name_features = Feature.objects.using(qs.db).filter(
        name__in=exported_fields, _dtype_str__isnull=False
    )
    if features == "queryset":
        same_name_features = same_name_features.filter(id__in=feature_ids)
    same_name_features = list(same_name_features.order_by("id"))
    for feature in same_name_features:
        if feature.name not in schema_names:
            exported_fields[feature.name] = {
                **get_exported_fields(registry, feature),
                **exported_fields[feature.name],
            }
    cat_feature_types = set().union(*exported_fields.values())
    # Get relationships of labels and features
    link_models_on_models = {
        getattr(
            registry, obj.related_name
        ).through.__get_name_with_module__(): obj.related_model
        for obj in registry._meta.related_objects
        if obj.related_model.__get_name_with_module__() in cat_feature_types
        and hasattr(getattr(registry, obj.related_name, None), "through")
        and hasattr(getattr(registry, obj.related_name).through, "feature_id")
    }
    if registry is Artifact:
        link_models_on_models["ArtifactULabel"] = ULabel
    elif registry is Record:
        link_models_on_models["RecordRecord"] = Record
    elif "Artifact" in cat_feature_types:
        link_models_on_models["ArtifactRun"] = Artifact
    link_attributes_on_models = {
        obj.related_name: link_models_on_models[
            obj.related_model.__get_name_with_module__()
        ]
        for obj in registry._meta.related_objects
        if (
            obj.related_model.__get_name_with_module__() in link_models_on_models
            and (
                (
                    # RecordRecord.value also reverse-relates as links_record.
                    not obj.related_name.startswith("links_record")
                    # RecordX value tables have `value`; XRecord tagging tables do not
                    # (`links_reference`, `links_project`, ...). Joining those as
                    # `links_*__value` raises FilteredRelation lookup errors.
                    and hasattr(obj.related_model, "value_id")
                )
                if registry is Record
                else obj.field.name != "value"
            )
        )
    }
    # Prepare Django's annotate for features with filtering
    filtered_relations = {}
    annotate_kwargs = {}
    feature_links = defaultdict(list)

    for link_attr, feature_type_model in link_attributes_on_models.items():
        feature_type = feature_type_model.__get_name_with_module__()
        if feature_type not in cat_feature_types:
            continue
        linking_features = same_name_features
        is_artifact_run = {registry, feature_type_model} == {Artifact, Run}
        if is_artifact_run:
            # `ArtifactRun` also has the links set on the other side
            linking_features = [
                feature
                for feature in same_name_features
                if feature_type in get_exported_fields(registry, feature)
            ]

        # Determine field name
        if registry in {Artifact, Run} and feature_type_model is not registry:
            field_name = (
                feature_type.split(".")[1] if "." in feature_type else feature_type
            ).lower()
        else:
            field_name = "value"

        # Determine if this value model needs branch filtering
        # Skip user relations (RecordUser, ArtifactUser don't have branch)
        should_filter_branch = link_attr not in {"values_user", "links_user"}

        link_path = link_attr
        if is_artifact_run and registry is Run:
            # a run can have many artifacts that link it through other features
            link_path = f"filtered_{link_attr}"
            filtered_relations[link_path] = FilteredRelation(
                link_attr,
                condition=Q(
                    **{
                        f"{link_attr}__feature_id__in": [
                            feature.id for feature in linking_features
                        ]
                    }
                ),
            )

        # Create filtered relation for the value model
        value_relation_path = f"{link_path}__{field_name}"
        filtered_value_relation_name = f"filtered_{link_attr}_{field_name}"

        if should_filter_branch:
            filtered_relations[filtered_value_relation_name] = FilteredRelation(
                value_relation_path,
                condition=Q(
                    **{
                        f"{value_relation_path}__branch_id__in": get_default_branch_ids(
                            db=qs.db
                        )
                    }
                ),
            )
        else:
            # No branch filtering needed
            filtered_relations[filtered_value_relation_name] = FilteredRelation(
                value_relation_path
            )

        link_prefix = f"filtered_{link_attr}"
        for col, field in [
            ("feature_id", "feature_id"),
            ("id", "id"),
            ("value_id", f"{field_name}_id"),
        ]:
            annotate_kwargs[f"{link_prefix}__{col}"] = F(f"{link_path}__{field}")

        # Add annotations for categorical feature fields using the filtered relation
        for name, fields in exported_fields.items():
            if name in schema_names and feature_type not in fields:
                continue
            field = fields.get(feature_type) or getattr(
                feature_type_model, "_name_field", "name"
            )
            value_col = f"{link_prefix}__value__{field}"
            annotate_kwargs[value_col] = F(f"{filtered_value_relation_name}__{field}")
            artifact_id_col = None
            if feature_type == "Artifact" and field == "key":
                artifact_id_col = f"{link_prefix}__value__id"
                annotate_kwargs[artifact_id_col] = F(
                    f"{filtered_value_relation_name}__id"
                )
            feature_links[name].append(
                FeatureLinks(
                    prefix=link_prefix,
                    value_col=value_col,
                    artifact_id_col=artifact_id_col,
                    feature_ids={
                        feature.id
                        for feature in linking_features
                        if feature.name == name
                    },
                    is_schema_feature=name in schema_names,
                )
            )

    # Handle JSON values (no branch filtering needed)
    json_values_attribute = (
        "json_values" if registry in {Artifact, Run} else "values_json"
    )
    annotate_kwargs[f"{json_values_attribute}__feature__name"] = F(
        f"{json_values_attribute}__feature__name"
    )
    annotate_kwargs[f"{json_values_attribute}__feature_id"] = F(
        f"{json_values_attribute}__feature_id"
    )
    annotate_kwargs[f"{json_values_attribute}__value"] = F(
        f"{json_values_attribute}__value"
    )

    return annotate_kwargs, feature_qs, filtered_relations, feature_links


def analyze_lookup_cardinality(
    model_class: SQLRecord, lookup_paths: list[str] | None
) -> dict[str, str]:
    """Analyze lookup cardinality.

    Analyzes Django model lookups to determine if they will result in
    one-to-one or one-to-many relationships when used in annotations.

    Args:
        model_class: The Django model class to analyze
        include: List of lookup paths (e.g. ["created_by__name", "ulabels__name"])

    Returns:
        Dictionary mapping lookup paths to either 'one' or 'many'
    """
    result = {}  # type: ignore
    if lookup_paths is None:
        return result
    for lookup_path in lookup_paths:
        parts = lookup_path.split("__")
        current_model = model_class
        is_many = False

        # Walk through each part of the lookup path
        for part in parts[:-1]:  # Exclude the last part as it's an attribute
            field = None

            # Handle reverse relations
            for f in current_model._meta.get_fields():
                if isinstance(f, ForeignObjectRel) and f.get_accessor_name() == part:
                    field = f
                    is_many = not f.one_to_one
                    if hasattr(f, "field"):
                        current_model = f.field.model
                    break

            # Handle forward relations
            if field is None:
                field = current_model._meta.get_field(part)
                if isinstance(field, ManyToManyField):
                    is_many = True
                    current_model = field.remote_field.model
                elif isinstance(field, ForeignKey):
                    current_model = field.remote_field.model

        result[lookup_path] = "many" if is_many else "one"

    return result


def reorder_subset_columns_in_df(
    df: pd.DataFrame, column_order: list[str], position=3
) -> pd.DataFrame:
    """Reorder subset of columns in dataframe to specified position."""
    valid_columns = [col for col in column_order if col in df.columns]
    all_cols = df.columns.tolist()
    remaining_cols = [col for col in all_cols if col not in valid_columns]
    new_order = remaining_cols[:position] + valid_columns + remaining_cols[position:]
    return df[new_order]


def encode_lamindb_fields_as_columns(
    registry: Registry, fields: str | list[str]
) -> str | dict[str, str]:
    """Encode laminDB specific fields in dataframe with __lamindb_{model_name}_{field_name}__.

    This is needed when reshaping dataframes with features to avoid conflicts between
    laminDB fields and feature names.
    """
    registry = concrete_model(registry)

    def encode(field: str) -> str:
        return f"__lamindb_{registry._meta.model_name}_{field}__"

    registry_field_names = {field.name for field in registry._meta.concrete_fields}

    if isinstance(fields, str):
        return encode(fields) if fields in registry_field_names else fields

    return {field: encode(field) for field in fields if field in registry_field_names}


# https://lamin.ai/laminlabs/lamindata/transform/BblTiuKxsb2g0003
def reshape_annotate_result(
    registry: Registry,
    df: pd.DataFrame,
    field_names: list[str],
    cols_from_include: dict[str, str] | None,
    feature_qs: QuerySet | None,
    feature_links: dict[str, list[FeatureLinks]],
    record_metadata: bool = True,
) -> pd.DataFrame:
    """Reshapes tidy table to wide format.

    Args:
        registry: The registry model (e.g., Artifact)
        df: Input dataframe with experimental data
        field_names: List of basic fields to include in result
        cols_from_include: Dict specifying additional columns to process with types
            ('one' or 'many'), e.g., {'ulabels__name': 'many', 'created_by__name': 'one'}
        feature_qs: QuerySet of features
        feature_links: Links that fill each column of linked values, see
            `get_feature_annotate_kwargs()`
    """
    import pandas as pd

    from lamindb.models import Artifact, Feature, Run

    registry = concrete_model(registry)
    cols_from_include = cols_from_include or {}

    # Initialize result with basic fields (need a copy since we're modifying it)
    result = df[field_names].copy()
    pk_name = registry._meta.pk.name

    # ========== no features requested ==========
    if feature_qs is None or not feature_qs.exists():
        if cols_from_include:
            result = process_cols_from_include(df, result, cols_from_include, pk_name)
        return result.drop_duplicates(subset=[pk_name])

    # ========== process features ==========

    # Protect fields needed for joins and schema index resolution even when
    # record metadata is omitted from the final export.
    fields_map = encode_lamindb_fields_as_columns(registry, df.columns)
    df_encoded = df.rename(columns=fields_map)
    result_encoded = result.rename(columns=fields_map)
    pk_name_encoded = fields_map.get(pk_name, pk_name)  # type: ignore

    # --- Process JSON-stored feature values ---
    json_values_attribute = (
        "json_values" if registry in {Artifact, Run} else "values_json"
    )
    feature_name_col = f"{json_values_attribute}__feature__name"
    feature_value_col = f"{json_values_attribute}__value"

    if all(col in df_encoded.columns for col in [feature_name_col, feature_value_col]):
        json_feature_id_col = f"{json_values_attribute}__feature_id"
        df_json = df_encoded
        if json_feature_id_col in df_encoded.columns:
            selected_features = {feature.name: feature for feature in feature_qs}
            selected_ids = {feature.id for feature in selected_features.values()}
            same_dtype_ids = {
                id
                for id, name, dtype_str in Feature.connect(feature_qs.db)
                .filter(name__in=selected_features)
                .values_list("id", "name", "_dtype_str")
                if dtype_str == selected_features[name]._dtype_str
            }
            # Keep JSON for the selected features, and also JSON whose name was not
            # requested (explicit `features=[...]` still surfaces other measured JSON
            # columns). Rows without a value of the selected feature take the value of
            # the oldest feature with the same name and dtype.
            json_feature_ids = pd.to_numeric(df_encoded[json_feature_id_col])
            priority = json_feature_ids.where(json_feature_ids.isin(same_dtype_ids))
            priority = priority.mask(json_feature_ids.isin(selected_ids), 0)
            keep_requested = priority == priority.groupby(
                [df_encoded[pk_name_encoded], df_encoded[feature_name_col]]
            ).transform("min")
            keep_unrequested = json_feature_ids.notna() & ~df_encoded[
                feature_name_col
            ].isin(selected_features)
            df_json = df_encoded[keep_requested | keep_unrequested]
        if not df_json.empty:
            # Separate dict and non-dict values for different aggregation strategies
            is_dict_or_list = df_json[feature_value_col].apply(
                lambda x: isinstance(x, (dict, list))
            )
            dict_or_list_df = df_json[is_dict_or_list]
            non_dict_or_list_df = df_json[~is_dict_or_list]

            # Aggregate: sets for non-dict values, first for dict values
            groupby_cols = [pk_name_encoded, feature_name_col]
            non_dict_or_list_features = non_dict_or_list_df.groupby(groupby_cols)[
                feature_value_col
            ].agg(set)
            dict_or_list_features = dict_or_list_df.groupby(groupby_cols)[
                feature_value_col
            ].agg("first")

            # Combine and pivot to wide format
            combined_features = pd.concat(
                [non_dict_or_list_features, dict_or_list_features]
            )
            feature_values = combined_features.unstack().reset_index()

            if not feature_values.empty:
                result_encoded = result_encoded.join(
                    feature_values.set_index(pk_name_encoded),
                    on=pk_name_encoded,
                )

    # --- Process categorical/linked features ---
    result_encoded = process_links_features(
        df_encoded, result_encoded, feature_qs, feature_links, pk_name_encoded
    )

    # --- Apply type conversions based on feature metadata ---
    def extract_and_check_scalar(series: pd.Series) -> tuple[pd.Series, bool]:
        """Extract single elements and return if column is now scalar."""
        has_multiple_values = False

        def extract_and_track(value):
            nonlocal has_multiple_values
            if not hasattr(value, "__len__") or isinstance(value, str):
                return value
            if len(value) != 1:
                has_multiple_values = True
                return value
            return next(iter(value))

        extracted = series.apply(extract_and_track)
        is_scalar = not has_multiple_values
        return extracted, is_scalar

    for feature in feature_qs:
        if feature.name not in result_encoded.columns:
            continue

        dtype_str = feature._dtype_str
        if dtype_str.startswith(("list", "dict")):
            is_scalar = False
        else:
            result_encoded[feature.name], is_scalar = extract_and_check_scalar(
                result_encoded[feature.name]
            )

        if is_scalar:
            if dtype_str.startswith("cat"):
                result_encoded[feature.name] = result_encoded[feature.name].astype(
                    "category"
                )
            if dtype_str == "datetime":
                # format and utc args are needed for mixed data
                # pandera expects timezone-naive datetime objects, and hence,
                # we need to localize with None
                result_encoded[feature.name] = pd.to_datetime(
                    result_encoded[feature.name], format="ISO8601", utc=True
                ).dt.tz_localize(None)
            if is_utc_datetime_dtype(dtype_str) or is_exact_datetime_dtype(dtype_str):
                # ISO text has no resolution. An exact feature dtype chooses one.
                # datetime[UTC] keeps whatever unit pandas infers.
                series = pd.to_datetime(
                    result_encoded[feature.name], format="ISO8601", utc=True
                )
                parsed = parse_exact_datetime_dtype(dtype_str)
                if parsed is not None:
                    unit, utc = parsed
                    if not utc:
                        series = series.dt.tz_localize(None)
                    target = (
                        f"datetime64[{unit}, UTC]" if utc else f"datetime64[{unit}]"
                    )
                    if str(series.dtype) != target:
                        series = series.astype(target)
                result_encoded[feature.name] = series
            if dtype_str == "date":
                # see comments for datetime
                result_encoded[feature.name] = (
                    pd.to_datetime(
                        result_encoded[feature.name],
                        format="ISO8601",
                        utc=True,
                    )
                    .dt.tz_localize(None)
                    .dt.date
                )
            if dtype_str == "bool":
                result_encoded[feature.name] = result_encoded[feature.name].astype(
                    "boolean"
                )

        if dtype_str.startswith("list"):
            mask = result_encoded[feature.name].notna()
            result_encoded.loc[mask, feature.name] = result_encoded.loc[
                mask, feature.name
            ].apply(lambda x: list(x) if isinstance(x, (set, list)) else [x])

        if dtype_str == "dict":
            # this is the case when a dict is stored as a string; won't happen
            # within lamindb but might for external data
            first = result_encoded[feature.name].iloc[0]
            if isinstance(first, set) and len(first) == 1:
                result_encoded[feature.name] = result_encoded[feature.name].apply(
                    lambda x: next(iter(x)) if isinstance(x, set) and len(x) == 1 else x
                )
            if isinstance(result_encoded[feature.name].iloc[0], str):
                result_encoded[feature.name] = result_encoded[feature.name].apply(
                    lambda x: ast.literal_eval(x) if isinstance(x, str) else x
                )

    # --- Finalize result ---

    # Reorder columns to prioritize features
    result_encoded = reorder_subset_columns_in_df(
        result_encoded,
        feature_qs.to_list("name"),  # type: ignore
    )

    # Process additional included columns
    if cols_from_include:
        cols_from_include_encoded = {
            fields_map.get(k, k): v  # type: ignore
            for k, v in cols_from_include.items()
        }
        result_encoded = process_cols_from_include(
            df_encoded, result_encoded, cols_from_include_encoded, pk_name_encoded
        )

    # Decode field names back to original, except where conflicts exist
    # (e.g., if a feature is also named 'id', keep the encoded field name)
    decode_map = {
        encoded: original
        for original, encoded in fields_map.items()  # type: ignore
        if original not in result_encoded.columns
        and (record_metadata or original != pk_name)
    }

    return result_encoded.drop_duplicates(subset=[pk_name_encoded]).rename(
        columns=decode_map
    )


def process_links_features(
    df: pd.DataFrame,
    result: pd.DataFrame,
    feature_qs: QuerySet,
    feature_links: dict[str, list[FeatureLinks]],
    pk_name: str = "id",
) -> pd.DataFrame:
    """Process links_XXX feature columns."""
    import pandas as pd

    for feature in feature_qs:
        if feature.name in result.columns:
            continue
        name_links = feature_links.get(feature.name, [])
        # public SQLite clones store nullable foreign keys as text
        link_feature_ids = {
            link.prefix: pd.to_numeric(df[f"{link.prefix}__feature_id"])
            for link in name_links
        }
        schema_feature_rows: set[int] = set()
        for link in name_links:
            if link.is_schema_feature:
                is_linked = link_feature_ids[link.prefix] == feature.id
                schema_feature_rows |= set(df[pk_name][is_linked])
        linked_values = []
        # a feature can link values from several registries
        for prefix, value_col, artifact_id_col, feature_ids, _ in name_links:
            links = df[
                link_feature_ids[prefix].isin(feature_ids)
                & (
                    (link_feature_ids[prefix] == feature.id)
                    | ~df[pk_name].isin(schema_feature_rows)
                )
            ]
            if links.empty:
                continue
            links = links.sort_values(f"{prefix}__id").drop_duplicates(
                [pk_name, f"{prefix}__value_id"]
            )
            if artifact_id_col is not None:
                keyless = links[
                    links[artifact_id_col].notna()
                    & (links[value_col].fillna("").str.strip() == "")
                ]
                if not keyless.empty:
                    raise ValidationError(
                        f"Cannot export feature {feature.name!r} because the artifact "
                        f"with ID {int(keyless[artifact_id_col].iloc[0])}, linked on "
                        f"row ID {int(keyless[pk_name].iloc[0])}, has no key. "
                        "Set the artifact's `key` and save it, or link it through a "
                        "feature with dtype `Artifact.uid`."
                    )
            linked_values.append(links.set_index(pk_name)[value_col].dropna())
        if not linked_values:
            continue
        feature_values = (
            pd.concat(linked_values)
            .groupby(level=0)
            .agg(list if feature._dtype_str.startswith("list") else set)
        )
        insert_loc = min(3, len(result.columns))
        result.insert(insert_loc, feature.name, result[pk_name].map(feature_values))

    return result


def process_cols_from_include(
    df: pd.DataFrame,
    result: pd.DataFrame,
    extra_columns: dict[str, str],
    pk_name: str = "id",
) -> pd.DataFrame:
    """Process additional columns based on their specified types."""
    for col, col_type in extra_columns.items():
        if col in result.columns:
            continue

        values = df.groupby(pk_name)[col].agg(set if col_type == "many" else "first")
        insert_loc = min(3, len(result.columns))
        result.insert(insert_loc, col, result[pk_name].map(values))

    return result


def _queryset_class_factory(
    registry: Registry, queryset_cls: type[models.QuerySet]
) -> type[models.QuerySet]:
    from lamindb.models import Artifact, ArtifactSet, Record, RecordSet

    # If the model is Artifact, create a new class for BasicQuerySet or QuerySet that inherits from ArtifactSet.
    # This allows to add artifact specific functionality to all classes inheriting from BasicQuerySet.
    # Thus all query sets of artifacts (and only of artifacts) will have functions from ArtifactSet.
    registry = concrete_model(registry)
    if registry is Artifact and not issubclass(queryset_cls, ArtifactSet):
        new_cls = type(
            "Artifact" + queryset_cls.__name__, (queryset_cls, ArtifactSet), {}
        )
    elif registry is Record and not issubclass(queryset_cls, RecordSet):
        new_cls = type(
            "Record" + queryset_cls.__name__,
            (queryset_cls, RecordSet),
            {"to_dataframe": RecordSet.to_dataframe},
        )
    else:
        new_cls = queryset_cls
    return new_cls


class BasicQuerySet(models.QuerySet):
    """Sets of records returned by queries.

    See Also:

        `django QuerySet <https://docs.djangoproject.com/en/stable/ref/models/querysets/>`__

    Examples:

        Any filter statement produces a query set::

            queryset = Registry.filter(name__startswith="keyword")
    """

    def __new__(cls, model=None, query=None, using=None, hints=None):
        # see comments in _queryset_class_factory
        return object.__new__(_queryset_class_factory(model, cls))

    def _to_class(
        self, cls: type[models.QuerySet], copy: bool = True
    ) -> models.QuerySet:
        qs = self.all() if copy else self
        qs.__class__ = cls
        return qs

    def _to_basic(self, copy: bool = True) -> BasicQuerySet:
        cls = _queryset_class_factory(self.model, BasicQuerySet)
        return self._to_class(cls, copy)

    def _to_non_basic(self, copy: bool = True) -> QuerySet:
        cls = _queryset_class_factory(self.model, QuerySet)
        return self._to_class(cls, copy)

    def filter(self, *queries, **expressions) -> BasicQuerySet:
        """Query a set of records."""
        expressions = map_query_kwargs(self, expressions)
        if queries or expressions:
            return super().filter(*queries, **expressions)
        return self

    @doc_args(SQLRecord.to_dataframe.__doc__)
    def to_dataframe(
        self,
        *,
        include: str | list[str] | None = None,
        features: str | list[str] | None = None,
        limit: int | None = SEARCH_QUERY_DEFAULT_LIMIT,
        order_by: str | None = "-id",
        record_metadata: bool = True,
    ) -> pd.DataFrame:
        """{}"""  # noqa: D415
        import pandas as pd

        if (
            get_registry_name(self.model) == "Artifact"
            and "kind" not in str(self.query.where)
            and self.query.low_mark
            == 0  # this should be 0, not None, it represent OFFSET = 0
            and self.query.high_mark
            is None  # this should be None, it represent _no_ LIMIT
        ):
            subset = self.exclude(**{"kind__startswith": "__lamindb"})
        else:
            subset = self
        # check if queryset is already ordered
        is_ordered = bool(subset.query.order_by)
        # Only apply order_by if not already ordered and order_by is specified
        if not is_ordered and order_by is not None:
            subset = subset.order_by(order_by)
        is_truncated = False
        if limit is not None:
            # Determine truncation on base record ids before annotate fanout.
            limited_ids = list(subset.values_list("id", flat=True)[: limit + 1])
            is_truncated = len(limited_ids) > limit
            if is_truncated:
                limited_ids = limited_ids[:limit]
            # `subset` can already be sliced (e.g. from `.search()`), and Django
            # disallows filtering sliced querysets. Rebuild from selected ids.
            if not limited_ids:
                subset = subset.model.objects.using(subset.db).none()
            else:
                preserved_order = Case(
                    *[When(id=pk, then=pos) for pos, pk in enumerate(limited_ids)],
                    output_field=IntegerField(),
                )
                subset = (
                    subset.model.objects.using(subset.db).filter(id__in=limited_ids)
                ).order_by(preserved_order)
        if include is None:
            include_input = []
        elif isinstance(include, str):
            include_input = [include]
        else:
            include_input = include
        if "features" in include_input:
            include_input.remove("features")
            if features is None:
                features = "queryset"
        if features is True:
            warnings.warn(
                '`features=True` is deprecated, pass `include="features"` instead.',
                DeprecationWarning,
                stacklevel=2,
            )
            features = "queryset"
        features_input = [] if features is None else features
        include = map_query_kwargs(subset, include_input)
        field_names = get_basic_field_names(
            subset, include_input, features_input, record_metadata=record_metadata
        )

        annotate_kwargs: dict[str, Any] = {}
        filtered_relations = {}  # type: ignore
        feature_links = {}  # type: ignore
        feature_qs = None
        if features:
            record_type = getattr(self, "_record_export_type", None)
            annotate_kwargs, feature_qs, filtered_relations, feature_links = (
                get_feature_annotate_kwargs(
                    subset.model,
                    features,
                    subset,
                    schema=None if record_type is None else record_type.schema,
                )
            )
        if include_input:
            include_input = include_input.copy()[::-1]  # type: ignore
            include_kwargs = {s: F(s) for s in include_input if s not in field_names}
            annotate_kwargs.update(include_kwargs)
        if annotate_kwargs:
            id_subquery = subset.values("id")
            # for annotate, we want the queryset without filters so that joins don't affect the annotations
            query_set_without_filters = subset.model.objects.using(subset.db).filter(
                id__in=Subquery(id_subquery)
            )
            if subset.query.order_by:
                from ._feature_manager import FeatureValueOrder

                # Apply the same ordering to the new queryset
                query_set_without_filters = query_set_without_filters.order_by(
                    *[
                        item.for_dataframe(subset)
                        if isinstance(item, FeatureValueOrder)
                        else item
                        for item in subset.query.order_by
                    ]
                )
                query_set_without_filters.query.standard_ordering = (
                    subset.query.standard_ordering
                )
            if filtered_relations:
                query_set_without_filters = query_set_without_filters.annotate(
                    **filtered_relations
                )
            queryset = query_set_without_filters.annotate(**annotate_kwargs)
        else:
            queryset = subset

        df = pd.DataFrame(queryset.values(*field_names, *list(annotate_kwargs.keys())))
        if len(df) == 0:
            df = pd.DataFrame({}, columns=field_names)
            return df
        cols_from_include = analyze_lookup_cardinality(self.model, include_input)  # type: ignore
        df_reshaped = reshape_annotate_result(
            self.model,
            df,
            field_names,
            cols_from_include,
            feature_qs,
            feature_links,
            record_metadata,
        )
        pk_name = self.model._meta.pk.name
        if record_metadata:
            encoded_pk_name = encode_lamindb_fields_as_columns(self.model, pk_name)
            if encoded_pk_name in df_reshaped.columns:
                df_reshaped = df_reshaped.set_index(encoded_pk_name)
            else:
                pk_column_name = pk_name if pk_name in df.columns else f"{pk_name}_id"
                if pk_column_name in df_reshaped.columns:
                    df_reshaped = df_reshaped.set_index(pk_column_name)
        else:
            encoded_pk_name = encode_lamindb_fields_as_columns(self.model, pk_name)
            if (
                isinstance(encoded_pk_name, str)
                and encoded_pk_name in df_reshaped.columns
            ):
                df_reshaped = df_reshaped.drop(columns=[encoded_pk_name])

        # cast floats and ints where appropriate
        # this is currently needed because the UI writes into the JSON field through JS
        # and thus a `10` might be a float, not an int
        # note: also type casting within reshape_annotate_result
        if feature_qs is not None:
            for feature in feature_qs:
                if feature.name in df_reshaped.columns:
                    current_dtype = df_reshaped[feature.name].dtype
                    dtype_str = feature._dtype_str
                    if dtype_str == "int" and not pd.api.types.is_integer_dtype(
                        current_dtype
                    ):
                        df_reshaped[feature.name] = df_reshaped[feature.name].astype(
                            "Int64"  # nullable integer dtype
                        )
                    elif dtype_str == "float" and not pd.api.types.is_float_dtype(
                        current_dtype
                    ):
                        df_reshaped[feature.name] = df_reshaped[feature.name].astype(
                            float
                        )
        if is_truncated and limit == SEARCH_QUERY_DEFAULT_LIMIT:
            logger.warning(
                f"truncated query result to limit={limit} {self.model.__name__} objects"
            )
        return df_reshaped

    @deprecated(new_name="to_dataframe")
    def df(
        self,
        include: str | list[str] | None = None,
        features: list[str] | str | None = None,
    ) -> pd.DataFrame:
        return self.to_dataframe(include=include, features=features)

    def describe(self, return_str: bool = False) -> str | None:
        """Describe the query set to learn about available fields."""
        return self.model.describe(return_str=return_str)

    def delete(self, *args, permanent: bool | None = None, **kwargs):
        """Delete all records in the query set.

        Args:
            permanent: Whether to permanently delete the record (skips trash).
                Is only relevant for records that have the `branch` field.
                If `None`, uses soft delete for records that have the `branch` field, hard delete otherwise.

        Note:
            Calling `delete()` twice on the same queryset does NOT permanently delete in bulk operations.
            Use `permanent=True` for actual deletion.

        Examples:

            For a `QuerySet` object `qs`, call::

                qs.delete()
        """
        from lamindb.models import Artifact, Collection, Run, Storage, Transform

        model = concrete_model(self.model)
        if model is Run:
            if permanent is True:
                from .run import _permanent_delete_runs

                _permanent_delete_runs(self)
                return
            if permanent is not True:
                self.update(branch_id=-1)
                return
        if model is Transform:
            if permanent is True:
                from .transform import _permanent_delete_transforms

                _permanent_delete_transforms(self)
                return
            if permanent is not True:
                # promote successors and trash the records atomically, so a failure can't
                # leave both the successor and the (un-trashed) old head as is_latest
                with transaction.atomic():
                    _adjust_is_latest_when_deleting_is_versioned(self)
                    self.update(branch_id=-1, is_latest=False)
                return
        # Artifact, Collection: non-trivial delete behavior, handle in a loop
        if model in {Artifact, Collection}:
            for record in self:
                record.delete(*args, permanent=permanent, **kwargs)
        elif model is Storage:  # storage does not have soft delete
            if permanent is False:
                raise ValueError(
                    "Soft delete is not possible for Storage, "
                    "use 'permanent=True' or 'permanent=None' for permanent deletion."
                )
            for record in self:
                record.delete()
        else:
            if not permanent and hasattr(self.model, "branch_id"):
                logger.warning("moved records to trash (branch_id = -1)")
                self.update(branch_id=-1)
            else:
                if permanent is False:
                    raise ValueError(
                        f"Soft delete is not possible for {self.model.__name__}, "
                        "use 'permanent=True' for permanent deletion."
                    )
                super().delete(*args, **kwargs)

    def to_list(self, field: str | None = None) -> list[SQLRecord] | list[str]:
        """Populate an (unordered) list with the results.

        Note that the order in this list is only meaningful if you ordered the underlying query set with `.order_by()`.

        Examples::

            queryset.to_list()  # list of records
            queryset.to_list("name")  # list of values
        """
        if field is None:
            return list(self)
        else:
            # list casting is necessary because values_list does not return a list
            return list(self.values_list(field, flat=True))

    def first(self) -> SQLRecord | None:
        """If non-empty, the first result in the query set, otherwise ``None``.

        If the query set is unordered, results are ordered by primary key.

        Examples::

            queryset.first()
        """
        return super().first()

    def one(self) -> SQLRecord:
        """Exactly one result. Raises error if there are more or none."""
        return one_helper(self)

    def one_or_none(self) -> SQLRecord | None:
        """At most one result. Returns it if there is one, otherwise returns ``None``.

        Examples::

            ULabel.filter(name="benchmark").one_or_none()
            ULabel.filter(name="non existing label").one_or_none()
        """
        return one_helper(self, raise_doesnotexist=False)

    @doc_args(_search.__doc__)
    def search(self, string: str, **kwargs):
        """{}"""  # noqa: D415
        return _search(cls=self, string=string, **kwargs)

    @doc_args(_lookup.__doc__)
    def lookup(self, field: StrField | None = None, **kwargs) -> NamedTuple:
        """{}"""  # noqa: D415
        return _lookup(cls=self, field=field, **kwargs)

    # -------------------------------------------------------------------------------------
    # CanCurate
    # -------------------------------------------------------------------------------------

    @doc_args(CanCurate.validate.__doc__)
    def validate(self, values: ListLike, field: str | StrField | None = None, **kwargs):
        """{}"""  # noqa: D415
        return _validate(cls=self, values=values, field=field, **kwargs)

    @doc_args(CanCurate.inspect.__doc__)
    def inspect(self, values: ListLike, field: str | StrField | None = None, **kwargs):
        """{}"""  # noqa: D415
        return _inspect(cls=self, values=values, field=field, **kwargs)

    @doc_args(CanCurate.standardize.__doc__)
    def standardize(
        self, values: ListLike, field: str | StrField | None = None, **kwargs
    ):
        """{}"""  # noqa: D415
        return _standardize(cls=self, values=values, field=field, **kwargs)


# this differs from BasicQuerySet only in .filter and .get
# QueryManager returns BasicQuerySet because it is problematic to redefine .filter and .get
# for a query set used by the default manager
class QuerySet(BasicQuerySet):
    """Sets of records returned by queries.

    Implements additional filtering capabilities.

    See Also:

        `django QuerySet <https://docs.djangoproject.com/en/4.2/ref/models/querysets/>`__

    Examples:

        >>> ULabel(name="my label").save()
        >>> queryset = ULabel.filter(name="my label")
        >>> queryset # an instance of QuerySet
    """

    def _handle_unknown_field(self, error: FieldError) -> None:
        """Suggest available fields if an unknown field was passed."""
        if "Cannot resolve keyword" in str(error):
            field = str(error).split("'")[1]
            avail_fields = self.model.__get_available_fields__()
            fields = ", ".join(sorted(avail_fields))
            raise FieldError(
                f"Unknown field '{field}'. Available fields: {fields}"
            ) from None
        raise error  # pragma: no cover

    def get(self, idlike: int | str | None = None, **expressions) -> SQLRecord:
        """Query a single record. Raises error if there are more or none."""
        is_run_input = expressions.pop("is_run_input", False)

        # artifacts_from_path and get accept only BasicQuerySet
        qs = self._to_class(BasicQuerySet, copy=True)

        if path := expressions.pop("path", None):
            from .artifact_set import ArtifactSet, artifacts_from_path

            if not isinstance(self, ArtifactSet):
                raise ValueError("Querying by path is only possible for artifacts.")
            qs = artifacts_from_path(qs, path)

        try:
            record = get(qs, idlike, **expressions)
        except ValueError as e:
            # Pass through original error for explicit id lookups
            if "Field 'id' expected a number" in str(e):
                if "id" in expressions:
                    raise
                field = next(iter(expressions))
                raise FieldError(
                    f"Invalid lookup '{expressions[field]}' for {field}. Did you mean {field}__name?"
                ) from None
            raise  # pragma: no cover
        except FieldError as e:
            self._handle_unknown_field(e)
            raise  # pragma: no cover

        if is_run_input is not False:  # might be None or True or Run
            from ._lineage import track_run_inputs
            from .artifact import Artifact
            from .collection import Collection

            if isinstance(record, (Artifact, Collection)):
                track_run_inputs(record, is_run_input)

        return record

    def filter(self, *queries, **expressions) -> QuerySet:
        """Query a set of records."""
        from lamindb.models import Artifact, Record, Run

        from .feature import FeaturePredicate

        feature_predicates = [q for q in queries if isinstance(q, FeaturePredicate)]
        queries = tuple(q for q in queries if not isinstance(q, FeaturePredicate))
        registry = concrete_model(self.model)
        is_status_filter_on_run = registry is Run and any(
            key.split("__")[0] == "status" for key in expressions
        )
        can_filter_with_features = registry in {
            Artifact,
            Run,
            Record,
        }
        if (
            not expressions.pop("_skip_filter_with_features", False)
            and can_filter_with_features
            and not is_status_filter_on_run
        ):
            from ._feature_manager import filter_with_features

            qs = filter_with_features(self, *queries, **expressions)
        else:
            # Suggest to use __name for related fields such as id when not passed
            for field, value in expressions.items():
                if (
                    isinstance(value, str)
                    and value.strip("-").isalpha()
                    and "__" not in field
                    and hasattr(registry, field)
                ):
                    field_attr = getattr(registry, field)
                    if hasattr(field_attr, "field") and field_attr.field.related_model:
                        raise FieldError(
                            f"Invalid lookup '{value}' for {field}. Did you mean {field}__name?"
                        )
            expressions = process_expressions(self, queries, expressions)
            # need to run a query if queries or expressions are not empty
            if queries or expressions:
                try:
                    qs = super().filter(*queries, **expressions)
                except FieldError as e:
                    self._handle_unknown_field(e)
            else:
                qs = self
        if feature_predicates:
            if not can_filter_with_features:
                raise FieldError(
                    f"Feature predicates are only supported for Artifact, Run, and Record, not {registry.__name__}."
                )
            from ._feature_manager import filter_with_feature_predicates

            # Run predicate translation on a BasicQuerySet clone.
            # - `copy=True` avoids mutating `qs.__class__` in place while we temporarily
            #   switch query set type for this translation phase.
            # - We intentionally do not use `_skip_filter_with_features` here: that flag
            #   guards the QuerySet.filter() feature dispatcher path, while this code
            #   bypasses that dispatcher and executes predicate translation directly.
            qs = filter_with_feature_predicates(
                qs._to_class(BasicQuerySet, copy=True), feature_predicates
            )._to_class(type(qs), copy=False)
        return qs

    def order_by(self, *field_names) -> QuerySet:
        """Order by registry fields or by feature values.

        A :class:`~lamindb.Feature` orders by that feature's annotated value.
        `-feature` orders descending. Records without that annotation are
        excluded. Multiple annotations produce multiple rows; an existing
        feature filter restricts the values used for ordering. Stored JSON null
        remains a value. Field names can be mixed in the same call.

        Values use the database's native JSON ordering, without conversion to
        the feature dtype. On PostgreSQL, dates and datetimes compare as strings.
        Features configured with `values_through` cannot be used for ordering.

        Example::

            temperature = ln.Feature.get(name="temperature")
            ln.Artifact.filter().order_by(-temperature, "key")
        """
        from .feature import Feature, FeatureOrder

        if not any(isinstance(item, (Feature, FeatureOrder)) for item in field_names):
            return super().order_by(*field_names)

        from ._feature_manager import feature_order_expressions

        expressions: list[Any] = []
        for item in field_names:
            if isinstance(item, Feature):
                expressions.append(FeatureOrder(item))
            else:
                expressions.append(item)
        if self.query.is_sliced:
            raise TypeError("Cannot reorder a query once a slice has been taken.")
        queryset, expressions = feature_order_expressions(self, expressions)
        return super(QuerySet, cast("QuerySet", queryset)).order_by(*expressions)
