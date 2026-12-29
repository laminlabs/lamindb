from __future__ import annotations

from typing import TYPE_CHECKING

from django.db import connections
from lamindb_setup import logger
from rich.table import Column, Table
from rich.text import Text
from rich.tree import Tree

from lamindb.base.utils import get_registry_name
from lamindb.models import CanCurate, Feature
from lamindb.models._from_values import _format_values
from lamindb.models._transfer import (
    REGISTRY_UNIQUE_FIELD,
    transfer_fk_to_default_db_bulk,
    transfer_to_default_db,
)
from lamindb.models.save import save
from lamindb.models.sqlrecord import get_name_field

from ._describe import (
    NAME_WIDTH,
    TYPE_WIDTH,
    VALUES_WIDTH,
    format_rich_tree,
)
from ._django import (
    cross_instance_label_error,
    get_artifact_or_run_with_related,
    get_related_model,
)
from ._relations import dict_related_model_to_related_name

if TYPE_CHECKING:
    from lamindb.models import Artifact, Collection, SQLRecord
    from lamindb.models.query_set import QuerySet

EXCLUDE_LABELS = {"schemas", "ablocks"}


def _get_labels(
    obj, links: bool = False, instance: str | None = None
) -> dict[str, QuerySet]:
    """Get all labels associated with an object as a dictionary.

    This is a generic approach that uses django orm.
    """
    if obj.id is None:
        return {}

    labels = {}
    related_models = dict_related_model_to_related_name(
        obj.__class__, links=links, instance=instance
    )
    if get_registry_name(obj) == "Artifact" and links:
        related_models["ArtifactArtifact"] = "links_artifact"
    for _, related_name in related_models.items():
        if (
            related_name not in EXCLUDE_LABELS
            and not related_name.startswith("_")
            and not related_name == "json_values"
        ):
            labels[related_name] = getattr(obj, related_name).all()
    return labels


def _get_labels_postgres(
    self: Artifact | Collection, m2m_data: dict | None = None
) -> dict[str, dict[int, str]]:
    """Get all labels associated with an artifact or collection as a dictionary.

    This is a postgres-specific approach that uses django Subquery.
    """
    if m2m_data is None:
        artifact_meta = get_artifact_or_run_with_related(self, include_m2m=True)
        m2m_data = artifact_meta.get("related_data", {}).get("m2m", {})
    return m2m_data


def describe_labels(
    self: Artifact | Collection,
    related_data: dict | None = None,
) -> Tree | None:
    """Describe labels."""
    labels_data = related_data.get("m2m") if related_data is not None else None
    if labels_data is None:
        if (
            not self._state.adding
            and connections[self._state.db].vendor == "postgresql"
        ):
            labels_data = _get_labels_postgres(self, labels_data)
        if not labels_data:
            labels_data = _get_labels(self, instance=self._state.db)
    if not labels_data:
        return None
    labels_table = Table(
        Column("", style="", no_wrap=True, width=NAME_WIDTH),
        Column("", style="dim", no_wrap=True, width=TYPE_WIDTH),
        Column("", width=VALUES_WIDTH, no_wrap=True),
        show_header=False,
        box=None,
        pad_edge=False,
    )
    for related_name, labels in labels_data.items():
        if not labels or related_name == "schemas":
            continue
        if isinstance(labels, dict):
            displays = [
                d[key]
                for d in labels.values()
                for key in d.keys()
                if key.endswith("_display")
            ]
            print_values = _format_values(displays, n=10, quotes=False)
        else:  # labels are a QuerySet
            field = get_name_field(labels)
            print_values = _format_values(
                labels.values_list(field, flat=True), n=10, quotes=False
            )
        if print_values:
            related_model = get_related_model(self, related_name)
            type_str = related_model.__get_name_with_module__()
            labels_table.add_row(
                f".{related_name}", Text(type_str, style="dim"), Text(print_values)
            )
    tree = None
    if labels_table.rows:  # we might not have rows even if labels_data was non-empty
        tree = Tree(Text("Entities", style="bold green_yellow"), guide_style="dim")
        tree.add(labels_table)
    return tree


def _save_validated_records(
    labels: QuerySet | list | dict,
) -> list[str]:
    """Save validated records from public based on ontology_id_fields."""
    if not labels:
        return []
    registry = labels[0].__class__
    field = (
        REGISTRY_UNIQUE_FIELD.get(get_registry_name(registry).lower(), "uid")
        if not hasattr(registry, "_ontology_id_field")
        else registry._ontology_id_field
    )
    # if the field value is None, use uid field
    label_uids = [getattr(label, field) for label in labels if label is not None]
    # save labels from ontology_ids
    if hasattr(registry, "_ontology_id_field") and label_uids:
        try:
            records = registry.from_values(label_uids, field=field, mute=True)
            save([r for r in records if r._state.adding])
        except Exception:  # noqa: S110
            pass
        field = "uid"
        label_uids = [label.uid for label in labels if label is not None]

    if issubclass(registry, CanCurate):
        validated = registry.validate(label_uids, field=field, mute=True)
        new_labels = [
            label for label, is_valid in zip(labels, validated) if not is_valid
        ]
        return new_labels
    return list(labels)


def save_validated_records(
    records: QuerySet | list | dict,
) -> list[str] | dict[str, list[str]]:
    """Save validated records from public based on ontology_id_fields."""
    if isinstance(records, dict):
        return {
            registry: _save_validated_records(registry_records)
            for registry, registry_records in records.items()
        }
    return _save_validated_records(records)


def _read_links(
    labels, label_ids: set[int] | None = None
) -> list[tuple[int, int | None]]:
    """Read label and feature ids in stored order, links with a feature first."""
    links = (
        labels.through.objects.using(labels.instance._state.db)
        .filter(**{labels.source_field_name: labels.instance})
        .order_by("pk")
    )
    label_key = f"{labels.target_field_name}_id"
    if label_ids is not None:
        links = links.filter(**{f"{label_key}__in": label_ids})
    if not hasattr(labels.through, "feature_id"):
        return [(id, None) for id in links.values_list(label_key, flat=True)]
    # public SQLite clones store nullable foreign keys as text
    to_id = Feature._meta.pk.to_python
    return sorted(
        (
            (label_id, to_id(feature_id))
            for label_id, feature_id in links.values_list(label_key, "feature_id")
        ),
        key=lambda link: link[1] is None,
    )


class LabelManager:
    """Label manager.

    Link and summarize simple labels :class:`~lamindb.ULabel` and arbitrary
    other label-like entities (like :class:`~lamindb.Record` or :class:`~bionty.CellLine`)
    for an artifact.

    Is mostly a utility class.
    """

    def __init__(self, sqlrecord: Artifact | Collection) -> None:
        # host is the sqlrecord that the label manager is attached to
        # we might rename _host to _sqlrecord in the future
        self._host = sqlrecord

    def __repr__(self) -> str:
        return self.describe(return_str=True)

    def describe(self, return_str=True) -> str:
        """Describe the labels."""
        tree = describe_labels(self._host)
        return format_rich_tree(tree, return_str=return_str)

    def add(
        self,
        records: SQLRecord | list[SQLRecord] | QuerySet,
        feature: Feature | None = None,
    ) -> None:
        """Add one or several labels and associate them with a feature.

        Args:
            records: Label records to add.
            feature: Feature under which to group the labels.
        """
        from .artifact import add_labels

        return add_labels(self._host, records=records, feature=feature)

    def get(
        self,
        feature: Feature,
        mute: bool = False,
        flat_names: bool = False,
    ) -> QuerySet | dict[str, QuerySet] | list:
        """Get labels given a feature.

        Args:
            feature: Feature under which labels are grouped.
            mute: Show no logging.
            flat_names: Flatten list to names rather than returning records.
        """
        from .artifact import get_labels

        return get_labels(self._host, feature=feature, mute=mute, flat_names=flat_names)

    def add_from(self, data: Artifact | Collection, transfer_logs: dict = None) -> None:
        """Add labels from an artifact or collection to another artifact or collection.

        Examples:

            ::

                from lamindb.models import LabelManager

                artifact1 = ln.Artifact(pd.DataFrame(index=[0, 1])).save()
                artifact2 = ln.Artifact(pd.DataFrame(index=[2, 3])).save()
                records = ln.ULabel.from_values(["Label1", "Label2"], field="name").save()
                labels = ln.ULabel.filter(name__icontains = "label")
                artifact1.ulabels.set(labels)
                LabelManager(artifact2).add_from(artifact1)
        """
        if self._host._state.db not in (None, "default"):
            raise cross_instance_label_error(self._host._state.db)
        if transfer_logs is None:
            transfer_logs = {"mapped": [], "transferred": [], "run": None}
        using = data._state.db if data._state.db not in (None, "default") else None

        host_relations = dict_related_model_to_related_name(self._host.__class__)
        linked = {}
        for related_name in _get_labels(data, instance=data._state.db):
            source = getattr(data, related_name)
            if (
                host_relations.get(source.model.__get_name_with_module__())
                != related_name
                or related_name == "recreating_runs"
                # the rows of a reverse foreign key belong to the source
                or not hasattr(source, "through")
            ):
                continue
            source_links = _read_links(source)
            # not read through `source`, which may hold a filtered prefetch
            labels = source.model.objects.using(data._state.db).filter(
                id__in={label_id for label_id, _ in source_links}
            )
            linked[related_name] = ({label.id: label for label in labels}, source_links)
        features = {
            feature.id: feature
            for feature in Feature.objects.using(data._state.db).filter(
                id__in={
                    feature_id
                    for labels_by_id, source_links in linked.values()
                    for label_id, feature_id in source_links
                    if label_id in labels_by_id and feature_id is not None
                }
            )
        }

        links_by_relation = {}
        label_ids = {}
        for related_name, (labels_by_id, source_links) in linked.items():
            readable_links = [
                (label_id, feature_id)
                for label_id, feature_id in source_links
                if label_id in labels_by_id
                and (feature_id is None or feature_id in features)
            ]
            if len(readable_links) < len(source_links):
                registry_name = getattr(data, related_name).model.__name__
                logger.warning(
                    f"did not copy {len(source_links) - len(readable_links)} of"
                    f" {len(source_links)} links to {registry_name} labels of"
                    f" {data.__class__.__name__} {data.uid!r} because this account"
                    " cannot read the label or its feature"
                )
            if not readable_links:
                continue
            links_by_relation[related_name] = readable_links
            labels = [
                labels_by_id[label_id]
                for label_id in dict.fromkeys(
                    label_id for label_id, _ in readable_links
                )
            ]
            new_labels = save_validated_records(labels)
            if len(new_labels) > 0:
                transfer_fk_to_default_db_bulk(
                    new_labels, None, transfer_logs=transfer_logs
                )
            for label in labels:
                source_id = label.id
                label_returned = transfer_to_default_db(
                    label,
                    using,
                    transfer_logs=transfer_logs,
                    transfer_fk=False,
                    save=True,
                )
                # TODO: refactor return value of transfer to default db
                if label_returned is not None:
                    label = label_returned
                label_ids[related_name, source_id] = label.id
        # a feature's dtype can create a record type that the labels above need complete
        new_features = save_validated_records(list(features.values()))
        if len(new_features) > 0:
            transfer_fk_to_default_db_bulk(
                new_features, using, transfer_logs=transfer_logs
            )
            for feature in new_features:
                transfer_to_default_db(
                    feature,  # type: ignore
                    using,
                    transfer_logs=transfer_logs,
                    transfer_fk=False,
                )
            save(new_features)  # type: ignore
        feature_ids: dict[int | None, int | None] = {None: None}
        for id, source_feature in features.items():
            feature_ids[id] = Feature.get(source_feature.uid).id

        for related_name, source_links in links_by_relation.items():
            manager = getattr(self._host, related_name)
            has_feature = hasattr(manager.through, "feature_id")
            source_field = manager.source_field_name
            label_field = manager.target_field_name
            meta = manager.through._meta
            unique_fields = [
                *meta.unique_together,
                *(constraint.fields for constraint in meta.total_unique_constraints),
            ]
            # a collection stores one link per ulabel, whatever its feature
            one_per_label = {source_field, label_field} in map(set, unique_fields)
            copied_ids = {label_ids[related_name, id] for id, _ in source_links}
            stored = {
                label_id if one_per_label else (label_id, feature_id)
                for label_id, feature_id in _read_links(manager, copied_ids)
            }
            links = []
            for source_label_id, source_feature_id in source_links:
                label_id = label_ids[related_name, source_label_id]
                values = {source_field: self._host, f"{label_field}_id": label_id}
                if has_feature:
                    values["feature_id"] = feature_ids[source_feature_id]
                key = (
                    label_id if one_per_label else (label_id, values.get("feature_id"))
                )
                if key not in stored:
                    stored.add(key)
                    links.append(manager.through(**values))
            save(links)
            # drop the cached labels of a prefetched host, as `.add()` does
            manager._remove_prefetched_objects()
