from __future__ import annotations

from typing import TYPE_CHECKING

from django.db import connections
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
from ._django import get_artifact_or_run_with_related, get_related_model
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
        if transfer_logs is None:
            transfer_logs = {"mapped": [], "transferred": [], "run": None}
        using = data._state.db if data._state.db not in (None, "default") else None

        host_relations = dict_related_model_to_related_name(
            self._host.__class__
        ).values()
        for related_name, labels in _get_labels(data, instance=data._state.db).items():
            labels = labels.distinct()
            if related_name not in host_relations or not labels.exists():
                continue
            # look for features
            data_name_lower = get_registry_name(data).lower()
            links_accessor = (
                "links_value"
                if related_name == "artifacts"
                else f"links_{data_name_lower}"
            )
            source_links: list[tuple[int, str | None, SQLRecord]] = []
            features = set()
            new_labels = save_validated_records(labels)
            if len(new_labels) > 0:
                transfer_fk_to_default_db_bulk(
                    new_labels, None, transfer_logs=transfer_logs
                )
            for label in labels:
                keys: list = []
                # if the link table doesn't follow this convention, we'll ignore it
                if not hasattr(label, links_accessor):
                    keys.append((0, None))
                else:
                    links = getattr(label, links_accessor).filter(
                        **{f"{data_name_lower}_id": data.id}
                    )
                    for link in links:
                        if hasattr(link, "feature_id") and link.feature is not None:
                            features.add(link.feature)
                            key = link.feature.uid
                        else:
                            key = None
                        keys.append((link.id, key))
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
                source_links += [(link_id, key, label) for link_id, key in keys]
            # treat features
            new_features = save_validated_records(list(features))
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
            manager = getattr(self._host, related_name)
            if not hasattr(manager.through, "feature_id"):
                manager.add(*[label for _, _, label in source_links])
                continue
            target_id_field = f"{manager.target_field_name}_id"
            existing = set(
                manager.through.objects.filter(
                    **{manager.source_field_name: self._host}
                ).values_list(target_id_field, "feature_id")
            )
            feature_ids = {
                uid: Feature.get(uid).id if uid is not None else None
                for uid in {uid for _, uid, _ in source_links}
            }
            links = []
            # a collection stores one link per ulabel, so links with a feature go first
            for _, uid, label in sorted(
                source_links, key=lambda link: (link[1] is None, link[0])
            ):
                if (label.id, feature_ids[uid]) in existing:
                    continue
                existing.add((label.id, feature_ids[uid]))
                links.append(
                    manager.through(
                        **{
                            manager.source_field_name: self._host,
                            manager.target_field_name: label,
                            "feature_id": feature_ids[uid],
                        }
                    )
                )
            save(links, ignore_conflicts=True)
            # drop the cached labels of a prefetched host, as `.add()` does
            manager._remove_prefetched_objects()
