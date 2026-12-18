from __future__ import annotations

import warnings
from pathlib import PurePosixPath
from typing import TYPE_CHECKING, Any, Literal, Type, overload

import pgtrigger
from django.conf import settings as django_settings
from django.db import models, transaction
from django.db.models import CASCADE, PROTECT, ManyToManyField, Q
from lamindb_setup import logger
from lamindb_setup.core import deprecated
from lamindb_setup.core.hashing import HASH_LENGTH, hash_string

from lamindb.base.fields import (
    BooleanField,
    CharField,
    ForeignKey,
    IntegerField,
    TextField,
)
from lamindb.base.types import CanonicalSuffix, FieldAttr, ListLike, Unset
from lamindb.base.uids import base62_16
from lamindb.base.utils import class_and_instance_method
from lamindb.errors import FieldValidationError, InvalidArgument
from lamindb.models.feature import parse_cat_dtype

from ..errors import ValidationError
from ._describe import describe_schema, format_rich_tree
from ._relations import (
    dict_related_model_to_related_name,
    get_related_name,
)
from .can_curate import CanCurate
from .feature import Feature, serialize_dtype, serialize_pandas_dtype
from .has_parents import _query_relatives
from .query_set import QuerySet, SQLRecordList
from .run import TracksRun, TracksUpdates
from .sqlrecord import (
    UNSET,
    BaseSQLRecord,
    Branch,
    HasType,
    IsLink,
    Registry,
    Space,
    SQLRecord,
    _get_record_kwargs,
    init_self_from_db,
    pop_space_branch_kwargs,
    update_attributes,
)

if TYPE_CHECKING:
    import pandas as pd
    from django.db.models.query_utils import DeferredAttribute

    from .artifact import Artifact
    from .block import SchemaBlock
    from .project import Project
    from .query_manager import RelatedManager
    from .record import Record


NUMBER_TYPE = "num"
DICT_KEYS_TYPE = type({}.keys())  # type: ignore
EXTERNAL_SLOT = "__external__"


def validate_features(features: list[SQLRecord]) -> SQLRecord:
    """Validate and return feature type."""
    try:
        if len(features) == 0:
            raise ValueError("Provide list of features with at least one element")
    except TypeError:
        raise ValueError(
            "Please pass a ListLike of features, not a single feature"
        ) from None
    if not hasattr(features, "__getitem__"):
        raise TypeError("features has to be list-like")
    if not isinstance(features[0], SQLRecord):
        raise TypeError(
            "features has to store feature records! use .from_values() otherwise"
        )
    feature_types = {feature.__class__ for feature in features}
    if len(feature_types) > 1:
        raise TypeError("schema can only contain a single type")
    for feature in features:
        if feature._state.adding:
            raise ValueError("Can only create schema from validated features")
    return next(iter(feature_types))  # return value in set of cardinality 1


def _resolve_pks_on_instance(
    registry: type[SQLRecord], uids: list[str], using: str | None
) -> list[int]:
    uid_to_pk = dict(
        registry.objects.using(using).filter(uid__in=uids).values_list("uid", "id")
    )
    return [uid_to_pk[uid] for uid in uids]


def _get_usable_feature_uid_list(aux: dict | None, key: str) -> list[str] | None:
    """UIDs in `_aux["af"][key]`, or None when the key is absent or unusable.

    `key` is `"2"` for member display order or `"4"` for hidden features.
    A usable value is a non-empty list of non-empty strings. Duplicates are dropped.
    `"4"` is display-only: `Schema.describe` omits those features unless
    `include="hidden"`, and still shows the index. Membership, validation,
    and the hash ignore it.
    """
    if not isinstance(aux, dict):
        return None
    af = aux.get("af")
    if not isinstance(af, dict) or key not in af:
        return None
    raw = af[key]
    if not isinstance(raw, list) or len(raw) == 0:
        return None
    if any(not isinstance(uid, str) or uid.strip() == "" for uid in raw):
        return None
    seen: set[str] = set()
    ordered: list[str] = []
    for uid in raw:
        if uid not in seen:
            seen.add(uid)
            ordered.append(uid)
    return ordered


def _merge_uid_order(current: list[str], preferred: list[str] | None) -> list[str]:
    """Preferred UIDs that occur in `current`, then the rest of `current`."""
    if not preferred:
        return current
    current_set = set(current)
    seen: set[str] = set()
    ordered: list[str] = []
    for uid in preferred:
        if uid in current_set and uid not in seen:
            ordered.append(uid)
            seen.add(uid)
    for uid in current:
        if uid not in seen:
            ordered.append(uid)
            seen.add(uid)
    return ordered


def _clear_feature_order(schema: Schema) -> None:
    """Drop `_aux["af"]["2"]`, keeping every other auxiliary key."""
    aux = schema._aux
    if not isinstance(aux, dict):
        return
    af = aux.get("af")
    if not isinstance(af, dict) or "2" not in af:
        return
    af = {key: value for key, value in af.items() if key != "2"}
    aux = {key: value for key, value in aux.items() if key != "af"}
    if af:
        aux["af"] = af
    schema._aux = aux or None


def _members_in_link_id_order(schema: Schema) -> list:
    """Members in link-id order. `_aux["af"]["2"]` is display order and is not hashed."""
    aux = schema._aux
    af = aux.get("af") if isinstance(aux, dict) else None
    saved_order = af.pop("2") if isinstance(af, dict) and "2" in af else None
    try:
        if not schema.members.exists():
            return []
        return schema.members.to_list()
    finally:
        if saved_order is not None:
            af["2"] = saved_order


def get_features_config(
    features: list[SQLRecord] | tuple[SQLRecord, dict],
) -> tuple[list[SQLRecord], list[tuple[SQLRecord, dict]]]:
    """Get features and their config from the return of feature.with_config()."""
    features_list = []
    configs = []
    try:
        for feature in features:
            if isinstance(feature, tuple):
                features_list.append(feature[0])
                configs.append(feature)  # store the tuple in configs
            else:
                features_list.append(feature)
        return features_list, configs  # type: ignore
    except TypeError:
        return features, configs  # type: ignore


def _normalize_sorted_by(
    sorted_by: list[str | tuple[str, bool]] | None,
) -> list[tuple[str, bool]]:
    if sorted_by is None:
        return []
    if not isinstance(sorted_by, (list, tuple)):
        raise InvalidArgument("sorted_by must be a sequence of column names")
    if not sorted_by:
        return []
    normalized = []
    for item in sorted_by:
        if isinstance(item, str):
            normalized.append((item, True))
        elif (
            isinstance(item, tuple)
            and len(item) == 2
            and isinstance(item[0], str)
            and isinstance(item[1], bool)
        ):
            normalized.append(item)
        else:
            raise InvalidArgument(
                "sorted_by items must be column names or (column_name, ascending) pairs"
            )
    names = [name for name, _ in normalized]
    if not names or any(not name for name in names) or len(set(names)) != len(names):
        raise InvalidArgument("sorted_by must contain distinct non-empty column names")
    return normalized


def _normalize_unique(unique: list[str] | None) -> list[str]:
    if unique is None:
        return []
    if not isinstance(unique, (list, tuple)):
        raise InvalidArgument("unique must be a sequence of column names")
    if not unique:
        return []
    if any(not isinstance(name, str) or not name for name in unique) or len(
        set(unique)
    ) != len(unique):
        raise InvalidArgument("unique must contain distinct non-empty column names")
    return list(unique)


def transfer_schema_members(
    schema: Schema,
    source_db: str,
    source_pk: int | None,
    using: str | None,
    *,
    transfer_logs: dict,
) -> None:
    from copy import copy

    from ._transfer import transfer_to_default_db
    from .feature import transfer_feature_dtypes

    if source_pk is None:
        return None

    source_schema = copy(schema)
    source_schema._state.db = source_db
    source_schema.pk = source_pk
    # Only Feature schemas require member-level transfer here.
    # Non-Feature schemas (e.g. large Gene schemas) can have huge memberships
    # and are handled via regular mapping/lookup paths.
    if source_schema.itype is None or not source_schema.itype.startswith("Feature"):
        return None

    index_feature_uid = source_schema._index_feature_uid
    if index_feature_uid is not None:
        source_index_feature = (
            Feature.objects.using(source_db).filter(uid=index_feature_uid).one_or_none()
        )
        if source_index_feature is not None:
            index_feature = copy(source_index_feature)
            transfer_feature_dtypes(index_feature, using, transfer_logs=transfer_logs)
            transferred_index_feature = transfer_to_default_db(
                index_feature, using, transfer_logs=transfer_logs, save=True
            )
            transferred_index_uid = (
                transferred_index_feature.uid
                if transferred_index_feature is not None
                else index_feature.uid
            )
            assert transferred_index_uid == index_feature_uid, (
                "transfer_schema_members() expected UID invariance for schema "
                f"index feature uid='{index_feature_uid}', but got "
                f"uid='{transferred_index_uid}'."
            )

    members = list(source_schema.members.all())
    if len(members) == 0:
        return None
    from ._transfer import resolve_records

    resolve_records(members, transfer_logs)

    transferred_members = []
    for source_member in members:
        member = copy(source_member)
        if isinstance(member, Feature):
            transfer_feature_dtypes(member, using, transfer_logs=transfer_logs)
        transferred_member = transfer_to_default_db(
            member, using, transfer_logs=transfer_logs, save=True
        )
        if transferred_member is not None:
            transferred_members.append(transferred_member)
        else:
            transferred_members.append(member)

    related_name = source_schema._get_related_name()
    if related_name is None:
        related_name = "features"
    through_model = getattr(schema, related_name).through
    related_fk_name = next(
        field.name
        for field in through_model._meta.fields
        if isinstance(field, models.ForeignKey) and field.name != "schema"
    )
    existing_member_ids = list(
        through_model.objects.using("default")
        .filter(schema_id=schema.id)
        .order_by("id")
        .values_list(f"{related_fk_name}_id", flat=True)
    )
    new_member_ids = [member.id for member in transferred_members]
    if existing_member_ids == new_member_ids:
        return None

    through_model.objects.using("default").filter(schema_id=schema.id).delete()
    links = [
        through_model(**{"schema_id": schema.id, f"{related_fk_name}_id": member.id})
        for member in transferred_members
    ]
    through_model.objects.using("default").bulk_create(links)


def transfer_schema_with_members(
    schema: Schema, using: str | None, *, transfer_logs: dict
) -> Schema:
    from copy import copy

    from ._transfer import transfer_to_default_db

    source_db = schema._state.db
    source_pk = schema.pk
    schema_copy = copy(schema)
    with transaction.atomic():
        record_on_default = transfer_to_default_db(
            schema_copy, using, transfer_logs=transfer_logs, save=True
        )
        schema_default = (
            record_on_default if record_on_default is not None else schema_copy
        )
        transfer_schema_members(
            schema_default,
            source_db,
            source_pk,
            using,
            transfer_logs=transfer_logs,
        )
    return schema_default


class FormatConstraints:
    """Manage format-specific constraints on a schema.

    Currently supports `zarr`. Constraints are not part of the schema hash.
    """

    def __init__(self, schema) -> None:
        self.schema = schema

    @property
    def zarr(self) -> dict[str, Any] | None:
        """Zarr storage constraints.

        Each key is optional and enables one check. Keys reuse the vocabulary of
        the specification they check: `zarr_format` and `chunk_shape` from
        zarr v3 metadata, `multiscales` from OME-NGFF, `layers` from the
        AnnData `encoding-type`.

        Example::

            schema.formats.zarr = {
                "zarr_format": 3,
                "chunk_shape": {"y": [256, 512], "x": [256, 512]},
                "multiscales": {"scale": 2, "axes": ["y", "x"]},
                "layers": {"csc": "csc_matrix"},
            }
            schema.save()
        """
        aux = self.schema._aux
        if not aux:
            return None
        return aux.get("zarr")

    @zarr.setter
    def zarr(self, value: dict[str, Any] | None) -> None:
        if value is not None and not isinstance(value, dict):
            raise TypeError("zarr constraints must be a dict or None")
        aux = dict(self.schema._aux) if self.schema._aux else {}
        if value is None:
            aux.pop("zarr", None)
        else:
            aux["zarr"] = dict(value)
        self.schema._aux = aux or None


class SchemaOptionals:
    """Manage and access optional features in a schema."""

    def __init__(self, schema) -> None:
        self.schema = schema

    def get_uids(self) -> list[str]:
        """Get the uids of the optional features.

        Does **not** need an additional query to the database, while `get()` does.
        """
        if (
            self.schema._aux is not None
            and "af" in self.schema._aux
            and "1" in self.schema._aux["af"]
        ):
            return self.schema._aux["af"]["1"]
        else:
            return []

    def get(self) -> QuerySet:
        """Get the optional features."""
        uids = self.get_uids()
        if uids:
            return Feature.objects.filter(uid__in=uids).order_by("links_schema__id")
        else:
            return Feature.objects.none()  # empty QuerySet

    def set(self, features: list[Feature]) -> None:
        """Set the optional features (overwrites whichever schemas are currently optional)."""
        if not isinstance(features, list) or not all(
            isinstance(f, Feature) for f in features
        ):
            raise TypeError("features must be a list of Feature records!")
        self.schema._aux = self.schema._aux or {}
        if len(features) > 0:
            self.schema._aux.setdefault("af", {})["1"] = [f.uid for f in features]

    def remove(self, features: Feature | list[Feature]) -> None:
        """Make one or multiple features required by removing them from the set of optional features."""
        if not isinstance(features, list):
            features = [features]
        if not all(isinstance(f, Feature) for f in features):
            raise TypeError("features must be a list of Feature records!")
        if len(features) > 0:
            self.schema._aux = self.schema._aux or {}
            if "1" in self.schema._aux.get("af", {}):
                for feature in features:
                    self.schema._aux["af"]["1"].remove(feature.uid)

    def add(self, features: Feature | list[Feature]) -> None:
        """Add one or multiple existing features to the optional features.

        This is a low-level method and it assumes that the features already belong to the schema.

        To add a feature to the schema, use the high-level
        :meth:`~lamindb.Schema.add`, which also marks a feature as optional
        unless `optional=False` is passed.

        If `minimal_set` is false, every feature is already optional and this method
        does nothing.
        """
        if not isinstance(features, list):
            features = [features]
        if not all(isinstance(f, Feature) for f in features):
            raise TypeError("features must be a list of Feature records!")
        if len(features) == 0 or self.schema.minimal_set is False:
            return

        members = self.schema.members
        if any(feature not in members for feature in features):
            raise ValueError(
                "Feature not part of the schema, please use schema.add() instead."
            )
        self.schema._aux = self.schema._aux or {}
        if "1" not in self.schema._aux.setdefault("af", {}):
            self.set(features)
        else:
            self.schema._aux.setdefault("af", {})["1"].extend([f.uid for f in features])


KNOWN_SCHEMAS = {  # by hash
    "kMi7B_N88uu-YnbTLDU-DA": "0000000000000000",  # valid_features
    "1gocc_TJ1RU2bMwDRK-WUA": "0000000000000001",  # valid_ensembl_gene_ids
    "UR_ozz2VI2sY8ckXop2RAg": "0000000000000002",  # anndata_ensembl_gene_ids_and_valid_features_in_obs (itype='Composite')
    "aqGWHvyY49W_PHELUMiBMw": "0000000000000002",  # anndata_ensembl_gene_ids_and_valid_features_in_obs (itype=None)
}


class Schema(SQLRecord, HasType, CanCurate, TracksRun, TracksUpdates):
    """Data models that impose structure on artifacts and records.

    The simplest example for a schema is the set of columns of a `DataFrame`.
    LaminDB's schemas generalize those of pyarrow, pydantic, and pandera in two important ways:

    1. They can be used to validate arbitrary array-like data structures, not just tabular data.
    2. They're anchored in a database, not just in code, so that you can leverage them in queries.
    3. They can be used to curate external data structures and define record frames via LaminDB's records.

    To create a schema, at least one of the following parameters must be passed:

    - `features` - a list of `Feature` objects
    - `itype` - the identifier type, e.g., `Feature` or `bt.Gene.ensembl_gene_id`
    - `slots` - a dictionary mapping slots to :class:`~lamindb.Schema` objects, e.g., for an `AnnData`, `{"obs": Schema(...), "var.T": Schema(...)}`
    - `is_type=True` - a *schema type* to group schemas, e.g., "ProteinPanel"

    Args:
        features: `list[SQLRecord] | list[tuple[Feature, dict]] | None = None` Feature
            records, e.g., `[Feature(...), Feature(...)]` or features with their config, e.g., `[Feature(...).with_config(optional=True)]`.
        slots: `dict[str, Schema] | None = None` A dictionary mapping slot names to :class:`~lamindb.Schema` objects to create a _composite_ schema.
        name: `str | None = None` Name of the schema.
        description: `str | None = None` Description of the schema.
        itype: `str | None = None` Feature identifier type to validate against, e.g., `ln.Feature` or `bt.Gene.ensembl_gene_id`.
            Is automatically set to the type of the passed `features`.
        type: `Schema | None | Unset = UNSET` Define schema types like `ln.Schema(name="ProteinPanel", is_type=True)`.
            Also used for schema lookup. `None` refers to root schemas.
        is_type: `bool = False` Whether this is a schema type.
        index: `Feature | None = None` Index analogous to a `DataFrame` index. In `DataFrame` curation, validates `df.index`.
            When stored in :class:`~lamindb.Record`, stored on :attr:`~lamindb.Record.name` and must have `dtype=str`.
        flexible: `bool | None = None` Whether to include any feature of the same `itype` during validation & annotation.
            If `features` is passed, defaults to `False` so that, e.g., additional columns of a `DataFrame` encountered during validation are disregarded.
            If `features` is not passed, defaults to `True`.
        otype: `str | None = None` An object type to define the structure of a composite schema, e.g., `"DataFrame"`, `"AnnData"`.
            Required when `slots` constrain dataset content. Optional when the only slot is `__external__`, so the schema can validate metadata on any artifact.
        suffix: `str | None = None` A required artifact suffix for schema-validated artifacts.
            Must be a canonical suffix as defined by :class:`~lamindb.base.types.CanonicalSuffix`, e.g., `".csv"`, `".parquet"`, or `".zarr"`.
        dtype: `str | None = None` A `dtype` to assume for all features in the schema (e.g., "num", float, int).
            Defaults to `None` if `itype` is `Feature`. Otherwise to `"num"`, e.g., if `itype` is `bt.Gene.ensembl_gene_id`.
        minimal_set: `bool = True` Whether all passed features are required by default.
            See :attr:`~lamindb.Schema.optionals` for more-fine-grained control.
            If `False`, all features are optional.
        maximal_set: `bool = False` Whether additional features are allowed.
        ordered_set: `bool = False` Whether features are required to be ordered.
        coerce: `bool | None = None` When `True`, coerces every column and the index during validation,
            including features that leave `coerce` unset. See :attr:`~lamindb.Schema.coerce`.
        unique: `list[str] | None = None` Column names whose combination must be unique per row.
        sorted_by: `list[str | tuple[str, bool]] | None = None` Required lexicographic row order.
            Strings mean ascending order; pairs specify `(column_name, ascending)`.
        sort_order: `str = "portable"` Ordering convention: `portable`, `polars`, `duckdb`, or `ieee`.
            Struct columns are compared field by field in depth-first order.
            Lists are compared element by element; nested null ordering depends on the convention.
        n_members: `int | None = None` A manual way of specifying the number of features in the schema. Is inferred from `features` if passed.
        skip_hash_lookup: `bool = False` Skip the hash lookup so that a new schema is created even if a schema with the same hash already exists.
        branch: `Branch | None = None` A branch. If `None`, uses the current branch.
        space: `Space | None = None` A space. If omitted, follows the selection order below.

    See Also:
        :meth:`~lamindb.Artifact.from_dataframe`
            Validate & annotate a `DataFrame` with a schema.
        :meth:`~lamindb.Artifact.from_anndata`
            Validate & annotate an `AnnData` with a schema.
        :meth:`~lamindb.Artifact.from_mudata`
            Validate & annotate an `MuData` with a schema.
        :meth:`~lamindb.Artifact.from_spatialdata`
            Validate & annotate a `SpatialData` with a schema.

    Examples
    --------

    A schema with a single required feature::

        import lamindb as ln

        schema = ln.Schema([ln.Feature(name="required_feature", dtype=str).save()]).save()

    A schema that constrains feature identifiers to be a valid feature names::

        schema = ln.Schema(itype=ln.Feature)  # uses Feature.name as identifier type

    Or valid Ensembl gene ids::

        import bionty as bt

        schema = ln.Schema(itype=bt.Gene.ensembl_gene_id)

    A `flexible` schema that *requires* a single feature but *also* validates & annotates additional features with registered feature identifiers::

        schema = ln.Schema(
            [ln.Feature(name="required_feature", dtype=str).save()],
            itype=ln.Feature,
            flexible=True,
        ).save()

    Create a schema type to group schemas::

        protein_panel = ln.Schema(name="ProteinPanel", is_type=True).save()
        schema = ln.Schema(itype=bt.CellMarker, type=protein_panel).save()

    Validate the `index` of a `DataFrame`::

        schema = ln.Schema(
            [ln.Feature(name="required_feature", dtype=str).save()],
            index=ln.Feature(name="sample", dtype=ln.ULabel).save(),
        ).save()

    Mark a feature as `optional`::

        schema = ln.Schema([
            ln.Feature(name="required_feature", dtype=str).save(),
            ln.Feature(name="feature2", dtype=int).save().with_config(optional=True),
        ]).save()

    When applied to record or artifact annotations, optional non-nullable features
    must have a default value unless they are the index or use `values_through`.
    This also applies when `minimal_set=False`. Dataset schemas can have optional
    non-nullable columns: a column may be absent, but cannot contain nulls if present.

    Setting :attr:`~lamindb.Schema.index` stores the
    index feature on the `name` field of :class:`~lamindb.Record`::

        sample_id = ln.Feature(name="sample_id", dtype=str).save()
        schema = ln.Schema(features=[ln.Feature(name="score", dtype=float).save()], index=sample_id).save()

    Parse & validate feature identifier values::

        schema = ln.Schema.from_values(
            adata.var["ensemble_id"],
            field=bt.Gene.ensembl_gene_id,
            organism="mouse",
        ).save()

    Create a schema from a `DataFrame`::

        df = pd.DataFrame({"feat1": [1, 2], "feat2": [3.1, 4.2], "feat3": ["cond1", "cond2"]})
        schema = ln.Schema.from_dataframe(df)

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

    .. dropdown:: How do schema lookup and hashing work?

        A schema's hash is computed from feature identifiers, structural settings,
        and slot names and component hashes. `type` is not included in the hash,
        but is used to scope lookups: omitted `type` searches all types, `None`
        searches root schemas, and a schema type searches that immediate type.
        With multiple matches, omitted `type` reuses the lowest-ID
        record and an explicit `type` raises `MultipleResultsFound`.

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
                    name="prevent_schema_type_cycle",
                    operation=pgtrigger.Update | pgtrigger.Insert,
                    when=pgtrigger.Before,
                    condition=pgtrigger.Condition("NEW.type_id IS NOT NULL"),
                    func="""
                        IF EXISTS (
                            SELECT 1
                            FROM lamindb_schema s
                            WHERE s.id = NEW.type_id
                              AND (
                                (
                                  s._aux->>'ss' = '1'
                                  AND s.space_id IS DISTINCT FROM NEW.space_id
                                )
                                OR (
                                  s._aux ? 'ss'
                                  AND s._aux->>'ss' <> '1'
                                  AND (
                                      SELECT sp.uid
                                      FROM lamindb_space sp
                                      WHERE sp.id = NEW.space_id
                                  ) IS DISTINCT FROM s._aux->>'ss'
                                )
                              )
                        ) THEN
                            RAISE EXCEPTION 'Cannot set type: schema space must match single-space type space';
                        END IF;

                        -- Check for direct self-reference
                        IF NEW.type_id = NEW.id THEN
                            RAISE EXCEPTION 'Cannot set type: schema cannot be its own type';
                        END IF;

                        -- Check for cycles in the type chain
                        IF EXISTS (
                            WITH RECURSIVE type_chain AS (
                                SELECT type_id, 1 as depth
                                FROM lamindb_schema
                                WHERE id = NEW.type_id

                                UNION ALL

                                SELECT s.type_id, tc.depth + 1
                                FROM lamindb_schema s
                                INNER JOIN type_chain tc ON s.id = tc.type_id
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
    # Top-level `_aux` keys beyond HasType's `ss` (single space) and `ei` (emoji):
    #   af: auxiliary feature config — see `_aux_fields`
    #   validation: dataframe validation constraints
    #   zarr: format constraints — see Schema.formats.zarr
    _aux_fields: dict[str, tuple[str, type]] = {
        # define optional features in the schema as a list of their uids
        "1": ("optionals", list[str]),
        # display order of feature uids; absent means link-id order. Not a hash field.
        "2": ("member_order", list[str]),
        # mark the feature that serves as the index via its uid
        "3": ("index_feature_uid", str),
        # display-only hidden feature uids; Schema.describe omits them unless
        # include="hidden". Not a hash field.
        "4": ("hidden_features", list[str]),
    }

    id: int = models.AutoField(primary_key=True)
    """Internal id, valid only in one DB instance."""
    # 16 characters since lamindb 1.5. Records from before that are 20 characters.
    uid: str = CharField(max_length=16, unique=True, db_index=True, editable=False)
    """A universal id."""
    name: str | None = CharField(max_length=150, null=True, db_index=True)
    """A name."""
    description: str | None = TextField(null=True)
    """A description."""
    n_members: int | None = IntegerField(null=True, default=None)
    """Number of features in the schema. None for type-like schemas."""
    coerce: bool | None = BooleanField(null=True, default=None)
    """Whether values are coerced to the feature dtype during validation.

    A column is coerced when this is `True` or when that feature's `coerce` is `True`,
    the same way pandera combines `DataFrameSchema.coerce` and `Column.coerce`.
    `True` here coerces every column and the index, including features that leave
    :attr:`~lamindb.Feature.coerce` unset. A feature with `coerce=True` is coerced
    even when this is left unset. Either flag is enough. `Feature.coerce=False`
    does not disable schema-level coercion.

    For `int` and `float`, coercion is lossless (`"1"` and `1.0` become `int`;
    `1.1` does not) and does not change an existing integer or float width.

    `None` for type-like schemas.
    """
    flexible: bool | None = BooleanField(null=True, default=None)
    """Indicates how to handle validation and annotation in case features are not defined.

    Examples:
        Make a rigid schema flexible::

            schema = ln.Schema.get(name="my_schema")
            schema.flexible = True
            schema.save()

        During schema creation::

            # if you're not passing features but just defining the itype, defaults to flexible = True
            schema = ln.Schema(itype=ln.Feature).save()
            # schema.flexible is True

            # if you're passing features, defaults to flexible = False
            schema = ln.Schema(
                features=[ln.Feature(name="my_required_feature", dtype=int).save()],
            )
            # schema.flexible is False

            # you can also validate & annotate features in addition to those that you're explicitly defining:
            schema = ln.Schema(
                features=[ln.Feature(name="my_required_feature", dtype=int).save()],
                flexible=True,
            )
            # schema.flexible is True
    """
    type: Schema | None = ForeignKey("self", PROTECT, null=True, related_name="schemas")
    """Type of schema.

    Allows to group schemas by type, e.g., all meassurements evaluating gene expression vs. protein expression vs. multi modal.

    You can define types via `ln.Schema(name="ProteinPanel", is_type=True)`.

    Here are a few more examples for type names: `'ExpressionPanel'`, `'ProteinPanel'`, `'Multimodal'`, `'Metadata'`, `'Embedding'`.
    """
    schemas: RelatedManager[Schema]
    """Schemas of this type (can only be non-empty if `is_type` is `True`)."""
    itype: str | None = CharField(
        max_length=120, db_index=True, null=True, editable=False
    )
    """A field of a registry that stores feature identifier types, e.g., `'Feature.name'` or `'bionty.Gene.ensembl_gene_id'`.
    Defaults to the default name field if a registry is passed (passing `Feature` would result in `Feature.name`).

    Depending on `itype`, `.members` stores, e.g., `Feature` or `bionty.Gene` records.
    """
    otype: str | None = CharField(max_length=64, db_index=True, null=True)
    """Default Python object type, e.g., DataFrame, AnnData."""
    suffix: str | None = CharField(
        max_length=30, db_index=True, null=True, default=None
    )
    """A required canonical suffix for artifacts validated with this schema.

    Like :attr:`~lamindb.Artifact.suffix`, this uses canonical storage-format suffixes
    from :class:`~lamindb.base.types.CanonicalSuffix`, such as `".csv"`,
    `".parquet"`, or `".zarr"`.

    If set, :meth:`~lamindb.Artifact.save` raises a
    :class:`~lamindb.errors.ValidationError` when an artifact's suffix does not match.

    See :attr:`~lamindb.Schema.formats` for additional format-specific constraints.
    """
    _dtype_str: str | None = CharField(max_length=64, null=True, editable=False)
    """Data type, e.g., "num", "float", "int". Is `None` for :class:`~lamindb.Feature`.

    For :class:`~lamindb.Feature`, types are expected to be heterogeneous and defined on a per-feature level.
    """
    hash: str | None = CharField(
        max_length=HASH_LENGTH, db_index=True, null=True, editable=False
    )
    """A hash of the set of feature identifiers.

    For a composite schema, the hash of hashes.

    Independent of the schema's type; schemas under different types can share a hash.
    """
    minimal_set: bool = BooleanField(default=True, db_index=True, editable=False)
    """Whether all passed features are to be considered required by default (default `True`).

    Note that features that are explicitly marked as `optional` via `feature.with_config(optional=True)`
    are **not** required even if this `minimal_set` is true.
    """
    ordered_set: bool = BooleanField(default=False, db_index=True, editable=False)
    """Whether features are required to be ordered (default `False`)."""
    maximal_set: bool = BooleanField(default=False, db_index=True, editable=False)
    """Whether all features present in the dataset must be in the schema (default `False`).

    If `False`, additional features are allowed to be present in the dataset.

    If `True`, no additional features are allowed to be present in the dataset.
    """
    components: RelatedManager[Schema] = ManyToManyField(
        "self", through="SchemaComponent", symmetrical=False, related_name="composites"
    )
    """Components of this schema ← :attr:`~lamindb.Schema.composites`."""
    composites: RelatedManager[Schema]
    """The composite schemas that contains this schema as a component ← :attr:`~lamindb.Schema.components`.

    For example, an `AnnData` composes multiple schemas: `var[DataFrameT]`, `obs[DataFrame]`, `obsm[Array]`, `uns[dict]`, etc.
    """
    features: RelatedManager[Feature]
    """The features contained in the schema ← :attr:`~lamindb.Feature.schemas`."""
    artifacts: RelatedManager[Artifact]
    """The artifacts with an inferred schema that matches this schema ← :attr:`~lamindb.Artifact.schemas`."""
    validated_artifacts: Artifact
    """The artifacts that were validated against this schema ← :attr:`~lamindb.Artifact.schema`."""
    projects: RelatedManager[Project]
    """Linked projects ← :attr:`~lamindb.Project.schemas`."""
    records: RelatedManager[Record]
    """Records that were annotated with this schema ← :attr:`~lamindb.Record.schema`."""
    ablocks: RelatedManager[SchemaBlock]
    """Attached blocks ← :attr:`~lamindb.SchemaBlock.schema`."""

    @overload
    def __init__(
        self,
        features: list[SQLRecord]
        | SQLRecordList
        | list[tuple[Feature, dict]]
        | None = None,
        *,
        slots: dict[str, Schema] | None = None,
        name: str | None = None,
        description: str | None = None,
        itype: str | Registry | FieldAttr | None = None,
        type: Schema | None | Unset = UNSET,
        is_type: bool = False,
        index: Feature | None = None,
        flexible: bool | None = None,
        otype: str | None = None,
        suffix: str | None = None,
        dtype: str | Type[int | float | str] | None = None,  # noqa
        minimal_set: bool = True,
        maximal_set: bool = False,
        ordered_set: bool = False,
        coerce: bool | None = None,
        unique: list[str] | None = None,
        sorted_by: list[str | tuple[str, bool]] | None = None,
        sort_order: Literal["portable", "polars", "duckdb", "ieee"] = "portable",
        n_members: int | None = None,
        skip_hash_lookup: bool = False,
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
        if len(args) > 1:
            raise ValueError("Only one non-keyword arg allowed: features")

        features: list[SQLRecord] | None = (
            args[0] if args else kwargs.pop("features", [])
        )
        index: Feature | None = kwargs.pop("index", None)
        slots: dict[str, Schema] = kwargs.pop("slots", {})
        name: str | None = kwargs.pop("name", None)
        description: str | None = kwargs.pop("description", None)
        itype: str | SQLRecord | DeferredAttribute | None = kwargs.pop("itype", None)
        flexible: bool | None = kwargs.pop("flexible", None)
        type: Schema | None | Unset = kwargs.pop("type", UNSET)
        is_type: bool = kwargs.pop("is_type", False)
        otype: str | None = kwargs.pop("otype", None)
        suffix: str | None = kwargs.pop("suffix", None)
        dtype: str | None = kwargs.pop("dtype", None)
        minimal_set: bool = kwargs.pop("minimal_set", True)
        ordered_set: bool = kwargs.pop("ordered_set", False)
        maximal_set: bool = kwargs.pop("maximal_set", False)
        unique = _normalize_unique(kwargs.pop("unique", None))
        sorted_by = _normalize_sorted_by(kwargs.pop("sorted_by", None))
        sort_order = kwargs.pop("sort_order", "portable")
        if sort_order not in ("portable", "polars", "duckdb", "ieee"):
            raise InvalidArgument("sort_order must be portable, polars, duckdb or ieee")
        if sort_order != "portable" and not sorted_by:
            raise InvalidArgument("sort_order requires sorted_by")
        if "coerce_dtype" in kwargs:
            warnings.warn(
                "`coerce_dtype` argument was renamed to `coerce` and will be removed in a future release.",
                DeprecationWarning,
                stacklevel=2,
            )
            coerce_dtype = kwargs.pop("coerce_dtype")
        else:
            coerce_dtype = kwargs.pop("coerce", None)
        using: str | None = kwargs.pop("using", None)
        # Validation already holds the feature objects. Skip the hash lookup that
        # would reload an equivalent saved schema and its members.
        skip_hash_lookup: bool = kwargs.pop("skip_hash_lookup", False)
        if "n" in kwargs:
            warnings.warn(
                "`n` argument was renamed to `n_members` and will be removed in a future release.",
                DeprecationWarning,
                stacklevel=2,
            )
            n_features = kwargs.pop("n")
        else:
            n_features = kwargs.pop("n_members", None)
        space_branch_kwargs = pop_space_branch_kwargs(kwargs)
        # backward compat
        if not slots:
            if "components" in kwargs:
                logger.warning(
                    "`components` as a keyword argument is deprecated, please use `slots` instead"
                )
                slots = kwargs.pop("components")
        if kwargs:
            valid_keywords = ", ".join([val[0] for val in _get_record_kwargs(Schema)])
            raise FieldValidationError(
                f"Only {valid_keywords} are valid keyword arguments"
            )
        (
            features,
            validated_kwargs,
            optional_features,
            features_registry,
            flexible,
        ) = self._validate_kwargs_calculate_hash(
            features=features,
            index=index,
            slots=slots,
            name=name,
            description=description,
            itype=itype,
            flexible=flexible,
            type=type,
            is_type=is_type,
            otype=otype,
            suffix=suffix,
            dtype=dtype,
            minimal_set=minimal_set,
            ordered_set=ordered_set,
            maximal_set=maximal_set,
            coerce=coerce_dtype,
            unique=unique,
            sorted_by=sorted_by,
            sort_order=sort_order,
            n_features=n_features,
        )
        # pop before update_attributes/super so it never reaches Django fields or getattr
        if not features and not slots and not is_type and not itype:
            raise InvalidArgument(
                "Please pass features or slots or itype or set is_type=True"
            )
        if not skip_hash_lookup and not is_type:
            matching_schemas = Schema.objects.using(using).filter(
                ~Q(branch_id=-1),
                hash=validated_kwargs["hash"],
            )
            if type is not UNSET:
                schema = matching_schemas.filter(type=type).one_or_none()
            else:
                schema = matching_schemas.order_by("id").first()
            if schema is not None:
                logger.important(f"returning schema with same hash: {schema}")
                init_self_from_db(self, schema)
                # `_aux` is reconstructed for hashed keys only (optionals / index)
                # and would wipe unhashed keys such as `zarr`
                validated_kwargs.pop("_aux", None)
                update_attributes(self, validated_kwargs)
                self.optionals.set(optional_features)
                # An ordered set's hash already encodes this feature order. Keep it
                # on `_features` so save() drops a UI order override and rewrites
                # links when they still follow an older sequence.
                if ordered_set and features:
                    self._features = (get_related_name(features_registry), features)  # type: ignore
                return None
        self._slots: dict[str, Schema] = {}

        if features:
            self._features = (get_related_name(features_registry), features)  # type: ignore
        if slots:
            for slot_key, component in slots.items():
                if component._state.adding:
                    raise InvalidArgument(
                        f"schema for {slot_key} {component} must be saved before use"
                    )
            self._slots = slots

        known_uid = KNOWN_SCHEMAS.get(validated_kwargs["hash"])
        # Typed copies share the structural hash, not the canonical root UID.
        # The canonical record may also have been moved to a type or trashed.
        if (
            known_uid is not None
            and (type is UNSET or type is None)
            and not Schema.objects.using(using).filter(uid=known_uid).exists()
        ):
            validated_kwargs["uid"] = known_uid
        else:
            validated_kwargs["uid"] = base62_16()

        validated_kwargs.update(space_branch_kwargs)
        super().__init__(**validated_kwargs)

    def query_schemas(self, depth: int | None = None) -> QuerySet:
        """Query schemas of sub types.

        While `.schemas` retrieves the schemas with the current type, this method
        also retrieves sub types and the schemas with sub types of the current type.

        Args:
            depth: How many type hops to follow. ``None`` walks the whole subtree.
                ``1`` returns only the direct schemas of this type.
        """
        return _query_relatives([self], "schemas", depth=depth)  # type: ignore

    @property
    def unique(self) -> list[str]:
        """Columns whose combination must be unique within a dataframe."""
        if not isinstance(self._aux, dict):
            return []
        validation = self._aux.get("validation", {})
        return (
            list(validation.get("unique", [])) if isinstance(validation, dict) else []
        )

    @property
    def sorted_by(self) -> list[tuple[str, bool]]:
        """Required lexicographic dataframe order as (column, ascending) pairs."""
        if not isinstance(self._aux, dict):
            return []
        validation = self._aux.get("validation", {})
        entries = (
            validation.get("sorted_by", []) if isinstance(validation, dict) else []
        )
        return [(name, ascending) for name, ascending in entries]

    @property
    def sort_order(self) -> Literal["portable", "polars", "duckdb", "ieee"]:
        """Ordering convention used for dataframe sort validation."""
        validation = (self._aux or {}).get("validation", {})
        return validation.get("sort_order", "portable")

    def _validate_kwargs_calculate_hash(
        self,
        features: list[SQLRecord],
        index: Feature | None,
        slots: dict[str, Schema],
        name: str | None,
        description: str | None,
        itype: str | SQLRecord | DeferredAttribute | None,
        flexible: bool | None,
        type: Schema | None | Unset,
        is_type: bool,
        otype: str | None,
        suffix: str | None,
        dtype: str | None,
        minimal_set: bool,
        ordered_set: bool,
        maximal_set: bool,
        coerce: bool | None,
        unique: list[str],
        sorted_by: list[tuple[str, bool]],
        sort_order: str,
        n_features: int | None,
        optional_features_manual: list[Feature] | None = None,
    ) -> tuple[list[Feature], dict[str, Any], list[Feature], Registry, bool]:
        suffix = validate_schema_suffix(suffix)
        optional_features = []
        record_fields: dict[str, str] = {}
        features_registry: Registry = None
        if itype is not None:
            # If a Feature instance with is_type=True is passed, encode as
            # "Feature[uid]" to scope the schema to only that feature type.
            # This check must come before the "Composite" string comparison to
            # avoid triggering SQLRecord.__bool__ on the Feature instance.
            if isinstance(itype, Feature) and getattr(itype, "is_type", False):
                if itype._state.adding:
                    raise InvalidArgument(
                        f"Please save the feature type '{itype.name}' before using it as itype."
                    )
                itype = f"Feature[{itype.uid}]"
            elif itype != "Composite":
                itype = serialize_dtype(itype, is_itype=True)
            else:
                warnings.warn(
                    "please do not pass the deprecated itype='Composite'", stacklevel=2
                )
        if index is not None:
            if not isinstance(index, Feature):
                raise TypeError("index must be a Feature")
            features.insert(0, index)
        if features:
            features, configs = get_features_config(features)
            features_registry = validate_features(features)
            itype_compare = features_registry.__get_name_with_module__()
            if itype is not None:
                assert itype.startswith(itype_compare), str(itype_compare)  # noqa: S101
            else:
                itype = itype_compare
            if n_features is not None:
                if n_features != len(features):
                    logger.important(f"updating to n {len(features)} features")
            n_features = len(features)
            if features_registry == Feature:
                optional_features = [
                    config[0] for config in configs if config[1].get("optional")
                ]
                from .record import get_feature_sqlrecord_field

                for feature in features:
                    field_name = get_feature_sqlrecord_field(feature)
                    if field_name is None:
                        continue
                    is_index_feature = index is not None and feature.uid == index.uid
                    if is_index_feature and field_name != "name":
                        raise ValueError(
                            "A schema index feature cannot map to a record field "
                            "other than 'name'"
                        )
                    if (
                        not is_index_feature
                        and field_name == "name"
                        and index is not None
                    ):
                        raise ValueError(
                            "Cannot map a feature to Record.name when schema.index is set: "
                            "the index feature is already stored on Record.name automatically"
                        )
                    if field_name in record_fields.values():
                        raise ValueError(
                            f"Multiple features map to record field '{field_name}'. "
                            "Only one feature can target a given record field."
                        )
                    record_fields[feature.uid] = field_name

                if optional_features:
                    assert optional_features_manual is None  # noqa: S101
                if not optional_features and optional_features_manual is not None:
                    optional_features = optional_features_manual
        # n_features stays None if no features passed (flexible schema)
        if dtype is None:
            dtype = (
                None
                if itype is not None and itype.startswith("Feature")
                else NUMBER_TYPE
            )
        else:
            dtype = get_type_str(dtype)
        if slots:
            # An external-only schema has no dataset content, so it is not tied to an otype.
            external_only = (
                set(slots) == {EXTERNAL_SLOT} and not features and itype is None
            )
            if otype is None and not external_only:
                raise InvalidArgument("Please pass otype != None for composite schemas")
        flexible_default = n_features is None
        if flexible is None:
            flexible = flexible_default
        if itype is not None and not isinstance(itype, str):
            itype_str = serialize_dtype(itype, is_itype=True)
        else:
            itype_str = itype
        validated_kwargs: dict[str, Any] = {
            "name": name,
            "description": description,
            "type": type,
            "is_type": is_type,
            "_dtype_str": dtype,
            "otype": otype,
            "suffix": suffix,
            "n_members": n_features,
            "itype": itype_str,
            "minimal_set": minimal_set,
            "ordered_set": ordered_set,
            "maximal_set": maximal_set,
            "coerce": coerce,
            "flexible": flexible,
        }
        n_features_default = (
            None  # None means flexible schema (no fixed number of features)
        )
        coerce_default = False
        aux_dict: dict[str, Any] = {}

        # optional features (key "1") - remains in _aux
        if optional_features:
            aux_dict.setdefault("af", {})["1"] = [f.uid for f in optional_features]

        # index feature (key "3") - remains in _aux
        if index is not None:
            aux_dict.setdefault("af", {})["3"] = index.uid
        if unique or sorted_by:
            aux_dict["validation"] = {}
            if unique:
                aux_dict["validation"]["unique"] = unique
            if sorted_by:
                aux_dict["validation"]["sorted_by"] = [
                    [name, ascending] for name, ascending in sorted_by
                ]
                if sort_order != "portable":
                    aux_dict["validation"]["sort_order"] = sort_order
        if aux_dict:
            validated_kwargs["_aux"] = aux_dict
        HASH_CODE = {
            "_dtype_str": "a",
            "itype": "b",
            "minimal_set": "c",
            "ordered_set": "d",
            "maximal_set": "e",
            "flexible": "f",
            "coerce_dtype": "g",
            "n": "h",
            "optional": "i",
            "features_hash": "j",
            "index": "k",
            "slots_hash": "l",
            "suffix": "m",
            "unique": "o",
            "sorted_by": "p",
        }
        # we do not want pure informational annotations like otype, name, type,
        # is_type, or format constraints (`formats.zarr`) to be part of the hash
        hash_args = ["_dtype_str", "itype", "minimal_set", "ordered_set", "maximal_set"]
        list_for_hashing = [
            f"{HASH_CODE[arg]}={validated_kwargs[arg]}"
            for arg in hash_args
            if validated_kwargs[arg] is not None
        ]
        if flexible != flexible_default:
            list_for_hashing.append(f"{HASH_CODE['flexible']}={flexible}")
        if coerce is not None and coerce != coerce_default:
            list_for_hashing.append(f"{HASH_CODE['coerce_dtype']}={coerce}")
        if suffix is not None:
            list_for_hashing.append(f"{HASH_CODE['suffix']}={suffix}")
        if unique:
            list_for_hashing.append(f"{HASH_CODE['unique']}={sorted(unique)!r}")
        if sorted_by:
            list_for_hashing.append(f"{HASH_CODE['sorted_by']}={sorted_by!r}")
            if sort_order != "portable":
                list_for_hashing.append(f"q={sort_order!r}")
        if n_features is not None and n_features != n_features_default:
            list_for_hashing.append(f"{HASH_CODE['n']}={n_features}")
        if index is not None:
            list_for_hashing.append(f"{HASH_CODE['index']}={index.uid}")
        if features:
            if optional_features:
                optional_feature_set = set(optional_features)
                feature_list_for_hashing = [
                    feature.uid
                    if feature not in optional_feature_set
                    else f"{feature.uid}({HASH_CODE['optional']})"
                    for feature in features
                ]
            else:
                feature_list_for_hashing = [feature.uid for feature in features]
            if not ordered_set:  # order matters if ordered_set is True, if not sort
                feature_list_for_hashing = sorted(feature_list_for_hashing)
            features_hash = hash_string(":".join(feature_list_for_hashing))
            list_for_hashing.append(f"{HASH_CODE['features_hash']}={features_hash}")
        if slots:
            slots_list_for_hashing = sorted(
                [f"{key}={component.hash}" for key, component in slots.items()]
            )
            slots_hash = hash_string(":".join(slots_list_for_hashing))
            list_for_hashing.append(f"{HASH_CODE['slots_hash']}={slots_hash}")

        if is_type:
            validated_kwargs["hash"] = None
        else:
            self._list_for_hashing = sorted(list_for_hashing)
            schema_hash = hash_string(":".join(self._list_for_hashing))
            validated_kwargs["hash"] = schema_hash

        return (
            features,
            validated_kwargs,
            optional_features,
            features_registry,
            flexible,
        )

    @classmethod
    def from_values(  # type: ignore
        cls,
        values: ListLike,
        field: FieldAttr = Feature.name,
        dtype: str | None = None,
        name: str | None = None,
        mute: bool = False,
        organism: SQLRecord | str | None = None,
        source: SQLRecord | None = None,
        raise_validation_error: bool = True,
    ) -> Schema:
        """Create feature set for validated features.

        Args:
            values: A list of values, like feature names or ids.
            field: The field of a reference registry to map values.
            dtype: The simple dtype.
                Defaults to `None` if reference registry is :class:`~lamindb.Feature`,
                defaults to `"float"` otherwise.
            name: A name.
            organism: An organism to resolve gene mapping.
            source: A public ontology to resolve feature identifier mapping.
            raise_validation_error: Whether to raise a validation error if some values are not valid.

        Raises:
            ValidationError: If some values are not valid.

        Example:

            ::

                import lamindb as ln
                import bionty as bt

                features = [ln.Feature(name=feat, dtype="str").save() for feat in ["feat11", "feat21"]]
                schema = ln.Schema.from_values(features)

                genes = ["ENSG00000139618", "ENSG00000198786"]
                schema = ln.Schema.from_values(features, bt.Gene.ensembl_gene_id, "float")
        """
        if not isinstance(field, FieldAttr):
            raise TypeError(
                "Argument `field` must be a SQLRecord field, e.g., `Feature.name`"
            )
        if len(values) == 0:
            raise ValueError("Provide a list of at least one value")
        if isinstance(values, DICT_KEYS_TYPE):
            values = list(values)
        registry = field.field.model
        if registry != Feature and dtype is None:
            dtype = NUMBER_TYPE
            logger.debug("setting feature set to 'number'")
        validated = registry.validate(values, field=field, mute=mute, organism=organism)
        import numpy as np

        values_array = np.array(values)
        validated_values = values_array[validated]
        if validated.sum() != len(values):
            not_validated_values = values_array[~validated]
            msg = (
                f"These values could not be validated: {not_validated_values.tolist()}\n"
                f"If there are no typos, add them to their registry: {registry.__name__}"
            )
            if raise_validation_error:
                raise ValidationError(msg)
            elif len(validated_values) == 0:
                return None  # temporarily return None here
        validated_features = registry.from_values(
            validated_values,
            field=field,
            organism=organism,
            source=source,
        )
        schema = Schema(
            features=validated_features,
            name=name,
            dtype=get_type_str(dtype),
        )
        return schema

    @classmethod
    def from_dataframe(
        cls,
        df: pd.DataFrame,
        field: FieldAttr = Feature.name,
        name: str | None = None,
        mute: bool = False,
        organism: SQLRecord | str | None = None,
        source: SQLRecord | None = None,
    ) -> Schema | None:
        """Create schema for valid columns."""
        registry = field.field.model
        validated = registry.validate(
            df.columns, field=field, mute=mute, organism=organism
        )
        if validated.sum() == 0:
            if not mute:
                logger.warning("no validated features, skip creating schema")
            return None
        if registry == Feature:
            validated_features = Feature.from_values(  # type: ignore
                df.columns, field=field, organism=organism
            )
            schema = Schema(
                list(validated_features), name=name, dtype=None, otype="DataFrame"
            )
        else:
            dtypes = [col.dtype for (_, col) in df.loc[:, validated].items()]
            if len(set(dtypes)) != 1:
                raise ValueError(f"data types are heterogeneous: {set(dtypes)}")
            dtype = serialize_pandas_dtype(dtypes[0])
            validated_features = registry.from_values(
                df.columns[validated],
                field=field,
                organism=organism,
                source=source,
            )
            schema = Schema(
                features=list(validated_features),
                name=name,
                dtype=get_type_str(dtype),
            )
        return schema

    @classmethod
    @deprecated("from_dataframe")
    def from_df(
        cls,
        df: pd.DataFrame,
        field: FieldAttr = Feature.name,
        name: str | None = None,
        mute: bool = False,
        organism: SQLRecord | str | None = None,
        source: SQLRecord | None = None,
    ) -> Schema | None:
        return cls.from_dataframe(df, field, name, mute, organism, source)

    def _infer_members_instance(self) -> str | None:
        candidates: set[str] = set()
        if hasattr(self, "_features"):
            for record in self._features[1]:
                db = record._state.db
                if db is not None and db != "default":
                    candidates.add(db)
        if hasattr(self, "_slots"):
            for component in self._slots.values():
                db = component._state.db
                if db is not None and db != "default":
                    candidates.add(db)
        if len(candidates) > 1:
            raise InvalidArgument(
                f"schema members live on multiple instances ({sorted(candidates)}); "
                "a schema must be saved to a single instance."
            )
        return next(iter(candidates)) if candidates else None

    def save(self, *args, **kwargs) -> Schema:
        """Save schema.

        When the schema hash changes because `schema.index` was set or unset on a
        record frame schema, index values are migrated between :attr:`~lamindb.Record.name`
        and the link table in bulk. If `Record.name` and the link-table index value
        both exist and differ, you are prompted to keep `Record.name` (`y`) or use
        the feature values (`n`); pass `index_name_conflict="keep_name"` or
        `"keep_feature"` to skip the prompt.

        UX example::

            >>> schema.save()
            ! you updated the schema hash and might invalidate datasets...
            1 data record(s) have both Record.name and 'name' values that differ.
              record frame My samples 2025-05 (Kzpu3Xo8g7xy), data record 21977: Record.name='schmidt22_perturbseq', name='sample-001'
            Keep Record.name (y) or use feature values (n)? y

        The prompt only appears when both values exist and differ; matching values
        migrate silently.
        """
        from .save import bulk_create

        features_to_delete = []
        print_hash_mutation_warning = kwargs.pop("print_hash_mutation_warning", True)
        index_name_conflict = kwargs.pop("index_name_conflict", None)
        using = kwargs.get("using") or self._state.db

        members_instance = self._infer_members_instance()
        if members_instance is not None:
            if using is None or using == "default":
                using = members_instance
                kwargs["using"] = members_instance
            elif using != members_instance:
                raise InvalidArgument(
                    f"schema is being saved to '{using}' but its members live on "
                    f"'{members_instance}'; save the schema to the same instance as "
                    "its members."
                )

        if self.pk is not None:
            existing_features = self.members.to_list() if self.members.exists() else []
            if hasattr(self, "_features"):
                # The features argument replaces a UI order.
                _clear_feature_order(self)
                features = self._features[1]
                if features != existing_features:
                    features_to_delete = [
                        f for f in existing_features if f not in features
                    ]
            else:
                # `_aux["af"]["2"]` changes member order only. Hash the link-id order.
                features = _members_in_link_id_order(self)
            index_feature = self.index
            index_feature_id = None if index_feature is None else index_feature.id
            _, validated_kwargs, _, _, _ = self._validate_kwargs_calculate_hash(
                features=[  # type: ignore
                    f
                    for f in features
                    if index_feature_id is None or f.id != index_feature_id
                ],
                index=index_feature,
                slots=self.slots,
                name=self.name,
                description=self.description,
                itype=self.itype,
                flexible=self.flexible,
                type=self.type,
                is_type=self.is_type,
                otype=self.otype,
                suffix=self.suffix,
                dtype=self.dtype,
                minimal_set=self.minimal_set,
                ordered_set=self.ordered_set,
                maximal_set=self.maximal_set,
                coerce=self.coerce,
                unique=self.unique,
                sorted_by=self.sorted_by,
                sort_order=self.sort_order,
                n_features=self.n_members,
                optional_features_manual=self.optionals.get(),
            )
            if validated_kwargs["hash"] != self.hash:
                if (
                    Schema.objects.using(using)
                    .filter(
                        ~Q(branch_id=-1),
                        hash=validated_kwargs["hash"],
                        type_id=self.type_id,
                    )
                    .exclude(pk=self.pk)
                    .exists()
                ):
                    raise ValidationError(
                        "Another schema already has this hash in the same type scope."
                    )
                from .artifact import Artifact

                datasets = Artifact.filter(schema=self)
                if datasets.exists():
                    if features_to_delete:
                        logger.warning(
                            f"you're removing these features: {features_to_delete}"
                        )
                    if print_hash_mutation_warning:
                        logger.warning(
                            f"you updated the schema hash and might invalidate datasets that were previously validated with this schema:\n{datasets.to_dataframe()}"
                        )
                self.hash = validated_kwargs["hash"]
                self.n_members = validated_kwargs["n_members"]
                from .record import migrate_record_sheet_index_on_schema_save

                old_index_uid = None
                aux = (
                    Schema.objects.using(using)
                    .filter(pk=self.pk)
                    .values_list("_aux", flat=True)
                    .first()
                )
                if aux and isinstance(aux, dict) and "af" in aux and "3" in aux["af"]:
                    old_index_uid = aux["af"]["3"]
                migrate_record_sheet_index_on_schema_save(
                    self,
                    old_index_uid=old_index_uid,
                    new_index_uid=self._index_feature_uid,
                    using=using,
                    index_name_conflict=index_name_conflict,
                )
        super().save(*args, **kwargs)
        cross_instance = using is not None and using != "default"
        schema_id = (
            _resolve_pks_on_instance(type(self), [self.uid], using)[0]
            if cross_instance
            else self.id
        )
        if hasattr(self, "_slots"):
            slots = list(self._slots.items())
            if cross_instance:
                component_ids = _resolve_pks_on_instance(
                    Schema, [component.uid for _, component in slots], using
                )
            else:
                component_ids = [component.id for _, component in slots]
            links = []
            for (slot, _), component_id in zip(slots, component_ids):
                kwargs = {
                    "composite_id": schema_id,
                    "component_id": component_id,
                    "slot": slot,
                }
                links.append(Schema.components.through(**kwargs))
            bulk_create(links, ignore_conflicts=True)
            delattr(self, "_slots")
        if hasattr(self, "_features"):
            assert self.n_members > 0  # noqa: S101
            related_name, records = self._features

            # self.related_name.set(features) does **not** preserve the order
            # but orders by the feature primary key
            # hence we need the following more complicated logic
            through_model = getattr(self, related_name).through
            if self.itype == "Composite":
                related_model_split = ["Feature"]
            else:
                related_model_split = parse_cat_dtype(self.itype, is_itype=True)[
                    "registry_str"
                ].split(".")
            if len(related_model_split) == 1:
                related_field = related_model_split[0].lower()
            else:
                related_field = related_model_split[1].lower()
            related_field_id = f"{related_field}_id"
            if cross_instance:
                new_member_ids = _resolve_pks_on_instance(
                    records[0].__class__, [record.uid for record in records], using
                )
            else:
                new_member_ids = [record.id for record in records]
            existing_member_ids = list(
                through_model.objects.using(using)
                .filter(schema_id=schema_id)
                .order_by("id")
                .values_list(related_field_id, flat=True)
            )
            if new_member_ids != existing_member_ids:
                through_model.objects.using(using).filter(schema_id=schema_id).delete()
                links = [
                    through_model(
                        **{"schema_id": schema_id, related_field_id: member_id}
                    )
                    for member_id in new_member_ids
                ]
                through_model.objects.using(using).bulk_create(links)
            delattr(self, "_features")

        return self

    @property
    def members(self) -> QuerySet:
        """The feature objects underlying the schema.

        This is a non-empty set only if the schema object is composed by a set of feature objects.

        Unlike the many-to-many fields that relate the feature objects (`.features`, `.genes`, `.proteins`, etc.)
        the `.members` attribute returns an ordered `QuerySet` if the schema is saved or
        a `SQLRecordList` if the schema is unsaved.

        Feature schemas follow `_aux["af"]["2"]` when that value is a list of feature
        UIDs: named members first, then any member the list omits, in link-id order.
        Otherwise, and for non-feature members, order is the link row id.
        """
        if self._state.adding:
            # this should return a queryset and not a list...
            # need to fix this
            return SQLRecordList(self._features[1])  # type: ignore
        if self.itype == "Composite" or self.is_type:
            return Feature.objects.none()
        related_name = self._get_related_name()
        if related_name is None:
            related_name = "features"
        related_manager = self.__getattribute__(related_name)
        through_model = related_manager.through
        using = self._state.db
        related_fk_name = next(
            field.name
            for field in through_model._meta.fields
            if isinstance(field, models.ForeignKey) and field.name != "schema"
        )
        # Avoid the previous simple `order_by("links_schema__id")` on the related
        # manager: a member can be linked to many schemas, and reverse-join ordering
        # can become ambiguous across DB backends (SQLite vs Postgres). Instead, we
        # order through rows constrained to this schema and preserve that exact order.
        member_ids = list(
            through_model.objects.using(using)
            .filter(schema_id=self.id)
            .order_by("id")
            .values_list(f"{related_fk_name}_id", flat=True)
        )
        if not member_ids:
            return related_manager.model.objects.using(using).none()
        if related_manager.model is Feature:
            preferred = _get_usable_feature_uid_list(self._aux, "2")
            if preferred:
                id_by_uid = dict(
                    Feature.objects.using(using)
                    .filter(id__in=member_ids)
                    .values_list("uid", "id")
                )
                uid_by_id = {member_id: uid for uid, member_id in id_by_uid.items()}
                current_uids = [
                    uid_by_id[member_id]
                    for member_id in member_ids
                    if member_id in uid_by_id
                ]
                ordered_uids = _merge_uid_order(current_uids, preferred)
                member_ids = [id_by_uid[uid] for uid in ordered_uids]
        preserved_order = models.Case(
            *[
                models.When(id=member_id, then=models.Value(idx))
                for idx, member_id in enumerate(member_ids)
            ],
            output_field=models.IntegerField(),
        )
        # Order by ids from the through table constrained to this schema to avoid
        # ambiguous reverse-join ordering when a member is linked to many schemas.
        return (
            related_manager.model.objects.using(using)
            .filter(id__in=member_ids)
            .order_by(preserved_order)
        )

    @property
    def dtype(self) -> str | None:
        """The `dtype` for all features in the schema.

        This can only be a simple data type in case of a `Schema`: see
        :mod:`~lamindb.base.dtypes` for more background.
        """
        return self._dtype_str

    @dtype.setter
    def dtype(self, value: str | None) -> None:
        self._dtype_str = value

    @property
    @deprecated("coerce")
    def coerce_dtype(self) -> bool | None:
        """Alias for coerce (backward compatibility)."""
        return self.coerce

    @coerce_dtype.setter
    def coerce_dtype(self, value: bool | None) -> None:
        self.coerce = value

    @property
    @deprecated("n_members")
    def n(self) -> int | None:
        """Alias for n_members (backward compatibility)."""
        return self.n_members

    @n.setter
    def n(self, value: int | None) -> None:
        self.n_members = value

    @property
    def index(self) -> None | Feature:
        """The feature configured to act as index.

        For `DataFrame` / `AnnData` schemas, validates row indices during curation.
        For record frame schemas, the index feature must have `dtype=str`; see
        :class:`~lamindb.Record`. The index feature automatically targets
        :attr:`~lamindb.Record.name` (equivalent to `field="name"` for that
        feature). The schema must be saved before assigning
        `schema.index` (pass `index` to the constructor for unsaved schemas).
        Assignment only sets or clears the index marker; it does not add or remove
        schema members. On :meth:`~lamindb.Schema.save`, record frames migrate row
        keys between :attr:`~lamindb.Record.name` and the link table when the index
        changes. If both differ for a data record, you are prompted to keep `Record.name` or
        the feature values; pass `index_name_conflict="keep_name"` or
        `"keep_feature"` to :meth:`~lamindb.Schema.save` to skip the prompt.
        """
        if self._index_feature_uid is None:
            return None

        if hasattr(self, "_features"):
            _, features = self._features
            for feature in features:
                if feature.uid == self._index_feature_uid:
                    return feature

        from .feature import Feature

        if self._state.adding:
            return Feature.objects.using(self._state.db).get(
                uid=self._index_feature_uid
            )
        try:
            return self.features.get(uid=self._index_feature_uid)
        except Feature.DoesNotExist:
            # The uid can be set before the feature row exists, for example
            # after transfer="notes" copied the schema but not its members.
            return (
                Feature.objects.using(self._state.db)
                .filter(uid=self._index_feature_uid)
                .one_or_none()
            )

    @index.setter
    def index(self, value: None | Feature) -> None:
        assert self._state.adding is False, (
            "Cannot set index on unsaved schema, pass index to constructor instead."
        )
        self._index_feature_uid = None if value is None else value.uid

    @property
    def _index_feature_uid(self) -> None | str:
        """The uid of the index feature."""
        if self._aux is not None and "af" in self._aux and "3" in self._aux["af"]:
            return self._aux["af"]["3"]
        else:
            return None

    @_index_feature_uid.setter
    def _index_feature_uid(self, value: str | None) -> None:
        self._aux = self._aux or {}
        if value is None:
            self._aux.get("af", {}).pop("3")
        else:
            self._aux.setdefault("af", {})["3"] = value

    @property
    def slots(self) -> dict[str, Schema]:
        """Slots.

        Examples:

            ::

                # define composite schema
                anndata_schema = ln.Schema(
                    name="mini_immuno_anndata_schema",
                    otype="AnnData",
                    slots={"obs": obs_schema, "var": var_schema},
                ).save()

                # access slots
                anndata_schema.slots
                #> {'obs': <Schema: obs_schema>, 'var': <Schema: var_schema>}
        """
        if hasattr(self, "_slots"):
            return self._slots
        self._slots = {
            link.slot: link.component
            for link in self.components.through.objects.using(self._state.db).filter(
                composite_id=self.id
            )
        }
        return self._slots

    @property
    def formats(self) -> FormatConstraints:
        """Format-specific constraints.

        Currently supports `zarr`. Constraints are not part of the schema hash.

        Example::

            schema.formats.zarr = {
                "zarr_format": 3,
                "multiscales": {"scale": 2},
            }
            schema.save()
        """
        return FormatConstraints(self)

    @property
    def optionals(self) -> SchemaOptionals:
        """Manage optional features.

        Example:

            ::

                # a schema with optional "sample_name"
                schema_optional_sample_name = ln.Schema(
                    features=[
                        ln.Feature(name="sample_id", dtype=str).save(),  # required
                        ln.Feature(name="sample_name", dtype=str).save().with_config(optional=True),  # optional
                    ],
                ).save()

                # raise ValidationError since `sample_id` is required
                ln.curators.DataFrameCurator(
                    pd.DataFrame(
                        {
                        "sample_name": ["Sample 1", "Sample 2"],
                        }
                    ),
                    schema=schema_optional_sample_name).validate()
                )

                # passes because an optional column is missing
                ln.curators.DataFrameCurator(
                    pd.DataFrame(
                        {
                        "sample_id": ["sample1", "sample2"],
                        }
                    ),
                    schema=schema_optional_sample_name).validate()
                )
        """
        return SchemaOptionals(self)

    @staticmethod
    def _normalize_feature_input(features: Feature | list[Feature]) -> list[Feature]:
        if not isinstance(features, list):
            features = [features]
        if not all(isinstance(feature, Feature) for feature in features):
            raise TypeError("features must be a Feature or list of Feature records!")
        return features

    def add(self, features: Feature | list[Feature], optional: bool = True) -> None:
        """Add one or multiple features to the schema.

        Args:
            features: The feature or list of features to add.
            optional: Whether the feature to be added is optional.
        """
        if not optional:
            raise NotImplementedError(
                "Passing optional=False is currently not supported for `Schema.add()`: "
                "this could invalidate many artifacts and records, especially if a feature is not nullable."
            )
        normalized_features = self._normalize_feature_input(features)
        self.features.add(*normalized_features)
        if self.minimal_set is not False:
            self.optionals.add(normalized_features)
        self.save(print_hash_mutation_warning=False)

    def remove(self, features: Feature | list[Feature]) -> None:
        """Remove one or multiple features from the schema."""
        normalized_features = self._normalize_feature_input(features)
        if self.maximal_set is True:
            raise NotImplementedError(
                "Removing features from a schema with `maximal_set=True` is currently not supported: "
                "this could invalidate many artifacts."
            )
        self.features.remove(*normalized_features)
        self.save(print_hash_mutation_warning=False)

    @deprecated("add")
    def add_optional_features(self, features: list[Feature]) -> None:
        """Add optional features to the schema."""
        self.add(features, optional=True)

    @deprecated("remove")
    def remove_optional_features(self, features: list[Feature]) -> None:
        """Remove optional features from the schema."""
        self.remove(features)

    @class_and_instance_method
    def describe(
        cls_or_self,
        return_str: bool = False,
        include: None | Literal["comments", "hidden"] = None,
        n_max_features: int | None = None,
    ) -> None | str:
        """Describe schema.

        Args:
            return_str: Return a string instead of printing.
            include: Pass `"hidden"` to list features omitted by default.
                Same idea as `to_dataframe(include=...)`: the extra content
                stays out of the default view until requested.

        Feature rows follow `_aux["af"]["2"]` when that list is present, and omit
        uids in `_aux["af"]["4"]` unless `include="hidden"`. The index feature
        stays visible. The feature header notes how many features are hidden.
        Neither list is applied to any other display.
        """
        if isinstance(cls_or_self, type):
            return type(cls_or_self).describe(
                cls_or_self,
                return_str=return_str,
            )  # type: ignore
        if cls_or_self.pk is None:
            raise ValueError("Schema must be saved before describing")
        show_hidden = include == "hidden"
        tree = describe_schema(cls_or_self, include="hidden" if show_hidden else None)
        for slot, schema in cls_or_self.slots.items():
            tree.add(
                describe_schema(
                    schema, slot=slot, include="hidden" if show_hidden else None
                )
            )
        return format_rich_tree(tree, return_str=return_str)


def get_type_str(dtype: str | None) -> str | None:
    if dtype is not None:
        type_str = dtype.__name__ if not isinstance(dtype, str) else dtype  # type: ignore
    else:
        type_str = None
    return type_str


def external_slot_schema(schema: Schema | None) -> Schema | None:
    """Return the `__external__` slot schema, if this schema defines one."""
    if schema is None:
        return None
    return schema.slots.get(EXTERNAL_SLOT)


def is_external_only_schema(schema: Schema) -> bool:
    """True when the schema validates external metadata and no dataset content.

    That is: no members, no `itype`, and the only slot is `__external__`.
    `otype` is ignored so the schema can apply to any artifact.
    """
    if schema.itype is not None:
        return False
    if set(schema.slots) != {EXTERNAL_SLOT}:
        return False
    return not schema.n_members


def is_flat_feature_schema(schema: Schema) -> bool:
    """True when the schema names concrete features and has no slots.

    On an unstructured artifact this is the external schema, so `Artifact()`
    has to validate `features`. On a typed or tabular artifact it describes
    dataset content, which only a `from_*` constructor validates.
    """
    if schema.slots:
        return False
    return bool(schema.n_members)


def schema_requires_content_curator(schema: Schema) -> bool:
    """True when `Artifact()` would skip dataset-content validation.

    External-only schemas are validated separately. A flat schema with no
    members and no `otype` is a suffix or itype constraint and stays
    attachable. A schema with an `otype` or with content slots has to go
    through the matching `from_*` constructor. Flat feature schemas
    (`otype` is `None`) are handled separately.
    """
    if is_external_only_schema(schema):
        return False
    if schema.slots:
        return True
    if schema.otype is not None:
        return True
    return False


def validate_schema_suffix(suffix: str | None) -> str | None:
    if suffix is None:
        return None
    canonical_suffix = CanonicalSuffix.from_path(PurePosixPath(f"file{suffix}"))
    if canonical_suffix != suffix:
        raise FieldValidationError(
            f"Invalid suffix '{suffix}'. Please pass a canonical suffix: https://docs.lamin.ai/lamindb.base.types"
        )
    return suffix


def _get_related_name(self: Schema) -> str | None:
    related_models = dict_related_model_to_related_name(self, instance=self._state.db)
    if self.itype:
        related_name = related_models.get(
            parse_cat_dtype(self.itype, is_itype=True)["registry_str"]
        )
        return related_name
    return None


class SchemaFeature(BaseSQLRecord, IsLink):
    id: int = models.BigAutoField(primary_key=True)
    schema: Schema = ForeignKey(Schema, CASCADE, related_name="links_feature")
    feature: Feature = ForeignKey(Feature, PROTECT, related_name="links_schema")

    class Meta:
        app_label = "lamindb"
        unique_together = ("schema", "feature")


class ArtifactSchema(BaseSQLRecord, IsLink, TracksRun):
    id: int = models.BigAutoField(primary_key=True)
    artifact: Artifact = ForeignKey("Artifact", CASCADE, related_name="_links_schema")
    schema: Schema = ForeignKey(Schema, PROTECT, related_name="_links_artifact")
    slot: str | None = CharField(null=True)
    feature_ref_is_semantic: bool | None = BooleanField(null=True)

    class Meta:
        app_label = "lamindb"
        unique_together = (("artifact", "slot", "schema"), ("artifact", "slot"))


class SchemaComponent(BaseSQLRecord, IsLink, TracksRun):
    id: int = models.BigAutoField(primary_key=True)
    composite: Schema = ForeignKey(Schema, CASCADE, related_name="links_component")
    component: Schema = ForeignKey(Schema, PROTECT, related_name="links_composite")
    slot: str | None = CharField(null=True)

    class Meta:
        app_label = "lamindb"
        unique_together = (("composite", "slot", "component"), ("composite", "slot"))


Schema._get_related_name = _get_related_name
