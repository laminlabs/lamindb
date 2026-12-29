from __future__ import annotations

import os
import subprocess
import sys
from typing import TYPE_CHECKING, Literal, overload

from django.db import models
from django.db.models import (
    CASCADE,
    PROTECT,
    Q,
)
from lamindb_setup import _check_instance_setup, logger
from lamindb_setup import settings as setup_settings

from lamindb.base.fields import (
    BooleanField,
    CharField,
    DateTimeField,
    ForeignKey,
    TextField,
)
from lamindb.base.users import current_user_id
from lamindb.base.utils import strict_classmethod

from ..base.types import RUN_CODE_TO_STATUS, RUN_STATUS_TO_CODE
from ..base.uids import base62_16
from .can_curate import CanCurate
from .query_set import BasicQuerySet, QuerySet
from .sqlrecord import BaseSQLRecord, Branch, IsLink, Space, SQLRecord

if TYPE_CHECKING:
    from datetime import datetime

    from lamindb.base.types import RunStatus

    from ._feature_manager import FeatureManager
    from .artifact import Artifact
    from .block import RecordBlock, RunBlock
    from .collection import Collection
    from .feature import Feature, JsonValue
    from .project import Project
    from .query_manager import RelatedManager
    from .record import Record
    from .transform import Transform
    from .ulabel import ULabel


_TRACKING_READY: bool | None = None


def current_run() -> Run | None:
    global _TRACKING_READY

    if not _TRACKING_READY:
        _TRACKING_READY = _check_instance_setup()
    if _TRACKING_READY:
        import lamindb

        # also see get_run() in core._data
        run = lamindb.core._functions.get_current_tracked_run()
        if run is None:
            run = lamindb.context.run
        return run
    else:
        return None


class TracksRun(models.Model):
    """Base class tracking latest run, creating user, and `created_at` timestamp."""

    class Meta:
        abstract = True

    created_at: datetime = DateTimeField(
        editable=False, db_default=models.functions.Now(), db_index=True
    )
    """Time of creation of record."""
    created_by: User = ForeignKey(
        "lamindb.User",
        PROTECT,
        editable=False,
        default=current_user_id,
        related_name="+",
    )
    """Creator of record."""
    run: Run | None = ForeignKey(
        "lamindb.Run", PROTECT, null=True, default=current_run, related_name="+"
    )
    """Run that created record."""


class TracksUpdates(models.Model):
    """Base class tracking previous runs and `updated_at` timestamp."""

    class Meta:
        abstract = True

    updated_at: datetime = DateTimeField(
        editable=False, db_default=models.functions.Now(), db_index=True
    )
    """Time of last update to record."""


class User(BaseSQLRecord, CanCurate):
    """Users.

    Every :class:`~lamindb.models.SQLRecord` has a `created_by` field that links to the creating user.

    This registry is automatically populated with user identities from LaminHub in case the user authenticates.

    Examples
    --------

    Get a user by handle::

        user = ln.User.get(handle="testuser1")
    """

    class Meta:
        app_label = "lamindb"

    _name_field: str = "handle"

    id: int = models.AutoField(primary_key=True)
    """Internal id, valid only in one DB instance."""
    uid: str = CharField(editable=False, unique=True, db_index=True, max_length=8)
    """Universal id, valid across DB instances."""
    handle: str = CharField(max_length=30, unique=True, db_index=True)
    """User handle, valid across DB instances (required)."""
    name: str | None = CharField(max_length=150, db_index=True, null=True)
    """Full name (optional)."""  # has to match hub specification, where it's also optional
    linked_in_records: RelatedManager[Record] = models.ManyToManyField(
        "Record", through="RecordUser", related_name="linked_users"
    )
    """This user is linked in these records as a value."""
    artifacts: RelatedManager[Artifact] = models.ManyToManyField(
        "Artifact",
        through="ArtifactUser",
        through_fields=("user", "artifact"),
        related_name="users",
    )
    """Artifacts annotated with this user."""
    created_artifacts: RelatedManager[Artifact]
    """Artifacts created by user."""
    created_transforms: RelatedManager[Transform]
    """Transforms created by user."""
    created_runs: RelatedManager[Run]
    """Runs created by user."""
    projects: RelatedManager[Project]
    """Projects this user is linked to (e.g. as member) ← :attr:`~lamindb.ProjectUser.project`."""
    created_at: datetime = DateTimeField(
        editable=False, db_default=models.functions.Now(), db_index=True
    )
    """Time of creation of object."""
    updated_at: datetime = DateTimeField(
        editable=False, db_default=models.functions.Now(), db_index=True
    )
    """Time of last update to object."""

    @overload
    def __init__(
        self,
        uid: str,
        handle: str,
        name: str | None,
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
        super().__init__(*args, **kwargs)


class Run(SQLRecord, TracksUpdates):
    """Runs of transforms such as the executions of a script.

    Args:
        transform: :class:`~lamindb.Transform` A data transformation object.
        name: `str | None = None` A name.
        description: `str | None = None` An optional description.
        entrypoint: `str | None = None` The entrypoint of the transform, e.g. a function name or CLI entry point.
        params: `dict | None = None` A dictionary of parameters.
        extra_data: `dict | None = None` Extra data in JSON format, not validated as features.
        status: `Literal["scheduled", "started"] = "scheduled"` Run status at creation.
            The `started_at` timestamp is populated via database default upon creation,
            even if status is `"scheduled"`.
        initiated_by_run: `Run | None = None` The `run` that triggers this `run`.
        reference: `str | None = None` For instance, an external ID or URL.
        reference_type: `str | None = None` For instance, `redun_id`, `nextflow_id` or `url`.
        plan: `Artifact | None = None` The (agent) plan for this run.
        branch: `Branch | None = None` A branch. If `None`, uses the current branch.
        space: `Space | None = None` A space. If `None`, uses the current space.

    See Also:
        :func:`~lamindb.track`
            Globally track a script or notebook run.
        :func:`~lamindb.flow`
            Track a function execution with this decorator.

    Examples
    --------

    Track a global run of a notebook or script::

        ln.track()
        ln.context.run  # global run object

    You can pass parameters to `Run(transform, params=params)` or add them later::

        run.params = {
            "learning_rate": 0.01,
            "input_dir": "s3://my-bucket/mydataset",
            "downsample": True,
            "preprocess_params": {
                "normalization_type": "cool",
                "subset_highlyvariable": True,
            },
        }
        run.save()

    In contrast to `.params`, features are indexed in the `Feature` registry and can reference relational categorical values.
    If you want to link feature values, use::

        run.features.set_values({
            "experiment": "My experiment 1",
        })

    Read more: :ref:`track-run-parameters`.

    Manually create a run object::

        ln.Transform(key="Cell Ranger", version="7.2.0", kind="pipeline").save()
        transform = ln.Transform.get(key="Cell Ranger", version="7.2.0")
        run = ln.Run(transform)

    """

    class Meta:
        app_label = "lamindb"

    _name_field: str = "started_at"

    id: int = models.BigAutoField(primary_key=True)
    """Internal id, valid only in one DB instance."""
    # default uid was changed from base62_20 to base62_16 in 1.6.0
    uid: str = CharField(
        editable=False, unique=True, db_index=True, max_length=20, default=base62_16
    )
    """Universal id, valid across DB instances."""
    name: str | None = CharField(max_length=150, null=True, db_index=True)
    """An optional name for this run."""
    description: str | None = TextField(null=True)
    """An optional description for this run."""
    transform: Transform = ForeignKey("Transform", CASCADE, related_name="runs")
    """The transform that is being run ← :attr:`~lamindb.Transform.runs`."""
    entrypoint: str | None = CharField(max_length=255, null=True, db_index=True)
    """The entrypoint of the transform.

    This could be a function name or the entry point of a CLI or workflow manager.
    """
    started_at: datetime = DateTimeField(
        editable=False, db_default=models.functions.Now(), db_index=True
    )
    """The time this run started."""
    finished_at: datetime | None = DateTimeField(db_index=True, null=True, default=None)
    """The time this run finished or aborted."""
    # we don't want to make below a OneToOne because there could be the same trivial report
    # generated for many different runs
    report: Artifact | None = ForeignKey(
        "Artifact", PROTECT, null=True, related_name="_report_of", default=None
    )
    """The report of this run such as an `.html` or `.txt` file."""
    environment: Artifact | None = ForeignKey(
        "Artifact", PROTECT, null=True, related_name="_environment_of", default=None
    )
    """The computational environment for this run.

    For instance, `Dockerfile`, `docker image`, `requirements.txt`, `environment.yml`, etc.
    """
    plan: Artifact | None = ForeignKey(
        "Artifact", PROTECT, null=True, related_name="_plan_for_runs", default=None
    )
    """The (agent) plan for this run.

    Also see: :attr:`~lamindb.Run.initiated_by_run`.
    """
    input_records: RelatedManager[Record]
    """The collections serving as input for this run ← :attr:`~lamindb.Record.input_of_runs`."""
    output_records: RelatedManager[Record]
    """The collections created in this run ← :attr:`~lamindb.Record.run`."""
    output_record_blocks: RelatedManager[RecordBlock]
    """Exact note versions created in this run ← :attr:`~lamindb.RecordBlock.run`."""
    input_artifacts: RelatedManager[Artifact]
    """The artifacts serving as input for this run ← :attr:`~lamindb.Artifact.input_of_runs`.
    """
    output_artifacts: RelatedManager[Artifact]
    """The artifacts created in this run ← :attr:`~lamindb.Artifact.run`.

    This does **not** include recreated artifacts, which are tracked via :attr:`~lamindb.Run.recreated_artifacts`.

    If you want to query created + recreated artifacts, use :meth:`~lamindb.Run.query_output_artifacts` instead.
    """
    recreated_artifacts: RelatedManager[Artifact]
    """The output artifacts that were recreated by this run ← :attr:`~lamindb.Artifact.recreating_runs`.

    Artifacts are *recreated* when registering the same content resolves to an existing artifact.
    """
    input_collections: RelatedManager[Collection]
    """The collections serving as input for this run ← :attr:`~lamindb.Collection.input_of_runs`."""
    output_collections: RelatedManager[Collection]
    """The collections created in this run ← :attr:`~lamindb.Collection.run`."""
    recreated_collections: RelatedManager[Collection]
    """The output collections that were recreated by this run ← :attr:`~lamindb.Collection.recreating_runs`.

    Collections are *recreated* when registering the same content resolves to an existing collection.
    """
    output_transforms: RelatedManager[Transform]
    """The transforms created in this run ← :attr:`~lamindb.Transform.run`."""
    params: dict | None = models.JSONField(null=True)
    """Parameters (plain JSON values)."""
    extra_data: dict | None = models.JSONField(null=True)
    """Extra data in JSON format, not validated as features."""
    json_values: RelatedManager[JsonValue] = models.ManyToManyField(
        "JsonValue", through="RunJsonValue", related_name="runs"
    )
    """Feature-indexed JSON values ← :attr:`~lamindb.JsonValue.runs`."""
    reference: str | None = CharField(max_length=255, db_index=True, null=True)
    """A reference like a URL or an external ID such as from a workflow manager."""
    reference_type: str | None = CharField(max_length=25, db_index=True, null=True)
    """The type of the `reference` such as a workflow manager execution ID."""
    cli_args: str | None = CharField(max_length=1024, null=True, default=None)
    """CLI arguments if the run was invoked from the command line."""
    created_at: datetime = DateTimeField(
        editable=False, db_default=models.functions.Now(), db_index=True
    )
    """The time of creation of this run."""
    created_by: User = ForeignKey(
        "User", CASCADE, default=current_user_id, related_name="created_runs"
    )
    """The creator of this run ← :attr:`~lamindb.User.created_runs`."""
    ulabels: RelatedManager[ULabel] = models.ManyToManyField(
        "ULabel", through="RunULabel", related_name="runs"
    )
    """The ulabels annotating this run ← :attr:`~lamindb.ULabel.runs`."""
    initiated_by_run: Run | None = ForeignKey(
        "Run", CASCADE, null=True, related_name="initiated_runs", default=None
    )
    """The run that initiated this run ← :attr:`~lamindb.Run.initiated_runs`."""
    initiated_runs: RelatedManager[Run]
    """The runs that were initiated by this run."""
    projects: RelatedManager[Project]
    """The projects annotating this run ← :attr:`~lamindb.Project.runs`."""
    ablocks: RelatedManager[RunBlock]
    """Attached blocks ← :attr:`~lamindb.RunBlock.run`."""
    records: RelatedManager[Record]
    """The records annotating this run ← :attr:`~lamindb.Record.runs`."""
    linked_in_records: RelatedManager[Record] = models.ManyToManyField(
        "Record", through="RecordRun", related_name="linked_runs"
    )
    """This run is linked in these records as a value ← :attr:`~lamindb.Record.linked_runs`."""
    artifacts: RelatedManager[Artifact] = models.ManyToManyField(
        "Artifact", through="ArtifactRun", related_name="runs"
    )
    """The artifacts annotated by this run ← :attr:`~lamindb.Artifact.runs`."""
    linked_artifacts: RelatedManager[Artifact] = models.ManyToManyField(
        "Artifact",
        through="RunArtifact",
        related_name="linked_by_runs",
    )
    """The artifacts linked by this run through the run's features ← :attr:`~lamindb.RunArtifact.artifact`."""
    _is_consecutive: bool | None = BooleanField(null=True)
    """Indicates whether code was consecutively executed. Is relevant for notebooks."""
    _status_code: int = models.SmallIntegerField(
        default=-3,
        db_default=-3,
        db_index=True,
    )
    """Status code of the run. See the status property for mapping to string."""

    @overload
    def __init__(
        self,
        transform: Transform,
        name: str | None = None,
        description: str | None = None,
        entrypoint: str | None = None,
        params: dict | None = None,
        extra_data: dict | None = None,
        status: Literal["scheduled", "started"] = "scheduled",
        initiated_by_run: Run | None = None,
        reference: str | None = None,
        reference_type: str | None = None,
        plan: Artifact | None = None,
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
        # now we proceed with the user-facing constructor
        if len(args) > 1:
            raise ValueError("Only one non-keyword arg allowed: transform")
        transform: Transform = None
        if "transform" in kwargs or len(args) == 1:
            transform = kwargs.pop("transform") if len(args) == 0 else args[0]
        name: str | None = kwargs.pop("name", None)
        description: str | None = kwargs.pop("description", None)
        entrypoint: str | None = kwargs.pop("entrypoint", None)
        params: dict | None = kwargs.pop("params", None)
        extra_data: dict | None = kwargs.pop("extra_data", None)
        reference: str | None = kwargs.pop("reference", None)
        reference_type: str | None = kwargs.pop("reference_type", None)
        initiated_by_run: Run | None = kwargs.pop("initiated_by_run", None)
        report: Artifact | None = kwargs.pop("report", None)
        plan: Artifact | None = kwargs.pop("plan", None)
        status: Literal["scheduled", "started"] = kwargs.pop("status", "scheduled")
        if transform is None:
            raise TypeError("Pass transform parameter")
        if transform._state.adding:
            raise ValueError("Please save transform record before creating a run")
        if status not in {"scheduled", "started"}:
            raise ValueError(
                f"status must be 'scheduled' or 'started', but you passed: {status!r}."
            )
        if not len(kwargs) == 0:
            raise ValueError(
                f"Only transform, name, description, params, extra_data, reference, reference_type, initiated_by_run, plan, status can be passed, but you passed: {kwargs}"
            )
        # started_at is set on insert by the database (db_default=Now()), independent
        # of status. Mark completion with _status_code = 0 alongside finished_at.
        super().__init__(  # type: ignore
            transform=transform,
            name=name,
            description=description,
            entrypoint=entrypoint,
            params=params,
            extra_data=extra_data,
            reference=reference,
            reference_type=reference_type,
            initiated_by_run=initiated_by_run,
            report=report,
            plan=plan,
            _status_code=RUN_STATUS_TO_CODE[status],
        )

    @property
    def status(self) -> RunStatus:
        """Run status.

        Get the status of the run:

        ===========  =====  ===========================
        status       code   description
        ===========  =====  ===========================
        `scheduled`  -3     The run is scheduled.
        `restarted`  -2     The run was restarted.
        `started`    -1     The run has started.
        `completed`  0      The run completed successfully.
        `errored`    1      The run ended with an error.
        `aborted`    2      The run was aborted.
        ===========  =====  ===========================

        The database stores the run status as an integer code in field `_status_code`.

        Example:

            See the status of a run::

                run.status
                #> 'completed'

            Query by status::

                ln.Run.filter(status="completed").to_dataframe()

        """
        return RUN_CODE_TO_STATUS[self._status_code]

    @property
    def features(self) -> FeatureManager:
        """Manage annotations with features.

        For examples, see :class:`~lamindb.Run`.
        """
        from ._feature_manager import FeatureManager

        return FeatureManager(self)

    def query_output_artifacts(
        self, include_recreated: bool = True
    ) -> QuerySet[Artifact]:
        """Query output artifacts including recreated ones.

        This runs the following query under the hood::

            ln.Artifact.filter(ln.Q(run=self) | ln.Q(recreating_runs=self)).distinct()

        Args:
            include_recreated: If `True`, return both originally created
                and recreated artifacts. If `False`, return only originally
                created artifacts.

        Returns:
            A queryset of :class:`~lamindb.Artifact` objects.

        See Also:
            :attr:`~lamindb.Run.output_artifacts`
                `QuerySet` of originally created artifacts.
            :attr:`~lamindb.Run.recreated_artifacts`
                `QuerySet` of recreated artifacts.
        """
        if not include_recreated:
            return self.output_artifacts.all()
        else:
            return self.output_artifacts.model.filter(
                Q(run=self) | Q(recreating_runs=self)
            ).distinct()

    @strict_classmethod
    def filter(
        cls: type[Run],
        *queries,
        **expressions,
    ) -> QuerySet:
        """Query a set of artifacts.

        Args:
            *queries: `Q` expressions.
            **expressions: Params, fields, and values passed via the Django query syntax.

        See Also:
            - Guide: :doc:`docs:query-search`

        Examples:

            Query by fields::

                ln.Run.filter(key="examples/my_file.parquet")

            Query by params::

                ln.Run.filter(hyperparam_x=100)
        """
        # from Registry metaclass
        return type(cls).filter(cls, *queries, **expressions)


def _permanent_delete_runs(runs: Run | QuerySet) -> None:
    """Execute bulk DELETE on runs and spawn artifact cleanup. Used by QuerySet and single-run paths."""
    if isinstance(runs, Run):
        db = runs._state.db or "default"
        first_run_uid = runs.uid
        artifact_ids = []
        if runs.environment_id:
            artifact_ids.append(runs.environment_id)
        if runs.report_id:
            artifact_ids.append(runs.report_id)
        super(BaseSQLRecord, runs).delete()
    else:
        db = runs.db or "default"
        rows = list(runs.values_list("uid", "report_id", "environment_id"))
        if rows:
            first_run_uid = rows[0][0]
        else:
            return
        artifact_ids = list({aid for r in rows for aid in r[1:3] if aid is not None})
        super(BasicQuerySet, runs).delete()
    if artifact_ids:
        ids_str = ",".join(map(str, artifact_ids))
        instance = db if db not in (None, "default") else setup_settings.instance.slug
        # spawn background subprocess to delete orphaned report/env artifacts
        cmd: list[str] = [
            sys.executable,
            "-m",
            "lamindb.models._run_cleanup",
            "--instance",
            instance,
            "--ids",
            ids_str,
            "--run-uid",
            first_run_uid,
        ]
        proc = subprocess.Popen(
            cmd,
            start_new_session=True,
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
            env=os.environ,
        )
        log_path = setup_settings.cache_dir / f"run_cleanup_logs_{first_run_uid}.txt"
        logger.important(
            f"spawned run cleanup subprocess (pid={proc.pid}): {log_path}\n  {' '.join(cmd)}"
        )


class RunJsonValue(BaseSQLRecord, IsLink):
    id: int = models.BigAutoField(primary_key=True)
    run: Run = ForeignKey(Run, CASCADE, related_name="links_jsonvalue")
    # we follow the lower() case convention rather than snake case for link models
    jsonvalue: JsonValue = ForeignKey("JsonValue", PROTECT, related_name="links_run")
    created_at: datetime = DateTimeField(
        editable=False, db_default=models.functions.Now(), db_index=True
    )
    """Time of creation of record."""
    created_by: User = ForeignKey(
        "lamindb.User", PROTECT, default=current_user_id, related_name="+"
    )
    """Creator of record."""

    class Meta:
        app_label = "lamindb"
        unique_together = ("run", "jsonvalue")


# for storing artifact-like values in runs
# compare RunRecord as opposed to RecordRun
class RunArtifact(BaseSQLRecord, IsLink):
    id: int = models.BigAutoField(primary_key=True)
    run: Run = ForeignKey(Run, CASCADE, related_name="values_artifact")
    artifact: Artifact = ForeignKey("Artifact", PROTECT, related_name="links_in_run")
    feature: Feature | None = ForeignKey(
        "Feature", PROTECT, null=True, related_name="links_runartifact", default=None
    )

    class Meta:
        app_label = "lamindb"
        constraints = [
            models.UniqueConstraint(
                fields=["run", "artifact", "feature"],
                condition=models.Q(feature__isnull=False),
                name="unique_runartifact",
            ),
            models.UniqueConstraint(
                fields=["run", "artifact"],
                condition=models.Q(feature__isnull=True),
                name="unique_runartifact_null_feature",
            ),
        ]
