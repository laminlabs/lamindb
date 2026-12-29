import os
import subprocess
import sys
from pathlib import Path
from textwrap import dedent

import bionty as bt
import lamindb as ln
import pytest
from _dataset_fixtures import (  # noqa
    get_mini_csv,
)
from django.db import transaction
from django.db.models import prefetch_related_objects
from hypothesis import given, settings
from hypothesis import strategies as st
from lamindb.errors import ValidationError
from lamindb.models import LabelManager
from lamindb.models.artifact import add_labels
from lamindb_setup.errors import NoReadAccess


@pytest.fixture(scope="module")
def adata():
    adata = ln.examples.datasets.anndata_with_obs()
    # add another column
    adata.obs["cell_type_by_expert"] = adata.obs["cell_type"]
    adata.obs.loc["obs0", "cell_type_by_expert"] = "B cell"
    return adata


def test_labels_accessor_deprecated(get_mini_csv: Path):  # noqa: F811
    artifact = ln.Artifact(get_mini_csv, description="test")
    with pytest.warns(DeprecationWarning, match="instead of labels"):
        manager = artifact.labels
    assert manager._host is artifact


def test_labels_add(adata):
    label = ln.Record(name="Experiment 1")
    artifact = ln.Artifact.from_anndata(adata, description="test").save()
    experiment = ln.Feature(name="experiment", dtype=ln.Record)
    with pytest.raises(ValueError) as error:
        LabelManager(artifact).add("experiment_1", experiment)
    assert (
        error.exconly()
        == "ValueError: Please pass a record (a `SQLRecord` object), not a string, e.g.,"
        " via: label = ln.Record(name='experiment_1')"
    )
    with pytest.raises(ValidationError) as error:
        LabelManager(artifact).add(label, experiment)
    assert "not validated. If it looks correct: record.save()" in error.exconly()
    label.save()
    with pytest.raises(TypeError) as error:
        LabelManager(artifact).add(label, "experiment 1")
    with pytest.raises(ValidationError) as error:
        LabelManager(artifact).add(label, feature=experiment)
    assert (
        error.exconly()
        == "lamindb.errors.ValidationError: Feature not validated. If it looks"
        " correct: ln.Feature(name='experiment', type='cat[Record]').save()"
    )
    experiment.save()

    # try to pass list of length zero
    LabelManager(artifact).add([], feature=experiment)
    # now pass a single label
    LabelManager(artifact).add(label, feature=experiment)
    # check that the feature was updated with type = "Record"
    feature = ln.Feature.get(name="experiment")
    assert feature._dtype_str == "cat[Record]"
    with pytest.raises(TypeError):
        experiments = LabelManager(artifact).get("experiment")
    # check that the label is there, it's exactly one label with name "Experiment 1"
    experiments = LabelManager(artifact).get(experiment)
    assert experiments.one().name == "Experiment 1"

    # try adding the same label again, nothing should happen
    LabelManager(artifact).add(label, feature=experiment)
    # check that the label is there, it's exactly one label with name "Experiment 1"
    experiments = LabelManager(artifact).get(experiment)
    assert experiments.get().name == "Experiment 1"

    # running from_values to load validated label records under the hood
    experiment = ln.Feature(name="experiment_with_reg", dtype="cat[Record]").save()
    ln.Record(name="Experiment 2").save()
    LabelManager(artifact).add("Experiment 2", experiment)
    experiments = LabelManager(artifact).get(experiment)
    assert experiments.get().name == "Experiment 2"

    # now, try adding a new label
    project = ln.Record(name="project 1").save()
    ln.Feature(name="project", dtype=ln.Record).save()
    features = ln.Feature.lookup()
    LabelManager(artifact).add(project, feature=features.project)
    # check that the label is there, it's exactly one label with name "Experiment 1"
    projects = LabelManager(artifact).get(features.project)
    assert projects.get().name == "project 1"

    # test add_from
    adata2 = adata.copy()
    adata2.uns["mutated"] = True
    artifact2 = ln.Artifact(adata2, description="My new artifact").save()

    LabelManager(artifact2).add_from(artifact)
    experiments = LabelManager(artifact2).get(experiment)
    assert experiments.get().name == "Experiment 2"

    artifact2.delete(permanent=True)
    artifact.delete(permanent=True)
    ln.Schema.filter().delete(permanent=True)
    ln.Feature.filter().delete(permanent=True)
    ln.Record.filter().delete(permanent=True)


def test_labels_add_using_anndata(adata):
    organism = bt.Organism.from_source(name="mouse")
    cell_types = [bt.CellType(name=name) for name in adata.obs["cell_type"].unique()]
    ln.save(cell_types)
    inspector = bt.CellType.inspect(adata.obs["cell_type_by_expert"].unique())
    ln.save([bt.CellType(name=name) for name in inspector.non_validated])
    cell_types_from_expert = bt.CellType.from_values(
        adata.obs["cell_type_by_expert"].unique()
    )
    actual_tissues = [bt.Tissue(name=name) for name in adata.obs["tissue"].unique()]
    organoid = ln.Record(name="organoid")
    tissues = actual_tissues + [organoid]
    ln.save(tissues)

    # clean up DB state
    organism_feature = ln.Feature.filter(name="organism").one_or_none()
    if organism_feature is not None:
        organism_feature.delete(permanent=True)
    artifact = ln.Artifact.filter(description="Mini adata").one_or_none()
    if artifact is not None:
        artifact.delete(permanent=True, storage=True)
    ln.Schema.filter().delete(permanent=True)

    # try to construct without registering metadata features
    artifact = ln.Artifact.from_anndata(adata, description="Mini adata")
    if not artifact._state.adding:
        artifact.delete(permanent=True)  # make sure we get a fresh one
        artifact = ln.Artifact.from_anndata(adata, description="Mini adata")
    # add feature set without saving file
    feature_name_feature = ln.Feature(name="feature name", dtype="cat[Record]").save()
    schema = ln.Schema(features=[feature_name_feature])
    with pytest.raises(ValueError) as error:
        artifact.features._add_schema(schema, slot="random")
    assert (
        error.exconly()
        == "ValueError: Please save the artifact or collection before adding a feature"
        " set!"
    )

    # now register features we want to validate
    # (we are not interested in cell_type_id, here)
    ln.Feature(name="cell_type", dtype=bt.CellType).save()
    ln.Feature(name="disease", dtype=ln.Record).save()
    ln.Feature(name="cell_type_by_expert", dtype=bt.CellType).save()
    artifact = ln.Artifact.from_anndata(adata, description="Mini adata")
    ln.Feature(name="organism", dtype=bt.Organism).save()
    features = ln.Feature.lookup()
    with pytest.raises(ValueError) as error:
        LabelManager(artifact).add(organism, feature=features.organism)
    assert (
        error.exconly()
        == "ValueError: Please save the artifact/collection before adding a label!"
    )
    artifact.save()

    # now, we add organism and run checks
    features = ln.Feature.lookup()
    with pytest.raises(ln.errors.ValidationError):
        LabelManager(artifact).add(organism, feature=features.organism)
    organism.save()
    LabelManager(artifact).add(organism, feature=features.organism)
    organism_link = artifact.links_organism.first()
    assert organism_link.organism.name == "mouse"
    assert organism_link.feature.name == "organism"
    feature = ln.Feature.get(name="organism")
    assert feature._dtype_str == "cat[bionty.Organism]"

    # now we add cell types & tissues and run checks
    ln.Feature(name="cell_type", dtype=bt.CellType).save()
    ln.Feature(name="cell_type_by_expert", dtype=bt.CellType).save()
    add_labels(artifact, cell_types, feature=features.cell_type, from_curator=True)
    add_labels(
        artifact,
        cell_types_from_expert,
        feature=features.cell_type_by_expert,
        from_curator=True,
    )
    feature_tissue_simple = ln.Feature(name="tissue_simple", dtype=bt.Tissue).save()
    with pytest.raises(ValidationError) as err:
        add_labels(artifact, tissues, feature=feature_tissue_simple, from_curator=True)
    assert (
        err.exconly()
        == "lamindb.errors.ValidationError: Label type Record is not valid for Feature(name='tissue_simple', dtype='cat[bionty.Tissue]'), consider a feature with dtype='cat[bionty.Tissue|Record]'"
    )
    tissue = ln.Feature(name="tissue", dtype="cat[bionty.Tissue|Record]").save()
    add_labels(artifact, tissues, feature=tissue, from_curator=True)
    feature = ln.Feature.get(name="cell_type")
    assert feature._dtype_str == "cat[bionty.CellType]"
    feature = ln.Feature.get(name="cell_type_by_expert")
    assert feature._dtype_str == "cat[bionty.CellType]"
    feature = ln.Feature.get(name="tissue")
    assert feature._dtype_str == "cat[bionty.Tissue|Record]"
    diseases = [ln.Record(name=name) for name in adata.obs["disease"].unique()]
    ln.save(diseases)
    add_labels(artifact, diseases, feature=features.disease, from_curator=True)

    # now, let's add another feature to ext
    experiment_1 = ln.Record(name="experiment_1").save()
    ln.Feature(name="experiment", dtype=ln.Record).save()
    features = ln.Feature.lookup()
    LabelManager(artifact).add(experiment_1, feature=features.experiment)

    assert set(LabelManager(artifact).get(features.experiment).to_list("name")) == {
        "experiment_1"
    }
    assert set(LabelManager(artifact).get(features.disease).to_list("name")) == {
        "chronic kidney disease",
        "Alzheimer disease",
        "liver lymphoma",
        "cardiac ventricle disorder",
    }
    assert set(LabelManager(artifact).get(features.organism).to_list("name")) == {
        "mouse"
    }
    assert set(
        LabelManager(artifact).get(features.tissue)["bionty.Tissue"].to_list("name")
    ) == {
        "liver",
        "heart",
        "kidney",
        "brain",
    }
    assert set(
        LabelManager(artifact).get(features.tissue)["Record"].to_list("name")
    ) == {
        "organoid",
    }
    # currently, we can't stratify the two cases below
    assert set(LabelManager(artifact).get(features.cell_type).to_list("name")) == {
        "T cell",
        "my new cell type",
        "hepatocyte",
        "hematopoietic stem cell",
        "B cell",
    }
    assert set(LabelManager(artifact).get(features.cell_type, flat_names=True)) == {
        "T cell",
        "my new cell type",
        "hepatocyte",
        "hematopoietic stem cell",
        "B cell",
    }
    assert set(
        LabelManager(artifact).get(features.cell_type_by_expert).to_list("name")
    ) == {
        "T cell",
        "my new cell type",
        "hepatocyte",
        "hematopoietic stem cell",
        "B cell",
    }
    assert experiment_1 in artifact.records.all()

    # call describe
    artifact.describe()

    # clean up
    artifact.delete(permanent=True)
    bt.Gene.filter().delete(permanent=True)
    bt.Organism.filter().delete(permanent=True)
    ln.Schema.filter().delete(permanent=True)
    ln.Feature.filter().delete(permanent=True)
    bt.CellType.filter().delete(permanent=True)
    bt.Tissue.filter().delete(permanent=True)
    bt.Disease.filter().delete(permanent=True)
    ln.Record.filter().delete(permanent=True)


def test_labels_get(get_mini_csv: Path):  # noqa: F811
    artifact = ln.Artifact(get_mini_csv, description="test")
    # feature doesn't exist
    with pytest.raises(TypeError):
        LabelManager(artifact).get("x")  # type: ignore
    # no linked labels
    feature_name_feature = ln.Feature(name="feature name", dtype=ln.ULabel).save()
    schema = ln.Schema(features=[feature_name_feature]).save()
    artifact.save()
    # test for deprecated add_schema
    artifact.features._add_schema(schema, slot="random")
    assert artifact.schemas.first() == schema
    artifact.delete(permanent=True, storage=True)
    schema.delete(permanent=True)
    feature_name_feature.delete(permanent=True)


@pytest.fixture
def get_test_artifacts():
    with open("./default_storage_unit_core/test-inherit1", "w") as f:
        f.write("artifact1")
    with open("./default_storage_unit_core/test-inherit2", "w") as f:
        f.write("artifact2")
    artifact1 = ln.Artifact("./default_storage_unit_core/test-inherit1")
    artifact1.save()
    artifact2 = ln.Artifact("./default_storage_unit_core/test-inherit2")
    artifact2.save()
    yield artifact1, artifact2
    artifact1.delete(permanent=True, storage=True)
    artifact2.delete(permanent=True, storage=True)


def test_add_from(get_test_artifacts):
    artifact1, artifact2 = get_test_artifacts
    label_names = [f"Project {i}" for i in range(3)]
    records = [ln.Record(name=label_name) for label_name in label_names]
    ln.save(records)

    cell_line_names = [f"Cell line {i}" for i in range(3)]
    cell_lines = [bt.CellLine(name=name) for name in cell_line_names]
    ln.save(cell_lines)

    # pass a list of length 0
    LabelManager(artifact2).add([])
    # now actually pass the labels
    LabelManager(artifact2).add(records)
    # here test add without passing a feature
    LabelManager(artifact2).add(cell_lines)
    assert artifact2.cell_lines.count() == len(cell_lines)

    assert artifact1.records.exists() is False
    LabelManager(artifact1).add_from(artifact2)
    assert artifact1.records.count() == artifact2.records.count()
    assert artifact1.cell_lines.count() == artifact2.cell_lines.count()

    artifact2.cell_lines.remove(*cell_lines)
    artifact1.cell_lines.remove(*cell_lines)
    artifact2.records.remove(*records)
    artifact1.records.remove(*records)

    for record in records:
        record.delete(permanent=True)
    for cell_line in cell_lines:
        cell_line.delete(permanent=True)


def test_add_from_copies_links_in_order(get_test_artifacts):
    target, source = get_test_artifacts
    records = [ln.Record(name=f"add-from-{i}").save() for i in range(3)]
    features = [
        ln.Feature(name=f"add-from-{i}", dtype=list[ln.Record]).save() for i in range(2)
    ]
    links = st.lists(
        st.tuples(st.sampled_from([None, *features]), st.sampled_from(records)),
        unique=True,
    )

    def records_by_feature(artifact):
        grouped = {feature: [] for feature in [None, *features]}
        for link in artifact.links_record.order_by("id"):
            grouped[link.feature].append(link.record)
        return grouped

    @settings(max_examples=30, deadline=None, derandomize=True, database=None)
    @given(source_links=links, target_links=links)
    def check(source_links, target_links):
        for artifact, stored in [(source, source_links), (target, target_links)]:
            artifact.links_record.all().delete()
            for feature, record in stored:
                artifact.links_record.create(feature=feature, record=record)
        copied = records_by_feature(source)
        expected = {
            feature: kept + [r for r in copied[feature] if r not in kept]
            for feature, kept in records_by_feature(target).items()
        }
        for _ in range(2):
            LabelManager(target).add_from(source)
            assert records_by_feature(target) == expected

    check()

    source.links_record.all().delete()
    target.links_record.all().delete()
    for sqlrecord in [*features, *records]:
        sqlrecord.delete(permanent=True)


def test_add_from_collection(get_test_artifacts):
    artifact1, artifact2 = get_test_artifacts
    source = ln.Collection(artifact1, key="add-from-source").save()
    target = ln.Collection(artifact2, key="add-from-target").save()
    records = [ln.Record(name=name).save() for name in ["Read", "Capture", "Wash"]]
    steps = ln.Feature(name="steps", dtype=list[ln.Record]).save()
    stored = [records[2], records[0], records[1]]
    for record in stored:
        source.links_record.create(record=record, feature=steps)
    projects = [ln.Project(name=f"add-from-{i}").save() for i in range(3)]
    for project in projects[::-1]:
        source.links_project.create(project=project)
    transform = ln.Transform(key="add-from-transform").save()
    run = ln.Run(transform).save()
    source.recreating_runs.add(run)

    prefetch_related_objects([target], "records")
    LabelManager(target).add_from(source)
    assert set(target.records.all()) == set(records)
    assert [
        link.record for link in target.links_record.filter(feature=steps).order_by("id")
    ] == stored
    assert [link.project for link in target.links_project.order_by("id")] == projects[
        ::-1
    ]
    assert not target.recreating_runs.exists()

    source.delete(permanent=True)
    target.delete(permanent=True)
    for sqlrecord in [steps, run, transform, *projects, *records]:
        sqlrecord.delete(permanent=True)


def test_add_from_artifact_to_collection(get_test_artifacts):
    artifact1, source = get_test_artifacts
    target = ln.Collection(artifact1, key="add-from-target").save()
    ulabel = ln.ULabel(name="add-from-ulabel").save()
    feature = ln.Feature(name="add-from-ulabel", dtype=ln.ULabel).save()
    source.links_ulabel.create(ulabel=ulabel)
    source.links_ulabel.create(ulabel=ulabel, feature=feature)

    LabelManager(target).add_from(source)
    assert target.links_ulabel.get().feature == feature

    target.delete(permanent=True)
    source.links_ulabel.all().delete()
    for sqlrecord in [feature, ulabel]:
        sqlrecord.delete(permanent=True)


@pytest.mark.parametrize("unreadable", ["label", "feature"])
def test_add_from_unreadable_row(get_test_artifacts, unreadable, ccaplog):
    target, source = get_test_artifacts
    records = [ln.Record(name=f"add-from-{i}").save() for i in range(2)]
    ulabel = ln.ULabel(name="add-from-ulabel").save()
    feature = ln.Feature(name="add-from-records", dtype=list[ln.Record]).save()
    for record in records:
        source.links_record.create(record=record, feature=feature)
    source.links_ulabel.create(ulabel=ulabel)
    hidden = {"label": records[0], "feature": feature}[unreadable]
    with transaction.atomic():
        # the foreign keys of the links are only checked on commit
        type(hidden).objects.filter(id=hidden.id)._raw_delete("default")
        if unreadable == "label":
            LabelManager(target).add_from(source)
            assert target.records.get() == records[1]
            assert "did not copy 1 of 2 linked Record labels" in ccaplog.text
        else:
            with pytest.raises(NoReadAccess, match=rf"feature ids: {feature.id}\)"):
                LabelManager(target).add_from(source)
            assert not target.ulabels.exists()
        transaction.set_rollback(True)

    source.links_record.all().delete()
    source.links_ulabel.all().delete()
    for sqlrecord in [feature, ulabel, *records]:
        sqlrecord.delete(permanent=True)


def test_add_from_custom_module(tmp_path):
    """Runs in its own process because Django cannot unregister a model."""
    module = tmp_path / "custom_module"
    module.mkdir()
    (module / "__init__.py").touch()
    (module / "models.py").write_text(
        dedent(
            """
            from django.db import models
            from lamindb.base.fields import CharField, ForeignKey
            from lamindb.models import Artifact, BaseSQLRecord, Collection, Feature


            class Biosample(BaseSQLRecord):
                uid = CharField(unique=True, max_length=12)
                artifacts = models.ManyToManyField(Artifact, related_name="biosamples")


            class Donor(BaseSQLRecord):
                uid = CharField(unique=True, max_length=12)
                collections = models.ManyToManyField(
                    Collection, related_name="biosamples"
                )


            class Site(BaseSQLRecord):
                uid = CharField(unique=True, max_length=12)
                artifacts = models.ManyToManyField(
                    Artifact, through="ArtifactSite", related_name="sites"
                )


            class ArtifactSite(BaseSQLRecord):
                number = models.BigAutoField(primary_key=True)
                artifact = ForeignKey(Artifact, models.CASCADE, related_name="links_site")
                site = ForeignKey(Site, models.PROTECT, related_name="links_artifact")
                feature = ForeignKey(Feature, models.PROTECT, null=True, default=None)
                depth = models.IntegerField()

                class Meta:
                    constraints = [
                        models.UniqueConstraint(
                            fields=["artifact", "site"], name="one_link_per_site"
                        )
                    ]


            class Scan(BaseSQLRecord):
                uid = CharField(unique=True, max_length=12)
                artifact = ForeignKey(Artifact, models.CASCADE, related_name="scans")
            """
        )
    )
    script = tmp_path / "copy_labels.py"
    script.write_text(
        dedent(
            """
            import lamindb_setup as ln_setup

            ln_setup.init(storage="./storage", name="custom", modules="custom_module")

            import lamindb as ln
            from custom_module.models import ArtifactSite, Biosample, Donor, Scan, Site
            from django.db import IntegrityError, connection

            with connection.schema_editor() as editor:
                for model in [Biosample, Donor, Site, ArtifactSite, Scan]:
                    editor.create_model(model)

            source, target = [
                ln.Artifact(__file__, key=key, skip_hash_lookup=True).save()
                for key in ["source.py", "target.py"]
            ]
            biosamples = [Biosample(uid=uid) for uid in ["first", "second"]]
            for biosample in biosamples:
                biosample.save()
            for biosample in biosamples[::-1]:
                source.biosamples.add(biosample)
            scan = Scan(uid="scan", artifact=source)
            scan.save()

            ln.models.LabelManager(target).add_from(source)
            links = target.biosamples.through.objects.filter(artifact=target)
            copied = [link.biosample for link in links.order_by("id")]
            assert copied == biosamples[::-1]
            scan.refresh_from_db()
            assert scan.artifact == source

            Donor(uid="donor").save()
            collection = ln.Collection(target, key="collection").save()
            ln.models.LabelManager(collection).add_from(source)
            assert not collection.biosamples.exists()

            site = Site(uid="site")
            site.save()
            feature = ln.Feature(name="site", dtype=str).save()
            ArtifactSite(artifact=source, site=site, feature=feature, depth=3).save()
            link = ArtifactSite(artifact=target, site=site, depth=4)
            link.save()
            ln.models.LabelManager(target).add_from(source)
            assert target.links_site.get() == link

            link.delete()
            try:
                ln.models.LabelManager(target).add_from(source)
            except IntegrityError as error:
                assert "depth" in str(error)
            else:
                raise AssertionError("a link without its required depth was not reported")
            """
        )
    )
    env = os.environ | {
        "HOME": str(tmp_path / "home"),
        "LAMIN_SETTINGS_DIR": str(tmp_path / "settings"),
    }
    result = subprocess.run(
        [sys.executable, script], cwd=tmp_path, env=env, capture_output=True, text=True
    )
    assert result.returncode == 0, result.stderr
