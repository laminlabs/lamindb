"""Data management for traceable, multimodal AI.

If you just want to *read* data from a LaminDB instance, use :class:`~lamindb.DB`::

   import lamindb as ln

   db = ln.DB("laminlabs/cellxgene")

To *write* data, connect to a writable instance in a development directory::

   lamin login
   cd myproject
   lamin connect --here account/myproject

You can create an instance at `lamin.ai <https://lamin.ai>`__ and invite collaborators.
If you prefer to work with a local database (no login required), run::

    mkdir myproject && cd myproject && lamin init

LaminDB will then auto-connect upon import and you can create & save objects like this::

   import lamindb as ln
   # → connected lamindb: account/instance

   ln.Artifact("./my_dataset.csv", key="datasets/my_dataset.csv").save()

Lineage
=======

Track inputs, outputs, parameters, and environments of scripts, notebooks, and workflows.
For tracking agents, see the CLI command `lamin track`.

.. autosummary::
   :toctree: .

   track
   finish
   flow
   step

Artifacts & collections
=======================

The central `Artifact` registry holds files, folders & arrays across any number of storage locations.
The `Collection` registry holds versioned collections of artifacts,
such as datasets sharded across many `parquet` files or `zarr` stores.

.. autosummary::
   :toctree: .

   Artifact
   Collection

All other registries link to `Artifact` to provide context for finding, querying, validating, and managing artifacts.
An **artifact-centric view** of these relationships looks like this:

.. image:: https://lamin-site-assets.s3.amazonaws.com/.lamindb/HMfWLa1rFkxcxQEN0002.svg
   :width: 800px

Transforms & runs
=================

Data transformations and their executions.

.. autosummary::
   :toctree: .

   Transform
   Run

Records and schema metadata
===========================

Manage flexible metadata records, e.g., for samples or donors, and create labels.

.. autosummary::
   :toctree: .

   Record
   ULabel

Define features & schemas to validate artifacts & records.

.. autosummary::
   :toctree: .

   Feature
   Schema

Operational metadata
====================

.. autosummary::
   :toctree: .

   Project
   Storage
   User
   Branch
   Space
   Reference

Utilities
=========

Connecting, viewing database content, accessing settings & run context.

.. autosummary::
   :toctree: .

   DB
   connect
   view
   save
   UPath
   settings
   context

Curators and integrations
=========================

.. autosummary::
   :toctree: .

   curators
   integrations

Developer API
=============

Examples and error library.

.. autosummary::
   :toctree: .

   examples
   errors

Base, core, and models library.

.. autosummary::
   :toctree: .

   base
   core
   models

Setting up a LaminDB instance and configuring your environment: :mod:`lamindb_setup`, also available as `lamindb.setup`.

.. toctree::
   :maxdepth: 1
   :hidden:

   lamindb_setup

"""

# ruff: noqa: I001
# denote a release candidate for 0.1.0 with 0.1rc1, 0.1a1, 0.1b1, etc.
__version__ = "2.13a1"
# Keep in sync with skills/lamindb/SKILL.md metadata.version. Reinstall with: uvx library-skills --skill lamindb
__skill_version__ = "1.3"

from lamindb_setup._check_setup import _check_instance_setup
from lamindb_setup._connect_instance import connect
from lamindb_setup.core.upath import UPath
import lamindb_setup as setup

from . import base, errors

_check_instance_setup(from_module="lamindb")

from .core._functions import flow, step, tracked
from .models._view import view
from .core._context import context
from .core._settings import settings
from .models import (
    Artifact,
    Collection,
    Feature,
    Project,
    Reference,
    Run,
    Schema,
    Storage,
    Transform,
    ULabel,
    User,
    Space,
    Branch,
    Record,
    DB,
)
from .models.save import save
from .base.types import UNSET, Unset
from . import core
from . import integrations
from . import curators
from . import examples

track = context._track
finish = context._finish
settings.__doc__ = """Global live settings (:class:`~lamindb.core.Settings`)."""
context.__doc__ = """Global run context (:class:`~lamindb.core.Context`)."""

from django.db.models import Q

__all__ = [
    # data lineage
    "track",
    "finish",
    "step",
    "flow",
    # registries
    "Artifact",
    "Storage",
    "Transform",
    "Run",
    "Feature",
    "ULabel",
    "Schema",
    "Record",
    "User",
    "Collection",
    "Project",
    "Space",
    "Branch",
    "Reference",
    # other
    "connect",
    "view",
    "save",
    "UPath",
    "settings",
    "context",
    "DB",
    # curators and integrations
    "curators",
    "integrations",
    # examples, errors, setup
    "examples",
    "errors",
    "setup",
    # low-level functionality
    "base",
    "core",
    "models",
]
