import os
from pathlib import Path

import nbproject_test as test

import lamindb as ln

# sync-local-to-cloud writes to laminlabs/lamindb-dev as lamindb-dev-bot.
# The other notebooks in this directory run as testuser1.
_SYNC_NOTEBOOK = "sync-local-to-cloud.ipynb"


def _login_lamindb_dev_bot() -> None:
    api_key = os.environ.get("LAMIN_API_KEY_LAMINDB_DEV_BOT")
    if not api_key:
        raise RuntimeError(
            "Set LAMIN_API_KEY_LAMINDB_DEV_BOT to write to laminlabs/lamindb-dev"
        )
    ln.setup.login(api_key=api_key)
    handle = ln.setup.settings.user.handle
    if handle != "lamindb-dev-bot":
        raise RuntimeError(
            "LAMIN_API_KEY_LAMINDB_DEV_BOT authenticated as"
            f" {handle!r}, expected 'lamindb-dev-bot'"
        )


def test_notebooks():
    nbdir = Path(__file__).parent
    ln.setup.login("testuser1")
    for path in sorted(nbdir.glob("*.ipynb")):
        if path.name == _SYNC_NOTEBOOK:
            continue
        test.execute_notebooks(path, write=True)
    try:
        _login_lamindb_dev_bot()
        test.execute_notebooks(nbdir / _SYNC_NOTEBOOK, write=True)
    finally:
        ln.setup.login("testuser1")
