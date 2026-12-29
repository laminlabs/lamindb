import subprocess
import time
from contextlib import closing, contextmanager
from datetime import UTC, datetime
from pathlib import Path
from uuid import UUID, uuid4

import hubmodule.models as hm
import lamindb as ln
import psycopg
import pytest
from django.db import connection, transaction
from django.db.utils import IntegrityError, ProgrammingError
from hubmodule.sql_generators._consistency_enforcement import (
    uninstall_consistency_enforcement,
)
from hubmodule.sql_generators._dbwrite import uninstall_dbwrite
from jwt_utils import sign_jwt
from lamindb.models._lineage import track_run_inputs
from lamindb_setup.core.django import DBToken, db_token_manager

pgurl = "postgresql://postgres:pwd@0.0.0.0:5432/pgtest"  # admin db connection url


@contextmanager
def pg_connect(dsn: str):
    # Client-side binding accepts several statements in one string.
    # closing() still runs when commit() inside the connection context raises.
    with (
        closing(psycopg.connect(dsn, cursor_factory=psycopg.ClientCursor)) as conn,
        conn,
    ):
        yield conn


# TEMPORARY covers tables and other objects created in pg_temp.
_TEMP_OBJECT_STATEMENTS = (
    """
    CREATE TEMP TABLE access(
        id int,
        role varchar(20),
        type text
    )
    """,
    "CREATE FUNCTION pg_temp.hijack() RETURNS int LANGUAGE sql AS 'SELECT 1'",
    "CREATE TYPE pg_temp.hijack AS (id int)",
)


def _jwt_role_name() -> str:
    return f"{ln.setup.settings.instance._id.hex}_jwt"


def _set_jwt_temporary(enabled: bool) -> None:
    statement = psycopg.sql.SQL(
        "GRANT TEMPORARY ON DATABASE {} TO {}"
        if enabled
        else "REVOKE TEMPORARY ON DATABASE {} FROM {}"
    ).format(
        psycopg.sql.Identifier(psycopg.conninfo.conninfo_to_dict(pgurl)["dbname"]),
        psycopg.sql.Identifier(_jwt_role_name()),
    )
    with pg_connect(pgurl) as admin, admin.cursor() as cur:
        cur.execute(statement)


def _assert_no_temporary_objects(conn, cur) -> None:
    for statement in _TEMP_OBJECT_STATEMENTS:
        with pytest.raises(psycopg.errors.InsufficientPrivilege):
            cur.execute(statement)
        conn.rollback()


user_uuid = ln.setup.settings.user._uuid.hex
expiration = time.time() + 2000
# full collaborator token
token = sign_jwt(
    pgurl, {"account_id": user_uuid, "exp": expiration, "type": "collaborator"}
)
# read-only token
token_read = sign_jwt(
    pgurl, {"account_id": user_uuid, "exp": expiration, "type": "read-only"}
)
# init an instance of DBToken manually
db_token = DBToken({})
db_token._token = token
db_token._expiration = expiration

db_token_manager.set(db_token)


def test_token_expiration():
    # init connection.connection
    with connection.cursor() as cur:
        pass

    expired_token = sign_jwt(
        pgurl,
        {"account_id": user_uuid, "exp": time.time() - 1000, "type": "collaborator"},
    )
    # check that an expired token is invalid
    with (
        pytest.raises(psycopg.errors.RaiseException),
        connection.connection.cursor() as cur,
    ):
        cur.execute("SELECT set_token(%s);", (expired_token,))


def test_authentication():
    # just check that the token was setup
    with connection.cursor() as cur:
        cur.execute(
            "SELECT 1 in (SELECT id FROM public.check_access() WHERE role = 'read');"
        )
        result = cur.fetchall()[0][0]
    assert result
    # reused session keeps empty temp tables until set_token runs again
    with (
        pytest.raises(psycopg.errors.RaiseException) as exc,
        connection.connection.cursor() as cur,
    ):
        cur.execute("SELECT * FROM lamindb_ulabel;")
    assert "no access: this account has no permissions on this instance" in str(
        exc.value
    )
    # fresh session has no token yet
    with pg_connect(ln.setup.settings.instance.db) as conn, conn.cursor() as cur:
        # autocommit is off, so roll back the aborted transaction before the next command
        with pytest.raises(psycopg.errors.RaiseException) as exc:
            cur.execute("SELECT * FROM lamindb_ulabel;")
        assert "JWT is not set" in str(exc.value)
        conn.rollback()
        # Role is created without TEMPORARY, and PUBLIC no longer has it.
        _assert_no_temporary_objects(conn, cur)
        _set_jwt_temporary(True)
        try:
            # test that auth can't be hijacked
            with pytest.raises(psycopg.errors.RaiseException) as exc:
                cur.execute(
                    """
                    CREATE TEMP TABLE access(
                        id int,
                        role varchar(20),
                        type text
                    );
                    SELECT set_token(%s);
                    """,
                    (token,),
                )
            assert "JWT is not set" in str(exc.value)
            conn.rollback()
            # check that jwt user can't set arbitrary account_id manually
            with pytest.raises(psycopg.errors.RaiseException) as exc:
                cur.execute(
                    """
                    CREATE TEMP TABLE access(
                        id int,
                        role varchar(20),
                        type text
                    );
                    INSERT INTO access (id, role, type)
                    VALUES (1, 'admin', 'space');
                    SELECT * FROM check_access();
                    """
                )
            assert "JWT is not set" in str(exc.value)
            conn.rollback()
        finally:
            _set_jwt_temporary(False)
        _assert_no_temporary_objects(conn, cur)
    # check manual insert
    # Only a client-side cursor can pass parameters to several statements at once.
    with (
        pytest.raises(psycopg.errors.InsufficientPrivilege),
        psycopg.ClientCursor(connection.connection) as cur,
    ):
        cur.execute(
            """
            SELECT set_token(%s);
            INSERT INTO access (id, role, type)
            VALUES (1, 'admin', 'space');
            """,
            (token,),
        )
    # test access to the security schema
    with (
        pytest.raises(psycopg.errors.InsufficientPrivilege),
        connection.connection.cursor() as cur,
    ):
        cur.execute("SELECT security.get_secret('jwt_secret');")
    # second set_token in the same transaction replaces the first
    with psycopg.ClientCursor(connection.connection) as cur:
        cur.execute(
            "SELECT set_token(%s); SELECT set_token(%s); SELECT * FROM check_access()",
            (token, token_read),
        )
        # set_token() results come first; check_access() is the last result.
        cur.set_result(-1)
        result = cur.fetchall()
    assert len(result) == 1
    assert result[0] == (1, "read", "space")

    assert ln.base.users._user_has_write_access()


def test_select_without_db_token():
    # with db token can be read in the default space
    with connection.cursor() as cur:
        cur.execute("SELECT * FROM lamindb_record;")
        results = cur.fetchall()
    assert len(results) == 1
    # the same
    assert ln.Record.filter().count() == 1
    # errors if can't select
    ln.Record.get(1)
    # no db token, everything in the default space
    with (
        pytest.raises(psycopg.errors.RaiseException),
        connection.connection.cursor() as cur,
    ):
        cur.execute("SELECT * FROM lamindb_record;")
    with (
        pytest.raises(psycopg.errors.RaiseException),
        connection.connection.cursor() as cur,
    ):
        cur.execute("SELECT * FROM lamindb_record WHERE id = 1;")
    # no db token, in different spaces
    with (
        pytest.raises(psycopg.errors.RaiseException),
        connection.connection.cursor() as cur,
    ):
        cur.execute("SELECT * FROM lamindb_artifact;")
    with (
        pytest.raises(psycopg.errors.RaiseException),
        connection.connection.cursor() as cur,
    ):
        cur.execute("SELECT * FROM lamindb_ulabel;")
    # no db token, utility tables
    with (
        pytest.raises(psycopg.errors.RaiseException),
        connection.connection.cursor() as cur,
    ):
        cur.execute("SELECT * FROM lamindb_user;")
    with (
        pytest.raises(psycopg.errors.RaiseException),
        connection.connection.cursor() as cur,
    ):
        cur.execute("SELECT * FROM lamindb_space;")


def test_fine_grained_permissions_account_and_dbwrite():
    # check select
    assert ln.ULabel.filter().count() == 3
    assert ln.Project.filter().count() == 2

    ulabel = ln.ULabel.get(name="default_space_ulabel")
    assert ulabel.projects.all().count() == 2
    # check delete
    # should delete
    ulabel_del = ln.ULabel.get(name="full_access_ulabel")
    ulabel_del_id = ulabel_del.id
    ulabel_del.delete(permanent=True)
    assert ln.ULabel.filter().count() == 2
    # check the logs for delete
    log_rec = (
        hm.DbWrite.filter(sqlrecord_id=ulabel_del_id, table_name="lamindb_ulabel")
        .order_by("-id")
        .first()
    )
    assert log_rec.event_type == "DELETE"
    assert log_rec.data is not None
    assert log_rec.created_by_id == 1
    # check the logs for insert
    log_rec = (
        hm.DbWrite.filter(sqlrecord_id=ulabel_del_id, table_name="lamindb_ulabel")
        .order_by("id")
        .first()
    )
    assert log_rec.event_type == "INSERT"
    assert log_rec.data is None
    assert log_rec.created_by_id is None  # this was inserted without setting a db token
    # should not delete, does not error for some reason
    ln.ULabel.get(name="select_ulabel").delete(permanent=True)
    assert ln.ULabel.filter().count() == 2
    # default space
    ulabel.delete(permanent=True)
    assert ln.ULabel.filter().count() == 2
    # check insert
    # should succeed
    space = ln.Space.get(name="full access")
    ulabel = ln.ULabel(name="new label")
    ulabel.space = space
    ulabel.save()
    # should fail
    with pytest.raises(ln.errors.NoWriteAccess):
        ln.ULabel(name="new label fail").save()
    for space_name in ["select access", "no access"]:
        space = ln.Space.get(name=space_name)
        ulabel = ln.ULabel(name="new label fail")
        ulabel.space = space
        with pytest.raises(ln.errors.NoWriteAccess):
            ulabel.save()
    # check update
    # should succeed
    ulabel = ln.ULabel.get(name="new label")
    ulabel.name = "new label update"
    ulabel.save()
    ulabel = ln.ULabel.get(name="new label update")  # check that it is saved
    # check the logs for update
    log_rec = (
        hm.DbWrite.filter(sqlrecord_id=ulabel.id, table_name="lamindb_ulabel")
        .order_by("-id")
        .first()
    )
    assert log_rec.event_type == "UPDATE"
    assert log_rec.data["name"] == "new label"  # changed
    assert "id" not in log_rec.data  # didn't change
    assert log_rec.created_by_id == 1
    # should fail
    ulabel = ln.ULabel.get(name="select_ulabel")
    ulabel.name = "select_ulabel update"
    with pytest.raises(ln.errors.NoWriteAccess):
        ulabel.save()
    # default space
    ulabel = ln.ULabel.get(name="default_space_ulabel")
    ulabel.name = "default_space_ulabel update"
    with pytest.raises(ln.errors.NoWriteAccess):
        ulabel.save()
    # check link tables
    # check insert
    project = ln.Project(name="Myproject")
    project.space = ln.Space.get(name="full access")
    project.save()
    ulabel = ln.ULabel.get(name="new label update")
    ulabel.projects.add(project)
    assert ulabel.projects.all().count() == 1
    # check select of a link table referencing unavailable rows
    assert ln.ULabel.get(name="select_ulabel").projects.all().count() == 0
    # test SpaceBlock
    space = ln.Space.get(name="select access")
    with pytest.raises(ln.errors.NoWriteAccess):
        ln.models.SpaceBlock(space=space, content="test", kind="readme").save()
    # test ArtifactBlock, artifact is read-only
    artifact = ln.Artifact.get(description="test tracking error")
    with pytest.raises(ProgrammingError):
        ln.models.ArtifactBlock(artifact=artifact, content="test", kind="readme").save()
    # test BranchBlock, the account is read-only
    branch = ln.Branch.get(1)  # main branch in all space
    with pytest.raises(ProgrammingError):
        ln.models.BranchBlock(branch=branch, content="test", kind="readme").save()


def test_fine_grained_permissions_team():
    assert ln.Feature.filter().count() == 1
    ln.Feature.get(name="team_access_feature")


def test_fine_grained_permissions_single_records():
    assert not ln.ULabel.filter(name="no_access_ulabel").exists()
    assert not ln.Project.filter(name="No_access_project").exists()

    # check that the logs are not available for the ulabel
    with pg_connect(pgurl) as conn, conn.cursor() as cur:
        cur.execute("SELECT id FROM lamindb_ulabel WHERE name = 'no_access_ulabel'")
        ulabel_id = cur.fetchone()[0]
    assert not hm.DbWrite.filter(
        sqlrecord_id=ulabel_id, table_name="lamindb_ulabel"
    ).exists()

    # switch access to this ulabel to read
    with pg_connect(pgurl) as conn, conn.cursor() as cur:
        cur.execute(
            """
            UPDATE hubmodule_accessrecord SET role = 'read'
            WHERE account_id = %s AND record_type = 'lamindb_ulabel'
            """,
            (UUID(user_uuid),),
        )

    ulabel = ln.ULabel.get(name="no_access_ulabel")

    # check that the logs are available now
    assert hm.DbWrite.filter(
        sqlrecord_id=ulabel.id, table_name="lamindb_ulabel"
    ).exists()

    new_name = "new_name_single_rls_access_ulabel"
    ulabel.name = new_name
    with pytest.raises(ln.errors.NoWriteAccess):
        ulabel.save()

    # switch access for the project to read
    with pg_connect(pgurl) as conn, conn.cursor() as cur:
        cur.execute(
            """
            UPDATE hubmodule_accessrecord SET role = 'read'
            WHERE account_id = %s AND record_type = 'lamindb_project'
            """,
            (UUID(user_uuid),),
        )
    # now the project is readable
    project = ln.Project.get(name="No_access_project")

    # can't insert into lamindb_ulabelproject because the ulabel is read-only
    with pytest.raises(ProgrammingError):
        ulabel.projects.add(project)

    # switch access for the ulabel to write
    with pg_connect(pgurl) as conn, conn.cursor() as cur:
        cur.execute(
            """
            UPDATE hubmodule_accessrecord SET role = 'write'
            WHERE account_id = %s AND record_type = 'lamindb_ulabel'
            """,
            (UUID(user_uuid),),
        )

    ulabel.save()

    # can insert into lamindb_ulabelproject because the ulabel is now write-able
    # and the project is read-only, but this doesn't matter as the principal key is ulabel
    ulabel.projects.add(project)
    assert ulabel.projects.count() == 1

    ulabel.delete(permanent=True)
    assert not ln.ULabel.filter(name="no_access_ulabel").exists()


# tests that token is set properly in atomic blocks
def test_atomic():
    with transaction.atomic():
        assert ln.Feature.filter().count() == 1
        # test with nested
        with transaction.atomic():
            assert ln.Feature.filter().count() == 1

            feature = ln.Feature(name="atomic_feature", dtype=float)
            feature.space = ln.Space.get(name="full access")
            feature.save()

    assert ln.Feature.filter().count() == 2


def test_utility_tables():
    # can select in these tables
    assert ln.Space.filter().count() == 5
    # can't select
    assert hm.Account.filter().count() == 0
    assert hm.Team.filter().count() == 0
    assert hm.AccountTeam.filter().count() == 0
    assert hm.AccessSpace.filter().count() == 0
    assert hm.AccessRecord.filter().count() == 0
    # can't update a space
    space = ln.Space.get(id=1)  # default space
    space.name = "new name"
    with pytest.raises(ProgrammingError):
        space.save()
    with pytest.raises(ProgrammingError):
        ln.Space(name="new space").save()
    # can't insert
    with pytest.raises(ProgrammingError):
        hm.Account(id=uuid4().hex, uid="accntid2", role="admin").save()


def test_user_rls():
    assert ln.User.filter().count() == 2
    # another user's row is not visible for update, so Django inserts it
    # and the existing primary key is reported as no write access
    user = ln.User.get(handle="testuser")
    user.name = "New Name"
    with pytest.raises(ln.errors.NoWriteAccess):
        user.save()
    # write collaborators can insert a user with any uid
    ln.User(handle="insert_new_user", uid="someuidd").save()
    with pg_connect(pgurl) as conn, conn.cursor() as cur:
        cur.execute("DELETE FROM lamindb_user WHERE uid = %s", ("someuidd",))
    # an existing uid of another user is the same no-write case
    with pytest.raises(ln.errors.NoWriteAccess):
        ln.User(handle="insert_new_user", uid=user.uid).save()
    with pytest.raises(IntegrityError):
        ln.User(handle="insert_new_user", uid=ln.setup.settings.user.uid).save()
    # can modify the current user
    user = ln.User.get(1)
    user.name = "New Name"
    user.save()


def test_write_role():
    # switch user role to write
    with pg_connect(pgurl) as conn, conn.cursor() as cur:
        cur.execute(
            "UPDATE hubmodule_account SET role = 'write' WHERE id = %s",
            (UUID(user_uuid),),
        )

    ln.ULabel(name="new label account default space").save()

    # switch user role back to read and team role to write
    with pg_connect(pgurl) as conn, conn.cursor() as cur:
        cur.execute(
            "UPDATE hubmodule_account SET role = 'read' WHERE id = %s",
            (UUID(user_uuid),),
        )
        cur.execute(
            "UPDATE hubmodule_team SET role = 'write' WHERE uid = 'teamuiduid11'",
        )

    ln.ULabel(name="new label team default space").save()

    with pg_connect(pgurl) as conn, conn.cursor() as cur:
        cur.execute(
            "UPDATE hubmodule_team SET role = 'read' WHERE uid = 'teamuiduid11'",
        )


def test_locking():
    artifact = ln.Artifact.get(description="test locking")
    artifact.description = "new description"
    with pytest.raises(ln.errors.NoWriteAccess) as e:
        artifact.save()
    assert "It is not allowed to modify or create locked" in str(e)


def test_tracking_error():
    # switch user role to write to create the transform and run
    with pg_connect(pgurl) as conn, conn.cursor() as cur:
        cur.execute(
            "UPDATE hubmodule_account SET role = 'write' WHERE id = %s",
            (UUID(user_uuid),),
        )

    artifact = ln.Artifact.get(description="test tracking error")

    transform = ln.Transform(key="My transform").save()
    run = ln.Run(transform).save()

    # the instance is local so we set this manually
    ln.setup.settings.instance._db_permissions = "jwt"
    # write access is determined by the run space, not the artifact space
    track_run_inputs(artifact, run)
    assert run in artifact.input_of_runs.all()

    # locked artifact is also allowed; only the run is checked
    artifact_locked = ln.Artifact.get(description="test locking")
    track_run_inputs(artifact_locked, run)
    assert run in artifact_locked.input_of_runs.all()

    run_full_access = ln.Run(transform)
    run_full_access.space = ln.Space.get(name="full access")
    run_full_access.save()

    # switch user role back to read
    with pg_connect(pgurl) as conn, conn.cursor() as cur:
        cur.execute(
            "UPDATE hubmodule_account SET role = 'read' WHERE id = %s",
            (UUID(user_uuid),),
        )
    # default space is read-only now
    with pytest.raises(ln.errors.NoWriteAccess) as e:
        track_run_inputs(artifact, run)
    assert "You’re not allowed to write to the space " in str(e)

    # full access run is still writable; artifact space does not matter
    track_run_inputs(artifact, run_full_access)
    assert run_full_access in artifact.input_of_runs.all()

    # without jwt, the same RLS failure is reported as instance-level
    ln.setup.settings.instance._db_permissions = None
    with pytest.raises(ln.errors.NoWriteAccess) as e:
        track_run_inputs(artifact, run)
    assert "You’re not allowed to write to the instance " in str(e)


def test_consistency_enforcement():
    # Far from the statement clock, so a kept value cannot be a fresh stamp.
    forged_created_at = datetime(2001, 1, 1, tzinfo=UTC)
    forged_updated_at = datetime(2001, 1, 2, tzinfo=UTC)
    admin_created_at = datetime(1999, 5, 6, tzinfo=UTC)
    admin_updated_at = datetime(1999, 7, 8, tzinfo=UTC)
    account_id = uuid4().hex
    jwt_db = ln.setup.settings.instance.db
    actor_id = None
    original_name = None

    with pg_connect(pgurl) as conn, conn.cursor() as cur:
        cur.execute("SELECT id FROM lamindb_space WHERE name = 'full access'")
        space_id = cur.fetchone()[0]
        cur.execute(
            """
            SELECT u.id, u.name, u.created_at
            FROM lamindb_user u
            JOIN hubmodule_account a ON a.uid = u.uid
            WHERE a.id = %s
            """,
            (UUID(user_uuid),),
        )
        actor_id, original_name, user_created_at = cur.fetchone()
        cur.execute("SELECT id FROM lamindb_user WHERE handle = 'testuser'")
        other_user_id = cur.fetchone()[0]
        # authenticated account with no lamindb user: updates fail closed
        cur.execute(
            """
            INSERT INTO hubmodule_account (id, uid, role)
            VALUES (%s, 'nouser01', 'read')
            """,
            (UUID(account_id),),
        )
        cur.execute(
            """
            INSERT INTO hubmodule_accessspace (account_id, space_id, role)
            VALUES (%s, %s, 'write')
            """,
            (UUID(account_id), space_id),
        )

    try:
        token_no_user = sign_jwt(
            pgurl,
            {"account_id": account_id, "exp": expiration, "type": "collaborator"},
        )
        with pg_connect(jwt_db) as conn, conn.cursor() as cur:
            cur.execute("SELECT set_token(%s);", (token_no_user,))
            # Insert keeps the values sent. The trigger runs only on update.
            cur.execute(
                """
                INSERT INTO lamindb_ulabel (
                    uid, name, space_id, created_by_id, created_at, updated_at
                )
                VALUES ('noaccess', 'missing user label', %s, %s, %s, %s)
                RETURNING created_by_id, created_at, updated_at
                """,
                (space_id, other_user_id, forged_created_at, forged_updated_at),
            )
            assert cur.fetchone() == (
                other_user_id,
                forged_created_at,
                forged_updated_at,
            )
            with pytest.raises(psycopg.errors.RaiseException) as exc:
                cur.execute(
                    """
                    UPDATE lamindb_ulabel
                    SET name = 'missing user update',
                        created_by_id = %s,
                        created_at = %s,
                        updated_at = %s
                    WHERE uid = 'noaccess'
                    """,
                    (actor_id, admin_created_at, admin_updated_at),
                )
            assert "lamin user id is not set" in str(exc.value)
            conn.rollback()

        with pg_connect(jwt_db) as conn, conn.cursor() as cur:
            cur.execute("SELECT set_token(%s);", (token,))
            cur.execute(
                """
                INSERT INTO lamindb_ulabel (
                    uid, name, space_id, created_by_id, created_at, updated_at
                )
                VALUES ('forged01', 'forged label', %s, %s, %s, %s)
                RETURNING created_by_id, created_at, updated_at
                """,
                (
                    space_id,
                    other_user_id,
                    forged_created_at,
                    forged_updated_at,
                ),
            )
            assert cur.fetchone() == (
                other_user_id,
                forged_created_at,
                forged_updated_at,
            )

            # A later statement must not reuse the transaction start time.
            cur.execute("SELECT pg_sleep(0.01)")
            cur.execute(
                """
                UPDATE lamindb_ulabel
                SET name = 'forged label update',
                    created_by_id = %s,
                    created_at = %s,
                    updated_at = %s
                WHERE uid = 'forged01'
                RETURNING created_by_id, created_at, updated_at,
                          statement_timestamp(), transaction_timestamp()
                """,
                (actor_id, admin_created_at, admin_updated_at),
            )
            (
                updated_by_id,
                updated_created_at,
                updated_at,
                statement_ts,
                transaction_ts,
            ) = cur.fetchone()
            assert updated_by_id == other_user_id
            assert updated_created_at == forged_created_at
            assert updated_at == statement_ts
            assert updated_at > transaction_ts
            assert updated_at != forged_updated_at
            assert updated_at != admin_updated_at

            cur.execute(
                """
                UPDATE lamindb_user
                SET name = 'consistency', created_at = %s, updated_at = %s
                WHERE id = %s
                RETURNING created_at, updated_at, statement_timestamp()
                """,
                (forged_created_at, forged_updated_at, actor_id),
            )
            kept_created_at, user_updated_at, statement_ts = cur.fetchone()
            assert kept_created_at == user_created_at
            assert user_updated_at == statement_ts
            assert user_updated_at != forged_updated_at
            cur.execute(
                "UPDATE lamindb_user SET name = %s WHERE id = %s",
                (original_name, actor_id),
            )

        # no lamin user row: a migration session keeps the values it sent
        with pg_connect(pgurl) as conn, conn.cursor() as cur:
            cur.execute(
                """
                INSERT INTO lamindb_ulabel (
                    uid, name, space_id, created_by_id, created_at, updated_at
                )
                VALUES ('admin001', 'admin kept label', %s, %s, %s, %s)
                RETURNING created_by_id, created_at, updated_at
                """,
                (space_id, other_user_id, forged_created_at, forged_updated_at),
            )
            assert cur.fetchone() == (
                other_user_id,
                forged_created_at,
                forged_updated_at,
            )
            cur.execute(
                """
                UPDATE lamindb_ulabel
                SET created_by_id = %s, created_at = %s, updated_at = %s
                WHERE uid = 'admin001'
                RETURNING created_by_id, created_at, updated_at
                """,
                (actor_id, admin_created_at, admin_updated_at),
            )
            assert cur.fetchone() == (actor_id, admin_created_at, admin_updated_at)
    finally:
        with pg_connect(pgurl) as conn, conn.cursor() as cur:
            cur.execute(
                """
                DELETE FROM lamindb_ulabel
                WHERE uid IN ('forged01', 'admin001', 'noaccess')
                """
            )
            if actor_id is not None:
                cur.execute(
                    "UPDATE lamindb_user SET name = %s WHERE id = %s",
                    (original_name, actor_id),
                )
            cur.execute(
                "DELETE FROM hubmodule_accessspace WHERE account_id = %s",
                (UUID(account_id),),
            )
            cur.execute(
                "DELETE FROM hubmodule_account WHERE id = %s", (UUID(account_id),)
            )


def test_token_reset():
    # create the temp tables in this session before dropping the token
    ln.ULabel.filter().exists()
    db_token_manager.reset()

    # tables remain and are empty, so access is denied
    with pytest.raises(ProgrammingError) as error:
        ln.ULabel.filter().count()
    assert (
        "no access: this account has no permissions on this instance" in error.exconly()
    )

    with pytest.raises(ProgrammingError) as error, transaction.atomic():
        ln.ULabel.filter().count()
    assert (
        "no access: this account has no permissions on this instance" in error.exconly()
    )


def test_dbwrite_uninstall():
    triggers_exist_query = (
        "SELECT EXISTS (SELECT 1 FROM pg_trigger WHERE tgname LIKE 'dbwrite_%')"
    )
    table_exists_query = "SELECT to_regclass('public.hubmodule_dbwrite') IS NOT NULL"

    with pg_connect(pgurl) as conn, conn.cursor() as cur:
        cur.execute(triggers_exist_query)
        triggers_exist = cur.fetchone()[0]
    assert triggers_exist

    uninstall_dbwrite(pgurl, drop_table=False)

    with pg_connect(pgurl) as conn, conn.cursor() as cur:
        cur.execute(triggers_exist_query)
        triggers_exist = cur.fetchone()[0]
        assert not triggers_exist

        cur.execute(table_exists_query)
        table_exists = cur.fetchone()[0]
        assert table_exists

    uninstall_dbwrite(pgurl, drop_table=True)

    with pg_connect(pgurl) as conn, conn.cursor() as cur:
        cur.execute(table_exists_query)
        table_exists = cur.fetchone()[0]
    assert not table_exists


def test_consistency_enforcement_uninstall():
    triggers_exist_query = """
        SELECT EXISTS (
            SELECT 1
            FROM pg_trigger
            WHERE starts_with(tgname, 'consistency_')
              AND NOT tgisinternal
        )
    """
    function_exists_query = """
        SELECT EXISTS (
            SELECT 1
            FROM pg_proc p
            JOIN pg_namespace n ON n.oid = p.pronamespace
            WHERE n.nspname = 'public' AND p.proname = 'consistency_enforcement'
        )
    """
    with pg_connect(pgurl) as conn, conn.cursor() as cur:
        cur.execute(triggers_exist_query)
        assert cur.fetchone()[0]
        cur.execute(function_exists_query)
        assert cur.fetchone()[0]

    uninstall_consistency_enforcement(pgurl)

    with pg_connect(pgurl) as conn, conn.cursor() as cur:
        cur.execute(triggers_exist_query)
        assert not cur.fetchone()[0]
        cur.execute(function_exists_query)
        assert not cur.fetchone()[0]


def test_lamindb_dev():
    script_path = Path(__file__).parent.resolve() / "scripts/check_lamindb_dev.py"
    try:
        subprocess.run(  # noqa: S602
            f"python {script_path}",
            shell=True,
            check=True,
        )
    finally:
        # The script logs in as lamindb-dev-bot and stores that user on disk.
        # Session cleanup deletes lamindb-test-permissions as the current user.
        ln.setup.login("testuser1")
