from uuid import uuid4

import pytest
from django.db import ProgrammingError, connection, transaction


def test_branch_member_table_discovery_is_internal():
    if connection.vendor != "postgresql":
        pytest.skip("PostgreSQL branch membership discovery is required")

    schema_name = f"merge_discovery_{uuid4().hex}"
    schema = connection.ops.quote_name(schema_name)
    role = connection.ops.quote_name(f"merge_discovery_reader_{uuid4().hex}")
    # Roll back all test-owned tables and the role, including on assertion failure.
    with transaction.atomic():
        try:
            with connection.cursor() as cursor:
                cursor.execute(f"CREATE SCHEMA {schema}")
                cursor.execute(
                    f"CREATE TABLE {schema}.member ("
                    "branch_id integer REFERENCES public.lamindb_branch(id), "
                    "created_on_id integer)"
                )
                cursor.execute(
                    f"CREATE TABLE {schema}.annotation ("
                    "branch_id integer REFERENCES public.lamindb_branch(id))"
                )
                cursor.execute(
                    f"CREATE TABLE {schema}.provenance ("
                    "created_on_id integer REFERENCES public.lamindb_branch(id))"
                )
                cursor.execute(
                    "SELECT * FROM public.lamindb_branch_member_tables("
                    "'public.lamindb_branch'::regclass)"
                )
                tables = set(cursor.fetchall())
                assert (schema_name, "member") in tables
                assert (schema_name, "annotation") not in tables
                assert (schema_name, "provenance") not in tables
                assert ("public", "lamindb_feature") in tables
                assert ("public", "lamindb_recordblock") in tables
                assert ("public", "lamindb_branchblock") not in tables

                cursor.execute(f"CREATE ROLE {role} NOLOGIN")
                cursor.execute(f"GRANT USAGE ON SCHEMA public TO {role}")
                cursor.execute(f"SET LOCAL ROLE {role}")
                with pytest.raises(
                    ProgrammingError, match="permission denied for function"
                ):
                    with transaction.atomic():
                        cursor.execute(
                            "SELECT * FROM public.lamindb_branch_member_tables("
                            "'public.lamindb_branch'::regclass)"
                        )
        finally:
            transaction.set_rollback(True)
