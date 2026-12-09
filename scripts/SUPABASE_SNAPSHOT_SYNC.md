# Supabase catalog mirror

The checked-in `sqlite_snapshots/geo_studies_and_samples.sqlite.gz` is the
authoritative published study/sample dataset. Supabase mirrors its complete
`studies` and `samples` records; SiftGeo continues to use its separate read-only
Postgres login. This is one-way synchronization, not a bidirectional merge.

## Initial setup

1. Apply `scripts/supabase_snapshot_sync_setup.sql` once using the Supabase
   administrator. This adds the snapshot's `study_category` field and creates a
   dedicated, initially disabled writer role. It preserves the reader's grants
   and row-level security policies.
2. In a trusted Supabase SQL editor, enable the writer login with a unique strong
   password (`ALTER ROLE atlas_snapshot_sync LOGIN PASSWORD 'your-password';`).
   Do not put the real password in source code, this document, or chat.
3. From the project's Connect panel, copy the Session pooler connection string.
   Replace its database user with `atlas_snapshot_sync.<project-ref>` and its
   password with that writer's password (URL-encode special characters).
   Save the resulting connection URI in the CRC_atlas GitHub Actions secret
   `SUPABASE_SYNC_DATABASE_URL`. The sync script requires TLS. Do not use the
   SiftGeo reader or the Supabase administrator as the workflow login.
4. In GitHub Actions, run **Synchronize Supabase Atlas catalog** from `main`
   with **Preview changes without committing them** enabled. Check the insert,
   update and delete totals. Disable that option and run again to apply the
   initial mirror. Verify the counts in Supabase and SiftGeo.

Subsequent pushes changing the compressed snapshot on `main` synchronize
automatically. Jobs are serialized and read the latest `main` so queued runs
cannot restore older snapshots. No other branch can use this workflow to write
the catalog.

## Local validation

From CRC_platform:

```powershell
python scripts/sync_supabase.py --check
python -m unittest discover -s scripts -p test_sync_supabase.py
```

`--dry-run` previews the exact changes using temporary staging tables and rolls
back the transaction. `--apply` updates and inserts records by primary key, then
deletes records not in the snapshot. It validates all sample memberships and
reported study sample counts before connecting, rejects unexpected schemas,
and checks both directions of row equality before committing. All changes to
both tables occur in one transaction. An empty or inconsistent snapshot cannot
delete the live catalog. Keep the previous snapshot or a verified catalog backup
for recovery after a successful synchronization.
