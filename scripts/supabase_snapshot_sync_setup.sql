-- One-time migration, applied as the Supabase administrator.
-- No password is stored here. The operator enables the login separately.
ALTER TABLE crc_catalog.studies
    ADD COLUMN IF NOT EXISTS study_category text NOT NULL DEFAULT '';

CREATE ROLE atlas_snapshot_sync NOLOGIN NOINHERIT NOBYPASSRLS;
GRANT USAGE ON SCHEMA crc_catalog TO atlas_snapshot_sync;
GRANT TEMPORARY ON DATABASE postgres TO atlas_snapshot_sync;
GRANT SELECT, INSERT, UPDATE, DELETE ON crc_catalog.studies,
    crc_catalog.samples TO atlas_snapshot_sync;

-- RLS remains enabled. The writer is limited to these two catalog tables.
CREATE POLICY atlas_snapshot_sync_write ON crc_catalog.studies
    FOR ALL TO atlas_snapshot_sync USING (true) WITH CHECK (true);
CREATE POLICY atlas_snapshot_sync_write ON crc_catalog.samples
    FOR ALL TO atlas_snapshot_sync USING (true) WITH CHECK (true);
