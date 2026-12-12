-- Additive migration; execute once as the existing database administrator.
-- The limited snapshot writer retains its existing permissions; RLS is unchanged.
ALTER TABLE crc_catalog.studies
    ADD COLUMN IF NOT EXISTS conditions text NOT NULL DEFAULT '',
    ADD COLUMN IF NOT EXISTS n_of_conditions text NOT NULL DEFAULT '';

ALTER TABLE crc_catalog.samples
    ADD COLUMN IF NOT EXISTS condition text NOT NULL DEFAULT '';
