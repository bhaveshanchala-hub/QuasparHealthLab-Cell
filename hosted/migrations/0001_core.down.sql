-- Removes the whole hosted workspace. Take and verify a backup first (see docs/beta/operations.md).
drop schema if exists ws cascade;
drop schema if exists core cascade;
