-- Removes the contribution store and the model registry. Withdraw nothing by doing this: export the
-- serving history and receipts first if they must be kept.
drop function if exists ws.submit_contribution(uuid, text, text, text);
drop function if exists ws.lab_receipts();
drop function if exists ws.withdraw_contribution(uuid, text);
drop policy if exists labs_ops_read on core.labs;
drop policy if exists labs_ops_class on core.labs;
drop policy if exists audit_ops_insert on core.audit;
drop policy if exists jobs_ops_read on core.jobs;
revoke all on core.labs, core.users, core.audit, core.public_stats, core.tombstones, core.jobs from helios_operator;
revoke usage on schema core from helios_operator;
revoke select on core.labs from helios_worker;
drop table if exists core.lab_authorizations;
drop schema if exists restricted cascade;
