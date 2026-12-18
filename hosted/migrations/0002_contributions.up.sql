-- The restricted contribution store and the model registry.
--
-- The web role cannot read or write any table in this schema. It reaches it through three functions that
-- re-check, in the database, everything a contribution needs: an authorisation on file for each purpose,
-- verified by an operator; a preparer; and a different lab reviewer who approved. Nothing enters this store
-- from an ordinary upload, a saved draft, a freeze or an attached outcome table.

create schema restricted;

-- What a lab says it is permitted to share, per purpose, with the reference to its own documentation.
-- A lab owner records it; only an operator can mark it verified. A click alone never establishes permission.
create table core.lab_authorizations (
    id           uuid primary key default gen_random_uuid(),
    lab_id       uuid not null references core.labs(id) on delete cascade,
    purpose      text not null check (purpose in ('quality_review', 'model_evaluation', 'model_training')),
    basis_ref    text not null check (char_length(basis_ref) between 4 and 120),
    recorded_by  uuid not null references core.users(id),
    recorded_at  timestamptz not null default now(),
    valid_until  timestamptz not null,
    verified_at  timestamptz,
    verified_by  text,
    revoked_at   timestamptz
);
create index on core.lab_authorizations (lab_id, purpose);
alter table core.lab_authorizations enable row level security;
create policy auth_read on core.lab_authorizations for select to helios_app
    using (lab_id = (select core.current_lab()));
create policy auth_record on core.lab_authorizations for insert to helios_app
    with check (lab_id = (select core.current_lab()) and (select core.current_role_name()) = 'owner'
                and recorded_by = core.app_user() and verified_at is null and verified_by is null
                and revoked_at is null);
grant select, insert on core.lab_authorizations to helios_app;

create table restricted.contributions (
    receipt_id        uuid primary key default gen_random_uuid(),
    lab_id            uuid not null,
    lab_token         text not null,
    donor_token       text not null,
    case_token        text not null,
    synthetic         boolean not null,
    endpoint_dataset  text not null check (endpoint_dataset in ('baseline_recognition', 'post_vaccination_readout',
                                                                'paired_newly_detected')),
    terms_version     text not null,
    purposes          text[] not null,
    payload           jsonb not null,
    payload_sha256    text not null,
    prepared_by       uuid not null,
    approved_by       uuid not null,
    received_at       timestamptz not null default now(),
    state             text not null default 'quarantined'
                      check (state in ('quarantined', 'accepted', 'rejected', 'withdrawn')),
    review            jsonb,
    reviewed_at       timestamptz,
    reviewed_by       text,
    withdrawn_at      timestamptz,
    withdrawal_reason text,
    check (prepared_by <> approved_by),
    unique (lab_id, payload_sha256)
);
create index on restricted.contributions (state, endpoint_dataset);
create index on restricted.contributions (donor_token);

-- Immutable dataset snapshots. A snapshot names exactly which contributions it holds.
create table restricted.snapshots (
    id                uuid primary key default gen_random_uuid(),
    created_at        timestamptz not null default now(),
    role              text not null check (role in ('training', 'development', 'external')),
    purpose           text not null check (purpose in ('model_evaluation', 'model_training')),
    endpoint_dataset  text not null,
    synthetic         boolean not null,
    manifest          jsonb not null,
    manifest_sha256   text not null unique,
    counts            jsonb not null,
    exclusions        jsonb not null,
    policy            jsonb not null
);
create table restricted.snapshot_items (
    snapshot_id  uuid not null references restricted.snapshots(id),
    receipt_id   uuid not null references restricted.contributions(receipt_id),
    primary key (snapshot_id, receipt_id)
);

create table restricted.model_versions (
    id                    text primary key,
    created_at            timestamptz not null default now(),
    synthetic             boolean not null,
    endpoint_dataset      text not null,
    artifact_sha256       text not null,
    training_snapshot     uuid not null references restricted.snapshots(id),
    development_snapshot  uuid references restricted.snapshots(id),
    external_snapshot     uuid references restricted.snapshots(id),
    record                jsonb not null,
    status                text not null default 'candidate'
                          check (status in ('candidate', 'rejected', 'shadow', 'approved', 'retired'))
);

-- The evaluation plan is locked before the external outcomes are read; the result is written once.
create table restricted.evaluations (
    id              uuid primary key default gen_random_uuid(),
    model_version   text not null references restricted.model_versions(id),
    snapshot_id     uuid not null references restricted.snapshots(id),
    plan            jsonb not null,
    plan_sha256     text not null,
    plan_locked_at  timestamptz not null default now(),
    result          jsonb,
    decision        text check (decision in ('meets_bar', 'does_not_meet_bar', 'insufficient_data')),
    decided_at      timestamptz
);

-- Which model, if any, takes part in ordering. NULL means binding only.
create table restricted.serving (
    channel           text primary key check (channel in ('production', 'rehearsal')),
    model_version     text references restricted.model_versions(id),
    previous_version  text references restricted.model_versions(id),
    updated_at        timestamptz not null default now(),
    updated_by        text not null default 'migration',
    reason            text not null default 'initial state: binding only'
);
insert into restricted.serving (channel) values ('production'), ('rehearsal');
create table restricted.serving_history (
    id            bigint generated always as identity primary key,
    channel       text not null,
    action        text not null check (action in ('promote', 'rollback', 'refuse')),
    from_version  text,
    to_version    text,
    at            timestamptz not null default now(),
    by            text not null,
    reason        text not null
);
create table restricted.evaluation_state (
    endpoint_dataset      text not null,
    synthetic             boolean not null,
    outcomes_at_last_run  integer not null default 0,
    last_run_at           timestamptz,
    primary key (endpoint_dataset, synthetic)
);

create function restricted.frozen() returns trigger language plpgsql as $$
begin
    raise exception 'this record is immutable' using errcode = 'P0001';
end $$;
create trigger snapshots_frozen before update or delete on restricted.snapshots
    for each row execute function restricted.frozen();
create trigger snapshot_items_frozen before update or delete on restricted.snapshot_items
    for each row execute function restricted.frozen();
create function restricted.model_guard() returns trigger language plpgsql as $$
begin
    if tg_op = 'DELETE' or new.artifact_sha256 <> old.artifact_sha256 or new.record <> old.record
       or new.training_snapshot <> old.training_snapshot or new.synthetic <> old.synthetic then
        raise exception 'a model version is immutable apart from its status' using errcode = 'P0001';
    end if;
    return new;
end $$;
create trigger model_versions_guard before update or delete on restricted.model_versions
    for each row execute function restricted.model_guard();
create function restricted.evaluation_guard() returns trigger language plpgsql as $$
begin
    if tg_op = 'DELETE' or new.plan <> old.plan or new.plan_sha256 <> old.plan_sha256
       or new.snapshot_id <> old.snapshot_id or old.result is not null then
        raise exception 'an evaluation plan is locked and its result is written once' using errcode = 'P0001';
    end if;
    return new;
end $$;
create trigger evaluations_guard before update or delete on restricted.evaluations
    for each row execute function restricted.evaluation_guard();

-- ---------------------------------------------------------------- the only doors the web role has
create function ws.submit_contribution(request uuid, lab_tok text, donor_tok text, case_tok text) returns uuid
language plpgsql security definer set search_path = restricted, core, ws, pg_temp as $$
declare lab uuid := core.current_lab(); who uuid := core.app_user(); req ws.contribution_requests;
        want text; receipt uuid; wanted text[]; is_synthetic boolean; dataset text;
begin
    if lab is null or core.current_role_name() not in ('owner', 'reviewer') then
        raise exception 'only a lab reviewer can approve a contribution' using errcode = 'P0001';
    end if;
    select * into req from ws.contribution_requests where id = request and lab_id = lab for update;
    if not found or req.state <> 'awaiting_lab_review' then
        raise exception 'this contribution is not awaiting review' using errcode = 'P0001';
    end if;
    if req.prepared_by = who then
        raise exception 'the reviewer must be a different person from the one who prepared the contribution'
            using errcode = 'P0001';
    end if;
    select array_agg(key order by key) into wanted from jsonb_each(req.purposes) where value = 'true'::jsonb;
    if wanted is null then
        raise exception 'no reuse purpose was permitted' using errcode = 'P0001';
    end if;
    foreach want in array wanted loop
        if not exists (select 1 from core.lab_authorizations a where a.lab_id = lab and a.purpose = want
                       and a.verified_at is not null and a.revoked_at is null and a.valid_until > now()) then
            raise exception 'no verified authorisation is on file for %', want using errcode = 'P0001';
        end if;
    end loop;
    is_synthetic := (req.payload ->> 'synthetic')::boolean;
    dataset := req.payload ->> 'endpoint_dataset';
    if not is_synthetic and (select data_class from core.labs where id = lab) <> 'real_authorized' then
        raise exception 'this workspace is not authorised for real data' using errcode = 'P0001';
    end if;
    insert into restricted.contributions (lab_id, lab_token, donor_token, case_token, synthetic, endpoint_dataset,
            terms_version, purposes, payload, payload_sha256, prepared_by, approved_by)
        values (lab, lab_tok, donor_tok, case_tok, is_synthetic, dataset, req.terms_version, wanted, req.payload,
                req.payload_sha256, req.prepared_by, who)
        on conflict (lab_id, payload_sha256) do nothing returning receipt_id into receipt;
    if receipt is null then
        raise exception 'this exact contribution was already submitted' using errcode = 'P0001';
    end if;
    update ws.contribution_requests set state = 'submitted', reviewed_by = who, reviewed_at = now(),
        receipt_id = receipt where id = request;
    insert into core.audit (lab_id, actor, action, object_type, object_ref, detail)
        values (lab, who, 'contribution.submit', 'receipt', receipt::text,
                jsonb_build_object('purposes', to_jsonb(wanted), 'terms_version', req.terms_version));
    return receipt;
end $$;

create function ws.lab_receipts() returns table (
    receipt_id uuid, state text, received_at timestamptz, purposes text[], endpoint_dataset text,
    terms_version text, withdrawn_at timestamptz, snapshots bigint, model_versions bigint)
language sql stable security definer set search_path = restricted, core, pg_temp as $$
    select c.receipt_id, c.state, c.received_at, c.purposes, c.endpoint_dataset, c.terms_version, c.withdrawn_at,
           (select count(*) from restricted.snapshot_items i where i.receipt_id = c.receipt_id),
           (select count(*) from restricted.model_versions m join restricted.snapshot_items i
                on i.snapshot_id = m.training_snapshot where i.receipt_id = c.receipt_id)
    from restricted.contributions c where c.lab_id = core.current_lab() order by c.received_at desc
$$;

create function ws.withdraw_contribution(receipt uuid, why text) returns boolean
language plpgsql security definer set search_path = restricted, core, pg_temp as $$
declare lab uuid := core.current_lab();
begin
    if lab is null or core.current_role_name() not in ('owner', 'reviewer') then
        raise exception 'only a lab owner or reviewer can withdraw a contribution' using errcode = 'P0001';
    end if;
    update restricted.contributions set state = 'withdrawn', withdrawn_at = now(), withdrawal_reason = left(why, 60)
        where receipt_id = receipt and lab_id = lab and state <> 'withdrawn';
    if not found then return false; end if;
    insert into core.audit (lab_id, actor, action, object_type, object_ref)
        values (lab, core.app_user(), 'contribution.withdraw', 'receipt', receipt::text);
    return true;
end $$;

revoke all on function ws.submit_contribution(uuid, text, text, text), ws.lab_receipts(),
    ws.withdraw_contribution(uuid, text) from public;
grant execute on function ws.submit_contribution(uuid, text, text, text), ws.lab_receipts(),
    ws.withdraw_contribution(uuid, text) to helios_app;
-- The three functions live in ws, which the web role can use. It has no usage on schema restricted at all,
-- so it cannot name, read or write a single table there.

grant usage on schema restricted to helios_worker, helios_operator;
grant select, insert, update on all tables in schema restricted to helios_worker;
grant select on all tables in schema restricted to helios_operator;
grant update (state, review, reviewed_at, reviewed_by) on restricted.contributions to helios_operator;
-- Promotion and rollback are operator decisions: which model serves, a model's status, and the history row.
grant update (model_version, previous_version, updated_at, updated_by, reason) on restricted.serving to helios_operator;
grant update (status) on restricted.model_versions to helios_operator;
grant insert on restricted.serving_history to helios_operator;
grant usage on schema core to helios_operator;
grant select on core.lab_authorizations, core.labs, core.public_stats to helios_worker, helios_operator;
grant select, insert, update on core.public_stats to helios_operator;
grant select on core.tombstones, core.jobs to helios_operator;
grant update (verified_at, verified_by, revoked_at) on core.lab_authorizations to helios_operator;
grant update (data_class) on core.labs to helios_operator;
grant select, update (is_operator) on core.users to helios_operator;
grant insert on core.audit to helios_operator;

-- Service roles see operational rows through their own narrow policies.
create policy labs_ops_read on core.labs for select to helios_worker, helios_operator using (true);
create policy labs_ops_class on core.labs for update to helios_operator using (true) with check (true);
create policy auth_ops_read on core.lab_authorizations for select to helios_worker, helios_operator using (true);
create policy auth_ops_verify on core.lab_authorizations for update to helios_operator using (true) with check (true);
create policy jobs_ops_read on core.jobs for select to helios_operator using (true);
create policy audit_ops_insert on core.audit for insert to helios_worker, helios_operator with check (true);
