-- Helios hosted workspace: identity, labs, sessions, audit, jobs, and tenant-scoped case storage.
--
-- Run by the schema owner (helios_owner). The web role (helios_app) never owns a table, so row-level
-- security always applies to it. Tenant identity comes from two per-transaction settings the server sets
-- after it has verified the session: app.user_id and app.lab_id. A row is visible only when the user holds
-- an active, unexpired membership of that lab at the moment of the statement.

create schema core;
create schema ws;

-- ---------------------------------------------------------------- identity
create table core.users (
    id              uuid primary key default gen_random_uuid(),
    issuer          text not null,
    subject         text not null,
    email           text not null,
    email_verified  boolean not null default false,
    display_name    text not null default '',
    is_operator     boolean not null default false,
    created_at      timestamptz not null default now(),
    last_login_at   timestamptz,
    disabled_at     timestamptz,
    unique (issuer, subject)
);

create table core.labs (
    id          uuid primary key default gen_random_uuid(),
    name        text not null check (char_length(name) between 2 and 80),
    -- synthetic_only labs refuse every case that is not marked synthetic. real_authorized is set only by an
    -- operator, after the documented reviews, and only while the real-data gate is on.
    data_class  text not null default 'synthetic_only' check (data_class in ('synthetic_only', 'real_authorized')),
    created_by  uuid not null references core.users(id),
    created_at  timestamptz not null default now(),
    deleted_at  timestamptz,
    max_cases   integer not null default 200,
    max_bytes   bigint not null default 268435456
);

create table core.memberships (
    lab_id      uuid not null references core.labs(id) on delete cascade,
    user_id     uuid not null references core.users(id),
    role        text not null check (role in ('owner', 'reviewer', 'member', 'viewer')),
    created_at  timestamptz not null default now(),
    expires_at  timestamptz,
    revoked_at  timestamptz,
    primary key (lab_id, user_id)
);

create table core.sessions (
    token_sha256  bytea primary key,
    user_id       uuid not null references core.users(id) on delete cascade,
    csrf          text not null,
    created_at    timestamptz not null default now(),
    last_seen_at  timestamptz not null default now(),
    expires_at    timestamptz not null,
    revoked_at    timestamptz
);
create index on core.sessions (user_id);
create index on core.sessions (expires_at);

create table core.login_states (
    state_sha256   bytea primary key,
    nonce          text not null,
    code_verifier  text not null,
    return_to      text not null default '/app',
    created_at     timestamptz not null default now(),
    expires_at     timestamptz not null
);

create table core.invites (
    token_sha256  bytea primary key,
    lab_id        uuid not null references core.labs(id) on delete cascade,
    role          text not null check (role in ('reviewer', 'member', 'viewer')),
    created_by    uuid not null references core.users(id),
    created_at    timestamptz not null default now(),
    expires_at    timestamptz not null,
    used_at       timestamptz,
    used_by       uuid references core.users(id)
);

-- Append-only. detail holds allowlisted, non-case fields only (counts, versions, state names).
create table core.audit (
    id           bigint generated always as identity primary key,
    at           timestamptz not null default now(),
    lab_id       uuid,
    actor        uuid,
    action       text not null,
    object_type  text not null default '',
    object_ref   text not null default '',
    detail       jsonb not null default '{}'::jsonb,
    request_id   text not null default ''
);
create index on core.audit (lab_id, at);

-- Deletions are remembered without content, so a restored backup can replay them.
create table core.tombstones (
    id           bigint generated always as identity primary key,
    lab_id       uuid,
    object_type  text not null,
    object_ref   text not null,
    deleted_at   timestamptz not null default now()
);
create index on core.tombstones (deleted_at);

create table core.jobs (
    id           uuid primary key default gen_random_uuid(),
    kind         text not null,
    state        text not null default 'queued' check (state in ('queued', 'running', 'done', 'failed', 'refused')),
    lab_id       uuid,
    created_by   uuid,
    payload      jsonb not null default '{}'::jsonb,
    result       jsonb,
    error_code   text,
    attempts     integer not null default 0,
    created_at   timestamptz not null default now(),
    started_at   timestamptz,
    finished_at  timestamptz
);
create index on core.jobs (state, created_at);

-- Small-count-suppressed numbers the public pages may show. Written by the worker only.
create table core.public_stats (
    key         text primary key,
    value       jsonb not null,
    updated_at  timestamptz not null default now()
);

-- ---------------------------------------------------------------- tenant context
create function core.app_user() returns uuid language sql stable as $$
    select nullif(current_setting('app.user_id', true), '')::uuid
$$;

-- The lab of this transaction, or NULL unless the acting user holds an active membership right now.
create function core.current_lab() returns uuid
language sql stable security definer set search_path = core, pg_temp as $$
    select m.lab_id
    from core.memberships m join core.labs l on l.id = m.lab_id join core.users u on u.id = m.user_id
    where m.lab_id = nullif(current_setting('app.lab_id', true), '')::uuid
      and m.user_id = nullif(current_setting('app.user_id', true), '')::uuid
      and m.revoked_at is null and (m.expires_at is null or m.expires_at > now())
      and l.deleted_at is null and u.disabled_at is null
$$;

create function core.current_role_name() returns text
language sql stable security definer set search_path = core, pg_temp as $$
    select m.role
    from core.memberships m join core.labs l on l.id = m.lab_id join core.users u on u.id = m.user_id
    where m.lab_id = nullif(current_setting('app.lab_id', true), '')::uuid
      and m.user_id = nullif(current_setting('app.user_id', true), '')::uuid
      and m.revoked_at is null and (m.expires_at is null or m.expires_at > now())
      and l.deleted_at is null and u.disabled_at is null
$$;

create function core.current_writer_lab() returns uuid language sql stable as $$
    select case when core.current_role_name() in ('owner', 'reviewer', 'member') then core.current_lab() end
$$;

-- ---------------------------------------------------------------- workspace
create table ws.cases (
    lab_id      uuid not null references core.labs(id) on delete cascade,
    case_id     text not null check (char_length(case_id) between 1 and 96),
    uid         uuid not null default gen_random_uuid() unique,
    version     integer not null default 1,
    synthetic   boolean not null,
    frozen      boolean not null default false,
    listing     jsonb not null,
    bytes       integer not null default 0,
    created_by  uuid not null references core.users(id),
    created_at  timestamptz not null default now(),
    updated_at  timestamptz not null default now(),
    -- A derived projection of this exact version, never shared across cases or labs.
    cache       jsonb,
    cache_key   text,
    primary key (lab_id, case_id)
);

create table ws.case_files (
    lab_id     uuid not null,
    case_id    text not null,
    path       text not null check (char_length(path) between 1 and 200),
    body       text not null,
    sha256     text not null,
    immutable  boolean not null default false,
    version    integer not null,
    primary key (lab_id, case_id, path),
    foreign key (lab_id, case_id) references ws.cases(lab_id, case_id) on delete cascade
);

-- Frozen records and archived input versions are write-once. They are never updated, and they are removed
-- only by the cascade that deletes their whole case (trigger depth 2 or more), never by a direct statement.
create function ws.protect_immutable() returns trigger language plpgsql as $$
begin
    if old.immutable and (tg_op = 'UPDATE' or pg_trigger_depth() < 2) then
        raise exception 'immutable case record' using errcode = 'P0001';
    end if;
    if tg_op = 'DELETE' then return old; end if;
    return new;
end $$;
create trigger case_files_immutable before update or delete on ws.case_files
    for each row execute function ws.protect_immutable();

-- A contribution a lab is preparing. It stays in the lab's own workspace until a lab reviewer approves it.
create table ws.contribution_requests (
    id             uuid primary key default gen_random_uuid(),
    lab_id         uuid not null references core.labs(id) on delete cascade,
    case_uid       uuid not null,
    prepared_by    uuid not null references core.users(id),
    prepared_at    timestamptz not null default now(),
    terms_version  text not null,
    purposes       jsonb not null,
    payload        jsonb not null,
    payload_sha256 text not null,
    state          text not null default 'awaiting_lab_review'
                   check (state in ('awaiting_lab_review', 'declined', 'cancelled', 'submitted')),
    reviewed_by    uuid references core.users(id),
    reviewed_at    timestamptz,
    receipt_id     uuid
);
create index on ws.contribution_requests (lab_id, prepared_at);

-- ---------------------------------------------------------------- row-level security
alter table core.labs enable row level security;
alter table core.memberships enable row level security;
alter table core.invites enable row level security;
alter table core.audit enable row level security;
alter table core.jobs enable row level security;
alter table ws.cases enable row level security;
alter table ws.case_files enable row level security;
alter table ws.contribution_requests enable row level security;

-- Membership checks used inside policies run as the owner, so a policy never recurses into itself.
create function core.is_active_member(lab uuid) returns boolean
language sql stable security definer set search_path = core, pg_temp as $$
    select exists (select 1 from core.memberships m join core.labs l on l.id = m.lab_id
                   where m.lab_id = lab and m.user_id = core.app_user() and m.revoked_at is null
                     and (m.expires_at is null or m.expires_at > now()) and l.deleted_at is null)
$$;

create policy labs_member_read on core.labs for select to helios_app
    using (deleted_at is null and core.is_active_member(id));
create policy labs_owner_update on core.labs for update to helios_app
    using (id = (select core.current_lab()) and (select core.current_role_name()) = 'owner')
    with check (id = (select core.current_lab()));

create policy memberships_read on core.memberships for select to helios_app
    using (user_id = core.app_user() or lab_id = (select core.current_lab()));
create policy memberships_owner_write on core.memberships for update to helios_app
    using (lab_id = (select core.current_lab()) and (select core.current_role_name()) = 'owner')
    with check (lab_id = (select core.current_lab()));

create policy invites_owner on core.invites for all to helios_app
    using (lab_id = (select core.current_lab()) and (select core.current_role_name()) = 'owner')
    with check (lab_id = (select core.current_lab()) and (select core.current_role_name()) = 'owner');

create policy audit_insert on core.audit for insert to helios_app
    with check (lab_id is null or lab_id = (select core.current_lab()));
create policy audit_read on core.audit for select to helios_app
    using (lab_id = (select core.current_lab()) and (select core.current_role_name()) in ('owner', 'reviewer'));

create policy jobs_lab on core.jobs for select to helios_app using (lab_id = (select core.current_lab()));
create policy jobs_enqueue on core.jobs for insert to helios_app
    with check (lab_id = (select core.current_writer_lab()) and created_by = core.app_user());

create policy jobs_worker on core.jobs for all to helios_worker using (true) with check (true);

create policy cases_read on ws.cases for select to helios_app using (lab_id = (select core.current_lab()));
create policy cases_insert on ws.cases for insert to helios_app
    with check (lab_id = (select core.current_writer_lab()));
create policy cases_update on ws.cases for update to helios_app
    using (lab_id = (select core.current_writer_lab())) with check (lab_id = (select core.current_writer_lab()));

create policy files_read on ws.case_files for select to helios_app using (lab_id = (select core.current_lab()));
create policy files_insert on ws.case_files for insert to helios_app
    with check (lab_id = (select core.current_writer_lab()));
create policy files_update on ws.case_files for update to helios_app
    using (lab_id = (select core.current_writer_lab())) with check (lab_id = (select core.current_writer_lab()));
create policy files_delete on ws.case_files for delete to helios_app
    using (lab_id = (select core.current_lab()));

create policy contrib_read on ws.contribution_requests for select to helios_app
    using (lab_id = (select core.current_lab()));
create policy contrib_insert on ws.contribution_requests for insert to helios_app
    with check (lab_id = (select core.current_writer_lab()) and prepared_by = core.app_user());
create policy contrib_update on ws.contribution_requests for update to helios_app
    using (lab_id = (select core.current_writer_lab())) with check (lab_id = (select core.current_writer_lab()));

-- ---------------------------------------------------------------- narrow entry points
-- Creating a lab makes its creator the owner in the same statement.
create function core.create_lab(lab_name text) returns uuid
language plpgsql security definer set search_path = core, pg_temp as $$
declare who uuid := core.app_user(); new_id uuid; owned integer;
begin
    if who is null or not exists (select 1 from core.users where id = who and email_verified and disabled_at is null) then
        raise exception 'a verified account is required' using errcode = 'P0001';
    end if;
    select count(*) into owned from core.labs where created_by = who and deleted_at is null;
    if owned >= 5 then raise exception 'lab limit reached' using errcode = 'P0001'; end if;
    insert into core.labs (name, created_by) values (lab_name, who) returning id into new_id;
    insert into core.memberships (lab_id, user_id, role) values (new_id, who, 'owner');
    insert into core.audit (lab_id, actor, action, object_type) values (new_id, who, 'lab.create', 'lab');
    return new_id;
end $$;

create function core.accept_invite(token bytea) returns uuid
language plpgsql security definer set search_path = core, pg_temp as $$
declare who uuid := core.app_user(); inv core.invites;
begin
    if who is null or not exists (select 1 from core.users where id = who and email_verified and disabled_at is null) then
        raise exception 'a verified account is required' using errcode = 'P0001';
    end if;
    select * into inv from core.invites where token_sha256 = token for update;
    if not found or inv.used_at is not null or inv.expires_at <= now()
       or exists (select 1 from core.labs where id = inv.lab_id and deleted_at is not null) then
        raise exception 'this invitation is no longer valid' using errcode = 'P0001';
    end if;
    insert into core.memberships (lab_id, user_id, role) values (inv.lab_id, who, inv.role)
        on conflict (lab_id, user_id) do update set role = excluded.role, revoked_at = null, expires_at = null
        where core.memberships.role <> 'owner';
    update core.invites set used_at = now(), used_by = who where token_sha256 = token;
    insert into core.audit (lab_id, actor, action, object_type, detail)
        values (inv.lab_id, who, 'membership.accept', 'membership', jsonb_build_object('role', inv.role));
    return inv.lab_id;
end $$;

-- Deleting a case removes its files, immutable ones included, and leaves a content-free tombstone.
create function ws.delete_case(target text) returns boolean
language plpgsql security definer set search_path = core, ws, pg_temp as $$
declare lab uuid := core.current_lab(); ref uuid;
begin
    if lab is null or core.current_role_name() not in ('owner', 'reviewer') then
        raise exception 'not permitted' using errcode = 'P0001';
    end if;
    select uid into ref from ws.cases where lab_id = lab and case_id = target for update;
    if not found then return false; end if;
    delete from ws.cases where lab_id = lab and case_id = target;
    insert into core.tombstones (lab_id, object_type, object_ref) values (lab, 'case', ref::text);
    insert into core.audit (lab_id, actor, action, object_type, object_ref)
        values (lab, core.app_user(), 'case.delete', 'case', ref::text);
    return true;
end $$;

-- Closing a lab hides it at once; the retention sweep removes its rows later.
create function core.close_lab() returns boolean
language plpgsql security definer set search_path = core, ws, pg_temp as $$
declare lab uuid := core.current_lab();
begin
    if lab is null or core.current_role_name() <> 'owner' then
        raise exception 'not permitted' using errcode = 'P0001';
    end if;
    update core.labs set deleted_at = now() where id = lab;
    insert into core.tombstones (lab_id, object_type, object_ref) values (lab, 'lab', lab::text);
    insert into core.audit (lab_id, actor, action, object_type) values (lab, core.app_user(), 'lab.close', 'lab');
    return true;
end $$;

-- Retention sweep, run by the worker. Returns counts only.
create function core.sweep(session_grace interval, lab_grace interval, audit_keep interval) returns jsonb
language plpgsql security definer set search_path = core, ws, pg_temp as $$
declare s integer; l integer; a integer; st integer; lab record;
begin
    delete from core.sessions where expires_at < now() - session_grace or revoked_at < now() - session_grace;
    get diagnostics s = row_count;
    delete from core.login_states where expires_at < now();
    get diagnostics st = row_count;
    l := 0;
    for lab in select id from core.labs where deleted_at is not null and deleted_at < now() - lab_grace loop
        delete from core.labs where id = lab.id;
        l := l + 1;
    end loop;
    delete from core.audit where at < now() - audit_keep;
    get diagnostics a = row_count;
    return jsonb_build_object('sessions', s, 'login_states', st, 'labs', l, 'audit', a);
end $$;

-- ---------------------------------------------------------------- privileges
grant usage on schema core, ws to helios_app;
grant usage on schema core to helios_worker;

-- Column grants, not table grants: a table-level UPDATE cannot be narrowed afterwards by revoking a column.
-- The web role can never make itself an operator, reclassify a lab, mark a case as synthetic after the
-- fact, or rewrite an invitation.
grant select, insert on core.users to helios_app;
grant update (email, email_verified, display_name, last_login_at) on core.users to helios_app;
grant select, insert, update, delete on core.sessions, core.login_states to helios_app;
grant select on core.labs to helios_app;
grant select on core.memberships to helios_app;
grant update (revoked_at, expires_at) on core.memberships to helios_app;
grant select, insert on core.invites to helios_app;
grant select, insert on core.audit to helios_app;
grant select on core.public_stats to helios_app;
grant select, insert on ws.cases to helios_app;
grant update (version, updated_at, bytes, frozen, listing, cache, cache_key) on ws.cases to helios_app;
grant select, insert, update, delete on ws.case_files to helios_app;
grant select, insert on ws.contribution_requests to helios_app;
grant update (state, reviewed_by, reviewed_at) on ws.contribution_requests to helios_app;

grant select, insert, update on core.jobs to helios_worker;
grant insert on core.audit to helios_worker;
grant select, insert, update on core.public_stats to helios_worker;
grant select on core.tombstones to helios_worker;

revoke all on function core.create_lab(text), core.accept_invite(bytea), core.close_lab(),
    core.sweep(interval, interval, interval), ws.delete_case(text) from public;
grant execute on function core.create_lab(text), core.accept_invite(bytea), core.close_lab(),
    ws.delete_case(text) to helios_app;
grant execute on function core.sweep(interval, interval, interval) to helios_worker;
