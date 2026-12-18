-- Incident response: the operator may end every session at once (members sign in again), and nothing more.
-- The operator role still cannot see the sessions table: not a token hash, not who is signed in, not even
-- whether a row exists. It can call this one function, which runs as the owner and returns a count.
create function core.end_all_sessions() returns integer
language plpgsql security definer set search_path = core, pg_temp as $$
declare ended integer;
begin
    update core.sessions set revoked_at = now() where revoked_at is null;
    get diagnostics ended = row_count;
    return ended;
end
$$;
revoke all on function core.end_all_sessions() from public;
grant execute on function core.end_all_sessions() to helios_operator;
