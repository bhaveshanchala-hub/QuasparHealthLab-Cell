"""A stand-in Helios coordinator for checking the LABORATORY's side on machines without the frozen bundle (CI runners).

    python tests/replay_coordinator.py STORE handoff  FILE OUTDIR   -> writes the lock transfer file, prints its path
    python tests/replay_coordinator.py STORE ack      FILE
    python tests/replay_coordinator.py STORE release  FILE OUTDIR   -> scores once, writes the result file, prints its path

It uses the same coordinator install code as `src/workspace.py serve --site coordinator` (CaseStore.import_transfer,
Case.transfer, Case.score), with one difference: there is no frozen bundle, so it cannot verify eligibility and it
does not run the model. The lock is REPLAYED: the SYNTHETIC example's fixed-seed picks written in the real lock
format and marked "replayed". It is never model inference and is only for practice cases. A real coordinator uses
`serve --site coordinator` with the bundle (docs/lab-rehearsal-quickstart.md)."""
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import screen_case as sc  # noqa: E402


def main(argv):
    store_dir, cmd, file = Path(argv[0]), argv[1], Path(argv[2])
    store = sc.CaseStore(store_dir, store_dir / "no-bundle")
    store.set_site("coordinator")
    data = file.read_bytes()
    man, _ = sc.read_transfer(data)
    if not man["synthetic"]:
        sys.exit("refused: the replay coordinator handles SYNTHETIC practice cases only")
    if cmd == "handoff":
        case, note = store.import_transfer(data)
        if not (case.lock_dir / "record.json").exists():
            sc._example_lock(case.inputs, case.lock_dir, sc._now())        # REPLAYED, not model output
        name, z = case.transfer("lock", "coordinator")
    elif cmd == "ack":
        store.import_transfer(data, man["case_id"])
        return 0
    elif cmd == "release":
        case, note = store.import_transfer(data, man["case_id"])
        if not (case.dir / "result.json").exists():
            case.score("coordinator")
        name, z = case.transfer("result", "coordinator")
    else:
        sys.exit(__doc__)
    out = Path(argv[3]) / name
    out.write_bytes(z)
    print(out)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
