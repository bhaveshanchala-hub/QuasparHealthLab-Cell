"""The one place the hosted service imports the tested local engine. Nothing is copied or re-implemented."""
import hashlib
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

import qhl_studio  # noqa: E402
import sample_map  # noqa: E402
import studio_bundle  # noqa: E402
import studio_drafts  # noqa: E402
import studio_research  # noqa: E402
import vaccine_case as vc  # noqa: E402

import vaccine_benchmark as vb  # noqa: E402
from helios_display_recognition import T_CELL_SOURCES  # noqa: E402

CaseError = vc.CaseError


def _key():
    """A digest of every engine source file, so any change to the engine changes the key."""
    h = hashlib.sha256()
    for path in sorted(SRC.glob("*.py")):
        h.update(path.name.encode() + b"\0" + path.read_bytes())
    return h.hexdigest()[:20]


# Identifies the exact engine code. Stored with every freeze and used to invalidate derived projections.
ENGINE_KEY = _key()
