"""Start the local Helios case workspace from an extracted package."""
import argparse
import errno
import importlib.metadata
import importlib.util
import os
from pathlib import Path, PureWindowsPath
import re
import subprocess
import sys
import threading
import webbrowser

ROOT = Path(__file__).resolve().parents[1]
VENV = ROOT / ".venv"
NUMPY = "numpy==1.26.4"


def options(argv):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("code", nargs="?", default="Studio")
    parser.add_argument("port", nargs="?", type=int, default=8787)
    args = parser.parse_args(argv)
    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_-]{0,63}", args.code) or PureWindowsPath(args.code).is_reserved():
        parser.error("Use a short workspace code such as Studio, P1 or REHEARSAL.")
    if not 1 <= args.port <= 65535:
        parser.error("Choose a port from 1 to 65535.")
    return args


def work_folder(home, code):
    """Cases live under ~/Helios. A folder made by an earlier version (~/qhl-pilot) keeps being used where
    it is, so nobody's cases move or disappear when they update."""
    work, earlier = home / "Helios" / code, home / "qhl-pilot" / code
    return earlier if earlier.is_dir() and not work.exists() else work


def bootstrap():
    python = VENV / ("Scripts/python.exe" if os.name == "nt" else "bin/python")
    if not python.is_file() or not (VENV / "pyvenv.cfg").is_file():
        print("Preparing Helios for the first time...", flush=True)
        subprocess.run([sys.executable, "-I", "-m", "venv", VENV], check=True)
    command = [str(python), "-I", str(Path(__file__).resolve()), *sys.argv[1:]]
    if os.name == "nt":
        # Keep the console open until the local server exits.
        return subprocess.call(command)
    os.execv(python, command)


def main():
    args = options(sys.argv[1:])
    if sys.version_info[:2] != (3, 12):
        raise SystemExit("Helios needs Python 3.12. Check your installation and the package's .venv folder.")
    if Path(sys.prefix).resolve() != VENV.resolve():
        return bootstrap()
    try:
        installed = importlib.metadata.version("numpy")
    except importlib.metadata.PackageNotFoundError:
        installed = None
    if installed != NUMPY.split("==")[1]:
        print("Installing NumPy. This step needs an internet connection on first launch.", flush=True)
        subprocess.run([sys.executable, "-I", "-m", "pip", "install", "--disable-pip-version-check",
                        "--only-binary=:all:", NUMPY], check=True)

    work = work_folder(Path.home(), args.code)
    if work.is_symlink() or work.is_junction():
        raise SystemExit("Choose a workspace folder that is not a link.")
    work.mkdir(mode=0o700, parents=True, exist_ok=True)
    sys.path.insert(0, str(ROOT / "src"))
    import workspace
    # The vaccine UI does not use the standalone drug-response demo or its checkpoints.
    models = workspace.load_models(work_dir=work) if importlib.util.find_spec("rdkit") else workspace.UnavailableModels()
    # make_server binds and starts listening before opening a browser tab.
    with workspace.make_server(models, host="127.0.0.1", port=args.port, work_dir=work) as server:
        # Match the CLI's background warm-up. Search and warm-up share the same index.
        import studio_research
        threading.Thread(target=studio_research.warm, daemon=True).start()
        url = f"http://127.0.0.1:{args.port}/vaccine-cases"
        if args.code.lower() != "studio":
            url += "?advanced=1"
        print(f"Open {url}\nWorkspace folder: {work}\nPress Ctrl+C to stop Helios.", flush=True)
        if "1" not in (os.environ.get("HELIOS_NO_BROWSER"), os.environ.get("QHL_NO_BROWSER")):
            threading.Thread(target=webbrowser.open, args=(url,), daemon=True).start()
        server.serve_forever()


if __name__ == "__main__":
    try:
        sys.exit(main())
    except KeyboardInterrupt:
        pass
    except (OSError, subprocess.CalledProcessError, ImportError) as exc:
        if getattr(exc, "errno", None) == errno.EADDRINUSE:
            sys.exit("This port is already in use. Close the other server or choose a different port.")
        sys.exit(f"Helios could not start. {exc}")
