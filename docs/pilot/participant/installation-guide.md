# Helios pilot — setup for the coordinator

Prepare the application on a separate coordinator-managed account before timing.
Keep the checkout, scoring guide and observations out of participant access.
The full repository contains both tasks' answers. Participants need the open
browser window, their assigned task sheet and its candidate file. Release
the matching observations only after the participant saves the order.

The researcher vaccine workflow needs **only NumPy** on **Python 3.12**. You do **not**
need the full workspace install (`duckdb`, `rdkit`) for this pilot. The vaccine-cases page
runs entirely on your own machine; nothing is sent anywhere.

## Before you start

- Install **Python 3.12** if you do not have it (<https://www.python.org/downloads/>).
  Check with `python --version` (Windows) or `python3.12 --version` (macOS/Linux).
- Use one tested checkout of the [Helios repository](https://github.com/bhaveshanchala-hub/QuasparHealthLab-Cell)
  for all sessions. Record the full commit before starting.
- The examples below use P1. Choose a fresh directory outside the repository
  for each participant. Use a separate directory for the coordinator rehearsal.

## Easiest path — the one-step launcher

The `pilot/` folder ships a launcher that does every step below for you: it finds
Python 3.12, creates the virtual environment, installs NumPy once, and starts the
server. Run it from **inside the Helios project folder** (the one that contains the
`src` directory).

- **macOS / Linux:** in Terminal run `./pilot/launch.sh P1`.
- **Windows:** in a Command Prompt run `pilot\launch-windows.bat P1`.

The argument is the participant id. Always pass it for a pilot session: with an id
the launcher opens the pilot workflow (`/vaccine-cases?advanced=1`). Without one
(for example on a double-click) it opens the separate Helios Studio interface,
which the task cards do not use.

The launcher prints the address and tries to open the browser for you. To stop it,
press **Ctrl + C** in its window. Each participant id gets its own work directory
under `Helios/` in your home folder, so cases stay separate.

If you prefer to run the steps yourself, or the launcher cannot find Python 3.12,
use the manual blocks below.

## Manual setup

Each block below creates a virtual environment, installs NumPy, and launches the server.
Run the commands from **inside the Helios project folder** (the one that contains the `src`
directory).

### Windows (PowerShell)

```powershell
cd path\to\QuasparHealthLab-Cell
py -3.12 -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install --upgrade pip
python -m pip install numpy==1.26.4
python src\workspace.py --work-dir "$HOME/Helios/P1" serve --port 8787
```

### macOS (Terminal)

```bash
cd path/to/QuasparHealthLab-Cell
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip
python -m pip install numpy==1.26.4
python src/workspace.py --work-dir "$HOME/Helios/P1" serve --port 8787
```

### Linux (bash)

```bash
cd path/to/QuasparHealthLab-Cell
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip
python -m pip install numpy==1.26.4
python src/workspace.py --work-dir "$HOME/Helios/P1" serve --port 8787
```

## Open the page

The server prints the address when it starts. In a browser on the **same machine**, open:

```
http://127.0.0.1:8787/vaccine-cases?advanced=1
```

You should see **Helios Lab · Tumour-vaccine cases** with a list of cases on the left.
The address without `?advanced=1` shows Helios Studio; its **Advanced tools** link
leads back here.

## Stop the server

In the terminal where it is running, press **Ctrl + C**. Your cases are saved and will
still be there the next time you start it with the same settings.

## Notes

- The page is loopback-only (`127.0.0.1`); it is not reachable from other computers.
- To keep each participant's cases separate and make resets easy, the coordinator uses a new
  work directory for each participant.
  Private case files are stored there, **outside Git**.
- If port `8787` is already in use, pick another (for example `--port 8788`) and open the
  matching address.
