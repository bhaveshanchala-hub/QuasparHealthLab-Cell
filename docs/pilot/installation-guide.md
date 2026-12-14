# QHL pilot — installation guide (NumPy only)

The researcher vaccine workflow needs **only NumPy** on **Python 3.12**. You do **not**
need the full workspace install (`duckdb`, `rdkit`) for this pilot. The vaccine-cases page
runs entirely on your own machine; nothing is sent anywhere.

## Before you start

- Install **Python 3.12** if you do not have it (<https://www.python.org/downloads/>).
  Check with `python --version` (Windows) or `python3.12 --version` (macOS/Linux).
- Get the QHL project folder from your coordinator (a clone or a zip of the
  `claude/qhl-vaccine-case` branch).
  `<coordinator: insert the exact repo URL or distributed folder/zip the participant should use>`

Each block below creates a virtual environment, installs NumPy, and launches the server.
Run the commands from **inside the QHL project folder** (the one that contains the `src`
directory).

## Windows (PowerShell)

```powershell
cd path\to\QuasparHealthLab-Cell
py -3.12 -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install --upgrade pip
python -m pip install numpy==1.26.4
python src\workspace.py serve --port 8787
```

## macOS (Terminal)

```bash
cd path/to/QuasparHealthLab-Cell
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip
python -m pip install numpy==1.26.4
python src/workspace.py serve --port 8787
```

## Linux (bash)

```bash
cd path/to/QuasparHealthLab-Cell
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip
python -m pip install numpy==1.26.4
python src/workspace.py serve --port 8787
```

## Open the page

The server prints the address when it starts. In a browser on the **same machine**, open:

```
http://127.0.0.1:8787/vaccine-cases
```

You should see **Helios Lab · Tumour-vaccine cases** with a list of cases on the left.

## Stop the server

In the terminal where it is running, press **Ctrl + C**. Your cases are saved and will
still be there the next time you start it with the same settings.

## Notes

- The page is loopback-only (`127.0.0.1`); it is not reachable from other computers.
- To keep each participant's cases separate and make resets easy, the coordinator may add
  a work directory, e.g. `python src/workspace.py --work-dir ./pilot-work/P1 serve --port 8787`.
  Private case files are stored there, **outside Git**.
- If port `8787` is already in use, pick another (for example `--port 8788`) and open the
  matching address.
