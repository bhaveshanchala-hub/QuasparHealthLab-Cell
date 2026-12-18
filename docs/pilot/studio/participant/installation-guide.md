# Installing Helios Studio for the session

You need this only for the Helios task. For the other task you use your own tools.

Python 3.12 is the only prerequisite. Helios installs into a folder of its own, downloads one
package the first time it starts, and then runs with no network connection. It makes no changes
outside its own folder and the `qhl-pilot` folder in your home directory.

## 1. Unpack

Extract `Helios-Studio.zip` somewhere you can find again — the desktop is fine.

## 2. Start it

- **Windows:** double-click `Start Helios.bat`.
- **macOS:** right-click `Start Helios.command`, choose *Open*, then *Open* again at the warning.
- **Linux:** `bash "Start Helios.command"` in the extracted folder.

The first start creates a `.venv` folder and installs `numpy==1.26.4`. That takes a minute or
two. Later starts are immediate.

Your browser opens `http://127.0.0.1:8787/vaccine-cases`. If it does not open by itself, type
that address in.

## 3. Check it works

You should see the Helios home screen with a turning sphere and an upload panel. Nothing else
needs to be set up.

If you would rather confirm it before the session, click **Load the sample case** on the home
screen, look at it, and then delete it from the sidebar. The sample is not one of the pilot
cases, so this will not spoil anything.

## 4. Stopping

Close the browser tab and the terminal window the launcher opened. To remove Helios afterwards,
delete the extracted folder and the `qhl-pilot` folder in your home directory.

## If it does not start

Tell the coordinator; do not spend session time on it. Common causes:

| Symptom | Cause |
|---|---|
| `python: command not found` | Python 3.12 is not on your PATH |
| The browser shows nothing at 8787 | Another program holds port 8787 — the launcher prints the port it used; use that one |
| macOS refuses to open the file | It was double-clicked instead of right-click → *Open* |

We can also run the session on a machine we bring. Nothing is lost by that.
