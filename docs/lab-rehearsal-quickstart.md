# Practice rehearsal: laboratory quickstart

This is a practice run of a blinded study between your laboratory and the Helios coordinator, using **invented
data only**. It takes about 30–45 minutes of your time, spread over the few hours or days it takes to exchange
files. Everything runs on your own computer. You send the coordinator three small files and the practice
`profiles.csv`, and receive three files back. Please do not enter any real model codes or data.

We want to learn where the instructions fail. If you get stuck, note **the first step where you needed help**,
then ask your coordinator.

Pinned version: commit `0e0a85b3b48ce134b71e734dcfa4e39cce4f0df8`. Every command below uses it. (The copy of this
page inside that download predates the pin; follow this page.)

## 1. What you need

- **Python 3.12**, from <https://www.python.org/downloads/> (choose a 3.12.x installer).
  - Windows: the installer also installs the `py` launcher. Check in PowerShell: `py -3.12 --version`
  - macOS: check in Terminal: `python3.12 --version`
- A web browser (Chrome, Edge, Firefox or Safari).
- Internet access for the one-time download and install (about 100 MB). No Git and no administrator rights are
  needed. The app itself runs offline on `127.0.0.1` and is not reachable from other computers.

## 2. Download and install (once)

**Windows PowerShell**

```powershell
cd $HOME
$C = "0e0a85b3b48ce134b71e734dcfa4e39cce4f0df8"
curl.exe -L -o qhl-rehearsal.zip "https://github.com/bhaveshanchala-hub/QuasparHealthLab-Cell/archive/$C.zip"
tar -xf qhl-rehearsal.zip
cd "QuasparHealthLab-Cell-$C"
py -3.12 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements-workspace.txt
```

**macOS Terminal**

```bash
cd ~
C=0e0a85b3b48ce134b71e734dcfa4e39cce4f0df8
curl -L -o qhl-rehearsal.zip "https://github.com/bhaveshanchala-hub/QuasparHealthLab-Cell/archive/$C.zip"
tar -xf qhl-rehearsal.zip
cd "QuasparHealthLab-Cell-$C"
python3.12 -m venv .venv
.venv/bin/python -m pip install -r requirements-workspace.txt
```

The folder `QuasparHealthLab-Cell-<commit>` in your home folder is your install. Keep it until the rehearsal is
finished.

## 3. Start the app

In the same window, from that folder:

- Windows: `.\.venv\Scripts\python.exe src\workspace.py serve --site lab`
- macOS: `.venv/bin/python src/workspace.py serve --site lab`

Open <http://127.0.0.1:8765/cases> in your browser. The page header says **Laboratory install**. Leave the
terminal window open while you work.

## 4. Do the rehearsal

1. **The first click: Create a case.** Type any title, tick **Practice with invented inputs**, then choose
   **Create**.
2. Click **Download practice files (invented, SYNTHETIC)** and unzip the downloaded file (double-click it). The
   folder `SYNTHETIC-practice-files` holds `models.csv`, `panel.csv`, `profile_header.txt` and `profiles.csv`.
3. Use **Upload models.csv**, **Upload panel.csv** and **Upload profile_header.txt** to add those three files, then
   choose **Check feasibility**. The check reads *Could not verify*. That is expected: only the coordinator holds
   the frozen model. The page lists what it checked and what the coordinator still has to verify.
4. From now on, the box at the top of the case says what to do **Next**. There is one thing to do at a time:

| When the page says | Do this |
|---|---|
| **Send handoff to coordinator** | Click it. Send the downloaded file (`SYNTHETIC-…-step1-metadata-for-coordinator.zip`) to the coordinator by e-mail, as it is. |
| **Wait for the coordinator's verification report, then import it** | When the coordinator's file arrives, click **Import the verification report** and choose it. |
| **Send profiles.csv to coordinator, then import the lock record they return** | Send `profiles.csv` from the practice files folder to the coordinator. When the lock file arrives, click **Import the lock record** and choose it. The page shows the lock fingerprint and the plate map. The picks are not on your computer. |
| **Acknowledge this lock** | Click it. In the box, type a timestamp reference (for practice, "practice, no real timestamp"), then click **Acknowledge the lock**. |
| **Send acknowledgement to coordinator** | Click it and send the downloaded file. |
| **Practice case: download the invented outcomes…** | Click **Release outcomes**. Click **Download invented outcomes for this practice case**, then **Release tumour_response.csv** and choose the file you just downloaded. A release is final. |
| **Send released outcomes to coordinator, then import the result they return** | Click it and send the downloaded file. When the result arrives, click **Import the result** and choose it. |
| **Read the result** | Done. The result is labelled SYNTHETIC PRACTICE, and the picks are shown now. |

Send every file exactly as downloaded: do not unzip, rename or edit it. If you import a file into the wrong case,
or import the same file twice, the page says so and nothing changes.

## 5. Closing and coming back

Stop the app with **Ctrl+C** in the terminal, or close the window. To come back, open a terminal, go to the
folder and start the app again:

- Windows: `cd "$HOME\QuasparHealthLab-Cell-0e0a85b3b48ce134b71e734dcfa4e39cce4f0df8"`, then `.\.venv\Scripts\python.exe src\workspace.py serve --site lab`
- macOS: `cd ~/QuasparHealthLab-Cell-0e0a85b3b48ce134b71e734dcfa4e39cce4f0df8`, then `.venv/bin/python src/workspace.py serve --site lab`

Open <http://127.0.0.1:8765/cases> again. Your case is in the **Cases** list, at the step where you left it. Your
cases are kept in `.data-cache/workspace/cases` inside that folder.

## 6. What to send back

When you finish, or stop, please tell your coordinator:

1. the first step where you needed help (or "none");
2. anything that was unclear, even if you worked it out;
3. roughly how long it took, and whether you used Windows or macOS.
