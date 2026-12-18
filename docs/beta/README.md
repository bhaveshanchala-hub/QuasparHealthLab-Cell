# Helios Studio research beta

Everything about the public research beta is in this folder. Nothing here is deployed: there is no public
address. The hosted service has only ever run in a container on the development machine.

| Document | What it answers |
|---|---|
| [RELEASE.md](RELEASE.md) | What can be released, what is held, and what remains before a public launch |
| [PROGRESS.md](PROGRESS.md) | The checklist against the implementation brief, section by section |
| [ACCURACY.md](ACCURACY.md) | Three scorecards kept apart: record correctness, literature retrieval, ranking |
| [PERFORMANCE.md](PERFORMANCE.md) | Before and after timings, the misses, and what was not measured |
| [MODEL-AND-DATA-USE.md](MODEL-AND-DATA-USE.md) | What orders targets, what any model has seen, and the rules for changing either |
| [DATA-FLOW.md](DATA-FLOW.md) | Where data goes, in each of the three ways of using Helios |
| [RIGHTS-AUDIT.md](RIGHTS-AUDIT.md) | Licences and distribution rights of everything in a public asset |
| [INCIDENT-RUNBOOK.md](INCIDENT-RUNBOOK.md) | What an operator does when something goes wrong |
| [../../hosted/deploy/README.md](../../hosted/deploy/README.md) | Running, migrating, backing up, restoring and measuring the hosted service |

Machine-readable results: `accuracy/` (scorecards), `perf/` (timings, every duration in the `-raw` files),
`audit/` (dependency scans before and after the upgrade).

## Start it

The desktop application, on your own computer. Needs Python 3.12; the first start installs NumPy.

```bash
python pilot/build_studio.py /tmp/helios-out
```

Extract `/tmp/helios-out/Helios-Studio.zip` to a new folder and start it with `Start Helios.bat`
(Windows) or `bash "Start Helios.command"` (macOS, Linux). `Helios-Preview.html` in the same folder is a
single file that opens in any browser with the synthetic sample.

The hosted service, on your own machine. Needs Docker with the compose plugin.

```bash
sh hosted/deploy/start-dev.sh
```

It serves `http://127.0.0.1:8080` with a development sign-in fixture of invented researchers. Stop it and
remove its data:

```bash
sh hosted/deploy/start-dev.sh down
```

## Test it

The desktop engine and Studio (NumPy only):

```bash
for t in tests/test_qhl_studio.py tests/test_studio_ranking.py tests/test_studio_drafts.py tests/test_studio_research.py tests/test_studio_eval.py tests/test_studio_scorecard.py tests/test_vaccine_case.py; do python "$t" || break; done
```

```bash
python tests/check_studio_package.py
```

The hosted service (PostgreSQL 16 and `hosted/requirements.txt`; see the operations guide for the
environment variables):

```bash
for t in test_hosted test_pipeline test_backup test_serve test_records; do python hosted/tests/$t.py || break; done
```

```bash
python hosted/tests/run_browser.py
```

The running container, end to end:

```bash
python -m hosted.deploy.smoke http://127.0.0.1:8080
```

## Three things this beta does not do

- It does not rank with a learned model. The order is the binding value the researcher supplied. The one
  learned ranker that was evaluated missed its registered bar, and that result stands unchanged.
- It does not learn from use. Nothing a researcher uploads, clicks, orders or saves becomes a training
  label. The only route is the optional "Contribute reviewed results" action, which is switched off.
- It does not claim a probability, a treatment recommendation or vaccine efficacy.
