# Performance

What was measured, on what, before and after, with the misses. Every number here comes from a file in
`docs/beta/perf/`; nothing is estimated. Measured 2026-12-18.

## Read this first

- **Every provisional goal was met in every run**, including the run before any optimisation.
- **With one user, the gains are large and repeat**: saving a draft went from 72 ms to 15–17 ms, the first
  open of a 1,000-target case from 1.0 s to 0.12 s, exports roughly halved, and the 40 ms wait on small
  answers is gone.
- **With ten users, no improvement is claimed.** Three runs of the same application code differ by three
  to six times at the median for save, export and import. The cause was found and measured: the two web
  processes do not share connections evenly. Two attempts to fix it were measured, did not help, and were
  not kept.
- **One thing got slower: import.** 17% to 44% slower for a 1,000-target case across the three runs,
  because the case description is now written once at import instead of on first open. Import plus first
  open together is faster in every run.
- **Two goals are missed at 1,000 targets** (not the 20-target size the goals are set for): a draft edit
  takes 0.16–0.28 s to show, and import to a usable table takes 2.3–3.4 s when ten others are working.
- **The dependency upgrade did not change speed.** The third run, on the final image with the upgraded
  libraries, was slower for import and export than the first two. The old and new images were then run
  alternately on the same work and overlap; the difference is this machine's run-to-run variation.
- **No wrong answer in any run**: 44,000 timed requests across four runs, about 81,000 background requests
  during browser timing, 0 unexpected errors, 0 incorrect answers, 0 cross-tenant answers. Three requests
  were answered "busy, try again" (one before, two in run 3); that is the designed limit on simultaneous
  imports and is counted separately from errors.

## Method

| | |
|---|---|
| Machine | one shared machine, 4 CPUs, 15 GB; the load generator, the browser and the service all run on it |
| Service | the production container image (two web processes, PostgreSQL 16), started by `compose.bench.yml` |
| Data | synthetic cases only, from the development sign-in fixture |
| Correctness | every answer is compared with the expected answer for that user and that case; a mismatch is counted as incorrect, separately from errors |
| Warm requests | 2,200 per endpoint per run (200 at one user, 1,000 each at 10 and 50) |
| Runs | one before, three after. Runs 1 and 2 are the image from `087ac70`; run 3 is the final image. No application code differs between them, only three library versions |
| Sizes | 20, 200 and 1,000 targets; 1,001 targets, 5,000 targets and a 6 MB upload are refused and reported separately |
| Commands | `hosted/deploy/README.md`, "Measuring it" |

| File | What | Code |
|---|---|---|
| `latency-before.json` | baseline, 16:26Z | commit `cfa3136`, started with plain `uvicorn --workers 2` |
| `latency-after.json` | after, run 1, 17:23Z | image built from `087ac70` |
| `latency-after-run2.json` | after, run 2, 20:08Z, after the machine was restarted | same image |
| `latency-after-run3.json` | after, run 3, 20:34Z | **final image**, built from `15c9611`: the same application code with starlette, PyJWT and cryptography upgraded |
| `browser-after.json`, `browser-after-run2.json` | browser timings, 19:59Z and 20:03Z | image from `087ac70` |
| `browser-after-run3.json` | browser timings, 20:38Z | final image |
| `browser-earlier-image.json` | browser timings, 17:00Z | image from `4a4fd7a`; the page code did not change after it |
| `coldstart-after.json`, `coldstart-after-run2.json` | five restarts each | image from `087ac70`; final image |
| `engine-head-to-head.json` | the two images alternately on the same import and export work | both |
| `worker-balance-after.json` | how connections were shared | image from `087ac70` |
| `worker-balance-tried-own-sockets.json` | the same check with a change that was not kept | see below |
| `search-local.json`, `search-local-http.json` | desktop application search, before and after the kit's search patch | `a8aa906` and `67f79f0` |
| `public-rehearsal.json` | check of a production, no-sign-in instance behind the TLS proxy on one machine, 24 steps; not a public deployment | image from `f0aad25` |
| `sites-rehearsal.json` | the four-name layout (website, Studio, status address, documentation) behind one proxy on one machine under `helioslab.localhost` names, 44 steps; a routing check, not a timing and not a public deployment | image from `e947668` |
| `smoke.json`, `smoke-final-image.json`, `smoke-release-image.json` | end-to-end check of the container, 29 steps | image from `087ac70`; final image; release image (below) |

The `-raw` files hold every individual duration. There is no browser measurement from before the
optimisations: the browser harness was written with them, so browser timings have no baseline.

**The release image was rebuilt after these measurements.** An image scan (see `RELEASE.md`) led to one more
build: the base image's own packages updated, and the package installer removed (`f7dcf8d`). A later commit
changed only which configurations the service refuses to start with (`f839aaf`). The engine, the request
handling and the Python libraries are unchanged. The release image, built from `5817c9f`, was not put
through the full latency run again. It passes the 29-step end-to-end check, and one round of the engine
head-to-head on the `f7dcf8d` build matches the image it replaces (import work 139 against 125 ms at 200
targets, 811 against 818 ms at 1,000).

## Goals

95th percentile, ten users, 20-target case, warm. Milliseconds. For the two browser rows the three "after"
columns are the browser runs of 19:59Z, 20:03Z and 20:38Z.

| Goal | Limit | Before | After, run 1 | After, run 2 | After, run 3 | |
|---|---|---|---|---|---|---|
| Case-open API | 300 | 98 | 65 | 91 | 69 | met |
| Literature search API | 300 | 100 | 69 | 101 | 48 | met |
| Save draft API | 500 | 256 | 94 | 202 | 72 | met |
| Draft edit to visible evidence (browser) | 100 | not measured | 32 | 39 | 30 | met |
| Import to a usable table (browser) | 2,000 | not measured | 208 | 348 | 229 | met |
| Unexpected errors | under 0.5% | 0 | 0 | 0 | 0 | met |
| Incorrect, stale or cross-tenant answers | 0 | 0 | 0 | 0 | 0 | met |

## One user: what changed and repeats

Median / 95th percentile, milliseconds. Runs 1 and 2 agree to within about 15%. Run 3 agrees with them to
within about 20% for save and open, and is 5% to 35% slower for import and export (see below).

| | Targets | Before | After, run 1 | After, run 2 | After, run 3 |
|---|---|---|---|---|---|
| Save draft | 20 | 74 / 80 | 16 / 20 | 16 / 20 | 19 / 25 |
| | 200 | 178 / 250 | 43 / 65 | 49 / 57 | 54 / 60 |
| | 1,000 | 799 / 816 | 158 / 171 | 170 / 200 | 177 / 189 |
| First open after import | 20 | 35 / 40 | 9 / 11 | 10 / 11 | 10 / 12 |
| | 200 | 184 / 242 | 32 / 38 | 31 / 42 | 34 / 40 |
| | 1,000 | 1000 / 1020 | 125 / 140 | 120 / 153 | 119 / 166 |
| Open again | 20 | 11 / 15 | 9 / 12 | 9 / 12 | 10 / 13 |
| | 200 | 34 / 78 | 31 / 39 | 32 / 38 | 37 / 45 |
| | 1,000 | 139 / 155 | 117 / 146 | 130 / 141 | 129 / 141 |
| Export | 20 | 33 / 50 | 18 / 26 | 18 / 21 | 20 / 25 |
| | 200 | 177 / 229 | 87 / 130 | 86 / 127 | 114 / 173 |
| | 1,000 | 1171 / 1238 | 440 / 485 | 435 / 594 | 457 / 605 |
| **Import** | 20 | 37 / 44 | 41 / 47 | 39 / 46 | 47 / 62 |
| | 200 | 192 / 207 | 204 / 259 | 203 / 270 | **276 / 311** |
| | 1,000 | **823 / 906** | **1024 / 1033** | **966 / 1056** | **1184 / 1292** |
| Literature search | — | 13 / 56 | 7 / 9 | 8 / 11 | 9 / 11 |

What produced them:

1. **A 40 ms wait on every small answer.** Started with several processes, the server left a network
   setting on that made each small response wait for the client's acknowledgement. `hosted/serve.py`
   binds the socket itself; `hosted/tests/test_serve.py` shows the fault and the fix side by side.
2. **Opens, saves and exports answer from the stored description** instead of rebuilding it from the
   uploaded table each time. The description is keyed by a hash of the engine code, so a change to the
   engine discards every stored copy; the record scorecard checks the answers are the same.
3. **Draft save** validates against the stored description and writes one row.
4. **Import writes the description once** and returns that same text. This is why import is slower
   (17%, 24% and 44% at 1,000 targets in the three runs) and first open is eight times faster. Import and
   first open together went from 1.82 s to 1.09–1.30 s at 1,000 targets.

**Why run 3 is slower for import and export.** Run 3 used the final image, which differs from the earlier
one only in three upgraded libraries, none of them used by the import or export work. In run 3 the
server's own breakdown shows more time in that work and the same time in the database. To see whether the
upgrade was responsible, both images ran the same import and export work alternately, three rounds each,
with no web server and no database (`engine-head-to-head.json`):

| Median, milliseconds | Earlier image, three rounds | Final image, three rounds |
|---|---|---|
| Import work, 200 targets | 154, 149, 146 | 153, 126, 137 |
| Import work, 1,000 targets | 1028, 788, 824 | 784, 865, 886 |
| Export work, 200 targets | 71, 59, 56 | 69, 48, 53 |
| Export work, 1,000 targets | 427, 334, 355 | 372, 378, 381 |

The two images overlap, and one image differs from itself by up to 30% between rounds. The upgrade is not
the cause; the machine is shared and its speed moves by that much. Read the import and export columns
above as a range, with the slowest run as the honest figure for planning.

## Ten and fifty users: a range, not an improvement

Median / 95th percentile, milliseconds, 20-target case.

| | Before | After, run 1 | After, run 2 | After, run 3 |
|---|---|---|---|---|
| **10 users** open | 36 / 98 | 34 / 65 | 54 / 91 | 37 / 69 |
| search | 46 / 100 | 23 / 69 | 77 / 101 | 33 / 48 |
| save | 152 / 256 | 44 / 94 | 146 / 202 | 45 / 72 |
| export | 130 / 370 | 36 / 222 | 238 / 325 | 100 / 154 |
| import | 143 / 265 | 129 / 375 | 445 / 532 | 197 / 287 |
| **50 users** open | 204 / 393 | 164 / 396 | 163 / 385 | 158 / 402 |
| search | 239 / 381 | 156 / 209 | 139 / 289 | 206 / 261 |
| save | 550 / 847 | 212 / 273 | 186 / 483 | 259 / 342 |
| export | 1055 / 1565 | 516 / 662 | 494 / 1056 | 614 / 759 |
| import | 774 / 1247 | 1071 / 1256 | 800 / 1810 | 1213 / 1363 |

Run 1 looked like a clear win at ten users. Run 2, the same image, did not: save was no better than
before, and export and import were slower (import three times slower at the median). Run 3 fell between
them. Reporting run 1 alone would have been a claim the data does not support.

**The cause.** In run 2 the web container used about one CPU at ten users where run 1 used nearly two.
The service runs two processes behind one listening socket, and each connection stays with whichever
process accepted it. `python -m hosted.bench.balance` opens ten connections, uses them together and reads
the CPU time of each process:

| Ten connections | Rounds | Less-used process's share of the work | Rounds where it did under a quarter |
|---|---|---|---|
| opened together | 12 | 0.25 to 0.50, median 0.40 | 0 |
| opened one at a time | 12 | **0.00** to 0.50, median 0.28 | 3 |

An even split is 0.50. In two of twelve rounds one process did everything, and those rounds took 2.3–2.6 s
against 1.4 s for the fastest. Whether ten researchers land five and five or ten and none is chance, and
it decides whether a ten-user run is fast or slow. The baseline has the same arrangement, so its ten-user
numbers carry the same uncertainty.

**Two fixes were tried, measured, and not kept.** Accepting one connection per wake-up: shares still ranged
from 0.07 to 0.50 over sixteen rounds (printed, not kept as a file). A listening socket per process: 0.07 to 0.50, three of twelve rounds under a quarter
(`worker-balance-tried-own-sockets.json`). Neither is in the code. The launcher is the one the tests cover.

**What would fix it** is balancing by open connections: the edge proxy sending each request to the less
busy of two single-process instances. That changes the deployment layout and has not been built or
measured. At fifty users the medians improved in all three runs for search, save and export, and the
import median was slower than before in all three; the 95th percentiles did not improve consistently.

## In the browser

Chromium, timed inside the page from the click to the first painted frame with the result. Median / 95th
percentile, milliseconds. Four runs; the page code is the same in all four, and the last is the final image.

| Alone | Targets | 17:00Z | 19:59Z | 20:03Z | 20:38Z |
|---|---|---|---|---|---|
| Import to usable table | 20 | 61 / 82 | 84 / 96 | 85 / 95 | 82 / 128 |
| | 200 | 277 / 327 | 306 / 440 | 320 / 425 | 309 / 370 |
| | 1,000 | 1320 / 1454 | 1662 / 1761 | 1783 / 1889 | 1357 / 1538 |
| Draft edit to visible evidence | 20 | 13 / 20 | 16 / 24 | 15 / 23 | 15 / 23 |
| | 200 | 46 / 70 | 50 / 82 | 51 / 79 | 43 / 75 |
| | 1,000 | **169 / 256** | **226 / 334** | **253 / 350** | **165 / 224** |
| Open one target's evidence | 20 | 15 / 20 | 20 / 25 | 17 / 21 | 15 / 25 |
| Save to confirmed | 20 | 56 / 72 | 67 / 78 | 67 / 71 | 66 / 77 |
| Reopen in a fresh page | 20 | 112 / 138 | 156 / 230 | 138 / 218 | 140 / 165 |

| While ten others work | Targets | 17:00Z | 19:59Z | 20:03Z | 20:38Z |
|---|---|---|---|---|---|
| Import to usable table | 20 | 159 / 214 | 114 / 208 | 256 / 348 | 158 / 229 |
| | 200 | 539 / 699 | 540 / 622 | 717 / 983 | 629 / 865 |
| | 1,000 | **2658 / 2953** | **2347 / 2614** | **3388 / 3439** | **3241 / 3387** |
| Draft edit to visible evidence | 20 | 19 / 29 | 19 / 32 | 22 / 39 | 19 / 30 |
| | 200 | 56 / 105 | 59 / 113 | 75 / 114 | 66 / 116 |
| | 1,000 | **222 / 328** | **217 / 383** | **282 / 356** | **258 / 387** |
| Save to confirmed | 20 | 79 / 102 | 74 / 92 | 95 / 127 | 72 / 105 |

Bold cells miss a goal's limit at a size the goal was not set for. Two things are worth knowing:

- A draft edit on a 1,000-target case takes 0.16 to 0.28 s to show, with or without other
  users. That time is spent in the page redrawing the table, not on the server. Drawing only the visible
  rows would address it; it has not been built.
- At 200 targets under load the edit's 95th percentile is 105–116 ms, just over 100.

The runs differ from each other by up to 40% alone and more under load. In every run every row was shown,
the saved draft was shown after reopening, and the page raised no errors. The ten background researchers
made 21,874, 13,049, 23,553 and 22,346 requests with 0 incorrect and 0 failed.

## Cold start

Five restarts of the web container per run, with ten researchers sending work the moment it answers.
Median and slowest of the five; for the ten simultaneous requests, the time until the last of the ten is
answered.

| | Image from `087ac70` | Final image |
|---|---|---|
| Restart to `/healthz` | 1.07 s, slowest 1.15 s | 1.17 s, slowest 1.30 s |
| Restart to `/readyz` (database and evidence library ready) | 3.53 s, slowest 4.05 s | 3.44 s, slowest 3.68 s |
| Ten simultaneous first literature searches | 2.40 s, slowest 2.92 s | 2.18 s, slowest 2.34 s |
| Ten simultaneous first case opens | 65 ms, slowest 91 ms | 67 ms, slowest 97 ms |
| The same searches once warm | 62 ms, slowest 72 ms | 52 ms, slowest 94 ms |

The first searches wait for the evidence library to load. Route traffic on `/readyz` and nobody sees it.
0 wrong answers and 0 failed requests in both runs; sessions and cases survive the restart.

## Capacity and resources

Highest observed during the runs: web container 354 MiB, database 243 MiB. Throughput at fifty users, in
requests per second, before and after (three runs): search 199 → 312, 288, 242; save 77 → 183, 178, 158;
export 43 → 95, 76, 80; open 210 → 227, 228, 214; import 51 → 45, 41, 40.

Refused sizes, answered without storing anything, in the three after-runs: 1,001 targets (422, 11–15 ms),
5,000 targets (422, 29–32 ms), a 6 MB upload (413, 18–31 ms).

## The desktop application's search

The supplied search patch, measured with the kit's own harness on this machine: 600 requests each way,
interleaved, identical answers (same hash over the full response set).

| | Before | After |
|---|---|---|
| In process, median / 95th | 6.0 / 8.2 ms | 1.6 / 2.5 ms |
| Through the local server, median / 95th | 46.2 / 74.3 ms | 3.9 / 6.1 ms |
| Start-up of the search index | 1.5 s | 1.5 s |

The same harness cannot compare the final code with the patched code: the later change to which passages
are listed as matches (see `ACCURACY.md`) alters the answers on purpose, and the harness rightly refuses to
time two versions that answer differently.

## Not measured

- Any machine other than this one, any real network, any real TLS termination. The edge proxy was not in
  the measured path.
- Browser timings before the optimisations.
- More than fifty users, or sustained load over hours.
- The desktop application's import, open, save and export timings (its search was measured).
