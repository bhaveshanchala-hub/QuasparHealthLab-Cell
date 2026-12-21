# Helios Studio — hosting requirement, plan reconciliation and cost

Nothing has been purchased, provisioned, deployed or pointed at a domain. This is a sizing and pricing
report only. Every figure below is either measured on this machine or quoted from a supplier page read on
**21 December 2026**, and each is labelled as one or the other.

---

## 1. What the server actually has to do

A researcher's records are read, validated, mapped, compared and exported **in their own browser**. The
server never receives them. That is not a claim about intent — it is what the code does:

* `hosted/app.py:407` `home()` and `hosted/app.py:419` `workspace_asset()` both end in `_static()`, which
  is `studio_bundle.response()` and nothing else. That function (`src/studio_bundle.py:178`) is, in its own
  words, "the whole server side of the workspace": it picks a file out of a dict built once from the
  checkout, sets headers, and returns bytes. No database, no session, no per-request computation.
* There is no route for a researcher's file to arrive on.

So the server does three separable jobs:

| Job | What it needs | Can it be static? |
|---|---|---|
| **A. The research workspace at `/`** — the page, the Pyodide runtime, the engine, the Sample Map frame | 20 files, correct types, per-path response headers, ETags | **Yes** (see §5) |
| **B. The public sample tour at `/demo`** | one sandbox per visitor in `/dev/shm`, POST routes, CSRF/origin checks, rate limiting, Postgres for the audit record | No |
| **C. The lab workspace, operator view, jobs, backups** | Postgres, worker process, sessions, migrations | No |

B and C need a real server. A does not.

---

## 2. Measured server-side consumption

Measured on this container: **4 vCPU Intel Xeon @ 2.10 GHz, 15 GB RAM**, the production-mode stack
(`db`, `app`, `worker`, `edge`) from the tested application-only package, behind HTTPS.

`/readyz` → `{"ok": true, "schema": 3, "engine": "9b649670690ef29168db", "library": true, "workspace": true}`

### Idle

| Container | Resident memory | CPU over 30 s |
|---|---|---|
| `app` | 324 MB | 0.044 cores |
| `db` (Postgres 16) | 46–47 MB | 0.022 cores |
| `worker` | 35 MB | 0.171 cores |
| `edge` (Caddy) | 12 MB | ~0 |
| **total** | **≈ 418 MB** | **≈ 0.24 cores** |

### Under load

**25 cold workspace visitors, 5 at a time** (each fetches the page, the manifest and all 18 remaining
files, `Accept-Encoding: gzip`):

* 0 failures; median 263.7 ms, p95 286.9 ms, max 300.8 ms; 2 s wall
* median **10,065,116 bytes** per visitor over **20 requests**; 251,627,900 bytes in total
* CPU: `app` 0.57 s, `edge` 0.89 s, `db` 0.01 s, `worker` 0 → **≈ 0.06 CPU-seconds per cold visitor**
* memory unchanged (`app` 329 MB)

**20 sample tours, 5 at a time** (open demo → view → draft → ask):

* 0 failures; median 846.8 ms, p95 1162.2 ms, max 1220.6 ms; 4 s wall
* median 381,586 bytes per tour
* CPU: `app` 6.55 s, `worker` 1.15 s, `db` 0.08 s, `edge` 0.22 s → **≈ 0.40 CPU-seconds per tour**
* peak memory `app` 343.5 MB, `worker` 68 MB → **≈ 470 MB peak for the whole stack**

### The payload, rebuilt from the tested commit

20 files, **18,292,162 bytes** on disk, **10,065,106 bytes** on the wire with gzip. Largest file
`pyodide.asm.wasm` at **9.64 MiB**; then `numpy-…whl` 2.92 MiB, `python_stdlib.zip` 2.25 MiB,
`pyodide.asm.js` 1.20 MiB, `engine.zip` 1.05 MiB. A **returning** visitor fetches far less: files requested
with their checksum in the query are `public, max-age=31536000, immutable`, and everything else answers 304
against its ETag.

### What binds first

Not bandwidth and not monthly CPU. 100,000 cold visitors a month is 1.01 TB and 1.7 CPU-hours. The binding
constraint is **memory** (≈ 470 MB peak, so ≥ 2 GB with room for the operating system and page cache) and
**concurrency** (the idle 0.24 cores is itself a quarter of one vCPU, so 1 vCPU is uncomfortably close).

**Minimum practical server: 2 vCPU, 4 GB RAM, 40 GB disk.** 2 GB would run it but leaves little margin for
a Postgres backup, an image pull and a tour burst at the same time.

---

## 3. The CX42 / CPX32 discrepancy, reconciled

Read on Hetzner's own pages on 21 December 2026.

**There is no CX42 today.** <https://www.hetzner.com/cloud/cost-optimized/> lists the Cost-Optimized line as
**CX23, CX33, CX43, CX53** (plus Ampere CAX11/21/31/41). CX42 does not appear. Every plan on that page
carries a **"not available"** badge under its name, and the page says "the number of available servers is
limited". The word "discontinued" is not used.

So the earlier CX42 recommendation named a plan that is not on sale, and the written report's move to CPX32
was the right direction. **The size, however, was wrong.** CPX32 is 4 vCPU / 8 GB — roughly four times the
measured requirement and about twice the price of the plan that fits.

Current Regular Performance (CPX) line, <https://www.hetzner.com/cloud/regular-performance/>, EUR per month
**excl. VAT**, price column labelled **"Price incl. IPv4"**:

| Plan | vCPU | RAM | Disk | Helsinki HEL1 | Nuremberg NBG1 | Singapore SIN | EU traffic |
|---|---|---|---|---|---|---|---|
| CPX02 | 1 AMD | 1 GB | 20 GB NVMe | 5.49 | 6.49 | 7.99 | 20 TB |
| CPX12 | 1 AMD | 2 GB | 40 GB NVMe | 9.99 | 11.99 | 15.99 | 20 TB |
| **CPX22** | **2 AMD** | **4 GB** | **80 GB NVMe** | **16.99** | **19.99** | **26.99** | **20 TB** |
| CPX32 | 4 AMD | 8 GB | 160 GB NVMe | 30.49 | 35.99 | 49.49 | 20 TB |
| CPX42 | 8 AMD | 16 GB | 320 GB NVMe | 59.49 | 69.99 | 93.99 | 20 TB |

Helsinki is cheaper because of a published price cut:
<https://www.hetzner.com/pressroom/price-reduction-cloud-servers-in-helsinki-now-15-percent-cheaper/>,
dated 10 November 2026 — "reducing prices for cloud servers at our Helsinki (HEL1) location by 15 percent
for new orders and rescales", for the CPX and CCX lines, with "nothing changes for existing servers".

### One thing I could not settle

Beside every plan's **Create** control, on both pages, the text *"This product is currently unavailable.
Please check back later."* appears. I opened both pages in a real browser to tell a live state from a
template string, and the page's price and availability feed (`cdn.hetzner.com`, `keck.hetzner.com`) is
blocked from this container, so the prices rendered blank and that sentence showed for **every** plan,
including ones that are certainly on sale. The sentence is therefore **not evidence either way**. What *is*
evidence is the static **"not available"** badge, which appears under every CX and CAX plan name and under
no CPX plan name.

**Before ordering, confirm in the Hetzner console that CPX22 can actually be created in HEL1.** If it
cannot, CPX12 (€9.99) is the fallback at 2 GB, and CPX32 (€30.49) the fallback with margin.

---

## 4. Costs, in full

All excl. VAT. Hetzner charges hourly to a monthly cap; the figures below are the monthly caps.

| Item | Cost | Source |
|---|---|---|
| CPX22, Helsinki | **€16.99 / month** | regular-performance page |
| Primary IPv4 | **included** in that price (column labelled "Price incl. IPv4") | regular-performance page |
| — but the billing FAQ states Primary IPs are billed as a separate line, Primary IPv6 free, and the docs quote **€0.50/month** for a Primary IPv4. Read together: the list price excludes the address and the quoted column adds it. Expect one €0.50 line on the invoice and a correspondingly lower server line. | — | docs billing FAQ, cloud servers overview |
| Daily backups (optional) | **20% of the server price** → **€3.40 / month**; seven slots per server | docs billing FAQ |
| Snapshots (optional) | **€0.0143 per GB per month** | regular-performance page |
| Included outgoing traffic | **20 TB** at EU locations (1 TB US, 0.5 TB Singapore) | regular-performance page |
| Additional traffic | **€1.00 per TB** EU and US, **€7.40 per TB** Asia-Pacific, billed in 100 MB blocks, outgoing only | regular-performance page, billing FAQ. *The page prints the unit as "per hour"; that is a page error — the figure is per additional TB.* |
| Floating IP | €1.00 per IPv6 per month (not needed) | regular-performance page |

**Monthly total, recommended configuration: €16.99, or €20.39 with daily backups.**

### At different visitor volumes

Cold visitors only; a returning visitor costs a rounding error. Bandwidth from the measured 10.07 MB,
CPU from the measured 0.06 CPU-s.

| Cold visitors / month | Egress | Over the 20 TB allowance | CPU | Monthly cost |
|---|---|---|---|---|
| 1,000 | 10.1 GB | no | 1.0 CPU-min | €16.99 |
| 10,000 | 101 GB | no | 10 CPU-min | €16.99 |
| 100,000 | 1.01 TB | no | 1.7 CPU-h | €16.99 |
| 500,000 | 5.0 TB | no | 8.3 CPU-h | €16.99 |
| 1,000,000 | 10.1 TB | no | 16.7 CPU-h | €16.99 |
| 2,000,000 | 20.1 TB | 0.1 TB | 33 CPU-h | €17.09 |

Add 0.40 CPU-s and 0.38 MB for each sample tour: even 100,000 tours a month is 11 CPU-hours and 38 GB.

The honest caveat: these rows say the **plan allowance** is not the limit. Whether one CPX22 *serves* a
spike of simultaneous visitors is a separate question, and the only concurrency I measured is 5 at a time on
4 vCPU (p95 287 ms). Before any announcement that could bring a crowd, re-run the load harness against the
chosen server.

---

## 5. Static hosting for the workspace — feasible, with one unknown

Job A is bytes and headers, so a static host can serve it, provided it can set **per-path response
headers**. The ones the application sets (`src/studio_bundle.py:178`) are:

* `index.html` (served at `/`): the page CSP —
  `default-src 'none'; script-src 'self' 'wasm-unsafe-eval'; style-src 'self'; style-src-attr
  'unsafe-inline'; img-src data: blob:; font-src 'self'; connect-src 'self'; worker-src blob:;
  child-src blob:; frame-src 'self'; frame-ancestors 'none'; base-uri 'none'; form-action 'none'`
  plus `Permissions-Policy: camera=(), microphone=(), geolocation=(), interest-cohort=()`
* `sample-map.html`: a stricter frame CSP with `connect-src 'none'`, `frame-ancestors 'self'`, and
  `X-Frame-Options: SAMEORIGIN`
* every file: `X-Content-Type-Options: nosniff`, `Referrer-Policy: no-referrer`,
  `Cross-Origin-Resource-Policy: same-origin`
* `Cache-Control`: `no-cache` for `.html` and `.json` (except `pyodide-lock.json`),
  `public, max-age=3600` otherwise, and `public, max-age=31536000, immutable` when the request carries the
  file's checksum
* correct `Content-Type` for `.wasm`, `.whl`, `.zip`, `.woff2`

A useful safety property: the page does not trust the host. It verifies every file against the SHA-256 in
`manifest.json`, then installs `connect-src 'none'` itself and **proves** the lock before creating the
engine worker. A static host that failed to set the CSP would make the application refuse private
processing, not weaken it quietly.

**The unknown.** Cloudflare Pages' current documented limits are **20,000 files per site on the free plan**
(100,000 on paid, per the 23 January 2026 changelog), **500 builds per month**, 1 concurrent build, 100
projects per account. I could not reach `developers.cloudflare.com` from this container, and a search of
Cloudflare's own documentation did **not** confirm two figures I had recorded earlier:

* a **25 MiB per-file cap** — the only mention is a community post from roughly 2,000 days ago, predating
  paid plans. Our largest file is **9.64 MiB**, so a 25 MiB cap would be fine and a 10 MiB cap would not.
  **This has to be checked before choosing a static host.**
* **unlimited static bandwidth on the free plan** — asserted only in a community answer from roughly 964
  days ago, with a caveat about not using Pages mainly to serve large files. A 10 MB payload per cold
  visitor is exactly the case that caveat is about.

Netlify's pricing page could not be read either (the host does not resolve from this container), so its
tiers remain unconfirmed.

### Static vs the Docker deployment

| | One VPS (current Docker deployment) | Static host for `/` + VPS for the rest |
|---|---|---|
| Serves the workspace | yes | yes |
| Serves the sample tour, lab workspace, operator view | yes | needs the VPS anyway |
| Monthly cost | €16.99 | €16.99 + €0 (if a free static tier holds) |
| Deployment complexity | one `compose up`, one TLS certificate, one rehearsed rollback | two deployment paths, two origins, two certificate stories, a second place for the CSP and cache rules to drift from the code |
| Per-file size cap risk | none | **unverified** (see above) |
| Rollback | rehearsed between two real builds (see the rollback report) | would need its own rehearsal |
| Privacy boundary | one origin, headers generated from the code | headers hand-copied into a `_headers` file; the page's own lock proof still protects the researcher |

**Splitting saves nothing while the tour and the lab workspace exist**, because the VPS is needed either
way, and it adds a second way for the security headers to fall out of step with the code. The case for
splitting is resilience and egress under a traffic spike, which 20 TB of included traffic already covers to
about two million cold visitors a month.

**Recommendation: do not split now.** Keep the single Docker deployment. Revisit static hosting if and only
if (a) the per-file cap is confirmed above 9.64 MiB and (b) traffic approaches the included allowance.

---

## 6. Recommendation

| | |
|---|---|
| **Provider** | Hetzner Cloud |
| **Plan** | **CPX22** — 2 shared AMD vCPU, 4 GB RAM, 80 GB NVMe |
| **Region** | **Helsinki (HEL1)**, Finland — EU, and 15% cheaper than the German locations since 10 November 2026 |
| **Monthly price** | **€16.99 excl. VAT** |
| **IPv4** | included in that price; expect it itemised at €0.50 with a correspondingly lower server line |
| **Backups** | €3.40/month (20% of the server price), seven daily slots — **recommended**, total **€20.39** |
| **Included bandwidth** | 20 TB outgoing |
| **Additional bandwidth** | €1.00 per TB |
| **Other possible costs** | snapshots €0.0143/GB/month; a floating IP €1.00/month (not needed); nothing else |
| **Cost at 1,000 / 10,000 / 100,000 / 1,000,000 cold visitors per month** | €16.99 at every one of those volumes; first overage at about two million |
| **Deployment complexity** | low. One `compose up` from the application-only package, one Caddy certificate, settings generated by the package's own script. The rollback between two distinct builds has been rehearsed end to end. |
| **Maintenance** | operating-system patching and a reboot; `compose pull && compose up -d` per release; watch `/readyz`; restore-test a backup periodically. Postgres, Caddy and the worker all run from pinned images. |

**Why not CPX32, as the written report recommended:** the measured stack idles at 418 MB and peaks at about
470 MB, and uses 0.06 CPU-seconds per cold visitor. CPX32 is 8 GB and 4 vCPU — about four times what the
application has been measured to need, at €30.49 against €16.99. If a later measurement on real traffic
shows CPX22 under strain, Hetzner rescales in place.

**Before ordering** (not done, awaiting your approval): confirm in the console that CPX22 is creatable in
HEL1 today, since Hetzner's public pages currently show availability through a feed this container cannot
read.

---

## 7. What this report does not establish

* Nothing was purchased, provisioned or deployed; no DNS was touched.
* The load figures come from one 4 vCPU machine, not from the plan being recommended, and from 5 concurrent
  clients. They are a floor for sizing, not a capacity test.
* Hetzner's live availability and any promotional pricing were not read, because the page's data feed is
  blocked from this container.
* Cloudflare Pages' per-file size cap and free-plan bandwidth terms, and all of Netlify's tiers, are
  **unconfirmed**; the static-hosting option rests on them and must not be chosen until they are read.
* Supplier prices change. Everything here is as the pages read on 21 December 2026.
