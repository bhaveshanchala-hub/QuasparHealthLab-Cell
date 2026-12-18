# Where data goes

This describes what the software does, checked against the code and the tests named beside each line.
It is not a compliance statement. Whether a given use is permitted is decided by the institution
and the agreements a lab works under.

```mermaid
flowchart LR
  subgraph Visitor["Visitor's browser"]
    V[Public demonstration]
    L[Local application on the researcher's computer]
    H[Hosted lab workspace page]
  end
  subgraph Machine["One dedicated machine, one compose project"]
    E[edge: TLS termination]
    A[app: web service, read-only filesystem]
    T[(tmpfs: per-visitor demo sandboxes)]
    subgraph DB["PostgreSQL"]
      C[(core: accounts, labs, sessions, audit)]
      W[(ws: cases, drafts, freezes, outcomes, row-level security per lab)]
      R[(restricted: contributions, snapshots, model records)]
    end
    K[worker: deletion, withdrawal, offline evaluation]
    M[(model volume)]
    B[(encrypted backups)]
    G[(deletion ledger)]
  end
  I[Institution's identity provider]
  V -->|synthetic files only| E
  H -->|coded tables, drafts| E
  E --> A
  A --> T
  A -->|role helios_app| C
  A -->|role helios_app, lab set per transaction| W
  A -.->|insert-only, cannot read| R
  K -->|role helios_worker| R
  K --> M
  K --> G
  DB --> B
  H <-->|sign-in redirect| I
  A <-->|token exchange, keys| I
  L -. no network path .-x E
```

## The three places

| Where | What arrives | Where it is kept | Who can read it | Leaves the machine? |
|---|---|---|---|---|
| Public demonstration | Synthetic candidate tables. A file that is not marked synthetic is refused. | A memory-backed directory per visitor cookie. Never the database, never a backup. Cleared after 60 minutes without use or on "Clear this demonstration". | The browser holding that cookie. | No. |
| Local application | Anything the researcher opens. | A folder on the researcher's computer. | The researcher. | No. The local server listens on 127.0.0.1 only and makes no outbound request. It has no contribution code path. |
| Hosted lab workspace | Coded candidate tables in the supported format, drafts, one frozen order per case, outcome tables, corrections. | `ws.*` tables, one row per engine file, keyed by lab. | Active members of that lab. Checked by row-level security in the database on every statement, as well as in the application. | Only in an encrypted backup the operator makes, or in a contribution the lab explicitly submits. |

## What crosses each boundary

| From → to | Content | What stops more from crossing |
|---|---|---|
| Browser → app | Request bodies up to 6 MB, upload files up to 5 MB, at most 1,000 targets | Size limits before parsing; unknown fields, raw sequences, direct identifiers, reports, free-text notes and outcome columns in a candidate table are refused with file, row and field; a refused upload stores nothing (`test_08`). |
| App → identity provider | Authorization code, PKCE verifier, client credentials | Issuer, audience, nonce, signature and expiry verified on the server; an unverified email cannot create or join a lab (`test_04`). |
| App → database | Parsed tables under standard file names. The original file name is not kept. | The app's role cannot read `restricted.*`, cannot change schema and cannot bypass row-level security (`test_12`). |
| App → logs | Route template, status, duration, request id, user id, lab id, error class | An allowlist of keys in `hosted/logsafe.py`. Planted markers in case ids, target ids, patient codes, file names, queries and notes never appear in a log line (`test_13`). Access logging by the web server is off. |
| App → other services | Nothing | The app makes no request other than to the configured identity provider. Literature search runs in-process over the bundled library. Pages load no third-party script, font, image or analytics; the content policy is `default-src 'none'` with nonces. |
| Lab → restricted store | A minimal coded record, only through "Contribute reviewed results" | See below. |
| Database → backup | Whole-database dump plus model directory, AES-256-GCM | Refuses to run without `HELIOS_BACKUP_KEY`; a tampered file fails authentication (`test_backup`). |
| Restricted store → public | Counts by dataset, the method in use | Counts under five are suppressed (`test_12` in the pipeline tests). No record, token or lab is shown. |

## What a contribution carries

Built by `hosted/contributions.py::build` from a frozen case with attached outcomes:

- format, synthetic flag, endpoint dataset, assay class (one of five categories), time point in days,
  threshold, units, selection method, outcome-table version;
- the freeze: month only, method id, binding scale, threshold, budget, tie policy, engine version,
  whether the researcher edited the order, abstention, study mode, blinding and exposure flags;
- per target: a running number, frozen position, eligibility, the numeric model inputs, result state,
  value and QC status;
- three pseudonymous tokens (lab, donor, case) made with a keyed hash under a separate linkage key.

It never carries the uploaded files or their names, lab-local patient, specimen or target codes,
free text, HLA alleles, sequences, gene names, who prepared or reviewed the case, drafts, searches,
clicks, time on page, or the exact time of the freeze (`test_03` in the pipeline tests compares the
record with an allowlist and searches it for planted markers).

A record enters quarantine. It is used only when: the instance gate is open; the lab has a verified
authorisation for that purpose; the preparer chose the purpose explicitly; a different lab member with
the reviewer role approved it; the worker's quality pass found no duplicate donor, conflict or
suspicious batch; and it has not been withdrawn. Withdrawal is re-checked before ingestion, at every
training snapshot and before promotion.

## Retention

| Item | Kept | Removed by |
|---|---|---|
| Demonstration sandbox | 60 minutes without use | app |
| Session row | 12 hours valid, then 7 days | worker |
| Deleted case | removed at once; a content-free deletion record stays in the ledger | app, worker |
| Closed workspace | 30 days, then every case removed | worker |
| Audit events | 400 days | worker |
| Encrypted backup | 35 days | `hosted.backup expire` |
| Restore | every deletion and withdrawal recorded after the backup is replayed before the service opens | `hosted.backup restore` |

The numbers are configuration defaults; the privacy and deletion pages print the configured values.

## Not covered by the software

Disk encryption of the machine, the TLS certificate (obtained by the edge proxy for the configured
name), off-site storage of backups, the identity provider's own account security, and who at the
operator has shell access. These belong to the deployment review that has not happened yet.
