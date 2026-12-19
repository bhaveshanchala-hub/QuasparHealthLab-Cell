# Moving the repository to a Helios Lab organisation

A plan. Nothing in it has been carried out: the repository has not been transferred, renamed, copied
or deleted, and no organisation has been created.

## The repository today (read on 2026-12-19)

| | |
|---|---|
| Address | `github.com/bhaveshanchala-hub/QuasparHealthLab-Cell` (a personal account) |
| Visibility | Public |
| Default branch | `main` |
| History | 298 commits reachable from 30 branches; no tags; no Git LFS; not shallow |
| Authors in history | Claude (290 commits), Cursor Agent (5), bhaveshanchala-hub (3) |
| Pull requests | 29 in total: 28 open, of which 26 are drafts (including the vaccine work, number 30); 1 merged |
| Issues, releases, Pages | None |
| CI | Five workflows; none reads a stored secret |
| Records that depend on history | 12 commits are named inside scientific records; 92 files have their SHA-256 stored inside a record |

Branch protection settings could not be read from this session (the API refused); check them by hand
before the move so they can be compared afterwards.

## What must survive the move

1. **Every commit, with its hash.** Records name commits by hash. A rewritten history would orphan them.
   So: no history rewriting, no squashing, no “clean start”, and no filter to scrub the former name out of
   old commits. The former name stays in history as a fact about the past.
2. **Authors.** Authorship lives in the commits, so it survives whenever the hashes do.
3. **Pull requests**, including drafts, their discussion and their check results. They are the review
   record of the scientific work.
4. **Every file whose hash a record stores**, byte for byte.

## Recommended route: transfer, then rename

GitHub's own transfer moves the repository with its commits, branches, pull requests (drafts stay
drafts), issues, stars and watchers, and it redirects the old address to the new one. A copy made by
pushing a mirror carries commits and branches but **not** pull requests, so it would lose item 3.

### Before (owner, about 20 minutes)

1. Create the organisation, for example `helioslab` (availability was not checked here; the API open to
   this session cannot look up organisations). Free plan is enough for a public repository. Add a
   second owner and require two-factor sign-in.
2. In the present repository, write down: branch protection rules, the Actions settings, collaborators
   and their roles, and any webhook or installed GitHub App (Settings → Integrations).
3. Take an offline copy that can restore everything Git holds, and keep it:

   ```bash
   git clone --mirror https://github.com/bhaveshanchala-hub/QuasparHealthLab-Cell.git helios-before.git
   ```

   ```bash
   git -C helios-before.git bundle create ../helios-before.bundle --all
   ```

4. Record the fingerprint of history from a full clone, and keep the file:

   ```bash
   python docs/independence/check_provenance.py --json > provenance-before.json
   ```

### The move (owner, a few minutes; reversible)

5. Settings → General → Danger Zone → **Transfer ownership** → the new organisation. Keep the
   repository name for this step.
6. Then Settings → General → **Rename**, for example to `helios`. Do this as a second step so that a
   problem with either can be told apart.

Do not create a new repository named `QuasparHealthLab-Cell` under the old account afterwards: that
would replace the redirect, and every old link and every existing clone's remote would then point at
the wrong place.

To undo: the organisation's owner transfers it back the same way, and renames it back. Nothing is lost
in either direction.

### After (about an hour, most of it checking)

7. Fingerprint again from a fresh full clone of the new address and compare:

   ```bash
   python docs/independence/check_provenance.py --json > provenance-after.json
   ```

   ```bash
   diff provenance-before.json provenance-after.json
   ```

   The two files must be identical. The same check runs in CI as part of `tests/test_brand.py`.
8. Confirm the pull requests arrived: 29 in total, number 30 still a draft and still open.
9. Re-create what a transfer does not carry or what belongs to the new owner: branch protection on
   `main` (require the CI checks, no force pushes), team permissions, secret scanning and dependency
   alerts, and each GitHub App. The Claude GitHub App has to be installed on the new organisation and
   given this repository before a Claude Code session can work in it again.
10. Confirm that Actions is enabled in the organisation and that the five workflows run green on a
    no-change re-run of the latest commit.
11. Update the addresses that are written out in full. They were left alone until now because they are
    correct today:

    `README.md`, `docs/helios-mycase.md`, `docs/lab-rehearsal-quickstart.md`, `docs/mechanism-check.md`,
    `docs/pilot/participant/installation-guide.md`, `docs/research-beta.md`, `docs/researcher-cases.md`,
    `examples/vaccine-cases/four-candidate-check/authentic/README.txt`, `src/prism_loader.py`

    and remove the sentence in the README that explains the old name. `docs/mechanism-check.md` is a
    dated write-up: change only the clone address in it. Build the website with the new address
    (`website/build.py --repo-url …`). `lab-quickstart.yml` already takes the folder name from the
    repository, so it needs no edit.
12. Existing clones keep working through the redirect. Point them at the new address when convenient:

    ```bash
    git remote set-url origin https://github.com/helioslab/helios.git
    ```

## What does not change in the move

- The contents of `experiments/`, the model identifiers, the licence text. See `BRAND.md`.
- The package name `qhl-pilot-<version>` and the module names, which are identifiers.
- Draft status of every pull request. Nothing is merged as part of the move.

## If a transfer is not possible

If the account cannot transfer (for example the organisation's policy forbids incoming transfers), the
fallback is a mirror push to an empty repository in the organisation:

```bash
git -C helios-before.git push --mirror https://github.com/helioslab/helios.git
```

GitHub refuses the read-only `refs/pull/*` names during that push; that is expected, and the branches
and commits still arrive. This keeps items 1, 2 and 4 and loses item 3: the pull requests would have
to be re-opened from their branches and would get new numbers, and the old repository would have to be
kept, archived and read-only, as the record of the original reviews. Use this only if the transfer
route is closed.

## Decisions for the owner

1. Organisation name and repository name.
2. Whether the repository stays public. It is public today; the website's documentation links to it
   only when the site is built with `--repo-url`.
3. Who the second organisation owner is.
4. When to do it. The best moment is before the domain goes live, so that the published site and
   documentation carry the final address from the first day.
