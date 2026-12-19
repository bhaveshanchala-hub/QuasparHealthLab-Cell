# What it costs to run Helios Lab's public demonstration

Estimates, not quotes. Nothing has been bought.

**How good these numbers are.** Only GitHub's pricing page could be read directly from the build
environment on 2026-12-19; the other vendors' own pricing pages were unreachable from it. Every other
figure below comes from search-result summaries of those vendors' published list prices, seen the same
day. They are list prices before tax, and some were recently changed by the vendor. **Confirm each one
on the vendor's checkout page before paying.** Where sources disagreed, the range is shown.

## What the service needs

Fixed by the software, measured in `docs/beta/PERFORMANCE.md` and stated in `hosted/deploy/README.md`:

- One virtual machine: 4 vCPU, 8 GB memory, 80 GB disk, Docker, ports 80 and 443. The compose file caps
  the containers at 5 GB of memory in total. Website, application, database, worker and proxy all run
  on it.
- No managed database, load balancer, object store for serving, CDN, or GPU.
- TLS certificates are issued free of charge by Let's Encrypt through the proxy.
- The cost does not grow with visitors: requests are rate limited (240 a minute per client), uploads
  are capped at 5 MB, and demonstration sessions expire after 60 minutes.

## Recurring costs

| Item | Needed for | List price seen | Per year | Source quality |
|---|---|---|---|---|
| Virtual machine, 4 vCPU / 8 GB / 80 GB, budget provider (Hetzner CX33 class) | Everything | about €8.50 a month before VAT, after a price change in June 2026; whether this plan is still sold to new accounts was disputed between sources | about €100 | Secondary; sources conflict |
| Same size, mainstream provider (DigitalOcean Basic 4 vCPU / 8 GB / 160 GB) | Alternative | $48 a month | $576 | Secondary |
| Nearest AWS Lightsail sizes | Alternative | $44 a month (2 vCPU / 8 GB, fewer cores than specified) or $84 a month (4 vCPU / 16 GB) | $528 to $1,008 | Secondary |
| Domain `helioslab.bio` | The four addresses | first year often discounted to about $5 to $10; renewal about $56 to $73 a year depending on registrar | $56 to $73 from year two | Secondary; availability of the name was **not** checked |
| Off-machine backup storage (Backblaze B2 class) | Encrypted database backups | first 10 GB free; then $6.95 per TB a month. The demonstration's backups are far below 10 GB | $0 | Secondary |
| GitHub organisation, public repository | Code, CI | Free plan: $0. Team plan: $4 per user a month, adds required reviewers and code owners on private repositories | $0, or $48 per user | Read directly from github.com/pricing |
| Mailbox on the domain (Google Workspace Business Starter class) | The public contact address | $7 per user a month on an annual plan, $8.40 monthly | $84 per mailbox | Secondary |
| TLS certificates | HTTPS | $0 | $0 | Let's Encrypt |

## Three totals

For the public synthetic demonstration, one mailbox, public repository on the free plan.

| Scenario | Machine | Domain | Mail | Backup | **First year** | **Later years** |
|---|---|---|---|---|---|---|
| Lowest: budget VM | about $110 (€100) | $10 | $84 | $0 | **about $200** | **about $260** |
| Mainstream VM | $576 | $10 | $84 | $0 | **about $670** | **about $730** |
| AWS, 4 vCPU / 16 GB | $1,008 | $10 | $84 | $0 | **about $1,100** | **about $1,160** |

Rounded to the nearest ten. The euro figure is converted at roughly 1.1 dollars to the euro for
comparison only. VAT or sales tax is extra where it applies.

A sensible monthly budget line is **$25 to $65** for the lowest and mainstream scenarios, set as a
billing alert in the provider's console on the first day.

## Not included, because they are not needed yet or cannot be priced from here

- **Lab workspaces with real data.** Off by a gate. Opening them needs an identity provider, the four
  recorded reviews, and probably a larger disk and a second machine for backups. Price it when the
  reviews are under way.
- **Legal and compliance work**: company formation, terms and privacy notice review, trademark search,
  data-protection advice. These will be larger than every line above.
- **People**: an on-call operator.
- **Model training.** Offline, CPU only, on the owner's own machine today. No GPU is rented.
- **Email sending** from the service. The service sends none.
- **A paid uptime monitor.** A free tier of an outside checker covers one address; price not verified.

## What would raise the cost

| Change | Effect |
|---|---|
| Traffic beyond what one machine serves (measured ceiling is in `docs/beta/PERFORMANCE.md`) | A bigger machine at the same provider, roughly double the machine line |
| Keeping the repository private with required reviews | GitHub Team, $4 per user a month |
| A second region or a standby machine | Double the machine line |
| More mailboxes | $84 each a year |
