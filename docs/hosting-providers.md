# Where the research application could run

> **Superseded in part — read `docs/launch-hosting.md` first.** The recommendation on this page sizes
> the host from the *proposed* 4 vCPU / 8 GB shape, not from what the server was later measured to
> consume. The measurements changed the answer: the recommended plan is now a **Hetzner CPX22 in
> Helsinki at €16.99 a month** (€20.39 with backups), not the CPX32 at €30.49 named below. The
> per-provider price table on this page is still the comparison at the 4 vCPU / 8 GB size and is
> unchanged; the prices were re-read on 21 December 2026 and the Hetzner figures still hold. Two
> corrections also belong here: **there is no CX42 in Hetzner's current catalogue** (the line is
> CX23/CX33/CX43/CX53, each carrying a "not available" badge), and Hetzner's **backup charge is a
> documented flat 20% of the server price**, not the arithmetic estimate recorded in §"Figures we
> could not confirm" below.

One recommendation, with the prices it rests on. **Nothing here has been bought, reserved or
provisioned.** Every figure is a list price read from the provider's own pages or public catalog
on 2026-12-20 and is quoted excluding VAT; prices move, so re-read them before any purchase.

The shape being priced is the one the deployment guide already describes: **a single host** running
the application container, the proxy that terminates HTTPS, the worker and PostgreSQL, started with
`docker compose --env-file production.env -f compose.yml --profile edge up -d --wait`. The target
size from the earlier proposal is **4 vCPU, 8 GB RAM, 80 GB disk, one application instance**.

## What each provider charges for that size

| Provider · plan | vCPU | RAM | Disk | Included egress | Monthly | Backups |
|---|---|---|---|---|---|---|
| **Hetzner CPX32** (Helsinki) | 4 shared | 8 GB | 160 GB NVMe | 20 TB | **€30.49 ≈ $36.09** | snapshots €0.0143/GB-mo; backups from €1.0980/mo |
| Hetzner CPX32 (Nuremberg, Falkenstein) | 4 shared | 8 GB | 160 GB NVMe | 20 TB | €35.99 ≈ $42.59 | same |
| Hetzner CPX31 (Ashburn, Hillsboro) | 4 shared | 8 GB | 160 GB NVMe | **1 TB** | €62.99 ≈ $74.09 | same |
| **Vultr vc2-4c-8gb** | 4 shared | 8 GB | 160 GB SSD | 4 TB | **$40.00** | +20% of base (≈$8) |
| Vultr vhp-4c-8gb | 4 shared | 8 GB | 180 GB NVMe | 6 TB | $48.00 | +20% |
| **DigitalOcean s-4vcpu-8gb** | 4 shared | 8 GiB | 160 GiB SSD | 5,000 GiB | **$48.00** | 20% weekly / 30% daily, or $0.01–0.04/GiB-mo |
| **Linode (Akamai) g6-standard-4** | 4 shared | 8 GB | 160 GB | 5 TB | **$48.00** | +$10.00/mo flat |
| Linode g6-dedicated-4 | 4 dedicated | 8 GB | 160 GB | 5 TB | $72.00 | +$10.00/mo |
| Hetzner CCX23 (cheapest dedicated ≥4 vCPU) | 4 dedicated | 16 GB | 160 GB NVMe | 20 TB | €73.49 ≈ $86.59 | as above |
| **AWS Lightsail** 16 GB general purpose | 4 | 16 GB | 320 GB SSD | 6 TB | **$84.00** | snapshots $0.05/GB-mo |
| **Scaleway BASIC3-X4C-8G** | 4 shared | 8 GB | **none included** | not confirmed | €0.079001/hr (**≈€57.67 is our own × 730 h, not a published monthly price**) | block snapshot €0.000049/GB |
| **OVHcloud VPS-2** (2027 range) | 4 | 8 GB | 75 GB NVMe | unlimited, 1 Gbps | **from $8.50** | weekly backup included |
| **Fly.io** performance-4x + 8 GB + 80 GB volume | 4 dedicated | 8 GB | 80 GB volume | **none** | **$144.01** ($132.01 + $12.00) | volume snapshots $0.08/GB-mo, 10 GB free |

Deployment complexity and maintenance are the same on rows 1–11: they are ordinary Linux virtual
machines with root access and ports 80 and 443 free, so the compose file runs unchanged and
maintenance is the operator's own patching, certificate renewal (automatic in the proxy) and
backups. Fly.io is the exception and is not a like-for-like row: it runs images as microVMs with no
Docker daemon, so the compose stack would have to be split into separate machines and PostgreSQL
moved to a managed service or its own machine. That redesign, not the price, is the reason to leave
it aside.

Scaling is also comparable across rows 1–11: one larger instance is a resize and a restart on all of
them, and none of them restricts running PostgreSQL in a container.

## The recommendation at the 4 vCPU / 8 GB size (superseded — see the note at the top)

**Hetzner CPX32 in Helsinki, €30.49 (about $36) a month**, plus about €6 a month if automatic
backups are switched on. It is the cheapest of the fully verified options, and the roomiest: 160 GB
of NVMe against an 80 GB requirement and 20 TB of egress against a few gigabytes of expected
traffic. Hetzner publishes a Docker image for its cloud servers, so the host is ready for the
compose stack with no extra work.

Two qualifications the choice depends on:

- **The data would sit in Finland.** If the application must be served from the United States, the
  equivalent Hetzner plan is €62.99 with only 1 TB of egress, and **Vultr at $40.00** becomes the
  better US choice, with DigitalOcean and Linode at $48.00 behind it. Which jurisdiction the
  application may be hosted in is a decision for you, not a technical one.
- **OVHcloud VPS-2 is nominally cheaper at "from $8.50"**, and we are not recommending it. It is a
  "from" price with no commitment or renewal terms we could verify, and its 75 GB disk is below the
  80 GB target. If the monthly cost matters more than that uncertainty, it is worth a direct quote
  from OVHcloud before anything else.

## Figures we could not confirm, and which must not be quoted as fact

1. **Vultr's IPv4 charge, bandwidth overage rate and snapshot price.** Vultr's pricing page refuses
   automated requests and its public plan catalog carries no add-on rates. The plan price and the
   20% backup surcharge above *are* from primary sources; these three are not.
2. **Scaleway's monthly price, included egress and IPv4 cost.** Only the hourly rate is published in
   a form we could read; the monthly figure in the table is our own multiplication, and we could not
   establish whether a monthly cap applies or whether the quoted block-storage and IPv4 rates are
   per hour or per month.
3. **Hetzner's backup percentage.** The page states only "mo. price related to instance, starting at
   €1.0980". The ≈€6 estimate above is arithmetic from that starting price, not a quoted figure.
4. **OVHcloud's commitment and renewal terms, and its US prices**, which are sold by a separate
   entity.

## What is needed before anything is bought

- Your choice of provider and region, and your approval of the specific monthly cost.
- Who the account belongs to, since the hosting account, the domain and the certificates are all
  billed to a real person or company.
- The operator and contact address the deployment configuration requires.

Credentials are never to be sent through ordinary chat; they belong in `production.env` on the host.
