# The Helios Lab website

A static site: Home, Platform, Research, Scientific validation, Documentation (five pages), About,
Contact and a Launch Studio page. It uses the Studio's colours, typeface, mark and animated sphere. The
sphere's drawing code is not copied here: the builder takes it from `src/studio/studio.js` each time, so
the website and the application always show the same sphere.

No server-side code, no cookies, no analytics, no request to any other site. Every figure on the
Scientific validation page comes from the reports in `docs/beta/`; change a figure there first.

## Build

Standard library only (Python 3.9 or later).

```bash
python website/build.py --out /tmp/helios-site
```

For the four addresses:

```bash
python website/build.py --out site --site-url https://helioslab.bio --app-url https://app.helioslab.bio --docs-url https://docs.helioslab.bio --contact hello@helioslab.bio --operator "Helios Lab"
```

| Option | Effect when given | When left out |
|---|---|---|
| `--app-url` | Every “Launch Studio” goes to the Studio | They go to a page that says the Studio is not online yet |
| `--site-url` | Canonical links and absolute links between the hosts | Relative links; the site works from any address |
| `--docs-url` | The documentation's links and canonical address use its own host | The documentation lives under `/docs/` |
| `--contact` | The Contact page shows the address | It says an address will be published before the beta opens |
| `--repo-url` | The documentation links to the source code | No link |
| `--operator`, `--year` | Footer | “Helios Lab”, the current year |

One file that opens from disk, for previews and review (not for hosting):

```bash
python website/build.py --single-file /tmp/Helios-Lab-Website.html
```

The builder refuses to write into a directory that is not empty or over an existing file.

## Check

```bash
python website/tests/test_site.py
```

```bash
python website/tests/run_browser.py
```

The first reads the built files: every page and link, the headline, the primary action, no script or
style inline, nothing loaded from another site, the former company name absent, no claim words. The
second opens the site in Chromium at desktop and phone widths: the sphere paints, moves, pauses and
respects reduced motion; the font loads; nothing overflows; the menu works; a missing page returns 404.
It needs Node with Playwright (`NODE_PATH` pointing at it). `--shots DIR` saves screenshots.

## Serve

Any static file server works. The supported way is the proxy in `hosted/deploy/` with
`compose.sites.yml`, which adds the security headers (a policy that allows nothing from other origins)
and the 404 page. Steps for `helioslab.bio`: `docs/independence/DOMAIN-SETUP.md`.

## Edit

- Pages are in `pages/`. The first line of each is a comment with its address, title, description and
  menu entry. `{{app}}`, `{{site}}`, `{{docs}}` and `{{assets}}` are filled in by the builder.
- `<!--if has_app-->…<!--else-->…<!--end-->` chooses text by what the build was given (`has_app`,
  `has_contact`, `has_repo`).
- `shell.html` is the frame around every page; `site.css` and `site.js` are the only style and script.
- Add nothing that is not true today: no testimonials, partners, publications, results or efficacy
  statements. `tests/test_site.py` fails on the usual wording of such claims.
