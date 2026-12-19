"""Checks of the built website. Run directly:  python website/tests/test_site.py

The site is static, so the checks read the built files: every page is there, every link goes somewhere,
nothing is loaded from another site, the sphere is the Studio's own, and the figures quoted on the
validation page are the ones in the committed result files.
"""
import json
import re
import subprocess
import sys
import tempfile
import unittest
from html.parser import HTMLParser
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BUILD = ROOT / "website" / "build.py"
PAGES = ["/", "/platform/", "/research/", "/validation/", "/docs/", "/docs/formats/", "/docs/local/",
         "/docs/hosting/", "/docs/api/", "/about/", "/contact/", "/launch/"]
HEADLINE = "Accelerating personalized cancer vaccine discovery."


class Links(HTMLParser):
    def __init__(self):
        super().__init__()
        self.href, self.loaded, self.text, self.inline_script = [], [], [], 0
        self._skip = 0

    def handle_starttag(self, tag, attrs):
        a = dict(attrs)
        if tag == "a" and "href" in a:
            self.href.append(a["href"])
        if tag in ("script", "img", "iframe", "video", "audio", "source", "embed", "object"):
            if a.get("src") or a.get("data"):
                self.loaded.append(a.get("src") or a.get("data"))
            elif tag == "script":
                self.inline_script += 1
        if tag == "link" and a.get("rel") in ("stylesheet", "icon", "preload", "preconnect", "dns-prefetch"):
            self.loaded.append(a.get("href", ""))
        if tag in ("script", "style"):
            self._skip += 1

    def handle_endtag(self, tag):
        if tag in ("script", "style"):
            self._skip -= 1

    def handle_data(self, data):
        if not self._skip:
            self.text.append(data)


def build(*args):
    out = Path(tempfile.mkdtemp(prefix="helios-site-")) / "site"
    done = subprocess.run([sys.executable, str(BUILD), "--out", str(out), "--year", "2026", *args],
                          capture_output=True, text=True)
    if done.returncode:
        raise AssertionError(done.stderr or done.stdout)
    return out


def read(out, path):
    file = out / "404.html" if path == "/404.html" else out / path.strip("/") / "index.html"
    parsed = Links()
    text = file.read_text(encoding="utf-8")
    parsed.feed(text)
    return text, parsed


def words(parsed):
    return re.sub(r"\s+", " ", " ".join(parsed.text))


class Default(unittest.TestCase):
    """Built with no addresses: one host, documentation under /docs/, no Studio to launch."""

    @classmethod
    def setUpClass(cls):
        cls.out = build()

    def test_every_page_is_built_with_a_title_and_a_description(self):
        for path in PAGES + ["/404.html"]:
            text, _ = read(self.out, path)
            self.assertRegex(text, r"<title>[^<]{8,}</title>", path)
            self.assertRegex(text, r'<meta name="description" content="[^"]{20,}">', path)
            self.assertNotIn("{{", text, path)
            self.assertNotIn("<!--if", text, path)

    def test_the_home_page_carries_the_headline_the_sphere_and_launch_studio_first(self):
        text, parsed = read(self.out, "/")
        self.assertIn(f"<h1>{HEADLINE}</h1>", text)
        self.assertIn('<canvas id="orb"', text)
        hero = text[text.index('class="hero"'):text.index("</section>")]
        first = re.search(r'<a class="(\w+)" href="([^"]+)">\s*([^<]+)', hero[hero.index('class="acts"'):])
        self.assertEqual((first.group(1), first.group(3).strip()), ("go", "Launch Studio"))

    def test_the_navigation_names_every_section_asked_for(self):
        text, _ = read(self.out, "/platform/")
        nav = text[text.index('<nav id="nav"'):text.index("</nav>")]
        labels = [re.sub(r"\s+", " ", m).strip() for m in re.findall(r">([^<]+)</a>", nav)]
        self.assertEqual(labels, ["Platform", "Research", "Scientific validation", "Documentation", "About",
                                  "Contact", "Launch Studio"])
        self.assertIn('aria-label="Helios Lab home"', text)

    def test_every_link_leads_to_a_file_that_was_built(self):
        for path in PAGES + ["/404.html"]:
            _, parsed = read(self.out, path)
            for href in parsed.href:
                if href == "#content":
                    continue
                self.assertTrue(href.startswith("/"), f"{path}: {href} leaves the site")
                target = self.out / href.lstrip("/")
                if href.endswith("/"):
                    target = target / "index.html"
                self.assertTrue(target.is_file(), f"{path}: {href} leads nowhere")

    def test_nothing_is_loaded_from_another_site_and_no_script_is_inline(self):
        for path in PAGES:
            text, parsed = read(self.out, path)
            self.assertEqual(parsed.inline_script, 0, path)
            self.assertNotRegex(text, r'\sstyle="', path)
            for src in parsed.loaded:
                self.assertTrue(src.startswith("/assets/"), f"{path}: loads {src}")
                self.assertTrue((self.out / src.lstrip("/")).is_file(), f"{path}: {src} is missing")
        for name in ("site.css", "site.js"):
            body = (self.out / "assets" / name).read_text(encoding="utf-8")
            self.assertNotRegex(body, r"https?://", name)
            for call in ("fetch(", "XMLHttpRequest", "sendBeacon", "localStorage", "document.cookie", "WebSocket"):
                self.assertNotIn(call, body, name)

    def test_the_sphere_is_the_studio_s_own_drawing_code(self):
        studio = (ROOT / "src" / "studio" / "studio.js").read_text(encoding="utf-8")
        core = studio[studio.index(" const {sin,cos,PI,sqrt}=Math"):studio.index(" let frame=0, elapsed=0")]
        self.assertIn("N=5200", core)
        self.assertIn("function paint(t){", core)
        self.assertIn(core, (self.out / "assets" / "site.js").read_text(encoding="utf-8"))
        self.assertEqual((self.out / "assets" / "dm-sans.woff2").read_bytes(),
                         (ROOT / "src" / "studio" / "dm-sans.woff2").read_bytes())
        self.assertTrue((self.out / "assets" / "OFL.txt").is_file())

    def test_the_colours_and_the_mark_are_the_studio_s(self):
        css = (self.out / "assets" / "site.css").read_text(encoding="utf-8")
        studio = (ROOT / "src" / "studio" / "style.css").read_text(encoding="utf-8")
        for token in ("--ink:#24232b", "--violet:#6845e8", "--deep:#5932cb", "--lilac:#f0edff", "--line:#e9e8ee"):
            self.assertIn(token, css)
            self.assertIn(token, studio)
        text, _ = read(self.out, "/")
        mark = '<ellipse rx="6" ry="14"/><ellipse rx="6" ry="14" transform="rotate(45)"/>'
        self.assertIn(mark, text)
        self.assertIn(mark, (ROOT / "src" / "studio" / "index.html").read_text(encoding="utf-8"))

    def test_the_figures_on_the_validation_page_are_the_recorded_ones(self):
        accuracy = ROOT / "docs" / "beta" / "accuracy"
        local = json.loads((accuracy / "records-local.json").read_text())
        hosted = json.loads((accuracy / "records-hosted.json").read_text())
        ranking = json.loads((accuracy / "ranking.json").read_text())["the_one_learned_ranker_evaluation"]
        _, parsed = read(self.out, "/validation/")
        page = words(parsed)
        for number in (local["checked"], hosted["checked"], local["checked"] + hosted["checked"]):
            self.assertIn(f"{number:,}", page)
        self.assertEqual((local["defects"], hosted["defects"]), (0, 0))
        self.assertEqual((ranking["learned_top3_coverage"], ranking["binding_top3_coverage"]), ("22 of 80", "20 of 80"))
        self.assertFalse(ranking["registered_bar_met"])
        self.assertRegex(page, r"Learned ranking model\s+22\b")
        self.assertRegex(page, r"Binding only\s+20\b")
        self.assertIn("+2.5 percentage points", page)
        self.assertIn("−2.5 to +7.5", page)
        self.assertRegex(page, r"Registered bar\s+not met")
        home = words(read(self.out, "/")[1])
        self.assertIn("50,973", home)
        self.assertIn("22 vs 20 of 80", home)
        self.assertIn("Not measured", home)

    def test_what_is_unmeasured_or_unopened_is_said_and_nothing_is_claimed(self):
        everything = " ".join(words(read(self.out, p)[1]) for p in PAGES)
        for sentence in ("For research use only", "It is not a medical device", "Not open yet",
                         "No researcher has used this version in a study",
                         "Helios Lab has no peer-reviewed publications",
                         "no publications, clinical results or partnerships to report",
                         "Contributions are switched off"):
            self.assertIn(sentence, everything)
        for claim in (r"testimonial", r"trusted by", r"our partners", r"as seen in", r"published in",
                      r"clinically (proven|validated)", r"improves? (survival|outcomes)", r"FDA",
                      r"\d+(\.\d+)?% (accura|sensitiv|specific)", r"state[- ]of[- ]the[- ]art", r"breakthrough"):
            self.assertNotRegex(everything, re.compile(claim, re.I))

    def test_the_former_name_appears_nowhere(self):
        for file in self.out.rglob("*"):
            if file.is_file() and file.suffix in (".html", ".css", ".js", ".txt", ".json", ".svg", ".csv"):
                if file.name == "OFL.txt":
                    continue
                self.assertNotRegex(file.read_text(encoding="utf-8"), re.compile(r"quaspar|\bqhl\b", re.I), file.name)

    def test_without_an_address_the_site_says_so_instead_of_linking_nowhere(self):
        text, parsed = read(self.out, "/contact/")
        self.assertIn("A contact address will be published here before the public beta opens.", words(parsed))
        self.assertNotIn("mailto:", text)
        text, parsed = read(self.out, "/")
        self.assertIn('<a class="go" href="/launch/">', text)
        self.assertIn("Helios Studio is not online yet.", words(read(self.out, "/launch/")[1]))
        self.assertIn("No download is published yet.", words(read(self.out, "/docs/local/")[1]))


class FourHosts(unittest.TestCase):
    """Built for helioslab.bio with the Studio and the documentation on their own names."""

    @classmethod
    def setUpClass(cls):
        cls.out = build("--site-url", "https://helioslab.bio", "--app-url", "https://app.helioslab.bio",
                        "--docs-url", "https://docs.helioslab.bio", "--contact", "hello@helioslab.bio")

    def test_launch_studio_goes_to_the_application_from_every_page(self):
        for path in PAGES:
            text, _ = read(self.out, path)
            self.assertIn('<a class="cta" href="https://app.helioslab.bio/">Launch Studio</a>', text, path)
        self.assertIn('<a class="go" href="https://app.helioslab.bio/">', read(self.out, "/")[0])

    def test_links_name_the_right_host_and_only_these_hosts(self):
        allowed = ("https://helioslab.bio/", "https://app.helioslab.bio/", "https://docs.helioslab.bio/",
                   "mailto:hello@helioslab.bio", "/assets/")
        for path in PAGES:
            text, parsed = read(self.out, path)
            for href in parsed.href:
                if href == "#content":
                    continue
                self.assertTrue(href.startswith(allowed), f"{path}: {href}")
                self.assertNotIn("helioslab.bio/docs/", href, f"{path}: documentation has its own name")
            where = "https://docs.helioslab.bio" + path[len("/docs"):] if path.startswith("/docs/") else \
                "https://helioslab.bio" + path
            self.assertIn(f'<link rel="canonical" href="{where}">', text)
        self.assertIn('href="https://docs.helioslab.bio/formats/"', read(self.out, "/docs/")[0])

    def test_the_contact_address_given_is_the_one_shown(self):
        text, parsed = read(self.out, "/contact/")
        self.assertIn('href="mailto:hello@helioslab.bio"', text)
        self.assertNotIn("will be published", words(parsed))


class Builder(unittest.TestCase):
    def run_build(self, *args):
        return subprocess.run([sys.executable, str(BUILD), *args], capture_output=True, text=True)

    def test_it_refuses_a_directory_with_something_in_it_and_bad_addresses(self):
        out = build()
        again = self.run_build("--out", str(out))
        self.assertNotEqual(again.returncode, 0)
        self.assertIn("not empty", again.stderr)
        fresh = Path(tempfile.mkdtemp()) / "x"
        for bad in (["--site-url", "http://helioslab.bio"], ["--site-url", "https://helioslab.bio/path"],
                    ["--contact", "not an address"], ["--docs-url", "https://docs.helioslab.bio"]):
            done = self.run_build("--out", str(fresh), *bad)
            self.assertNotEqual(done.returncode, 0, bad)
            self.assertFalse(fresh.exists(), bad)

    def test_the_single_file_preview_holds_every_page_and_needs_nothing_else(self):
        target = Path(tempfile.mkdtemp()) / "preview.html"
        done = self.run_build("--single-file", str(target))
        self.assertEqual(done.returncode, 0, done.stderr)
        text = target.read_text(encoding="utf-8")
        for path in PAGES:
            self.assertIn(f'data-route="{path}"', text)
        self.assertIn(HEADLINE, text)
        self.assertNotRegex(text, r'(src|href)="(https?:)?//')
        self.assertNotRegex(text, r'(src|href)="/[^"]')
        self.assertIn("data:font/woff2;base64,", text)
        self.assertNotEqual(self.run_build("--single-file", str(target)).returncode, 0)


if __name__ == "__main__":
    unittest.main(verbosity=2)
