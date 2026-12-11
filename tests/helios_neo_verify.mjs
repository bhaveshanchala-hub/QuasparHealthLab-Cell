// Browser regression for the Neoantigen shortlist view (local; not in CI — needs node + Playwright).
//   QHL_PYTHON=/path/to/python node tests/helios_neo_verify.mjs
// Launches the workspace, opens the Neoantigens tab, checks the synthetic case renders with picks, per-
// candidate reasoning, the source-gene/measured-change note, coverage labelling, and the paste-a-case path.
import { spawn } from "node:child_process";
import net from "node:net";
import os from "node:os";
import path from "node:path";
import fs from "node:fs";
import { fileURLToPath } from "node:url";
import { createRequire } from "node:module";
const require = createRequire(import.meta.url);
const { chromium } = require("playwright");
const ROOT = path.resolve(path.dirname(fileURLToPath(import.meta.url)), "..");
const PY = process.env.QHL_PYTHON || "python";
const workDir = fs.mkdtempSync(path.join(os.tmpdir(), "qhl-neo-"));
const checks = []; const pass = (n, c) => checks.push([c, n]);

const port = await new Promise(res => { const s = net.createServer(); s.listen(0, "127.0.0.1", () => { const p = s.address().port; s.close(() => res(p)); }); });
const base = `http://127.0.0.1:${port}`;
const server = spawn(PY, [path.join(ROOT, "src", "workspace.py"), "--work-dir", workDir, "serve", "--port", String(port)], { stdio: ["ignore", "pipe", "pipe"] });
let log = ""; server.stdout.on("data", c => log += c); server.stderr.on("data", c => log += c);
for (let i = 0; i < 200; i++) { if (log.includes(`http://127.0.0.1:${port}/`)) break; await new Promise(r => setTimeout(r, 200)); }

const browser = await chromium.launch();
const page = await browser.newPage({ viewport: { width: 1100, height: 1400 } });
const errs = []; page.on("console", m => { if (m.type() === "error") errs.push(m.text()); }); page.on("pageerror", e => errs.push(String(e)));
try {
  await page.goto(base, { waitUntil: "networkidle" });
  await page.click("#tab-neo");
  await page.waitForFunction(() => document.querySelector("#neo-cards")?.children.length >= 10, { timeout: 8000 });
  pass("ten candidate cards render", (await page.$$eval("#neo-cards .mc-decision", n => n.length)) === 10);
  pass("picks table has a Shortlist row", (await page.textContent("#neo-picks")).includes("Shortlist"));
  pass("source-gene vs measured-change note present", await page.$$eval("#neo-cards", n => n[0].textContent.includes("SOURCE GENE")));
  pass("synthetic colorectal flagged outside coverage", (await page.textContent("#neo-coverage")).includes("Outside development coverage"));
  // paste a melanoma case -> within coverage, two cards
  const mel = JSON.stringify({ case_id: "X-1", cancer_type: "melanoma", candidates: [
    { candidate_id: "A1", source_gene: "G1", hla_allele: "A*02:01", peptide: "SLDDYQHKV", net_affinity: 40, tumor_abundance: 100, binding_stability: 0.8, number_predicting: 10, assay_outcome: "recognized" },
    { candidate_id: "A2", source_gene: "G2", hla_allele: "B*07:02", peptide: "APRTLVLLL", net_affinity: 120, tumor_abundance: 20, binding_stability: 0.5, number_predicting: 3, assay_outcome: "untested" }] });
  await page.click("#panel-neo details > summary");
  await page.fill("#neo-input", mel);
  await page.click("#neo-explain");
  await page.waitForFunction(() => document.querySelector("#neo-cards").children.length === 2, { timeout: 8000 });
  pass("pasted melanoma case within coverage", (await page.textContent("#neo-coverage")).includes("Within development coverage"));
  pass("no horizontal scroll at 1100px", await page.evaluate(() => document.documentElement.scrollWidth <= window.innerWidth + 1));
  await page.setViewportSize({ width: 390, height: 1400 });
  pass("no horizontal scroll at 390px", await page.evaluate(() => document.documentElement.scrollWidth <= window.innerWidth + 1));
} catch (e) { pass("run without exception: " + e.message, false); }
pass("no console errors", errs.length === 0);
await browser.close(); server.kill();
const failed = checks.filter(([c]) => !c);
for (const [c, n] of checks) console.log(`${c ? "ok  " : "FAIL"}  ${n}`);
if (errs.length) console.log("console errors:\n" + errs.join("\n"));
console.log(`\n${checks.length - failed.length}/${checks.length} checks passed`);
process.exit(failed.length ? 1 : 0);
