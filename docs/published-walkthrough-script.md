# Three-minute walkthrough: the published experiment

A spoken script for showing [the published experiment](published-walkthrough.md)
to a scientist. About 500 spoken words, roughly three minutes. Actions are in
brackets.

**Before you start.** Helios does not ship the measurements. Download
[`GDSC2_public_raw_data_27Oct23.csv.zip`](https://cog.sanger.ac.uk/cancerrxgene/GDSC_release8.5/GDSC2_public_raw_data_27Oct23.csv.zip)
from Sanger, run `python src/workspace.py serve`, open
`http://127.0.0.1:8765/`, press **Load published experiment** and choose the
file in the import box (about 7 seconds). The import is kept on this machine,
so later loads open straight to the results. Look at question 3: if it says
the research weights are not installed, read the alternative line in part 3.

---

**0:00 — Opening.** This is Helios's local workspace. Nothing here leaves the
machine. New uploads start blinded, so you can record predictions before
anyone sees outcomes. To show how the comparison reads, I'll open one public
experiment instead. *[Press **Load published experiment**.]*

**0:20 — What was tested.** *[Results tab, question 1.]* Talazoparib, a PARP1
and PARP2 inhibitor; here is its structure. Two small cell lung cancer lines,
NCI-H1105 and NCI-H146, at 10 nanomolar, CellTiter-Glo, from the Sanger GDSC2
release 8.5. On exposure: these plates record four days from treatment to
readout. Sanger’s general GDSC2 protocol specifies 72 hours after dosing. The
exact exposure for these plates is unresolved. *[Point at the two links: the
data dictionary and Sanger's protocol.]* The data are credited to Genome
Research Limited under Sanger's data policy, linked here. Helios doesn't store
the readings: each machine imports Sanger's own file, and Helios checks its
checksum before it uses it. We chose this pair by a written rule, committed
before we looked at any outcome or prediction for it.

**1:00 — What happened.** *[Question 2.]* NCI-H146 wells gave 74 percent of
the CellTiter-Glo signal of their own plates' DMSO wells; NCI-H1105 wells gave
93. The signal was about 19 points lower for NCI-H146. CellTiter-Glo measures
ATP, so a lower signal means fewer metabolically active cells; it doesn't tell
slower growth from cell death. Each plate has its own 126 DMSO wells for 100
percent and 28 blanks for zero. One drug well per plate: three plates for
H1105, two for H146. *[Point at the plate rows.]* The plates overlap, from 76
to 98 percent against 69 to 80, so this is a small difference.

**1:35 — What Helios predicted.** *[Question 3.]* Beside the measurements are the
frozen checkpoints. E2, which reads RNA expression, predicted the opposite
order: a lower value for H1105 than for H146. The measured signal was lower
for H146, so E2's ordering of this pair is wrong, and the page marks it wrong.
E1 gives both lines the same value because they share the same tissue, lung:
it uses only the drug, the dose and the tissue, so it can't order two lines
from one tissue. E0 uses only the drug and the dose. Talazoparib was in
training; these two lines and their donors were not, but the scaling step did
see them, so this is development data, not a test.

*If the weights are not installed:* the predictions read "unavailable." The
measurements are still real. We never substitute the synthetic model.

**2:15 — What might explain it.** *[Question 4.]* The best-known marker is
SLFN11: higher SLFN11, more sensitive to PARP inhibitors. H1105 has far more
SLFN11, so the literature expects H1105 to be more sensitive. In the original
paper it was: IC50 6.5 against 12 nanomolar, after five or seven days. In
GDSC2, H146 gave the lower signal. So the published association does not
explain this pair, and the page says so. The exposures differ, and nothing
here tests whether that is why. SLFN11 is also not one of the 200 genes E2
uses; a published association and a model feature are different things.

**2:45 — Close.** Across 459 lines at the top dose, 10 micromolar, the SLFN11
link holds, in both the data and the model; for this one pair it doesn't. That
is the point of the comparison: measurement, prediction and evidence side by
side, each with its source. For your own plates, start a new session; it opens
blinded.
