# Three-minute walkthrough: the published experiment

A spoken script for showing [the published experiment](published-walkthrough.md)
to a scientist. About 430 words, roughly three minutes. Actions are in
brackets. Before you start, run `python src/workspace.py serve`, open
`http://127.0.0.1:8765/`, load the experiment once and look at question 3: if
it says the research weights are not installed, read the alternative line in
part 3.

---

**0:00 — Opening.** This is QHL's local workspace. Nothing here leaves the
machine. New uploads start blinded, so you can record predictions before
anyone sees outcomes. To show how the comparison reads, I'll open one public
experiment instead. *[Press **Load published experiment**.]*

**0:20 — What was tested.** *[Results tab, question 1.]* Talazoparib, a PARP1
and PARP2 inhibitor; here is its structure. Two small cell lung cancer lines,
NCI-H1105 and NCI-H146, at 10 nanomolar for four days, CellTiter-Glo, from the
Sanger GDSC2 release 8.5. *[Point at the source link.]* Every well links back to
its plate and position in the public file. We chose this pair by a written
rule, committed before we looked at any outcome or prediction for it.

**0:50 — What happened.** *[Question 2.]* NCI-H146 kept 74 percent of its DMSO
signal; NCI-H1105 kept 93. So NCI-H146 was inhibited more, by about 19
points. Each plate has its own 126 DMSO wells for 100 percent and 28 blanks for
zero. One drug well per plate: three plates for H1105, two for H146. *[Point at
the plate rows.]* The plates overlap, from 76 to 98 percent against 69 to 80,
so this is a small difference.

**1:25 — What QHL predicted.** *[Question 3.]* Beside the measurements are the
frozen checkpoints. E0 and E1 give both lines the same value; they have no
cell-specific term. E2, which reads expression, predicts H1105 slightly more
inhibited, the wrong order, and the page marks it wrong. Talazoparib was in
training; these two lines and their donors were not, but the scaling step did
see them, so this is development data, not a test.

*If the weights are not installed:* the predictions read "unavailable." The
measurements are still real. We never substitute the synthetic model.

**2:05 — What might explain it.** *[Question 4.]* The best-known marker is
SLFN11: higher SLFN11, more sensitive to PARP inhibitors. H1105 has far more
SLFN11, so the literature expects H1105 to be more sensitive. In the original
paper it was: IC50 6.5 against 12 nanomolar, after five to seven days. In GDSC2,
after four days, it went the other way. So the published association does not
explain this pair, and the page says so. It also shows that SLFN11 is not one
of the 200 genes E2 uses; a published association and a model feature are
different things.

**2:40 — Close.** Across 459 lines at the top dose, 10 micromolar, the SLFN11
link holds, in both the data and the model; for this one pair it doesn't. That
is the point of the comparison: measurement, prediction and evidence side by
side, each with its source. For your own plates, start a new session; it opens
blinded.
