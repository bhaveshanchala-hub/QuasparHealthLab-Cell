# Does knowing a cell line's RNA help pick which drugs to test? — plain-language summary

**Research use only. Not a treatment recommendation.** This is about **cancer
cell lines in a dish** (viability), not patients.

## What we asked
A researcher has a new, unseen cancer cell line, ten known drugs, and enough
material to test only **three**. Does knowing that line's **pretreatment gene
activity (RNA)** help Helios pick three drugs that kill it **harder** (a stronger
measured response) than picking from the **drug and its dose alone**? Picking a
good set of three is the goal — there is no single "right" drug.

## How we tested it honestly
We split the data so whole cell-line donors were **held out**: the model was
trained on 263 donor groups and scored on **66 it never saw**. For each held-out
line we drew panels of ten drugs **without looking at the results**, let each
method pick its three, and only then revealed the measured kill. We compared the
cell-RNA method against drug-and-dose alone, and against two honesty checks: the
same model fed a **blank average profile**, and fed **another line's profile**. We
wrote all of this down **before** fitting.

**Honesty caveat:** this held-out slice was looked at by earlier experiments, so
this is a **development** result, not an independent confirmation.

## What we found — the answer depends on the dose
**At the strong dose we registered as primary (~10 µM), knowing the cell's RNA
did not help.** Across 66 held-out lines and 1,340 panels the cell-RNA picks
scored **−4.76** (log2 fold change; more negative = stronger kill) versus
**−4.75** for drug-and-dose alone — about **0.003** apart, with an uncertainty
range straddling zero — and it was **no better** than a blank profile or another
line's profile. The reason is **saturation**: at ~10 µM, 99.9% of panels already
had a genuinely active drug among *any* three picks, so there was almost no room
to improve.

**But at a weaker, non-saturating dose (~0.625 µM), it did help.** Where the ten
drugs genuinely differ in effect, the line's **own** RNA improved the picks by
about **0.007 log2 [0.013, 0.001 stronger]** — beating drug-and-dose **and** both
honesty checks (a blank profile and a wrong line's profile), with a pathway-based
version independently beating its shuffled-gene control. The gain is **small**
(about 4% of the way from drug-and-dose to the best-possible pick) and this is
development data, but it is **real and specific to that line** — a blank or wrong
profile does not reproduce it.

**At the weakest dose (~0.039 µM) the benefit vanishes again** — too little is
killable for any method (the best-possible score is only −0.62), so there is no
signal to exploit.

**It changed choices more where it mattered.** The cell's RNA changed which three
drugs were picked about **1 panel in 9** at the saturating dose and **1 in 5** at
the non-saturating dose.

## The bottom line
On this development data, the honest answer is **dose-dependent**. At the
registered top dose, knowing the unseen line's RNA produced **no** stronger
measured result and the tiny difference was **not** attributable to the line's own
profile — **no claim of benefit** there. At a **non-saturating** dose, the line's
own RNA produced a **small but real and attributable** improvement that passed
both honesty checks. That is a **lead, not a verdict**: the lab should still pick
three from drug and dose, and the cell-profile ranking appears in the app only as
a clearly labelled **experimental** view. The fair next test is an **independent**
cohort the model has not seen, run **at that non-saturating dose**, to see whether
the ~0.625 µM result reproduces off development data.
