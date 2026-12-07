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

## What we found
**Knowing the cell's RNA did not help.** Across 66 held-out lines and 1,340
panels:
- The cell-RNA picks scored **−4.76** (log2 fold change; more negative = stronger
  kill) versus **−4.75** for drug-and-dose alone — a difference of about
  **0.003**, with an uncertainty range that straddles zero.
- It also failed the honesty checks: it was **no better** than feeding a blank
  profile or another line's profile.
- Simpler and alternative cell methods (tissue type, pathways, PCA factors,
  retrieval of similar lines) did **no better**; the pathway method matched its
  own shuffled-gene control exactly (no real signal).

**Why so flat?** At the strong dose we registered (~10 µM), the task is nearly
**saturated**: in 99.9% of panels *every* method's three picks already included a
genuinely active drug, and all methods landed close to the best-possible
("oracle") score. There was almost no room for the cell's RNA to add anything.

**It changed choices, but as a coin flip.** The cell's RNA changed which three
drugs were picked about **1 panel in 9**. When it did, it **helped about as often
as it hurt** (76 vs 78 panels). In one real held-out line it swapped in a
slightly stronger drug (a small win); in another it dropped a strong killer for a
weaker one (a bigger loss). The small wins and larger losses cancel out.

## The bottom line
On this development data, at an equal three-test budget and the registered dose,
**knowing the unseen line's RNA did not produce a stronger measured result** than
drug-and-dose alone, and the apparent tiny difference was **not attributable to
the cell's own profile**. We make **no claim of benefit**. The lab should pick
three from drug and dose; the cell-profile ranking appears in the app only as a
clearly labelled **experimental** view. A fair next test would use an
**independent** cohort the model has not seen, ideally at a **lower, non-saturating
dose** where there is room for the cell's state to matter.
