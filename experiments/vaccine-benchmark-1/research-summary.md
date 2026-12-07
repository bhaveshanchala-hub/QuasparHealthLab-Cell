# Can Helios help pick neoantigens a patient's T cells already recognize? — public research summary

**Research use only. Not medical advice or a treatment recommendation.**

## What we asked
When a researcher already has a list of candidate neoantigens for one patient
and can only afford to test three of them, does our tool (Helios) pick three
that include at least one the patient's own T cells **already recognize** more
often than the standard binding-prediction method does — at the same budget of
three tests? Finding one useful candidate counts as success; there is no single
"correct" answer to recover.

We measured **existing T-cell recognition**, not responses created by a vaccine.
We checked every candidate dataset and kept those two things strictly separate.

## What we tested it on
The only openly available, purpose-built benchmark with individually-tested
recognition labels is **TESLA** (a published consortium dataset: 608 candidate
peptides individually tested across 6 patients with melanoma or lung cancer).
We audited it and the other major cohorts against their original publications
and reproduced the key counts independently.

**Important honesty caveat:** Helios had already seen TESLA during earlier work,
so these are **development** results, not an independent confirmation. Six
patients is also far too few to prove anything. We treat this as a descriptive
look, not a verdict.

## What we found

**Favorable.** For one patient, the standard binding method's three picks were
all unrecognized, but Helios used the tumor's own evidence to surface a
candidate the patient's T cells did recognize — a hit the standard method
missed. This is exactly the situation the tool is meant to help with.

**Null (no improvement in the headline number).** A transparent, tumor-aware
version of Helios matched the standard method's overall success rate (it found a
hit for 4 of 6 patients, same as the baseline) — but it helped a *different* set
of patients. Knowing the tumor changed *which* patients were helped, not *how
many*. We also found that three features often cited as immunogenicity "rules"
(hydrophobicity, agretopicity, foreignness) contributed nothing beyond binding
strength and tumor abundance on this data, and we report that plainly.

**Unfavorable.** The specific Helios method we had committed to in advance
actually did slightly **worse** than the standard method overall: it found a hit
for 3 of 6 patients versus the standard method's 4 of 6. It gained one patient
but lost two — because when it demoted a strong binder in favour of
tumor-evidence, it sometimes traded away a candidate that would have worked.

## How sure are we
**Not sure at all.** With only six patients the result is statistically
indistinguishable from "no difference" in either direction. Properly settling a
worthwhile (10-percentage-point) difference would need on the order of a few
hundred patients. We have therefore made **no claim of benefit**, and we have
written a formal request for an independent, individually-labelled cohort to
test this honestly.

## The bottom line
At an equal three-test budget, on development data: the pre-registered Helios
method gave a net of **one fewer** patient a confirmed hit than the standard
method (gained 1, lost 2), while a transparent variant broke even on count. We
cannot yet say Helios helps, and we will not say so until an independent cohort
is tested.

## Follow-up: does looking up prior research help? (retrieval / "RAG")
We then asked a sharper question: at the same three-test budget, does letting the
model **retrieve prior recognition results from other patients** help it find a
candidate the patient's own T cells already recognize? On the development data we
could legitimately use, the answer was **no change** — retrieval altered **none**
of the six patients' picks, and the model gave the retrieved evidence **zero
weight**. The reason is biological: these neoantigens are almost all **private**
to one patient, so there was essentially nothing matching to retrieve from the
others. This is a limit of the small, single-study library we had in hand, not
proof that retrieval is useless. A fair test needs a much larger library of
recognized neoantigens across many studies (public databases such as CEDAR and
the Müller release), which we have audited and specified. Because retrieval did
not improve the ranking, we are **not** spending a scarce independent test on it;
instead we keep the stronger ranking method and show the retrieved prior results
as **cited background evidence** only. **No treatment recommendation.**
