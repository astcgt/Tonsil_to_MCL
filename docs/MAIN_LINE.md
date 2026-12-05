> **繁體中文版：[MAIN_LINE.zh.md](MAIN_LINE.zh.md)**

# The main line: the results that hold

This file collects only the results that are **positive and that currently hold**.
Every one of them carries its numbers and the file they come from.
The parts we overturned ourselves are not here; they are in section 6 of `REPORT_v3.md`
(251 rows, one verdict each).

Everything was computed from public data on a computer.
**No result here has been through a wet-lab experiment.**

---

## In one sentence

Mantle cell lymphoma is pinned to a single normal B-cell state.
Once that state is subtracted, what remains collects on a seven-letter piece of DNA.
It opens a programme that defends the cell against ferroptosis.
The proteins that read that DNA are redundant with each other, but all of them must pair
with **MafG**.
So MafG is the one point where the whole protein set converges.

---

## 1. The cut: compare with a normal cell at the same stage

Almost every MCL study compares the tumour with normal B cells as a whole.
MCL looks like a B cell that has not grown up yet.
So half of what that comparison measures is development, not cancer.

This project asks instead: **how does the tumour differ from the normal B cell at the same
stage of development?**

Four steps.
Build a reference of normal B-cell development (46,216 tonsil B cells, 46 of the 48
annotated states matched, RNA and chromatin from the same nucleus).
Give each tumour cell a soft position over those states.
Let the model predict what a normal cell at that position would express.
Subtract the prediction from the measurement; what remains is the part development cannot
explain.

Source: `results/110_revisit_fig7.json`, `results/120_summary.json`.

## 2. The tumour is pinned to a single state

**Two methods and two molecular layers give the same answer: the tumour sits at the
non-class-switched memory B cell (ncsMBC).**

- Per-cell correlation matching: **90.0%**.
- The original paper's method (cluster each patient, annotate at cluster level with atlas
  markers): **99.8%**.
- On normal cells from 6 held-out donors that method mislabels the naive side as memory
  only **6.3%** of the time.
- The chromatin of the same nucleus agrees (ATAC position 0.965 / 0.892; 0 = naive-like,
  1 = ncsMBC-like).

The original paper says these cells are "not frozen at a particular stage of maturation"
and places the markers between activated naive and germinal-centre commitment.
That paper read a marker dotplot **by eye** after clustering; it did not project the cells
onto an atlas.
Reading the marker set of its own Fig. 7H with a fixed rule, almost every cluster scores
highest for the germinal-centre set.
So the paper's reading cannot be reproduced from its own marker set.

**Three limits, stated plainly.**
- An earlier version used "effective number of states, 2.89 against 3.32" as evidence.
  That measures how sharply each cell is matched, not how widely the tumour is spread. It
  is retracted (row 243 of the honest record).
- The cells of the MCL specimens sit closer to memory than the atlas as a batch (an
  exploration that was not pre-registered). Estimated from the 462-cell memory group the
  shift is about 0.09, and both layers stay on the memory side after it is removed;
  estimated from the naive-side group, which has only 29 cells, the shift is 0.27
  (chromatin) and 0.42 (RNA), and both layers then fall in the middle. So "the two layers
  agree" holds in every scenario; "the absolute position is memory" does not.
- The literature calls conventional MCL naive-like from DNA methylation (Queirós 2016,
  Nadeu 2020). Methylation is a different quantity, and this project does not overturn it.

**Is being pinned a precondition for the subtraction? No.**
The subtraction uses soft weights, so it works even if the tumour is spread out.
Redone with the paper's interval as the matched state, the residual ranking still agrees
with the original method (Spearman 0.879) and the `SLC7A11` window is still there.
So "pinned" is an observation, not a requirement of the subtraction.

Two results of the original paper were reproduced along the way:
the chrY-loss subclone is bimodal in both patients (ΔBIC 1,839 and 5,815; Cohen's d 2.20
and 2.75), and inferCNV separates tumour from normal (against 5,298 normal tonsil B cells
as reference, 100% / 70.8% of tumour cells exceed the 99th percentile, against 0% of the
normal B cells in the same specimen).

Source: `top_states`, `chrY` and `infercnv` in `results/110_revisit_fig7.json`;
`results/345_paper_method.json` (the paper's method and the held-out validation),
`results/345_residual_compare.json` (residuals with the matched state swapped),
`results/346_modality_position.json` (chromatin of the same nucleus),
`results/346b_batch_shift.json` (batch shift).

## 3. What remains collects on seven letters: TGACTCA

The ATAC data were re-measured on the atlas's own **215,204** peak coordinates.
Tumour and normal use exactly the same intervals.
Across **217,705** gene–peak pairs the tumour opens **2,572** links and closes **3,845**.

**TGACTCA** — the landing site of the AP-1 and small Maf families — is unusually common
among the newly opened ones.

**This one needs to be stated carefully.**
After correction 54 transcription factors are enriched, which collapse into **49**
independent groups.
AP-1 / MARE is the **largest consistent block** (11 groups, mean enrichment 1.33×).
The GC-box block is larger still (20 groups, 41%) but averages only 1.15×.
And **the two strongest groups are in fact interferon** (STAT1::STAT2 1.56×, IRF1 1.52×).
**So this table on its own does not name AP-1.** What names it is the three independent
pieces of evidence below.

In the other direction, B-cell identity factors retreat (POU2F3 0.70×, POU5F1 0.83×).

**Redone with other normal controls (step 345)**: with the paper's interval, with ncsMBC
only, and even with a deliberately wrong germinal-centre state as the control, the
AP-1 / MARE enrichment **is present on every arm** (1.25× for the original 9 states, 1.14×
for the paper's interval, 1.17× for germinal centre), and so is interferon.
So it is not an artefact of picking the wrong control.
But it also means **swapping the control cannot tell whether AP-1 is a component of
ordinary B-cell activation**.
A correction as well: the normal control of step 52 is in fact 9 states (including csMBC
and two DZ states), not only the 4 the tumour matches to.
Source: `results/345_rewiring_arms.json`.

**Separating it with external activated B cells (step 347b, D-031): cannot be done.**
BCR-stimulation data from peripheral blood B cells (Calderon 2019) were used to split the
sites into "opens on activation" and "does not open on activation".
The two peak sets overlap only 38%, and the "does not open" layer has too few AP-1 entries
(177, against a registered minimum of 300), so the test has no power.
A by-product: tonsil "NBC early activation" behaves like NBC on this activation axis, so it
cannot serve as the activation control.
Source: `results/347b_activation_control.json` (rows 244 and 245 of the honest record).

Source: `results/81_eregulon_gc_adjusted.csv`, `results/336_motif_groups.json`,
`results/26_peak_annotated.csv` (row count), `results/52_rewiring_annotated.csv.gz` (row
count and flags).

## 4. What it opens is the programme that stops the cell rusting

Ferroptosis is death by iron-catalysed oxidation of the lipids in the cell membrane; think
of it as **the cell rusting**.
Cells make antioxidant "rust-proofing" to hold it off.
The tumour switches that production line on as a whole.

The clearest case is `SLC7A11`, which imports the raw material.
Expected expression at the matched normal state is **0.001**, that is, not expressed.
Measured in the tumour it is **0.206**.
A window of about **200×**.

**Stated plainly: that window comes almost entirely from one patient.**
The tumour of M102 reads 117 CPM, the tumour of M413 only 0.81 CPM — lower than the normal
B cells in M413's own specimen (3.46 CPM).
With 0 of 5 in the external patients as well (row 49), 1 of 7 patients shows it today.
So this is **one patient's tumour-specific handle**, not a general property of MCL (row 246
of the honest record).

Five consecutive members of this line are also selective dependencies in DepMap
(z −2.89, −2.74, −2.60, −2.18, −1.65).

**One thing to state plainly**: that selectivity belongs to the **B-lymphoid lineage**, not
to MCL alone.
So the **expression** of `SLC7A11` is the only tumour-specific handle there is today.

Source: `results/121_window.json`, `results/347c_slc7a11_by_patient.json` (split by
patient), `results/09_depmap_mcl_dependency.csv`, `depmap` in
`results/figure_data_v4.json`.

## 5. Mutation did not cause this (and that is good news)

The density of somatic mutations on the newly opened peaks is **72.1/Mb**, against a
background of **65.3/Mb**.
That is **1.10×**, which is no difference at all.
The 21 genes of the axis carry **0** mutations that change an amino acid.
The same pipeline finds **50** in known cancer driver genes.

A mutation cannot be undone, whereas which positions are open can be changed with a drug.
A purely epigenetic dependency also has **no existing library of resistance mutations**.

Source: section 2.5 of `REPORT_v3.md`, `mut_density` in `results/figure_data_v2.json`.

## 6. A model that has never seen our samples points at the same hub

AlphaGenome 2 was trained on normal tissue only and has never seen these two patients.

**Breaking the MARE in the `MAFG` promoter (−769 bp)** shifts predicted expression
**3.1–3.2×** more than the neighbouring bases do
(Bonferroni p = 1.3 and 3.1 × 10⁻⁴).
The positive control works (`HMOX1` 2.18×) **and is selective** — only one of its three
TGACTCA copies scores.

The other test is cleaner still.
**The same stretch of DNA, only the cell state changes.**
The five `SLC7A11` elements open **1.97×** and **2.14×** under the tumour-like state.
Peaks in the same window that were not rewired open only **1.27×** and **1.19×**
(p = 1.9 × 10⁻⁵ and 7.9 × 10⁻⁴).
The sequence is identical, so the effects of length and composition cancel exactly.

**One of the three tests failed and has been retracted** (baseline accessibility was an
artefact of peak width; with width matched it reverses to 0.55×, p = 0.57).
All three are reported.

Source: section 2.6 of `REPORT_v3.md`, `alphagenome` / `ag_ism` / `cellcond` in
`results/figure_data_v4.json`.

## 7. The protein layer: two independent kinds of evidence point at the same residues

A **structure-blind** language model (ESM-2; 7 proteins, more than 60,000 variants) measures
evolutionary constraint from sequence alone.
The co-crystal `7X5E` measures the interface from coordinates alone.
Neither knows about the other.

The language model puts **14 of the 15 DNA-binding residues** derived from the co-crystal
in its top 20 (p = 8.3 × 10⁻¹¹).
For the 34 interface residues of MafG the median constraint percentile is **17.3**, against
**59.6** for the rest of the protein.
For FSP1 it is 26.5 against 56.3 (p = 2.1 × 10⁻¹¹).

Those positions are also **hostile to resistance**: the MafG interface tolerates **10.5%**
of substitutions, the whole protein **42.4%**.

**Stated plainly**: the two kinds of evidence point at the same positions, but they do not
agree on which substitution is worse (Spearman −0.10).

Source: sections 3.1–3.3 of `REPORT_v3.md`.

## 8. Why the target is MafG

The seven letters of DNA cannot themselves be a drug target.
What can be a target is the protein that reads them.
But the members of the AP-1 and BACH1 families are redundant — remove one and another takes
its place.

They have one thing in common.
To work on a MARE, **all of them must** pair with **MafG**.
There are several plugs and only one socket.

So MafG is the one point where the whole protein set converges, and the reason this axis can
be approached at all.

Source: sections 2.2 and 2.3 of `REPORT_v3.md`.

---

## Where the design line stands: it binds, it cannot choose yet

This section is **not part of the main line**. It is here only to state where the design
work actually stands.

**What holds.**
A 90-amino-acid mini-protein was designed.
Two independent structure models both say it grips the small MAF family tightly (AF3 z:
MafG 21.63, MafK 25.08, MafF 22.86).
Both say it grips more tightly than the natural partner does (native NRF2: 12.43 / 2.05 /
9.77).
Scrambling the letters of the sequence drops the score to near zero, so what is being
measured is shape, not "any protein scores".
The mechanism was measured directly as well: it lowers MafG's contact with DNA from 0.1419
in the scrambled control to 0.1283 / 0.1265 (about one third), while it barely touches the
DNA itself (0.022, against 0.128 for native NRF2), so no new DNA-binding dimer is created.
And 8 of the 10 lysines of MafG keep ≥50% side-chain accessibility, which the 2025
literature names as a necessary condition for degradation efficiency.

**What does not hold (downgraded; do not quote the old wording).**
It **cannot tell its targets apart**.
Re-scored with AF3, only one of six AP-1 off-targets is marginally cleared.
The design binds five off-target factors better than **their own natural partners** do
(+0.043 to +0.154).
So the correct description is: **a scaffold that binds tightly but cannot yet distinguish
partners.**
It is the starting point for another round of redesign, not a drug candidate.

**And one axis that cannot be measured.**
The design buys selectivity with a core asparagine.
What that costs in **folding stability** could not be measured in three attempts, because
that axis has no measured ground truth to calibrate against.
Public measured-stability datasets were searched as well; none fits.
See sections 2.65–2.68 of `REPORT_v3.md` and D-030 in `management/decision-log.md`.

---

## What cannot be claimed

**There is no wet-lab work at all.** Every result was computed from public data.
**Only two patients** contributed tumour samples; no third case exists in public data.
That the rust-proofing programme is switched on is a fact, but "switching it off would
treat the disease" remains an inference.
The dependency belongs to the B-lymphoid lineage, so B-cell depletion is a side effect that
would have to be faced.
Nobody has tested the designed molecule in a tube, and it currently cannot tell family
members apart.

## How this report is checked

The honest record lists **251** tests row by row, of which **51** are conclusions we
overturned or corrected ourselves.
Every number above must point at a source file, which `scripts/115_claim_provenance.py`
enforces at build time.
If a source is later overturned and the document does not follow, the report cannot be
built.
All checks run in one go with
`env/protdes/bin/python -I scripts/337_full_check.py` (14 items).
