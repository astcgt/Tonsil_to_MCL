> **繁體中文版：[CONTROL_IS_THE_EXPERIMENT.zh.md](CONTROL_IS_THE_EXPERIMENT.zh.md)**

# The control is the experiment
### How the comparison group quietly decides the answer in single-cell differential analysis — and two diagnostics anyone can run

> This document is a **research story line**, not a paper draft. Its purpose is to organise
> results that are already finished, already validated and already recorded in section 6 of
> `REPORT_v3.md` (81 → 84 verdicts) into an argument that can be checked and can be
> falsified.
> Every number points at a script that can be re-run. **What is missing is written as
> missing.**

---

## 0. In one sentence (second revision, 2026-11-28)

**A single group-level scalar difference between two sets of cells, passed through
CP10K + log1p, creates a systematic offset in the difference of every gene that tilts with
expression level — the median is 17.9× larger than sampling noise, and its direction is
predicted by that scalar with 92% accuracy (r = +0.865); while the statistic one would most
naturally reach for to detect it cannot tell it from noise.**

> **Correction, 2026-11-28 10:40**: I originally called that scalar "total expression per
> cell", and **that was wrong**. What I actually computed is the row-sum **after**
> CP10K + log1p, which is a measure of **transcriptome complexity**. And since CP10K
> divides every cell by its own total, **a difference in raw total is removed exactly and
> cannot be the driver** — the mechanism I proposed is impossible on mathematical grounds.
> Measured across three quantities and six datasets they are strongly collinear (log-sum
> against raw total: Spearman **+0.886**; against number of genes detected: **+0.943**), so
> **the causal variable is not identified**. I also **understated** the magnitude: the raw
> RNA total differs by as much as **1.85×**, not the ±30% I wrote.
> **The empirical results are unaffected; what is affected is the mechanistic account.**
> This is the third mechanism I have been wrong about for this phenomenon (depth,
> compositional concentration, total RNA content), so **I am not offering a fourth** — the
> honest position is "a scalar predicts it, but which scalar is not yet settled".

Pre-registered, with a declaration set separated from a held-out set, over 40 public
datasets, 40 diseases and more than eight tissues.

### The history of the revisions, kept because it is where this line's credibility comes from

| Version | Claim | Outcome |
|---|---|---|
| First | "A differential analysis reports its comparison group at least as fully as it reports its subject" | **Rejected.** Across 323 public datasets the median effective donor count of the control group is 11.54 and only 4.3% have ECN < 1.5 — **this project is the outlier** (ECN 1.073). It triggered the falsification condition written in advance in section 5 |
| Second | Downgraded to "a cheap screening tool plus a catalogue of failures from a single case" | Still stands, but small |
| **Third (this one)** | **The expression tilt of CP10K is general, and it is a normalisation artefact** | **Validated on the held-out set** (17/20, median R 17.9), with the direction predicted by a global scalar (37/40, r = +0.865) |

**The comparison-group line has not disappeared; it has become second in order**: it is
still where all of this came from and it still carries two calibrated diagnostics (ECN,
RD), but it is not a general problem of the field.

## 1. Why this is a paper rather than a limitations paragraph

This is not the old advice about having a large enough sample. Every failure this project
hit shares three features:

1. **It changes the direction or the ranking of a conclusion**, not just the width of a
   confidence interval;
2. **Existing quality control does not see it** — cell counts, QC thresholds, batch
   correction and even the positive control all pass;
3. **It can be caught with a cheap diagnostic**, and nobody is running that diagnostic.

The third point carries all the weight of this story line. With 1 and 2 alone this is a
complaint; with 3 it becomes a workable proposal.

**But the benchmark limits the size of the proposal.** The original idea was "a problem of
the field, plus a solution", and the benchmark shows the problem appears in a small
minority of cases. So the correct position is **"a cheap screening tool, plus a failure
catalogue worked through to the end on one real failure case"** — a methodological
contribution, and **not** a general finding at the level of a Nature paper. That
distinction has to be stated by us rather than left to a reviewer.

---

## 2. The argument in five steps

### Step 1: a comparison group written up as "819 cells" is numerically one person

`tumour_specific = mean_tumour − mean_nontumour`, and of those 819 non-tumour cells,
**790 (96.5%) come from a single donor**. Replace the comparison group with "that donor
only" and the gene rankings of four methods have Spearman ρ = **0.995–0.999** (step 223).

A paper would report "819 cells, 2 donors". Both numbers are true, and neither is enough to
notice this.

### Step 2: the comparison group decides which methods agree with each other

The same data, four independent ways of "subtracting differentiation". **Before** and
**after** the subtraction, the pairwise agreement between methods **reverses**:

| Method pair | ρ before | ρ after |
|---|---|---|
| B–D | 0.823 | **0.340** |
| A–C | 0.052 | **0.409** |

So the familiar criticism that "the four methods disagree, therefore the conclusion is
unstable" is here **manufactured by the comparison group**, not a property of the signal
(step 220). And the method effect is global: **76.6% / 82.0% of genes** have a method
effect with q < 0.05.

### Step 3: a method can pass its own positive control **on the comparison group alone**

`ContrastiveVI`, on **its own tumour term**, ranks `CCND1` — the defining event of
t(11;14) — in the **bottom 50 of 4,012 genes**, for all 11 seeds; after the subtraction it
ranks in the **top 5**. Its score correlates with the comparison group at **0.968** and
with its own tumour term at **−0.012** (step 221, confirmed on the held-out set).

> **Passing a positive control does not mean the method saw the signal.**

### Step 4: how the comparison group is **defined** quietly selects something else, and it cannot be patched

Defining the control group as "marker-negative cells" (`CCND1 == 0`) is standard practice.
The consequence: across 19 external samples, **all ten reference genes that should not
change are shifted upwards** (+0.014 to +0.555, 10/0 in the same direction).

Three repairs, three failures:

| Repair | Result |
|---|---|
| Downsample to **exactly** 800 UMI | The offset barely moves (residual ratio 0.86–1.11) |
| The compositional explanation, "malignant transcriptomes are more concentrated" | The direction is opposite (entropy difference +0.0276, only 4/19 negative) |
| Per-cell anchor normalisation on highly expressed genes | The held-out validation **splits in sign** (`EEF1A1` +0.133 against `HPRT1` −0.151, the latter 0/19 positive) |

The mechanism is a **monotone tilt with expression level**: binning 10,466 genes into
expression deciles, the delta rises monotonically from **+0.0058 to +0.0851 (14.7×, 10/10
monotone)**, while the null control of "randomly splitting the same cells in half" is flat
on the same table (+0.0002 to +0.0015; overall r = +0.010, p = 0.32) (steps 242 / 243 /
248).

Because it is not a single scale factor, **no normalisation that assumes global scaling can
remove it**.

### Step 5: two cheap diagnostics catch the first four steps

**Diagnostic 1: effective comparison-group donor count (ECN)** = 1 / Σpᵢ² (the inverse
Simpson index of each donor's share of cells).
**It needs only the metadata**, not the expression matrix.

This is not a measure that merely looks reasonable; it is a **calibrated predictor**
(step 253): a gradient of imbalance was built from the 6 donors of the tonsil atlas and
compared against ground truth (ρ, the degree to which the result is reproduced by a single
donor):

| ECN | ρ |
|---|---|
| 1.02 | 0.9986 |
| **1.07** (this project) | **0.9944** |
| 1.47 | 0.9575 |
| 2.00 | 0.8505 |
| 6.00 | 0.6299 |

Spearman(ECN, ρ) = **−0.980** (n = 280, p = 7×10⁻¹⁹⁸).

**The nominal donor count only reaches −0.667** — and that is the number papers report.
Concretely enough to hurt: **"6 donors at 70/10/5/5/5/5" (ECN 1.96, ρ 0.929) behaves almost
exactly like "2 donors at 60/40" (ECN 1.92, ρ 0.891).**

One honest footnote: **the largest donor's share of cells** is a better predictor (+0.990)
than ECN's −0.980. Both are far better than the nominal donor count.

**Diagnostic 2: reference discordance (RD)** = the dispersion of the deltas of a set of
reference genes that **should not change**, with "randomly splitting the same cells in
half" as the null.
Calibration: the null gives RD_maxabs = **0.0227** and the real contrast **0.5550** →
**24.5×** (step 247).

---

## 3. Figures

| Figure | Content | Source |
|---|---|---|
| **1** | **The main result**: the distribution of the magnitude ratio R, the global scalar predicting the direction of the tilt, monotonicity having no discriminating power | `results/figs/tilt.svg` (`scripts/257_*`) |
| **2** | The benchmark: effective against nominal donor count in published data (**the field is broadly healthy; this project is the outlier**) | `results/figs/benchmark.svg` (`scripts/254_*`) |
| **3** | The mechanism: reference genes, and three normalisations that all fail | `results/figs/control.svg` (`scripts/251_*`) |
| **4** | The case: whether the signal comes from the tumour or the control, the control's share of the variance, the held-out set seed by seed | `results/figs/casestudy.svg` (`scripts/252_*`) |

Each figure has a flattened `.light.svg` and `.dark.svg`, in the colour-blind-safe
Okabe-Ito palette.

---

## 4. The benchmark result: the main general hypothesis is **rejected**

`scripts/250_ecn_benchmark.py` computes ECN for **323** public human datasets (those whose
`disease` field contains both `normal` and a disease), reading only `obs` and downloading
no expression matrix, with **zero failures**, over 965 groups. The rules were
pre-registered in `results/250_PREREGISTRATION.md` (commit 2cc0fd4).

Both implementation guards pass (no violation of ECN ∈ [1, D]; the 87 single-donor groups
have ECN exactly 1).

| Hypothesis | Prediction | Measured | Verdict |
|---|---|---|---|
| H1 median ECN/D of the control group | 0.6–0.8 | **0.764** | **Holds** |
| H2 fraction with ECN < 3 among those with D ≥ 5 | 25–50% | **0.8%** (n = 263) | **Rejected** |
| H3 fraction of control groups with ECN < 1.5 | 10–25% | **4.3%** (14/323) | **Rejected** |
| H4 Spearman(cell count, ECN) | \|r\| < 0.3 | **+0.542** (p = 4×10⁻²⁶) | **Rejected** |

**Three of four rejected, including the two that matter most.** The consequences:

- **H2 and H3 rejected** → a concentrated comparison group is not the norm in the field.
  The median control group has 19 donors, 11.54 effective, and its largest donor holds only
  15.6% of the cells.
- **H4 rejected, and it overturns a rhetorical point of mine.** I had written that "papers
  report cell counts, and a cell count says nothing about donor representativeness".
  **That is wrong**: the Spearman correlation between cell count and ECN is **+0.542** —
  large studies really do recruit more donors, so cell count is a **partially valid**
  proxy. That sentence is retracted.
- **H1 holds** but the effect is mild: a systematic loss of about 24% (0.764), real but not
  fatal.

**The minority of cases where it still holds**: 14 datasets (4.3%) have a control group
with an effective donor count below 1.5, and 7.1% below 2. That is not zero, but it is not
a problem of the field.

**Where this project sits**: ECN 1.073 and a largest-donor share of 0.965, against a
benchmark median of 11.54 and 0.156 — we are at the extreme tail.
This explains why every one of these failures happened to us: **not because they are
common, but because our comparison group happens to be the worst kind.**

## 4b. What is still missing (written as missing)

1. **Applying RD externally**: RD needs expression data, so it cannot sweep a whole archive
   from metadata the way ECN can. It has been run on one external cohort (19 samples) only.
2. ~~**The generality of the expression tilt**: not yet tested.~~ **Tested, and it holds** —
   see section 4c. This item is now the main result of the whole story line.
3. **The reproducibility of the `ContrastiveVI` finding (the second untested item)**: step
   221 shows its score correlates 0.968 with the comparison group and −0.012 with its own
   tumour term, and that it ranks `CCND1` in the bottom 50 on its own tumour term. This is a
   specific charge against a widely used tool. **It has been tested on one dataset only.**
4. **A positive demonstration**: we have **not** shown that fixing a comparison group
   changes a published conclusion.
5. **A theoretical bound for ECN**: the ECN → ρ relation is empirical, with no closed form.
   And **the largest donor's share is the better predictor** (+0.990 against ECN's −0.980),
   slightly beating the statistic I prefer; recorded as measured.

## 4c. The expression tilt: pre-registered, validated on a held-out set, and an artefact

### The first test was voided by its own guard

Step 255 tested "decile monotonicity" across 20 public datasets, and the **null guard
failed**: the random-half null also gave 12/20 with |Spearman| > 0.8 (against 13/20 for the
real contrast; medians 0.824 against 0.964).

The reason: the mean–variance relation of count data makes highly expressed genes differ
more between **any** two groups, random halves included. **Monotonicity comes from the
variance structure, not from the contrast.**
This is the second time I put a threshold on the wrong statistic (step 248 did it with
gene-wise correlation), and the root cause is the same: I picked a quantity that looks like
a description of the phenomenon without first asking what the null looks like on it.

### After the correction: put the null inside the definition of the statistic

**R = |real decile amplitude| ÷ |null decile amplitude|**, with thresholds set on the
declaration set and tested on the held-out set (`results/256_PREREGISTRATION.md`, commit
f9b0b05).

| Hypothesis | Threshold | My prediction | Held-out | Verdict |
|---|---|---|---|---|
| C0 null sanity | median amplitude ratio > 2 | — | **15.8** | Pass |
| H1 datasets with R > 5 | ≥ 12/20 | 12–16 | **17/20** | Holds (I underestimated) |
| H2 median R | > 5 | 4–10 | **17.9** | Holds (I underestimated) |
| H3 null monotonicity still has no discriminating power | median null \|r\| > 0.5 | will pass | **0.842** | Holds |

R is highest at 248.9 (periodontal disease) and lowest at 0.6 (aortic aneurysm, Crohn's
disease) → **most, but not all**.

### And it is an artefact, not biology — this step is the conclusion

Using the ratio of the two groups' **mean total expression per cell** to predict the
direction of the tilt (40 datasets):

- **The direction agrees in 37/40 (92%)**, binomial p = 1×10⁻⁵
- **Spearman between log(total expression ratio) and the direction of the tilt = +0.865**
  (p < 10⁻¹⁰)
- And the ratio only ranges over **0.786–1.384**

> A **single global scalar** predicting the difference structure of a whole genome is the
> signature of a compositional or normalisation artefact, not of gene-specific biology.

**The mechanism: retracted, and impossible on mathematical grounds** (row 92 of section 6
of `REPORT_v3.md`).
I had written that "CP10K removes a real between-group difference in total RNA, and
`log1p` makes the removal depend on expression level" — but CP10K divides every cell by
**its own** total, so a difference in raw totals **is removed exactly** and cannot be the
driver; and the quantity I actually computed is the row-sum of `X` **after CP10K + log1p**,
which is **transcriptome complexity**, not RNA content.

**The honest position today**: a **group-level scalar of this family** predicts the tilt
strongly, but **which one is not settled** — log-sum, raw total and number of genes
detected are strongly collinear (Spearman +0.886 / +0.943, n = 6) and this design cannot
separate them.
I have been wrong about the mechanism three times (depth, compositional concentration,
total RNA content), and **I am not offering a fourth account**.

**At the level of magnitude, almost no biology is needed** (step 267, held-out set of 20
datasets): a complexity curve with no biological difference at all explains **96.7%** of
the typical tilt amplitude (|median residual| 0.0015 ÷ |median observed| 0.0458), and the
residual has no systematic offset (sign test p = 0.824).
**But it does not predict dataset by dataset** (Spearman +0.474, below the 0.5 threshold),
and whether that residual is biology, noise or another technical variable is something this
design cannot separate.

### 4d. What it rewrote in practice: one claim retracted, one claim holding on the held-out set

**The retracted one**: I had written that "a z correction rewrites the marker gene list" —
Jaccard 0.034 on the declaration set, which is 97% replaced. It was retracted after testing
on **19 held-out datasets** with a **matched null control**: the null's list is rewritten to
almost the same degree (median Jaccard **0.223** against **0.176** for the real contrast;
on the declaration set it was 0.860 against 0.034).
So in the general case that number is **mostly the z statistic reshuffling noise**.
All three blind predictions were wrong (row 110 of `REPORT_v3.md`).

**The one that holds (about the "character" of the list rather than its identity)**: across
**26 public datasets never used at the dataset level** (12 of which had not even had their
disease name used), the **share of ribosomal and translation-machinery genes** in a routine
marker list can be removed by an abundance correction:

| Item | Result |
|---|---|
| Ribosome-rich subset (≥10% before correction) | **8/26** (threshold ≥8, just passes) |
| **Discrimination guard**: median uncorrected share, real against **null** | **0.210 against 0.030**, one-sided p = **0.0039** |
| Datasets below 5% after correction | **7/8 (87.5%)** |
| Median paired magnitude | **0.210 → 0.005** |

The discrimination guard asks exactly the question that killed the previous claim (is the
null just as ribosome-rich?), and the answer is **no** — so this character comes from the
real contrast, not from the statistic.
Two exceptions, recorded as measured: `blastoma` is not corrected (0.290 → 0.245), and
`colon adenocarcinoma` runs the other way (real 0.000, null **0.255**).

### What this conclusion does **not** include (which has to be written alongside it)

We have **not** shown that the conclusion of any published paper changes because of this.
Going from "the offset exists, is predictable and is an artefact" to "this particular
conclusion is wrong" is one more step, and that step needs each paper recomputed. This
project has not done it, and does not imply it while not having done it.

## 5. What would overturn this story line

- ~~The benchmark shows that ECN in public data is generally high → then this project is a
  special case and the line is downgraded to a methodological note.~~
  **This has happened** (see section 4). Median ECN 11.54; only 4.3% below 1.5.
  The claim was downgraded accordingly — **not a reinterpretation after the fact, but a
  falsification condition written in advance and then triggered.**
- RD is large on random halves too → diagnostic 2 is void. **Tested; did not happen**
  (24.5×).
- ~~The expression tilt does not exist in other datasets → step 4 applies only to this one
  contrast.~~ **Tested on 40 public datasets; did not happen** (17/20 held out, median R
  17.9).
- **What can still overturn the main result**: the identity of the scalar that predicts the
  tilt is **undetermined** (log-sum, raw total and number of genes detected are collinear;
  see 4c).
  If somebody shows that real biology lies behind it (for example that diseased cells truly
  carry more RNA per cell, or a higher complexity), then the tilt is **a real signal moved
  around by CP10K** rather than an artefact created out of nothing.
  This project **cannot tell those two apart** — both mean that per-gene differences in
  CP10K space cannot be read directly, but their scientific meaning differs.
  **This is the largest open point.**

---

## 6. Where this story line comes from, and why it is credible

It was **not** designed. It is what is left of a drug-target project after its own control
group hit it in the face over and over:
section 6 of `REPORT_v3.md` holds 251 row-by-row verdicts (51 retracted, 68 rejected,
69 traps, 50 upheld, 13 without power), and **the great majority are the author's own
hypotheses, or published conclusions, overturned by the author's own tests**.

That list is this story line's strongest endorsement and its only source:
**we are not criticising other people's control groups; we are reporting how many times our
own control group fooled us.**
