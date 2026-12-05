> **繁體中文版：[INVARIANTS.zh.md](INVARIANTS.zh.md)**

# Invariants of the statistical design: formal statements, proofs and counter-examples

Written 2026-12-04. It is addressed to the next person who changes one of these gates or
estimators, future me included.

**Why this file exists.** This pipeline carries a set of properties that everyone quietly
assumes to hold. Some really do hold — they can be proved, so they can be used as a design
guarantee. Others **do not hold**, and every one of those has already produced either a
wrong conclusion or a gate that could not fail.
They are written here as checkable statements, and each is tied to a property test in
`scripts/350_property_tests.py` (26 properties today, all passing).

Notation:
- A set `S` of size `m`; a weight vector `w` (in this project `m = 43`, of which 5 are −1).
- Counts `c_{g,s}` for sample `s ∈ {T, N}`; library sizes (size factors) `L_T, L_N`;
  pseudocount `κ`.
- `lfc_g = log2((c_{g,T} + κ)/(c_{g,N} + κ)) − log2(L_T/L_N)`.
- Set statistic `stat_S = (1/m) Σ_{g∈S} w_g · lfc_g`.
- Percentile: `pct(S) = 100 × #{null sets S' : stat_{S'} < stat_S} / #null sets`.

---

## The ones that hold (theorems)

### T1 Invariance to the size factors

**Statement.** Replace `(L_T, L_N)` with any other pair of positive numbers
`(L'_T, L'_N)`. If **every set has the same `w̄ = (1/m)Σ_{g∈S} w_g`**, then every set's
`stat` shifts by the same constant and **the percentile does not change**.

**Proof.** `lfc'_g = lfc_g + c` with `c = log2(L_T/L_N) − log2(L'_T/L'_N)` independent of
`g`. Hence `stat'_S = stat_S + c·w̄`. Since `c·w̄` does not depend on `S`, all statistics
shift by the same amount and the ordering is unchanged. ∎

**Corollary (the sentence this project actually uses).**
This test is immune by construction to **any depth confounder of the "one size factor per
sample" kind**, and that is provable rather than an empirical claim. It does **not** handle
differences in detection rate at fixed depth (step 242 showed that kind exists), and it
does not handle differences in cell state between the groups.

**Numerical check.** Steps 351 and 352: the percentiles from the three variants — no
library division, median-ratio, and library offset — are bit-for-bit identical
(A 0.8/0.8/0.8, B 18.7/18.7/18.7) while the raw statistics differ widely (for A, "no
library division" gives +6.3566 and "median ratio" gives −0.3976).

**A reservation about floating point.** Strictly, a floating-point sum of `stat` is not
exactly distributive, so what is guaranteed is "the ordering is unchanged unless two sets'
statistics differ by less than the floating-point error". It has not happened in practice.

**Property test.** `set_mean_percentile_is_invariant_to_size_factors`.

### T2 The leave-one-out calibration fraction is a rank identity

**Statement.** Among `n` distinct values, the `r`-th smallest sits at percentile exactly
`(r−1)/(n−1)×100` among the other `n−1`. Therefore "the fraction of LOO percentiles that
fall outside `[q, 100−q]`" **is a function of `n` and `q` alone and is completely
independent of the data distribution**.

**Proof.** The `r`-th smallest value exceeds `r−1` of the others, so its percentile is
`(r−1)/(n−1)×100`. How many `r` give a percentile below `q`, and how many above `100−q`, is
fixed by `n` and `q`. ∎
(For `n = 1000` and `q = 5`: the first 50 and the last 50, so `100/1000 = 0.1000`.)

**Consequence.** Any design that uses this quantity as a gate **cannot fail** and carries
no information about calibration whatsoever.
G2 of step 349, "calibration lands exactly on the nominal 0.1/0.1", is therefore **not
evidence** and has been retracted.
Measured: normal, exponential, bimodal, an arithmetic sequence and Cauchy, with
`n ∈ {50, 100, 200, 1000}`, all return the same value.

**Property test.** `loo_calibration_fraction_is_a_rank_identity`.

### T3 Where the pseudocount is added decides whether T1 holds

**Statement.** With `κ` added to the **counts**, T1 holds exactly. With `p` added to the
**already divided** values (`log2((c_T/L_T + p)/(c_N/L_N + p))`), T1 **fails**.

**Proof.** In the first form `lfc` can be written as a term independent of `L` minus
`log2(L_T/L_N)`; see T1. In the second, `L_T` appears inside the logarithm added to `p`, so
scaling `L_T` is no longer a shift. ∎

**A second reason, specific to this project.** The non-tumour pseudobulk of patient A has
only 102,533 counts, so one count is worth **9.75 CPM**, while the old `p = 1e-6` (on the
*fraction* scale) is one tenth of that quantum; the `lfc` of a low-expressed gene was then
decided by quantisation noise. The current value is `κ = 0.5`, added to the counts.

**Property test.** `pseudocount_on_fractions_breaks_invariance`.

### T4 For a gene that is zero in both groups, `lfc` is not a neutral value

**Statement.** When `c_{g,T} = c_{g,N} = 0`, `lfc_g = −log2(L_T/L_N)`.
That is **not** 0, and it is not a value that carries no information.

**Numbers.** A: `−log2(499.16) = −8.963`; B: `−log2(10.06) = −3.331`.
The leverage of a single member on `stat` is at most `|w_g|·|lfc_g|/m = 8.963/43 = 0.2084`
(for A).

**Why this can still be used.** Large leverage is not the same as bias: an
expression-matched null matches the degree of degeneracy as well. Measured (step 352): the
real set has 1/11/0/3 zero counts in the four groups, against a median of 1/11/1/2 for the
quintile null.
And of A's `stat = −0.5223`, **the 11 genes with a zero denominator contribute only
−0.0796; the non-zero part contributes −0.4427**.

**Lesson.** A degenerate denominator has to be **measured**, not argued about from whether
one exists.

### T5 The algebra of the false-contrast statistic

**Statement.** Let `P ⊂ T` with `|P| = k` and `|T| = n_T`, and let the false-contrast
statistic be `d^(f) = mean(T∖P) − mean(P)`. Then

```
d^(f) = n_T/(n_T − k) · (mean_T − mean_P)
d − d^(f) = (mean_P − mean_N) + k/(n_T − k) · (mean_P − mean_T)
```

**Proof.** `mean(T∖P) = (n_T·mean_T − k·mean_P)/(n_T − k)`; substituting and simplifying
gives the first line, and substituting `d = mean_T − mean_N` and expanding gives the
second. ∎

**The numbers here.** `k/(n_T − k)`: A `29/9972 = 0.0029`, B `790/9184 = 0.0860`.

**Consequence (the wording has to follow this).** `d − d^(f)` is in essence
**"depth-matched tumour cells minus the patient's own non-tumour cells"**, not "the true
effect after the depth effect is removed". It borrows the depth effect from **inside the
tumour**, and depth inside the tumour **is itself correlated with cell state**.
So the z of the double control **cannot** claim to have removed the depth confounder; step
353 adds a separate control that splits on depth **using non-tumour cells only**.

**A second consequence.** `MAD_f` is **the dispersion of the control resampling**, not a
null s.d. So the z may only be read as a **rank**, never as "so many null s.d.".

### T6 Threshold reachability, and the single probe

**Statement (reachability).** For an approximately normal null and a shift of `s` null
s.d., starting from the **median**, the percentile after implantation is about
`Φ(−s)×100`. To land at the `q`-th percentile one needs `s ≥ |z_q|`
(`q = 1 → 2.326`, `q = 5 → 1.645`). Otherwise the threshold is **unreachable** for more
than half of the probes.

**Statement (single probe).** Whether an effect is detected depends on the probe's
**starting percentile** plus the shift. So **the result of a single set is not power**;
power has to be averaged over many sets.

**The instance in this project.** G3 of step 351 used NULL0000 as its only probe, and
before implantation that set already sat at the **98.9th** percentile; a `δ = 0.7` shift is
2.1 null s.d., which from a start of +2.4 s.d. only reaches the 60.4th percentile, so the
whole step was void.
After implanting into all 1000 sets instead: detection rate at δ = 0.7 is **0.410** for A
and **0.639** for B (predicted beforehand as 0.42 / 0.67 with the arithmetic above). The
smallest δ that reaches 0.8 is 0.5 for A and 0.6 for B.

**Property tests.** `detection_threshold_must_be_reachable_from_median_start`,
`single_set_probe_cannot_measure_power`.

### T7 `shape()` is affine invariant

**Statement.** For `a > 0`, `shape(a·v + b)` gives the same verdict as `shape(v)` (the
largest gap and the main-cluster s.d. scale together, so the ratio does not change).

**Property test.** `shape_is_affine_invariant`.

---

## The ones that do not hold (counter-examples)

### F1 The precondition of T1 is not decoration

If the sets do not all share the same `w̄`, T1 fails: the shift `c·w̄` differs per set and
the ranking changes.
`invariance_precondition_is_necessary` in `scripts/350_property_tests.py` builds an actual
counter-example from random input.
**So a null set must never use a weight vector different from the real set's.**

### F2 "Implanting into one set only affects that set"

**False.** Null sets share genes: on average **150.6 sets** (out of 999) share at least one
gene with any given set. So pushing the genes of one set up or down **also changes the
statistic** of every other set that contains the same gene.
The shortcut of "change this one set plus a global constant" is mathematically wrong, and
in practice it differs from brute force by **0.60 percentile points**. Power is always
computed by brute force.

**The converse is false too.** Sharing a gene **does not guarantee the percentile moves**:
a percentile is a comparison of ranks, and a small perturbation may flip none of them. So
the assertion has to be made at the level of the **statistic**, not the percentile.
(I wrote this property wrongly in my own first version, asserting it on percentiles, and a
counter-example overturned it.)

### F3 "A calibration gate will notice when it is broken"

**False**; see T2. **The rule**: before any gate is put into the pipeline, feed it (i) a
synthetic input that is deliberately miscalibrated and (ii) a synthetic input that is
deliberately void, and confirm that it really rejects each.
`scripts/352_gate_selftest.py` implements this rule (8 items, all passing).

### F4 "The same contrast on another scale should give about the same answer"

**False.** Same data, same 43-gene set:
the ULM residual scale in step 349 gives percentile 0.0 for both patients, while an
equal-weight log ratio at the count level gives A 0.8/0.0 and B **18.7/6.2**.
The bridging arm of step 352 shows that **matching resolution is not the cause** (ULM still
gives 0.0/0.0 under fine matching) and that **atlas subtraction is not the cause either**
(observed only still gives 0.0 / 0.2–0.3).
So the difference comes from the scale itself, plus a failure of depth calibration at the
count level.

**Lesson (this one is methodological, not mathematical).** Change one thing at a time.
Step 351 changed three at once (atlas subtraction, scale, matching resolution), so
"B collapses" **could not be attributed**, and a separate step had to be opened to pull the
three apart before it could be rescued.

### F5 "An expression-matched null means the calibration is right"

**False.** The false-contrast calibration of step 352 (which has no true effect) shows that
the **median** percentile of the real set is not 50, and that the direction of the offset
**follows the sign of the per-cell depth difference**:

| Patient | Tumour/non-tumour depth per cell | Quintile arm | Nearest-50 arm |
|---|---|---|---|
| A | 1.322 (tumour deeper) | 17.3 | **2.15** |
| B | 0.832 (tumour shallower) | 86.2 | **69.4** |

This is a **shift in location**, not a heavy tail (A has `frac_gt_95 = 0`).
So at the count level A's "percentile 0.0" is roughly what depth alone gives, and B's
"18.7" is in fact **far below its own no-effect centre**.
**Neither may be interpreted before depth is corrected for.**

**The direction of the bias cannot be generalised to "it follows the depth difference".**
Step 353 put the same gate on the ULM scale, and the no-effect medians of the four arms are
A nearest **14.8**, A quintile **33.2**, B nearest **91.1**, B quintile **20.75**.
**B's quintile arm (20.75) runs against the sign of the depth difference**, while the same
arm at the count level is 86.2.
So the bias depends on **the matching method and the scale together**, not on the depth
difference alone.
The correct statement is: **every arm has to have its own calibration measured; it cannot
be inferred from another arm.**

### F6 "A binomial interval can be applied directly to resampled false contrasts"

**False.** False contrasts are not independent trials: step 352 built its pool by taking
the nearest 20 tumour cells for each non-tumour cell, and A's pool contains at most **580**
distinct tumour cells, yet `[0.0123, 0.0877]` was applied as if there were 300 independent
trials. So step 352's "B nearest arm passes (0.0167)" and "B quintile arm fails (0.0033)"
**cannot actually be separated**; the only thing that stands is A's nearest arm at
**0.70**.
Step 353 switched to depth-density weighting (the pool being all tumour cells) and takes
**the wider of a block interval and a bootstrap interval**.

---

## How to use this file

1. Before changing any gate or estimator, check whether there is an entry here about it.
2. When adding a gate, run the synthetic-input test of F3 first.
3. A newly found invariant: write it here, and tie a property to it in
   `scripts/350_property_tests.py`.
4. `env/tonsilmcl/bin/python -I scripts/350_property_tests.py` must pass completely.
