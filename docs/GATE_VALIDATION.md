> **繁體中文版：[GATE_VALIDATION.zh.md](GATE_VALIDATION.zh.md)**

# Ruler validation: the seven steps a threshold must pass before it is written into a pre-registration

Written 2026-11-30, after the same class of error had happened for the fifth time (the
project owner's instruction: "design a systematic way to stop this happening again").

## What this class of error is

They look different on the surface and are the same thing underneath:
**the quantity the instrument measures, the quantity taken as the truth, and the threshold
that was written down do not hold together.**

| Honest record | The error at the time | Which step catches it | Automatic? |
|---|---|---|---|
| 134 | 72–85% of the noise scale of `ranking_score` comes from the disorder term, not from the interface | **V6** variance source of a composite score | Yes |
| 144 | The fusion carries 71 extra residues that make no contact, so ipTM is not comparable | **V5** comparability | No (declaration) |
| 149 | ipSAE is exactly 0 for scrambled sequences and its variance is 0 too → "one null s.d." is undefined | **V2** the null is not degenerate | Yes |
| 150 | The Chai-1 null is multimodal for 10 of 11 targets, so its s.d. is not a meaningful scale | **V3** shape of the null | Yes |
| 151 | A thermodynamic relative coupling energy used to test a geometric confidence score | **V1** dimension and **V7** scale | No / yes |

## The seven steps

### V1 Dimension (written declaration; no program can catch this)
Write one sentence for the quantity the instrument **claims to measure** and one sentence
for the quantity **taken as the truth**. **If they are not the same kind of physical
quantity they cannot carry a threshold**, only a question about correlation.
> Counter-example (row 151): `iptm` measures "if a complex forms, how certain am I of this
> geometry"; Vinson's coupling energy measures a free energy. They are different, so "how
> far iptm must fall" is not a legitimate threshold.

### V2 The null is not degenerate (automatic)
Compute the s.d. of the null from **real control data**. Require `sd > 0`, and if the
measure has a quantisation step `q`, require `sd > 3 × q/√12`. If it is degenerate, use a
ruler that does not divide by the null s.d.

### V3 Shape of the null (automatic)

The statistic is **largest adjacent gap ÷ main-cluster s.d.** (the main cluster is the
larger half after the sorted sample is cut at its largest gap), and the critical value
comes from simulation for each **n** (95th percentile: about 3.2 at n = 10, 1.98 at n = 20,
1.56 at n = 40, 1.30 at n = 100). Above the critical value the null is treated as probably
multimodal: **the s.d. is not a meaningful scale**. This does not have to stop the work,
but **the direction of the bias must be written into the registration** (an inflated
denominator makes the threshold too lenient, which makes a negative conclusion stronger and
a positive one weaker).

> **Correction (2026-11-30, row 158 of the honest record)**: this step used to read
> "largest adjacent gap > **overall s.d.** counts as multimodal". That rule had two
> faults, and the second is worse than the first:
> 1. **It was not corrected for n.** In 100,000 simulations, a **unimodal normal** sample
>    satisfies it **25%** of the time at n = 20, **43%** at n = 10 and 11% at n = 100.
> 2. **Even corrected it has almost no power.** With the 95th percentile as the critical
>    value the false-positive rate falls to 4.8%, but for a true bimodal null with the two
>    clusters 6 units apart the power is only **0.2%**. The reason is that the separation
>    itself inflates the **overall s.d.**, so numerator and denominator grow together.
>
> With the main-cluster s.d. instead: false positives **5.3%**, power **84%** at a
> separation of 6 units and **100%** at 10 units.
> **The known limit of its power, stated plainly**: at a separation of 3 units and n = 20
> the power is only 3.8%, the same order as the false-positive rate. This test cannot see
> bimodality that mild, so "V3 passed" must never be read as "the null is unimodal".
> The historical conclusions were re-checked: row 134 (s.d. inflated 3.8×) and row 150
> (14.2×) are **still stopped** by the new statistic.
>
> **A second lesson**: do not force a shape verdict when n is small. `gap_crit()` returns
> **NaN for n < 6**, and then the answer to V3 is "not applicable", not "unimodal". The
> contact-probability measure in step 314 has an effective n of 4 (`contact_probs` is
> per-seed, row 157), so that step gives no shape verdict.

### V4 Reachability (automatic, but watch for circularity)
The threshold must be reached by **some known positive** in the data.
**That positive cannot be the very quantity the gate is to judge** — otherwise the result
is used to prove that the threshold is reachable, which is circular. Use an independent
known contrast, for example real sequence against scrambled sequence.

### V5 Comparability (written declaration)
Are the two constructs being compared comparable in **length, chain count and
composition**? If not, show that the measure is insensitive to that difference, or use an
invariant instead.

### V6 Variance source of a composite score (automatic)
If the measure is a sum of components, compute how much of the variance **in the null**
each component carries. A component unrelated to the hypothesis carrying more than 50%
means the score is mostly measuring something else in the control group.

### V7 Scale contrast (automatic)
Write the expected effect as a percentage of an **effect known to be detectable in the same
batch of data**. Below 10% means **the gate has no power by design**, which must be stated
in the registration, or the design must change.
> Row 151: the expected effect was **0.6%** of the known detectable effect (real against
> scrambled).

## How it is carried out

1. **When writing the registration**: add a section headed "ruler validation" and answer
   V1–V7 one by one.
2. **The automatic part**: feed real control data to `validate_gate()` in
   `scripts/306_gate_validator.py` and paste the output into the registration.
3. **Enforcement**: **C10** of `scripts/277_preflight.py` checks whether a registration
   that carries a threshold has a ruler-validation section and whether all seven steps are
   answered. Registrations that existed before 2026-11-30 are **not treated
   retrospectively** (the list is in the program so it can be audited); for a new
   registration **a missing step is a FAIL, and nothing is queued with a FAIL**.
4. **Proof that this is worth anything**: `306_gate_validator.py --selftest` runs the
   **real data** of the four historical errors above through it, and **4/4 are stopped**
   (output in `results/306_gate_validator_selftest.json`).

## What this system cannot catch (and says so)

- **V1 and V5 rest on a written declaration**: if the registration says "same kind of
  physical quantity" and it is not, the program will not know. All it guarantees is that
  **the question was asked once**.
- **V7 needs a known detectable effect.** Without such a contrast V7 cannot be evaluated,
  and that is itself a warning: **if there is not one contrast with a known answer, no
  threshold should be set.**
- It does not check whether the biology makes sense, or whether the hypothesis is worth
  testing.

## Addition (2026-11-30): when the null can only be measured by running the experiment, run the controls as a separate first stage

**The hole**: V2 (null not degenerate), V3 (shape of the null) and V4 (reachability) all
need the **actual values** of the null. If that null can only be measured by running this
very experiment, the registration can only say "checked automatically at verdict time",
and **that is no gate at all**. Step 312 was bitten by exactly this: the monomer control
`C1` was assumed to fall well below the native ternary complex, the real difference was
1.3%, so the V7 denominator degenerated to 0.0018 and the pass percentage of H1 (588%)
became a number that cannot be quoted (row 155 of the honest record).

**What to do instead**: arrange the control cells as a **separate first stage**:
1. Run only the controls first (the known positive and each null), **not the hypothesis
   cells**;
2. Run `validate_gate()` once on the real values and confirm that V2, V3, V4 and V7 hold,
   above all that the **dynamic range** (the gap between the known positive and the null)
   is wide enough to carry a threshold;
3. Write those values into the ruler-validation section of the registration, **and only
   then fix the threshold of the hypothesis**;
4. Run the hypothesis cells last.

**A habit worth keeping as well**: when the small cells of one batch are **chained into a
single scheduled job** (to hold the GPU and stop it being taken), **put the control chain
before the hypothesis chain**. Step 312 happened to be in that order, which is why the
problem surfaced before the verdict.
