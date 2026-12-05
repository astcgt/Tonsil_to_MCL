> **繁體中文版：[CONCLUSION_AUDIT.zh.md](CONCLUSION_AUDIT.zh.md)**

# The conclusion audit: the compulsory check between a finished run and a stated result

> Written 2026-11-30, on the project owner's instruction:
> "check before every run, check after every analysis, and check that every conclusion
> agrees with the method, the background and the logic."
> The checker is `scripts/313_conclusion_audit.py`.

---

## 1. Why this layer is necessary

Every gate the project had **sat before the run**:

| When | The gate that existed |
|---|---|
| After a script is written, before it is queued | `scripts/277_preflight.py` (C1–C12) |
| Before a threshold is written | The seven-step ruler validation V1–V7 (`docs/GATE_VALIDATION.md`, `scripts/306_gate_validator.py`) |
| When the submitted report is built | `scripts/112_build_report.py` (verdict counts, page count, no AI traces) |

**Between the end of a run and the sentence that goes into the report there was no gate at
all.** Almost every mistake this project has actually made falls in that gap:

- **Row 151** of the honest record: a thermodynamic relative coupling energy was tested
  against a geometric confidence score (`iptm` measures how certain the geometry is *if* a
  complex forms; it is not a free energy). The same row also treated a single-sample s.d.
  as the standard error of a mean, and so reported that the effect was smaller than the
  noise and that no amount of extra sampling could rescue it. The project owner broke it
  with one sentence: "that is not logical, is it."
- **Row 149**: ipSAE is exactly 0 for scrambled sequences, and its variance is 0 too, so
  the denominator of "how many scrambled s.d. it falls by" was zero.
- **Row 155**: `max(A3, C1)` picked a failed monomer control whose known gap was only
  0.0018, so the output read "588% of the known gap".

What these three share: **the code was not wrong and the run finished. The error is in the
step from a number to a sentence.**

---

## 2. What an audit record has to answer

Every step that produces a new conclusion gets a `results/NNN_CONCLUSION_AUDIT.md` once it
has run. Generate the template with
`python3 -I scripts/313_conclusion_audit.py --template NNN`.

| Section | What it must answer | Automatic check |
|---|---|---|
| **Conclusion sentence** | The exact sentences that will go into the report | A10: every number in the sentence must be findable in the cited file |
| **1. Method** | Which physical quantity the instrument measures, which physical quantity the truth is, and **whether they are the same kind**; if not, which statistic is legitimate | A4: a dimension mismatch together with a claim that the threshold applies → rejected outright |
| **2. Data** | *n*, coverage, the shape of the denominator and of the null, the degeneracy checks (s.d., largest adjacent gap, main-cluster s.d.), and **the multimodality line** | A5: `sd = 0` is rejected; a missing "multimodal: yes / no / not applicable" is rejected; a multimodal verdict without saying how the scale was handled is rejected. **The shape verdict itself is computed by `shape()` in `scripts/306_gate_validator.py`** (largest gap ÷ main-cluster s.d., critical value simulated per *n*); this section only requires that the result be written down |
| **3. Background** | Which existing results and which literature the conclusion has to be compatible with, each marked "compatible / contradictory" | A6: no comparison entries at all → rejected; a "contradictory" entry with no statement of how it was handled → rejected |
| **4. Logic** | The inference written out step by step, every step pointing at an evidence file | A7: fewer than two steps is rejected; a cited evidence file that does not exist is rejected |
| **5. Scale** | This effect ÷ an effect known to be detectable in the same batch of data | A8: a ratio **< 0.10** is rejected (V7: no power by construction); a ratio **> 5** is rejected as well — an effect several times larger than the largest gap known to be visible usually means **the reference has degenerated** (row 155 was exactly that), and it passes only with an explicit "**reference verified**: …"; if no comparable effect truly exists, write `**scale exception**` and say why |
| **6. What cannot be claimed** | The boundary of this conclusion | A9: empty is rejected |

There are three more: A1 (all seven sections present), A2 (no placeholders such as
"(to fill in)"), and A3 (the verdict must be one of the five classes used in section 6 of
the report).

---

## 3. How it is enforced

Three places bite on each other, and **any one of them is enough to stop the work**:

1. **Before the run**: **C12** of `277_preflight.py` requires a "background consistency"
   section in the pre-registration, with one line per source reading
   "⟨source⟩: compatible / contradictory / undecided". Registrations committed before this
   rule went live only get a WARN (rewriting a committed registration afterwards would
   destroy the very thing it is for, which is that the rule was fixed first). That list is
   hard-coded in `PREREG_BEFORE_C12` so it can be audited.
2. **After the run**: `313_conclusion_audit.py --check results/NNN_CONCLUSION_AUDIT.md`
   must pass completely. This is also item 6 of the manual checklist in 277.
3. **When the report is built**: `112_build_report.py` calls `313 --pairing`. Every
   pre-registration added after 2026-11-30 15:00 must have a **passing** audit, or
   **the submitted report cannot be built**. A promise kept by a person is forgotten, so it
   is tied to the build instead.

---

## 4. Self-test: does the system itself work

`python3 -I scripts/313_conclusion_audit.py --selftest` rebuilds **four real errors** from
the honest record as audit records, feeds them in, and adds one clean control:

| Case | Source | Expected to be stopped by | Result |
|---|---|---|---|
| T1 A thermodynamic coupling energy used as the threshold for a geometric score | Row 151 | A4 | Stopped |
| T2 The null has s.d. = 0 | Row 149 | A5 | Stopped |
| T3 The known detectable effect comes from a failed control (ratio 7.5×) | Row 155 | A8 | Stopped |
| T3b A multimodal verdict with no statement of how the scale was handled | Row 155 | A5 | Stopped |
| T4 The effect is below one tenth of the known detectable effect | Row 151 | A8 | Stopped |
| T5 Clean control | — | Should pass everything | Passed |

**Four historical errors and one gap in the system were all stopped (5/5), and the control
was not killed by mistake (6/6 in total).**

The pairing gate was also tested for its ability to fail: moving the cut-off date back to
11-20 for a moment rejected 39 items at once (`results/297`–`312` all lack an audit). This
is one of the project's hard rules — **a gate that cannot fail is worse than no gate**.

---

## 5. What this system cannot guarantee

- **The content of A4 and A6 is written by a person.** The program can only confirm that
  the question was asked once. It cannot confirm that the answer is right. Writing "same
  kind of physical quantity: yes" when it is not will not be caught.
- **The degeneracy numbers are filled in by a person too.** A wrong number, or the s.d. of
  a different column, will not be caught; this is why A5 asks for the s.d. *and* the
  largest adjacent gap, because two numbers that contradict each other are easier to spot.
- **The hole that row 155 exposed is still open**: when the null can only be measured by
  running the experiment, there is nothing to check beforehand. The answer is in
  `docs/GATE_VALIDATION.md`: **run the control cells as a separate first stage, measure the
  dynamic range, and only then fix the threshold of the hypothesis.**
- It is **not a substitute** for the project owner's scepticism. Two of the three errors
  above were found by a question from the owner.
