> **繁體中文版：[FOR_STUDENTS.zh.md](FOR_STUDENTS.zh.md)**

# The version for a 14-year-old

What this study does, what it found, and which parts we overturned ourselves.
No biology or statistics is assumed; every new term is explained where it first appears.

The long version is `REPORT_v3.md`, and the formal five-page version is
`FINAL_REPORT.html` (English) and `FINAL_REPORT.zh.html` (Chinese).
This file only has to make things clear; every number in it agrees with those two.

---

## 1. The problem: telling "cancer" apart from "it was always like that"

**Mantle cell lymphoma** (MCL) is a cancer of the blood.
It comes from a **B cell**, the immune cell that makes antibodies.

Here is the awkward part. A B cell goes through several stages of growing up during its
life, and this cancer cell looks very much like a B cell that **has not grown up yet**.

So if you compare the cancer cell with "the average of all normal B cells", a large part of
the difference you measure is there **only because the stages are different**, not because
it is cancer.

An analogy: you want to know whether a 14-year-old is undernourished.
If you compare his height with the average of the whole school, which includes both older
and younger children, you cannot tell whether "shorter than average" means undernourished
or simply younger.
**The right thing to do is to compare him with his own year group.**

The first thing this study does is find the right year group for every single cancer cell.

---

## 2. First finding: this cancer is stuck at one stage

We used data other people had already published: a map of more than **550,000** human
tonsil cells, and cancer samples from two patients. We did no experiments ourselves;
everything was recomputed on a computer.

The result: **90.0%** of the cancer cells match the same normal stage (the
"non-class-switched memory B cell", which you can read as a B cell that has met an enemy
but has not finished refitting itself).

This matters because the original paper said these cancer cells were **not** frozen at any
particular stage. Our recomputation says the opposite.
And it is exactly because they cluster at one stage that the right year group can be found
at all — if they were spread across every stage, the rest of the analysis could not be
done.

---

## 3. Second finding: a seven-letter switch, opened many times over

Think of the DNA in a cell as an instruction book with three billion letters.
A cell does not read all of it at once; it **opens only the pages it needs**.
We can measure which pages are open — **215,204** positions in total.

After the differences caused by the stage are subtracted, what remains collects in one
place: a stretch of DNA only **seven letters** long — **TGACTCA**.

Think of it as a password. The cancer cells open **2,572** new links and close **3,845**,
and that password is unusually common among the newly opened ones.

> **The honest part**: that password is not the only thing opened more often.
> After the significant results are collapsed into 49 groups that are independent of each
> other, the TGACTCA family is **the largest group** (11 groups, 1.33× enrichment on
> average), but the two strongest groups are in fact something else (signals to do with
> defence against viruses, 1.56× and 1.52×).
> So "this table on its own proves TGACTCA" would be wrong.
> What points at it is three other pieces of evidence, each independent of the others.
> We corrected this passage ourselves on 2026-12-02 — the earlier wording was too strong.

---

## 4. Third finding: what it opens is the system that stops the cell rusting

The genes that open along with that password share one theme: **ferroptosis**.

Ferroptosis is a way for a cell to die: the fats in the cell membrane are oxidised with the
help of iron, which you can picture as **the cell rusting to death**. A cell normally makes
an antioxidant "rust-proofer" to hold this off.

The cancer cells switch on the whole production line for that rust-proofer. The clearest
case is a gene called **SLC7A11**, which brings the raw material into the cell: in the
normal cell of the same year group its expected expression is **0.001**, which is
essentially not expressed, while the cancer cell measures **0.206** — about two hundred
times more.

This is good news for treatment, because if the cancer cell needs the rust-proofer to stay
alive, switching the rust-proofer off makes it rust by itself, while normal cells have
little need for that line.

We also checked whether these changes could simply be caused by DNA mutations.
They are **not**: on the newly opened positions the mutation density is 72.1 per million
letters against a background of 65.3, which is **1.10×**, so no difference at all.
This is also good news, because a mutation cannot be undone, while which pages are open can
be changed with a drug.

---

## 5. Fourth step: find a protein to act on, and try to design a molecule

The seven-letter password cannot be a drug target itself; it is only a piece of DNA.
What can be a target is the **protein that reads it**. But there are several such proteins
and their jobs overlap, so removing one lets another take over. This is called
**redundancy**, and it makes a target hard to attack.

They do have one thing in common: to work on this password, all of them **must** pair with
a protein called **MafG**.
So MafG is the **one point where the whole set converges**.
In the language of plugs: there are several plugs, but they all have to go into the same
socket — so block the socket.

We used three public artificial-intelligence models to design a small protein 90 amino
acids long, meant to stick to the interface of MafG. The computed scores:

| What is compared | Interface confidence | Filters passed |
|---|---|---|
| Our designed molecule | **0.611** | **4 / 4** |
| MafG's real natural partner (positive control) | 0.519 | 3 / 4 |
| The same sequence, letters scrambled (negative control) | 0.003–0.020 | 0 / 4 |

**The controls are the point of this table.** Scrambling the letters of the same sequence
drops the score to near zero, which shows the score is measuring whether the shapes fit,
not handing out high marks to anything that is a protein.

> **Here is a conclusion we overturned ourselves.**
> This score was once the prettiest number in the whole report, and we once wrote it up as
> "the most promising" result.
> Then we recomputed the same thing with **another** model (AlphaFold 3) and checked
> whether the design sticks to proteins it should not: only one of six tests passed.
> In other words the second model **does not support** that conclusion, so we downgraded
> it.
> A result that only holds on a computer, and that a second program disagrees with,
> **cannot be called a success.**

---

## 6. The most unusual thing about this study: we write down our own mistakes

Section 6 of the report is a table that lists **251 tests row by row**, each with its
outcome. **51 of them are conclusions we wrote ourselves and later overturned or
corrected.**

Why put your own mistakes into the report? Because science is not about being right the
first time; it is about **being able to catch yourself being wrong**. From a report that
contains only successes you cannot tell whether everything really worked or whether the
failures were deleted.

Three concrete examples, all from the last few days:

1. **The methods section contained a sentence that was not true.** We wrote "this study did
   not use AlphaFold 3" when in fact it did. Nobody challenged that sentence; we found it
   ourselves while checking the methods section line by line.
2. **The prettiest number had already been overturned, and the five-page version did not
   follow.** That is the item in the previous section. The long version had been
   downgraded while the five-page version that outsiders read still carried the old
   wording — for a whole day.
3. **A statistically non-significant result was listed as the significant top hit.** We
   listed six "significant after correction" variants of the password; the statistic of the
   first one was 0.2795, which by the standard we ourselves used in the same paragraph does
   not qualify. The same paragraph used that standard to downgrade seven other results to
   "a trend only".
   **Relaxing your own standard for the number you like is the easiest mistake to make and
   the hardest to catch yourself.**

After these three were caught we did one thing: **we wrote the checks as programs.**
Now every number in the five-page version has to point at the file it comes from, and if a
source is later overturned and the report does not follow, **the report cannot be built**.
People forget; programs do not.

---

## 7. What cannot be claimed (this section matters as much as the rest)

- **There is no wet-lab work at all.** Every result was computed on a computer from public
  data. Nobody has tested the designed molecule in a tube.
- **Cancer samples from two patients only.** No third case exists in public data to check
  against.
- **"The computer says it sticks" is not a drug.** A real drug still has to pass toxicity,
  absorption, metabolism and clinical trials; this study has not started the first of them.
- **That the rust-proofing system is switched on is a fact, but "switching it off would
  treat the disease" is still an inference.**
- **We defended the wrong side, and did so for a long time.** While designing the molecule
  we were most afraid it would stick to six "look-alike relatives" (called AP-1). When we
  finally checked **numbers measured in a laboratory**, it turned out that our target and
  those six relatives **never bind each other at all** (not one such pair in the measured
  set). So that risk never existed.
  The cost that cannot be avoided is somewhere else: the face we have to block **carries
  several pairings at once**, so blocking it blocks all of them, and only one of them is
  the one we meant to block.
  The lesson is short: **check whether somebody has measured it before deciding which side
  to defend.**
- **This molecule is a family binder, not a binder for one protein.** The family it grips
  has three members, and nearly every cell type has them (93% of cell lines carry all
  three). So **there is no window that only tumours have**, and hitting the tumour alone
  would depend entirely on how the drug is delivered.
  In mice, removing all three causes embryonic death.

---

## 8. A small glossary

| Term | One sentence |
|---|---|
| B cell | The immune cell that makes antibodies; it goes through several stages of growing up |
| Mantle cell lymphoma (MCL) | A blood cancer that comes from a B cell and looks like a B cell that has not grown up |
| Differentiation matching | Comparing a cancer cell with a normal cell at the same stage of growth, instead of with the overall average |
| Chromatin accessibility | Which pages of the instruction book are open and can be read |
| TGACTCA | A seven-letter stretch of DNA that works like a password used over and over |
| Ferroptosis | Death by iron-catalysed oxidation, that is, the cell rusting |
| SLC7A11 | The gene that brings the raw material for the rust-proofer into the cell |
| MafG | The protein that every reader of the password must pair with, like a shared socket |
| Positive / negative control | A sample known to score high and one known to score low, used to confirm that the ruler is measuring anything at all |
| Statistical correction | When many things are tested at once, the standard is adjusted so that results produced by luck alone are not taken for discoveries |
