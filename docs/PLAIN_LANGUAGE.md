> **繁體中文版：[PLAIN_LANGUAGE.zh.md](PLAIN_LANGUAGE.zh.md)**

# In plain language: twenty-four stories

> **This document is written for a reader with no background in biology or statistics
> (about the level of a 14-year-old).**
>
> It consists of **twenty-four independent stories**. Each can be read on its own; none
> requires the ones before it.
>
> - **Part one (stories 1–4)** is the four research lines, each with its own beginning,
>   difficulty, method, result and ending.
> - **Part two (stories 5–23)** is the story of hitting walls and making mistakes. Those
>   stories are this project's real main output.
>
> Every number comes from the row-by-row record in section 6 of `REPORT_v3.md`; not one is
> an estimate.
> The technical detail is in `REPORT_v3.md`, and the full methodological argument is in
> `docs/CONTROL_IS_THE_EXPERIMENT.md`.

---

## The common starting point (one page, useful for any of the stories)

This project studies **mantle cell lymphoma (MCL)**, a cancer of the blood.

Cancer research has a familiar problem: compare tumour cells with normal cells and you find
**thousands** of genes that differ. But most of those differences are not caused by the
cancer; they are there because **the two sides were at different stages of growth to begin
with**.

It is like comparing a teenager with a baby. You will find thousands of differences, and
most of them are age, not disease.

So this project starts from a different place:
**do not compare against "normal cells", compare against normal cells at the same stage of
growth.** Subtract the part that development explains, and what remains is what the cancer
actually changed.

The idea is not wrong. **The problem is in the act of subtracting, and in the control group
being subtracted.**

Most of the stories that follow grew out of that one point.

---

# Part one: the four research lines

## Story 1: the normalisation step manufactures differences that are not there

> **In one sentence**: a normalisation step that almost every single-cell paper performs
> manufactures differences — and what it manufactures happens to look exactly like
> "the tumour is making more protein".

### How this line started

This line was not planned.

We only wanted to confirm something small: after tumour and normal cells had been compared,
had the **housekeeping genes** — the basic parts of a cell, which should show no systematic
difference between the two groups — stayed put?

All ten were shifted upwards, **every one in the same direction**.

Chasing that offset consumed most of the second half of this project and grew into the
longest of the four lines.

#### Background

**First, what this field does.**

A dozen years ago, studying gene activity in a piece of tissue meant grinding the whole
piece up and measuring one average. That is like wanting to know everybody's height in a
classroom and only being able to measure the class average — you can never see that the
class contains two groups.

Today's technique is **single-cell sequencing**. Roughly:

1. break the tissue into individual cells
2. let each cell fall into its own droplet of water in oil, each droplet carrying its own
   **barcode**
3. pull the RNA out of that cell, attach the barcode, and sequence everything together
4. use the barcodes to sort the data back into individual cells

The result is a **very large table**: one row per cell, one column per gene, and the number
in a cell of the table is how many RNA molecules of that gene were caught in that cell. One
experiment can hold tens of thousands of cells and twenty thousand genes.

**And here is the key problem**: the total caught per cell varies enormously. Some cells
yield more than ten thousand molecules, others only two thousand. The reasons are physical —
droplet capture efficiency fluctuates, cells differ in size, sequencing depth is spread
unevenly.

So you **cannot compare directly**. If cell A yields 10,000 molecules of which 50 are some
gene, and cell B yields 2,000 of which 10 are the same gene, A looks higher — but **the
proportions are identical** (0.5%).

So almost everybody does the same thing, called **normalisation**:

- first scale every cell to the same total (usually ten thousand)
- then take the logarithm (gene activity can differ by thousands of times, and only after a
  log can the changes in between be seen)

Both steps are in the textbooks, and in the default pipeline of the two most-used analysis
packages. Every later analysis is built on that normalised table.

**What everybody does after normalising**: subtract the mean of one group of cells from
another (tumour against normal, say), take the 200 genes that differ most as a **marker gene
list**, and tell a story from that list — "this group of cells is doing more of X". That
list is **the most quoted output in the field**.

#### The difficulty

**The core of the difficulty is that normalisation does not clean the problem up, and the
residue it leaves looks like biology.**

Dividing each cell by its own total really does flatten out "how many molecules were
caught". But it does **not** flatten another thing: **how many *different* genes were
detected in that cell**.

Those are not the same. Picture two shopping bags that both weigh exactly one kilogram: one
holds 20 kinds of thing, the other holds 60. The weight is the same; how far the contents
are spread out is not.

And the two groups of cells being compared usually differ in exactly that. In our data the
tumour cells yield **1.456×** as many molecules as the normal cells (all 19 samples in the
same direction, ranging from 1.09 to 2.56×).

**At what level does that difference sit? Not the machine, not the batch, not the tissue —
the cell itself.**

This matters, so it needs saying plainly: the two groups of cells we compare come from **the
same patient, the same experiment, the same tube of reagent, the same sequencing run**. They
differ only in whether the cell is tumour or normal.

So the difference **cannot be explained as a batch effect** — there are no different
batches.

**And the most intuitive explanation has already been ruled out**: if the problem were only
"tumour cells are read more deeply", then **downsampling every cell to exactly the same
read count** should fix it. We did that, and **the offset barely moved** (86%–111% of it
remained).

So what really causes the offset is **the thing that still differs when the read count is
equal** — that is, how many *different* genes are detected in the cell.
(Whether that quantity is biology or technology, see story 10 — I guessed wrong three times,
and the honest position now is that I do not know.)

**The 40 public datasets sit at a different level and have to be described separately**:
there "disease against normal" usually comes from **different people**, so donor and batch
differences can mix in. But they are still inside **one study with one pipeline** — not a
comparison across laboratories or platforms.

**So after normalisation the residual offset varies with how active the gene itself is.**
We split 10,466 genes into ten groups by activity:

| Gene activity group | Offset |
|---|---|
| Lowest group | +0.0058 |
| ↓ (rising through all ten groups, no exception) | ↓ |
| Highest group | **+0.0851** |

A **14.7× gradient** from end to end. And the control of "split the same group of cells in
half at random" is **flat** on the same table (+0.0002 to +0.0015).

**Why this difficulty is particularly hard**, for three reasons:

1. **It cannot be patched out.** The usual repairs multiply by a number or subtract a
   number. But this offset is not a fixed multiple; it is a **gradient**. Multiplying by a
   number only shifts the whole sloped line up or down; the slope stays.
2. **Its direction agrees with plausible biology.** Tumour cells really are more active and
   really are making protein hard. So when you see "more of the machinery that makes
   protein", **it sounds like the answer**.
3. **The offset per gene is tiny** (0.01 to 0.5 log units), so no single gene looks odd. To
   see it you have to look at the **pattern** across ten thousand genes at once.

I tried three repairs myself, and **all three failed**:

| Repair | The idea | Result |
|---|---|---|
| Downsample every cell to **exactly the same** read count | If depth causes it, make the depth equal | The offset barely moved (86%–111% remained) |
| "Tumour activity is concentrated in fewer genes" | Explain it compositionally | **The direction is opposite**; only 4 of 19 samples fit |
| Calibrate against highly active genes | Use a set of genes as a ruler and correct the rest against it | On held-out validation data **the sign splits**, half positive and half negative |

#### Method

**The point is not to compute something more complicated; it is to design the controls.**
This line used four things:

**(1) Write the rules down before looking at the numbers.**
Every step begins with a document that states what is to be tested, what the threshold is,
and what I **predict** the result will be, and that document goes into version control
(a commit) where it cannot be changed. Once the numbers arrive, the verdict can only follow
that document. This project accumulated more than a dozen of them.

This is not a formality. It turns "I thought so all along" into **a prediction that can be
scored**, and my score is bad — which is what part three of this document is about.

**(2) Build a control that has no difference in it by construction.**
Split one group of cells in half at random and run exactly the same pipeline. The two halves
have no real difference between them, so **any signal that appears there was made by the
pipeline**.

That control saved this line several times, and voided several analyses.

**(3) Separate a declaration set from a held-out set.**
Set thresholds on 20 public datasets, then test on **another 20** with no overlapping
disease. The final question ("does this change an output people actually use") moved to
**another 26**, 12 of which had not even had their disease name used before.

Datasets were downloaded one at a time and deleted after use (22 GB in total on the last
round), so the disk never filled up.

**(4) The statistic itself had to be changed once.**
The first measure I used was "does that trend line rise all the way". In real data 13 of 20
rose, which looks strong. **But in the control, 12 of 20 rose too.** The measure has almost
no discriminating power.

The repair was **to put the control inside the definition of the statistic**: use "the real
offset amplitude ÷ the control's offset amplitude". Then, if the offset is made by the
pipeline, numerator and denominator grow together and the ratio sits near 1.

#### Results

**(1) The offset is general.**
On 20 datasets never seen before, **17** have a ratio above 5, with a median of **17.9×**.
The highest is periodontal disease at 248.9×; the lowest, aortic aneurysm and Crohn's
disease, are 0.6× — **most, but not all.**

**(2) Its typical size needs almost no biology to explain.**
A curve with **no biological difference in it at all** (built only from the purely technical
quantity "how many kinds of gene were detected per cell") predicts **96.7%** of the typical
amplitude, and the residual has no systematic direction (half positive, half negative; sign
test p = 0.824).

**But that curve cannot predict how large the offset is in any particular dataset**
(the across-dataset correlation is only 0.474, below the 0.5 I set in advance).
So the conclusion has two layers: **the typical size is set by technology, and the size in a
particular dataset has something else in it** — and whether that something is biology, noise
or another technical variable, this design cannot say.

**(3) The most important one: it changes that most-quoted list.**

Among 26 brand-new datasets, 8 have a list that is rich in ribosomal genes (above 10%).
Ribosomes are the cell's protein-making machinery — something every cell is busy with, not a
difference between two groups.

| | Share of ribosomal genes in the top 200 |
|---|---|
| Uncorrected (the list people see today) | **median 21%** |
| After the correct adjustment | **0.5%** |
| The "no difference by construction" control list | **3%** |

The last row is the key one: the control list is only 3%, so this phenomenon **comes from
the real comparison, not from the statistical method itself**.

A few of the cleanest examples: chronic obstructive pulmonary disease **35% → 1%**, type 1
diabetes **22% → 0%**, colorectal cancer **22% → 0%**, acute graft-versus-host disease
**20% → 0.5%**.

**(4) Two exceptions, recorded as measured.**
`blastoma`, an embryonal tumour, is the only one where the correction fails: 29% → 24.5%,
barely moved.
`colon adenocarcinoma` runs the opposite way: the real list is **0%** while its **control**
list is **25.5%**. We have no explanation for either.

**(5) A conclusion I published and then retracted.**
I once claimed that correcting properly **replaces 97%** of the genes in the list.
Tested on data I had not seen — **the control list is replaced to about the same degree**
(0.223 against 0.176).
So most of that number is the statistical method reshuffling noise, not a correction fixing
an offset. Retracted.

#### What this might mean for the future

**For somebody running this kind of analysis**:

- After the comparison, **run "split the same cells in half at random" as well**. It is
  cheap (the same pipeline, once more), and it tells you how much of your list the pipeline
  made.
- If ribosomal and translation genes make up ten or twenty percent of your list, **suspect
  the normalisation before you suspect the biology**.

**For somebody reading papers**:

A marker list dominated by protein-making machinery is not evidence that this group of cells
is making more protein; it is **a warning sign**.

**For somebody developing methods**:

No correction of the form "multiply by a coefficient" removes a gradient.
What works is comparing **within a band of equal activity** against the genes in the same
band (a standardised residual), and that approach has to be validated against a control
before it counts — my first version was not, and my own control knocked it down.

#### Something that has to be said first: we did not discover this phenomenon

**(Added 2026-11-29, after the owner told me to check the literature.)**

That normalisation creates **an expression-dependent bias** is **already in the
literature**:

- One study used **ERCC spike-ins** (control RNA added at a known concentration) to show
  that the discrepancy in fold change **comes entirely from the log step**
- The same study reports that CP10K, the default in Seurat and Scanpy, produces about
  **7× more** false positives than an alternative
- **And the key sentence**: that study writes that the principal-component loadings of
  log1p(CP10K) are **dominated by highly expressed immune genes** rather than by the
  biological programme of interest — **the same observation as our "the list is dominated by
  high-abundance and ribosomal genes"**
- **Removing ribosomal genes from a marker list is already routine practice**

**And the literature's remedy differs from ours, and we have never compared them.**
The literature proposes **a different normalisation** (log1pPF, Pearson residuals,
sctransform and so on); we propose **correcting the list afterwards**.
**We have never put the two side by side**, so we cannot say ours is better, and cannot even
rule out that it is redundant.

**So what is left of this section?** Two things:
(1) the **matched null control** (0.210 real against 0.030 null) attributes the phenomenon to
the real comparison rather than to the statistical method; and
(2) after correction the disease's defining gene still ranks first — the check that the
correction does not wash the real signal away with the rest.

Both are methodological details, not discoveries.

**What this line still lacks (and the only direction in which it can be upgraded)**:

We have **not** shown that the conclusion of any published paper changes because of this.
To do that one needs a paper's **raw data matrix** and **the gene list it reports**, and has
to recompute with the correct adjustment and see whether the conclusion survives.

Both of those are usually public. So **the difficulty is the workload, not the data** — and
that is the single step between "a methodological result" and "a direct correction to the
literature".

### How this line ends

This line ran four rounds (20 declaration datasets → 20 held out → another 26), produced a
positive result that passed every gate, and **retracted a conclusion I had already
published**.

It is the only one of the four lines that **can still be upgraded** — and the step to take
(recomputing the conclusion of a published paper) is hard in **workload**, not in data.

---

## Story 2: "the cancer cell's identity narrows" may be the computer getting it wrong

> **In one sentence**: we saw the tumour's cell identity as 2.16× narrower than normal and
> thought we had caught a general property of cancer. What we had caught was a bad habit of
> a computer model when it is uncertain — and the test we used to overturn it does not
> quite measure the same thing either.

### How this line started

It started from a number that looked beautiful: **2.16×**.

And it agrees **perfectly** with the literature on cancer "dedifferentiation" and "lineage
plasticity".

**Precisely because it agreed so well**, we decided to confirm it on 16 other cancer types
before writing it up. That decision saved us.

#### Background

**First, how a B cell grows up.**

A B cell is the immune cell that makes antibodies. It cannot do its job from birth; it has
to walk a **maturation route**:

1. it is made in the bone marrow as a "naive B cell", having met no pathogen
2. after meeting one it enters a structure called the **germinal centre** in a lymph node
   or a tonsil
3. inside the germinal centre it **deliberately mutates its own antibody genes** and is
   then selected — the ones that make a better antibody survive, the rest are discarded.
   This is how the immune system learns
4. finally it becomes a **memory B cell** (faster next time) or a **plasma cell** (a
   dedicated antibody factory)

So a B cell has a clear **developmental trajectory**, and every stage has recognisable
features.

**What this has to do with cancer**: a lymphoma is thought to arise from a cell at one
particular stage of that route. The question is called the **cell of origin**, and it is
not an academic game — in some lymphomas the stage of origin is related to prognosis and to
which treatment to use.

**The claim we set out to test**: cancer cells are often described as "stuck at a stage",
"narrowed in identity", "dedifferentiated", "lineage-plastic". Such words are common in the
literature.

In our own patient data we saw that the range of identities the tumour cells occupy is
**2.16× narrower** than for normal cells. That appears to support the claim exactly. So we
asked: **is this a general property of cancer?**

#### The difficulty

**The core of the difficulty is that "which stage is this cell at" is not something the
cell says; it is something the computer guesses.**

The method is called **projection**: prepare a map of normal cells whose stages are already
annotated (a reference atlas), drop the cells to be judged onto that map, and see which
region they land in and which stages their neighbours belong to.

That is **a model with error**, and its error has a particular shape:

> **When the model is uncertain, it pushes cells onto the few most central, most common
> stages.**

And doing that **lowers the diversity of identities** — which looks exactly like
"narrowing".

**The second difficulty is comparing across datasets.** To ask whether this is general to
cancer you have to compare cancer types, which means comparing different laboratories,
different protocols, and **different granularity of annotation**.

Across the 16 datasets we used, the normal cells carry between **3 and 44** annotated
types. The finer the annotation, the easier it is for the model to guess wrong — a
mechanical fact, nothing to do with biology.

**The third difficulty is that our own measure has a ceiling.**
If a dataset's normal cells are already very diverse, the tumour has room to be "less";
if they are not diverse to begin with, there is no room to fall.

#### A limit that has to be stated first: these 16 cancers do not measure a differentiation path

**A B cell has a clear maturation route, and we have a continuous "developmental time"
coordinate for it.** The 2.16× in MCL was measured on that axis — 48 annotated B-cell
states, with the soundness of the projection validated (inferred developmental time
correlates 0.921 with the truth).

**But most cancer datasets have no such coordinate.** Lung, colon and kidney have many
types of normal cell and no agreed developmental time axis on which to line them up.

So the test across those 16 cancers **changed the statistic**: it measures **how many
different normal cell types** the cells are assigned to.

That is **a reasonable general proxy, but it is not the same measurement.**

| | The original MCL observation | The test across 16 cancers |
|---|---|---|
| What is measured | The range of positions on a **continuous differentiation axis** | **How many cell types** the cells are assigned to |
| What the reference is | Normal tonsil B cells (48 states) | The normal cells of **each own tissue** |

**The honest consequence**: strictly, the **original form** of "narrowing along a
differentiation axis" **was never directly tested** in the 15 cancers other than MCL; what
was tested is its proxy.

(This limit was missing at first and was added after the owner read the section and asked
"are these matched back to their own normal differentiation path? Surely you are not using
the B-cell path for all of them?" It is recorded in row 121 of section 6 of
`REPORT_v3.md`.)

#### Method

**(1) Require the tumour and the normal cells to come from the same dataset.**
The same laboratory, the same batch of experiments, the same pipeline. Then at least
"tumour against normal" does not get mixed with "laboratory A against laboratory B".

**So every cancer type is matched back to the normal cells of its own tissue** — lung
cancer to the normal cells in that lung dataset, colon cancer to colon.
**The B-cell path is not applied to every cancer** (that would be meaningless).

In practice: every dataset uses **its own** cell-type annotation, genes are selected
**looking only at the normal cells** (so that tumour information is not used in the
selection), the dimensionality reduction is fitted **on that dataset's normal cells only**,
and only then are the tumour cells projected on.

**(2) The most important control: hold out some of the "normal" cells and let them examine
themselves.**

Take **a small fraction** of the normal cells, pretend their annotation is unknown, send
them through exactly the same projection, and see **what fraction is put back at the stage
it came from**.

We call that fraction the **recovery rate**, and it measures how accurate the model is on
that particular dataset.

> Why this matters: if the model cannot even put **normal** cells back, its judgement about
> tumour cells cannot be trusted either — and the way it fails is precisely the way that
> manufactures "narrowing".

**(3) Use the effective number of stages, not the number of stages.**
If a group of cells carries 10 identities but one of them holds 90%, there is effectively
close to one. The effective number accounts for that and is not fooled by a few dominant
identities.

**(4) When looking for the cause, the rules were fixed in advance.**
Having seen the result, I wanted to ask where the large difference between cancer types
comes from. But that hypothesis **arose after seeing the data** (I noticed on the table that
the lowest recovery rate and the largest "narrowing" sat together), so I did three things to
shrink the space for selecting after the fact:

- **the complete list and order of candidate variables was fixed first** (four of them),
  with no fifth allowed later
- Bonferroni correction was applied (four candidates, so the threshold tightens from 0.05
  to 0.0125)
- **what to write on a rejection was stated in advance**: if none of the four is
  significant, write "these four technical quantities do not explain it" and do not go
  looking for other variables

#### Results

**(1) The original claim is rejected.**

Of the 13 usable cancer types only **6** narrow, with a median of **0.92×**, which is
nothing. And MCL's closest relative, B-cell non-Hodgkin lymphoma, is only **1.08×**.

Our own 2.16× is **retracted**.

**(2) The variation between cancer types is very large, from 0.50 to 2.57×.** That is the
thing that actually needs explaining.

**(3) Of the four candidates only one passes, and its direction is too clean to ignore.**

| Candidate (order fixed in advance) | Correlation | p | Outcome |
|---|---|---|---|
| **The control's own recovery rate** | **−0.696** | **0.0039** | **Significant** |
| Annotation granularity | +0.475 | 0.073 | Not significant |
| Imbalance in the two cell counts | −0.344 | 0.209 | Not significant |
| The ceiling effect (**the one I predicted**) | +0.229 | 0.413 | Not significant |

Lay the datasets out by recovery rate and the pattern is visible at a glance.

**First, what "widening" means.** The measure is a ratio:

> narrowing ratio = effective number of types for the held-out normal cells **÷** effective
> number for the tumour

- ratio **> 1** → the tumour is assigned to **fewer** normal types → "narrowing"
- ratio **< 1** → the tumour is assigned to **more** normal types → "**widening**"

Take `blastoma`: the held-out normal cells are assigned to about **1.9** types and the
tumour cells to about **3.9** → a ratio of 0.50. That is, **the tumour cells resemble
several different normal cells at once**.

**"Widening" has two readings and both are plausible**:

1. **Biological**: the tumour is heterogeneous and plastic, so it resembles several normal
   cells at once. This is the field's **mainstream view** (intratumour heterogeneity), and
   the two that widen most, `blastoma` and small-cell lung cancer, are both known for
   dedifferentiation.
2. **Technical**: the tumour resembles **no** normal cell, so nearest-neighbour voting is
   close to guessing and the result scatters across many types.

**The key point is that "narrowing" has a technical explanation too** (an uncertain model
pushes cells onto a few types). So either direction could be an artefact — which is exactly
why its relation to the recovery rate had to be checked.

**And what came out points at an uncomfortable conclusion**:
when the model is accurate we see widening (in line with the mainstream view), and only when
the model is inaccurate do we see narrowing (our original finding).

- **Every dataset with a recovery rate of 97–99% shows widening**: `blastoma` 0.50×,
  small-cell lung cancer 0.81, colorectal cancer 0.87, oropharyngeal squamous cell
  carcinoma 0.89, metastatic colorectal cancer 0.92
- **The three largest narrowings all sit in the low-to-middle band of recovery**: uveal
  melanoma (recovery 0.760) → **2.57×**, renal cell carcinoma (0.831) → 1.95×, follicular
  lymphoma (0.897) → 1.85×

> **When the model is accurate we see widening; only when it is inaccurate do we see
> narrowing. So narrowing is a product of model failure, not of becoming cancer.**

**(4) There is residual structure after the recovery rate is removed, and it also leans
technical**: annotation granularity correlates +0.617 with the residual (it does not pass
the Bonferroni correction, so it is not claimed).

**(5) About our own 2.16× — it can only be written as an inference, not as a
measurement.**

This project's own control accuracy is **0.755** (computed over 48 stages), which falls in
the lowest band, the same band as the datasets that show large narrowing. That **agrees
with the artefact reading**.

But the recovery rate of step 266 is computed over 3 to 44 cell types, and **the annotation
granularity differs, so the two numbers cannot be compared directly** — so this is only
"consistent with", not "already located on that regression line".

#### What this might mean for the future

**One very concrete recommendation**:

> Any study that uses a projection method to claim "the tumour's cell identity has
> narrowed" should also report **the recovery rate of its own projection on held-out normal
> cells**. Without that number a reader cannot tell biology from a model getting it wrong.

It is cheap — hold out a tenth of the normal cells and run the same pipeline once.

**About this field's vocabulary**:
"dedifferentiation", "lineage plasticity", "narrowed identity" — any of these built on a
projection method inherits this problem. Not that all such claims are wrong, but **the way
they are currently reported cannot tell right from wrong**.

**Why this line cannot go deeper (stated plainly)**:

- the diagnosis **came after seeing the data**; it was not predicted in advance
- and the public data that qualifies (tumour and normal in the same dataset) **is used up**
- so there is no unseen data left to confirm it with

Going further needs **a different instrument**: data with one pipeline, one level of
annotation granularity, and tumour paired with normal. It does not exist in public data.

### How this line ends

The original claim is rejected and our own 2.16× is **retracted**.

**But the basis for the downgrade has to be stated precisely** (see the limit above):
(1) it is not general at the level of **the proxy** (6/13, median 0.92×);
(2) **the closest relative** is only 1.08 on the same proxy;
(3) the variation between cancers is predicted by **the control's own recovery rate**.
All three hold, but **none of them directly tests "narrowing along the B-cell
differentiation axis" itself**.

What we get instead is something more useful: a control anybody can add at low cost —
**hold out some normal cells and let them examine themselves**.

But this line **cannot go deeper**. The qualifying public data is used up, and the
diagnosis itself came after seeing the data rather than being predicted.

---

## Story 3: looking for the cancer cell's missing spare wheel

> **In one sentence**: if a tumour happens to be missing a spare-wheel gene, hitting its
> main gene kills the tumour selectively — an idea that already has an approved drug. We
> wanted to find more such pairs systematically, and we did, but what we found sits at a
> different **level** from the one we expected.

### How this line started

It started from a **failure**.

The first version of the framework reproduced only 2 of 4 cases in which the literature
already knows the answer. And the rule we had fixed in advance was: **reproduce fewer than
3 of 4 and report no new finding at all.**

So the first version reported nothing. That was not waste — the failure pointed straight at
what was wrong with the proxy variable.

#### Background

**First, a fact that evolution left behind: cells often carry a spare.**

Genes get duplicated over evolution. The two copies often do similar jobs, so breaking one
leaves the other to hold things up. Such a pair is called a **paralogue**.

Good for the organism (it resists damage), but an opportunity against cancer.

**That treatment idea is called synthetic lethality, and it already has an approved drug.**

The logic:

- suppose A and B do the same necessary job; breaking one is survivable, breaking both is
  fatal
- normal cells have both A and B
- some tumours **are missing B from the start** (by mutation or by deletion)
- then a drug that blocks A alone **kills the tumour and spares the normal cell**

This is not speculation. `BRCA`-mutant tumours in breast and ovarian cancer are treated
exactly this way: a tumour with a broken `BRCA` is unusually sensitive to a class of drugs
called PARP inhibitors, while normal cells are not affected. Those drugs are approved.

**What this line asks**: can more such pairs be found **systematically**?

**The pathway we looked at is ferroptosis.** If the lipids in the cell membrane are
oxidised and destroyed, the cell dies. The process needs iron, hence the name. A cell has
two independent lines of defence:

- **the main one, `GPX4`**, which clears oxidised lipids
- **the spare, `AIFM2`** (also called FSP1), which gives similar protection through
  completely different chemistry

The two are independent of each other, which is the ideal structure for a spare.

**The data we used is DepMap**: a public resource that switches off genes **one at a time**
in about **eleven hundred** cancer cell lines and measures how badly the cells then grow.
A gene whose removal badly affects growth is one that cell line depends on.

#### The difficulty

Two difficulties, and **the second is far harder than the first**.

**Difficulty 1: how do you define "the spare is broken"?**

The intuitive approach is to look at whether its activity is low. But that misses a whole
class of cases:

some genes break by **having their protein truncated** — a premature stop signal appears in
the DNA, the protein comes out short and useless, but the RNA **is still there and still
read**. So activity shows nothing at all.

Our first version used activity as the proxy and reproduced only 2 of 4 cases where **the
literature already knows the answer**. And the two it missed **were exactly the truncating
mutants**.

**Difficulty 2: cancer cells differ from each other in everything anyway.**

This is the genuinely hard part. Eleven hundred cell lines come from dozens of cancers and
tissues. So "this gene is lower in that kind of cancer" is **so ordinary as to be almost
inevitable**.

Test it with routine statistics and almost everything comes out "significant".
In our case the routine test gives **p = 4.7×10⁻¹⁵** (fourteen zeros after the decimal
point first) — it looks like ironclad proof.

**The right question is not "is this difference significant" but "is this difference
special compared with a gene picked at random".**

**Difficulty 3: a therapeutic window needs three things to hold at once, each of which can
be falsified**:

1. the spare really is missing in that lineage
2. the main gene is **not** pan-essential — if every cell line depends on it, hitting it
   kills everything and there is no window
3. the spare is retained in **normal tissue** — otherwise normal tissue is killed too

#### Method

**(1) The positive controls are fixed from the literature, not chosen by us.**

Four **already established** spare pairs were chosen (for example `PRMT5`/`MTAP` and
`SMARCA2`/`SMARCA4`). The rule was fixed in advance: **if the framework cannot even
reproduce those four known answers, report no new finding.**

The first version got 2/4 → **by the rule, nothing was reported.**

**(2) The second version changed the proxy variable only; the controls were untouched.**

"Broken" was redefined as "**carries a loss-of-function mutation** or sits in the lowest
fifth of activity". The four controls did not change at all — so this is **a fair
re-examination**, not changing the questions to ones we can answer.

The result was **4/4 reproduced**. And the diagnosis was confirmed: the two that had failed
were the truncating mutants.

**(3) Use 500 random genes to build a picture of what random looks like.**

This is the tool against difficulty 2. Take 500 **randomly chosen** genes, run **exactly
the same** algorithm, and see where their results fall. Then ask: does the gene we care
about fall at an extreme of that distribution?

**(4) Separate a declaration set from a held-out set, and make the held-out set large.**

- Declaration set: 75 B-cell lymphoma cell lines (to fix the direction and the thresholds)
- **Held-out set A: 961 non-haematopoietic cell lines** — used by no analysis in this
  project
- Held-out set B: 55 haematopoietic but non-B cell lines

**(5) When a mechanism is turned into a statistic, write the direction out in plain words
beside it.**

This item exists because I got it wrong: the mechanism I wrote was "the lower the spare,
the more it depends on the main gene", but when I turned it into a statistic **I wrote the
sign backwards**.
(The dependency number is **more negative for more dependent**, so "low spare → more
dependent" corresponds to a **positive** correlation.)

**(6) For normal tissue use a within-tissue percentile, not an absolute value.**
The overall level in whole blood is pushed down by the haemoglobin genes, so comparing
absolute values misjudges it.

#### Results

**(1) The framework works: 4/4 known cases reproduced, and the negative control has a false
positive rate of only 5.0%.**

**(2) The framework found a more precise pair than the one we started with, improving our
own conclusion.**

We had focused on `SLC7A11`/`AIFM2`. After sweeping 33 candidate pairs the framework said:

| Pair | Buffering strength |
|---|---|
| **`GPX4`/`AIFM2`** | **−0.2708** |
| `SLC7A11`/`AIFM2` | −0.0353 |

**7.7× stronger.** And it makes complete mechanistic sense: `AIFM2` directly backs up
`GPX4` (both sit on the lipid defence line) while `SLC7A11` is further upstream (it brings
the raw material in).
So **the gap is mainly at the `GPX4` layer, and the dependency on `SLC7A11` is inherited
indirectly**.

Incidentally the top candidate was the textbook `MCL1`/`BCL2L1` (−0.4901) — the framework
caught it, which is another instance of answering a question that has a known answer. Of
33 pairs, 8 pass.

**(3) The three conditions of the therapeutic window: two hold, one is rejected.**

| Condition | Result |
|---|---|
| The main gene is **not** pan-essential | **Holds** — **29.5%** of cell lines do not depend on `GPX4` (I predicted in advance that it would be pan-essential, and **was wrong**) |
| The spare is retained in normal tissue | **Holds** — across 66 normal tissues the lowest within-tissue percentile of `AIFM2` is **77.7**. **But the unfavourable evidence is reported too**: the lowest absolute level is whole blood at 1.12, so if normal blood cells lack it anyway, the haematopoietic lineage is unprotected |
| The spare really is missing in the B lineage | **Rejected** — see below |

**(4) The rejected one is the most instructive contrast in this line.**

| Way of testing | Result |
|---|---|
| Routine statistics (Mann–Whitney) | p = **4.7×10⁻¹⁵** |
| Against 500 random genes | Only in the **top 11%**, **not special** |

Both tests use the same data and the same difference.
**The second is the right one**, because it asks the right question: is this special
compared with a gene picked at random?

**(5) But the conditional form holds on the held-out set.**

Change the question from "is it missing in this lineage" to "**for this cell line**, does
the amount of spare predict how much it depends on the main gene":

| Cell-line set | Lines | Correlation | p | Percentile among 500 random genes |
|---|---|---|---|---|
| Declaration set: B lineage | 75 | +0.305 | 0.0039 | 99.8 |
| **Held-out set A: non-haematopoietic (never used)** | **961** | **+0.317** | **3.7×10⁻²⁴** | **99.4** |
| Held-out set B: haematopoietic non-B | 55 | −0.022 | 0.56 | 41.6 (**rejected**) |

The effect size of the declaration set and the held-out set is **almost identical**
(+0.305 against +0.317), and both sit in the **top 1%** among random genes. The
haematopoietic non-B set does not reproduce, so by the rule nothing is extrapolated to it.

**(6) The positioning has to be stated plainly, or a known result becomes a new finding.**

That `AIFM2` / FSP1 is a parallel defence line to `GPX4` was published in two papers in
2019.
So **this is not a new finding**; it is the **second external positive control** of our
framework (the first was another gene, `NAMPT`).

**What is new is the contrast itself**: the same gene and the same data — rejected at the
lineage level, holding across nearly a thousand lines at the cell level.

#### What this might mean for the future

**A rule on method that can be taken away directly**:

> To claim that "a gene is lower in a class of cancer", **you must compare against random
> genes**. At this scale of data, otherwise, almost everything is significant.

This is not a statistical nicety. In our case the two approaches give **opposite
conclusions**.

**A conceptual distinction that changes the clinical thinking**:

The window is a **tumour-level biomarker**, not a **property of a lineage**. Those differ a
great deal:

- a lineage property → "patients with B-cell lymphoma are suited to this drug"
- a tumour-level indicator → "**measure `AIFM2` in this tumour first**, then decide"

The second is the version the data supports, and it corresponds to a completely different
clinical workflow, one that requires a test first.

**What one can imagine clinically, and why it cannot be done now**:

If a drug against `GPX4` ever exists, measuring a tumour's `AIFM2` first might select the
patients who will respond.

But validating that needs **patient-level data with treatment response** — a group of
patients who took that drug, with who responded and who did not, plus the gene activity of
their tumours.
**No such data exists publicly**, so this line stops here.
Not for lack of method; for lack of data.

### How this line ends

After the proxy was changed, 4/4 were reproduced, and the framework **found a more precise
pair than ours**, improving our own conclusion. The final positive result holds on **961
cell lines that had never been used**.

But it is **not a new finding** — the literature already knew that relationship, so its
standing is "our method answered a question with a known answer, and got it right".

And the next step that would actually matter clinically is blocked on a kind of data that
**does not exist in public**.

---

## Story 4: designing a molecule — the hard part is not binding tightly, it is not binding the wrong thing

> **In one sentence**: designing a molecule that sticks to the target is not hard. What is
> hard is keeping it off six close relatives at the same time — and **five** of our eight
> attempts merely moved the problem from one relative to another.

### How this line started

It starts from a design that had **already been made and had already passed its tests**
(code name `D1_best`).

It passed on the original seven-target panel. But once the panel was widened, it turned out
to be **in violation on one of the relatives (`FOSL1`) all along** — the narrow panel could
not see it.

So this line is really about repairing a design that was thought to have passed.

#### Background

**First, what is being attacked.**

Cells contain proteins called **transcription factors** whose job is to stick to DNA and
decide whether a gene is read — think of them as switches for genes.

`MafG` is such a switch protein. It cannot do much alone; it has to **pair** with another
protein to work. And in MCL tumours this switch is used abnormally.

**The idea is**: design a small protein that sticks to `MafG` and blocks it, so it cannot
find a partner and cannot work.

**Protein design today is roughly three steps, all on a computer**:

1. a generative model draws the shape of a **backbone** (RFdiffusion, for example)
2. another model decides which amino acid goes at each position on that backbone
   (ProteinMPNN, for example)
3. a **folding model** folds "the target protein plus the designed protein" together and
   sees whether they stick, and how firmly (AlphaFold, Boltz, Chai)

The score from step 3 is **ipTM**, roughly "how certain the model is about the relative
position of these two chains". The higher it is, the more the model believes they stick
together.

#### The difficulty

**Difficulty 1: the members of this family look too much alike.**

`MafG` belongs to a class called **bZIP**. The binding face of such a protein is a pair of
**coiled helices winding round each other** — like two ropes twisted together.

The problem: the family has many members, and they all have the same kind of binding face.
So "can stick to `MafG`" almost automatically means "can stick to its relatives".

There are six relatives to avoid (the AP-1 family: `JUN`, `JUNB`, `JUND`, `FOS`, `FOSL1`,
`FOSL2`), while `MafK` and `MafF`, also small Mafs, are ones we **want to keep**.

**So the real specification is not "binds tightly" but:**

> bind `MafG` and `MafK` tightly, and for **every one of the six AP-1 members** bind less
> tightly than their natural partner (`NRF2`) does.

It is a "none of the six may exceed" specification — one over the line and it fails.
A drug that sticks to a relative is a side effect.

**Difficulty 2: the scoring itself is unreliable.**

The same design run twice scored **0.759 and 0.320**.
That is not a small fluctuation; those are different conclusions.

The reason is that the folding model is random inside (it diffuses a structure out of a
random starting point).
**So any ranking built on a single prediction is fake.**

**Difficulty 3 (which we found ourselves): the width of the panel decides what passes.**

The panel originally had 7 targets. After widening it, the original design turned out to be
**in violation on `FOSL1` all along** — the narrow panel could not see it.

#### Method

**(1) Use a scrambled sequence as the noise floor.**

Shuffle the designed sequence at random (identical length and amino-acid composition, only
the order destroyed); that scrambled version's score against each target is that target's
noise floor.

Then convert every score into "how many standard deviations above the noise floor". Only
then can different targets be compared.

**(2) Run every combination 20 times and average.** This addresses difficulty 2.

**(3) Compute from the predicted structures which amino acids exist to bind which
relative.**

This step is the turning point of the whole line. The method:

- open the predicted structures one by one and, for **every amino acid** of the designed
  protein, see how close it comes to the target protein (within 5 Å counts as contact)
- compute how often each amino acid **contacts each target**
- define **selectivity** = frequency of contacting `FOSL1` − the highest frequency of
  contacting `MafG` or `MafK`

An amino acid with high selectivity is a position that exists to bind the wrong relative
and does not help bind the right target. **That is what to change.**

The ranking: `R70` (0.75) highest, then `E67` (0.60), `R86` / `P89` / `L82` (0.50), `R87`
(0.45).
It also identifies the positions that **must not be touched** — `D8`, `L12`, `L15`, `L19`,
`M22` and `E23` all have a contact frequency of **1.00** (contact every single time).

**(4) The eight mutations and the pass criteria were fixed in advance.**
Not "run many and pick the good ones", but write down which eight positions to test and
what counts as passing, and only then run.

**(5) The most important check of all: batch comparability.**

> **Every batch must make the unmutated original design reproduce its known defect inside
> that same batch.**

The logic: if the original design does **not** show its known problem in this batch, then
this batch's numbers **cannot be compared** with the last batch's — however good the
mutants look.

**(6) Verify the sequences character by character.**
This item also exists because I made a mistake: before starting, the sequences of the 11
targets and 3 references were compared with the existing batch **character by character**,
and only ran when 14/14 were identical.

#### Results

**(1) The first batch of 44 combinations was voided entirely, and only check (5) caught
it.**

The cause was that I wrote the wrong slice of the target protein (the original program took
"28 back, 7 forward" and I wrote "20 back, 20 forward").
**The whole batch measured a different molecule.**

And **nothing on the surface showed it**: the scale self-check passed, the positive control
passed (the natural partner scored 7.89 standard deviations), and the main targets scored
beautifully. Only "the original design did not reproduce its known defect" gave it away.

**(2) After fixing it and re-running, an unexpected piece of good news: the defect
reproduces across batches.**

| | How far the original design exceeds the natural partner on `FOSL1` |
|---|---|
| First measurement (a batch weeks earlier) | **+0.0254** |
| This time (a new batch with the construct fixed) | **+0.0269** |

**Two independent batches at different times, reproducing to within 0.0015.**
So the defect is real and not sampling noise — worth recording in itself, because at
+0.025 it was small enough to doubt.

**(3) On the four-target panel, 6 of 8 mutations pass.**
The two failures each demonstrate a mode of failure:

- `M_R86A` (removing an arginine) makes `FOSL1` **go up** instead (0.5386 against 0.5310)
- `M_R70E` (swapping a positive charge for a negative one) does suppress `FOSL1`, **but
  moves the problem to `FOS`** (0.4463, against the natural partner's 0.3671)

The second matters especially, because it is exactly what the "did not move the problem"
check was written to catch.

**(4) On the full 11-target panel, 1 of those 6 is left.**

| Mutant | How far it exceeds the natural partner on `FOSL2` |
|---|---|
| Original design (unmutated) | −0.081 (**no problem**) |
| **`M_R70A`** | **−0.110 (no problem)** |
| `M_RRRtoEEE` | +0.0009 |
| `M_RRRtoAAA` | +0.006 |
| `M_R70A_E67A` | +0.092 |
| `M_E67A` | +0.127 |
| `M_allArgA` | +0.168 |

**Five moved the violation from `FOSL1` to `FOSL2`.**
And the original design had no problem on `FOSL2` (−0.081), so **the new off-target is
caused by the mutation**.

**(5) The only one that passes is the one that changes a single amino acid.**

`M_R70A`: the arginine (`R`) at position 70 becomes an alanine (`A`).
**One amino acid away from the original design.**

It passes cleanly:

- **all six** AP-1 members fall below the natural partner (`JUN` −0.196, `JUNB` −0.179,
  `JUND` −0.234, `FOS` −0.068, `FOSL1` −0.099, `FOSL2` −0.110)
- and what should be kept is kept: `MafG` 5.22 standard deviations above the noise floor,
  `MafK` 10.88, `MafF` **5.42** (higher than the natural partner's 5.28)

**And that position is the one ranked most selective by contact frequency (0.75).**

> **Remove the contact most specific to the relative and the off-target is fixed without
> damaging the shared binding face; remove a more general contact and the preference moves
> to another relative instead.**

The knock-on effects of multiple mutations are clearly larger: `M_RRRtoEEE` drops `MafF` to
**−0.71** (losing a small Maf family member completely), and `M_allArgA` **gains** binding
to two proteins it should not bind at all (2.45 and 2.66).

**(6) The sampling-error layer is settled, with no new computation.**

The narrowest margin (`FOS` at −0.068) looked thin, so I planned to raise the sampling from
20 to 60.

But before spending that compute, a bootstrap on the **existing** data (resampling 10,000
times) gave confidence intervals — and **the upper bound of all six margins is below
zero**:

| AP-1 member | Margin | 95% CI | Samples needed for 80% power |
|---|---|---|---|
| `FOS` (narrowest) | −0.0675 | **[−0.0801, −0.0537]** | **2** |
| `FOSL1` | −0.0993 | [−0.131, −0.068] | 4 |
| The other four | −0.18 to −0.23 | all exclude zero | 1–2 |

**That round of computation was unnecessary.** The reason is that I had misjudged the
noise: the standard deviation of the `FOS` noise floor is only **0.0178**, so −0.068 is
nearly **4 standard deviations**.

**(7) Cross-model confirmation: not possible, and the reason is the tool, not the
candidate.**

All the evidence comes from one folding model, so I wanted a second (Boltz-2) to confirm it
independently.

| | Second model | First model |
|---|---|---|
| Scrambled fake sequence → `MafG` | **0.622** | 0.279 |
| Natural partner → `MafG` | 0.716 | 0.599 |
| The gap between them | **+0.094** | **+0.320** |
| Fluctuation of the fake sequence (s.d.) | 0.107 | 0.057 |

**The second model gives the scrambled fake sequence 0.622 — higher than the first model
gives the correct answer (0.599).**

It cannot tell true from false in this system. That is not a noise problem; **the negative
control is not negative**.

We had written into the registration in advance that "in this situation a third model may
not be tried", because that becomes picking a tool that will agree. That rule was kept.

#### What this candidate molecule can and cannot do today

**What it can do: nothing, at present.** It is a 90-amino-acid sequence predicted, by the
scoring of **one** folding model, to stick to `MafG` / `MafK` / `MafF` while not exceeding
the natural partner on any of the six AP-1 relatives.

**It has never been made** — never in a tube, never in a cell.

**Three limits more fundamental than "no experiment", which have to be stated plainly:**

**(1) The premise of the target itself was overturned by us.**

The original reason for this design was: "those reader factors are redundant with each
other, but **they share one obligate partner, `MafG`**, so `MafG` is the single point of
convergence."

Step 234 tested that sentence directly, and **rejected it** — the small Maf family has
three members, and the data shows that **`MafK` can substitute for `MafG`** (the expression
of `MafF`+`MafK` correlates positively with dependency on `MafG`, r = +0.0776, empirical
p = 0.0190 against 1,000 random genes; `MafK` alone gives r = +0.0936).

**The specification was therefore changed**: from "bind `MafG`" to "**cover `MafG` and
`MafK` both**".
`M_R70A` meets that revised specification (`MafG` 5.22, `MafK` 10.88, `MafF` 5.42), so the
redundancy problem was **handled at the level of the specification, not ignored**.
But the fact itself says that **the original reason for choosing the target does not
hold**.

(Step 340 re-measured that redundancy with a different way of combining: r = **+0.0780**,
empirical p = **0.0360** against 500 **expression-matched** random gene pairs, differing
from the +0.0776 above by 0.0004. So the correlation is not an artefact of the algorithm.
But **combining the two relatives is no clearer than looking at `MafK` alone**, so the
redundancy is a correlation that holds, not a quantified mechanism. See story 22.)

**(2) It does the same thing in a normal cell.**

`MafG` and `MafK` are **normal human proteins** with normal functions — they pair with
`NRF2` and run the cell's antioxidant response.

The way this design works is by blocking `MafG` from pairing.
**The `MafG` in a tumour cell and in a normal cell is the same protein**, so it blocks the
same thing in a normal cell.

> **The specification never asked for "do not affect normal cells"** — it asked for "do not
> stick to the look-alike relatives". Those are two different things.

At the molecular level there is no selectivity available (it is the same protein), so any
selectivity has to come from somewhere else (delivering only to the tumour, or the tumour
depending on it more).
**None of that has been addressed at all.**

(One slightly better piece of news: `M_R70A` does not bind `BACH1` (−0.33) or `NRF2` itself
(0.64), both far below the threshold of 2.0. So at least it adds no off-target there.)

**(3) It cannot get in.**

`MafG` is a transcription factor, and it is **inside the nucleus**.
A 90-amino-acid protein does not cross a cell membrane by itself, let alone enter the
nucleus.
**The delivery problem has not been touched**, and it is the hardest gate for a protein
drug.
(That is common knowledge about protein drugs, not a result we measured.)

**So what is good about it?**

- **The specification is explicit and checkable**: "none of the six relatives exceeds the
  natural partner" is a numerical criterion, not an open-ended "it looks selective"
- **It is one amino acid from the parent design**, so if the parent can be made, so can it
- **The position was chosen by an objective ranking** that can be recomputed from the
  structure; it is not my intuition
- **Nothing that should be kept was sacrificed**: `MafF` at 5.42 is higher than the natural
  partner's 5.28 — it does not achieve selectivity by binding everything weakly

**And the boundary of its evidence**:

| | Status |
|---|---|
| Folding-model score | **One** model only (the second cannot tell true from false in this system; see story 11) |
| Measure | ipTM only — **a model's confidence score, not a binding strength**; it gives no affinity number |
| Sampling | n = 20; sampling error has been excluded (the upper bound of all six CIs is < 0) |
| Off-targets tested | **11 bZIP proteins only**. A human has about twenty thousand proteins; the rest were never looked at |
| Experiments | **Zero** |

#### What this might mean for the future

**The first finding to take away (the most practical)**:

> To fix an off-target, change the contact **most specific to it**, not the one with the
> most contacts and not the strongest.
> **The more you change, the more likely the problem moves rather than disappears.**

Across our eight mutations that rule predicted far better than my own physical intuition —
the position ranked first by contact frequency is the only mutation that passed the full
panel.
And I predicted in advance that "one change will not be enough" and that "reversing the
charge will destroy binding", and **both were wrong**.

**The second finding**:

**The width of the panel decides what passes.** Of the same eight mutations, the
four-target panel passed 6 and the full 11-target panel left 1. Purely because the panel
got wider.

**The third finding (about process)**:

The check that "the unmutated original design must reproduce its known defect in the same
batch" caught a construction error **that no other control caught**.
Any computational pipeline that compares across batches is worth giving such a check.

**What this candidate is and is not**:

It has **computational evidence only**, no experimental validation and no support from a
second model.
So it is **a computational candidate that passed an existing specification**, not a
validated drug.

**If it were taken further, what is the first experiment**:
actually make the 90-amino-acid designed protein and `MafG`, measure the real binding
strength, and **measure selectivity against each of the six AP-1 members**.
That one experiment decides whether this whole line is real or a computer's hallucination.

This project has **not** done it, and has no approval to do it.

### How this line ends

Of eight mutations fixed in advance, only the one that **changes a single amino acid**
passes the full specification — and that position was chosen by an **objective ranking**,
not guessed by me.

Sampling error is excluded (and excluded with no new computation), but **cross-model
confirmation cannot be done**.

So it is "a computational candidate that passed an existing specification", not a drug.
By the owner's decision this line **ends here**, written up as a computational result.

---

# Part two: stories of hitting walls and making mistakes

Each story below stands alone and has the same structure:
**what I believed at the time → what actually happened → why → one sentence to take
away.**

Only the larger ones are here; the complete row-by-row record (251 rows today) is in
section 6 of `REPORT_v3.md`.

---

## Story 5: a control group written up as "819 cells" is numerically one person

### What I believed at the time

Subtracting the developmental component needs a group of control cells. The group we used
had **819 cells from 2 donors**.

That is how a paper normally reports it. Both numbers are true, and they look sufficient.

### What actually happened

Of those 819 cells, **790 (96.5%) come from a single donor**.

We ran a check: replace the control group with "that one donor's cells only" and recompute.
The results of four different methods resemble the originals at **0.995 to 0.999**
(1.0 being identical).

**That control group is numerically one person.**

### Why nobody would notice

Because both reported numbers **are true**. 819 is true; 2 donors is true.
They are simply **both insufficient** to notice this.

We later built a very cheap tool: the **effective donor count**.
It needs only the metadata a paper supplies, not the raw data, and it computes "if every
donor contributed the same number of cells, how many people would this be equivalent to".

It is not merely a measure that sounds reasonable; it is **a calibrated predictor**:

| Effective donor count | How far the result is reproduced by a single donor |
|---|---|
| 1.02 | 0.9986 (essentially that one person) |
| **1.07 (this project)** | **0.9944** |
| 2.00 | 0.8505 |
| 6.00 | 0.6299 |

Its correlation with "will the result be reproduced by a single donor" is **−0.980**, while
**the donor count papers actually report reaches only −0.667**.

Concretely enough to hurt:

> "6 donors, but one of them holds 70%" behaves **almost exactly like** "2 donors at
> 60/40".

### This story has a sequel, and it overturns me

Having built the tool, I confidently expected the problem to be common in public data.
I even **wrote the number down in advance** — datasets with an effective donor count below
3 should be 25–50% of them.

Then we swept **323** public human datasets:

| | What I predicted in advance | Measured |
|---|---|---|
| Effective donor count < 3 | 25–50% | **0.8%** |
| Effective donor count < 1.5 | 10–25% | **4.3%** |

The control group of a public dataset has **a median of 19 donors, 11.5 effective**, and
its largest donor holds only 15.6% of the cells.

**The field is broadly healthy on this, and we ourselves (1.07 effective) are the extreme
outlier.**

That falsification condition was **written into a document in advance**. It triggered, so
the claim was downgraded accordingly — from "this is a problem of the field" to "a cheap
screening tool, plus a catalogue of one real failure case".

### This problem is not new either (added 2026-11-29)

It has a name in statistics: **pseudoreplication** — treating many cells from one person as
many independent samples.

It is the subject of a 2021 *Nature Communications* paper, which used a similar control
(**shuffling the sample labels at random** to create pseudoreplication) and recommends
**pseudobulk** (sum each person's cells into one entry first, then compare person against
person).

So: **the problem is known, and so is the remedy.**
Our tool (the effective donor count) is a screening measure that can be computed **from the
metadata a paper already supplies**, and the statistic underneath it (inverse Simpson,
effective sample size) is standard.

What can be called ours is **calibrating it against ground truth** — that table from 1.02
to 6.00.

### One sentence to take away

> **Every number reported can be true, and all of them insufficient to notice the problem
> at the same time.**
> And a feeling that "this must be common" is worth writing down as a number that can be
> proved wrong.
>
> And a harsher one: **check the literature first.**
> This project ran a literature check on one **biological** result (found it entirely
> known, and repositioned accordingly) but never ran the same check on its own
> **methodological** claims — and methods are easier to reinvent than biology.

---

## Story 6: a method passed its own quality check on the control group alone

This is the **most unsettling** of all the stories.

### What I believed at the time

The logic of a quality check (we call it a **positive control**) runs like this:

MCL has a **defining** gene called `CCND1` — the disease exists because it goes wrong. So
any method that genuinely sees the tumour signal must rank `CCND1` near the top.

**Ranked high → the method saw the signal.** That is everybody's basic assumption.

### What actually happened

One method (`ContrastiveVI`), on its own "tumour term", ranks `CCND1` in the **bottom 50 of
4,012 genes**. With 11 different random starting conditions, **always**.

But after the subtraction it ranks `CCND1` in the **top 5**.

In other words: **it passed the quality check.**

### Why

We checked what its score actually tracks:

| What its score correlates with | Correlation |
|---|---|
| **The control group** | **0.968** (essentially identical) |
| Its own tumour term | **−0.012** (unrelated) |

It passes the quality check **on the control group**.

Incidentally the same data shows a related phenomenon: **before** and **after** the
subtraction, the agreement between the four methods **reverses** (one pair falls from 0.823
to 0.340, another rises from 0.052 to 0.409). The reason is the same — the four methods
share one control group, and the subtraction injects that control group's character into
every result.

### One sentence to take away

> **A positive control passing does not mean the method saw the signal. It may only have
> seen your control group.**

And there is only one way to find out:
**correlate the method's score separately against the control group and against its own
target term**, and see which one it is following.

---

## Story 7: the measure that almost fooled me

### What I believed at the time

The signature of that offset is clear: the more active the gene, the larger the offset —
a trend line that **rises all the way**.

So I used "does this line rise all the way" as the detection measure.
Across 20 datasets, **13 rise**. That looks strong.

### What actually happened

I ran the control at the same time (split the same group of cells in half at random; no
real difference exists by construction).

**12 of the 20 controls rise as well.**

The threshold I had fixed in advance was "no more than 3 of 20 controls may rise".
12 far exceeds 3, so **the whole analysis was voided by the rule.**

### Why

Because highly active genes differ more between **any** two groups — random halves
included.

That is a basic property of count data (the bigger the number, the bigger the absolute
fluctuation).
So **the rise comes from the structure of the data, not from the comparison.**

The repair was not to try another measure, but **to put the control inside the definition
of the statistic**: use "the real offset amplitude **÷** the control's offset amplitude".
Then, if the offset is made by the pipeline, numerator and denominator grow together and
the ratio sits near 1.

### One sentence to take away

> **A measure that looks like a perfect description of the phenomenon may have no power to
> discriminate it at all.**
> The only way to know is to feed the control through the same algorithm and see what comes
> out.

---

## Story 8: to prove a diet works, I recruited people of normal weight

### What I believed at the time

I wanted to show that a method finds genes that are lower in B cells.

So I picked two genes that should be low in B cells as controls: `ALB` (liver-specific) and
`KRT5` (skin-specific). A B cell should have neither, so they should be clearly low.

The choice looks unobjectionable.

### What actually happened

Only 2 of 4 controls passed → **the analysis was voided**.

Chasing it down: `ALB` on **the other side** of the comparison is only 0.189, and `KRT5`
only 0.651 — **both sides are essentially zero.**

### Why

I only checked "it should be low in B cells" and **never checked whether it is high in the
control group**.

And the control group is more than a thousand cancer cell lines of every kind, almost none
of them liver or skin. So both sides are zero and the difference is of course near zero —
**that control has no signal to lose.**

> It is like proving a diet works by testing it on people whose weight is normal already.

**The repair**: add a precondition that **looks only at the control group and is
independent of the answer** — "this gene must actually be expressed in the control group
(its median must be high enough)".
With epithelial markers instead, **4/4 controls passed**.

### One sentence to take away

> **A control must have signal to lose.**
> And that can be checked before looking at the answer, and **checking it is not peeking**
> — because what you check is a property of the control group, not the result.

---

## Story 9: a check that can never fail, and a threshold nobody can reach

### What I believed at the time

I wrote a gate: **"the control group's list must contain less than 5% ribosomal genes"**.

The logic is sound: the control group has no real difference, so its list should not be
dominated by one class of gene. If the control is full of ribosomal genes too, that shows
the statistical method is making them.

### What actually happened

Across 15 datasets the ribosomal share came out at **exactly 0.0% every time**.

I nearly wrote "ribosomes 0.0% → 0.0%" up as a finding.

### Why

In public data the gene names **are not names; they are identifiers beginning with ENSG**.

My check matched the beginning of a gene name (`RPL`, `RPS` and so on). Matched against a
string like `ENSG00000123456`, it **never hits**.

So that share is **structurally always 0%** —

> **The gate can never fail. It gave me the feeling of having checked while checking
> nothing.**

**How it was caught**: "all 15 datasets at exactly 0.0%" felt too neat, so I went back and
looked.

**And after fixing it I did it again.** In another script the gate read "there must be at
least 20 ribosomal genes among the analysable genes" — but a dataset that failed that was
already excluded **further upstream** and never reached the table, so the condition was
**always true again**.

That time my own checklist caught it — one of its questions is literally "**can this gate
fail?**".

### The other half of the same disease: a threshold that cannot be **reached**

I have made the mirror-image mistake too: a threshold **nobody can reach**.

The criterion I wrote was "the real point must fall within **±50%** of the prediction".
But in that analysis the prediction is often close to zero —

> when the prediction is **+0.0062**, ±50% means **±0.003**, finer than any measurement
> precision.

> It is like requiring a dart to land "within 50% of the distance from the bullseye to the
> bullseye". That distance is 0, so 50% of it is 0 too.

The same criterion also contradicted itself: my own sanity check requires that "with no
difference the offset must be 0" (20/20 measured), yet my fit **allowed a free intercept**
whose size is **the same order as the real signal**. So everything near zero was dominated
by it — one dataset's prediction was **15× off** the measurement.

### One sentence to take away

> **After setting any threshold, ask two questions:**
> **can it be reached in the best case? can it fail in the worst case?**
>
> A check that cannot fail **is more dangerous than no check** — it gives you the feeling
> of having checked.
> And a threshold that cannot be reached makes your own rules reject a conclusion that
> actually holds.

---

## Story 10: the mechanism I published is mathematically impossible

### What I believed at the time

I had found a quantity that **predicts the direction of the offset strongly**: the
direction agrees in **37 of 40** datasets, correlation **+0.865**.

Beautiful evidence. So I wrote a mechanistic explanation and published it:

> "Normalisation forces every cell to the same total, **removing the real between-group
> difference in total RNA**, and the non-linearity of the logarithm makes that removal
> **depend on gene activity**."

### What actually happened

Reading my own code again later, **both halves turned out to be wrong**:

**(1) The mechanism is mathematically impossible.**
Normalisation divides each cell **by its own total**.
So a difference in raw totals **is deleted exactly** — it cannot be the cause.

> It is like insisting that every shopping bag weigh exactly one kilogram and then
> measuring "the difference in bag weight". Whatever you measure, it is not weight, because
> you flattened weight yourself. You measured something else and still called it "weight".

**(2) The number I actually computed is not what I thought it was.**
I computed the sum **after** normalisation — which is "how many **different** genes were
detected in this cell" (complexity), not an amount of RNA.

**(3) And I understated the magnitude.**
I wrote "the difference is only ±10–30%"; the raw totals differ by as much as **1.85×**.

### The honest position now

The mechanistic account is **retracted**. What can be said today is:

**Some quantity of this family predicts the offset strongly, but which one is not
settled.**
The three candidates (the sum after normalisation, the raw total, the number of genes
detected) correlate **0.886 to 0.943** with each other, overlap heavily, and this design
cannot separate them.

**I have guessed this mechanism wrong three times** (read depth, concentration of gene
activity, total RNA). So I am not offering a fourth.

### One sentence to take away

> **I chose the name; the name does not guarantee the number means that.**
> Re-read what you measured against its definition — especially when it happens to support
> the story you want to tell.

---

## Story 11: the gate I thought I did not have to worry about

### What I believed at the time

All the evidence for that designed molecule came from **one** computational model.
So I wanted a second model to confirm it independently.

Writing the pre-registration, I was careful to **admit a 50% risk** on "can the second
model reproduce the known defect" — because the two models agree only at 0.626 and the gap
to reproduce is only 0.0269.

**That was the bottleneck as I saw it.**

As for the earlier gate — "the natural partner must clearly beat a scrambled fake" —
I wrote "it will pass". It looked like a formality.

### What actually happened

**That is the gate that stopped the whole analysis.**

| | Second model | First model |
|---|---|---|
| Scrambled fake sequence | **0.622** | 0.279 |
| The natural correct answer | 0.716 | 0.599 |
| The gap between them | **+0.094** | **+0.320** |
| Fluctuation of the fake | 0.107 | 0.057 |

**The second model gives the scrambled fake 0.622 — higher than the first model gives the
correct answer (0.599).**

### Why

This is not a problem of too much noise; **the negative control is not negative**.

On this class of protein that model **cannot tell a scrambled sequence from a real one**.
The separation is 3.4× smaller and the fluctuation 1.9× larger — unfavourable at both ends.

So cross-model confirmation **cannot be done**. And we had written in advance that in this
situation **a third model may not be tried**, because that becomes picking a tool that will
agree. That rule was kept.

### One sentence to take away

> **A gate you are not worried about does not become reliable because you are not worried
> about it.**
> Write every check as something that can fail, including the ones you think are
> formalities.

---

## Story 12: I read the fuel gauge of the wrong car

### What I believed at the time

Three computational jobs were **killed by the system** (exit code 137, meaning forcibly
terminated).

I checked the memory:

- the system showed **878 GB free**
- the system-wide memory pressure indicator was **0.00** in all three windows (10 s, 60 s,
  300 s)

On that basis I wrote "**confirmed not to be out of memory**; the source of the
termination signal is not established", and **committed that conclusion**.

### What actually happened

**Wrong. It was out of memory.**

Those processes were in fact confined to a **128 GB quota**, not the machine's 1007 GB.
And that quota's own record says it had **forcibly terminated things 4 times** — matching
the number I had hit.

### Why

The two numbers I checked **were both about the whole machine**, and say nothing at all
about a process confined to a quota.

What was actually eating the quota was the **14 jobs I had queued myself** (about 10 GB
each).

I even ran a "decisive experiment" — processing the exact data that was in flight when it
died, on its own. It ran **perfectly**, peaking at 10.9 GB. I took that as evidence of "not
memory".

But that only proves **that piece of data is not large**; it **cannot rule out that the
other jobs running at the same time ate the quota** — which is exactly what happened.

### One sentence to take away

> **"I checked" has to include checking whether I checked the right thing.**
>
> And: **denying a hypothesis needs evidence at the right level even more than accepting
> one does.**
> I had three hard-looking numbers, and all three were at the wrong level.

---

## Story 13: what was measured was a different molecule

### What I believed at the time

I rewrote a scoring script.

Which stretch of the target protein to cut out of the full sequence, I **re-derived
myself** (how many residues back, how many forward). It looked like a mechanical step.

### What actually happened

All **44 combinations of the batch were void**.

The reason: the original program used "**28 back, 7 forward**", and I wrote
"**20 back, 20 forward**".

**The whole batch measured a different molecule.**

### Why this is frightening

**Nothing on the surface showed it:**

- scale self-check → passed
- positive control → passed, and the natural partner scored a beautiful **7.89 standard
  deviations**
- the main targets → all scored well

**Only one check caught it**:

> **"The unmutated original design must reproduce its known defect inside the same
> batch."**

The original design has a known fault (it sticks too tightly to one relative). In this
batch it **did not** show that fault — so this batch **cannot be compared** with the last
one.

Without that check I would have reported eight conclusions about **the wrong molecule**,
with numbers good enough that I would have believed them myself.

### A sequel (an unexpected bonus)

After the fix, the 14 sequences (11 targets and 3 controls) were compared **character by
character** and only re-run once they were identical.

And the known fault reproduced in the new batch:

| | The original design above the natural partner |
|---|---|
| The batch weeks earlier | **+0.0254** |
| The new batch after the construct was fixed | **+0.0269** |

**Two independent batches reproducing to within 0.0015.**
So the fault is real — worth recording in itself, because at +0.025 it was small enough to
dismiss as noise.

### One sentence to take away

> **Any comparison across batches needs a check that a known answer must reproduce.**
> A construction error passes every other control — it does not make the numbers ugly, it
> makes them the answer to a different question.

---

## Story 14: my intuition about which design would succeed was almost unrelated to the outcome

### What I believed at the time

Before running the eight mutants I **wrote four predictions into version control**:

1. changing **one** amino acid is **not enough** (one contact removed is too little)
2. reversing the positive charge will **destroy** binding to the main target (a negative
   charge will perturb the overall fold)
3. on the full panel, **4–6** of the 6 will pass
4. the most likely to fail is the **charge reversal**

At the time I could give a physical reason for every one.

### What actually happened

| What I wrote in advance | What happened |
|---|---|
| One amino acid is not enough | That one is **the only** one to pass the full panel |
| Charge reversal destroys binding to the main target | Those two scored **highest of all** on the main target (6.07 / 6.04, against 5.86 unmutated) |
| 4–6 of 6 will pass | **1** |
| Charge reversal is the riskiest | It did fail, but by **the smallest** margin of all the failures |

**All four wrong.**

### Why, and what was right instead

My physical story ("a negative charge will perturb the fold") **does not hold** — measured,
the charge reversal did not destroy the main target; it improved it.

The correct reading is: **a charge reversal changes which partner is preferred, not how
stably it folds**. And the preference can move to **any untested partner** — which is
exactly what the five failures did.

**What did predict correctly was an objective ranking.**

From the predicted structures we computed how often each amino acid contacts each target,
then defined **selectivity** = frequency of contacting the relative to be avoided − the
frequency of contacting the targets to be kept.

The **top** entry of that ranking (selectivity 0.75) is the only mutation that passed the
full panel.

### One sentence to take away

> **My physical story was wrong and the data's ranking was right.**
>
> So I now write predictions down and score them, instead of saying afterwards that I
> thought so all along.
> The score is bad, and that is exactly what makes it useful — it tells me that "what I
> reckon will happen" should not be trusted.

---

## Story 15: I wrote "only an administrator can fix this", and the answer was on the first page of a search

### What I believed at the time

We needed a program called AlphaFold3, one of the most accurate tools for predicting how
proteins bind. It installed smoothly, but failed the moment it touched the graphics card.

I investigated carefully:
the card's **driver** (the software layer between program and hardware) was too old;
I tried several versions of the related packages, to no effect;
I confirmed other programs use the same card fine, so the card is not broken;
I tried running on CPU only, and it stopped somewhere else.

So I wrote the conclusion: "the **only** way out is to ask an administrator to upgrade the
driver" — which would affect everybody else on this machine. I **committed** that sentence,
under the title "record why AlphaFold3 cannot run on this machine".

### What actually happened

The owner replied: "try again, see whether a forum or GitHub or an expert has a solution."

**One search found it, and it is something the card's own vendor prepares.**

A driver is really two halves: one lives inside the operating system kernel (changing it
needs administrator rights) and the other is just ordinary library files (anybody can put
them in their own directory). For exactly the case of "the kernel half cannot be touched
but the program needs a newer version", the vendor packages the **second half** separately
for download.

I unpacked it, told the program to prefer that copy — one environment variable — and
**had the first result three minutes later**. No administrator, no kernel change, no effect
on other users.

### Why

**Every one of my diagnoses was right.** The version really was too old, swapping packages
really did not help, the CPU really did stop elsewhere.

**The error is the last step**: I turned "the kernel half is too old" straight into "the
only thing that can be done is change the kernel half".

And that step is **different in kind** from all the others.
The earlier ones are judgements about our own program — I can read the source and I can
measure.
The last one is a judgement about **the outside world**: "does another way exist out
there?" That kind of question can only be answered by looking, and **I wrote it without
looking**.

### One sentence to take away

> **"Only somebody else can do this" and "it cannot be done" are judgements about the
> outside world, not about your own code.**
>
> Search once before writing one down; and if nothing is found, write "I looked for X and
> did not find it" rather than "the only way is…".

---

## Story 16: the books were wrong, so the machine pretended to be busy

> This is **the sequel to story 12**. The same 128 GB quota hurt me twice: first I checked
> the wrong level, then my own accounting was wrong.

### What I believed at the time

The scheduler (the program that decides which job starts when) was working normally.

### What actually happened

I looked at the status: **36 jobs queued, only 8 running**, and four pools of workers
(forty-odd in total) **all idle**.
And the same status page said **67 GB of memory free**.

Jobs waiting, memory available, workers idle — three things true at once, which is
impossible.

### Why

Before letting a job in, the scheduler asks how much memory it will use.
Each job **declares** a ceiling (an AlphaFold3 job declares 12 GB).
A freshly started job has not grown to its declaration yet, so the scheduler **reserves**
the difference to stop two jobs hitting their peaks together and bursting the machine.
That logic is correct.

**The error is in measuring how much it is using now.**

The scheduler looked only at the one program it started directly.
But an AlphaFold3 job is "a program that starts another program", and the one that eats
memory is the second. The first is **166 MB**; the second is **10.5 GB**.

So the scheduler believed each AlphaFold3 job was "using 166 MB and still to grow by
11.8 GB", **while those 10.5 GB were already counted as used by the system** — the same
memory subtracted twice.
Five jobs double-subtracted about **59 GB**, and the books went from "62 GB left" to
"minus 20 GB".
With negative books, **every** job "asks for more memory than remains" and not one can
start.

### The hardest part of this error to catch

**It has no error message.**

To the scheduler, "not enough resources right now, look again later" is a **perfectly
normal** state, and the log only says "no runnable job in the queue" — the same sentence it
writes when the machine really is busy.
So "the books are wrong" and "we really are at capacity" **look identical** in the record.

It does not crash and it prints nothing red; it just looks like things running a bit slow.

The repair was to change the unit of measurement from "that one program" to "that program
and every child it starts".
After the change the books went from **minus 20 GB to plus 30 GB** and new workers
immediately began taking jobs.

### One sentence to take away

> **To measure what a job uses, the unit is "it and everything it spawns", not "it".**
>
> And: **every ledger has to be reconciled against reality from time to time.**
> A wrong ledger does not raise an error — it just lets you believe you are already at full
> speed.

---

## Story 17: I guessed which end the pass would break at, and got it exactly backwards

### What this gate asks

The molecule designed in story 4 has to act on a target **inside the nucleus**. The nucleus
has access control, and getting in needs a small "pass" — a sequence of seven amino acids.

The pass can be attached at the **head** or the **tail** of the molecule. Only one, so the
question is which end works.

This is not a small matter: the pass carries **five positive charges**, and the whole
difficulty of story 4 is not sticking to the look-alike relatives, where mis-binding is
often caused by positive and negative charges attracting each other.

### What I believed at the time

**The tail version will break.** I gave it 70%, and I **named the relative** it would break
on.

The reason was specific: the tail originally had three positively charged amino acids, and
**removing them** was what fixed the mis-binding to one relative (`FOSL2`). Attaching a
pass with five positive charges at the same place puts back what was removed.

The head should be safe — it is furthest from both the untouchable core and the region that
decides selectivity.

### What actually happened

**The opposite.**

- **The tail version passes** the specification on all eleven targets. And `FOSL2`, the
  relative I named, has a margin of **−0.092** — **wider** than the version with no pass
  at all (−0.068).
- **The head version is rejected**, breaking on a different relative, `FOS`.

### Why

The reasoning that "a nearby positive charge will rebuild the mis-binding" **does not
hold**. It is not merely imprecise — **it points in the wrong direction**.

What actually happens is plainer: **what breaks is whatever had the least margin to begin
with.** The six relatives' margins were, in order, `JUND` −0.234, `JUN` −0.196,
`JUNB` −0.179, `FOSL2` −0.110, `FOSL1` −0.099, **`FOS` −0.068** — `FOS` is narrowest, and
`FOS` is what broke. In the tail version `FOS` is still the narrowest of the six.

Like a chain pulled tight: what snaps is the thinnest link, **not the link nearest your
hand**. I had been watching the one nearest my hand.

### What I intend to do with that after-the-fact explanation

"The narrowest breaks first" occurred to me **after seeing the result**. So for now it is a
guess, not knowledge.

I have written it as **a prediction in advance for the next modification**: next time this
molecule is changed (by attaching another functional fragment, say), I predict the first to
break is still `FOS`, **not whichever is nearest the modification**.
Write it, commit it, then run it — right means something was learned, wrong is another
entry in the record.

### One sentence to take away

> **A mechanism that sounds entirely reasonable can point precisely at the wrong answer.**
>
> And an explanation invented after the fact only becomes knowledge **once it has bet on
> the next case**.

---

## Story 18: the tool quietly truncated the names, and the truncation happened to make the conclusion prettier

### What I believed at the time

One of the commonest reasons a protein drug fails is that the immune system recognises it
as foreign. So I wanted to ask: **is our designed molecule more recognisable than a real
fragment of a human protein?**

To answer that I needed a **control**: shuffle the order of the designed sequence while
keeping its composition, and make 300 such sequences. If the design behaves like those
shuffles, then how recognisable it is depends on composition, not on us arranging the
order badly.

I sent 306 sequences (6 real plus 300 controls) into the immunogenicity prediction tool.

### What actually happened

The program's own **coverage check** said there should be **91,800** results and only
**32,400** had come back. Nearly two thirds missing. The whole analysis was voided by its
own verdict.

The cause: that tool **truncates each sequence's name to 15 characters**.
My control sequences were called `NULL_M_R70A_Nnls_000` through `_099` — after truncation,
**all 100 became the same name**.

The tool raised no error. It simply treated those 100 **as one**.

### The most frightening part of this error

**Its direction happens to make the conclusion look better.**

The measure I used is a **ratio** (recognised fragments ÷ total fragments).
With 100 sequences merged into one, the ratio **still computes to a perfectly normal
number** — it has just become the **average** of 100.

And averaging **shrinks the variation**.
My method for judging whether the design is unusual is to compare it against the
**variation** of those controls: how many units of variation it sits from their mean.

**Smaller variation makes the same distance look larger and more significant.**

So without the coverage check counting the rows, I would have had a clean-looking
conclusion that **supports me more** than the truth does. Not one number would have looked
suspicious.

(Incidentally the same tool has a sibling fault: given an over-long argument it **prints an
error message and then reports success**. I found that by counting what came back, not by
trusting its report.)

### One sentence to take away

> **A truncated name does not cause an error; it causes a merge. And a merge raises no
> error.**
>
> So for every batch sent to an external tool, count **how many distinct names came back**,
> rather than only checking whether it complained.

---

## Story 19: the ruler I chose measured something else, and with the right ruler it overturned my own molecule

### What I believed at the time

The molecule designed in story 4 has to grip one family and not its look-alike relatives.
On one folding-prediction program it **passed the full specification**: all six relatives
bound less than the natural protein. It was this project's first candidate to pass.

But I had written a sentence in the report myself: **one model is not validation.**
So I went for a second opinion — a program with better results in the public competitions
(AlphaFold3).

### The first failure: I picked the wrong ruler

That program emits several numbers. I chose, in advance, **its own overall ranking score**,
on the grounds that "the more direct interface score only has two decimal places and will
be eaten by rounding".

It ran, the check failed, the analysis was voided. And **the reason for the failure is
more interesting than the result**:

reading that program's source, I found its overall ranking score quietly includes a term
for **how loose the structure is**. That is reasonable for its own purpose — it wants the
most presentable structures at the top.

The problem is that **my control is a shuffled sequence**.
A shuffled sequence has no fixed shape, so how loose it comes out varies from run to run.

And my way of judging whether there is a signal is to divide the real gap by **the
control's variation** as a noise scale. Decomposed: **85% of that variation comes from how
loose it happened to be that time**, not from uncertainty about the interface.

**The ruler I was dividing by measured something else.**

### The second attempt: change the ruler, but changing the ruler needs its own rules

"The result is bad so I will change the measure" is the commonest way people fool
themselves. So this time I set the rules out first:

1. **Ask the owner first**, do not decide alone — because "a score may not be changed
   because the result disappoints" is a rule I wrote and committed three weeks earlier.
2. **First confirm the old failure was not a technical artefact**: the program also saves a
   full-precision copy of the score; recomputing with it gives almost the same answer
   (1.8155 → 1.8192), so **rounding was not to blame**.
3. **The reason for changing the ruler must be independent of the answer**: my reason for
   excluding the interface ruler was "its variation is almost all rounding" — which is **a
   factual claim about the tool** that can be tested **on the control group alone**,
   without touching the hypothesis. Measured: rounding accounts for **1.5%** of its
   variation.
   **The sentence I had written into the rules was wrong by a factor of about 65.** So what
   changed was not "a result I dislike" but "a premise the control group refuted".
4. **Write the new rules to a file and commit, then prove with synthetic data that every
   gate really can fail** — nine synthetic cases, each knocking down one gate, all nine as
   expected.
5. A disclosure that cannot be omitted: to diagnose the previous failure **I had already
   looked at two of the cells**. So that gate **does not count as a gate this time** (a
   gate known to pass is not a gate), and I added two cells **I had not seen** as the new
   gate.

### What actually happened

With the right ruler the stronger program has resolution (it reproduces the gap we had
used for calibration, at 6.8× the magnitude of the old model). And then it gave its
answer:

**Of the six relatives, my molecule avoids one. The other five it grips more tightly than
the natural protein does.**

**Verdict: overturned.** And both rulers give the same answer, so it is not the ruler.

### But which sentence exactly did it overturn

This is the part of the story most worth reading. The stronger program **does not say
everything is wrong**:

- it **agrees** that the one letter we changed really does lower binding to the target
  relative (with extreme statistical certainty), so **the analysis that identified that
  position was right**;
- but the drop is only **a quarter** of what the old model said;
- and it sees the problem **pushed onto the neighbouring relative** (which went up
  instead);
- overall, that single-letter change makes almost no difference across eleven targets.

**So what is overturned is "changing one letter is enough", not "that position was the
wrong choice".**
In plain words: the molecule is not a repaired key, it is a general-purpose piece of tape.

### A small bet lost here too

From the previous story I had learned that "what breaks first is not the one nearest the
modification", so I wrote it as **this round's prediction in advance**: the first to break
will be a particular relative.
**Wrong again** — the worst break was precisely the one we set out to fix.
That is the **sixth consecutive time** I have misranked where the weakest point is.

### Why I still think this is a good outcome

- It happened **before anything was finalised for an outside reader**, and it was caught by
  a rule I had written three weeks earlier — whose words were "agreement and disagreement
  both count; disagreement forces a downgrade".
- The half that both models **agree** on is real: this molecule grips the target family
  very tightly, and even more tightly on the stronger model.
- It points the next step out clearly: **closing this interface needs a multi-point
  redesign, not one letter**, and the criterion has to carry both models from day one.

### One sentence to take away

> **The reason for changing a ruler must be independent of the answer.**
>
> I did not change the ruler because the result was bad; I changed it because **a sentence
> about the ruler** that I had written into the rules turned out, on measurement, to be
> wrong — and measuring it used only the control group, never the hypothesis.
>
> And the other half: **when the control is a sequence that will not form a shape, no score
> that counts "how well it formed" can serve as a noise scale.**

---

## Story 20: both programs can see the changes, and their rankings of which change is better are unrelated

### What I believed at the time

The design line of story 4 worked like this: we have a molecule that sticks to the target
but also to six look-alike relatives. So we found a few candidate "key letters" on the
interface, built **eight** letter-changed versions, scored them all with a folding
program, and **picked the best-scoring one**.

Only one version passed the full specification, and it became our candidate. That is how
the whole line was selected.

Story 19 said what happened next: looked at by a stronger program, that candidate **does
not qualify**.

Which leaves one question unanswered: **what about the versions that lost?** Perhaps the
stronger program likes one of them. So this batch settles that account — run the other
five versions through the full panel on the stronger program.
**Zero new design**: the sequences were copied from the files already run, not one letter
changed.

### Proving first that this check can fail

One extra step this time, which I think is the cheapest and most useful in the batch:
**re-run two of the cells with brand-new random seeds**.

If the stronger program gives a different answer every time, then its disagreement with
the previous program is only noise and the batch is not worth reading. Measured: the two
cells' means moved by **0.005** and **0.001**.
**It is very stable. So the disagreement with the previous program is real disagreement,
not jitter.**

The other nine gates were each knocked down once with synthetic data first, confirming that
every one of them really can reject.

### What actually happened

**Five versions, none qualifies.** Add the one from story 19, and the original version with
no letters changed —
**not one of the six candidates from that round of design passes on the stronger program.**

But what surprised me is not that (I predicted in advance that all five would fail, and
noted that the prediction carries little information). The real finding is **the shape of
the failure**:

- of the six relatives, one (`JUN`) passes easily in **all five** versions;
- four others (including the one we most wanted to fix) fail in **all five**;
- and the worst relative is the same one every time.

**That is: the failure is not "these versions were not changed well", it belongs to the
whole molecular scaffold.** Changing which letters makes no difference. It points the next
step out clearly — what needs changing is not one or two letters but the interface design.

### The number hardest to accept

I lined the two programs' views of these thirty margins up side by side:

**Correlation 0.025. The signs agree 30% of the time.**

Not "moderately correlated", not "same direction, different magnitude" — **unrelated**.

This has to be said carefully: **it does not mean the first program was wrong.** Both are
predictions, there is no experimental structure to arbitrate, and I cannot say which is
right.

But it does mean one thing: **the ranking we used to pick the candidate carries no
transferable information.** The previous round spent 99 cells of computation picking "the
best one", and in the second program's eyes the fewest violations belong to **the one that
round rejected**.

### A detail ironic enough that I have to write it down

Before this batch I computed, from the stronger program's own output, a map of which letter
can touch which relative. The map said that only **one position** on the whole molecule
leans towards the relatives rather than the target. So it should be the one most worth
changing. I wrote that as a prediction, committed it, and ran.

**The map was right about where it matters** — the two versions that touch that position
really are the two that changed the most.

**But the direction is exactly opposite**: changing that position **raised** binding to the
off-target relatives rather than lowering it (with extreme statistical certainty,
p = 2 × 10⁻²⁰).

The same map also made me bet wrong on something else: three positions "touch nobody"
(contact probability near zero), so I predicted that changing them would have no detectable
effect. **Wrong** — one of those versions changed noticeably in three cells.
The reason is not hard: those three positions carry charge, and removing them changes the
electrostatic environment of the whole helix, while the quantity "can this letter touch the
other side" **contains no electrostatic environment at all**.

### The half that was not touched

**All five** versions grip the target family firmly, including the one with four letters
changed at once, and on the stronger program they grip it more firmly than the natural
protein does.

**So the scope of the loss is clear**: what is rejected is **the ability to discriminate**,
not **the ability to bind**.
The next round does not start from zero; it starts from "a scaffold that binds firmly but
cannot yet tell partners apart".

### One sentence to take away

> **A ranking that survives a change of model is a signal; one that holds in a single model
> is that model's opinion.**
>
> And the only way to know which it is, is to **actually run another model**, not to ask
> yourself whether you believe it.
>
> Half a sentence more: **structural analysis can tell you which position matters; it
> cannot tell you which direction to change it in.**
> I learned both of these in this batch, from the same map.

---

## Story 21: the positions I spent three rounds changing were not on the battlefield

### What I believed at the time

What the molecule of story 4 has to do: **grip one family and not six look-alike
relatives.**

How do you know which letter to change? We did something that looks entirely reasonable:
use the folding program to compute, for every letter on the molecule, whether it can touch
that relative, and change the letter **most specific to the relative**. The top-ranked
letter scored 0.75.

Then we changed things for three rounds. Eight versions, six versions, five versions.
Stories 19 and 20 gave the result: not one qualifies.

### What actually happened

This batch asked a different question. **Not "which letter is most specific" but "which
stretch do the relatives actually touch".** Overlay the contact maps the two programs draw:

- positions **both programs agree** the relatives can touch: **28**, all in the first two
  thirds of the molecule;
- positions both agree only the target family touches: 3, at the tail;
- positions **the first program says are touched and the second says are not**: 4.

**None of the five positions we changed over three rounds is among those 28.**
Three of them fall exactly in the group where the two programs disagree, and the second
program says **the relatives' contact probability at those positions is 0.02 to 0.10** —
that is, essentially nothing.

In plain words: **we kept reinforcing a wall, and the wall is on the other side of the
building.**

That also explains something previously unexplained (the identical failure pattern in story
20): all five versions fail against the same four relatives **because all five changed
places the relatives cannot touch**, so as far as the relatives are concerned they are the
same molecule.

### And then the literature told me my ruler should not be used for this either

Before starting a new round of design I checked the literature, as the rules require. I
found a 2025 paper titled, in effect, "evaluating whether AlphaFold's predicted leucine
zipper constructs are valid". It tests exactly what I was doing:

- there is a homodimer (one protein pairing with itself) that **cannot form in a cell**,
  because the charges on the interface repel each other.
  **The program's confidence score for it is 94.6 out of 100.** The pair that really exists
  scores 97.7. **Almost indistinguishable.**
- the authors go further: they **deliberately** design a pair of peptides that cannot pair
  energetically (filling the interface with like charges), and the program still assembles
  them into a handsome coiled coil with confidence **96.6**, aligning to a real crystal
  structure within **0.98 Å**.
- the authors' own words: the program "**cannot distinguish**" which leucine zipper
  constructs can form in a cell from those that cannot.

**These scores recognise how well something folds, not whether two molecules are willing to
pair.** And I had been using it as the latter.

### Why "both programs agree" is not validation

The owner has just decided the criterion becomes **both programs must pass**. That is
stricter than one, so it is done. But one thing has to be written down: **both programs
agreeing is not independent validation.**

The two have similar architectures and similar training data. The chance of them being
wrong together is far higher than for two genuinely independent methods.
**Agreement may be one error counted twice.**

### So I added two things

**One: a ruler that does not come from a model.**
In the 1990s and 2000s people **measured on the bench** which two amino acids at the core
positions of a coiled coil stabilise each other and which repel, in kcal/mol. I found an
open-access review, and read that table out cell by cell with a tool to check it (the
primary paper is behind a paywall, so I did not use second-hand numbers).

That table told me two things: (1) the leverage of the core positions (a range of about
5.8) is **three times** that of the electrostatic positions I had been planning to change
(range 1.9); and (2) the new best combination falls **inside the region both models agree
on**. So the design was changed completely.

**Two: a deliberately broken control.**
I made a version that the measured table predicts will **destroy** binding to the target
(+4.6 kcal/mol, the top of the table's range). The rule was fixed in advance: **if the
program cannot even see that, then it has no resolution for the subtle design versions**
and its "passes" are all recorded as having no power; **if both programs cannot see it, the
whole analysis is void**, and this project will not use such programs to judge pairing
selectivity again.

### One sentence to take away

> **Before using a tool, feed it something whose answer you already know and see whether it
> answers.**
>
> It took me three rounds to do that, and this batch finally made it a gate.
>
> And half a sentence more: **"two tools agree" only means something when the two tools are
> genuinely independent.**
> Two models of similar architecture agreeing may be one error counted twice.

---

# Closing

## Story 22: the direction we defended for ten months had no enemy in it

### What I believed at the time

The hardest line in the specification for the molecule of story 4: **do not stick to the
six look-alike AP-1 relatives.**

That line governed everything from step 150 to step 301.
Every candidate molecule was scored on its margin against AP-1.
The three rounds of modification in stories 19, 20 and 21 were all for this one line.

The reason sounds solid: the binding faces of those six relatives look **almost identical**
to our target's. Looking identical means binding by mistake; that is common sense.

### What actually happened

This time we did not ask a program; we looked up **numbers measured in a laboratory**.

A 2013 paper paired human proteins of this class with each other and measured the real
binding strength, pair by pair. Split that table by family:

| Small Maf against | Pairs measured as binding |
|---|---|
| Its own family | **3 / 3** |
| The BACH family | **4 / 4** |
| NFE2-type partners | **8 / 8** |
| **The Jun family** | **0 / 4** |
| **The Fos family** | **0 / 3** |
| The large Maf family | **0 / 4** |

**Small Mafs and AP-1 have never paired.** Not one pair.

So the specification "do not stick to AP-1" was defending against **a risk that never
existed**.
(Confirmed again in the later exhaustive design: the best design is **strongly repulsive**
towards both the Jun and the Fos family. That line of the specification **costs nothing**.)

**So what is the cost that cannot be avoided?** That this face **carries several pairings
at once**. The small Maf's face normally pairs with three things: NFE2-type partners, the
BACH family, and other small Mafs.
Our molecule occupying that face takes all three apart **together**.
One of them — breaking the `MafG`–NRF2 pairing — is what the drug is for, but the other two
come **free with it**, in every cell type.
**That is not something a better design avoids; it is two sides of the same thing.**

### So why does something that looks identical not bind

That question has an answer, and the answer is small: **one position.**

Proteins of this class bind by two helices winding round each other, and the core of the
winding has a key position every few letters. Computing the measured energy position by
position (positive = unfavourable to binding):

| Small Maf against | Sum over the key positions | Decided by |
|---|---|---|
| NFE2-type partners | **−2.05** (favourable) | every position favourable |
| BACH | **−2.20** (favourable) | every position favourable |
| The Jun family | **+2.25** (unfavourable) | **one position alone gives +3.10** |
| The Fos family | **+3.95** (unfavourable) | **one position alone gives +4.60** |

At that position one side has asparagine (Asn) and the other an oily letter.
**Asn only gets along with Asn**, and strongly repels an oily letter.
The Jun family carries Asn at that position and small Mafs do not; small Mafs carry Asn at
another position and Fos does not.
**One or two positions are enough to flip the outcome, and every other position is
favourable to both.**

### This one finding knocked over three plans at once

**First, "change to a more accurate ruler" has no ruler to change to.**
We had meant to score candidate molecules with that measured table.
First we gave it a question with a known answer: the natural partner and the small Maf are
a strong pair (measured at 2.9 nM).
**This ruler scores that pair as "will not bind".** A ruler that fails a known answer
cannot be used for scoring, so we produced no candidate scores at all (the ruler in story
21 fell the same way).
And this ruler **cannot read any of the positions we changed** — sixteen versions, zero
read.

**Second, "attack a different face" cannot buy specificity.**
If specificity lives at those key positions, what about attacking another face?
The literature most often names a region called EHR. We measured it on the crystal
structure: large enough (0.64× the natural binding face), rigid enough (70% of its letters
in a helix), and contiguous.
**But it is not unique to small Mafs** — its similarity to the large Maf family is
**exactly the same** as the similarity among small Mafs themselves.
Attacking there drags the large Mafs in too.

**Third, "write the relatives into the objective function" works, but it drives the
partners away as well.**
We computed every possible combination (31,250 of them) exhaustively rather than
optimising. The best design pushes Jun away by **4.6×** the detectable scale — far more
than any margin we ever measured with a folding program (those were 0.01–0.2).
And it **incidentally** pushes NRF2 and BACH1 themselves away too — neither of which was in
the targets we gave it, so that is a benefit we did not ask for (our molecule sticking
directly to them would be another off-target).
The cost is elsewhere: it puts **four** Asn into the six key positions, and this ruler
**cannot see whether the whole thing is stable**, while a natural zipper uses only one.
Restrict it to one Asn and the margin falls to 2.6×, and the incidental benefit is gone.
**That trade-off curve is itself the result.**

### So how should the toxicity of this drug be described

Since it is a family binder, toxicity has to be counted by family. That part was done too:

- At the cell-line level: switching off any one of the three members leaves **93.5%** of
  cell lines unaffected.
  **But that does not mean switching off all three is survivable** — nobody in public data
  has switched off all three.
- Is there a window only tumours have? **No.**
  **93.25%** of cell lines express all three, in all thirty-four tissue types.
  So tumour specificity can only come from **how the drug is delivered**, not from the
  choice of target.
- At the mouse level: removing all three is **embryonic lethal**; two combined knockouts
  give multiple defects including low platelets. Both of those are copied from the original
  text word for word.
- A third statement, "removing only one is mild" — **we could not find a sentence to quote
  verbatim, so we do not write it.**

### One sentence to take away

**Check whether somebody has measured it before deciding which direction to defend.**
We changed the molecule over three rounds and wrote ten months of specification for a risk
that did not exist; and that 2013 table of measurements was there the whole time, an
afternoon's work to find.

## Story 23: I added a term to block the bad answer, and the score could not see it

### What I believed at the time

Story 22 ended with a sequence that scores very well on "does not stick to the relatives".
But it has a fault: it puts **4 asparagines (Asn)** into the six core positions, where a
natural zipper puts **only 1**.

Why? Because that ruler measures who prefers to pair with whom, and **does not measure
whether the chain can hold itself up**. Four Asn in the core may well not fold at all — and
the ruler cannot see that failure.

So I thought the fix was straightforward: **add stability to the score and the bad answer
will fall out by itself.**

### What actually happened

I went looking for the field's existing formula for this (called bCIPA) to copy its
coefficients.
That failed, and the reason is worth recording: the original authors state that "the size
of the coefficients depends on which scale you measure with", and I **could not find
verbatim values** for the helix-propensity table they used; another 2025 paper prints a
different set of coefficients, and **prints two formulas on the same page differing by
273.15** without saying which is right.

So instead: use three tables that I obtained verbatim, with the same units and the same
sign convention, add them directly, and examine the result against laboratory-measured Kd
values.

**The first result: the ruler did not improve, and one term made it worse.**
Core pairing alone discriminates at 0.807. Adding the electrostatic term drops it to 0.770;
adding helix propensity gives 0.770; fitting weights for all three with cross-validation
gives 0.812 — and the interval around the 0.812-against-0.807 difference **crosses 0**
after ten thousand resamples, so it counts as no improvement.

**The second result is the real lesson, and it is not experimental but algebraic.**

That design score is a **difference**: "score against the relatives" minus "score against
the target".
And "how stable this chain is by itself" is **the same number** for the relatives and for
the target.
The same number, subtracted, is zero.

**The term I added cancelled itself out in the subtraction.**

I computed all 31,250 designs: after adding the term, every score shifted by **the same
constant** (deviation down to 0.000000000000005, the floating-point limit), so **not one
rank moved**.

To be sure that "nothing moved" was really measured and not a zero written into the code, I
deliberately broke the formula (adding stability to one side only); the deviation jumped to
0.033 immediately and the ranking changed with it.
**The gate is alive.**

### Change the score and the answer changes at once

If a difference cancels it, then do not use a difference.
Ranking the same 31,250 by **the absolute score against the target**:

| Ranked by | Rank of the 4-Asn design | Top-ranked | How many Asn in the top one |
|---|---|---|---|
| The difference (the original) | 1st | the 4-Asn design | 4 |
| The absolute score | **3153rd** (of 31,250) | `IIVNLL` | **1** |

**One, exactly the number a natural zipper uses.**

### What was learned

1. **Before using a term to block a fault, ask whether that term cancels out in my
   formula.** This has nothing to do with magnitudes; it is algebra. A difference-type
   score is blind by construction to anything identical on both sides.
2. **"No change after adding it" has two completely different meanings**: either the term
   does not matter, or the formula cannot see it. The first is a scientific conclusion, the
   second a programming problem, and they must not be confused.
3. I made another mistake in the pre-registration of this step: one "prediction" had its
   answer **sitting in my own output file from three days earlier**. That is not a
   prediction, it is a lookup. So the rules gain a sentence: before submitting any
   prediction, ask whether the answer is already in some file.

(Details in section 2.65 of `REPORT_v3.md`, rows 225–230 of the honest record.)

## Story 24: the first two rulers measured well; the third called even gibberish good

### What I believed at the time

The design from story 23 is on the table. The owner's decision: **keep the old results as
they are, try this new one, and see whether it is better.** So I first had to answer: what
counts as better?

I registered three criteria in advance, none skippable:
(1) **orientation**: the two chains must sit parallel in the same direction (the old design
line was antiparallel in all 20 runs);
(2) **the interface**: the six positions I changed must actually fall on the contact
surface (the old design line scored **0%**);
(3) **can it hold itself up**: this chain must form a helix by itself.

### Method

Have two structure-prediction programs **written by different teams** compute 20 times
each, look only at the **shape** they produce, and **ignore the confidence scores the
programs give entirely** — because those scores have been measured before and are close to
guessing on real data.
And examine my own three rulers against **a real crystal structure** first: a ruler earns
the right to measure the unknown by measuring a known answer.

### Results

**The first two passed, and cleanly.** Six designs, two programs, 20 runs each —
**20/20 in the same orientation**, never reversed; the interface fraction is **1.000**
throughout, the same as the natural one. The control with its letters shuffled drops to
**0.000**. That is, these two rulers say "bad" to gibberish, so their "good" means
something.

**The third cannot answer.** The helix ruler gives **gibberish sequences** 0.931 and 1.000
— almost as high as the natural one. That means it says "this is a helix" whatever it is
fed. A ruler that calls gibberish good is no evidence when it calls my design good.

So by the rule I wrote in advance (all three or it does not count as better),
**it cannot yet be said that the new line is better than the old.** Not because it failed,
but because **the third question has no ruler to measure it with**.

### What was learned

1. **Of three criteria, the cheapest passes first, and the most expensive is the
   bottleneck.** Geometry can be measured on a computer; folding needs a wet-lab
   experiment, or a new ruler that has not been calibrated. The benefit of writing all
   three down in advance is that where it is stuck is now obvious, rather than two passes
   being used to imply the third.
2. **A ruler must first prove that it says "bad" to gibberish.** That matters more than its
   saying "good" to the right answer — the latter can be achieved by saying good to
   everything.
3. **A control with the same name is not the same control.** I wrote into the rules that
   "the orientation readout is blind to gibberish", based on a measurement three days
   earlier; but that measurement was of **a different molecule** (the 90-letter one), and
   the two controls merely shared a name. The 40-letter gibberish measured this time is in
   fact **reversed**.
4. **"The scheduler says success" and "the result file exists" are two different things.**
   This job computed for 98 minutes and then crashed on the last line, writing the file,
   because of an encoding setting — and the scheduler recorded it as "stopped by a gate, a
   legitimate result". Everything computed was still there and recomputing that last step
   took 1.8 seconds — but had I only looked at the scheduler's status, I would have
   believed the step was done.

(Details in section 2.66 of `REPORT_v3.md`, rows 231–235 of the honest record.)

## What the twenty stories of part two have in common

**All** of them were caught by the same three things:

1. **The rules were written first** — written to a file and committed, unchangeable
   afterwards. That turns "I thought so all along" into **a prediction that can be
   scored**.
2. **The control was built first** — above all the kind that has no difference in it by
   construction. It voided several analyses in this project, and every one of those was a
   saving.
3. **A threshold has to be able to fail** — a check that cannot fail is the same as no
   check, and worse, because it gives you the feeling of having checked.

Without those three, every mistake above would have become a beautiful-looking finding.
At least four of them had numbers good enough **that I would have believed them myself**,
and in story 18 the direction of the error happened to make the conclusion **support me
more than the truth did**.

**Story 19 adds another layer**: that was not somebody else's error and not a tool's error
— it was a rule I wrote three weeks earlier rejecting my own molecule before anything went
out. A rule is only a rule when it can bite its author.

**The four stories 15–18 add a layer of their own**: they are not "I computed the science
wrongly" but "**I judged the tools and the environment wrongly**" — a driver, a memory
ledger, the silent behaviour of an external tool.
That class of error is especially hard to catch, because **it raises no error**: a program
that never started, an idle machine, merged data — in the record they all look like a
normal state.

**And one observation across the stories**:
my **directions** were mostly right and my **magnitudes** almost always wrong — and on the
data side I always **underestimated** (predicted 4–10× for the offset strength, measured
17.9; predicted 65–95% explainable by technical factors, measured 96.7%), while on my own
design side I always **overestimated** (predicted 4–6 would pass, 1 did).

## The four lines side by side

| | What it set out to ask | What it got |
|---|---|---|
| 1 | Is this offset only in our data? | It is general, and it contaminates the most-quoted output |
| 2 | Does becoming cancer narrow a cell's identity? | **No** — that phenomenon is a product of a computer model failing |
| 3 | Can a missing spare become a therapeutic window? | Yes, but as **an indicator at the level of a single tumour**, not a property of a lineage |
| 4 | Can a molecule be designed that does not stick to the wrong relatives? | **The question itself was wrong** — measurement says those "wrong relatives" (AP-1) never bind anyway; the hard part is not sticking to its own partners (story 22). After switching to a natural scaffold, **the two geometric criteria pass and the folding one has no ruler** (story 24) |

Three of the four lines have as their main contribution **the overturning of a
plausible-sounding claim**, including ones we wrote ourselves.

That is not failure. In this field, knowing which method will fool you is often worth more
than one more finding — because a wrong method **keeps** producing wrong findings, while a
known trap only catches you once.

## What this document does not contain

- It does **not** show that any published paper's conclusion changes because of this. That
  needs each paper recomputed, and this project has not done it.
- The candidate molecule of story 4 has **no experimental validation** and no support from
  a second model. It is "a computational candidate that passed an existing specification",
  not a drug.
- The indicator of story 3 has **no patient-level validation** — that needs patient data
  with treatment response, which does not exist publicly today.
- The diagnosis of story 2 **was not predicted in advance**; it came after seeing the data,
  and the public data is used up, so it cannot be confirmed on data not yet seen.

The complete row-by-row record (251 rows today, of which 51 are conclusions retracted or
corrected by the author) is in section 6 of `REPORT_v3.md`.
