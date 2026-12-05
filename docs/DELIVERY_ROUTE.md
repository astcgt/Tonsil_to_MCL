> **繁體中文版：[DELIVERY_ROUTE.zh.md](DELIVERY_ROUTE.zh.md)**

# Delivery route: getting a 90-residue designed protein into the nucleus of an MCL cell

> Written 2026-11-30 on the project owner's instruction: "delivery route: literature plus a
> decision document, no computation needed, start whenever."
> **This is a decision document, not a scientific conclusion**, so it has no
> pre-registration; but every statement carries an evidence level, and **an intuition that
> the literature contradicts has a section of its own** (section 5).
> No result in this project has been validated by experiment, and this document is no
> exception.

**Evidence levels**: `[literature]` published and checkable; `[measured here]` this
repository holds the output file; `[inference]` follows from the first two but has not been
tested; `[unknown]` could not be found, and says so.

---

## 1. The conclusion, first

**Recommended main route: recombinant protein with lipid-mediated intracellular delivery**,
because it is the **only route with a precedent for a target inside the nucleus**
`[literature]`.
**Recommended fallback: mRNA–LNP**, because it is the most clinically mature, and steps 315
and 318 of this project are already building its prerequisites (codon usage table, UTRs).

**Three problems have to be solved first, and two of them are of our own making**:

1. **Self-ubiquitination eats the dose** `[literature]`. Our binder is **10.0%** lysine
   (9/90), **1.7×** the human protein average of 5.8% `[measured here]`; with an NLS
   attached (`PKKKRKV`, 4 lysines in 7 residues) the whole construct is 8.1–8.6%.
   The answer in the literature is to change the lysines that are easily self-ubiquitinated
   into arginines (K→R) `[literature]`, but **the lysines of the NLS are the reason it is
   an NLS**, and changing them stops it entering the nucleus. That is a real conflict; see
   section 4.
2. **Endosomal escape is the first gate** `[literature]`, and it depends on size and
   charge; we grew the molecule from 90 residues to 322–347 residues once the E3 module was
   attached `[measured here]`, which is the wrong direction `[inference]`.
3. **No B-cell targeting ligand is available off the shelf** `[literature]`; see section 5.

---

## 2. Four candidate routes

| Route | Closest precedent | Fit for us | Main risk |
|---|---|---|---|
| **A Recombinant protein with lipid delivery** | A recombinant bioPROTAC delivered into HeLa in a lipid formulation degrades targets **inside the nucleus** (MIS12, TRF1) `[literature]` | **Highest** — same modality, same compartment, and that study states explicitly that the format works in mitochondria, **the nucleus**, the cytosol and at membranes | Endosomal escape; self-ubiquitination limits accumulation in vivo to below a therapeutic dose (raised by the authors themselves) `[literature]` |
| **B mRNA–LNP** | LNP–mRNA is already a clinical modality; CD19-related mRNA–LNP work is mostly "mRNA encoding an anti-CD19 antibody" or "making a CAR", not "using CD19 to steer a drug into B cells" `[literature]` | High on maturity, but it adds transcription → translation → folding before anything acts `[literature]` | Passive distribution goes mostly to the liver; no off-the-shelf B-cell targeting (section 5); expression level cannot be controlled |
| **C Cell-penetrating peptide (CPP) conjugate** | A CPP delivers a bioPROTAC that degrades **BCL11A**, a transcription factor `[literature]` | **Biologically the closest to us** — that target is a transcription factor too | CPPs have poor cell selectivity; endosomal escape is inefficient |
| **D Viral vector / ex vivo engineering** | Anti-CD19 CAR mRNA–LNP making CAR-NK cells is **ex vivo** cell engineering `[literature]` | Low | B cells are not a good host for AAV `[unknown: no quantitative data found]`; an ex vivo route does not solve "get it into the patient's B cells" |

**Electroporation and microinjection skip endosomal escape, but their yield is low, they
are cytotoxic, and they do not translate to the clinic** `[literature]`.
So they can be tools for mechanism work in vitro, not a route.

---

## 3. Three constraints specific to this project

**(a) The dependency belongs to the B-lymphoid lineage, not to MCL** (section 2.3: of the
18 cell lines that depend on `SLC7A11`, 12 are lymphoid and all are B-cell tumours;
OR 26.6, empirical p = 0.021) `[measured here]`.
For delivery this is **bad news and good news at once**:
bad, because normal B cells are affected too, so the route must be able to separate tumour
from normal, or accept B-cell depletion as a side effect that the clinic already accepts
(anti-CD20 therapy works this way) `[inference]`;
good, because the target cell type is unambiguous and no tumour-specific receptor is
needed.

**(Added 2026-12-03, step 340) This constraint is now harder: at the target level there is
definitively no tumour-specific window.**
The three small MAFs are co-expressed in **93.25%** of DepMap cell lines, and in **all 34
lineages** (`results/340_family_positioning.json`) `[measured here]`.
So D-020 (prefer tumour specificity) **cannot be satisfied at the target level**; the whole
question falls to the delivery layer — either separate tumour from normal, or accept B-cell
depletion.
The same step also moved the toxicity scope to the family level: by measured pairings, what
is affected is the three small MAFs themselves, the BACH family and the NFE2-type partners;
Jun, Fos and the large MAFs do not pair with them in the first place (section 2.62)
`[measured here]`.
In mice, knocking out all three small MAFs is embryonic lethal (PMID 22158967)
`[literature]`.

**(b) The designed molecule binds antiparallel** (section 2.43, with the ruler calibrated
against the co-crystal in step 316) `[measured here]`. This has nothing to do with
delivery, but it has everything to do with **the geometry of the fusion construct**:
whether the orientation changes once a 213–238-residue E3 module is attached has not been
measured (step 314 does not measure orientation) `[unknown]`.

**(c) Acting inside the nucleus is necessary, not a bonus.** The target MafG reads MARE
elements in the nucleus. So an NLS is not an optional extra — section 2.35 measured that
the NLS must be attached at the **C terminus**, because at the N terminus it destroys
binding `[measured here]`. And that pushes us into the conflict in section 4.

---

## 4. A real design conflict: the lysines of the NLS against self-ubiquitination

| Fact | Source |
|---|---|
| A bioPROTAC self-ubiquitinates and destroys itself in the cytosol, which the authors believe limits accumulation in vivo to below a therapeutic dose | `[literature]` |
| The answer is to find the lysines that are easily self-ubiquitinated and change them to arginine (K→R); other work simply removes several lysines from a monobody | `[literature]` |
| A catalytically dead mutant (C337A) abolishes self-targeting completely, which proves the self-ubiquitination really comes from its own E3 activity | `[literature]` |
| But other work finds **no** clear correlation between structural stability and self-degradation, and argues that the E2 interaction and the ubiquitination mechanism matter more | `[literature]` |
| Our binder is 10.0% lysine (positions 11, 17, 18, 28, 38, 42, 45, 55, 62), 1.7× the human average | `[measured here]` |
| The classic NLS `PKKKRKV` has 4 lysines in 7 residues — and those lysines are exactly why importin recognises it | `[literature]` |

**The conflict**: K→R editing runs straight into what the NLS needs to work. Three possible
ways out, **none of them tested**:

1. **Edit only the lysines of the binder and the E3 module, and leave the NLS alone**
   `[inference]`. This needs to know which lysines are surface-exposed and
   non-structural — we have an AF3 model and can pick them from solvent accessibility, with
   no new computation. **This is the next step I recommend.**
2. **Use an NLS that does not depend on lysine.** A PY-NLS (such as the M9 sequence of
   hnRNP A1) goes through the importin-β2 pathway, and its sequence signature is not a
   basic cluster `[literature: not confirmed in this round of checking, marked as to be
   checked]`. If it holds it would resolve the conflict at the same time. **But it must be
   checked first and must not be treated as known.**
3. **Accept lower accumulation in vivo** and compensate with a higher delivered dose or a
   longer schedule `[inference]`. This is the weakest option, because the authors' concern
   is precisely that accumulation does not reach a therapeutic dose.

---

## 5. An intuition the literature rejects (written down so it is not used as a design reason again)

**My intuition**: since the dependency is B-lymphoid, use anti-CD19 as the targeting ligand
of the LNP and turn "all B cells" from a liability into a clear targeting advantage.

**The literature says no, or at least not off the shelf**: a 2025 antibody-capture LNP
system measured in human PBMCs that **CD19⁺ B cells neither bind nor express either the
unmodified or the targeted LNP**, because the surface lacks the receptor; the targeting
route of that study is not CD19 `[literature]`.
In published "CD19 + mRNA–LNP" work, CD19 is almost always **what the payload encodes**
(mRNA encoding an anti-CD19 antibody) or **the target of ex vivo cell engineering**, not a
ligand that steers a drug to B cells `[literature]`.

**Alternative candidates**: other proposed targets on B cells include **CD79a/b, BAFF-R and
BCMA**, as well as the natural route by which a B cell takes up antigen through its BCR
`[literature]`.
But I **could not find a single 2025 review that establishes any receptor as the standard
route for LNP uptake by B lymphocytes** `[unknown]`. So the position today is: **B-cell
targeting is an open problem on this route, not an existing solution that can be cited.**

This section exists for the same reason as the lesson in section 2.16: **treating an
untested mechanism as a design reason is a mistake this project has already made.**

---

## 6. Decisions the project owner has to make

1. **Main route A (recombinant protein with lipid) or B (mRNA–LNP)?**
   Engineering recommends **A as the main route and B as the fallback**, because A has a
   precedent for a nuclear target and B does not; but if clinical maturity and the existing
   preparatory work (315 and 318 are already running) weigh more, B is reasonable too.
2. **Is B-cell depletion an acceptable side effect?** (Anti-CD20 therapy is accepted in the
   clinic.) This decides whether to keep looking for a tumour-specific separation.
3. **Should we spend the zero-computation effort on a surface-lysine inventory** (use the
   existing AF3 model to compute solvent accessibility and pick the positions that can take
   K→R)? Engineering recommends it — it is the only way out of the section 4 conflict that
   needs no new data.
4. **Should the PY-NLS line be checked?** It needs a literature check of the sequence
   requirements of M9 / PY-NLS; it is marked "to be checked" today and must not be treated
   as known.

---

## 7. Sources

- Lipid-mediated delivery of a recombinant bioPROTAC, nuclear targets, self-ubiquitination
  limiting the dose, catalytically dead mutant abolishing self-targeting:
  [Nature Communications 2024](https://www.nature.com/articles/s41467-024-50235-x)
  ([PMC version](https://pmc.ncbi.nlm.nih.gov/articles/PMC11237011/))
- The barriers to intracellular protein delivery, and the limits of electroporation and
  microinjection: [BME Frontiers review](https://spj.science.org/doi/10.34133/bmef.0035)
- bioPROTACs as tools to modulate intracellular targets (including PCNA), with NLS/NES as
  design options: [PNAS](https://www.pnas.org/doi/pdf/10.1073/pnas.1920251117)
- Review of biologic degraders (including removing monobody lysines to avoid
  self-ubiquitination): [PMC9742328](https://pmc.ncbi.nlm.nih.gov/articles/PMC9742328/)
- The K→R strategy (stability optimisation of an anti-RAS bioPROTAC):
  [Drexel thesis](https://researchdiscovery.drexel.edu/esploro/outputs/graduate/Optimizing-stability-of-engineered-anti-RAS-bioPROTAC/991022058734404721)
- No clear correlation between structural stability and self-degradation (CHIP-type
  bioPROTAC):
  [Plückthun lab](https://plueckthun.bioc.uzh.ch/wp-content/uploads/Publications/APpub0549.pdf)
- A chimeric E2 ubiquitin-conjugating enzyme for targeted degradation (the choice of
  binding domain affects self-clearance):
  [Communications Biology 2024](https://www.nature.com/articles/s42003-024-06803-4)
- In vivo delivery with antibody-capture LNPs, including the observation that CD19⁺ B cells
  neither bind nor express:
  [Nature Nanotechnology 2025](https://www.nature.com/articles/s41565-025-01954-9)
- CD19-directed mRNA–LNP in an autoimmune model (mRNA encodes the antibody; CD19 is not the
  targeting ligand):
  [Advanced Science 2025](https://advanced.onlinelibrary.wiley.com/doi/10.1002/advs.202501628)
- Anti-CD19 CAR mRNA–LNP making CAR-NK cells (ex vivo):
  [PubMed 41422708](https://pubmed.ncbi.nlm.nih.gov/41422708/)
- Ligand and receptor choice for targeted LNPs (organ and cell level):
  [Nanoscale Horizons 2025](https://pubs.rsc.org/en/content/articlehtml/2025/nh/d5nh00351b),
  [Journal of Controlled Release 2024 (leukocyte targeting)](https://dan-peer.tau.ac.il/wp-content/uploads/2024/10/Dana-JCR-2024.pdf)
- List of B-cell targets (CD79, BAFF-R, BCMA, BCR uptake route):
  [PMC8678319](https://pmc.ncbi.nlm.nih.gov/articles/PMC8678319)

---

## 8. Addendum (2026-11-30, late): three checks after the owner's ruling

### 8.1 D-022 checked: PY-NLS is not the way out, and the reason is shuttling rather than lysine

| What was found | Level |
|---|---|
| The PY-NLS consensus is `R/K/H-X(2–5)-P-Y`; the basic position **accepts R or H and need not be K** | `[literature]` |
| The M9 of hnRNP A1 (residues 320–357 of UniProt P09651) uses arginine at the consensus position (`R-SSG-PY`), and the other required motif, `SNF` / `FGPM`, is hydrophobic | `[literature]` + `[measured here]` |
| M9 is 2/38 = 5.3% lysine (human average 5.8%) against 4/7 = 57.1% for `PKKKRKV`, and neither of its two lysines lies in a required motif | `[measured here]` |
| **M9 is a bidirectional shuttling signal**: the literature titles it a "nucleocytoplasmic shuttling sequence", and one study states plainly that its import and export activities cannot be separated | `[literature]` |
| Is there a published demonstration of a lysine-free PY-NLS in use? | `[unknown]`, none found |

**Conclusion: not adopted as the main option.** We need the binder to **stay in** the
nucleus, and export activity is harmful.
M9 is also 38 residues against 7, which would add another 31 residues to the construct,
while endosomal escape is the first gate of route A.
**Way out 2 of section 4 therefore narrows to "a documented fallback that carries a
shuttling risk".**

### 8.2 D-021 done: eight K→R positions, and two scaffolds give the same set

`K11` / `K17` / `K28` / `K38` / `K42` / `K45` / `K55` / `K62` (step 320, section 2.49 of the
report).
`K18` is rejected by both, because it lies on the MAFG interface. **So way out 1 of
section 4 now has a concrete list.**
A limit found along the way: the SPOP module of `S1_SPOP` has a mean pLDDT of only 38.4, so
**the module side cannot give an answer** (the RNF4 version has 3); see row 167 of the
report.

### 8.3 The UTRs of route B: the 5′ end is narrowed down, the 3′ end is still open

- **The 5′UTR source sequence is settled** `[measured here]`: the α-globin 5′UTR is 37 nt,
  and the two sequences pulled from GENCODE for **HBA1 and HBA2 are identical word for
  word** (compared directly), which agrees with the literature.
  The `hAg-Kozak` element of the clinical product spans 53 nt, that is, these 37 nt plus
  about 16 nt of Kozak context. **Only that extension is missing.**
- **The 3′UTR has not been obtained, and the secondary sources contradict each other**
  `[literature]`: a review gives an AES fragment of 136 nt plus an mtRNR1 fragment of
  139 nt (275 nt together, with two C→U modifications in the AES part), while a regulatory
  document writes the combined element as 295 nt — and that document is for **a different
  product** (the BA.4/BA.5 variant version).
  The GenBank entry cited as the plasmid reference, `OR134577.1`, **does not annotate these
  UTR elements** in its feature table (fetched and confirmed).
  **The real boundaries need the sequence table of the original construct, or EMA / FDA
  documents for the original product.**
- **Still not possible**: whether secondary structure at the 5′ end blocks translation
  initiation — ViennaRNA is not installed on this machine, and installing third-party tools
  needs agreement first under section 6 of the project's working rules.
