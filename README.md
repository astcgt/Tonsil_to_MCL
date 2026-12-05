# Tonsil → MCL

**Differentiation-matched regulatory rewiring in mantle cell lymphoma, and protein-level drug design against the hub.**

從扁桃體正常 B 細胞分化出發，找出被套細胞淋巴瘤打開的調控迴路，再對迴路樞紐設計蛋白質藥物。

<p align="center">
  <a href="#english">English</a> &nbsp;·&nbsp;
  <a href="#中文">中文</a> &nbsp;·&nbsp;
  <a href="https://huggingface.co/ast-atp/Tonsil_to_MCL">Data and structures</a> &nbsp;·&nbsp;
  <a href="#data-sources--資料來源">Data sources / 資料來源</a> &nbsp;·&nbsp;
  <a href="#ethics--data-use--倫理與資料使用">Ethics / 倫理</a>
</p>

## Read the report — one click / 一鍵閱讀

| | |
|---|---|
| **Report as a PDF — opens inside GitHub, nothing to install** | **[`FINAL_REPORT.pdf`](FINAL_REPORT.pdf)** |
| **Report (English), five A4 pages** | **https://raw.githack.com/astcgt/Tonsil_to_MCL/main/FINAL_REPORT.html** |
| **報告（中文），五頁 A4** | **https://raw.githack.com/astcgt/Tonsil_to_MCL/main/FINAL_REPORT.zh.html** |
| Both, with a front page / 兩份的入口頁 | https://raw.githack.com/astcgt/Tonsil_to_MCL/main/index.html |
| All 25 figures, interactive / 25 張互動圖表 | https://raw.githack.com/astcgt/Tonsil_to_MCL/main/results/showcase.html |
| **The notebook that compiles the results and the figures** / **編譯結果與圖表的 notebook** | **[`notebooks/compile_report.ipynb`](notebooks/compile_report.ipynb)** |
| **The script that downloads the data** / **下載資料的腳本** | **[`scripts/00_download.sh`](scripts/00_download.sh)** |

The links open in a browser and need nothing installed. **GitHub itself shows an `.html` file as
source code rather than rendering it**, which is why the links above go through a service that
serves the very same file from this repository with the right content type.
The PDF is the shortest route for a reader who wants to annotate or print: GitHub shows a `.pdf`
in the browser, so it is one click from this page. It is rendered from `FINAL_REPORT.html` by
`scripts/114_render_check.py --keep`, the same Chromium that checks the page count, so it is the
same five pages. The Chinese version has no PDF here, because this machine carries no CJK font and
would render every character as an empty box; open the Chinese link and press Ctrl+P (⌘P) →
*Save as PDF* instead, which uses the fonts on your own machine.
Each file is self-contained — no external images, fonts or scripts — so downloading it and opening
it offline works just as well.

上面的連結用瀏覽器打開即可，不必安裝任何東西。**GitHub 會把 `.html` 當原始碼顯示、不會渲染**，
所以這些連結改走一個會用正確 content type 送出同一個檔案的服務。
要批改標註或列印，PDF 最省事：GitHub 會直接在瀏覽器裡顯示 `.pdf`，從這一頁點一下就看得到。
它由 `scripts/114_render_check.py --keep` 用檢查頁數的同一個 Chromium 從 `FINAL_REPORT.html` 轉出，
所以就是同樣那五頁。**中文版這裡沒有 PDF**：這台機器沒有安裝任何中日韓字型，轉出來每個字都是空框；
中文要 PDF 請開中文連結按 Ctrl+P（⌘P）→「另存為 PDF」，用你自己電腦上的字型。
每個檔案都是單一自足檔案（不依賴外部圖檔、字型或腳本），下載後離線開也一樣。

**Submission / 繳交** — the submitted report is **[`FINAL_REPORT.html`](FINAL_REPORT.html)**;
the repository is the other half of it, because every number in the report resolves to a result
file here and the build refuses to run if one does not.
繳交的報告是 **[`FINAL_REPORT.html`](FINAL_REPORT.html)**，倉庫是繳交的另一半：
報告裡每一個數字都指得到這裡的結果檔，指不到就建不出報告。

<p align="center">
  <img src="results/figs/mafg_rotation.gif" width="240"
       alt="One turn of the MafG dimer on its DNA site. The orange partner is NRF2 from crystal structure 7X5E; the green one is the designed 90-residue binder, superposed on the same MafG chain.">
</p>
<p align="center"><sub>
MafG (blue) on its DNA site (grey, with the TGACTCA core in green), first with its
natural partner NRF2 from crystal structure 7X5E (orange), then with the designed 90-residue binder
(green), superposed on the same MafG chain.<br>
MafG（藍）坐在 DNA 位點上（灰，TGACTCA 核心為綠），先是晶體結構裡的天然夥伴
NRF2（橘），再換成我設計的 90 胺基酸結合劑（綠）。
</sub></p>

---

<a name="english"></a>
## English

### The question

Almost every study asks how mantle cell lymphoma (MCL) differs from a normal B cell.
MCL cells look like early B cells, so that comparison mostly measures development, not cancer.

This project asks a different question: **how does an MCL cell differ from the normal B cell at the same stage of development?**

### The method

```
1. Build a reference of normal B-cell development
   46,216 tonsil B cells · 46 of 48 annotated states · RNA and chromatin in the same nucleus

2. Give each tumour cell a soft position on those 46 states
   The model then predicts what a normal cell at that position would express

3. Subtract the prediction from the measurement
   What remains is the part that development cannot explain

4. Rebuild the control network from RNA and chromatin together
   Compare the tumour network with the normal network

5. Test with external models, then design a drug
```

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="results/figs/overview.dark.svg">
    <img src="results/figs/overview.light.svg" width="880" alt="Four-panel study design. a, one nucleus gives both RNA and open chromatin. b, each tumour cell is matched to a normal state at the same stage of development. c, what remains points at TGACTCA and five new elements at SLC7A11. d, the protein that reads the site, with its natural partner and with a designed binder.">
  </picture>
</p>
<p align="center"><sub><b>Fig. 1 — What the study measures and what it builds.</b> <b>a</b>, Both readouts come from the same nucleus. <b>b</b>, Each tumour cell is compared with the normal state at its own stage of development. <b>c</b>, What remains is a seven-letter site and five new elements at <code>SLC7A11</code>. <b>d</b>, The protein that reads the site, drawn from real coordinates.</sub></p>

### Results

The strongest remaining signal is not a known cancer gene. It is a seven-letter piece of DNA,
**TGACTCA**, the landing site for the AP-1 and small Maf protein families.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="results/figs/motif.dark.svg">
    <img src="results/figs/motif.light.svg" width="720" alt="Sequence logos for AP-1 and small Maf from JASPAR 2024, and the same TGACTCA core in the DNA of crystal structure 7X5E.">
  </picture>
</p>
<p align="center"><sub><b>Fig. 2 — The seven-letter site.</b> Information-content logos for the two families (JASPAR 2024), and the same core in the DNA of crystal structure 7X5E.</sub></p>

| Finding | Evidence |
|---|---|
| MCL opens TGACTCA sites genome-wide | AP-1 enriched 1.28–1.42×, BACH1 1.38× on the same 285 peaks as FOS::JUNB — one observation, not two (background matched for length and GC) |
| B-cell identity factors lose their sites | POU family 0.70–0.85× |
| `SLC7A11` gains new elements absent from normal cells | Five candidates; **three open in both patients**, two only in M102. Expected expression 0.001, measured 0.206 |
| The residual survives three independent re-derivations — and the fourth method is measuring something else | Scored on each method's **own tumour-cell term**, three of the four place `SLC7A11` in the top 180 of 4,012 genes at **every one of 11 seeds** (A #176, B #22–104, D #22–106), at 4–9× that method's own noise floor. ContrastiveVI does not detect it at all (1.32× its floor, 0.92× on held-out seeds) because its score is the sign-flipped non-tumour residual (ρ = 0.967 against it, −0.012 against its own tumour term) — and that non-tumour comparator is 819 cells, 790 of them (96.5%) from a single donor. The tell: ContrastiveVI ranks `CCND1`, the t(11;14) product that defines the disease, **in the bottom 50 of 4,012 on its own tumour term at all 11 seeds** (last of all at three of them), and #2 once the subtraction is applied. Declared on seeds 0–4, confirmed on 6 seeds never looked at |
| Swapping the non-tumour comparator to the other donor does not change the published method's direction | The comparator is numerically **one donor**: replacing it with M413 alone (790 of the 819 cells) reproduces the pooled gene ranking at ρ = 0.995–0.999 for all four methods, while the two donors agree with each other at only ρ = 0.19–0.57. Swapped to the other donor (M102, **29 cells**), the published arithmetic method moves `SLC7A11` from 8.81× to 5.11× its noise floor — both strongly positive — and that donor difference is **1.15 standard errors**, i.e. inside sampling noise (the positive controls sit at 1.53 and 1.73). The generative methods report 5–10 SE and one of them flips sign, but their standard errors are model-smoothed (±0.0015 from 790 cells, ±0.0218 from 29), so that significance is an artefact of reporting the model's confidence rather than the data's. **2 donors remains the governing limit** — this says the direction survives the swap at the data's own resolution, not that the claim has been validated on two independent donors |
| The pathway is a real dependency module | The five genes' CRISPR profiles across 1,178 lines correlate at r = 0.278 against 0.001 for random five-gene sets (empirical p < 0.0005) |
| …and that module is **B-lymphoid-restricted** | Of the 18 lines that depend on `SLC7A11`, **12 are lymphoid and every one of those is a B-cell malignancy** (OR 26.6; empirical p = 0.021 against rate-matched genes). `GCLC` OR 65.8, `AIFM2` 74.8, `GCLM` 47.9 |
| The pathway is not mutated | 1.10× background in non-coding regions; **0** non-synonymous coding mutations in 21 pathway genes (one synonymous `BACH2` variant), against **50** in known drivers (same pipeline) |

The pathway runs in one line: cystine enters the cell → the cell builds glutathione → glutathione plus FSP1 blocks ferroptosis.

Two qualifications apply. Only the input end is raised in the residual (`SLC7A11` +0.205,
`SLC3A2` +0.178); `GCLC`, `GCLM` and `FSP1` sit slightly below the differentiation-matched
expectation, and their evidence is CRISPR dependency rather than expression. The dependency is also
lymphoid-selective rather than MCL-selective: MCL sits inside a B-cell-wide pattern.

### Where this sits in the literature

Ferroptosis resistance in MCL is an active and recent field: 8 papers, 6 of them since 2024, covering
BTK-inhibitor resistance, PI3Kδ-inhibitor resistance and iron-metabolism addiction. One of them
(*Biologics* 2024) is a mechanistic study of `xCT` in MCL by name.

Every one of those papers starts from the tumour, and none asks what the differentiation-matched
normal B cell would be doing. I reached the same axis from the opposite direction, and the parts
that are new lie in that direction: the `SLC7A11` elements, the lineage restriction, and the
four-method consensus. Counts for the individual genes, reproducible with
`scripts/51_novelty_screen.py` (re-run 2026-11-27): `"system xc−" + MCL` = 0; `MAFG` 0; `SLC3A2` 0;
`AIFM2/FSP1` 0; `SLC7A11` 1; `disulfidptosis` 0. A count of 0 at abstract level is not the same as
unexplored biology: the NRF2 antioxidant axis was studied in MCL patients as early as 2011.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="results/figs/locus_slc7a11.dark.svg">
    <img src="results/figs/locus_slc7a11.light.svg" width="740" alt="The SLC7A11 locus over 270 kb: the gene model, every chromatin peak in normal and in tumour cells, and an arc per new element carrying its distance-matched contact rank.">
  </picture>
</p>
<p align="center"><sub><b>Fig. 3 — The <code>SLC7A11</code> locus.</b> Every peak the pipeline calls in a 270 kb window, in normal and in tumour cells. The five new elements are blue. Each arc carries that element's contact rank against all position pairs at the same distance, as the median of six B-cell lines.</sub></p>

### External validation

All of the above comes from the same two patients, which is a weakness. I ran three tests with
AlphaGenome 2, which is trained on normal tissue only. One failed and two succeeded, and all three
are reported below.

| Test | Result |
|---|---|
| Baseline accessibility of the new elements | **Failed and retracted.** A peak-width artefact: width correlates with prediction at +0.74 and the new elements are 3.5× wider. With a width-matched control the effect reverses (0.55×, p = 0.57) |
| Saturation mutagenesis of the MARE site | **MAFG promoter confirmed.** Breaking the site changes predicted `MAFG` expression 3.1× more than neighbouring bases (Bonferroni p ≈ 1×10⁻⁴). The positive control `HMOX1` works and is selective: only 1 of 3 TGACTCA copies scores |
| Cell-state conditioning (the same cells) | **SLC7A11 elements confirmed, in two patients.** Same DNA, only the cell state changes, so width and composition cancel exactly. Elements open ~2× under the tumour state against ~1.2× for non-rewired peaks in the same window (p = 7.9×10⁻⁴ and 1.9×10⁻⁵) |

### Drug design

The AP-1 and BACH1 families are redundant, but they all need the same partner at the site: **MafG**.
That is a statement about sequence and structure, and it holds. Whether it makes MafG druggable is a
separate question, and that has not been demonstrated. I report the design together with the two findings that undercut it, because both are informative.

Evolutionary constraint (a protein language model) and the crystal interface converge on the same residues — two completely different kinds of evidence (`MAFG` p = 8.3×10⁻¹¹). Those positions also leave little room to escape: the interface accepts 10.5% of substitutions against 42.4% for the whole protein.

> **Caveat 1 — no genetic dependency.** Across 1,178 DepMap lines, knocking out `MAFG` does almost
> nothing (median gene effect −0.157; 2.5% of lines dependent). The three MCL lines are 0 / 3
> dependent and sit slightly *above* average (z = +0.36). `MAFG` shows **no** lymphoid enrichment
> (OR 0.86, empirical p = 0.55) while every downstream gene does, and its top co-dependencies
> (MCRIP1, SECTM1, ASPSCR1) have nothing to do with NRF2 or ferroptosis. Paralogue redundancy is
> the likely reason: lines expressing more `MAFK` depend less on `MAFG` (ρ = +0.094, p = 0.0019).
> A single knockout cannot test a molecule that blocks the shared interface of all three — but
> that remains an untested hypothesis, not a result.
>
> Step 340 re-measured the buffer with the two paralogues added as capacity rather than as logs
> (ρ = +0.0780, empirical *p* = 0.0360 against 500 expression-matched random gene pairs). That
> replicates step 234's combined figure of +0.0776 to within 0.0004, so the correlation is not an
> artefact of summing logs — but combining the paralogues does **not** beat `MAFK` alone (0.0936),
> so the redundancy stays a correlation and not a quantified mechanism. The same step closes the
> family-level question this caveat leaves open: **93.5%** of lines depend on none of the three,
> yet **93.25%** express all three, in **34 of 34** lineages. So there is no tumour-specific window
> at the target level; tumour specificity has to come from delivery or from downstream. In mice,
> losing all three small Mafs is embryonic lethal (PMID 22158967) and the `Mafg`/`Mafk` compound
> knockout has multiple defects including thrombocytopenia (PMID 36092713).
>
> **Caveat 2 — the binder is not MafG-selective.** Against a panel of 7 bZIP targets, the design
> separates small Mafs from AP-1 and BACH1 cleanly, but **cannot separate MafG from MafF or MafK**
> (99-residue fragments, 85% / 76% identical, identical domain boundaries). Three co-folding models
> put the on-target/off-target gap between −0.011 and +0.051. Treat it as a **small-Maf-family
> binder**. The toxicity reasoning this caveat asked for was finally done in step 340; it is in
> Caveat 1 above and in §2.64 of the report.
>
> One thing in this caveat was the wrong worry. The design was scored for years on its margin
> against AP-1, and the measured affinities say small Mafs and the Jun family **never pair in the
> first place**: 0 of 4 Jun-family pairings, 0 of 3 Fos-family and 0 of 4 large Maf, against 3 of 3
> within the small Mafs, 4 of 4 to BACH and 8 of 8 to the NFE2-like partners (`Reinke et al.`,
> *Science* 2013, Kd < 5000 nM), and the best enumerated designs reject the Jun and Fos families
> by +14.1 and +6.65 in measured coupling energy. **That specification was free on the axis that
> was measured, and this project spent three rounds of redesign on it** (§2.62).
> It is free on the coupling axis only: three attempts to put a number on what the buried
> asparagines cost in folding stability all failed, because that axis has no measured truth to
> calibrate against (§2.65–§2.68). The best design carries five core asparagines and no measured
> human bZIP chain carries more than three, so it sits outside the range of the data I have.
>
> The cost that cannot be designed away is mechanistic, not an off-target. Occupying the small Maf
> zipper face necessarily breaks the small Mafs' pairings with the NFE2-like proteins (8/8), BACH
> (4/4) and each other (3/3). Breaking `MafG`×NRF2 **is** the intended mechanism; the rest of that
> face comes with it, in every cell type, which is a toxicity question (Caveat 1) rather than an
> objective-function question. Measured coupling energies put the family specificity on one or two
> `a` positions through an Asn pairing rather than on a separate surface, which is also why
> targeting the extended homology region does not buy small-Maf specificity: that region is shared
> across the whole Maf family (§2.63).

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="results/figs/structures.dark.svg">
    <img src="results/figs/structures.light.svg" width="800" alt="Three views of the MafG interface: the crystal structure with NRF2 and DNA, the binding energy cost per position, and the designed binder on the same face.">
  </picture>
</p>
<p align="center"><sub><b>Fig. 4 — The same interface, three ways.</b> <b>a</b>, Crystal structure 7X5E: MafG (blue) and NRF2 (orange) on the DNA. <b>b</b>, The cost of removing each side chain, from the 191-position alanine scan. <b>c</b>, The designed 90-residue binder (green) on the same face. Panels a and b are crystal coordinates; the binder is a prediction, superposed on the crystal MafG.</sub></p>

The best design is a **90-residue mini-protein** that passes **all four wet-lab-calibrated filters**, thresholds derived from 3,766 binders tested in the laboratory:

| | ipSAE (mean ± sd) | ipTM | Interface error | pLDDT | Filters |
|---|---|---|---|---|---|
| **Best design** | **0.611 ± 0.020** (best sample 0.631) | 0.790 | 6.97 Å | 0.902 | **4 / 4** |
| Native NRF2 (positive control) | 0.519 ± 0.013 (best 0.539) | 0.713 | 9.16 Å | 0.937 | 3 / 4 |
| Scrambled (negative control) | 0.003–0.020 (best 0.013–0.076) | 0.39–0.47 | 17–20 Å | 0.58–0.65 | 0 / 4 |

All five numbers are over 5 diffusion samples. The ipSAE filter (threshold 0.61) is applied to the
**best** sample, as in the calibration paper; the best design's **mean** clears it by 0.001, so that
one filter is marginal. The other three are cleared by a wide margin.

```
LAAGGSVDTEKLAELQKKLEEMELELAKMQQELAELQKELEKLQKELAEAEAEMKAAGIPAKLSEEERARLLHWAALVEAPLHRVRRRPL
```

### The test record

251 tests are recorded one per row, each carrying its verdict, of which 51 are conclusions of my own that I published and then withdrew or corrected. The rest are hypotheses I rejected, method artefacts I fixed, claims that were challenged and held, and tests that could not decide; the
breakdown and the full table are in the report and the showcase page.

Three separate artefacts had the same cause: a foreground group and a background group that differed
in length or base composition, first in motif length, then in GC content, then in peak width. Each
produced a result that looked clean and was wrong.

### Limitations

- **Two patients.** No third patient-derived MCL multiome exists in public data. An attempt to fix this made the problem worse, and is reported here in full. BLUEPRINT has 5 primary MCL patients on GRCh38, open access, with six histone marks and RNA-seq — but before comparing any peak I gated on expression, and `SLC7A11` is **0.07, 0.20, 0.01, 0.05 and 0.16 FPKM: 0 of 5 above 1**. The positive control passes emphatically (`CCND1` 214–693 FPKM, the defining t(11;14)), purity is clean (`MS4A1` 611–1,560, `CD3E` 0.94–6.43), and the rest of the module is expressed normally (`GCLC` 4–12, `GPX4` 45–80, `SLC3A2` 55–138) — so this is specific to `SLC7A11`, not a sample-quality artefact. One evidenced qualification: all five are venous blood and 3 of 5 are `SOX11`-negative, i.e. predominantly leukaemic non-nodal MCL, a different subtype from nodal tissue disease; the two `SOX11`-positive donors do rank 1st and 2nd for `SLC7A11` (0.20, 0.16) but that is still essentially zero. This is the strongest external test run on this axis, and it points the other way. Two consequences I accept: the claim needs a scope restriction to `SOX11`-positive nodal MCL, and the "200×" is a ratio of two small numbers (0.206 mean log1p-CP10K here against 0.0009 in matched normal — large because the denominator is near zero). The cohort that would actually settle it — `SOX11`-positive, tissue-derived, independent of the two patients here — does not exist in public data today.
- **A second independent cohort cannot test this gene at all, and testing it exposed a confound in my own contrast.** `GSE303064` (19 usable samples, scRNA, `SOX11` up in the malignant cells of 18 of them — the subtype BLUEPRINT lacked) was pre-registered before any number was read, with a detectability gate that returns `no_power` rather than a negative. The gate failed: `SLC7A11` is detected in a median of **0.43%** of malignant cells, and only 2 of 19 samples reach 5%. Droplet 3' scRNA does not capture this transcript, and no statistic recovers power that was never there. Separately, the pre-registered ubiquitous negative control `RPL13A` failed (+0.428, 19 of 19 samples, *p*<sub>adj</sub> = 6.1 x 10^-5), so I tested why: cells with `CCND1` == 0 are not only non-malignant, they are **shallower** - malignant cells carry 1.456x the UMI (range 1.09-2.56, 19 of 19 above 1) and 1.27x the genes, and CP10K scaling does not put dropped zeros back. All five ubiquitous genes shift up in 19 of 19 samples (`TMSB4X` +0.555, `RPL13A` +0.428, `RPS6` +0.412, `ACTB` +0.384, `GAPDH` +0.350; each *p* = 3.8 x 10^-6), and the size of the artefact tracks the depth gap across samples (Spearman *r* = **0.705**, *p* = 0.00074). **Two follow-ups then overturned that diagnosis.** Downsampling every cell to exactly 800 UMI (step 242) left the shift almost untouched (`RPL13A` at 0.99 of its uncorrected value, `ACTB` at 1.11), so this was never a depth artefact: step 231's correlation is real but it is not the mechanism. A compositional explanation fared no better (step 243), with malignant cells more dispersed rather than more concentrated (entropy difference +0.0276, only 4 of 19 negative). The decisive test was a held-out control: after anchoring on five high-abundance reference genes, five standard reference genes that took no part in the normalisation **disagree with each other on the direction** of the shift — `EEF1A1` at +0.133 (17 of 19 positive) against `PPIA` −0.090, `HPRT1` −0.151 and `YWHAZ` −0.143, the last three at **0 of 19 positive and *p*<sub>adj</sub> = 1.1 × 10⁻⁴**. That is a systematic tilt across the abundance spectrum, which no single-scale-factor normalisation can remove. **Verdict: this contrast is uninterpretable and no delta from it can be trusted in either direction.** I therefore retract my earlier claim that the decreases held against the bias and were conservative: if the shift is not globally upward there is no "against the bias", so every conclusion step 41 drew from this contrast is downgraded to undecided, including the decreases.
- **Under the corrected specification, neither design passes — and the lead design's single breach lands on the one AP-1 factor this disease actually uses.** After the owner chose MafG plus MafK coverage with no AP-1 cross-reactivity, the panel could not answer the second half, because only `JUN` and `FOS` of the six AP-1 members had ever been scored. Adding the four missing members (44 complexes, 20 samples each, thresholds fixed before the scores were read) leaves `D1_best` passing coverage comfortably (`MafG` *z* = 5.97, `MafK` *z* = 10.22) and clearing five of six AP-1 members well below the natural partner — `JUN` −2.34, `JUNB` −2.79, `JUND` −2.85, `FOS` −3.33, `FOSL2` −2.31 relative to natural NRF2. The one breach is **`FOSL1` at 10.61 against the natural partner's 9.74, an excess of +0.87**. `D2_second` breaches twice and far worse (`FOS` +8.71, `FOSL2` +2.51). Two things make this more than a failed test. First, the breach was invisible before: the old seven-target panel would have passed `D1_best`. Second, `FOSL1` is the only AP-1 member whose regulon activity actually changes in these tumours (+0.518 and +0.612, the same direction in both donors), so the design's lone off-target liability sits exactly on the factor the tumour is using. I read that as a risk rather than a bonus, since `FOSL1` is broadly expressed and the design is meant to block MARE-dependent transcription through the small Mafs, not to sequester AP-1; the opposite reading is recorded as speculation with no data behind it. What the specification now has that it never had is a named target: bring `FOSL1` below 9.74 while holding `MafG` and `MafK`, a gap of +0.87.
- **The design rationale does not survive its own target dossier: the small Maf family is partly redundant.** The argument for this target was that the AP-1 and BACH1 readers are redundant with each other but converge on one necessary partner, `MafG`. `MAFG` itself was never checked. Across 1,103 DepMap lines, lines expressing more `MAFF` and `MAFK` are **less** dependent on `MAFG` (Spearman *r* = +0.0776, *p* = 0.00998; against 1,000 random genes the empirical *p* = **0.0190**; `MAFK` alone *r* = +0.0936, *p* = 0.00187). A reciprocity test (step 237) then showed the buffering runs **one way only**: `MAFG` expression does not predict dependency on `MAFK` (*r* = −0.0612, empirical *p* = 0.939) or on `MAFF`, and 0 of 20 random gene pairs pass the same reciprocity test, so it is specific. Stratified, the effect is small: the `MAFG` gene effect shifts by **+0.013** between the lowest and highest `MAFK` expression tertiles, on a scale where dependency starts below −0.5. So the redundancy is real, asymmetric and quantitatively minor — the claim of a single necessary partner fails as an absolute, but this route is not dead; it needs `MafK` suppressed alongside. It still inverts the design objective: the specificity panel treated binding to `MafF` and `MafK` as off-target to be minimised, but if the three substitute for one another then cross-reactivity is a requirement rather than a defect. Two limits belong with it: *r* = +0.0776 explains about 0.6% of the variance, so this is partial and not complete redundancy, and expression is a weak proxy for protein activity — the real test is a double knockout, which a single-gene CRISPR screen cannot do. What the dossier does **not** find is any other blocker. `MAFG` is dependent in only 2.5% of 1,178 lines (the `RPL13A` control is 100%), and its population constraint does not disqualify it: LOEUF 0.636, against three approved targets in this disease that are all **more** constrained — `BTK` 0.183, `IKZF1` 0.328 (lenalidomide, approved in MCL) and `BCL2` 0.333. Within the family the risk is asymmetric: `MAFF` is fully loss-of-function tolerant (LOEUF 3.386) while `MAFK` is more constrained than `MAFG` (0.516). `MAFG` is also ubiquitously expressed, with a median above 1 in 34 of 34 lineages, so the window is against differentiation-matched normal B cells and not against the body.
- **Tumour-gained accessibility is not written in the local sequence, and four independent lines say so.** The elements the tumour opens are not a distinguishable sequence class. A DNA language model (Nucleotide Transformer 500M) embedding 2,417 gained peaks and 2,417 width- and GC-matched stable peaks gives a cross-validated AUC of **0.5071**, inside a permutation null of 0.5000 ± 0.0117 (empirical *p* = **0.28**). That null result is interpretable only because the pre-specified positive control passed: the same embedding and the same probe separate proximal (< 1 kb) from distal (> 50 kb) peaks at **AUC 0.8906**. Dinucleotide-preserving shuffles score 0.5059, so the model is not reading composition. This agrees with motif counting (empirical *p* = 0.796), and with 22 whole genomes carrying just one synonymous mutation across the whole axis. Yet AlphaGenome's saturation mutagenesis shows the MARE core **is** causal for predicted accessibility (motif-to-flank ratios 2.19, 2.54 and 2.96 for the `MAFG` promoter). Put together: the sequence is necessary but it is not what differs. The grammar that makes these elements openable is equally present in the peaks the tumour leaves closed, so the cause sits in trans — factor availability and chromatin state — and there is no causal variant here to find.
- **This axis is not the largest regulatory event in these tumours.** Step 238 ranks every transcription factor by the change in its regulon activity between tumour and matched non-tumour cells, in each donor separately, and scores it as a percentile of the genome-wide distribution rather than by direction agreement — with two donors, agreeing on direction happens half the time by chance. No member of the MARE axis reaches the global top 15. The top of that list is the class II antigen-presentation machinery, falling hard and in both donors: `RFX5` −3.26 and −2.65 (99.9th percentile), `RFXAP` −3.40 and −2.64, `RFXANK` −3.26 and −2.61, `CIITA` −2.39 and −2.01. Those are four to six times the size of the largest axis change (`FOSL1`, about +0.5 to +0.6), and they agree with the identity-module loss seen in 17 of 19 external samples. Within the axis only AP-1 clears the bar, through `FOSL1` alone; `MAFG`'s own activity barely moves (33.8th and **0.1st** percentile, a delta of +0.0003 in one donor), which makes it a constitutive interface rather than the source of the change — the reason it is a reasonable target and also the reason causality does not sit on it. This does not refute the `SLC7A11` story, but it does correct where this report puts its emphasis: the dominant event is immune escape and the MARE axis is a smaller branch. One qualification: the negative control passes overall, but `E2F1` and `MYC` also score high, so the measure partly tracks proliferation. **A second and larger qualification, added 2026-12-04:** that ranking is computed against a genome-wide null, and three later steps took its control apart. Step 349 ranked the merged set against expression-matched random gene sets and appeared to confirm it; three of that step's evidence lines have since been withdrawn, because its calibration gate was a rank identity that returns the same value for any input. Step 353 added a working calibration and the preregistered depth rule fired, so the depth confound is not excluded. Step 354 replaced the reference with 722 other real regulons, which share the co-regulation structure that random gene sets lack: in the donor with enough non-tumour cells the set lands at the 2.77th percentile, not in the top one per cent, and the test's own power gate fails. The across-regulon spread of 9.81 is the point — random gene sets understate the variance a co-regulated set should have, exactly as Wu & Smyth (2012) predict for competitive gene-permutation tests. So these four regulons do rank first by that statistic in the two donors, but the claim that they are more remarkable than other real regulatory programmes is **not established**, and the depth confound is **not excluded**. Rows 247 and 250–251 of the test record carry the detail.
- **`MAFG` elements gain coupling but lose openness.** I have no explanation. My first explanation came from the width artefact and was retracted.
- **Delivery is out of scope by design.** A 90-residue protein does not cross a membrane by itself. Every design here assumes it reaches the nucleus.
- **The structure model cannot score single mutations on a protein–DNA interface.** 0 of 24 mutations passed the noise floor; the baseline is saturated.
- **It cannot rank them on a protein–protein interface either.** An orthogonal binding-energy model, calibrated against measured energies, gives a ranking that does not correlate with ours (Spearman +0.17, p = 0.58). Use the co-folding score for which positions sit in the interface, not for which mutation is worse.
- **The binder is a family binder, not a MafG binder.** See Caveat 2 above. The decisive experiment is one week of SPR against MafG, MafF and MafK. Step 340 did the family-level toxicity reasoning that follows from this: no single small Maf is a dependency (93.5% of lines depend on none), but all three are expressed almost everywhere (93.25% of lines, 34 of 34 lineages), so there is no tumour-specific window at the target level, and losing all three in mice is embryonic lethal (PMID 22158967). The measured affinities also move the selectivity problem: small Mafs never pair with AP-1 (0/7 across the Jun and Fos families), so that specification was free — what cannot be designed away is that the same zipper face carries the small Mafs' pairings with the NFE2-like proteins, BACH and each other.
- **`MAFG` is not a genetic dependency anywhere.** See Caveat 1 above.
- **Co-folding scores disagree with each other on this target.** On the specificity panel Boltz-2's own negative control scored 0.647 on MafK — nearly as high as the real design — so its "no selectivity" verdict is not usable. ESMFold's complex mode fails its positive control (natural NRF2 on MafG scores 0.060 against the design's 0.466), so it is usable only for monomer foldability. Chai-1 passes both controls and is the one I weight.
- **The best design is the worst folder.** ESMFold single-chain pLDDT: 0.735 for the lead, against 0.781 for a design that Boltz-2 ranked as a failure and 0.808 for native NRF2. Only 51% of its residues exceed pLDDT 0.70. A binder that only folds when bound is harder to express and more prone to aggregate.
- **Human genetics cannot test these elements.** Across GTEx (3 tissues) and 18 sorted B-cell / LCL eQTL datasets (>4,000 donors), `SLC7A11` has 4 fine-mapped credible-set variants in the whole 500 kb window and `MAFG`, `SLC3A2`, `GCLM` have none. Zero fall in the new elements — but with 2.5 kb of foreground the test could only have detected a 4.4× enrichment. This is no power, not a negative result. The right test has since been run, with the same no-power result. The memory-B caQTL data (TenK10K, n = 913) is not on the eQTL Catalogue — the authors released it themselves on Hugging Face (`anglixue/TenK10K_multiome`, CC-BY-4.0). All five `SLC7A11` elements and the `MAFG` MARE have a matching tested peak in memory B, and every one has q ≥ 0.983. But only **301 of 14,998 chr4 peaks (2.01%)** and 374 of 15,389 chr17 peaks (2.43%) are significant anywhere in that dataset, so the expected number of hits among the six elements is 0.125. Observing zero is the base rate, not evidence. The authors' own caQTL→eQTL SMR finds 0 hits for `SLC7A11` or `MAFG` in any of 28 cell types. Independently reproduced from the downloaded files (base rates and per-element q values both match). So: the assay and the cell type were right; the power was never there. `results/180_bcell_eqtl.json`'s `caqtl_note` still says "not yet released" and is superseded by `results/206_external_validation_scouting.md`.
- **Cell lines are a poor model for this axis.** All three DepMap MCL lines express `SLC7A11` *below* the median (44th, 17th and 12th percentile), while the patient tumours sit 200× above matched normal B cells. Any cystine- or ferroptosis-related experiment run in JVM-2, MAVER-1 or Z-138 risks a meaningless negative. The problem is sharper than "poor": cell lines model the inverted régime. Across 1,103 lines, the cells that *need* this module are the ones expressing *least* of it — self-correlation between a gene's own expression and its own CRISPR effect is +0.166 for `GCLM` (99th percentile of 594 random genes), +0.135 `GCLC` (98th), +0.104 `SLC7A11` (96th), and within B-lymphoid lines `SLC7A11` reaches +0.357. The genome-wide background runs the *other* way (median −0.0123, only 41.9% positive, Wilcoxon p = 1.2×10⁻⁵; shuffling line labels returns −0.0038), so this is a real property of the module, not an artefact. Patient tumours are 200× *above* matched normal. Three independent analyses reached this caveat separately, and it applies to the whole axis, not to one candidate gene.
- **The B-lymphoid restriction still has no mechanism**, and one mechanism I proposed has since been retracted. Scope is sharper than before — `SLC7A11` dependency is 12/53 (22.6%) in non-plasma-cell B lines against 0/19 plasma-cell myeloma, 0/18 T/NK, 1/42 myeloid and 5/1,043 non-haematopoietic (within-lymphoid Fisher p = 6.4×10⁻⁴, empirical p = 0.016), and the requirement localises to de novo glutathione synthesis, where **`GSS` is a new module member** (6/7 dependents among B lines, OR 143, empirical p = 0.003), completing `SLC7A11`→`GCLC`→`GCLM`→`GSS`. But the "B cells lack an FSP1 backup arm" model failed: myeloid lines have the *lowest* `AIFM2` of any group (median z = −1.02) with only 2.6% dependency, and in non-haematopoietic lines `SLC3A2` expression predicts dependency exactly as well as `AIFM2` does (r = +0.133 vs +0.134). The selenocysteine arm (`SCLY`, `SEPSECS`, `SEPHS2`) is the best remaining hypothesis — two independent screens converged on it — but nothing in that screen passed a family-wise threshold, so it is a hypothesis for a wet experiment, not a result.
- **Starving cystine is the wrong lever, and I can say why.** A flux-balance model of human metabolism (Human-GEM, gated on an exact stoichiometric identity — 0.5170 observed against 2×0.208 + 0.101 predicted — plus a fail-stop that must return zero, a sulfate check and a requirement that knocking out `SLC7A11` actually does something) says that cutting cystine makes xCT *less* essential, not more: as cystine falls, transsulfuration's relative share rises. The lever that makes xCT absolute is closing transsulfuration. In B cells it is already closed (`CBS` exceeds 0.1 in 0 of 46 normal states, `CBSL` 0 of 46, `CTH` 1 of 46), and with it closed knocking out `SLC7A11` removes **100% of glutathione capacity at every cystine concentration**. Free cysteine in the medium only raises the ceiling — at 0.2 mM it still removes 67.5%. The practical consequence: **an xCT inhibitor needs the free-cysteine supply blocked too.** This is a stoichiometric statement, not a cell-biology one; it needs cystine-restricted medium ± cysteine rescue to test.
- **That mechanism does not explain the lineage restriction.** I made the prediction, tested it, and it failed. If "no transsulfuration" were the discriminator, then across all DepMap lines lower transsulfuration should mean stronger `SLC7A11` dependency. It does not: across 1,103 lines Spearman r = **−0.030** (p = 0.32, *wrong sign*); within the 1,012 non-lymphoid lines r = −0.054; against a null of 1,999 random genes the empirical p is 0.789; and the negative control `RPL13A`, a ribosomal gene every line needs, correlates *more* strongly (r = +0.059) and in the predicted direction. The group-level difference that looked promising (dependent lines' transsulfuration score 2.322 vs 2.865, p = 0.034) is fully explained by lineage composition, since lymphoid lines are simply lower (2.249 vs 2.899, p = 0.0066). The OR 26.6 B-lymphoid restriction therefore still has no mechanism.
- **The molecular-dynamics assay has no discriminating power**, and therefore supports no conclusion in either direction. This retracts what this file said earlier. Three 10 ns replicates per system gave a native-contact fraction of 0.875 ± 0.020 on MafG against 0.892 ± 0.009 on MafK (ΔQ = −0.016), which looked like an independent confirmation of non-selectivity. The pre-specified negative control then showed that a scrambled-sequence design holds on at Q = 0.890, indistinguishable from the real design. An assay that cannot reject a scrambled sequence cannot support any conclusion about selectivity, so the ΔQ is withdrawn as evidence. The gate in `scripts/190_md_interface.py` returned `A5_assay_cannot_discriminate` and cancelled the 67 GPU-hour extension automatically. The lesson generalises: 10 ns of MD started from a co-folding prediction is a stability test of that prediction rather than a binding test, because "native contacts" are defined from the predicted pose, so if the predictor placed a scrambled sequence in contact, short MD will keep it there. Reaching even this conclusion required first fixing a periodic-image error that had made MafK's three replicates look like they had no interface at all (`enforcePeriodicBox` is on by default, so each molecule is wrapped separately and two chains in contact can read as 3.5 nm apart). That correction is validated in `scripts/193_md_validation.py`: lattice-translation invariance to 1×10⁻⁶ nm, and 400 synthetic rigid separations of 1.5–5.0 nm all return Q = 0.0000.

### The report

Five pages, in the format of a computational-biology paper and in the shape the assignment
asks for: two pages revisiting Massoni-Badosa *et al.* claim by claim, two pages on the
extension above, one page holding every figure. The methods block covers both sections and
sits at the foot of page 2, with the atlas provenance — Zenodo record 8373756, 17 donors
counted off the downloaded donor table by `scripts/118_atlas_provenance.py` rather than read
off the paper — as its first paragraph; the references are at the foot of page 4.

| File | |
|---|---|
| `FINAL_REPORT.html` | **The report handed in**, English. Open it in a browser; print to PDF for a paper copy. |
| `FINAL_REPORT.zh.html` | The same report in Chinese. |
| `notebooks/compile_report.ipynb` | The notebook that compiles the results and figures the report is built from. |
| `REPORT_v3.md` | The long version, with all 251 entries of the test record (Chinese). |
| `docs/FOR_STUDENTS.md` | The same study written for a middle-school reader (Chinese), including the mistakes I caught in myself. |
| `docs/MAIN_LINE.md` | The positive results that still stand, with the number and the source file for each (Chinese). |

Both languages are built from one bilingual source, `docs/report_mainline_template.html`, by
`scripts/117_build_mainline.py`, which cuts the other language out rather than hiding it with
CSS, so each file contains one language only. The argument is framed as a **method**: the
differentiation-matched control, the pinning test that has to pass before that control is
defined, the swapped-control arms, the pre-registered thresholds with powered negative
controls, and an outside sequence model standing in for a replication cohort that does not
exist. The biology it reports is a hypothesis with a sample size of two, and the report says so
in the abstract, in Fig. 1c and in the discussion.

The build runs every gate, including `scripts/115_claim_provenance.py`, so the report cannot
be built while any number in it fails to resolve to a result file that has not since been
overturned. Three of its figures
are new and are generated by `scripts/116_fig_mainline.py` from the result files directly:

| Figure | What it draws | Read from |
|---|---|---|
| Fig. 1 | the pipeline; the `SLC7A11` window split by patient; sample size per layer of evidence | `results/110_revisit_fig7.json`, `results/345_rewiring_arms.json`, `results/347c_slc7a11_by_patient.json`, `results/234_mafg_dossier.json` |
| Fig. 3 | the 49 independent enriched motif groups by family; AP-1/MARE enrichment in all six swapped-control arms; the multimodality test | `results/336_motif_groups.json`, `results/345_rewiring_arms.json` |
| Fig. 5 | reader convergence on MafG; the four target-dossier screens and their verdict; LOEUF against approved targets; interface constraint and escape tolerance | `results/234_mafg_dossier.json`, `results/figure_data_v4.json` |

Detail that did not fit on five pages, kept here instead:

- **DepMap selectivity, gene by gene.** The report gives the range; these are the values, from
  `results/09_depmap_mcl_dependency.csv`. Gene effect in the three MCL lines (JVM-2, MAVER-1,
  Z-138) against all other lineages, with the PubMed count for the gene plus "mantle cell
  lymphoma": `SLC7A11` −0.441 vs 0.073, selectivity *z* −2.89, 1 paper; `GCLM` −0.443 vs
  −0.040, *z* −2.74, 0; `AIFM2`/FSP1 −0.316 vs 0.006, *z* −2.60, 0; `SLC3A2` −1.108 vs −0.495,
  *z* −2.18, 0; `GCLC` −0.384 vs −0.066, *z* −1.65, 0. Four of the five genes have no MCL
  literature at all. The selectivity is B-lymphoid rather than MCL-specific, and the caveat
  above about cell lines modelling the inverted régime applies to every row of it.
- **Numbers the five pages dropped.** From 2.6: the language model put 14 of the crystal's 15
  DNA-binding residues in its top 20 (*p* = 8.3 × 10⁻¹¹), the FSP1 interface runs 26.5 against
  56.3 elsewhere, the MafG interface tolerates **10.5%** of substitutions against 42.4% across
  the protein, and the `MAFF`/`MAFK` redundancy correlation is one-way and quantitatively
  small. From the external tests: the MARE broken in the `MAFG` promoter sits at −769 bp with
  Bonferroni *p* = 1.3 and 3.1 × 10⁻⁴, the `HMOX1` positive control scores 2.18×, and the
  retracted baseline test's raw effect was 26–30× before width matching reversed it to 0.55×.

- **Three artefacts, one cause.** Three separate artefacts in this project came from the same
  thing: foreground and background groups differing in length or base composition — motif
  length, then GC content, then peak width. Each produced a clean, large, publishable-looking
  effect, and each dissolved once the background was matched on the offending variable; the
  third only after it was public. Effect size says nothing about whether a comparison is fair,
  and a background set is a modelling decision, not a technicality.
- **The six swapped-control arms** (step 345) are: the nine normal states used throughout
  (AP-1/MARE 1.25×), a second seed of the same nine (1.21×), the four states the tumour
  actually matches (1.16×), ncsMBC alone (1.21×), the interval the paper names (1.14×) and
  germinal-centre states chosen to be wrong on purpose (1.17×). Every arm is significant after
  Bonferroni correction over fourteen tests, and the interferon signal is present in every arm
  too, so neither finding is an artefact of one control choice.
- **Why the activation question is still open.** Splitting the sites with an external
  BCR-stimulation dataset (Calderon 2019, step 347b) returned no power, not a negative: the two
  peak sets overlap only 38%, and the activation-independent layer holds 177 AP-1 entries
  against a pre-registered floor of 300. The tonsil state "NBC early activation" cannot serve
  as the activation control either — on that axis it behaves like resting naive B.
- **The multimodality test** behind Fig. 3c is largest gap ÷ main-cluster s.d. = 0.6684 against
  a simulated critical value of 1.4712 at *n* = 49, so the enriched set is one block, not two.
  The older rule (largest gap > overall s.d.) is not used: it is uncalibrated for *n* and has
  almost no power against genuine bimodality.
- **Why the 11-patient external cohort is not in the "1 of 7" denominator.** Fig. 1c lists
  `GSE303064` as a layer of evidence with *n* = 11 patients, and the report says the `SLC7A11`
  window is visible in 1 of 7 patients examined; the two are not in conflict. That cohort's
  pre-registered detectability gate failed, so for this gene it returns *no power* rather than a
  negative: `SLC7A11` is detected in a median of 0.43% of malignant cells and only 2 of its 19
  usable samples reach 5%. The 7 are the two tumour multiomes plus the five BLUEPRINT bulk
  patients, where the gene is measurable. Related correction, 2026-12-05: row 63 of the test
  record described those 19 samples as "19 independent patients". GEO's own series description
  (NCBI E-utilities, `esummary db=gds` uid 200303064) states 20 primary and/or relapse samples
  from **11 MCL patients**, so the samples are not independent — the same patient contributes
  both timepoints. The verdict (`no power`) does not depend on how *n* is counted, and the
  pre-registration, which carries the same mis-description, is left unedited as a historical
  record. **The consequence reaches past that one row.** Rows 64 and 78 of the test record, and
  the depth-confound paragraph above, quote *p*-values computed over the 19 samples as
  independent units (each *p* = 3.8 × 10⁻⁶ for the five ubiquitous genes, *p*<sub>adj</sub> =
  1.1 × 10⁻⁴ for the held-out trio, Spearman *p* = 0.00074 for the depth correlation). With at
  most 11 patients those *p*-values are **overstated, and the effective sample size is
  `Unknown`**: there is no sample-to-patient map on disk, and recomputing would be a new
  analysis this project has not run. Direction and magnitude are unaffected — 19 of 19 in one
  direction holds on any subset, so it holds per patient too — and no verdict changes; what
  changes is how significant the record is entitled to call them. Neither hand-in report quotes
  any of those *p*-values.
- **Page counts are checked twice**, by the estimator `scripts/113_estimate_pages.py` and by
  real Chromium rendering `scripts/114_render_check.py FINAL_REPORT.html FINAL_REPORT.zh.html`. Both report five A4 pages per language. The machine that renders
  them has no font from the templates' own stacks — not Charter, Georgia or Helvetica, and no
  CJK font at all — so both languages are measured with substitutes. What makes five pages hold
  anyway is a tolerance test rather than a single measurement: `scripts/114_render_check.py
  --tolerance` widens every character with `letter-spacing` to stand in for a reader's wider
  font, and the step that matters differs by language, because the two risks are not the same
  size. For Latin the risk is a few per cent, and the English report is still five pages at
  **+2%** (fullest page 269.3 mm of the 273 mm a sheet holds). For Chinese the gap is not a few
  per cent: the fallback glyphs advance **0.60 em** per character where a real CJK font is
  full-width at 1.0 em, so the honest step is **+0.40 em**, which pads every character back to
  full width. The Chinese report is five pages there too (fullest page 262.0 mm), and still five
  at +0.45 em. Line heights in the template are unitless multiples of the font size, so they do
  not move with the font either; advance width is the only quantity a different font changes.
  That is what makes the Chinese page count a bound rather than two signals agreeing — though a
  real CJK font also brings its own line-breaking rules, so a Chinese printout is still worth
  one look on a machine that has one.

---

<a name="中文"></a>
## 中文

### 問題

幾乎所有研究問的都是「套細胞淋巴瘤與正常 B 細胞有何差異」。但 MCL 細胞的表型近似早期 B 細胞，因此這類比較所測得的主要是分化差異，而非癌化差異。

本專案改問：**MCL 細胞與分化程度完全相同的正常 B 細胞之間，差異何在？**

### 方法

```
1. 建立正常 B 細胞分化參考
   46,216 個扁桃體 B 細胞 · 48 個註釋狀態取 46 個 · RNA 與染色質取自同一細胞核

2. 將每個腫瘤細胞在這 46 個狀態上做軟性定位
   再由模型推估該細胞若為正常細胞時的預期表現量

3. 以實測值減去預期值
   其殘差即為分化無法解釋的部分

4. 以 RNA 與染色質共同重建調控網絡
   比較腫瘤網絡與正常網絡

5. 以外部模型驗證，並進行藥物設計
```

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="results/figs/overview.dark.svg">
    <img src="results/figs/overview.light.svg" width="880" alt="Four-panel study design. a, one nucleus gives both RNA and open chromatin. b, each tumour cell is matched to a normal state at the same stage of development. c, what remains points at TGACTCA and five new elements at SLC7A11. d, the protein that reads the site, with its natural partner and with a designed binder.">
  </picture>
</p>
<p align="center"><sub><b>圖 1 — 本研究的測量對象與產出。</b>a 同一細胞核同時提供 RNA 與開放染色質；b 每個腫瘤細胞與分化程度相同的正常細胞相比；c 殘餘訊號指向 TGACTCA 與 <code>SLC7A11</code> 的五個新生元件；d 讀取該位點的蛋白質，依真實座標繪製。</sub></p>

### 結果

最強的殘餘訊號並非任何已知癌症基因，而是一段 7 個字母的 DNA 序列 **TGACTCA**，即 AP-1 與 small Maf 家族的結合位點。

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="results/figs/motif.dark.svg">
    <img src="results/figs/motif.light.svg" width="720" alt="Sequence logos for AP-1 and small Maf from JASPAR 2024, and the same TGACTCA core in the DNA of crystal structure 7X5E.">
  </picture>
</p>
<p align="center"><sub><b>圖 2 — 這個七字母位點。</b>兩個家族的資訊量 logo（JASPAR 2024），以及晶體結構 7X5E 中帶有同一段核心序列的 DNA。</sub></p>

| 發現 | 證據 |
|---|---|
| MCL 在全基因組範圍開放 TGACTCA 位點 | AP-1 富集 1.28–1.42×、BACH1 1.38× 命中與 FOS::JUNB 相同的 285 個 peak，是同一筆觀察而非兩筆（背景已就長度與 GC 含量配對） |
| B 細胞身分因子的位點則流失 | POU 家族 0.70–0.85× |
| `SLC7A11` 新生出正常細胞所無的調控元件 | 五個候選元件，其中**三個在兩位病人皆為開放**，兩個僅見於 M102。期望表現量 0.001，實測 0.206 |
| 殘差可通過三種獨立重算的檢驗，而第四種方法所測量的是另一回事 | 改以各方法**自身的腫瘤項**評分後，四種方法中有三種在**全部 11 個種子**都把 `SLC7A11` 排進 4,012 個基因的前 180 名（A #176、B #22–104、D #22–106），且落在各自雜訊底的 **4–9 倍**。`ContrastiveVI` 則完全未偵測到它（1.32× 雜訊底，保留集 0.92×，低於自身雜訊底），原因是它的分數即為非腫瘤殘差的反號（兩者 ρ = 0.967，與自身腫瘤項則為 −0.012），而該非腫瘤比較組僅有 819 個細胞，其中 790 個（96.5%）來自**單一捐贈者**。最明確的證據是：`ContrastiveVI` 在自身腫瘤項上，把定義本疾病的 t(11;14) 產物 `CCND1` 在**全部 11 個種子都排在 4,012 名的倒數 50 名之內**（其中三次為最後一名），相減之後卻升至第 2 名。本結論宣告於種子 0–4，並在 6 個從未檢視過的種子上得到確認 |
| 將非腫瘤比較組換成另一位捐贈者後，已發表方法的方向不變 | 這個比較組在數值上即等於**一位病人**：換成「僅用 M413」（819 個細胞中的 790 個）後，基因排名與合併版的 Spearman 為 **0.995–0.999**（四種方法皆然），而兩位捐贈者彼此只相關 0.19–0.57。換成另一位（M102，**29 個細胞**）後，已發表採用的算術法將 `SLC7A11` 由 8.81× 移至 **5.11×** 自身雜訊底，兩者皆為強正值，而該捐贈者差異僅 **1.15 個標準誤**，落在抽樣雜訊之內（陽性對照為 1.53 與 1.73）。生成模型則報出 5–10 個標準誤，其中一個甚至變號，但它們的標準誤經過模型平滑（790 個細胞 ±0.0015、29 個細胞 ±0.0218），那個「顯著」**反映的是模型的信心而非資料的不確定性**。**2 位捐贈者仍是支配性的限制**：本列所能主張的是「在資料自身的解析度內，更換捐贈者不改變方向」，**而非**「此一宣稱已在兩位獨立捐贈者上得到驗證」 |
| 這條路徑確實構成一個依賴模組 | 五個基因在 1,178 個細胞株上的 CRISPR 輪廓兩兩相關 r = 0.278，隨機五基因組為 0.001（經驗 p < 0.0005） |
| 且此模組**限定於 B 淋巴系** | 依賴 `SLC7A11` 的 18 個細胞株中，**12 個屬淋巴系，且每一個都是 B 細胞腫瘤**（OR 26.6；相對於依賴率配對的隨機基因，經驗 p = 0.021）。`GCLC` OR 65.8、`AIFM2` 74.8、`GCLM` 47.9 |
| 這條路徑並非突變驅動 | 非編碼區僅為背景的 1.10×；21 個路徑基因共 **0** 個非同義編碼突變（僅一個同義的 `BACH2` 變異），而同一流程在已知 driver 上檢出 **50** 個 |

這條路徑是線性的：胱胺酸輸入細胞 → 細胞合成穀胱甘肽 → 穀胱甘肽與 FSP1 共同阻擋鐵死亡。

此處有兩項限定。殘差上升者僅見於輸入端（`SLC7A11` +0.205、`SLC3A2` +0.178）；
`GCLC`、`GCLM`、`FSP1` 反而略低於分化配對的期望值，其證據來自 CRISPR 依賴性而非表現量。
此依賴性亦屬淋巴系選擇性而非 MCL 選擇性：MCL 落在一個涵蓋整個 B 細胞譜系的模式之內。

### 這項發現在文獻裡的位置

MCL 的鐵死亡抗性是近兩年相當活躍的題目：共 8 篇論文，其中 6 篇發表於 2024 年以後，涵蓋 BTK
抑制劑抗藥性、PI3Kδ 抑制劑抗藥性與鐵代謝成癮；其中一篇（*Biologics* 2024）的標題即為 MCL 的
`xCT` 機制研究。

但這 8 篇全部以腫瘤為起點，沒有一篇追問分化程度相同的正常 B 細胞會是何種狀態。
本研究從相反的方向抵達同一條軸線，而真正的新意也正在這個方向上：`SLC7A11` 的新生元件、
依賴性的譜系限定，以及四種方法的共識。個別基因的檢索計數（以 `scripts/51_novelty_screen.py`
可重現，2026-11-27 重跑）：`"system xc−" + MCL` = 0；`MAFG` 0；`SLC3A2` 0；`AIFM2/FSP1` 0；
`SLC7A11` 1；`disulfidptosis` 0。但摘要層級的計數為 0 並不等於該生物學未被探索：
NRF2 抗氧化軸早在 2011 年即有 MCL 病人層級的研究。

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="results/figs/locus_slc7a11.dark.svg">
    <img src="results/figs/locus_slc7a11.light.svg" width="740" alt="The SLC7A11 locus over 270 kb: the gene model, every chromatin peak in normal and in tumour cells, and an arc per new element carrying its distance-matched contact rank.">
  </picture>
</p>
<p align="center"><sub><b>圖 3 — <code>SLC7A11</code> 基因座。</b>270 kb 視窗內的所有 peak，正常與腫瘤各一軌；五個新生元件以藍色標示。弧線高度為該元件在同距離所有配對中的接觸排名（6 個 B 細胞株的中位數）。</sub></p>

### 外部驗證

以上結果全部出自同兩位病人，這是本研究的弱點。我以 AlphaGenome 2（僅在正常組織上訓練）
進行三項檢定，一項失敗、兩項成功，三項均報告如下。

| 檢定 | 結果 |
|---|---|
| 新生元件的基線可及性 | **失敗並撤回。** 此為 peak 寬度造成的假象：寬度與預測值相關 +0.74，而本研究的元件寬出 3.5 倍。改用寬度配對的對照後，效應方向反轉（0.55×、p = 0.57） |
| MARE 位點的飽和突變 | **MAFG 啟動子獲得確認。** 破壞該位點後，預測的 `MAFG` 表現改變量達鄰近鹼基的 3.1 倍（Bonferroni p ≈ 1×10⁻⁴）。陽性對照 `HMOX1` 有效且具選擇性：三個 TGACTCA 位點中僅一個顯著 |
| 細胞狀態條件化（使用本研究自己的細胞） | **SLC7A11 元件獲得確認，兩位病人一致。** 序列固定、僅更換細胞狀態，因此寬度與鹼基組成的影響完全抵銷。元件在腫瘤狀態下的開放程度約為 2 倍，同窗格內未重接線的 peak 僅約 1.2 倍（p = 7.9×10⁻⁴ 與 1.9×10⁻⁵） |

### 藥物設計

AP-1 與 BACH1 家族成員彼此冗餘，但都需要同一個夥伴：**MafG**。
這是關於序列與結構的陳述，且該陳述成立。但「MafG 因此可以成藥」是另一個問題，
而這一點尚未得到證明。我仍然報告設計結果，並一併列出兩項削弱它的發現，因為兩者都有資訊量。

演化約束（蛋白質語言模型）與晶體介面收斂到同一組殘基，這是兩種性質完全不同的證據（`MAFG` p = 8.3×10⁻¹¹）。這些位置的逃逸空間也極為有限：介面僅容許 10.5% 的取代，全蛋白質平均則為 42.4%。

> **保留一：不存在遺傳依賴性。** 在 1,178 個 DepMap 細胞株中敲除 `MAFG` 幾乎沒有影響
> （中位 gene effect −0.157，僅 2.5% 的細胞株達到依賴門檻）。三個 MCL 細胞株為 0 / 3 依賴，
> 且依賴程度略低於平均（z = +0.36）。`MAFG` 不具任何淋巴系富集
> （OR 0.86、經驗 p = 0.55），而下游每一個基因都有；其共依賴夥伴
> （MCRIP1、SECTM1、ASPSCR1）與 NRF2 及鐵死亡均無關聯。
> 最可能的原因是旁系同源的冗餘：`MAFK` 表現量越高的細胞株，對 `MAFG` 的依賴越低（ρ = +0.094, p = 0.0019）。
> 單基因敲除無法偵測到一個同時阻斷三者共用介面的分子，但這仍是未經檢定的假說，而非結果。
>
> 步驟 340 用「容量相加」（先轉回線性 TPM 相加、再取 log）重測這個緩衝：ρ = **+0.0780**，
> 對 500 組依表現量配對的隨機基因對的經驗 *p* = **0.0360**。這與步驟 234 的合併版
> **+0.0776** 只差 0.0004，所以那個相關不是「把 log 相加」造成的假象；
> 但合併兩個旁系**並沒有**比 `MAFK` 單獨（0.0936）更強，
> 所以家族冗餘仍然只是一個站得住的相關，**不是已量化的機制**。
> 同一步驟補上了這條保留留下的家族層級問題：**93.5%** 的細胞株對三個都不依賴，
> 但 **93.25%** 的細胞株**同時表現**三個，**34 個譜系全部**如此 ——
> 所以**標的層面沒有腫瘤專一的窗口**，腫瘤專一性只能靠遞送或靠下游。
> 小鼠層級：三個小 MAF 全剔除是胚胎致死（PMID 22158967），
> `Mafg`／`Mafk` 複合剔除有多重缺陷，含血小板低下（PMID 36092713）。
>
> **保留二：結合劑對 MafG 不具選擇性。** 在含 7 個 bZIP 標的的檢定盤上，設計品可明確區分
> small Maf 與 AP-1、BACH1，但**無法區分 MafG、MafF、MafK**
> （99 殘基片段，相同度 85% / 76%，結構域邊界完全一致）。三個共摺疊模型所給出的
> on-target 與 off-target 差距落在 −0.011 至 +0.051 之間。
> 因此應視為**small Maf 家族結合劑**。這條保留要求的毒性重寫，在步驟 340 補做完成，
> 結果寫在上面的保留一與報告 2.64 節。
>
> 而這條保留有一件事擔心錯了方向。這個設計長期以來是用「對 AP-1 的邊際」評分的，
> 而實測親和力說：小 MAF 與 Jun 家族**本來就不配對** ——
> Jun 家族 0/4、Fos 家族 0/3、大 MAF 0/4；
> 反觀小 MAF 之間 3/3、對 BACH 4/4、對 NFE2 類夥伴 8/8
> （`Reinke et al.`, *Science* 2013，Kd < 5000 nM 算會結合）。
> 而窮舉出來的最佳設計對 Jun 家族 **+14.1**、對 Fos 家族 **+6.65**（正值 = 不利於結合）。
> **所以那條規格在「被量過的那個軸」上不花成本，而本專案為它改了三輪分子**（2.62 節）。
> 只在耦合能這個軸上不花成本：要把埋藏 Asn 在**摺疊穩定度**上的代價量出來，
> 三次嘗試全部失敗，因為那個軸沒有可校準的實測真值（2.65–2.68 節）。
> 而最佳設計帶五個核心 Asn，36 條實測鏈最多三個 —— 它落在手上這份資料的範圍之外。
>
> **真正避不開的代價是機制性的，不是脫靶。** 佔住小 MAF 的拉鍊面，
> 就同時拆掉小 MAF 與 NFE2 類（8/8）、BACH（4/4）以及小 MAF 彼此（3/3）的配對。
> 拆掉 `MafG`×NRF2 **正是這個藥想要的**；同一塊面連著的其他配對是免費附帶的，
> 而且在每一種細胞裡都附帶 —— 那是**毒性問題**（保留一），不是目標函數問題。
> 實測耦合能顯示這個家族專一性住在一兩個 `a` 位的 Asn 配對上，而不是住在另一塊面上 ——
> 這也正是「改打 extended homology region」換不到小 MAF 專一性的原因：
> 那一段是整個 MAF 家族共有的（2.63 節）。

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="results/figs/structures.dark.svg">
    <img src="results/figs/structures.light.svg" width="800" alt="Three views of the MafG interface: the crystal structure with NRF2 and DNA, the binding energy cost per position, and the designed binder on the same face.">
  </picture>
</p>
<p align="center"><sub><b>圖 4 — 同一介面的三種視角。</b>a 晶體結構 7X5E：MafG（藍）與 NRF2（橘）結合於 DNA 之上；b 各位置移除側鏈所需付出的結合能（191 個位置的丙胺酸掃描）；c 所設計的 90 胺基酸結合劑（綠）落在同一面。a、b 取自晶體座標，c 的結合劑則為預測後疊合而成。</sub></p>

最佳設計是一個 **90 殘基的迷你蛋白質**，通過**全部四項濕實驗校準門檻**（門檻取自 3,766 個經實驗測試的結合劑）：

| | ipSAE（平均 ± 標準差） | ipTM | 介面誤差 | pLDDT | 通過 |
|---|---|---|---|---|---|
| **最佳設計** | **0.611 ± 0.020**（最佳取樣 0.631） | 0.790 | 6.97 Å | 0.902 | **4 / 4** |
| 天然 NRF2（陽性對照） | 0.519 ± 0.013（最佳 0.539） | 0.713 | 9.16 Å | 0.937 | 3 / 4 |
| 亂序序列（陰性對照） | 0.003–0.020（最佳 0.013–0.076） | 0.39–0.47 | 17–20 Å | 0.58–0.65 | 0 / 4 |

這五個數值都來自 5 次 diffusion 取樣。ipSAE 這道門檻（0.61）依校準論文的做法以**最佳取樣**判定；
最佳設計的**平均值**僅高於門檻 0.001，因此這一項屬勉強通過，另外三項則有明顯餘裕。

```
LAAGGSVDTEKLAELQKKLEEMELELAKMQQELAELQKELEKLQKELAEAEAEMKAAGIPAKLSEEERARLLHWAALVEAPLHRVRRRPL
```

### 檢定紀錄

報告逐列記錄 251 項檢定並標明判定，其中 51 項是我自己發表後又撤回或更正的結論。
其餘為我提出後被否決的假設、發現並修正的方法陷阱、受質疑後維持的結論，以及檢定力不足者；
逐類數目與完整表格見報告與展示頁。

三個獨立的假象出自同一個原因：前景組與背景組在長度或鹼基組成上並不相同，依序為 motif 長度、
GC 含量與 peak 寬度。每一次都得到表面乾淨而實際錯誤的結果。

### 限制

- **僅有兩位病人。** 公開資料中不存在第三例病人來源的 MCL 多體學資料。我嘗試補救，結果反而使問題更為嚴重，以下照實報告。BLUEPRINT 具備 5 位原發 MCL 病人、GRCh38、開放下載、6 種組蛋白標記與 RNA-seq，但在比較任何 peak 之前先做了表現量把關，而 `SLC7A11` 為 **0.07、0.20、0.01、0.05、0.16 FPKM：0/5 高於 1**。陽性對照通過得十分明確（`CCND1` 214–693 FPKM，即 t(11;14) 的定義性易位），檢體純度良好（`MS4A1` 611–1,560、`CD3E` 0.94–6.43），且模組其他成員全部正常表現（`GCLC` 4–12、`GPX4` 45–80、`SLC3A2` 55–138），因此這是 `SLC7A11` 專有的現象，而非檢體品質造成的假象。此處有一項有證據支持的限定：五位病人全部取自靜脈血、3/5 為 `SOX11` 陰性，亦即以白血病型非淋巴結 MCL 為主，與淋巴結組織型屬不同亞型；兩位 `SOX11` 陽性者的 `SLC7A11` 確實排名第 1、2（0.20、0.16），但其數值仍等同於零。這是這條軸線上所做過最強的外部檢定，而其結果指向相反的方向。我接受兩項後果：此一宣稱須限定於 `SOX11` 陽性的淋巴結型 MCL；而「200 倍」是兩個小數值的比值（本研究的 0.206 mean log1p-CP10K 對配對正常細胞的 0.0009，比值之所以大是因為分母近乎零）。真正足以定案的世代（`SOX11` 陽性、組織來源、且與本研究兩位病人無關）在現今的公開資料中並不存在。
- **第二個獨立世代完全無法檢定這個基因，而檢定的過程還揭露了我自己對照組的一項混淆。** `GSE303064`（19 個可用樣本、scRNA，其中 18 個的惡性細胞 `SOX11` 升高，正是 BLUEPRINT 所缺的那個亞型）在讀取任何數字之前即完成預先註冊，並設定了一道可偵測性門檻：偵測不到即判為 `no_power`，不得寫成陰性結果。該門檻**未通過**：`SLC7A11` 在惡性細胞的偵測率中位數僅 **0.43%**，僅 2/19 個樣本達到 5%。液滴式 3' scRNA 無法捕捉這段轉錄本，而檢定力自始不存在一事，更換任何統計量都無法補救。此外，事先註冊的泛表現陰性對照 `RPL13A` **未通過**（+0.428、19/19 個樣本、*p*<sub>adj</sub> = 6.1×10⁻⁵），因此我追查原因：`CCND1` == 0 的細胞不僅是非惡性細胞，其**定序深度也較淺**：惡性細胞的 UMI 為其 1.456 倍（範圍 1.09–2.56，19/19 皆大於 1）、偵測基因數為 1.27 倍，而 CP10K 縮放並不會補回 dropout 所造成的零值。五個泛表現基因在 19/19 個樣本中全部同向偏高（`TMSB4X` +0.555、`RPL13A` +0.428、`RPS6` +0.412、`ACTB` +0.384、`GAPDH` +0.350，每一個 *p* = 3.8×10⁻⁶），且假訊號的大小跨樣本追隨定序深度的差異（Spearman *r* = **0.705**、*p* = 0.00074）。此**而後續兩支把這個診斷本身推翻了。** 把每顆細胞降抽樣到相同的 800 UMI（步驟 242），偏移幾乎沒動（`RPL13A` 剩 0.99、`ACTB` 1.11）→ 它從來不是深度假象，步驟 231 量到的相關是真的，但不是機制。換成「惡性細胞轉錄體更集中」的組成性解釋（步驟 243），方向還相反（熵差 +0.0276，只有 4/19 為負）。而決定性的是保留驗證集：以五個高表現參考基因當錨點正規化後，五個**沒參與正規化**的標準參考基因**彼此不同意偏移的方向** —— `EEF1A1` +0.133（17/19 正），而 `PPIA` −0.090、`HPRT1` −0.151、`YWHAZ` −0.143 全部是 **0/19 正、padj 1.1×10⁻⁴**。這是隨表現量傾斜的系統性差異，任何以單一尺度因子為前提的正規化都修不掉。**判定：這個對比不可解讀，任何方向的差值都不可採信。** 我因此撤回先前寫的「下降的結論是逆著偏誤所以保守」—— 偏移既然不是全域朝上，就沒有逆著偏誤這回事，所以步驟 41 從這個對比得到的結論**全部降級為未決，包括下降的那些**。
- **在修正後的規格下，兩個設計品都不合格 —— 而主候選唯一的破口，正好落在這個病實際在用的那個 AP-1 因子上。** 負責人選定「`MafG` + `MafK` 雙覆蓋、不得交叉反應到 AP-1」之後，既有的特異性盤答不了後半句：六個 AP-1 成員裡只有 `JUN` 與 `FOS` 測過。補上四個缺的成員（44 個複合體、每個 20 取樣、門檻在讀到分數之前就固定）之後，`D1_best` 的覆蓋輕鬆通過（`MafG` *z* = 5.97、`MafK` *z* = 10.22），六個 AP-1 成員裡五個安全低於天然夥伴 —— 相對天然 NRF2，`JUN` −2.34、`JUNB` −2.79、`JUND` −2.85、`FOS` −3.33、`FOSL2` −2.31。唯一的違反是 **`FOSL1`：10.61 對天然夥伴的 9.74，超出 +0.87**。`D2_second` 違反兩次而且嚴重得多（`FOS` +8.71、`FOSL2` +2.51）。有兩件事讓這不只是一次失敗的檢定。第一，這個破口原本**看不到**：舊的七標的盤會讓 `D1_best` 通過。第二，`FOSL1` 是這兩個腫瘤裡**唯一**活性真的改變的 AP-1 成員（+0.518 與 +0.612，兩位捐贈者同方向），所以設計品唯一的 off-target 破口恰好坐在腫瘤正在使用的那個因子上。我把這讀成風險而不是加成：`FOSL1` 普遍表現，而這個設計的目的是經由 small Maf 阻斷 MARE 依賴的轉錄，不是去隔離 AP-1；相反的讀法記錄為推測，沒有資料支持。規格現在第一次有了一個具體的修正目標：把 `FOSL1` 壓到 9.74 以下，同時維持 `MafG` 與 `MafK`，差距只有 +0.87。
- **設計理念過不了自己的標的檔案：small Maf 家族部分冗餘。** 選這個標的的論述是「AP-1 與 BACH1 的讀取因子彼此冗餘，但收斂到唯一一個必要夥伴 `MafG`」，而 `MAFG` 自己從來沒有被檢查過。在 1,103 株 DepMap 細胞株裡，`MAFF` 與 `MAFK` 表現較高的株**較不**依賴 `MAFG`（Spearman *r* = +0.0776、*p* = 0.00998；對照 1,000 個隨機基因的經驗 *p* = **0.0190**；單獨 `MAFK` *r* = +0.0936、*p* = 0.00187）。接著步驟 237 的互惠性檢定顯示這個緩衝**只有一個方向**：`MAFG` 表現量**不**預測對 `MAFK` 的依賴性（*r* = −0.0612、經驗 *p* = 0.939），對 `MAFF` 也不（*r* = −0.0104、*p* = 0.731），而 20 對隨機基因**沒有一對**通過同樣的互惠檢定，所以這個檢定有特異性。分層之後效應量很小：`MAFK` 表現最低與最高三分位之間，`MAFG` 的 gene effect 只差 **+0.013**，而「有依賴」的門檻是低於 −0.5。所以冗餘是真實的、單向的、而且量很小 ——「唯一必要夥伴」作為絕對說法不成立，但這條路沒有死，它需要同時壓住 `MafK`。它仍然把設計目標反過來：特異性盤把「也黏 `MafF`／`MafK`」當成要最小化的 off-target，但若三者可以互相替代，**交叉反應就是必要條件而不是缺點**。兩個限縮必須一起寫：*r* = +0.0776 只解釋約 0.6% 的變異，所以這是部分冗餘而非完全可替代；而表現量是蛋白質活性的弱代理 —— 真正的檢定是雙重剔除，單基因 CRISPR 篩選做不到。檔案**沒有**找到的是其他否決理由：`MAFG` 在 1,178 株裡只有 **2.5%** 依賴（`RPL13A` 對照是 100%），而族群遺傳學的受限程度也不構成否決 —— LOEUF **0.636**，而這個病裡三個已上市的標的**全部更受限**：`BTK` 0.183、`IKZF1` 0.328（lenalidomide，已在 MCL 核准）、`BCL2` 0.333。家族內的風險是不對稱的：`MAFF` 完全耐受功能喪失（LOEUF 3.386），而 `MAFK` 比 `MAFG` 更受限（0.516）。`MAFG` 也是普遍表現，34 個譜系全部中位 > 1，所以窗口是對分化配對的正常 B 細胞而言，不是對全身而言。
- **腫瘤新開的可及性不寫在局部序列裡，而且有四條獨立證據這麼說。** 腫瘤打開的那些元件，在序列上不是一個可區分的類別。用 DNA 語言模型（Nucleotide Transformer 500M）把 2,417 個新開 peak 與 2,417 個寬度／GC 配對的穩定 peak 嵌成向量，交叉驗證 AUC 是 **0.5071**，落在置換虛無 0.5000 ± 0.0117 之內（經驗 *p* = **0.28**）。這個陰性結果能被解讀，唯一的理由是事先指定的陽性對照**通過**了：同一個嵌入、同一個探針把近端（< 1 kb）與遠端（> 50 kb）peak 分到 **AUC 0.8906**。雙核苷酸保留打亂後是 0.5059，所以模型讀的不是組成。這與樣式計數一致（經驗 *p* = 0.796），也與 22 份全基因組在整條軸線上只有一個同義突變一致。但 AlphaGenome 的全飽和突變顯示 MARE 核心對預測可及性**確實有因果**（motif/flank 比值 2.19、2.54，`MAFG` 啟動子 2.96）。合起來是：**序列是必要的，但不是區別所在。** 讓這些元件可以被打開的文法，在腫瘤沒有打開的 peak 裡一樣多，所以原因在反式 —— 因子的可用量與染色質狀態 —— 而這裡沒有致病變異可找。
- **這條軸線不是這兩個腫瘤最大的調控事件。** 步驟 238 把每一個轉錄因子按「腫瘤 vs 配對非腫瘤」的 regulon 活性變化排序，兩位捐贈者各自算，並且用**全基因組分布的百分位**當統計量而不是方向一致性 —— 只有兩位捐贈者，方向一致純機率下就有一半會發生。MARE 軸的成員**沒有一個**進入全域前 15 名。榜首是第二類抗原呈現的整套機器，而且在兩位捐贈者都強烈下降：`RFX5` −3.26／−2.65（第 99.9 百分位）、`RFXAP` −3.40／−2.64、`RFXANK` −3.26／−2.61、`CIITA` −2.39／−2.01。這些量級是軸線上最大變化（`FOSL1`，約 +0.5～+0.6）的 **4–6 倍**，而且與外部世代 19 個樣本裡有 17 個出現的身分模組下降一致。軸線內部只有 AP-1 過關，且只靠 `FOSL1`；`MAFG` 自己的活性幾乎不動（百分位 33.8 與 **0.1**，其中一位的 delta 是 +0.0003）—— 這讓它成為**恆定的接口**而不是變化的來源，既是它適合當標的的理由，也是因果不在它身上的理由。這不否證 `SLC7A11` 的故事，但它修正了本報告的重心：主導事件是免疫逃脫，MARE 軸是較小的支線。一個限縮：陰性對照整體通過，但 `E2F1` 與 `MYC` 也偏高，所以這個量有一部分在追增殖。**第二個、而且更大的限縮（2026-12-04 新增）**：上面那個排名是對**全基因組**虛無算的，而後續三步把它的對照拆開檢查。步驟 349 用表現量配對的隨機基因集當對照、看起來確認了它，但其中三條證據**已撤回**——它的校準關卡是一個排名恆等式，對任何輸入都回同一個數。步驟 353 裝上有效的校準，事先寫定的深度規則觸發，所以**深度混淆未排除**。步驟 354 把參考換成 **722 個其他真實 regulon**（它們帶有隨機基因集缺少的共調控結構）：在非腫瘤細胞夠多的那位病人身上，真集排在第 **2.7701** 百分位，**不在前 1%**，而且這個檢定自己的檢定力關卡不過。真正的重點是參考的離散度 **9.8063**——隨機基因集低估了共調控集合該有的變異，正是 Wu & Smyth（2012）對「競爭式＋基因重排」檢定的預測。所以：這四個 regulon 在這兩位病人身上依那個統計量確實排最前面，但「它們比其他真實調控程式更特別」**沒有被證明**，深度混淆也**沒有被排除**。細節見檢定紀錄第 247、250、251 列。
- **`MAFG` 元件獲得協同性卻失去開放度。** 目前沒有解釋。我最初的解釋出自寬度假象，已撤回。
- **遞送問題依設計排除於範圍之外。** 90 殘基的蛋白質無法自行穿過細胞膜，所有設計均預設可到達細胞核。
- **結構模型無法為蛋白質–DNA 介面上的單點突變評分。** 24 個突變中 0 個高於雜訊地板，基線已飽和。
- **蛋白質–蛋白質介面同樣不能用它來排名。** 以實測結合能校準過的正交模型重跑後，其排名與本研究的互不相關（Spearman +0.17, p = 0.58）。共摺疊分數只能指出「哪些位置位於介面上」，不能指出「哪個突變較為嚴重」。
- **結合劑是家族結合劑，而非 MafG 結合劑。** 見前述保留二。決定性的實驗是為期一週的 SPR，分別測定 MafG、MafF、MafK。步驟 340 補做了由此而來的家族層級毒性推理：沒有任何單一小 MAF 是遺傳依賴（93.5% 的細胞株對三個都不依賴），但三個幾乎處處同時表現（93.25% 的細胞株、34 個譜系全部），所以**標的層面沒有腫瘤專一的窗口**；小鼠身上三個全部剔除為胚胎致死（PMID 22158967）。實測親和力也把選擇性問題換了一邊：小 MAF 與 AP-1 **從不配對**（Jun 與 Fos 家族合計 0/7），所以那條規格不花成本 —— 避不開的是「同一塊拉鍊面同時連著小 MAF 與 NFE2 類、BACH、小 MAF 彼此的配對」。
- **`MAFG` 在任何情境下都不是遺傳依賴。** 見前述保留一。
- **共摺疊模型在這個標的上彼此矛盾。** 在特異性檢定盤上，Boltz-2 自身的陰性對照對 MafK 得到 0.647，幾乎與真正的設計品相當，因此它所判定的「無選擇性」不可採用。ESMFold 的複合體模式則是**陽性對照失敗**（天然 NRF2 對 MafG 僅 0.060，設計品 0.466），因此它只能用於單體可摺疊性。Chai-1 兩個對照均通過，是本研究採信的模型。
- **最佳設計同時也是最不易自行摺疊的一個。** ESMFold 單鏈 pLDDT：領先設計為 0.735，而被 Boltz-2 判為失敗的另一個設計為 0.781，天然 NRF2 為 0.808。其殘基中僅 51% 的 pLDDT 高於 0.70。一個僅在結合時才形成構型的分子，表現與純化都更困難，也更容易聚集。
- **人類遺傳學無法檢定這些元件。** 跨 GTEx（3 個組織）與 18 組分選 B 細胞／LCL eQTL 資料集（超過 4,000 位捐贈者），`SLC7A11` 在整個 500 kb 視窗內僅有 4 個精細定位的 credible-set 變異，`MAFG`、`SLC3A2`、`GCLM` 則為零。落在元件內的為 0 個，但前景僅有 2,517 bp，此一設計最小只能偵測到 4.4 倍的富集，因此這是檢定力不足，而非陰性結果。該項適當的檢定其後已完成，結果同樣是檢定力不足。記憶 B 細胞的 caQTL 並未收錄於 eQTL Catalogue，而由作者自行發布於 Hugging Face（`anglixue/TenK10K_multiome`，CC-BY-4.0，n = 913）。五個 `SLC7A11` 元件與 `MAFG` 的 MARE 在記憶 B 細胞中**都有對應的受測 peak**，且每一個的 q 值都 ≥ 0.983。但整個資料集中 chr4 僅有 **301 / 14,998 個 peak（2.01%）** 達顯著、chr17 僅 374 / 15,389（2.43%），因此六個元件在基礎率下的期望命中數為 0.125，觀察到 0 個即等於基礎率本身，不構成證據。作者自己的 caQTL→eQTL SMR 在 28 種細胞型別中對 `SLC7A11` 與 `MAFG` 同樣是 0 命中。以上已自下載的檔案獨立重現（基礎率與各元件的 q 值皆吻合）。因此結論是：細胞型別與檢定方法都正確，檢定力則自始不存在。`results/180_bcell_eqtl.json` 的 `caqtl_note` 仍記載「尚未釋出」，該敘述已由 `results/206_external_validation_scouting.md` 取代。
- **細胞株是這條軸線的不良模型。** 三個 DepMap MCL 細胞株的 `SLC7A11` 表現量全部**低於**中位（第 44、17、12 百分位），而病人腫瘤為配對正常 B 細胞的 200 倍。任何與胱胺酸或鐵死亡相關的實驗若以 JVM-2、MAVER-1、Z-138 進行，很可能得到一個沒有意義的陰性結果。而且問題比「不良」更為尖銳：細胞株所模擬的是相反的情形。在 1,103 個細胞株中，真正需要這個模組的是表現量最低的那些：基因自身表現量與自身 CRISPR 效應的相關性為 `GCLM` +0.166（594 個隨機基因中的第 99 百分位）、`GCLC` +0.135（98）、`SLC7A11` +0.104（96），而在 B 淋巴系細胞株內 `SLC7A11` 更達 +0.357。全基因組的背景則為反方向（中位 −0.0123、僅 41.9% 為正、Wilcoxon p = 1.2×10⁻⁵；打亂細胞株標籤後回到 −0.0038），因此這是該模組真實的性質，而非假象。而病人腫瘤的表現量為配對正常 B 細胞的 200 倍。三個獨立分析各自得出這項警告，且它適用於整條軸線，而非某一個候選基因。
- **B 細胞限制目前仍無機制解釋**，且我自己提出的一個機制其後已撤回。範圍比以往清楚：`SLC7A11` 依賴性在 B 系非漿細胞株為 12/53（22.6%），而漿細胞骨髓瘤 0/19、T/NK 0/18、髓系 1/42、非造血 5/1,043（淋巴系內部 Fisher p = 6.4×10⁻⁴、經驗 p = 0.016），且需求定位於「從頭合成穀胱甘肽」這一段，其中 **`GSS` 是一個全新的模組成員**（B 細胞株 6/7 依賴、OR 143、經驗 p = 0.003），將 `SLC7A11`→`GCLC`→`GCLM`→`GSS` 補成完整一條。但「B 細胞缺乏 FSP1 備援手臂」這個模型並不成立：髓系細胞株的 `AIFM2` 是所有群組中**最低**的（中位 z = −1.02），卻只有 2.6% 依賴；而在非造血細胞株內，`SLC3A2` 的表現量預測依賴性的能力與 `AIFM2` 相當（r = +0.133 對 +0.134）。selenocysteine 手臂（`SCLY`、`SEPSECS`、`SEPHS2`）是目前最好的剩餘假說，有兩個獨立篩選收斂到它，但該篩選**沒有任何基因通過族系錯誤率門檻**，因此它是一個有待濕實驗檢驗的假說，而非結果。
- **限制胱胺酸供應並非正確的槓桿**，而其原因可以說明清楚。人類代謝的通量平衡模型（Human-GEM，已通過四道門檻：化學計量恆等式，實測 0.5170 對預期 2×0.208 + 0.101；必須歸零的 fail-stop；硫酸鹽檢查；以及「敲除 `SLC7A11` 必須確實產生效果」）顯示：降低胱胺酸會使 xCT 變得更不必需，而非更必需，因為胱胺酸一旦減少，轉硫途徑的相對貢獻便隨之上升。能使 xCT 成為絕對必需的槓桿是關閉轉硫途徑，而在 B 細胞中它本來就是關閉的（`CBS` 在 46 個正常狀態中 0 個高於 0.1、`CBSL` 0/46、`CTH` 1/46）；關閉之後敲除 `SLC7A11` 將**在每一個胱胺酸濃度下損失 100% 的穀胱甘肽產能**。培養基中的游離半胱胺酸只能抬高上限，在 0.2 mM 之下仍損失 67.5%。實務推論是：**xCT 抑制劑若要有效，必須同時阻斷游離半胱胺酸的供應。** 這是化學計量層面的陳述，而非細胞生物學層面的陳述，須以胱胺酸限制培養基 ± 半胱胺酸回補加以檢定。
- **但此機制無法解釋譜系限制。** 我提出預測、進行檢定，結果失敗。若「缺乏轉硫途徑」是鑑別因子，則全 DepMap 中轉硫表現量越低者就應越依賴 `SLC7A11`。實際並非如此：1,103 個細胞株的 Spearman r = **−0.030**（p = 0.32，**方向且相反**）；1,012 個非淋巴系細胞株內 r = −0.054；相對於 1,999 個隨機基因的虛無分布，經驗 p = 0.789；而陰性對照 `RPL13A`（每一個細胞株都需要的核糖體基因）的相關性**還更強**（r = +0.059）且方向正確。那個看來有希望的群組差異（依賴者轉硫分數 2.322 對 2.865，p = 0.034）可以完全由譜系組成解釋，因為淋巴系本來就較低（2.249 對 2.899，p = 0.0066）。因此 OR 26.6 的 B 淋巴系限制目前仍無機制解釋。
- **分子動力學這項讀數不具鑑別力**，因此兩個方向的結論都無法支持。這是對本文件早先說法的撤回。每個系統三個 10 ns 重複，原生接觸比例在 MafG 上為 0.875 ± 0.020、在 MafK 上為 0.892 ± 0.009（ΔQ = −0.016），看來像是對「無選擇性」的獨立確認。但事前指定的陰性對照顯示，打亂序列的設計品維持在 Q = 0.890，與真正的設計品無法區分。一項連打亂序列都無法排除的讀數，不能支持任何關於選擇性的結論，因此該 ΔQ 作為證據已撤回。`scripts/190_md_interface.py` 的門檻判定回報 `A5_assay_cannot_discriminate`，自動取消了 67 GPU 小時的延長計算。這個教訓可以推廣：自共摺疊預測出發的 10 ns MD，是對該預測的穩定性測試，而不是結合測試，因為「原生接觸」是以預測的姿態定義的；若預測器也把打亂序列擺成接觸狀態，短時間的 MD 就會讓它維持在那裡。而要得到連這個結論，都必須先修正一個週期影像錯誤，它使 MafK 的三個重複看起來根本沒有介面（`enforcePeriodicBox` 預設開啟，每個分子各自折回盒內，兩條仍在接觸的鏈會被讀成相距 3.5 nm）。修正由 `scripts/193_md_validation.py` 驗證：整數盒向量平移的不變性達 1×10⁻⁶ nm，400 個 1.5–5.0 nm 的人工剛體分離全部回報 Q = 0.0000。

### 報告

五頁，依計算生物學論文格式撰寫，並符合作業要求的配置：兩頁逐項重新檢視
Massoni-Badosa 等人的主張，兩頁為上述延伸分析，一頁放全部圖表。方法段涵蓋兩節，放在第 2 頁
下半，其第一段是圖譜來源：Zenodo record 8373756，以及由 `scripts/118_atlas_provenance.py`
自下載的捐贈者表數出的 17 位捐贈者（不是從論文正文抄）；參考文獻放在第 4 頁下半。

| 檔案 | |
|---|---|
| `FINAL_REPORT.html` | **繳交的報告**，英文版。以瀏覽器開啟；需紙本時列印為 PDF。 |
| `FINAL_REPORT.zh.html` | 同一份報告的中文版。 |
| `notebooks/compile_report.ipynb` | 彙整報告所用結果與圖表的 Jupyter notebook。 |
| `REPORT_v3.md` | 加長版，含全部 251 項檢定紀錄（中文）。 |
| `docs/FOR_STUDENTS.md` | 同一份研究的國中生版（中文），含我自己抓到的錯誤。 |
| `docs/MAIN_LINE.md` | 主線彙總：只收目前站得住的正向結果，每條附數字與出處檔（中文）。 |

兩個語言版本都由同一份雙語來源 `docs/report_mainline_template.html` 經
`scripts/117_build_mainline.py` 建置；它是把另一個語言的元素**切掉**，不是用 CSS 隱藏，
所以每個檔案只含一種語言。論述以**方法**為主體——分化配對的對照、必須先通過才能定義該對照的
「被釘住」檢定、換對照的平行臂、事先註冊的門檻與有檢定力的陰性對照，以及代替不存在之複製世代的
外部序列模型。它所報告的生物學是一個樣本數為二的假說，這點寫在摘要、圖 1c 與討論裡。

建置時會跑過所有閘門（含 `scripts/115_claim_provenance.py`），因此只要任何一個數字無法對應到
「未被推翻的結果檔」，報告就建不出來。其中三張圖是新的，由 `scripts/116_fig_mainline.py` 直接從結果檔產生：

| 圖 | 畫的是什麼 | 讀自 |
|---|---|---|
| 圖 1 | 分析管線；按病人拆開的 `SLC7A11` 窗口；各層證據的樣本數 | `results/110_revisit_fig7.json`、`results/345_rewiring_arms.json`、`results/347c_slc7a11_by_patient.json`、`results/234_mafg_dossier.json` |
| 圖 3 | 49 個獨立富集 motif 群依家族分佈；六條換對照手臂的 AP-1／MARE 富集；多峰判定 | `results/336_motif_groups.json`、`results/345_rewiring_arms.json` |
| 圖 5 | 讀取者收斂到 MafG；標的檔案四道篩與判定；LOEUF 與已核准標的比較；介面的約束與逃脫容忍度 | `results/234_mafg_dossier.json`、`results/figure_data_v4.json` |

五頁放不下、改放在這裡的細節：

- **DepMap 的選擇性，逐基因列出。** 報告只給範圍，這裡是數值，來源為
  `results/09_depmap_mcl_dependency.csv`。欄位依序為三個 MCL 細胞株（JVM-2、MAVER-1、Z-138）
  的 gene effect、其他所有譜系的 gene effect、選擇性 *z*，以及該基因加上 "mantle cell lymphoma"
  的 PubMed 計數：`SLC7A11` −0.441 對 0.073、*z* −2.89、1 篇；`GCLM` −0.443 對 −0.040、
  *z* −2.74、0 篇；`AIFM2`／FSP1 −0.316 對 0.006、*z* −2.60、0 篇；`SLC3A2` −1.108 對 −0.495、
  *z* −2.18、0 篇；`GCLC` −0.384 對 −0.066、*z* −1.65、0 篇。五個基因裡有四個完全沒有 MCL 文獻。
  該選擇性屬 B 淋巴系而非 MCL 專屬，而且上面「細胞株模擬的是相反情形」那條警告適用於其中每一列。
- **五頁放不下的數字。** 出自 2.6 節：語言模型把晶體算出的 15 個 DNA 結合殘基中的 14 個排進前 20 名
  （*p* = 8.3 × 10⁻¹¹）；FSP1 介面為 26.5 對其餘位置 56.3；MafG 介面只容許 **10.5%** 的取代，
  全蛋白質為 42.4%；`MAFF`／`MAFK` 的冗餘相關只有單向，且量值很小。出自外部檢定：被破壞的 `MAFG`
  啟動子 MARE 位於 −769 bp，Bonferroni *p* 為 1.3 與 3.1 × 10⁻⁴；陽性對照 `HMOX1` 得分 2.18×；
  已撤回的基線檢定原始效應為 26–30 倍，經寬度配對後反轉為 0.55×。

- **三個假象，同一個原因。** 本專案三個獨立的假象出自同一件事：前景組與背景組在長度或鹼基組成上不同
  （依序為 motif 長度、GC 含量、peak 寬度）。每一次都得到乾淨、巨大、看似可以發表的效應，而每一次都在
  把背景就該變數配對後瓦解；第三次更是在公開之後才被發現。效應大小無法說明一項比較是否公平，而背景集
  的選擇是建模決定，不是技術細節。
- **六條換對照手臂**（步驟 345）分別是：沿用的九個正常狀態（AP-1／MARE 1.25×）、同樣九個狀態的第二個
  隨機種子（1.21×）、腫瘤實際對到的四個狀態（1.16×）、只用 ncsMBC（1.21×）、論文所指區間（1.14×），
  以及刻意選錯的生發中心狀態（1.17×）。每一條在十四次檢定的 Bonferroni 校正後都顯著，干擾素訊號也每條
  都在，所以兩項發現都不是單一對照選擇造成的。
- **活化這個問題為何仍未解決。** 用外部 BCR 刺激資料（Calderon 2019，步驟 347b）把位點分層的結果是
  「沒有檢定力」，不是陰性：兩套 peak 只對得上 38%，而「與活化無關」那一層只有 177 個 AP-1 條目，
  低於事先註冊的下限 300。扁桃體的「NBC early activation」也不能當活化對照——在那條軸上它和靜止的
  初始 B 細胞一樣。
- **圖 3c 的多峰判定**是「最大間隔 ÷ 主群標準差 = 0.6684」對上 *n* = 49 模擬出的臨界值 1.4712，
  因此富集的這一組是一個區塊，不是兩個。舊規則（最大間隔 > 整體標準差）不採用：它沒有按 *n* 校正，
  而且對真正的雙峰幾乎沒有檢定力。
- **11 位病人的外部世代為什麼不在「7 位病人」的分母裡。** 圖 1c 把 `GSE303064` 列為一層證據、
  *n* = 11 位病人，而報告寫 `SLC7A11` 窗口在檢視過的 7 位病人中只有 1 位看得到；兩者不衝突。
  那個世代事先註冊的可偵測性門檻**沒過**，所以它對這個基因給的是「無檢定力」而不是陰性：
  `SLC7A11` 在惡性細胞的偵測率中位數只有 0.43%，19 個可用樣本只有 2 個達到 5%。
  那 7 位是兩例腫瘤 multiome 加上 BLUEPRINT 的五位 bulk 病人，也就是這個基因量得到的那些。
  **連帶更正（2026-12-05）**：測試記錄第 63 列把這 19 個樣本寫成「19 位獨立病人」。
  GEO 的系列描述（NCBI E-utilities，`esummary db=gds` uid 200303064）寫明 `GSE303064` 是
  **11 位 MCL 病人**的 20 個初診和／或復發樣本，所以樣本彼此並不獨立——同一位病人同時貢獻兩個時間點。
  該列的判定（`no_power`）與 *n* 怎麼算無關；帶有同一個誤述的預先註冊是歷史文件，不回頭改。
  **這件事的影響不只那一列。** 測試記錄第 64、78 列與上面那段深度混淆的敘述，都把 19 個樣本
  當成獨立單位算 p 值（五個泛表現基因各 *p* = 3.8×10⁻⁶、保留三基因 *p*<sub>adj</sub> = 1.1×10⁻⁴、
  深度相關 Spearman *p* = 0.00074）。病人數上限只有 11，所以**那些 p 值被高估了，有效樣本數列為
  `Unknown`**：本機沒有樣本對病人的對應表，重算會是一支新的分析，本專案沒有做。
  方向與幅度不受影響——19/19 同向在任何子集上都成立，所以按病人算也成立——判定也都不改；
  受影響的只有「記錄有資格說它多顯著」。兩份交件報告都沒有引用這些 p 值。
- **頁數檢查做兩次**：估算器 `scripts/113_estimate_pages.py`，以及真實 Chromium 渲染
  `scripts/114_render_check.py FINAL_REPORT.html FINAL_REPORT.zh.html`。兩者都回報每語言五頁 A4。
  渲染用的機器**連樣板指定的字型都沒有**（Charter／Georgia／Helvetica 全缺，中日韓字型更是一套都沒有），
  所以兩個語言都是用替代字型量的。讓「五頁」站得住的不是量一次，而是量**容忍度**：
  `scripts/114_render_check.py --tolerance` 對文字加 `letter-spacing` 把每個字加寬，
  代表讀者那台機器的字型比較寬；而該加多少**依語言不同**，因為兩邊的風險差了一個量級。
  拉丁的風險是幾個百分點，英文版在 **+2%** 下仍是五頁（最滿頁 269.3 mm，一頁放得下約 273 mm）。
  中文的差距不是幾個百分點：替代字形的中文字寬只有 **0.60 em**，而真正的中文字型是全角 1.0 em，
  所以該測的是 **+0.40 em**——正好把每個字補回全角。中文版在那裡也是五頁（最滿頁 262.0 mm），
  +0.45 em 仍是五頁。樣板的行高全是無單位倍數、由字級算出，也不隨字型變；
  換字型唯一會變的量就是字寬。這才讓中文的五頁成為一個**上界**，而不只是兩個訊號剛好一致——
  不過真正的中文字型另有自己的斷行規則，中文紙本仍值得在有中文字型的機器上看一次。

---

<a name="data-sources--資料來源"></a>
## Data sources / 資料來源

All primary data is public. Nothing in this repository was generated by me at the bench.
所有原始資料皆為公開資料，本倉庫沒有任何我自己實驗產生的資料。

### Primary single-cell data / 主要單細胞資料

| Dataset | Source | Link |
|---|---|---|
| **Human Tonsil Atlas** (normal B-cell reference, 46,216 cells, 46 of 48 states used; and the MCL multiome samples M102 / M413) | Massoni-Badosa et al., *Immunity* 2024, "An atlas of cells in the human tonsil" | [DOI 10.1016/j.immuni.2024.01.006](https://doi.org/10.1016/j.immuni.2024.01.006) · Zenodo [8373756](https://zenodo.org/records/8373756) |
| **MCL external cohort** (11 patients, scRNA, used for replication) | GEO | [GSE303064](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE303064) |
| **MCL subclones** (5 patients, SingleCellExperiment with inferCNV labels) | Zenodo | [18200523](https://zenodo.org/records/18200523) |
| **MCL somatic mutations** (22 patients, whole genome) | Zenodo | [16098829](https://zenodo.org/records/16098829) |
| Additional GEO series used during exploration | GEO | [GSE184031](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE184031) · [GSE239497](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE239497) |

### Reference genome and annotation / 參考基因組與註釋

| Resource | Version | Link |
|---|---|---|
| Human genome | GRCh38 primary assembly | [GENCODE release 44](https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_44/GRCh38.primary_assembly.genome.fa.gz) |
| Gene annotation | GENCODE v44 | [GTF](https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_44/gencode.v44.primary_assembly.annotation.gtf.gz) |
| Transcription factor motifs | JASPAR2024 CORE vertebrates, non-redundant | [download](https://jaspar.elixir.no/download/data/2024/CORE/JASPAR2024_CORE_vertebrates_non-redundant_pfms_jaspar.txt) |
| Protein sequences and accessions | UniProt (REST) | [rest.uniprot.org](https://rest.uniprot.org/) |

### Structures / 結構

| PDB | Content | Used for |
|---|---|---|
| [7X5E](https://www.rcsb.org/structure/7X5E) | MafG with DNA | MafG dimer and DNA-binding interfaces; binder target definition |
| [8YOQ](https://www.rcsb.org/structure/8YOQ) | FSP1 (AIFM2), 1.79 Å, with 6-OH-FAD and NADP | FSP1 cofactor pocket; template for co-folding |
| [7OGS](https://www.rcsb.org/structure/7OGS) | IRF4 with DNA | Earlier target iteration (superseded) |

### Functional genomics and screens / 功能基因體與篩選

| Resource | Content | Link |
|---|---|---|
| **DepMap** | CRISPR gene-effect scores; MCL lines JVM-2, MAVER-1, Z-138 | [depmap.org](https://depmap.org/portal/) |
| **PIONEER2** | Interactome-wide interface predictions (9.3 GB bulk file; I stream-filtered it to 35 proteins) | [pioneer2.yulab.org/downloads](https://pioneer2.yulab.org/downloads) · preprint [bioRxiv 2025.06.09.658393](https://doi.org/10.1101/2025.06.09.658393) |
| **PubMed** | Novelty screening via E-utilities | [eutils](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/) |

### Models / 模型

| Model | Role | Link |
|---|---|---|
| **AlphaGenome 2** (Google DeepMind) | DNA sequence → chromatin and expression; saturation mutagenesis; cell-state conditioning | [alphagenome.google/api](https://alphagenome.google/api) |
| **ESM-2 650M** (Meta) | Protein language model; saturation mutagenesis of 7 proteins, 60,000+ variants | [github.com/facebookresearch/esm](https://github.com/facebookresearch/esm) |
| **Boltz-2** (MIT) | Co-folding; 110 complexes / 159 predictions. Open equivalent of AlphaFold 3 | [github.com/jwohlwend/boltz](https://github.com/jwohlwend/boltz) |
| **RFdiffusion3** (Baker lab) | Generative backbone design | [github.com/RosettaCommons](https://github.com/RosettaCommons) |
| **ProteinMPNN** (Baker lab) | Sequence design on a backbone | [github.com/dauparas/ProteinMPNN](https://github.com/dauparas/ProteinMPNN) |
| **Borzoi** (Calico) | Sequence → RNA coverage; in-silico deletion. Successor to Enformer | [github.com/calico/borzoi](https://github.com/calico/borzoi) · via [gReLU](https://genentech.github.io/gReLU/) |
| **IPSAE** (Dunbrack lab) | Interface scoring. I reimplemented the formulas and reconciled exactly against the official tool | [github.com/DunbrackLab/IPSAE](https://github.com/DunbrackLab/IPSAE) · [bioRxiv 2025.02.10.637595](https://doi.org/10.1101/2025.02.10.637595) |
| **Chai-1 0.6.1** (Chai Discovery) | Co-folding. The only one of the three co-folding models that passes both its own positive and negative control on this target, so it is the one I weight | [github.com/chaidiscovery/chai-lab](https://github.com/chaidiscovery/chai-lab) |
| **ESMFold** (Meta, via `transformers`) | Single-chain foldability of the designs. Its complex mode fails its own positive control and is therefore not used for interfaces | [github.com/facebookresearch/esm](https://github.com/facebookresearch/esm) |
| **StaB-ddG** (ICML 2025) | Binding ΔΔG from inverse-folding log-probabilities plus a thermodynamic cycle — an interface score with no co-folding confidence in it | [github.com/LDeng0205/StaB-ddG](https://github.com/LDeng0205/StaB-ddG) |
| **scVI · ContrastiveVI** (`scvi-tools` 1.4.2) | Generative single-cell models. Counterfactual and contrastive re-derivations of the differentiation-matched residual, as a check on the arithmetic one | [scvi-tools.org](https://scvi-tools.org) |
| **Human-GEM 2.1.1** (SysBio Chalmers) | Genome-scale metabolic model; flux-balance analysis of the cystine–glutathione axis via `cobrapy` | [github.com/SysBioChalmers/Human-GEM](https://github.com/SysBioChalmers/Human-GEM) |
| **OpenMM 8.6.1** | Explicit-solvent molecular dynamics and single-trajectory MM/GBSA on the designed interface (amber14 + GBn2) | [openmm.org](https://openmm.org) |

**AlphaFold 3 was not used.** Its weights require an application to DeepMind. Boltz-2 is the open model of the same class and is what I ran.
**沒有使用 AlphaFold 3** —— 其權重需向 DeepMind 申請。Boltz-2 是同級的開源模型，我用的是它。

### Calibration thresholds / 校準門檻

The binder filters are not ours. They come from published benchmarks:
結合劑的門檻不是我定的，全部取自已發表的基準測試：

| Threshold | Source |
|---|---|
| `ipSAE > 0.61` | Overath et al., 3,766 experimentally tested binders / 15 targets, [bioRxiv 2025.08.14.670059](https://doi.org/10.1101/2025.08.14.670059) |
| `ipTM ≥ 0.50`, `interface pAE ≤ 10.85 Å`, `pLDDT ≥ 0.80` | BindCraft default filters |
| `pae_interaction < 10 Å` | Bennett et al., *Nature Communications* 2023 — an independent laboratory converging on the same number |

---

<a name="ethics--data-use--倫理與資料使用"></a>
## Ethics and data use / 倫理與資料使用

This repository contains code and aggregate results only.

**Deliberately excluded from this repository:**

| Excluded | Why |
|---|---|
| Per-cell tables with cell barcodes and donor identifiers | Patient-derived. Redistribution is outside the scope of the original data use terms |
| Per-patient somatic variant calls (`chrom`/`pos`/`ref`/`alt`) | Individual-level genotype data |
| Raw sequencing data, count matrices, genome FASTA | Size, and the same considerations above |
| The 9.3 GB PIONEER2 bulk file and the 38 MB filtered extract | Redistribution of another group's dataset |
| Model weights | Size, and each model's own licence |
| API keys | Never committed. Stored outside the repository with `600` permissions |

**What is included:** every analysis script, the reports, the interactive showcase page, and results at gene level, peak level, design level or as statistical summaries.

To reproduce the analysis, download the primary data from the links above and run the scripts in numerical order. Every script states its inputs and outputs in its docstring.

**倉庫只包含程式碼與彙總層級結果。** 刻意排除：含細胞條碼與捐贈者編號的逐細胞表格、每位病人的體細胞變異位點、原始定序資料、PIONEER2 的原始與過濾檔、模型權重、API 金鑰。要重現分析，請自上方連結下載原始資料，再依編號順序執行腳本。

### Citation

If this work is useful, please cite the primary data sources above — above all the Human Tonsil Atlas (Massoni-Badosa et al., *Immunity* 2024), without which none of this exists.
若本專案有用，請引用上方的原始資料來源，尤其是 Human Tonsil Atlas（Massoni-Badosa 等人，*Immunity* 2024）——沒有它，這些都不存在。

---

## Repository layout / 倉庫結構

```
scripts/                     140 analysis scripts, numbered in execution order
                             140 個分析腳本，依執行順序編號
results/                     Aggregate results: CSV and JSON (93 MB)
                             彙總結果：CSV 與 JSON
results/figs/                Figures for the report and the showcase page (SVG, GIF)
                             報告與展示頁的圖
docs/                        report_mainline_template.html, tool notes, API application steps
                             報告模板、工具現況備忘、API 申請步驟
licenses/                    Licenses of third-party files redistributed here
                             本倉庫轉載的第三方檔案的授權副本
                             五頁課程報告，英文版（交作業用這份）
                             同一份報告的中文版
FINAL_REPORT.html           The submitted report, English, five pages (figures last page)
                             主線版五頁報告，英文版（圖全部在最後一頁）
FINAL_REPORT.zh.html        The same report in Chinese
                             同一份主線版報告的中文版
REPORT_v3.md                 Long report with every rejected hypothesis (Chinese)
                             加長版報告，含所有被推翻的假設（中文）
af3_input.md                 THIRD-PARTY: verbatim copy of AlphaFold 3 docs/input.md
                             (Google DeepMind, Apache-2.0) — see the header in that file
                             第三方：AlphaFold 3 docs/input.md 的逐字複本，出處見該檔檔首
```

**Large files / 大型檔案**：the tables and structure predictions that exceed this repository's
size budget live at <https://huggingface.co/ast-atp/Tonsil_to_MCL> — peak-level and pseudobulk
tables, the prepared target surfaces, and every co-folding and design output, which is enough to
recompute each interface metric reported here without re-running the pipeline.
超出本倉庫體積預算的彙總表與結構預測放在上面那個 Hugging Face 倉庫，可用來重算報告裡的每個介面指標。

**Not redistributed / 刻意未轉載**：`results/95_pioneer2_axis.tsv.gz` is a derived subset of the
PIONEER2 interface dataset. That dataset states **no licence** on any of its pages (checked
2026-11-22, see `docs/TOOLING_NOTES.md`), so it defaults to all rights reserved and I do not republish it here or on Hugging Face. Run `scripts/95_pioneer2.py` to rebuild it from the original
source. PIONEER2 的介面資料集**沒有授權聲明**，所以我不轉載衍生檔；用該腳本可自行重建。

**License / 授權**：CC BY 4.0 (`LICENSE`). Use freely, including commercially, with attribution.
可自由使用（含商業用途），但須標注來源。

**Third-party content / 第三方內容**：`af3_input.md` is not my work. It is a
verbatim copy of `docs/input.md` from
[google-deepmind/alphafold3](https://github.com/google-deepmind/alphafold3),
© Google DeepMind, redistributed under the Apache License 2.0 (copy in
`licenses/`). Everything else in this repository is my own.
`af3_input.md` 不是本專案的產出，是上述檔案的逐字複本，依 Apache-2.0 轉載。

### Key scripts / 關鍵腳本

| Script | What it does |
|---|---|
| `118_atlas_provenance.py` | Count donors and record the data version off the downloaded files |
| `13_assemble_reference.py` | Build the normal B-cell multiome reference |
| `15_residual_core.py` | Differentiation matching and residual calculation |
| `110_revisit_fig7.py` | Re-test the four published MCL claims (Section 1 of the report) |
| `50_mcl_atac_on_atlas.py` | Requantify MCL ATAC onto the atlas peak coordinates |
| `52_peak_gene_links.py` | Peak–gene links with an empirical null |
| `27_motif_enrichment.py` | Motif enrichment with a length- and GC-matched background |
| `71_esm_dms.py` | ESM-2 saturation mutagenesis |
| `91_alphagenome.py` | AlphaGenome 2 baseline and saturation mutagenesis |
| `92_ag_cellcond.py` | AlphaGenome 2 cell-state conditioning |
| `93_ipsae.py` | ipSAE, pDockQ, pDockQ2, LIS, and the calibrated filters |
| `95_pioneer2.py` | Stream-filter the 9.3 GB PIONEER2 file without storing it |

---

## Status / 狀態

This is exploratory computational work. Nothing here has been tested in a laboratory. Every claim is
a hypothesis with a stated confidence level and, where I found one, a stated failure mode.

這是探索性的計算工作，沒有任何結果經過實驗驗證。每一項主張都是帶有明確信心水準的假說，並在我找到時標明其失效模式。
