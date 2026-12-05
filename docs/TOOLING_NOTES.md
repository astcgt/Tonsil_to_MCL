> **繁體中文版：[TOOLING_NOTES.zh.md](TOOLING_NOTES.zh.md)**

# Tooling notes (checked 2026-11-21)

## ⚠️ Needs action from the user (time limited)

### 1. AlphaGenome 2 API key — free, but needs your Google account
- Application page: <https://alphagenome.google/api> (redirects to
  `deepmind.google.com/science/alphagenome/api`)
- **Free** for non-commercial research. The official documentation mentions no review
  waiting period.
- Once you have it, set the environment variable: `export ALPHA_GENOME_API_KEY=<your key>`
- Terms: <https://alphagenome.google/terms> (research use; the output may not be used to
  train other models)

### 2. Use-case form — **deadline 2026-11-30**
- <https://forms.gle/ftBfHGH7NUrCZEjN6>
- This is **not** required to get a key; it asks for extra quota and credits.
- Our subject (the effect of MCL t(11;14) enhancer hijacking on CCND1 in B cells) fits it
  well.

---

## AlphaGenome 2, the specification points that matter
| Item | Content |
|---|---|
| Package | `pip install alphagenome` (2.0.0), **needs Python ≥3.11** (this project's env is 3.11 ✅) |
| Submodule | `from alphagenome.models.v2 import dna_client` |
| Input length | 16 KB / 128 KB / 512 KB / **1 MB** (same as v1, not larger) |
| Conditioning | v2 **takes one condition at a time** (a composite ontology CURIE), so comparing tissues needs a loop |
| Key capabilities | `SC_GENE_EXPRESSION` (1,943 biosamples), `SC_ATAC` (704), `RNA_SEQ`, `CHIP_HISTONE`, `CONTACT_MAPS`, `CELL_EMBEDDINGS` |
| **Structural variants** | **`predict_sequence()` accepts any ACGTN sequence** → a der(14) chimeric sequence can be assembled by hand. The official FAQ has an `arbitrary-sequences` section, but states that **large SVs are not benchmarked** → treat as hypothesis generation, not quantitative prediction |
| Variant scores | v2 has **`raw_score` only, no `quantile_score`** |
| Hard limits | ≤23 scorers per request; expression conditioning ≤256 cells; ISM interval ≤10 bp; gRPC timeout 60 s; `RESOURCE_EXHAUSTED` is retryable (there is quota throttling; the number is not published) |
| Atlas | 9 billion precomputed SNV scores, `from alphagenome.atlas import atlas`. **Query one at a time (10 client-side threads); no bulk download; SNVs only, no SVs** |
| Official examples | `colabs/v2/tal1_oncogenic_mutations.ipynb` (an oncogenic non-coding mutation creating a new enhancer), `enhancer_to_gene_bcl11a.ipynb`, `haplotypes.ipynb` |

## Plan B: Borzoi via gReLU (runs today, no key needed)
- `pip install gReLU` (MIT, Python ≥3.8) → `grelu.resources.load_model("Genentech/borzoi-model", "human_rep0.ckpt")`
- **Must use `predict_on_seqs()`**, not `predict_variant_effects()` (the documentation states
  plainly that indels are unsupported, let alone rearrangements)
- Input is 524,288 bp but **only the central 196,608 bp is output** → the largest
  enhancer–gene distance that can be modelled is about 360 kb
- B-cell-relevant tracks: `RNA:GM12878` (28), `ATAC:Memory B`, `ATAC:Plasma B`,
  `DNASE:GM12878`; **tonsil has 2 CAGE tracks only, no RNA or ATAC**
- Two things that must be right: (1) REF and ALT must put the target gene at the **same
  offset**; (2) use `undo_squashed_scale()` to invert the scale, or the magnitude of the
  fold change is wrong (the direction stays right)
- A script skeleton is at `scripts/mcl_t11_14_borzoi.py` (**never actually run**)

### Other open-source options
- **scooby** (MIT, gagneurlab): Borzoi-based, gives **scRNA and scATAC at single-cell
  resolution**, the closest open equivalent to AG2. But the `-scooby-2` weights inherit
  AlphaGenome's non-commercial terms.
- **Enformer does not fit**: of its 5,313 tracks, **0 are RNA-seq**, naive/memory B ATAC is
  0 as well, and the window is too small.
- **Evo2 does not fit**: it outputs likelihoods and embeddings only, with no cell-type
  specific expression or accessibility head.

## The protein side
| Tool | Licence | How to get it | A100 40GB |
|---|---|---|---|
| AlphaFold3 | Code Apache-2.0; **the weights forbid all commercial use (commercial research included), forbid sharing, and forbid training models on the output** | No application form any more: `https://storage.googleapis.com/alphafold3/af3.bin.zst` | Yes, with settings adjusted (only 80GB is officially supported) |
| **Boltz-2** | **MIT (academic and commercial)** | `pip install boltz[cuda]` | Yes. **Supports single small-molecule affinity only, not protein–protein affinity** |
| OpenFold3 | Apache-2.0 | repo `aqlaboratory/openfold-3`, needs Python ≥3.12 | Yes |
| Chai-1 | Apache-2.0 (weights included) | `pip install chai_lab` | Small and medium complexes yes |
| Chai-2 | Closed application | Cannot get it | — |

### ESM — moved to the Chan Zuckerberg Biohub and relicensed MIT
`facebook/*` and `EvolutionaryScale/*` all redirect to `biohub/*`; MIT, not gated.
**For point-mutation fitness / LLR use `facebook/esm2_t33_650M_UR50D`** (~1.3 GB in bf16,
far better throughput than 3B/15B; the bottleneck is positions × sequence length, not model
size).

### Binder design
- `RFdiffusion → ProteinMPNN → nrbennet/dl_binder_design` (note the single t in
  `nrbennet`). RFdiffusion's conda env is CUDA 11.1; **use the Docker image**.
- The newer platform **RosettaCommons Foundry**: `pip install "rc-foundry[all]"`, includes
  RFdiffusion3 / ProteinMPNN / LigandMPNN, BSD-3 with weights, and a much better install
  experience.
- **BindCraft's wall-clock is the real bottleneck**: a third-party estimate puts each
  filter-passing design at about 34 hours on one A100, and the authors suggest producing
  ≥100 → weeks on a single card. **This project does not run BindCraft at scale**; it uses
  small RFdiffusion batches with strict in-silico filtering instead.

### Binding ΔΔG (StaB-ddG) — installed and verified (2026-11-22)
- **MIT licence, and the 6.7 MB weights are committed in the repository**
  (`model_ckpts/stabddg.pt`, no cloud link that can expire).
  Inference uses `stabddg.pt`; `stability_finetuned.pt` is an intermediate (folding
  stability) and **must not be used as a binding ΔΔG**.
- **Do not build a new environment from `environment.yaml`.** It writes `torch==2.6.0` as a
  bare pip requirement with no index-url, and torch 2.6.0 exists only for cu118 and cu124 →
  it silently installs cu124.
  The README gives another path: **use an existing PyTorch environment and add
  `tqdm scipy wandb pandas`**.
  This project's `env/protdes` (torch 2.5.1+cu121, pandas, numpy, tqdm, biopython all
  present) runs it **with nothing installed at all**:

  ```bash
  PYTHONPATH=third_party/StaB-ddG CUDA_VISIBLE_DEVICES=3 \
    env/protdes/bin/python run_stabddg.py --pdb_path examples/one_mutation/1AO7.pdb \
    --mutation EA63Q,QD30V,KA66A --chains ABC_DE
  ```
- **There is a reference value for checking the install**: the repository commits the
  authors' own `examples/one_mutation/1AO7_output/output.csv`.
  We get **0.97510684** against their **0.97507936** → identical to the fifth decimal.
  Any environment problem shows up here, so **run this before running your own structure**.
- Two hard input requirements: **every chain must be numbered from 1**
  (`stabddg/utils.py` has `renumber_pdb`), and the `#Pdb` field has the form
  `<filename>_<chain group 1>_<chain group 2>` (split on the last two underscores, so the
  filename itself may contain underscores).
  A wild-type amino acid that does not match is caught on the spot by
  `assert mut_seq[mut_pos] == wt_aa` in `ppi_dataset.py`.
- It reads only the backbone N/CA/C/O, so **nucleic acid chains must be removed** (they are
  read as gaps).
- Speed: 36 mutations × (20 MC × 3 trials) takes about five and a half minutes on one A100;
  a 191-position alanine scan takes 96 seconds, because it shares one structure.
- **HERMES** (the obvious second opinion) has a fatal trap: `_bi` is binding and `_st` is
  folding stability, and the `trained_models/` shipped in the repository **contains `_st`
  only**. The binding weights are inside a 5.1 GB Zenodo archive.

## This machine has no browser — how the charts were actually looked at (2026-11-22)

The charts in `results/showcase.html` are SVG drawn at run time by the page's own
JavaScript, and the machine has no chromium, firefox or playwright, so the page cannot be
opened to check the layout. A workable substitute (actually used):

1. **Generate the charts against a stub DOM**: node only needs `document.getElementById`
   to return `{clientWidth, set outerHTML}` and `querySelectorAll` to return `[]` to run
   the whole `<script>` and collect each chart's SVG string. Give the widths of the real
   layout (1100 for a wide card, 522 for a half card).
2. **Rasterise**: `python3 -m venv --system-site-packages` then `pip install cairosvg`
   (`find_library('cairo')` finds something on this machine, so plain pip works and conda
   need not be touched). cairosvg **does not apply CSS classes**, so replace `class="lbl"`
   and the like with presentation attributes first, and replace `var(--x)` with real
   colour values.
3. **Measure instead of eyeballing**: use matplotlib's `TextPath` to measure the real width
   of every `<text>` and check (a) whether anything leaves the canvas and (b) whether any
   two pieces of text overlap. DejaVu is about 5% wider than Helvetica, so the check is
   conservative.

This route caught three real errors: value labels sitting on the caps of the error bars,
the longest row label of f13 being cut off, and `esc()` not escaping the double quote —
a `<span style="opacity:.75">` inside a tooltip closed the `data-tip="…"` attribute early.
**Note: this route checks the SVG only, not the HTML/CSS layout** (grid, fonts and card
spacing still have no tool).

> **Superseded on 2026-12-02**: a real Chromium now exists in `env/render`; see
> "`env/render` — real layout checking" below. The route above is still the cheapest way to
> measure an SVG, but the page itself can now be rendered.

## Licence status of third-party data (it decides what may be redistributed)

| Source | Licence | What we do |
|---|---|---|
| AlphaFold 3 documentation `docs/input.md` | **Apache-2.0** (clause 1 counts documentation as part of the Work; clause 4 requires a copy of the licence and attribution) | Reproduced verbatim in `af3_input.md` with a provenance note at the top; the full licence is in `licenses/` |
| **PIONEER2 interface dataset** | **No licence statement** (checked 2026-11-22) | **Not redistributed.** Only the script `scripts/95_pioneer2.py` is published, so a user can rebuild the subset from the original URL |

### The PIONEER2 check (2026-11-22)

File source: `https://pioneer2.yulab.org/static/PIONEER2_interactome_wide_interfaces.txt`
(streamed and filtered by `scripts/95_pioneer2.py`; the derived subset
`results/95_pioneer2_axis.tsv.gz` is 37 MB)

Pages read, and what they said:

| Page | Status | Any licence? |
|---|---|---|
| `pioneer2.yulab.org/` | 200 | None. The navigation has Home / Download / About / Help only, with no Terms or License link |
| `/downloads` | 200 | None. It describes the file contents (352,124 experimentally detected binary interactions) with no terms |
| `/about` | 200 | None. Only "Version 1, May 2026", the contact address `weill-pioneer@cornell.edu`, and `© Yu Lab` in the footer |
| `/help` | 200 | None |
| `/terms`, `/download` | 404 | Do not exist |
| The data file itself | — | The derived file's header carries column names only, **with no embedded licence or citation requirement**; the original file is no longer on this machine |

No paper, Zenodo deposit, GitHub repository or other release point with terms could be
found either, and the site asks for no particular citation format.

**Conclusion**: no licence statement → copyright by default (all rights reserved) →
redistributing a derived subset inside a CC BY 4.0 public repository needs the rights
holder's permission. So **it goes into no public repository**.
To obtain the file, run `scripts/95_pioneer2.py`, which downloads from the original URL and
rebuilds the same subset.

If it is ever to be published, the correct step is to write to
`weill-pioneer@cornell.edu` first for written permission or their terms.

---

## Measured GPU utilisation, and two "fix it next round" items (measured 2026-11-27)

### Why this section exists

`utilization.gpu` in `nvidia-smi` is **the percentage of the sampling period in which at
least one kernel was running**, not how much compute was used. An A100 has 108 SMs, and a
kernel that occupies one SM for the whole second reports 100%.
So **to judge whether the machine is being wasted, look at power** (the limit on an
A100-SXM4-40GB is 400 W) **and memory bandwidth**, not at utilisation.

Sampled every second for 30 seconds (`nvidia-smi dmon -s pucm`):

| Card | Job | sm% | Power / 400 W | Memory bandwidth | Process CPU% |
|---|---|---|---|---|---|
| 4 | OpenMM MD, 152k–278k atoms | ~93% | 250 W (63%) | 3–6% | 160% |
| 6 | Chai-1 co-folding | 0% ↔ 100% | 56 W ↔ 290 W | 0% ↔ 56% | 266% |
| 3 | scVI (130, seed 0) | ~33% | 86 W (21%) | 4–12% | 207% |
| 5 | scVI (130, seed 1) | ~33% | 85 W (21%) | 4–12% | 211% |

The four cards together draw about 670 W, against a limit of 1,600 W for four A100s.

### The 93% of MD: it is at a physical limit, stop tuning it

10 ns = 2 fs × 5 million steps, and **every step depends on the one before**, so the time
axis cannot be parallelised.
The only parallelism is spatial: 278k atoms ÷ 108 SMs ≈ 2,600 atoms per SM → the kernels
are small and dependent.
Power at 63% with bandwidth at 5% means it is **bound by kernel launch latency**, not by
compute. The only way to raise throughput is to run several replicates on one card, not to
make a single trajectory faster.

### To do 1: Chai-1 reloads the model once per complex (about 17% of card time)

The loop in `scripts/150_chai_specificity.py` calls `chai_lab.chai1.run_inference` once for
each of 28 complexes, and that API **moves the weights onto the card on every call**.

The measurement: in a 30-second sample, 22 seconds had sm = 0% at 56 W while **GPU memory
grew from 554 MB to 8,528 MB** (idle SMs with growing memory = loading weights). Then comes
the diffusion phase at sm 100%, bandwidth 56%, 290 W (199 steps at 1.82 it/s = 109 seconds,
**which is genuinely saturated and cannot be improved**).
About 22 seconds of a ~130-second cycle is wasted ≈ **17%**.

**How to fix it next round**: do not use the high-level `run_inference` wrapper; load the
`chai_lab` model module once and then loop over inferences. Or, less ambitiously, merge the
28 complexes into a single batched call.
**The risk**: `run_inference` includes input featurisation and the ESM embedding, and
bypassing it means reproducing that pre-processing; getting it wrong changes the scores
silently. So this item has to ship together with a regression check that the scores match
the existing output one by one.

### To do 2: scVI with batch_size = 512 leaves the card idle about 79% of the time

`m.train(..., batch_size=512)` in `scripts/130_residual_models.py`.
The model is an MLP of 4,012 genes → 2 layers → a 20-dimensional latent, so a minibatch is
only 512 × 4,012 floats, which an A100 finishes in milliseconds; then it goes back to the
CPU to slice a sparse CSR and assemble the next batch → **the GPU is starved by the data
pipeline**.
Power 21%, bandwidth 10%, CPU only 210% (the machine has 25,600% available) — neither side
is saturated, the classic serialisation bottleneck.

**How to fix it next round**: raise the batch to 4,096–8,192, or put the whole matrix on the
card (66,191 × 4,012 float32 = **1.06 GB**, comfortable in 40 GB).

**Why it cannot be changed now (this matters more than the speed)**:
changing the batch size changes the optimisation trajectory → what comes out is **no longer
the published seed 0 setting**.
The P0 gate of step 196 requires that re-running seed 0 reproduces the published ranking
exactly; changing this fails it outright and voids the whole seed-stability test.
So **part of the low utilisation on cards 3 and 5 is the price of faithfully reproducing a
published setting**, and that belongs in the report's methodological limits rather than
being quietly optimised away.
If it is ever changed, the correct order is: finish the seed sweep → re-run **every** seed
including 0 with the new setting → check each group is internally consistent before
comparing them.

### Speed-ups available now that affect no control

**Pack light jobs onto the same card.** One process of 130 uses 962 MB of GPU memory at 21%
power, so three or four fit on a 40 GB card without crowding each other.
Packing **changes no setting of any individual job** (same seed, same batch, same data),
only the total wall-clock, so it does not affect P0. See the worker-count design in
`scripts/195_queue_daemon.sh`.

### To do 3: 130 repeats identical pre-processing on every run (about a third of each run)

Measured 2026-11-27 16:42, with three `--group-by-donor` jobs just started:
GPUs 3, 4 and 5 all showed **2 MiB, 0%** while all three jobs had been running for 2–5
minutes.
A single run takes about 12–15 minutes, of which the first 5 minutes never touch the GPU.

Those 5 minutes are `build()`: read two h5ad files, intersect them, compute the blacklist,
run `highly_variable_genes` (`seurat_v3`, `batch_key="donor_id"`), then `ad.concat`.
**That whole stretch is identical for every seed** — HVG selection is deterministic, and
neither the cell set nor the gene set depends on the seed (verified: the output indices of
11 seeds are identical). Today's run was 11 seeds plus 5 donor splits = 16 runs, so **the
same pre-processing was repeated 15 times, about 75 minutes of wall-clock**.

**How to fix it next round**: cache the result of `build()` (the merged AnnData plus the
gene list) as one h5ad, keyed on "input file mtimes + N_HVG + blacklist rule", stored under
`/var/tmp` so it does not eat raid.
**Careful**: the cache key must contain every parameter that decides the gene set, or
changing `N_HVG` reads a stale cache and **runs the wrong thing silently** — far worse than
the 75 minutes saved, so when in doubt invalidate rather than guess.

### To do 4: the CPU tail of Chai-1 at `--samples 40` leaves four A100s idle more than half the time

Measured 2026-11-28 03:34–03:56 (the `_n40` specificity panel of step 240, one job on each
of cards 3/4/5/6):

| Time | Card | Process CPU |
|---|---|---|
| 03:35 (diffusion) | **100%**, 8,486 MiB | — |
| 03:54 (writing out) | **0%**, 3,980 MiB | **470%** (4.7 cores) |

One complex takes about **9–10 minutes**, and the GPU only computes during the first part.
The reason is that `num_diffn_samples=40` makes chai **write out 40 samples one at a time**
after diffusion ends: each finished complex directory holds **40 `pred.model_idx_*.cif`
plus 40 `scores.model_idx_*.npz`**, and both the writing and the per-sample confidence
computation are pure CPU. Measured, there were **more than 7 minutes** between
`scores.model_idx_0.npz` appearing (03:48) and the complex actually finishing (03:55+).

**Two consequences, and the second is worse than the first**:

1. **Resources**: the higher the sample count, the longer the CPU tail, and four A100s sit
   idle through it. At `n=5` the tail is negligible; at `n=40` it is as long as the GPU
   phase or longer. If the sample count goes up again, writing should be switched off or
   reduced to scores only (`run_inference` has no such switch, so it means bypassing the
   high-level wrapper; see the risk in to-do 1).

2. **A correctness trap — a wrong success marker is more dangerous than no marker**:
   the existence of `scores.model_idx_0.npz` **does not mean** the complex has finished.
   The first version of `scripts/241_watch_n40.sh` used it as the completion test, which
   **declares completion early**, and the later `--score_only` merge then counts
   incompletely sampled complexes into `iptm_mean` — producing a wrong mean silently, with
   no error message.
   It now requires `--samples` score files per complex, and reports termination when the
   processes are all gone but the count is short.
   The difference was measured: at the same moment the old test said 8 complete and the new
   one said **5**.

### Resource reservations must use **measured** peaks, not guesses (measured 2026-11-28)

When queueing the GPU jobs of step 269 I reserved **14,000 MiB per job**. The measured peak
of a single Chai-1 (n=20) is only **6,172 MiB** — 2.3× more than needed, so a 40,958 MiB
card took 2 jobs where it could take 5.

**Why the cards were idle, measured at the same time** (10 samples, every 3 seconds, four
cards): utilisation was **0%** most of the time with occasional 15–22% spikes, while GPU
memory cycled **between 540 and 6,170 MiB**.
That cycle is direct evidence of **reloading the model for every complex** (to-do 1), plus
the CPU tail of writing out 20 structures (to-do 4).

**So there are two routes to higher GPU utilisation, in a clear order**:
1. **Cheap and immediate**: set the reservation from the measurement (7,500 MiB with
   margin) and split the work into **disjoint** subsets (`269_redesign.py --binders`) so
   one card holds 4–5. Because each job spends most of its time not using the GPU, packing
   is almost linear.
   **The split must be disjoint** — two processes writing the same output directory corrupt
   each other, so the "overlapping subsets plus skip-if-done" trick cannot be used.
2. **Expensive but curative**: to-do 1, bypass the `run_inference` wrapper and load the
   model once. The risk is reproducing the input featurisation and ESM embedding yourself,
   which **silently** changes the scores if it is wrong, so it must ship with a regression
   check against the existing output.

## Scheduler: always stop a job with `kill --name` (added 2026-11-28)

```
env/tonsilmcl/bin/python -I scripts/260_scheduler.py kill --name <job name>
```

**Do not `kill <pid>` by hand.** When the command carries an output redirection the pid the
scheduler recorded is the bash wrapper (bash has to stay to manage the redirection), and
killing it leaves an orphaned python that is still writing files.
This happened on 2026-11-28: an orphan from the old code ran through every dataset and
**overwrote the result JSON of the new run**, while competing with the new instance for the
same downloads and truncating files.

Jobs now start with `start_new_session=True`, each in its own process group, and
`kill --name` uses `killpg`.
**Jobs started by the old scheduler (before 833b631 on 2026-11-28) have no group of their
own**, so for those this command only kills bash and the child has to be checked by hand:

```
ps -eo pid,ppid,etime,cmd | grep '<script name>' | grep -v grep
```

### To do 5: this fix only takes effect when the scheduler restarts

The live schedulers (GPU pool PID 2366888, CPU pool 2402684) were started before the fix,
so the jobs they launch have no pgid. **Whether restarting the scheduler kills running
child jobs** has been verified as no (children are Popen'd and the scheduler installs no
signal handler), but before restarting, confirm that `reap_orphans()` will not clean up a
live job as an orphan (it checks each with `kill -0`, so it is safe).

## Licence obligations of third-party tools (downloaded 2026-11-29, licence accepted by the owner)

### NetMHCIIpan 4.3 (MHC-II immunogenicity prediction)

- **How it was obtained**: the owner accepted the licence on DTU's academic download page
  and received a one-time link, the 4.3k static Linux build.
- **It lives in** `tools/`, and `tools/` is written into **both `.gitignore` and
  `.git/info/exclude`** (the latter because other sessions in this repository run
  `git add -A`, and the exclusion has to exist **before** the file does).
- **Three terms that must be obeyed**:
  1. Free use is limited to members of **publicly funded academic, educational or research
     institutions**.
  2. **No redistribution** → **it must never enter version control**, nor any public
     output.
  3. **A result computed with it must cite its paper** — this is the one most easily
     forgotten. The identifiers for NetMHCIIpan-4.3 are PubMed **38000035** and PMC
     **PMC10672173**.
     **Any MHC-II number that appears in `REPORT_v3.md` or any other document carries that
     citation.**

### AlphaFold3 weights

- **How they were obtained**: `https://storage.googleapis.com/alphafold3/af3.bin.zst`
  (a public GCS path, `application/zstd`, **1,020,545,840 bytes**, last modified
  2026-06-04). The Content-Length was checked against the size on disk.
- **They live in** `models/alphafold3/`, and `models/` is already in `.gitignore`.
- **Terms**: the source is Apache-2.0, but **the weights have their own terms** —
  non-commercial use only, **no redistribution**. So the weight file must never enter
  version control.
- **About the ~630 GB of sequence databases (corrected 2026-11-29; I had written this
  incompletely)**:

  I had written "we run Chai-1 and Boltz with empty MSAs anyway, and AF3 accepts a supplied
  MSA, so the weights are all we need".
  **Technically true, but it omitted the cost.** AF3's own `docs/input.md`, lines 455–476,
  gives five legal combinations for a protein chain, of which the relevant ones are:

  | Combination | Behaviour | Databases needed? |
  |---|---|---|
  | 1. Neither `unpairedMsa` nor `pairedMsa` set | AF3 builds the MSA itself. **The documentation calls this the "recommended option"** | **Yes** |
  | 2. `unpairedMsa` given a real A3M, `pairedMsa` set to `""` | Uses your MSA, builds none | No |
  | 4. Both set to `""` | No MSA is built; the model sees the query sequence only — the documentation's own words are **"equivalent to running completely MSA-free"** | No |

  And `docs/known_issues.md` states plainly that **a deeper MSA improves AlphaFold's
  accuracy and confidence**, and advises adjusting the MSA when a low-confidence prediction
  appears.

  **So "not downloading the databases" is legal but not free** — it weakens AF3 on
  **natural human targets** (`MAFG`, `FOSL1` and so on, which have rich homologues).

- **The plan therefore became two configurations rather than MSA-free only**:
  - **Configuration A (like-for-like)**: both chains MSA-free. Only this is comparable with
    our existing Chai-1 numbers (which are also `msa: empty`).
  - **Configuration B (AF3 at full strength)**: **a real MSA for the natural target** and an
    empty MSA for the designed binder — and an empty MSA is the **correct** input for a de
    novo design, not a compromise, because it has no homologues.
    The real MSA is built from homologues fetched through the UniProt REST API, a few MB,
    which **needs neither the 630 GB nor sending our designed sequences anywhere**.
  - The gap between A and B is itself a result: it says how much the MSA actually matters
    in this system.

### AF3 **can** run on this machine — CUDA forward compatibility gets past the old driver (2026-11-29)

**The conclusion first**: no administrator is needed to upgrade the driver. Unpack the
user-space `libcuda` of `cuda-compat-12-3` and apply it to a single process with
`LD_LIBRARY_PATH`. Measured working:

```
# download and unpack (no root needed)
dpkg-deb -x cuda-compat-12-3_545.23.08-1_amd64.deb tools/cuda_compat123
# use: affects this process only, touches no kernel module, affects no other user
export LD_LIBRARY_PATH=$PWD/tools/cuda_compat123/usr/local/cuda-12.3/compat
export XLA_PYTHON_CLIENT_PREALLOCATE=false   # always set this on a shared card
CUDA_VISIBLE_DEVICES=6 tools/af3env/bin/python tools/alphafold3/run_alphafold.py ...
```

Verification: `jax.devices()` → `[CudaDevice(id=0)]`; an 8000×8000 matrix multiply takes
**4.78 s**; one two-chain AF3 complex (189 tokens) with 4 seeds × 5 samples = 20 models
takes **about 3 minutes** (A100-40GB).

**Pick the version, not the newest**: `cuda-compat-12-6` (560.35.03) throws
`CUDA_ERROR_SYSTEM_DRIVER_MISMATCH`. **Use `LD_LIBRARY_PATH`, not `LD_PRELOAD`**
~~(`LD_PRELOAD` of the same `libcuda.so.1` throws the same error)~~

**← (the sentence in brackets corrected 2026-11-30) It does not hold on retest.** With the
same `tools/cuda_compat123`, `LD_PRELOAD` of the 12-3 `libcuda.so.1` and no
`LD_LIBRARY_PATH` still runs JAX 0.10.2 on the GPU (`[CudaDevice(id=0)]`, loading
`libcuda.so.545.23.08`); only preloading 12-6 throws
`CUDA_ERROR_SYSTEM_DRIVER_MISMATCH` and **silently falls back to CPU**. The error comes
from 12-6 itself, not from `LD_PRELOAD` (I had tested only 12-6 and concluded with two
variables confounded). `LD_LIBRARY_PATH` is still recommended, for a different reason: it
makes the whole `compat/` directory take effect at one version (after JIT it demonstrably
loads the matching `libnvidia-ptxjitcompiler`, which is not visible under `LD_PRELOAD`),
and it is what NVIDIA's documentation prescribes. Row 128 of the honest record is corrected
to match.

Another trap from the same retest: when the driver refuses, **JAX falls back to CPU and
still exits 0**, so an exit code alone looks like success; check for a GPU in
`jax.devices()`.

**`XLA_PYTHON_CLIENT_PREALLOCATE=false` is required on a shared card**: XLA grabs about 90%
of GPU memory by default, and with someone else's job on the card it throws
`CUDA_ERROR_OUT_OF_MEMORY` (it backs off, retries and finishes, but it wastes time).

#### Below is the original diagnosis; every line still holds except "the only fix is a driver upgrade", which is retracted

**The installation itself succeeded**: standalone CPython 3.12.16 → venv → cmake 3.31
(pinned `<4`) plus ninja, pybind11, scikit_build_core and **setuptools_scm** (missing it
caused the first failure) → 41 C++ files compiled with gcc 11.4 (after verifying that AF3
does not use `<format>`, which needs gcc 13) → `import alphafold3` works → the `af3.bin`
weights unpack → **`build_data` completes** (CCD 417 MB; this is a required post-install
step, and skipping it fails at `chemical_component_sets.msgpack`).

**But there were two independent blockers, neither of them an installation problem:**

1. **GPU: the driver is too old.** The driver is **525.125.06 (CUDA 12.0)**, and the
   `jax==0.10.2` that AF3 pins cannot start a CUDA backend:
   `CUDA_ERROR_INVALID_VALUE: invalid argument`.
   **The "nvidia wheel version" explanation was ruled out** — downgrading cublas,
   cuda-runtime, cufft, cusolver and cusparse to **12.6.x** still failed (while
   `env/esmfold`'s torch 2.7.1+**cu126** works on the same card, so 12.6 itself is fine).
   The conclusion is that **jaxlib 0.10.2 requires a higher minimum driver than 525**.
   **← (the second half of this is retracted, 2026-11-29) I wrote "so an administrator has
   to upgrade the driver", and that inference was wrong: an old kernel driver does not mean
   only the kernel driver can be upgraded. CUDA forward compatibility replaces the
   user-space driver libraries on their own. See the top of this section and row 128 of the
   honest record.**
   (A trap met along the way: the first downgrade used `pip install --upgrade`, which
   **prevents** downgrading. Use an explicit `==`.)

2. **CPU: `tokamax` has GPU-only kernels.** With `--jax_backend=cpu
   --flash_attention_implementation=xla` (the combination its own help requires) it stops
   at `tokamax`'s `gated_linear_unit`: **`NotImplementedError: Not supported on cpu`**.
   The `tokamax` API documentation describes an implementation that runs on any platform,
   **but AF3 does not expose that switch as a flag** (it exposes only
   `flash_attention_implementation`).
   So running on CPU would mean **editing AF3's source** — which defeats the point of
   having "a third opinion from an independent standard tool", and CPU inference is in any
   case infeasible in time for 66 complexes × 20 samples.

**"Should the 252/630 GB of sequence databases be downloaded" is now a real question**
(the driver is solved).
The decision today: **run configuration A first** (both chains with empty MSAs, aligned
with the existing Chai-1 batch), and upgrade to configuration B only if A's positive
control (native NRF2 → MafG) fails. B would send public human UniProt sequences to an
external MSA service — **an outward-facing action, to be reported to the owner first**.
The designed sequences are never sent out. The pre-registration is
`results/290_PREREGISTRATION.md`.

**A trap blocked along the way**: PyPI carries a package called `alphafold3` (0.0.8) which
is Kye Gomez's **unofficial PyTorch reimplementation** (`summary: "Paper - Pytorch"`) with
**no trained weights**. Installing it is useless. The official code is on GitHub
(Apache-2.0) and the weights are at that GCS path.

### The scheduler's memory accounting has to be per process group (2026-11-29)

`ram_free()` used to measure a job's usage from `/proc/<pid>/statm`. **That measures only
the one process that was recorded.** A job that forks (a wrapper script, an interpreter from
another virtual environment, a `subprocess` call) shows nothing on the parent: the AF3 job
of step 290 had a 166 MB parent and a 10.5 GB child.

The consequence: the "declared minus actual" shortfall of the reservation was computed as
11,834 MiB (it should have been ~1,500), five jobs subtracted about 59 GB twice over,
`ram_free` went negative, **all 31 CPU jobs became untakeable and four worker pools sat
idle together**, while `status` showed 67 GB spare in the cgroup.

**This failure mode has no error message** — to the scheduler "not enough resources" is a
normal state, and the log only says "no runnable job in the queue". It has to be checked by
hand:

```bash
env/tonsilmcl/bin/python -I -c "
import importlib.util
s=importlib.util.spec_from_file_location('sch','scripts/260_scheduler.py')
m=importlib.util.module_from_spec(s); s.loader.exec_module(m)
print('ram_free =', m.ram_free(8192))      # negative means the accounting is wrong
for j in m.live_jobs():
    if j['_alive'] and int(j.get('ram',0)):
        print(j['name'], 'declared', j['ram'], 'group RSS', m.tree_rss(j.get('pgid'), j['pid']))
"
```

Fixed: `tree_rss(pgid, pid)` sums over the `pgrp` field of `/proc/*/stat`.
**Note**: after changing this file, **a pool that is already running still uses the old
code** (Python read it at startup), so either start another pool or wait for the old pool's
jobs to finish and restart it.

## Three silent tool traps (all three hit in one night, 2026-11-30)

### 1. An unquoted heredoc executes the backticks inside markdown

An unquoted heredoc (`cat > x.md <<DELIM`) does not only expand `$VAR`; **backticks are
executed as command substitution**. Writing markdown that contains identifiers such as
`` `D1_best` `` runs those names as commands (what actually appeared was
`results/...csv: Permission denied` and `D1_best: command not found`), the names
**disappear from the file entirely**, and `cat` itself returns 0.
The first commit of `results/296_PREDICTION_before_295.md` (`ee53a66`) broke exactly this
way.

**What to do**: always quote the delimiter of a heredoc (`<<'DELIM'`); when a variable
really has to be substituted, write a placeholder and replace it afterwards with `sed` or
Python.
Also **the delimiter must not appear in the content** — while writing this section I used
`MD` as the delimiter and the content happened to contain a line `MD`, so the heredoc ended
early, the rest was parsed by bash, and the backtick error happened again (the same trap
twice in a row). Choose a delimiter that cannot appear in the content.
After committing, get into the habit of counting backticks: a count of 0 means they were
eaten.

### 2. A watcher that is re-attached misses events between "the last one expired" and "the next one is up"

`scripts/279_job_events.sh` takes the current line count of `done.jsonl` as its starting
point. A watcher has a time limit and is re-attached when it expires, and **a job that ends
in that gap never emits an event** (step 295 measurably missed `af3m_JUN` and
`af3m_JUND`).
**A missing event looks exactly like "still running".**

**The rule**: an event stream is only a convenience for hearing early;
**whether a batch is complete is always answered by (a) counting the products and (b)
reading the status of every line of `done.jsonl`**.
Keep the `ALL_IDLE` line: it is the only signal that separates "everything finished" from
"an event was missed".

### 3. A count gate that only checks the first match

`scripts/112_build_report.py` used `re.search`, so **the second** occurrence of a number in
the same document was never checked — `docs/PLAIN_LANGUAGE.md` has two instances of
"currently NNN rows", and the second sat at a stale value for an hour while the gate
passed.
It now uses `re.finditer` (every occurrence is checked), and the change caught that stale
number immediately.

**Generalisable**: any gate of the form "a number in a document must agree with a single
source of truth" must scan **every** occurrence, not the first.

## A job-name prefix that collides with history makes a status query lie (2026-11-30)

`results/sched/done.jsonl` is **cumulative** and never truncated. So filtering status by
prefix also catches jobs from days ago. What happened: the two stages of step 301 were named
`rd1_` and `rd2_`, and step 269 had used `rd_` / `rd2_*_g1..g3` / `rd2_score` on 11-28.
Asking "how many of my jobs have reported" put 13 names on the screen that I had never
submitted — **which looks exactly like another session running things in the same
repository** (section 5 of the project's working rules requires that to be reported
immediately).

**How it was resolved**: print the timestamp and `cmd` of every row, not just the name.
Those 13 rows were from 11-28 with the command `269_redesign.py`, so the false report was
avoided.

**The rules**: (1) job names always carry the **step number** (`s301a_MAFG`), never a
generic prefix; (2) a status query always prints timestamps as well; (3) to judge "is this
someone else's job", look at `cmd` and the time, not at whether the name looks familiar.

## Scheduler hand-off: one job ending straight into the next (requested by the owner, 2026-11-30)

**The problem**: when a job finishes, the worker calls `take_job()` immediately, but the
utilisation that `nvidia-smi` reports **may still be the afterglow of the job we just
finished**, so `gpu_free(max_util)` decides the card is busy, returns `None`, and the worker
sleeps the full `idle_sleep` (20 seconds) — **and those 20 seconds are the window in which
someone else takes the card**. This machine is shared, and another user's allocator eats the
freed memory within seconds.

**What to do, in two layers**:
1. **Chain the jobs**: merge several small cells of one batch into a single job (for
   example `312_dna_block.py --cells A,B,C,D`), so one job holds one card for the whole
   chain. This layer **takes effect immediately with no pool restart**, and it is the most
   direct.
2. **Worker hand-off**: `take_job(..., prefer_gpu=the card just used)` plus a grace period
   after release (`GRACE_TRIES=8 × GRACE_SLEEP=2` seconds, about 16 seconds of short
   retries) to ride out the decay of the utilisation afterglow. **No resource check is
   relaxed** — the utilisation threshold and the memory check stay as they are, or it would
   crowd out someone else's job.

**Note (an old trap)**: after editing `260_scheduler.py`, **a running pool still uses the
old code** (Python read the file at startup), so layer 2 only takes effect after a pool
restart. And restarting a pool has a cost: killing the pool manager directly turns
**running jobs into orphans** — the job itself finishes (it is its own process group) but
**the completion record is never written to `done.jsonl`**, leaving a stale `run/*.json`.
So restart during a window with no running jobs, or accept that those entries have to be
confirmed by counting products.

## Background pools get killed as a batch — the cause is JupyterHub's idle culler, not nohup (2026-11-30)

**What happened**: after a session restarted, the PIDs of `gpu_pool` and `cpu_pool` were
both dead while `results/sched/run/` still held **5 records**, so the status query reported
"5 running". In fact none of those 5 PIDs existed: **the jobs were killed along with
everything else and nobody cleaned the records.**
(There were no orphans this time, but orphans are possible — a job is its own process group,
so if the pool dies first and the job lives on, the record is never updated.)

**The cause (corrected 2026-11-30 13:28; this section had it wrong)**: I had attributed it
to "`nohup` only blocks SIGHUP and cannot block the signal a session sends to the process
group at teardown".
**That diagnosis was wrong.** Another session established the real cause: **JupyterHub's
idle culler stops the whole `jupyter-alz.ee09.service`**, and that unit has
`KillMode=control-group` — **every process in the cgroup is killed**, including tmux and the
VSCode tunnel, which had already left the terminal.
**`setsid` cannot block that kind of shutdown.**

**So**: adding `setsid` does no harm (and may block the signals a working session sends at its
own teardown), but **do not assume it makes anything safe** — a long batch will still be cut
off as a group when the culler fires.
The real answer is: (1) every runner script must skip cells that are already done (every one
in this project does), and (2) every session must start by assuming the pool may be dead,
checking, and re-queueing.

**How to start a pool**: always with `setsid` and stdin redirected:
`setsid nohup <python> -I scripts/260_scheduler.py run --pool gpu_pool
--gpus 3,4,5,6 --workers 8 --cpu-threads 40 --idle-sleep 15
--ram-margin 8192 --gpu-max-util 25 > results/sched/gpu_pool.log 2>&1 < /dev/null &`

**The three fixed steps after a restart** (the order cannot change):
1. Check each `results/sched/run/*.json` for whether its PID exists (`/proc/<pid>`) — **tell
   orphans and stale records apart first**;
2. Only after confirming there are no orphans, delete the stale records and the
   `results/gpu*_*.json` reservations;
3. Re-queue the unfinished work — every runner script in this project **skips completed
   cells**, so re-queueing the same job is enough and nothing is recomputed.

**Two small traps alongside**: the `run` subcommand of `260_scheduler.py` has **no** `--res`
argument (passing one exits 2); and when this section was first written I mistyped the
heredoc delimiter, so the whole command was written into this file as text — the third
heredoc trap in one day, after which long content is written with Python rather than a
heredoc.

## GPU tiers: 0–6 are all allowed, 3–6 preferred (owner's instruction, 2026-11-30)

`260_scheduler.py run` gained `--gpus-preferred` (default `3,4,5,6`). Cards are picked in
three tiers, and **no tier relaxes any resource check** (a card above `--gpu-max-util` or
short of memory is skipped in every tier):

1. **Hand-off**: the card that just finished a job — but only **if that card is itself in
   the preferred tier, or the preferred tier has nothing free**; otherwise it yields to the
   preferred tier.
2. **Preferred tier** (3–6 by default): the **emptiest** card in the tier.
3. **Fallback tier** (0–2): used only when the preferred tier has nothing free, again the
   emptiest.

Why hand-off yields: the point of hand-off is "do not lose the card in the gap", and the
point of the tiers is "touch other people's usual cards as little as possible". When they
conflict, the owner's priority wins.

The selection logic has five measured cases (a free card in the preferred tier, the
preferred tier full, hand-off yielding, hand-off kept, the fallback tier kept), all as
expected.

**Note**: after editing this file, **a running pool still uses the old code** (Python read
it at startup), so wait for a window with "0 running" before restarting, or the running
jobs become orphans (their records never reach `done.jsonl`).

---

## The scheduler is now the account-wide `gpusched` (2026-11-30)

`scripts/260_scheduler.py` is retired. After its last jobs finished, both the queue and the
running count reached zero, the stop sentinel was placed, and both pools were confirmed
finished. **New work always goes through `gpusched add`**, queued from the project
directory:

```
gpusched add --res gpu --vram 20000 --ram 12000 --threads 4 --name <name> \
  --cmd 'env/tonsilmcl/bin/python -I scripts/NNN.py --gpu {GPU}' \
  --done '<completion check>'
```

- `--vram` is required; write `--threads` honestly, because the threads of a GPU job count
  against the account's 32-core limit.
- A script that exits rc=1 because a gate stopped it needs `--ok-codes 0,1`, or it is
  recorded as crashed.
- GPUs 0–6 are allowed with 3–6 preferred; a card above 25% utilisation or short of memory
  is skipped automatically.
- A job runs in the directory where `add` was called, and its output goes to
  `~/.local/state/gpusched/logs/<project>/`.
- Attach `gpusched events --project Tonsil_to_MCL` with `Monitor` for completion events,
  **replacing `279_job_events.sh`** (279's name filter is broken, as another session
  verified).
- To restart 260 you must `rm -f results/sched/STOP` first; it deliberately does not remove
  its own sentinel.

**`status=ok` does not mean success.** A job that runs in batches has to count its own
products — what step 314 does is: confirm 20 `*_summary_confidences.json` for each cell
before writing the sentinel file `results/314_batch_<construct>.done` with the per-cell
sample counts in it, and the scheduler's `--done` only trusts that file.

## There is one more gate after a run (2026-11-30)

Write `results/NNN_CONCLUSION_AUDIT.md` and pass
`python3 -I scripts/313_conclusion_audit.py --check <that file>` before stating the
conclusion anywhere.
`112_build_report.py` calls `--pairing`, so the submitted report cannot be built while an
audit is missing.
The rules and the self-test are in `docs/CONCLUSION_AUDIT.md`.

## Declare GPU memory for "will the neighbour on this card grow" (2026-12-01)

Step 327 ran on GPU 6; the first two cells succeeded and the last two hit
**CUDA_ERROR_OUT_OF_MEMORY**. The cause was not a larger complex (the two that failed were
the same size as one that succeeded) but **another user's process on the same card growing
while ours ran**, eating the headroom.

The situation at the time: `nvidia-smi` showed GPU 6 using 26,370 MiB (14,590 free) while I
declared `--vram 18000` — the scheduler judged it queueable from the headroom it read at
that moment, and that judgement is not re-checked while the job runs.

**What to do**: declare the **full expected peak**, not a number that just fits the current
headroom. Better to wait in the queue for a genuinely empty card than to squeeze in and OOM
halfway — the failed half wastes card time and adds a non-ok record to chase.
On re-queue the script skips completed cells, so waiting costs only time.

**Related**: this project's courtesy rule (a card above 25% utilisation or short of memory
counts as someone else's) is a judgement made **at scheduling time**; it cannot stop a
neighbour that grows during the run. This is a known boundary of that rule, not a failure of
it.

## Two AF3 settings: fitting a job onto a small card, and not recompiling every time (2026-12-01)

The owner's instruction on 2026-12-01 was "make our jobs fit on the card that is actually
free". AF3's `docs/performance.md` gives the official method.

**① Unified memory — no OOM, at the cost of speed**

```sh
XLA_PYTHON_CLIENT_PREALLOCATE=false   # this project already sets it
TF_FORCE_UNIFIED_MEMORY=true
XLA_CLIENT_MEM_FRACTION=<multiple>
```

The vendor suggests `3.2`, but **this project cannot copy that**: it allows 3.2× the card's
capacity (a 40 GB card → about 131 GB) while the account's cgroup memory limit is **128 GB**
(see the `cgroup-memory-limit` lesson: the 1007 GB that `free` reports is a lie).
So use a smaller multiple (say `1.5`) and **count the overflow into
`gpusched add --ram`**, or a GPU OOM simply becomes a cgroup OOM, which is harder to
diagnose.

**② JAX persistent compilation cache — particularly valuable here**

`run_alphafold.py --jax_compilation_cache_dir <directory>`.
The documentation's words are that "compilation time dominates the runtime of a single fold
job, especially for small inputs".
Almost all of this project's AF3 work is **many small cells** (20 samples per cell, one
complex per cell), so every cell recompiles. This cache should shorten a batch noticeably.
**Not measured yet**; the next AF3 job will carry it and record the difference.

## HMMER and the layout engine (installed 2026-12-02, with the owner's agreement)

Both use `mamba create --prefix env/<name>`, and **you must first set**
`CONDA_PKGS_DIRS=/raid/jupyter-alz.ee09/Tonsil_to_MCL/env/pkgs`:
the first `pkgs_dirs` in the conda configuration is `/opt/tljh/user/pkgs`, which is **not
writable**, and a non-writable pkgs cache corrupts the environment (the existing 549 cached
packages are in `env/pkgs`).

### `env/hmmer` — AF3's MSA pipeline (147 MB)

```
CONDA_PKGS_DIRS=.../env/pkgs mamba create -y --prefix env/hmmer \
    -c conda-forge -c bioconda 'hmmer=3.4'
```

`jackhmmer`, `nhmmer`, `hmmalign`, `hmmsearch` and `hmmbuild` are all in `env/hmmer/bin/`,
and `jackhmmer` was verified to run (HMMER 3.4, exit code 0 on a small self-comparison).
AF3's flags default to `shutil.which()`, so either put `env/hmmer/bin` on `PATH` or pass the
four `--jackhmmer_binary_path=...`-style paths.
The databases are in `/mnt/af3_databases` (9/9 complete); AF3 takes
`--db_dir=/mnt/af3_databases`.

### `env/render` — real layout checking (Chromium)

```
mamba create -y --prefix env/render -c conda-forge python=3.11 pip
PLAYWRIGHT_BROWSERS_PATH=.../env/render/browsers env/render/bin/pip install playwright pypdf
PLAYWRIGHT_BROWSERS_PATH=... env/render/bin/playwright install chromium
mamba install -y --prefix env/render -c conda-forge xorg-libxdamage
```

**Two traps**:

1. `conda-forge` **has no package called `chromium`** (`mamba create ... chromium` says
   "does not exist"). Go through playwright, which fetches `chrome-headless-shell`.
2. The Chromium it fetches **is missing one system library**, `libXdamage.so.1`, and
   `playwright install-deps` needs root. `ldd` shows that is the only one missing, and
   conda-forge's `xorg-libxdamage` supplies it **without root**.
   At run time `LD_LIBRARY_PATH=env/render/lib` must be set or Chromium will not start (the
   error message is `TargetClosedError`; the real reason is only visible further down in the
   browser logs).

Check with `scripts/114_render_check.py` (it verifies both environment variables itself):

```
LD_LIBRARY_PATH=.../env/render/lib env/render/bin/python -I scripts/114_render_check.py
```

**Why this gate exists**: `113_estimate_pages.py` is an estimator, and its "96%, it fits" is
an estimate; the hard condition for submission is "five A4 pages per language", and only a
layout engine can answer that. Chromium is used because acceptance happens in a browser's
print preview, and that is the same engine.

> **Also used for the submitted PDF (2026-12-05)**: `114_render_check.py --keep <dir>`
> writes `FINAL_REPORT.pdf` and `FINAL_REPORT.zh.pdf` with the same Chromium. The English
> PDF is committed at the repository root, because GitHub renders a `.pdf` in the browser
> and that is the one-click route for a reader. **The Chinese PDF is not committed**: with
> no CJK font on this machine every character renders as an empty box (see the section
> below), so the Chinese version has to be printed from a browser that has the fonts.

## What the AF3 MSA stage actually consumes (measured 2026-12-02)

Scheduling declarations are often guessed wrong, so the measurements are recorded here.

- **AF3 searches the four databases in parallel** (uniref90, uniprot, bfd, mgnify), one
  `jackhmmer` process each, each taking `--jackhmmer_n_cpu` threads;
  **but it does not parallelise across chains** — there are 4 `jackhmmer` processes at a
  time, not 8. (I believed it was 8 for a while; that was an artefact of a counting loop,
  and deduplicating PIDs gives 4.)
- **The real bottleneck is NFS I/O, not CPU**: with `--cpu 6` × 4 processes, the cgroup's
  `cpu.stat` measures only **about 4 cores** (41 core-seconds in 10 seconds).
  The four databases to read total about 305 GB, and sequential NFS reads measure
  **284 MB/s**.
- So **declaring 8 cores is enough** (twice the measurement). Declaring 24 this time was
  over-reservation — safe in direction, but wasteful on a shared account.
- `jackhmmer` spawns far more tasks than `--cpu` (4 processes had 536 tasks between them),
  **so do not estimate CPU use from the task count**; read the cgroup's `cpu.stat`.
- On the first scheduling I wrote `--jackhmmer_n_cpu=16`, peaking at 4×16 = 64, which both
  exceeds the account's 32-core limit and declares only 16 to the scheduler — **an untrue
  declaration**. It is now 6 (peak 24). The lesson: **before declaring, check what that flag
  gets multiplied by.**

## The page check of 114 cannot measure Chinese accurately on this machine (found 2026-12-04)

`scripts/114_render_check.py` lays out with a real Chromium, which is right; but **this
machine has no CJK font installed at all** (`fc-list | grep -i cjk` returns 0; there are 71
font files on the whole machine, all in `/usr/share/fonts/truetype`). So the Chinese report
is measured in fallback glyphs (tofu boxes) whose widths differ from a real Chinese font,
and **"five pages" is not hard evidence on the Chinese side**.

- **The English version is not measured in the designed fonts either** (corrected
  2026-12-05; this used to say "unaffected", which was too strong): the template declares
  `Charter` / `Georgia` / `Helvetica Neue` and this machine has none of them, so `fc-match`
  falls back to DejaVu for all of them.
  So the English "five pages" is measured in fallback fonts too; the difference is that
  Latin fallbacks have similar metrics, so the risk is much smaller.
  It now measures a **tolerance** rather than measuring once, and that is **a flag of
  `114`**: `scripts/114_render_check.py --tolerance FINAL_REPORT.html FINAL_REPORT.zh.html`.

**The step has to differ by language**, which is what the first version got wrong: adding
0.40 em to Latin letters gives ten pages, which means nothing.

| | What the risk is | Tested at | Result |
|---|---|---|---|
| Latin | Another font is a few percent wider | +2% | Still five pages in English; the fullest page is 267.7 mm |
| Chinese | Fallback glyphs are **0.60 em** against **1.0 em** for a real Chinese font (full width) | **+0.40 em** (restoring full width) | Still five pages in Chinese; the fullest page is 259.9 mm, and +0.45 em is still five |

The 0.60 em is measured (a `font-size:100px` probe in the zh file measures the mean advance
width of Chinese characters).
**So the Chinese five pages is an upper bound, not merely two signals that happen to
agree**: every line height in the template is a unitless multiple computed from the font
size and does not change with the font, so the only quantity that changes with the font is
the character width, and the character width is already bounded at full width.
One thing is still untested: a real Chinese font has its own line-breaking rules
(kinsoku), so look at the layout once more before printing on paper.
- The Chinese version currently rests on two independent signals: the real rendering of 114
  (in fallback glyphs) says five pages, and `113_estimate_pages.py` (which computes Chinese
  character widths itself; see its `CJK` regular expression) says the fullest page is 94%.
  Only when both agree do we say five pages.
- **Before printing Chinese on paper**, look at the layout again on a machine that has
  Chinese fonts.
- To remove this limitation: install a CJK font set (conda-forge's
  `fonts-conda-ecosystem`, or Noto CJK) into `env/render` — **but that is installing a
  third-party package, so ask the owner first**.

## Do not trust 113's estimate for the figure page when tuning a five-page layout (measured 2026-12-05)

While laying out the main-line report, `113_estimate_pages.py` disagreed with the real
rendering, and not in a consistent direction:

- For the figure page 113 estimates **153.7 mm** against **258 mm** rendered — 100 mm too
  low (it does not know the aspect ratio of an SVG).
- For text pages it is the other way round: 113 overestimates (one page estimated at 108%
  rendered at 95%).

So measure directly when tuning how the pages are divided; do not use 113 as the feedback
loop:

```python
pg.emulate_media(media="print")
pg.evaluate("""() => [...document.querySelectorAll('.sheet')].map(
    s => s.getBoundingClientRect().height*25.4/96)""")   # mm
```

A page holds about **273 mm** (A4's 297 minus margins of 11 and 10, less the error from
margin collapsing); measure 274 mm and it overflows onto a sixth page. 113 is still useful
(it computes Chinese character widths itself, and it is the Chinese version's only
independent signal), but **"how many pages" is settled by `114_render_check.py` alone**.
