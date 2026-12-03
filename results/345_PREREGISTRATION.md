# 345 的預先註冊

寫成時間：2026-12-04 00:26 (+0800)。**本檔在跑任何會產生結論的運算之前寫完並 commit。**

## 問題與為什麼要問

主線第二節（`docs/MAIN_LINE.md`）寫「腫瘤被釘在單一狀態（而原論文說相反）」。
2026-12-03 查證原文（Massoni-Badosa et al., *Immunity* 2024，PMC10869140 的 STAR Methods「MCL analysis」）後發現：
**我們跟原文用的不是同一種分析。**

- 原文：每位病人各自分群 → C1／C2（chrY）→ FindSubCluster → FindAllMarkers →
  「using a combination of marker genes and CNA information」人工註釋每一群。
  Fig 7H 用 dotplot 顯示標記，結論是「markers detected in a maturation interval from activated NBCs to GC-committed cells」。
  原文**沒有描述**把 MCL 細胞投影到圖譜上。
- 我們（步驟 15／110）：逐細胞、對 46 個狀態的 pseudobulk 算 Pearson，top-5 softmax，取最大 → 90.0% 是 ncsMBC。

負責人 2026-12-04 指示：**用原文的分析方式**重做對位，再照原本的管線做相減與後續分析，看結論是否受影響。

本步驟問三件事：
1. **原文方法（群層級、標記註釋）把腫瘤放在哪個正常狀態？** 兩種方法在已知答案的正常細胞上誰比較準？
2. **換了對應狀態之後，相減的殘差（步驟 15）變多少？** `SLC7A11` 的窗口還在嗎？
3. **換了正常對照之後，染色質重接線（步驟 52）與 motif 富集（步驟 79／81／336）變多少？**
   特別是 AP-1／MARE（TGACTCA）與干擾素兩群。

### 我已經看過哪些數字（必須先交代）

- 步驟 15 的硬性指派：腫瘤 90.0% ncsMBC（M102 85.3%、M413 94.7%）；原文區間的軟性質量 0.30、記憶區間 0.66。
- **既有 leiden 群**（`mcl_tumor_labeled.h5ad` 的 `leiden`，不是本步驟要重做的分群）每群的最大對位狀態：
  多數群 > 80% ncsMBC；M413_10 是 GC-commited NBC（54%）、M102_16 是 Reactivated proliferative MBCs（48%）。
- `results/15_normal_state_pseudobulk.csv` 中 13 個基因 × 10 個狀態的表現量：
  `SLC7A11` 在原文區間各狀態皆 ≤ 0.001（與 ncsMBC 相同），漿細胞系最高 0.32；
  `STAT1` 在 NBC IFN-activated 1.657、ncsMBC 0.387；`FOS` 在 NBC early activation 0.396、ncsMBC 0.170。
- `match_corr` 中位數：腫瘤 0.534、非腫瘤 0.608。
- 群體層級有效狀態數：腫瘤 1.6、非腫瘤 17.2（未註冊的探索，不在本步驟引用）。
- 步驟 52 的正常對照實際上是 **9 個狀態**（因為 `keep_states` 連非腫瘤細胞一起數）：
  ncsMBC、GC-commited NBC、Early GC-commited NBC、Reactivated proliferative MBCs、csMBC、
  csMBC FCRL4/5+、DZ non proliferative、Precursor MBCs、DZ_LZ transition。
- 各對照組在 multiome 參考裡的細胞數：原文區間 8,736、GC（DZ／LZ）9,995、9 狀態 20,304、腫瘤專屬 4 狀態 9,412。
- `results/52_rewiring.csv.gz`：217,705 配對、新生 2,572、斷裂 3,845。

**所以 `SLC7A11` 窗口那一項不是盲的**（我已看到原文區間的期望值 ≤ 0.001），列為描述性。
**仍然是盲的**：原文方法的群層級註釋結果、兩種方法在保留捐贈者上的準確度、
殘差排名在 B／C 下的變化、重接線與 motif 富集在各對照組下的變化。

### 規格事實（照實記下，本步驟不改它）

步驟 15 的 docstring 寫「位於腫瘤 CNA 區域的基因」會從對位基因中排除，
但 `build_matching_genes(ref, n_hvg=args.n_hvg)` 沒有傳入任何排除清單 —— **文件與程式不一致**。
本步驟的 A 臂照**程式實際做的**重現，不補排除。

## 資料與構築（事先寫死）

- 腫瘤：`data/processed/mcl_tumor_labeled.h5ad`（20,794 顆 CD19+，`is_tumor` 19,975）。
  **與原文的差異**：QC 用本專案既有的，不是原文的 900 UMI／700 基因／粒線體門檻；
  分群用 leiden（原文 Seurat 的 Louvain）。
- 參考：`data/processed/ref_normalB_multiome.h5ad`（46,216 顆，6 位捐贈者），狀態欄位 `annotation`；
  狀態集合 = `results/15_normal_state_pseudobulk.csv` 的 46 個狀態。
- 執行緒上限 24（帳號 cgroup 32 核）。**零 GPU。**

### 臂（只改一件事：對應狀態／正常對照）

**相減（殘差）的三臂**

| 臂 | 每顆腫瘤細胞的期望值 |
|---|---|
| **A** | 步驟 15 原法（top-5 softmax 加權 pseudobulk），在本步驟重算 |
| **B** | **原文方法**：該細胞所屬群被註釋成的那個狀態的 pseudobulk（硬指派、群層級） |
| **C** | 強制原文區間：同步驟 15 的 soft_match，但候選狀態**只限**原文區間 7 個狀態 |

非腫瘤細胞的殘差三臂一律用 A（`resid_tumor_specific = 腫瘤殘差 − 非腫瘤殘差`，只改腫瘤那一側）。

**重接線（步驟 52）的各臂**：腫瘤端的 peak–gene 連結**只算一次**（與步驟 52 相同的程式與種子），
各臂只換正常端；正常端每臂**固定抽 5,000 顆**（種子 0；若某臂可用細胞 < 5,000，所有臂改用該最小值並記錄）。

| 臂 | 正常端狀態 |
|---|---|
| **A_full** | 與步驟 52 完全相同（9 狀態、不抽樣）—— 只當 G1 用 |
| **A9** | 9 狀態，抽 5,000 |
| **A9s1** | 9 狀態，抽 5,000，**種子 1** —— 抽樣雜訊的尺 |
| **A4** | 腫瘤專屬 4 狀態（ncsMBC、GC-commited NBC、Early GC-commited NBC、Reactivated proliferative MBCs） |
| **B** | 原文方法指派到 ≥ 50 顆腫瘤細胞的狀態 |
| **C** | 原文區間 7 狀態 |
| **D** | **故意選錯**：全部 DZ／LZ 生發中心狀態 —— 檢定力的陽性對照 |

### 原文方法的操作化（事先寫死）

1. 每位病人分開。腫瘤細胞的 `chrY_score` 用二成分 GMM（`random_state=0`）分成 C1／C2（同步驟 110）。
2. 每位病人全部 CD19+ 細胞：normalize 已完成（X 是 lognorm）→ HVG 2000（seurat）→ scale → PCA 30 → kNN 20。
3. C1、C2 各自做 leiden 次分群（`restrict_to`），**主要解析度 0.5**；敏感度 1.0（只報告指派是否改變）。
4. 狀態標記：參考細胞 normalize_total 1e4 + log1p，排除 Ig／TR／MT／核糖體基因，
   每個狀態對其餘 B 細胞做 wilcoxon（`rank_genes_groups`），取 log2FC > 0.75（原文 logfc.threshold = 0.75）、
   padj < 0.05、組內表現比例 ≥ 0.1，依 score 取前 50 個。**不排除** MCL 已知基因（原文沒有排除）。
5. 每位病人的 CD19+ 物件上，對 46 組標記各算 `score_genes`（AddModuleScore 的對應，ctrl_size 50、n_bins 25、random_state 0）。
6. 每個腫瘤次群取各狀態分數的群平均，**指派給最高者**；若最高分 ≤ 0，該群判**無法指派**（不給狀態、不進 B 臂的相減，記錄比例）。
7. 原文 Fig 7H 的粗分組（`scripts/110_revisit_fig7.py` 的 `MARKERS`，去掉 MCL 一組）也算群平均分數，只用於 G5。

### motif 富集（自己重寫，因為 `81_eregulon_gc_adjusted.csv` 的產生程式不在倉庫）

- motif 宇宙：固定為 `81_eregulon_gc_adjusted.csv` 的 577 個 TF（各臂相同，不再做表現過濾）。
- 掃描：同步驟 79（JASPAR 2024 CORE、PWM 偽計數 0.25、門檻 0.85 × 最大分）。
  已在 `79_peak_motif_hits.csv.gz` 裡的 peak 直接沿用，新 peak 才掃。
- 計數單位：同步驟 336 試出的定義 —— 帶該 motif 的**不重複 peak**；peak 在「新生」集與「斷裂」集各自計（可同時屬於兩者）。
- GC 期望：每個（peak, 類別）條目算 peak 的 GC 含量，切**十分位**，估 P(新生 | GC 箱)；
  某 motif 的 `exp` = 其條目的 P(新生 | 箱) 平均；`obs` = 新生數 ÷（新生 + 斷裂）；`enr = obs / exp`。
  p 值：條目數 n、期望比例 exp 的二項式（單尾向上／向下）；**Bonferroni** × 577。
- 家族（同步驟 336 的正則式）：「AP-1／MARE（TGACTCA）」、「干擾素（STAT／IRF）」。
  **家族合併讀數**：帶任一家族 motif 的 peak 條目合併計算一次 `enr`（不是各 motif 的平均）。

## 讀數（事先寫死）

殘差（A、B、C 各一份 `resid_tumor_specific`）：
- **R1** 在腫瘤中有表現的基因（A 的 `mean_observed` > 0.05）上，X 對 A 的 Spearman。
- **R2** 前 100 名（依 `resid_tumor_specific` 由高到低）與 A 的交集數。
- **R3** `SLC7A11` 的腫瘤平均期望值與 觀測／期望 比值（描述性，非盲）。
- **R4** 21 個軸線基因（`scripts/70_axis_coding_mutations.py` 的 `AXIS`）的殘差符號與 A 一致的個數。

重接線與 motif（各臂）：
- **R5** 新生／斷裂連結數。
- **R6** AP-1／MARE 家族合併 `enr`、超額 = `enr − 1`、Bonferroni 後的 p（家族 2 個檢定 × 7 臂 = 14）。
- **R7** 干擾素家族合併 `enr`，同上。
- **R8** 577 個 motif 的 log(`enr`) 向量與 A9 的 Spearman，記為 S(臂)。
- **R9** padj_up < 0.05 的 TF 數。

對位方法本身：
- **R10** 原文方法下，腫瘤細胞落在各狀態的比例（群層級指派、按細胞加權），分病人。
- **R11** 保留捐贈者驗證（見 G4）：兩種方法各自的「naive 側被判成記憶」與「記憶被判成 naive 側」比例。
  naive 側 = NBC ＋ 原文區間 7 狀態；記憶 = 步驟 110 的 `MEMORY_STATES` 8 狀態。

## 尺規驗證（七關）

**V1 量綱**：殘差兩邊都是 log1p(1e4 正規化表現)，與步驟 15 同一單位；比的是同一個量在不同對照下的排名（Spearman），不是兩種物理量互相校準。
motif `enr` 是無量綱比值，各臂用同一支程式、同一個 motif 宇宙。對位結果是類別標籤，兩種方法輸出同一組 46 個狀態名，可以直接比對。
**沒有拿一種量去考另一種量。**

**V2 虛無非退化**：`enr` 的虛無值是 1（GC 模型下的期望）；GC 十分位的 P(新生|箱) 在各箱之間會不同（步驟 81 那一欄本身就不是常數：577 列範圍 0.26–0.70、中位數 0.39）。
抽樣雜訊由 A9s1 實測，不假設。

**V3 虛無形狀**：本步驟的門檻不以虛無 sd 縮放。577 個 motif 的 `enr` 分布形狀用 `postflight shape` 報出（跑完照實填）。

**V4 可達性**：
- G1 ±2%：步驟 52 的程式與種子固定，重跑應逐位元相同；±2% 是給函式庫版本差的寬容。
- G3 Spearman ≥ 0.999：A 臂的重算與既有檔是同一個演算法。
- R1 的 0.8／0.5 分界：A 對自己 = 1，所以 0.8 可達；0.5 以下也可達（換成 D 這種錯誤對照時應看得到）。
- G6：**本身就是在問可不可達**；達不到就判「無檢定力」，不判穩定。

**V5 可比性**：所有重接線臂共用同一組腫瘤連結、同一組基因、同一組 peak、同一個正常細胞數、同一個 metacell 數；
唯一不同的是正常端的狀態組成。A_full 細胞數不同，所以**只用來過 G1，不進任何比較**。
殘差三臂只改腫瘤的期望值，非腫瘤殘差三臂相同。

**V6 複合分數**：家族合併 `enr` 是多個 motif 的聯集。必須報出每臂**貢獻最多條目的前 5 個 motif**，以及「只靠一個 motif 撐起來」的情況（拿掉最大貢獻者後的 `enr`）。

**V7 尺度對比**：已知可偵測的效應取 **A9 臂的 AP-1／MARE 超額**（本步驟實測）。
- 「減弱」要求變化 ≥ 該超額的 50%。
- 抽樣雜訊必須小於它：若 |超額(A9s1) − 超額(A9)| ≥ 0.25 × 超額(A9)，所有「維持／減弱」判定一律降為「無檢定力」。

## 閘門與判準（對照不過就作廢，提前結束、不看主結果）

| 閘門 | 判準 | 不過的後果 |
|---|---|---|
| **G1 重接線管線重現** | A_full 的新生、斷裂連結數各與 2,572／3,845 相差 ≤ 2% | **重接線與 motif 部分整段作廢**（`VOID_rewiring_does_not_reproduce`），不跑其他臂 |
| **G2 富集重現** | 自寫的 GC 配對富集用在既有的步驟 52／79 輸入上，`enr` 與 `81_eregulon_gc_adjusted.csv` 的 577 列 Spearman ≥ 0.90 | **不作廢**，但結論不得把本步驟的 `enr` 等同於步驟 81／336 的數字，只能做臂與臂之間的比較 |
| **G3 殘差重現** | A 臂重算的 `resid_tumor_specific` 與 `15_gene_residual_tumor_specific.csv` 的 Spearman ≥ 0.999，且 `SLC7A11` 期望值差 ≤ 0.001 | **殘差部分作廢** |
| **G4 方法在已知答案上的效度** | 保留捐贈者（6 折，每折用另外 5 位建標記與 pseudobulk）：原文方法的 naive 側→記憶、記憶→naive 側 兩個誤判率**都** ≤ 0.25 | B 臂**不得當作有效註釋**；照樣報出，但結論只能說「此操作化在正常細胞上就不準」。同一測試也跑步驟 15 的相關法，兩者並列（描述性，回答「哪個方法在正常細胞上比較可信」） |
| **G5 原文已知答案** | M102 的腫瘤細胞中，按細胞加權過半落在「Fig 7H 粗分組最高者 ∈ {Naive, NBC activation, GC-committed}」的群 | **不作廢**；B 臂改稱「本專案的操作化」，不得稱為「重現原文」 |
| **G6 檢定力** | D 臂：S(D) ≤ S(A9s1) − 0.2，**或** \|超額_AP1(D) − 超額_AP1(A9)\| ≥ 0.5 × 超額_AP1(A9) | 不過：B／C／A4 的任何「維持」判定一律改為「**無檢定力**」 |
| **G7 可失敗性實測** | `scripts/345_gatetest.py` 用合成資料把 G1–G6 各打下來一次 | 沒有全部打下來＝閘門是裝飾品，不得採用結果 |

### 判定規則

- 殘差（B、C 各自）：R1 ≥ 0.8「**穩**」；0.5–0.8「**部分改變**」；< 0.5「**大幅改變**」。
- `SLC7A11` 窗口（描述性）：期望 ≤ 0.01 且 觀測／期望 ≥ 20 判「維持」。
- 家族富集（B、C、A4 各自，對 A9）：
  超額 ≥ 0.5 × 超額(A9) 且 Bonferroni p < 0.05 →「**維持**」；
  0 < 超額 < 0.5 × 超額(A9) →「**減弱**」；
  超額 ≤ 0 或 p ≥ 0.05 →「**消失**」。G6 或 V7 不過時，「維持」與「減弱」一律改為「無檢定力」。
- 對位（R10）：原文方法下 naive 側（NBC ＋ 區間）的細胞比例 > 50% →「**原文方法把腫瘤放在 naive 側**」；
  記憶 > 50% →「**原文方法也放在記憶**」；否則「**分散**」。

## 背景一致性（這個預測要對得上誰）

- Massoni-Badosa 2024 Fig 7H／Discussion（activated NBC → GC-committed、「not frozen」）：**待定** —— 本步驟就是在檢定它。若 G5 過而 R10 判 naive 側，主線第二節的「相反」要撤回。
- Queirós 2016 *Cancer Cell*、Nadeu 2020 *Blood*（傳統型 MCL 帶「未經生發中心」的 naive 樣甲基化印記）：**待定** —— 若原文方法判 naive 側，它與文獻相容；若兩種方法都判記憶，與文獻**矛盾**，必須明寫（甲基化與轉錄不是同一個量，矛盾不自動代表誰錯）。**落在 naive 側本身不是新發現**，是已知的事。
- `results/110_revisit_fig7.json`（90.0% ncsMBC）：**待定** —— 本步驟不改 110 的數字，只決定它的敘述。
- `results/52_rewiring.csv.gz`（2,572／3,845）：**相容** —— G1 要求重現。
- `results/81_eregulon_gc_adjusted.csv`：**相容** —— G2 要求重現它的 `enr`。
- `results/336_motif_groups.json`（AP-1／MARE 11 群、干擾素兩群最強）：**待定** —— 本步驟檢定它對正常對照的敏感度。
- `results/121_window.json`（`SLC7A11` 期望 0.001、觀測 0.206）：**相容** —— 非盲，預期維持。
- 步驟 15 docstring 對 CNA 基因的描述 vs 程式：**矛盾** —— 已知，照實報告，本步驟不修。

## 事先預測（對錯都記）

- **P1（五成五，盲）**：原文方法（G4、G5 都過的情況下）把過半腫瘤細胞放在 **naive 側**。
- **P2（九成，非盲）**：`SLC7A11` 窗口在 B 與 C 都維持。
- **P3（六成，盲）**：殘差 R1 在 C 臂 ≥ 0.8（穩）。
- **P4（六成，盲）**：AP-1／MARE 在 C 臂「維持」。
- **P5（六成五，盲）**：干擾素家族在 C 臂的超額**比 A9 小**（因為 C 包含 NBC IFN-activated）。
- **P6（六成五，盲）**：保留捐贈者上，步驟 15 的相關法 naive 側→記憶 誤判率 ≤ 0.25
  （正常細胞在流形上；若連這都不過，A 的 90% ncsMBC 就不能當成腫瘤的性質）。
- **P7（五成，盲）**：G6 會過（D 臂確實改變 motif 讀數）。

## 不可以用來說的話

- 不可以把 B 臂說成「原文作者的結果」：原文的註釋是人工判讀，本步驟是可重現的操作化；G5 不過時連「重現原文」都不能說。
- 不可以把 G4 過讀成「腫瘤的指派是對的」：保留捐贈者是**正常**細胞，在流形上；腫瘤不在。G4 只證明方法在正常細胞上可用。
- 不可以把「AP-1 在各臂都維持」讀成「AP-1 不是發育造成的」，除非 G6 過 —— 否則只是無檢定力。
- 不可以把「原文方法判 naive 側」寫成新發現：傳統型 MCL 的 naive 樣起源已是文獻已知（Queirós 2016、Nadeu 2020）。
- 不可以把 `SLC7A11` 窗口維持說成「盲測通過」：那一項在註冊前已經看過。
- 不可以拿本步驟的 `enr` 直接引用成步驟 81／336 的數字（除非 G2 過，也只能說「同定義下重現」）。

## 輸出

- `results/345_paper_method.json`：C1／C2 切分、各次群的指派與分數、R10、G4（兩種方法）、G5。
- `results/345_cluster_annotation.csv`：每個腫瘤次群的狀態、分數、細胞數。
- `results/345_residual_compare.json`：G3、R1–R4（B、C 對 A）。
- `results/345_rewiring_arms.json`：G1、G2、G6、V7、R5–R9、各臂判定。
- 大型中間檔放 `results/345_work/`（`.gitignore` 已排除 `results/**/`）。
- `scripts/345_paper_method.py`、`scripts/345_rewiring_arms.py`、`scripts/345_gatetest.py`。
- `results/345_CONCLUSION_AUDIT.md`：`313 --check` 要全過才可以把結論說出去。
