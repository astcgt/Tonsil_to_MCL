# 步驟 270 的預先註冊：冗餘缺口有沒有治療窗

寫成時間：2026-11-28 12:54。**本檔在跑之前寫完並提交（commit 先於結果）。**

## 這一步要回答什麼

步驟 263 已判定（G0 4/4、G1 過）：用「功能喪失」定義緩衝基因，DepMap 可以重現
已知的旁系緩衝，而且本專案的案例 `SLC7A11`／`AIFM2` 通過（經驗 p = 0.0122），
`GPX4`／`AIFM2` 更強（中位差 −0.271、p = 1.25×10⁻¹⁶）。

**但「有依賴」不等於「有藥可下」。** 一個冗餘缺口要變成治療窗，需要三件事同時成立：

1. 緩衝基因（`AIFM2`）在**腫瘤所屬的譜系裡真的缺**；
2. 主要基因（`GPX4` 或 `SLC7A11`）**不是泛必需**——否則打下去連正常細胞一起死；
3. 緩衝基因在**正常組織裡保有**——否則正常組織同樣敏感。

這三件事各自可以否證，而且第 2 點很可能直接判否（`GPX4` 是 DepMap 的 common essential
候選）。**我預期這一步有相當機率得到陰性，但那個陰性是有價值的**：它會把
「冗餘缺口 → 可下藥」這個在文獻裡常被跳過的推論步驟明確釘死在資料上。

## 資料

- `data/depmap/OmicsExpressionProteinCodingGenesTPMLogp1.csv`（bulk RNA，log2(TPM+1)，無 dropout）
- `data/depmap/CRISPRGeneEffect.csv`（Chronos gene effect）
- `data/depmap/Model.csv`（`OncotreeLineage`、`OncotreePrimaryDisease`）
- `/var/tmp/normal_ref/GTEx_Analysis_v10_RNASeQCv2.4.2_gene_median_tpm.gct.gz`（68 組織中位 TPM）

**為什麼不用本專案的單細胞資料做第 1 點**：`AIFM2` 在 GSE303064 的 B 細胞裡偵測率 < 2%，
而它在 GTEx 全血的絕對量只有 **1.12 TPM**。在 10x 的深度下，1 TPM 量級的基因本來就
測不到，所以單細胞的「測不到」**無法區分生物性缺乏與技術性 dropout**——這個資料型別
在這個表現量級沒有檢定力。改用 bulk（DepMap）是為了避開這個混淆，不是為了換到更
好看的答案。

## 群組定義（事先寫死）

- **B 譜系**：`OncotreePrimaryDisease` ∈ {Mature B-Cell Neoplasms, B-Lymphoblastic
  Leukemia/Lymphoma, Non-Hodgkin Lymphoma, Hodgkin Lymphoma}
- **T 譜系（特異性對照）**：∈ {Mature T and NK Neoplasms, T-Lymphoblastic Leukemia/Lymphoma}
- **對照組**：`OncotreeLineage` ∉ {Lymphoid, Myeloid}（即非造血系）
- `Non-Cancerous` 一律排除。

## 閘門與判準（全部事先寫死）

**G0 檢定有效性（守門，對照由文獻外部固定、不是我挑的）**
四個譜系標記的方向必須全對、經驗 p < 0.01：
`MS4A1`、`CD19`（B 譜系**必須更高**）；`ALB`、`KRT5`（B 譜系**必須更低**）。
不過 → 這個對比在這個資料上不可解讀，整支作廢（寫 `VOID_controls_failed`）。

**G1 窗的必要條件（守門）**
主要基因不得是泛必需：要求 **≥ 20% 的細胞株** gene effect > −0.5。
`GPX4` 與 `SLC7A11` 各自判。兩者皆不過 → `no_window_targets_pan_essential`
（結論是「這個缺口不可下藥」，不是「這個缺口不存在」）。

**H1 譜系缺口**：`AIFM2` 在 B 譜系 vs 對照組（Mann-Whitney 單側：B 更低）＋中位差，
附 500 個隨機基因的同切法經驗虛無。通過 = 經驗 p < 0.05。
**H1b 特異性**：同樣檢定 T 譜系。若 T 也低，缺口是「淋巴系」而不是「B 系」，必須如此寫。

**H2 依賴性預測**：對通過 G1 的主要基因，檢定 B 譜系是否比對照組**更依賴**
（gene effect 更負），同樣附 500 隨機基因經驗虛無。

**H3 譜系內劑量反應（最強形式）**：只在 B 譜系內，`AIFM2` 表現量 vs 主要基因 gene effect
的 Spearman。預測為**負相關**（`AIFM2` 越低越依賴）。要求 n ≥ 60 才報。

**H4 正常組織窗（已算，先寫下來）**：GTEx 68 組織（已排除兩株培養細胞）中
`AIFM2` 的**組織內百分位**最低 = 77.7、中位 = 86.2；絕對 TPM 範圍 1.12–42.98。
最低的絕對值出現在 Whole_Blood（1.12）。**這一點對本假說是不利證據**：
若正常血液細胞本來就缺 `AIFM2`，則正常造血系不受保護。必須和 H1 並列報，不得只報百分位。

## 事先預測（記入誠實清單，對錯都記）

- G0：**4/4 通過**。
- G1：`GPX4` **我預測判否**（泛必需）；`SLC7A11` **我預測通過**。
- H1：**通過**，`AIFM2` 在 B 譜系更低。
- H1b：T 譜系**也會低**（所以缺口是淋巴系層級的）。
- H2：對 `SLC7A11` **我預測判否**——因為 B 譜系對 `SLC7A11` 的依賴需要同時有高氧化壓力，
  譜系層級的平均看不出來。
- H3：**負相關**，|r| 落在 0.2–0.4。

## 若全部判否

那麼正確的結論是：**`AIFM2` 的冗餘缺口在細胞株層級存在，但不構成治療窗**，
而理由（泛必需 vs 正常組織同樣缺）本身是一個可引用的結果。

輸出 `results/270_window.json`、`270_window.csv`
