# `results/307_pairs.csv` 的資料來源與授權

## 實測 Kd（`kd` 欄）

來源：**Reinke AW, Baek J, Ashenberg O, Keating AE, "Networks of bZIP
protein-protein interactions diversified over a billion years of evolution",
Science 2013;340(6133):730–734**，solution FRET 量測。

本檔取得的途徑是其再發表版本的補充資料：
**Potapov V, Kaplan JB, Keating AE, "Data-Driven Prediction and Design of bZIP
Coiled-Coil Interactions", PLoS Computational Biology 2015;11(2):e1004046**，
S2 Data（`pcbi.1004046.s020.csv`）。

**授權**：該文以 **Creative Commons Attribution License（CC-BY）** 發表
（已於 2026-11-30 在 PLoS 文章頁確認），因此允許再散布，**條件是標註出處** ——
本檔即為該標註。本倉庫只收錄取樣後的 40 列衍生資料，不收錄完整的 933 列原始檔。

## 序列（`seq1`／`seq2` 欄）

來源：**UniProt**（CC-BY 4.0）。擷取規則寫死於
`results/307_PREREGISTRATION.md`：取 UniProt `Domain = bZIP` 標註區間的
**C 端 40 個殘基**。`src1`／`src2` 欄記錄每條序列的 accession 與座標，可逐條回溯。

**注意**：這些視窗**不是** Reinke 當年實驗所用的構築（其邊界在未取得的 S1 Data 裡）。
這個落差寫在預先註冊的尺規驗證 V5，並且必須跟著每一個數字走。

## 一個要記下來的疏失

預先註冊（commit `a588ca1`）裡我寫「第三方資料僅供本專案內部分析，不進版控、不再散布」。
那是在**查授權之前**寫的預防性措辭。實際查證後是 CC-BY，**再散布是允許的，
但必須標註出處** —— 而我在 commit `9d170d6` 提交 `307_pairs.csv` 時沒有附標註。
本檔補上。預先註冊**不改寫**（改寫已提交的註冊本身就違反「規則先寫定」），
改以此處的加註更正。
