# 步驟 336 結論稽核

**稽核時間**：2026-12-02 15:12 (+0800)
**對應預先註冊**：無 —— 本步驟不檢定假說（理由見「一、方法」末段）。
依據的既有檔案：`results/81_eregulon_gc_adjusted.csv`、`results/79_peak_motif_hits.csv.gz`、
`results/52_rewiring_annotated.csv.gz`；輸出 `results/336_motif_groups.json`。
**判定**：撤回（交件版 2.2 節與方法段的既有寫法被本步驟推翻，見第六節第 199／200 列）

## 結論句

交件版 2.2 節引用的那張 eRegulon 顯著清單，列與列不獨立：577 列裡有 43 組逐欄完全相同、
涵蓋 137 個 TF，所以「校正後富集的 54 個 TF」其實是 **49 個獨立群**。
這 49 群中 GC-box（SP／KLF）占 20 群（41%）、AP-1／MARE 占 11 群（22%），
而最強的兩群是干擾素（STAT1::STAT2 1.56×、IRF1 1.52×）——
因此「富集的這一組就是同一個位點 TGACTCA」不成立；
成立的是「AP-1／MARE 是最大的一致區塊，平均富集 1.33×，高於 GC-box 區塊的 1.15×」。
交件版列在第一位的 `FOS::JUN` 的 padj_up = 0.2795，**不在那 54 個裡**。

## 一、方法

- 器材量的物理量：富集比 enr＝（帶該 motif 的 peak 上，新生連結所占的比例 obs_frac）
  ÷（GC 配對背景的期望比例 exp_frac_gcmatched）。無量綱比值。
- 真值／比較對象的物理量：同一張表裡其他 motif 群的同一個 enr。無量綱比值。
- 同一種物理量嗎：是
- 若否，合法的統計量是：不適用（兩邊是同一個量，比較在同一欄之內）

本步驟**不檢定任何假說**，所以沒有預先註冊：它把一張既有表格重新描述（把逐欄相同的列
併成群、按 TF 名稱分家族）並驗算其計數。發現來自為交件版掛出處的過程
（`scripts/115_claim_provenance.py`），不是來自事先註冊的檢定。
事後補一份預先註冊會是假的 —— 數字在寫規則之前就看過了。
這一點與兩項更正本身記在 `REPORT_v3.md` 第六節第 199／200 列。

## 二、資料

- 樣本數：n = 49（獨立群；原始表格 577 列、校正後富集 54 列、耗竭 2 列）
- 覆蓋度：整張 `81_eregulon_gc_adjusted.csv` 的 577 列全部納入；連結來自
  `52_rewiring_annotated.csv.gz` 的 217,705 條 gene–peak 配對（其中新生 2,572、喪失 3,845），
  motif 命中來自 `79_peak_motif_hits.csv.gz` 的 6,030 peak × 816 motif 布林矩陣
- 分母／虛無的分布形狀：見 results/336_motif_groups.json 的 `families_enriched`。
  本步驟**沒有**用虛無分布的 sd 當尺度 —— 每個 TF 的分母是它自己的
  `exp_frac_gcmatched`（單一數值，不是分布），而顯著性直接沿用表格自帶的 padj，
  本步驟不重算 p 值
- 退化檢查：sd = 0.1329，最大相鄰間隔 = 0.0782，主群 sd = 0.1171
  （由步驟 336 算出並存在 results/336_motif_groups.json 的 `enr_shape_of_independent_groups`）
  （對象＝49 個獨立群的 enr 值，範圍 1.080–1.564、中位 1.169）
- 多峰判定：否 —— 由 scripts/306_gate_validator.py 的 shape() 算：
  間隔／主群 sd = 0.6684，臨界值 1.4712（n = 49；同存於 results/336_motif_groups.json）。家族之間的差異是**連續的**，
  不是分成兩堆；所以「AP-1 是一堆、其餘是另一堆」這種讀法沒有資料支持，
  結論只敢寫成「區塊大小與平均值的比較」

## 三、背景

- 這個結論必須與下列先前結果／文獻相容：
  - `results/27_motif_enrichment.csv`（peak 層級的 motif 富集）：相容 —— 同一個
    `FOS::JUN` 在那裡是 1.939×、在這裡是 1.390×，因為分析單位不同
    （peak 的命中率 vs 連結的新生比例），兩者方向一致（都 > 1），
    不是同一個數字的兩個版本。交件版方法段原本把 2.2 節的數字歸給那一支，已更正
  - `REPORT_v3.md` 2.6 節（AlphaGenome 對 MAFG 啟動子 MARE 的飽和突變）：相容 ——
    那是序列模型對單一位點的擾動實驗，與本表無關，所以本步驟不動它的證據力
  - `REPORT_v3.md` 2.3 節（五個成員皆為選擇性依賴）與 2.2 節的 MAFG 樞紐論證：相容 ——
    同樣不依賴這張表
  - small Maf／AP-1 在 MARE 上的分子生物學（TGACTCA 為落點、MafG 為必要夥伴）：相容 ——
    本步驟沒有削弱這個機制，只是說「這張表不足以單獨指認它」
  - 干擾素群最強這件事：與報告其他處**不矛盾**（已查：倉庫內沒有任何
    「AP-1 是最強 motif」的宣稱，只有「最大的一致區塊」這種寫法）

## 四、邏輯

<!-- 每一步寫成單行：A7 只在同一行上找「證據」與路徑。 -->

1. 四欄逐位元相同的兩列數的是同一組 peak，所以不是兩筆獨立證據（證據：results/336_motif_groups.json 的 `n_duplicate_groups_whole_table` = 43、`n_tf_in_duplicate_groups` = 137）
2. 併群後富集的 54 列變成 49 群，所以「54 個 motif 富集」高估了獨立證據的數目（證據：results/336_motif_groups.json 的 `n_independent_groups_enriched` = 49）
3. 49 群裡 AP-1／MARE 11 群、GC-box 20 群，最強兩群屬干擾素，所以「富集的這一組就是同一個位點」為偽（證據：results/336_motif_groups.json 的 `families_enriched` 與 `top_groups_enriched`）
4. `FOS::JUN` 的 padj_up = 0.2795 > 0.05，所以它不在「校正後富集」清單裡，而交件版把它列為第一項（證據：results/336_motif_groups.json 的 `quoted_in_deliverable`）
5. 按「帶該 motif 的不重複 peak 數」重算，235／577 完全相符、其餘最大差 10 個 peak，所以表格的計數實質可復原而 GC 期望值不可（證據：results/336_motif_groups.json 的 `recompute_from_primary_files`）
6. 49 群的 enr 不呈多峰（間隔／主群 sd = 0.6684 < 臨界值 1.4712），所以只能比區塊大小與平均值，不能說成「兩堆」（證據：results/336_motif_groups.json 的 `enr_shape_of_independent_groups`）

## 五、尺度

- 本效應：AP-1／MARE 區塊與 GC-box 區塊的平均富集差 1.3264 − 1.1505 = 0.1759（比值單位）
- 同批資料裡已知可偵測的效應：同一張表在**反方向**上的 POU2F3，enr = 0.6964、
  padj = 5.0 × 10⁻⁶，即偏離 1 達 0.3036
- 比值：0.1759 / 0.3036 = 0.579

## 六、不能宣稱

- 不能宣稱 AP-1 是最強的富集 —— 它不是（最強兩群為干擾素；連 CREB／ATF 的平均 1.3673
  都略高於 AP-1 的 1.3264，只是群數少）
- 不能宣稱這 49 群是 49 個**統計獨立**的檢定 —— 併群只去掉了**逐欄完全相同**的列，
  近乎相同（但不完全相同）的 motif 仍然彼此相關，而且所有群共用同一組背景
- 不能宣稱表格的 GC 校正本身已被驗證 —— `exp_frac_gcmatched` 無法重算
- 不能宣稱家族歸類是權威分類 —— 它按 TF 名稱寫在 `scripts/336_motif_group_audit.py` 的
  `FAMILY` 規則裡，可覆核但不是公認分類；「其他」12 群未細分
- 不能宣稱「235／577 完全相符」驗證了表格的 p 值 —— 只核對了計數，沒有重算任何 p 值
- 不能宣稱本步驟改變了 MAFG 作為標的的證據 —— 那條論證不依賴這張表
