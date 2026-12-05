> **English: [TOOLING_NOTES.md](TOOLING_NOTES.md)**

# 工具現況備忘（2026-11-21 查證）

## ⚠️ 需要使用者行動（有時效）

### 1. AlphaGenome 2 API key —— 免費，但要你的 Google 帳號
- 申請頁：<https://alphagenome.google/api>（會轉到 `deepmind.google.com/science/alphagenome/api`）
- 非商業研究**免費**。官方文件沒有提到審核等待期。
- 拿到後設環境變數：`export ALPHA_GENOME_API_KEY=<你的key>`
- 條款：<https://alphagenome.google/terms>（研究用途、輸出不得拿去訓練其他模型）

### 2. Use-case 表單 —— **截止 2026-11-30**
- <https://forms.gle/ftBfHGH7NUrCZEjN6>
- 這**不是**拿 key 的必要步驟，是「爭取額外配額與 credits」。
- 我們這個題目（MCL t(11;14) enhancer hijacking 對 B 細胞 CCND1 的影響）很適合送。

---

## AlphaGenome 2 規格重點
| 項目 | 內容 |
|---|---|
| 套件 | `pip install alphagenome`（2.0.0），**需 Python ≥3.11**（本專案 env 是 3.11 ✅） |
| 子模組 | `from alphagenome.models.v2 import dna_client` |
| 輸入長度 | 16 KB / 128 KB / 512 KB / **1 MB**（與 v1 相同，沒變大） |
| 條件化 | v2 **一次只能指定一個 condition**（composite ontology CURIE），要比多組織得迴圈 |
| 關鍵能力 | `SC_GENE_EXPRESSION`(1,943 biosamples)、`SC_ATAC`(704)、`RNA_SEQ`、`CHIP_HISTONE`、`CONTACT_MAPS`、`CELL_EMBEDDINGS` |
| **結構變異** | **`predict_sequence()` 接受任意 ACGTN 序列** → 可自組 der(14) 嵌合序列。官方 FAQ 有 `arbitrary-sequences` 專章，但明言**大型 SV 未經 benchmark** → 當假說生成而非定量預測 |
| 變異分數 | v2 **只有 `raw_score`，沒有 `quantile_score`** |
| 硬限制 | 每 request ≤23 scorers；expression conditioning ≤256 cells；ISM 區間 ≤10 bp；gRPC timeout 60 s；`RESOURCE_EXHAUSTED` 可重試（代表有配額節流，數字未公布） |
| Atlas | 90 億 SNV 預計算分數，`from alphagenome.atlas import atlas`。**只能逐一查詢（client 端 10 threads），不能整批下載；只有 SNV，沒有 SV** |
| 官方範例 | `colabs/v2/tal1_oncogenic_mutations.ipynb`（致癌非編碼突變造出新 enhancer）、`enhancer_to_gene_bcl11a.ipynb`、`haplotypes.ipynb` |

## Plan B：Borzoi via gReLU（現在就能跑，不用等 key）
- `pip install gReLU`（MIT，Python ≥3.8）→ `grelu.resources.load_model("Genentech/borzoi-model", "human_rep0.ckpt")`
- **必須用 `predict_on_seqs()`**，不能用 `predict_variant_effects()`（官方明文不支援 indel，更不用說重排）
- 輸入 524,288 bp，但**實際輸出只有中央 196,608 bp** → enhancer–gene 最大可模擬距離 ≈ 360 kb
- B 細胞相關 track：`RNA:GM12878`(28)、`ATAC:Memory B`、`ATAC:Plasma B`、`DNASE:GM12878`；**tonsil 只有 2 條 CAGE，沒有 RNA/ATAC**
- 兩個一定要做對：(1) REF/ALT 讓目標基因落在**相同 offset**；(2) 用 `undo_squashed_scale()` 反轉尺度，否則 fold change 幅度是錯的（方向仍對）
- 腳本骨架已存於 `scripts/mcl_t11_14_borzoi.py`（**未實際執行過**）

### 其他開源選項
- **scooby**（MIT，gagneurlab）：Borzoi-based，**同時給 scRNA + scATAC 單細胞解析度**，最接近 AG2 的開源方案。但 `-scooby-2` 權重繼承 AlphaGenome 非商業條款。
- **Enformer 不適用**：5,313 條 track 裡 **RNA-seq = 0 條**，且 naive/memory B ATAC = 0 條，視窗也太小。
- **Evo2 不適用**：只輸出 likelihood/embedding，沒有細胞型別特異的表現/可及性輸出頭。

## 蛋白質端
| 工具 | 授權 | 取得 | A100 40GB |
|---|---|---|---|
| AlphaFold3 | 程式碼 Apache-2.0，**權重禁止一切商業用途（含商業研究）、禁止分享、禁止拿 output 訓練模型** | 已不需申請表：`https://storage.googleapis.com/alphafold3/af3.bin.zst` | 可，但需調設定（官方只正式支援 80GB） |
| **Boltz-2** | **MIT（學術+商業皆可）** | `pip install boltz[cuda]` | 可。**只支援單一小分子親和力，不支援 protein-protein affinity** |
| OpenFold3 | Apache-2.0 | repo `aqlaboratory/openfold-3`，需 Python ≥3.12 | 可 |
| Chai-1 | Apache-2.0（含權重） | `pip install chai_lab` | 中小型 complex 可 |
| Chai-2 | 封閉申請制 | 拿不到 | — |

### ESM —— 已移交 Chan Zuckerberg Biohub 並改為 MIT
`facebook/*`、`EvolutionaryScale/*` 全部 redirect 到 `biohub/*`，授權 MIT、非 gated。
**點突變 fitness/LLR 建議用 `facebook/esm2_t33_650M_UR50D`**（bf16 僅 ~1.3 GB，吞吐遠勝 3B/15B，瓶頸是位點數×序列長度而非模型大小）。

### Binder design
- `RFdiffusion → ProteinMPNN → nrbennet/dl_binder_design`（注意是單 t 的 `nrbennet`）。RFdiffusion 的 conda env 是 CUDA 11.1，**建議直接用 Docker image**。
- 新平台 **RosettaCommons Foundry**：`pip install "rc-foundry[all]"`，含 RFdiffusion3/ProteinMPNN/LigandMPNN，BSD-3 含權重，安裝體驗好很多。
- **BindCraft 時間是最大瓶頸**：第三方估計單張 A100 上每個通過 filter 的設計約 34 小時，官方建議產出 ≥100 個 → 單卡數週等級。**本專案不採用全量 BindCraft**，改走 RFdiffusion 小批量 + 嚴格 in-silico 篩選。

### 結合 ΔΔG（StaB-ddG）—— 已安裝並驗證（2026-11-22）
- **授權 MIT，權重 6.7 MB 直接 commit 在 repo 裡**（`model_ckpts/stabddg.pt`，沒有會失效的雲端連結）。
  推論用的是 `stabddg.pt`；`stability_finetuned.pt` 是中間產物（摺疊穩定性），**不要拿去當結合 ΔΔG**。
- **不要照 `environment.yaml` 建新環境。** 它把 `torch==2.6.0` 寫成沒有 index-url 的裸 pip 需求，
  而 torch 2.6.0 只有 cu118 與 cu124 → 會無聲裝到 cu124。
  README 另寫了一條路：**用現成的 PyTorch 環境，補裝 `tqdm scipy wandb pandas` 就好**。
  本專案的 `env/protdes`（torch 2.5.1+cu121、pandas、numpy、tqdm、biopython 都有）
  **一個套件都沒裝**就能跑：

  ```bash
  PYTHONPATH=third_party/StaB-ddG CUDA_VISIBLE_DEVICES=3 \
    env/protdes/bin/python run_stabddg.py --pdb_path examples/one_mutation/1AO7.pdb \
    --mutation EA63Q,QD30V,KA66A --chains ABC_DE
  ```
- **安裝正確性有現成的參考值**：repo 裡 commit 了作者自己的 `examples/one_mutation/1AO7_output/output.csv`。
  我們跑出 **0.97510684**，作者的檔案是 **0.97507936** → 小數第五位一致。
  任何環境問題都會在這裡現形，所以**先跑這個再跑自己的結構**。
- 兩個硬性輸入要求：**每條鏈的殘基編號必須從 1 開始**（`stabddg/utils.py` 有 `renumber_pdb`），
  而且 `#Pdb` 欄位的格式是 `<檔名>_<鏈組1>_<鏈組2>`（用最後兩個底線切，檔名本身可以有底線）。
  野生型胺基酸對不上會被 `ppi_dataset.py` 的 `assert mut_seq[mut_pos] == wt_aa` 當場抓到。
- 只讀主鏈 N/CA/C/O，所以**核酸鏈要自己移除**（會被當成缺口）。
- 速度：36 個突變 ×（20 MC × 3 trials）在一張 A100 上約 5 分半；
  191 個位置的丙胺酸掃描因為共用同一個結構，只要 96 秒。
- **HERMES**（同類的第二意見）有個致命陷阱：`_bi` 是結合、`_st` 是摺疊穩定性，
  而 repo 內附的 `trained_models/` **只有 `_st`**。結合用的權重在 5.1 GB 的 Zenodo 壓縮檔裡。

## 這台機器沒有瀏覽器 —— 圖表怎麼「真的看過」（2026-11-22）

`results/showcase.html` 的圖是執行期由頁面自己的 JS 畫出來的 SVG，機器上沒有
chromium／firefox／playwright，所以無法開頁面檢查版面。可行的替代路徑（已實際用過）：

1. **用 stub DOM 把圖產生出來**：node 只需要 `document.getElementById` 回傳
   `{clientWidth, set outerHTML}`，以及 `querySelectorAll` 回傳 `[]`，就能跑完整段 `<script>`
   並收走每張圖的 SVG 字串。寬度要照實際版面給（寬卡 1100、半寬卡 522）。
2. **光柵化**：`python3 -m venv --system-site-packages` 後 `pip install cairosvg`（本機
   `find_library('cairo')` 有東西，純 pip 就裝得起來，不必動 conda）。cairosvg **不套用 CSS class**，
   所以要先把 `class="lbl"` 之類換成 presentation attribute，並把 `var(--x)` 換成實際色碼。
3. **量測取代目測**：用 matplotlib 的 `TextPath` 量每個 `<text>` 的實際寬度，檢查
   (a) 有沒有超出畫布、(b) 任兩段文字有沒有重疊。DejaVu 比 Helvetica 寬約 5%，所以這個檢查偏保守。

本次就是靠這條路抓到三個真的錯：數值標籤壓在誤差棒帽子上、f13 最長的列標籤被切掉、
以及 `esc()` 沒有轉義雙引號 —— tooltip 裡的 `<span style="opacity:.75">` 會把 `data-tip="…"` 屬性提早關掉。
**注意：這條路只驗 SVG，不驗 HTML/CSS 版面**（grid、字體、卡片間距仍然沒有工具可看）。

> **2026-12-02 之後已被取代**：`env/render` 裡現在有真正的 Chromium，見下面
> 「`env/render` —— 真實排版檢查」。上面那條路仍然是量 SVG 最便宜的方法，
> 但頁面本身現在可以真的渲染了。

## 第三方資料的授權狀態（決定能不能轉載）

| 來源 | 授權 | 我們怎麼處理 |
|---|---|---|
| AlphaFold 3 文件 `docs/input.md` | **Apache-2.0**（第 1 條把 documentation 算在 Work 內；第 4 條要求附授權副本與保留出處） | 逐字轉載於 `af3_input.md`，檔首加出處標註，授權全文放 `licenses/` |
| **PIONEER2 介面資料集** | **沒有授權聲明**（2026-11-22 查證） | **不轉載。** 只公開腳本 `scripts/95_pioneer2.py`，由使用者自行從原始 URL 重建 |

### PIONEER2 的查證紀錄（2026-11-22）

檔案來源：`https://pioneer2.yulab.org/static/PIONEER2_interactome_wide_interfaces.txt`
（由 `scripts/95_pioneer2.py` 串流下載並過濾，衍生子集 `results/95_pioneer2_axis.tsv.gz`，37 MB）

讀過的頁面與結果：

| 頁面 | 狀態 | 有授權嗎 |
|---|---|---|
| `pioneer2.yulab.org/` | 200 | 無。導覽列只有 Home / Download / About / Help，沒有 Terms 或 License 連結 |
| `/downloads` | 200 | 無。只描述檔案內容（352,124 個實驗偵測到的二元交互作用），未附任何條款 |
| `/about` | 200 | 無。只有「Version 1, May 2026」、聯絡信箱 `weill-pioneer@cornell.edu`、頁尾 `© Yu Lab` |
| `/help` | 200 | 無 |
| `/terms`、`/download` | 404 | 不存在 |
| 資料檔本身 | — | 衍生檔表頭只有欄位名，**沒有嵌入的授權或引用要求**；原始檔已不在本機 |

也找不到論文、Zenodo 或 GitHub 等有條款的其他發布點，網站亦未要求特定引用格式。

**結論**：沒有授權聲明 → 預設著作權（保留所有權利）→ 在 CC BY 4.0 的公開倉庫裡轉載衍生子集
需要權利人許可。因此**不放進任何公開倉庫**。
要取得該檔，執行 `scripts/95_pioneer2.py`，它會從上述原始 URL 重新下載並重建同一個子集。

若將來要公開那個檔案，正確做法是先寫信給 `weill-pioneer@cornell.edu` 取得書面許可或他們的授權條款。

---

## GPU 利用率的實測與兩筆「下一輪再改」（2026-11-27 量測）

### 為什麼要記這一段

`nvidia-smi` 的 `utilization.gpu` 是**「取樣期間至少有一個 kernel 在跑」的時間百分比**，
不是「用掉多少算力」。A100 有 108 個 SM，一個只佔 1 個 SM 但整秒都在跑的 kernel 會回報 100%。
所以**判斷有沒有浪費機器要看功耗**（A100-SXM4-40GB 上限 400 W）**和記憶體頻寬**，不是看利用率。

30 秒逐秒取樣（`nvidia-smi dmon -s pucm`）：

| 卡 | 工作 | sm% | 功耗 / 400 W | 記憶體頻寬 | 行程 CPU% |
|---|---|---|---|---|---|
| 4 | OpenMM MD，152k–278k 原子 | ~93% | 250 W（63%） | 3–6% | 160% |
| 6 | Chai-1 共摺疊 | 0% ↔ 100% | 56 W ↔ 290 W | 0% ↔ 56% | 266% |
| 3 | scVI（130，seed 0） | ~33% | 86 W（21%） | 4–12% | 207% |
| 5 | scVI（130，seed 1） | ~33% | 85 W（21%） | 4–12% | 211% |

四張卡合計約 670 W，而四張 A100 的上限是 1,600 W。

### MD 的 93%：撞到物理上限，不要再調

10 ns = 2 fs × 500 萬步，**每步依賴前一步**，時間軸無法平行化。
唯一的平行性是空間：278k 原子 ÷ 108 SM ≈ 每 SM 2,600 個原子 → kernel 很小且相依。
功耗 63%、頻寬 5% 的組合代表**卡在 kernel 啟動延遲**，不是算力不足。
提高吞吐量的唯一辦法是一張卡同時跑多個重複，不是讓單一軌跡變快。

### 待辦 1：Chai-1 每個複合體重載一次模型（約 17% 卡時間）

`scripts/150_chai_specificity.py` 的迴圈對 28 個複合體各呼叫一次
`chai_lab.chai1.run_inference`，而該 API **每次呼叫都重新把權重搬上卡**。

實測證據：30 秒取樣裡有 22 秒 sm = 0%、功耗 56 W，而**顯存同時從 554 MB 長到 8,528 MB**
（sm 閒置而顯存變大 = 在載權重）。之後進入 sm 100%、頻寬 56%、290 W 的擴散階段
（199 步 @ 1.82 it/s = 109 秒，**這段是真的滿載，沒有改善空間**）。
週期約 130 秒裡浪費約 22 秒 ≈ **17%**。

**下一輪的改法**：不要用 `run_inference` 的高階包裝，改成自己載一次
`chai_lab` 的模型模組後迴圈推論；或退一步，先把 28 個複合體合併成一次呼叫的批次。
**風險**：`run_inference` 包含輸入特徵化與 ESM 嵌入，繞過它要自己重現那段前處理，
弄錯會安靜地改變分數。所以這筆要連「分數必須與現有輸出逐一吻合」的回歸檢查一起做。

### 待辦 2：scVI 的 batch_size = 512 讓卡閒置約 79%

`scripts/130_residual_models.py` 的 `m.train(..., batch_size=512)`。
模型是 4,012 基因 → 2 層 → 20 維 latent 的 MLP，一個 minibatch 只有 512 × 4,012 個浮點數，
A100 算完只要幾毫秒；然後要回到 CPU 切稀疏 CSR、組下一批 → **GPU 被資料管線餓著**。
功耗 21%、頻寬 10%、CPU 僅 210%（機器有 25,600% 可用）—— 兩邊都沒滿，典型序列化瓶頸。

**下一輪的改法**：batch 提到 4,096–8,192，或把矩陣整個放上卡
（66,191 × 4,012 float32 = **1.06 GB**，40 GB 顯存綽綽有餘）。

**為什麼現在不能改（這點比速度重要）**：
改 batch size 會改變優化軌跡 → 跑出來的就**不是已發表 seed 0 的那個設定**。
步驟 196 的 P0 門檻要求「種子 0 重跑必須完全重現已發表排名」，改了會直接失敗、整個
種子穩定性測試作廢。所以 **3 / 5 的低利用率有一部分是「忠實重現已發表設定」的代價**，
這筆帳要記在報告的方法學限制裡，不是偷偷改掉。
真要改，正確順序是：先跑完種子掃描 → 用新設定重跑**全部**種子（含 0）→ 兩組各自內部一致再比較。

### 現在就能做、且不影響任何對照的加速

把輕量工作**同卡併行**。130 一個行程只吃 962 MB 顯存、21% 功耗，
一張 40 GB 的卡塞 3–4 個行程不會互相排擠。
併行**不改變任何單一工作的設定**（同 seed、同 batch、同資料），只改變總時長，
所以不影響 P0。見 `scripts/195_queue_daemon.sh` 的 worker 數設計。

### 待辦 3：130 每次重跑都重做一次完全相同的前處理（約佔單次執行的 1/3）

實測（2026-11-27 16:42，三個 `--group-by-donor` 工作剛啟動）：
GPU 3／4／5 同時顯示 **2 MiB、0%**，而三個工作都已經跑了 2–5 分鐘。
單次執行約 12–15 分鐘，其中開頭約 5 分鐘完全不碰 GPU。

那 5 分鐘在做 `build()`：讀兩個 h5ad、取交集、算黑名單、跑 `highly_variable_genes`
（`seurat_v3`、`batch_key="donor_id"`）、再 `ad.concat`。
**這一整段對每個種子都完全相同** —— HVG 選擇是確定性的，細胞集與基因集不隨種子變
（已驗證：11 個種子的輸出索引完全一致）。今天跑了 11 個種子 + 5 個捐贈者拆分 = 16 次，
等於**重複做了 15 次同樣的前處理，約 75 分鐘的牆鐘時間**。

**下一輪的改法**：把 `build()` 的結果（合併後的 AnnData + 基因清單）快取成一個
h5ad，用「輸入檔 mtime + N_HVG + 黑名單規則」當快取鍵，存在 `/var/tmp`（不吃 raid）。
**注意**：快取鍵一定要包含決定基因集的所有參數，否則改了 `N_HVG` 卻讀到舊快取，
會安靜地跑錯——這比省下的 75 分鐘嚴重得多，所以寧可讓快取失效也不要猜。

### 待辦 4：Chai-1 在 `--samples 40` 下的 CPU 尾段讓四張 A100 閒置一半以上時間

實測（2026-11-28 03:34–03:56，步驟 240 的 `_n40` 特異性盤，卡 3/4/5/6 各一個工作）：

| 時間 | 卡況 | 行程 CPU |
|---|---|---|
| 03:35（擴散階段） | **100%**、8,486 MiB | — |
| 03:54（寫出階段） | **0%**、3,980 MiB | **470%**（4.7 核） |

一個複合體的週期約 **9–10 分鐘**，而其中 GPU 真正在算的只有前段。
原因是 `num_diffn_samples=40` 會讓 chai 在擴散結束後**逐一寫出 40 個樣本**：
每個完成的複合體目錄裡是 **40 個 `pred.model_idx_*.cif` + 40 個 `scores.model_idx_*.npz`**，
而寫出與每樣本的信心計算是純 CPU。實測 `scores.model_idx_0.npz` 出現（03:48）
到該複合體真正寫完（03:55+）之間還有 **7 分鐘以上**。

**兩個後果，第二個比第一個嚴重**：

1. **資源**：取樣數越高，CPU 尾段越長，而這段時間四張 A100 是閒著的。
   `n=5` 時這個尾段可以忽略，`n=40` 時它和 GPU 階段相當甚至更長。
   下一輪若要再提高取樣數，應該把寫出關掉或改成只寫分數
   （`run_inference` 沒有這個開關，要繞過高階包裝，風險見待辦 1）。

2. **正確性的坑 —— 錯的成功標記比沒有標記更危險**：
   `scores.model_idx_0.npz` 存在**不代表**該複合體跑完。
   `scripts/241_watch_n40.sh` 第一版就是用它當完成判定，結果會
   **提前宣告完成**，而後續的 `--score_only` 合併會把取樣不完整的複合體
   算進 `iptm_mean` —— 安靜地產生錯誤的平均值，沒有任何錯誤訊息。
   已修正為「每個複合體必須有 `--samples` 個 score 檔」，
   並加上「行程全沒了但完成數不足」的終止回報。
   修正前後的計數差異是實測的：同一時刻舊判定說 8 個完成，新判定說 **5 個**。

### 排程器的資源保留要用**實測**峰值，不是猜的（2026-11-28 實測）

步驟 269 排 GPU 工作時我保留 **14,000 MiB／工作**。實測單一 Chai-1（n=20）
的顯存峰值只有 **6,172 MiB** —— 我多留了 2.3 倍，
結果 40,958 MiB 的卡只能放 2 個工作，而實際能放 5 個。

**同時量到卡為什麼閒**（10 次／每 3 秒取樣，四張卡）：
使用率大部分時間 **0%**、偶爾 15–22% 尖峰，而顯存在 **540 ↔ 6,170 MiB 之間循環**。
那個循環就是**每個複合體重載一次模型**的直接證據（待辦 1），
加上寫出 20 個結構的 CPU 尾段（待辦 4）。

**所以提高 GPU 使用率有兩條路，優先順序明確**：
1. **便宜且立刻可做**：保留額按實測設（7,500 MiB 含邊際），並把工作切成**互斥**子集
   （`269_redesign.py --binders`）讓一張卡放 4–5 個。因為每個工作大部分時間不在用 GPU，
   打包幾乎是線性加速。**切分必須互斥** —— 兩個行程寫同一個輸出目錄會互相破壞，
   所以不能用「重複子集 + 跳過已完成」那招。
2. **貴但根治**：待辦 1，繞過 `run_inference` 的高階包裝、模型只載一次。
   風險是要自己重現輸入特徵化與 ESM 嵌入，弄錯會**安靜地**改變分數，
   所以必須連「分數與現有輸出逐一吻合」的回歸檢查一起做。

## 排程器：停止工作一律用 `kill --name`（2026-11-28 加入）

```
env/tonsilmcl/bin/python -I scripts/260_scheduler.py kill --name <工作名>
```

**不要手動 `kill <pid>`。** 排程器記錄的 pid 在指令**帶輸出重導向**時是 bash 包裝
（bash 必須留著管重導向），殺它只會留下仍在寫檔的 python 孤兒。
2026-11-28 因此發生過：舊程式碼的孤兒跑完全部資料集並**覆寫了新執行的結果 JSON**，
同時和新實例搶同一批下載檔造成檔案截斷。

工作現在以 `start_new_session=True` 啟動、各自一個 process group，`kill --name` 用 `killpg`。
**舊版排程器（2026-11-28 833b631 之前）啟動的工作沒有自己的 group**，
對它們這個指令只殺得到 bash，必須手動確認子行程：

```
ps -eo pid,ppid,etime,cmd | grep '<腳本名>' | grep -v grep
```

### 待辦 5：這個修正要等排程器重啟才生效

目前存活的排程器（GPU 池 PID 2366888、CPU 池 2402684）是修正前啟動的，
它們launch的工作沒有 pgid。**重啟排程器會不會殺掉在跑的子工作**已經驗證過不會
（子行程是 Popen 出來的，排程器本身沒有訊號處理器），但重啟前要先確認
`reap_orphans()` 不會把仍存活的工作當孤兒清掉（它是用 `kill -0` 逐個實查，所以安全）。

## 第三方工具的授權義務（2026-11-29 下載，負責人已接受授權）

### NetMHCIIpan 4.3（MHC-II 免疫原性預測）

- **取得**：負責人在 DTU 的學術下載頁接受授權後取得一次性連結，4.3k static Linux 版。
- **放在** `tools/`，而 `tools/` **同時寫進 `.gitignore` 與 `.git/info/exclude`**
  （後者是因為這個 repo 常有其他工作階段跑 `git add -A`，而排除規則要在**建檔之前**就寫好）。
- **三條必須遵守的條款**：
  1. 僅限**公立資助的學術／教育／研究機構**成員免費使用。
  2. **不得轉散布**（redistribute／encumber）→ **絕不可進版本控制**，也不可放進任何公開產出。
  3. **報告用它算出的結果時必須引用它的論文** —— 這一條最容易忘。
     NetMHCIIpan-4.3 的文獻識別碼：PubMed **38000035**、PMC **PMC10672173**。
     **凡是 MHC-II 的數字出現在 `REPORT_v3.md` 或任何文件裡，就要帶這個引用。**

### AlphaFold3 權重

- **取得**：`https://storage.googleapis.com/alphafold3/af3.bin.zst`
  （公開 GCS 路徑，`application/zstd`，**1,020,545,840 bytes**，last-modified 2026-06-04）。
  下載時已核對 Content-Length 與落地檔大小一致。
- **放在** `models/alphafold3/`，而 `models/` 已在 `.gitignore` 內。
- **條款**：原始碼是 Apache-2.0，但**權重另有條款** —— 僅限非商業用途、**不得轉散布**。
  所以權重檔絕不可進版本控制。
- **關於那套約 630 GB 的基因資料庫（2026-11-29 更正，我原本寫得不完整）**：

  我原本寫「我們本來就用空 MSA 跑 Chai-1／Boltz，AF3 也接受自備 MSA，所以只要權重就能跑」。
  **技術上對，但漏了代價。** 查 AF3 自己的 `docs/input.md` 第 455–476 行，
  蛋白質鏈有五種合法組合，其中與我們相關的是：

  | 組合 | 行為 | 需要資料庫嗎 |
  |---|---|---|
  | 1. `unpairedMsa`／`pairedMsa` 都不設 | AF3 自己建 MSA。**文件稱這是「recommended option」** | **要** |
  | 2. `unpairedMsa` 給真實 A3M、`pairedMsa` 設 `""` | 用你給的 MSA，不自己建 | 不要 |
  | 4. 兩者都設 `""` | 不建 MSA，模型輸入只有查詢序列本身 —— 文件原話是 **「equivalent to running completely MSA-free」** | 不要 |

  而 `docs/known_issues.md` 明寫：**更深的 MSA 會提高 AlphaFold 的預測準確度與信心分數**，
  並建議「看到低信心預測時就去調整 MSA」。

  **所以「不下載資料庫」是合法的，但不是免費的** —— 它會讓 AF3 在
  **天然人類 target**（`MAFG`、`FOSL1` 等，這些有豐富的同源序列）上被削弱。

- **因此實際的計畫改成兩個配置，而不是只跑 MSA-free**：
  - **配置 A（對等比較）**：兩條鏈都 MSA-free。這才和我們既有的 Chai-1 數字可比
    （那些也是 `msa: empty`）。
  - **配置 B（AF3 全力）**：**天然 target 給真實 MSA**、設計的 binder 給空 MSA ——
    而空 MSA 對一個 de novo 設計品是**正確**的輸入，不是妥協（它沒有同源序列）。
    真實 MSA 由 UniProt REST 取同源序列建，幾 MB，**不需要那 630 GB，也不外送我們的設計序列**。
  - A 與 B 的差距本身就是一個結果：它告訴我們 MSA 在這個系統上到底有多重要。

### AF3 在這台機器上**可以**跑 —— 用 CUDA 向前相容繞過舊驅動（2026-11-29）

**結論先講**：不需要管理員升驅動。把 `cuda-compat-12-3` 的使用者空間 `libcuda`
解開，用 `LD_LIBRARY_PATH` 單一行程生效即可。實測可用：

```
# 下載並解開（不需 root）
dpkg-deb -x cuda-compat-12-3_545.23.08-1_amd64.deb tools/cuda_compat123
# 用法：只對這個行程生效，不動核心模組、不影響其他使用者
export LD_LIBRARY_PATH=$PWD/tools/cuda_compat123/usr/local/cuda-12.3/compat
export XLA_PYTHON_CLIENT_PREALLOCATE=false   # 共用顯卡時必帶
CUDA_VISIBLE_DEVICES=6 tools/af3env/bin/python tools/alphafold3/run_alphafold.py ...
```

驗證：`jax.devices()` → `[CudaDevice(id=0)]`；8000×8000 矩陣乘 **4.78 秒**；
AF3 單一雙鏈複合體（189 token）4 seeds × 5 samples = 20 個模型 **約 3 分鐘**（A100-40GB）。

**挑版本，不要挑最新**：`cuda-compat-12-6`（560.35.03）會丟
`CUDA_ERROR_SYSTEM_DRIVER_MISMATCH`。**要用 `LD_LIBRARY_PATH`，不要用 `LD_PRELOAD`**
~~（`LD_PRELOAD` 掛同一個 `libcuda.so.1` 也會丟同一個錯）~~

**←（2026-11-30 更正括號這句）重測後不成立。** 用同一份 `tools/cuda_compat123`，
`LD_PRELOAD` 掛 12-3 的 `libcuda.so.1`、不設 `LD_LIBRARY_PATH`，JAX 0.10.2 照樣在 GPU 上跑
（`[CudaDevice(id=0)]`，載入 `libcuda.so.545.23.08`）；改掛 12-6 才丟
`CUDA_ERROR_SYSTEM_DRIVER_MISMATCH` 並**默默退回 CPU**。錯誤來自 12-6 本身，不是 `LD_PRELOAD`
（當時只測了 12-6 就下結論，兩個變因混在一起）。仍然建議 `LD_LIBRARY_PATH`，理由改成：
它讓整個 `compat/` 目錄以同一版本生效（實測 JIT 後載入同版的 `libnvidia-ptxjitcompiler`，
`LD_PRELOAD` 時看不到它），也是 NVIDIA 文件寫的做法。誠實清單第 128 列同步更正。

另一個坑（同次重測）：驅動拒絕時 **JAX 會退回 CPU、結束碼仍是 0**，只看結束碼會誤以為成功；
要檢查 `jax.devices()` 裡有沒有 GPU。

**共用顯卡時 `XLA_PYTHON_CLIENT_PREALLOCATE=false` 要帶**：XLA 預設會搶約九成顯存，
卡上有別人的工作時會噴 `CUDA_ERROR_OUT_OF_MEMORY`（它會自己退讓重試並跑完，但浪費時間）。

#### 底下是原本的診斷（每一條都還對，只有「唯一解是升驅動」那句被撤回）

**安裝本身是成功的**：standalone CPython 3.12.16 → venv → cmake 3.31（釘 `<4`）＋ ninja
＋ pybind11 ＋ scikit_build_core ＋ **setuptools_scm**（第一次漏這個而失敗）→
用 gcc 11.4 編完 41 個 C++ 檔（已先驗證 AF3 沒用到 gcc 13 才有的 `<format>`）→
`import alphafold3` 成功 → 權重 `af3.bin` 解開 → **`build_data` 跑完**（CCD 417 MB，
這是必要的安裝後步驟，漏了會在 `chemical_component_sets.msgpack` 失敗）。

**但有兩個互相獨立的關卡，兩個都不是安裝問題：**

1. **GPU：驅動太舊。** 驅動 **525.125.06（CUDA 12.0）**，而 AF3 釘的 `jax==0.10.2`
   起不了 CUDA 後端：`CUDA_ERROR_INVALID_VALUE: invalid argument`。
   **已排除「nvidia wheel 版本」這個解釋** —— 把 cublas／cuda-runtime／cufft／cusolver／
   cusparse 全部降到 **12.6.x** 之後仍然失敗（而 `env/esmfold` 的 torch 2.7.1+**cu126**
   在同一張卡上可用，所以 12.6 本身沒問題）。結論是 **jaxlib 0.10.2 要求的最低驅動版本
   高於 525**。
   **←（2026-11-29 撤回這條的後半）我當時寫「所以需要管理員升驅動」，那是錯的推論：
   核心驅動太舊 ≠ 只能升核心驅動。CUDA 向前相容可以單獨替換使用者空間驅動庫。
   見本節開頭與誠實清單第 128 列。**
   （踩過的坑：第一次降版用了 `pip install --upgrade`，那會**阻止**降版。要用明確的 `==`。）

2. **CPU：`tokamax` 有 GPU 專用核心。** 加上 `--jax_backend=cpu
   --flash_attention_implementation=xla`（它自己的說明要求的組合）之後，
   卡在 `tokamax` 的 `gated_linear_unit`：**`NotImplementedError: Not supported on cpu`**。
   `tokamax` 的 API 文件說它有一個「可在任何平台執行」的實作，
   **但 AF3 沒有把那個開關暴露成旗標**（它只暴露 `flash_attention_implementation`）。
   所以 CPU 要跑就得**改 AF3 的原始碼** —— 而那會讓「獨立標準工具的第三方意見」
   這個目的本身失效，何況 CPU 推論對 66 個複合體 × 20 取樣在時間上也不可行。

**「要不要下載那 252/630 GB 的基因資料庫」現在是真問題了**（驅動已解決）。
目前的決定：**先跑配置 A（兩條鏈都空 MSA，與既有 Chai-1 批次對齊）**，
只有在 A 的陽性對照（天然 NRF2 → MafG）不過時才升級到配置 B，
而 B 需要把公開的人類 UniProt 序列送到外部 MSA 服務 —— **屬於對外動作，要先向負責人報備**。
設計序列本身絕不外送。預先註冊見 `results/290_PREREGISTRATION.md`。

**附帶擋掉的一個陷阱**：PyPI 上有一個叫 `alphafold3` 的套件（0.0.8），
是 Kye Gomez 的**非官方 PyTorch 重實作**（`summary: "Paper - Pytorch"`）、**沒有訓練權重**。
裝它毫無用處。官方程式碼只在 GitHub（Apache-2.0），權重在那個 GCS 路徑。

### 排程器的記憶體帳必須以 process group 為單位（2026-11-29）

`ram_free()` 原本用 `/proc/<pid>/statm` 量一個工作的用量。**那只量到記錄下來的那一個
行程。** 會 fork 子行程的工作（包裝腳本、另一個虛擬環境的解釋器、`subprocess` 呼叫）
在父行程上量不到東西：步驟 290 的 AF3 工作父行程 166 MB、子行程 10.5 GB。

後果：保留額的「宣告值 − 實際用量」差額被算成 11,834 MiB（實際上該是 ~1,500），
五個工作重複扣掉約 59 GB，`ram_free` 變負數，**31 個 CPU 工作全部取不走、
四個 worker 池集體待命**，而 `status` 顯示 cgroup 還有 67 GB 餘裕。

**這個失效模式沒有錯誤訊息** —— 在排程器眼裡「資源不足」是正常狀態，
日誌只會寫「佇列無可執行工作」。要自己動手查：

```bash
env/tonsilmcl/bin/python -I -c "
import importlib.util
s=importlib.util.spec_from_file_location('sch','scripts/260_scheduler.py')
m=importlib.util.module_from_spec(s); s.loader.exec_module(m)
print('ram_free =', m.ram_free(8192))      # 負數就是帳錯了
for j in m.live_jobs():
    if j['_alive'] and int(j.get('ram',0)):
        print(j['name'], '宣告', j['ram'], '整組 RSS', m.tree_rss(j.get('pgid'), j['pid']))
"
```

已修：`tree_rss(pgid, pid)` 掃 `/proc/*/stat` 的 `pgrp` 欄位加總。
**注意**：改了這支之後，**已經在跑的池還用舊程式碼**（Python 啟動時就讀完了），
所以要另開一個池，或等舊池的工作跑完再重啟它。

## 三個靜默的工具陷阱（2026-11-30 夜間一次踩到三個）

### 1. 沒加引號的 heredoc 會執行 markdown 裡的反引號

沒有引號的 heredoc（`cat > x.md <<DELIM`）不只會展開 `$VAR`，
**反引號也會被當成命令替換執行**。寫一份含 `` `D1_best` `` 這類識別字的 markdown 時，
那些名稱會被當成命令跑掉（實際看到 `results/...csv: Permission denied`、
`D1_best: command not found`），檔案裡的名稱**整段消失**，而 `cat` 本身回 0。
`results/296_PREDICTION_before_295.md` 第一次提交（`ee53a66`）就是這樣壞掉的。

**作法**：heredoc 的結束符一律加單引號（`<<'DELIM'`）；
需要代入變數時先寫佔位符，再用 `sed`／Python 取代。
另外**結束符不能出現在內容裡** —— 寫這一節時我用 `MD` 當結束符，
而內容裡正好有一行 `MD`，heredoc 提早結束、剩下的文字被 bash 解析，
又噴一次反引號錯誤（同一個陷阱連中兩次）。結束符要選內容不會出現的字串。
提交後養成數反引號的習慣：數目為 0 就是被吃掉了。

### 2. 看守重新掛上時會漏掉「上一個到期」與「下一個就位」之間的事件

`scripts/279_job_events.sh` 以當下的 `done.jsonl` 行數當起點。
看守有時限，到期後重掛，**那個空隙裡終止的工作永遠不會發事件**
（步驟 295 實測漏掉 `af3m_JUN`、`af3m_JUND` 兩筆）。
**缺少事件與「還在跑」長得一模一樣。**

**規則**：事件流只能當「提早知道」的便利；
**批次是否收齊一律回去（a）數產物、（b）讀 `done.jsonl` 的每一筆狀態**。
`ALL_IDLE` 那一行要保留，它是唯一能把「全部做完」與「事件漏掉」分開的訊號。

### 3. 計數閘門只檢查第一處命中

`scripts/112_build_report.py` 原本用 `re.search`，所以同一份文件裡
**第二處**引用的數字從來沒被檢查過 —— `docs/PLAIN_LANGUAGE.md` 有兩處
「目前 NNN 條」，第二處停在舊值一小時而閘門照樣過。
已改成 `re.finditer`（每一處都檢查），改完立刻抓到那個過時數字。

**可推廣**：任何「文件裡的數字要與單一事實來源一致」的閘門，
都要掃**全部**出現處，不是第一處。

## 工作名稱前綴撞到歷史紀錄，會讓狀態查詢說謊（2026-11-30）

`results/sched/done.jsonl` 是**累積**的，從不裁切。所以用前綴過濾狀態時，
會把幾天前的工作一起撈出來。實際發生：步驟 301 的兩階段取名 `rd1_`／`rd2_`，
而步驟 269 在 11-28 用過 `rd_`／`rd2_*_g1..g3`／`rd2_score`。
查「我的工作回報了幾個」時，螢幕上出現 13 個我從未提交的名字 ——
**看起來完全像是另一個工作階段在同一個 repo 上跑東西**
（CLAUDE.md 第 5 節要求這種情況立刻上報）。

**查清楚的方法**：印出每一列的時間戳記與 `cmd`，而不是只看名稱。
那 13 列的時間是 11-28、命令是 `269_redesign.py`，於是誤報避免掉了。

**規則**：①工作名稱一律帶**步驟號**（`s301a_MAFG`），不要用泛用前綴；
②狀態查詢一律同時印時間戳記；③要判斷「是不是別人的工作」，看 `cmd` 與時間，
不要看名稱像不像。

## 排程器的「接力」：一個工作跑完緊接著下一個（2026-11-30 負責人要求）

**問題**：工作跑完後 worker 立刻呼叫 `take_job()`，但 `nvidia-smi` 讀到的使用率
**還可能是我們自己那個剛結束的工作的殘影**，於是 `gpu_free(max_util)` 判「卡在忙」、
回 `None`，worker 接著睡滿 `idle_sleep`（20 秒）——**那 20 秒就是別人把卡搶走的窗口**。
這台機器是共用的，別人的 allocator 會在幾秒內吃掉空出來的顯存。

**做法（兩層）**：
1. **串接工作**：把同一批的多個小格合併成一個工作
   （例如 `312_dna_block.py --cells A,B,C,D`），一個工作握住一張卡跑完整串。
   這一層**立即生效、不需重啟池**，而且效果最直接。
2. **worker 接力**：`take_job(..., prefer_gpu=剛用過的卡)` ＋ 放手後的寬限期
   （`GRACE_TRIES=8 × GRACE_SLEEP=2` 秒，合計約 16 秒的短間隔重試），
   跨過使用率殘影的衰減。**不放寬任何資源檢查** ——
   使用率門檻與記憶體檢查照舊，否則會擠掉別人的工作。

**注意（老坑）**：改完 `260_scheduler.py` 之後，**正在跑的池仍用舊程式碼**
（Python 啟動時就把檔案讀完了）。所以第 2 層要等池重啟才生效。
而重啟池有代價：直接殺掉池管理行程會讓**正在跑的工作變成孤兒** ——
工作本身會跑完（它自成 process group），但**完成紀錄不會寫進 `done.jsonl`**，
`run/*.json` 會留成殘檔。所以重啟要挑「沒有工作在跑」的時機，
或接受那一筆要手動數產物確認。

## 背景池會整批被殺 —— 原因是 JupyterHub 的閒置清除器，不是 nohup（2026-11-30）

**現象**：工作階段重啟後，`gpu_pool` 與 `cpu_pool` 的 PID 都已死，
而 `results/sched/run/` 裡留著 **5 筆紀錄** —— 狀態查詢因此顯示「執行中 5」。
實際上那 5 筆的 PID 全部不存在：**工作被連帶殺掉了，紀錄沒人清**。
（這次沒有孤兒，但孤兒也可能發生 —— 工作自成 process group，
若池先死而工作還活著，紀錄就永遠不會被更新。）

**原因（2026-11-30 13:28 更正，本節原本寫錯）**：我原本歸因於
「`nohup` 只擋 SIGHUP，擋不住工作階段收尾對 process group 送的訊號」。
**那個診斷是錯的。** 另一個工作階段查證出真正的原因是
**JupyterHub 的閒置清除器停掉整個 `jupyter-alz.ee09.service`**，
而該 unit 是 `KillMode=control-group` —— **cgroup 裡的 process 全部被殺**，
連本來就脫離終端的 tmux 與 VSCode tunnel 也一樣。
**`setsid` 擋不住這種停機。**

**所以**：加 `setsid` 沒有壞處（也可能擋得住 Claude 工作階段自己收尾時送的訊號），
但**不要以為加了就安全** —— 長批次仍然會在閒置清除時整批中斷。
真正的對策是：①執行腳本一律做到「跳過已完成的格」（本專案都已如此），
②每個工作階段開始時都當作「池可能已死」去檢查與重排。

**做法**：啟動池一律加 `setsid` 並重導 stdin：
`setsid nohup <python> -I scripts/260_scheduler.py run --pool gpu_pool
--gpus 3,4,5,6 --workers 8 --cpu-threads 40 --idle-sleep 15
--ram-margin 8192 --gpu-max-util 25 > results/sched/gpu_pool.log 2>&1 < /dev/null &`

**重啟後的固定三步**（順序不能換）：
1. 逐筆檢查 `results/sched/run/*.json` 的 PID 是否存在（`/proc/<pid>`）——
   **先分清孤兒與殘檔**；
2. 只有在確認沒有孤兒之後才刪殘檔與 `results/gpu*_*.json` 保留額；
3. 重新排入未完成的工作 —— 本專案的執行腳本都會**跳過已完成的格**，
   所以直接重排同一個工作即可，不會重跑。

**順帶兩個小坑**：`260_scheduler.py` 的 `run` 子命令**沒有** `--res` 參數
（寫了直接 exit 2）；而這一節第一次寫入時我把 heredoc 的結束符打錯，
整段指令被當成文字寫進本檔 —— 同一天第三次踩 heredoc，
所以長內容改用 Python 寫檔，不用 heredoc。

## GPU 的分層優先：0–6 都可用，3–6 優先（2026-11-30 負責人指示）

`260_scheduler.py run` 新增 `--gpus-preferred`（預設 `3,4,5,6`）。
挑卡的順序是三層，**任何一層都不放寬資源檢查**
（使用率 > `--gpu-max-util` 或可用顯存不足的卡一律跳過）：

1. **接力**：剛跑完工作的那張卡 —— 但**只有在它本身屬於優先層、
   或優先層此刻無卡可用時**才沿用；否則讓位給優先層。
2. **優先層**（預設 3–6）：層內挑**最空**的。
3. **後備層**（0–2）：優先層無卡可用時才用，同樣挑最空的。

為什麼接力要讓位：接力的目的是「不要在放手的空檔被別人搶走」，
而分層的目的是「少碰別人常用的卡」。兩者衝突時以負責人的優先順序為準。

挑卡邏輯有五個案例的實測（優先層有空卡／優先層全滿／接力讓位／接力沿用／
後備層沿用），全部符合預期。

**注意**：改完這支之後，**正在跑的池仍用舊程式碼**（Python 啟動時就讀完了），
所以要等「執行中 0」的窗口再重啟，否則正在跑的工作會變成孤兒
（紀錄不會寫進 `done.jsonl`）。

---

## 排程器已換成全帳號共用的 `gpusched`（2026-11-30）

`scripts/260_scheduler.py` 停用。手上最後的工作跑完後佇列與執行中都歸零，已下停止哨兵，
兩個池確認結束。**新工作一律用 `gpusched add`**，在專案目錄下排：

```
gpusched add --res gpu --vram 20000 --ram 12000 --threads 4 --name <名稱> \
  --cmd 'env/tonsilmcl/bin/python -I scripts/NNN.py --gpu {GPU}' \
  --done '<完成檢查>'
```

- `--vram` 必填；`--threads` 照實寫，GPU 工作的執行緒也算進帳號的 32 核上限。
- 守門擋下而以 rc=1 退出的腳本要加 `--ok-codes 0,1`，否則會被記成 crashed。
- 白名單 GPU 0–6、3–6 優先；使用率 > 25% 或顯存不足的卡自動跳過。
- 工作在下 `add` 的那個目錄執行，輸出寫進 `~/.local/state/gpusched/logs/<專案>/`。
- 完成事件用 `Monitor` 掛 `gpusched events --project Tonsil_to_MCL`，**取代 `279_job_events.sh`**
  （279 的名稱篩選是壞的，已由另一個工作階段查證）。
- 要重啟 260 必須先 `rm -f results/sched/STOP`，那支刻意不自己移除哨兵。

**`status=ok` 不等於成功。** 分批跑的工作要自己數產出 —— 步驟 314 的做法是：
每一格確認有 20 個 `*_summary_confidences.json` 之後才寫哨兵檔
`results/314_batch_<構築>.done`，並把逐格樣本數寫進去，排程器的 `--done` 只認那個檔。

## 跑完之後多了一道關卡（2026-11-30）

寫 `results/NNN_CONCLUSION_AUDIT.md`，用
`python3 -I scripts/313_conclusion_audit.py --check <那份>` 通過，才可以把結論說出去。
`112_build_report.py` 會呼叫 `--pairing`，稽核沒齊備就不建置交件報告。
規則與自我檢定見 `docs/CONCLUSION_AUDIT.md`。

## 宣告顯存要看「同卡的別人會不會長大」（2026-12-01）

步驟 327 在 GPU 6 上跑，前兩格成功、後兩格 **CUDA_ERROR_OUT_OF_MEMORY**。
原因不是複合體變大（失敗的兩格與成功那格同樣大小），而是**同一張卡上別人的行程
在我們跑的過程中長大**，把餘裕吃掉了。

當時的狀況：`nvidia-smi` 顯示 GPU 6 已用 26,370 MiB（餘 14,590），
而我宣告 `--vram 18000` —— 排程器依它當下讀到的餘裕判定可排，
但那個判定在工作執行期間不會重新檢查。

**做法**：宣告**完整的預期峰值**，而不是「剛好塞得進目前餘裕」的數字。
寧可讓工作在佇列裡等一張真正空的卡，也不要擠進去跑一半才 OOM ——
失敗的那半不只浪費卡時間，還會讓排程紀錄多一筆要追的非 ok。
重排時腳本會跳過已完成的格，所以等待的成本只有時間。

**連帶**：本專案的禮貌規則（使用率 > 25% 或顯存不足的卡視為他人佔用）是**排程時**的
判斷；它擋不住執行期間才長大的鄰居。這一條是那個規則的已知界限，不是它失效。

## 兩個 AF3 的設定：讓工作塞進小卡，以及別再重複編譯（2026-12-01）

負責人 2026-12-01 指示「讓我們的工作塞進現在真的空的那張卡」。AF3 的
`docs/performance.md` 給了官方做法。

**① 統一記憶體（unified memory）—— 不要 OOM，代價是變慢**

```sh
XLA_PYTHON_CLIENT_PREALLOCATE=false   # 本專案已經在設
TF_FORCE_UNIFIED_MEMORY=true
XLA_CLIENT_MEM_FRACTION=<倍數>
```

原廠建議 `3.2`，但**本專案不能照抄**：那表示允許用到卡容量的 3.2 倍
（40 GB 的卡 → 約 131 GB），而帳號的 cgroup 記憶體上限是 **128 GB**
（見 `cgroup-memory-limit` 的教訓：`free` 顯示 1007 GB 是假的）。
所以要用較小的倍數（例如 `1.5`），並**把溢出的量算進 `gpusched add --ram`**，
否則會從 GPU 的 OOM 換成 cgroup 的 OOM —— 那更難查。

**② JAX 持久編譯快取 —— 對本專案特別有價值**

`run_alphafold.py --jax_compilation_cache_dir <目錄>`。
文件原話是「編譯時間主宰單一 fold job 的執行時間，對小輸入尤其明顯」。
本專案的 AF3 工作幾乎都是**很多個小格**（每格 20 樣本、一格一個複合體），
所以每一格都在重複編譯。這個快取應該能明顯縮短整批時間。
**還沒實測**，下一個 AF3 工作會帶上並記錄前後差異。

## HMMER 與排版器（2026-12-02 裝，負責人同意）

兩個都用 `mamba create --prefix env/<名>`，**而且一定要先設**
`CONDA_PKGS_DIRS=/raid/jupyter-alz.ee09/Tonsil_to_MCL/env/pkgs`：
conda 設定裡第一個 `pkgs_dirs` 是 `/opt/tljh/user/pkgs`，**不可寫**，
而不可寫的 pkgs cache 會把環境弄壞（既有的 549 筆快取就在 `env/pkgs`）。

### `env/hmmer` —— AF3 的 MSA 管線（147 MB）

```
CONDA_PKGS_DIRS=.../env/pkgs mamba create -y --prefix env/hmmer \
    -c conda-forge -c bioconda 'hmmer=3.4'
```

`jackhmmer`／`nhmmer`／`hmmalign`／`hmmsearch`／`hmmbuild` 五個都在
`env/hmmer/bin/`，實測 `jackhmmer` 可跑（HMMER 3.4，自比小檔結束碼 0）。
AF3 的旗標預設是 `shutil.which()`，所以要嘛把 `env/hmmer/bin` 放進 `PATH`，
要嘛傳 `--jackhmmer_binary_path=...` 等四個路徑。
資料庫在 `/mnt/af3_databases`（9/9 完成），AF3 用 `--db_dir=/mnt/af3_databases`。

### `env/render` —— 真實排版檢查（Chromium）

```
mamba create -y --prefix env/render -c conda-forge python=3.11 pip
PLAYWRIGHT_BROWSERS_PATH=.../env/render/browsers env/render/bin/pip install playwright pypdf
PLAYWRIGHT_BROWSERS_PATH=... env/render/bin/playwright install chromium
mamba install -y --prefix env/render -c conda-forge xorg-libxdamage
```

**兩個坑**：

1. `conda-forge` **沒有叫 `chromium` 的套件**（`mamba create ... chromium` 會說
   「does not exist」）。走 playwright，它會抓 `chrome-headless-shell`。
2. 抓下來的 Chromium **缺一個系統函式庫** `libXdamage.so.1`，而
   `playwright install-deps` 要 root。用 `ldd` 列出來只缺這一個，
   conda-forge 的 `xorg-libxdamage` 補上即可，**不需 root**。
   跑的時候必須設 `LD_LIBRARY_PATH=env/render/lib`，否則 Chromium 起不來
   （錯誤訊息是 `TargetClosedError`，真正的原因要往下看 browser logs 才看得到）。

檢查用 `scripts/114_render_check.py`（它會自己確認那兩個環境變數有設）：

```
LD_LIBRARY_PATH=.../env/render/lib env/render/bin/python -I scripts/114_render_check.py
```

**為什麼要這一關**：`113_estimate_pages.py` 是估算器，它說「96%、放得下」
只是估計；交件的硬性條件是「每語言五頁 A4」，那件事只有排版引擎能答。
用 Chromium 是因為驗收時看的是瀏覽器列印預覽，而那就是同一個引擎。

> **交件 PDF 也是用它（2026-12-05 追加）**：`114_render_check.py --keep <目錄>`
> 會用同一個 Chromium 寫出 `FINAL_REPORT.pdf` 與 `FINAL_REPORT.zh.pdf`。
> **英文那份已提交到倉庫根目錄**，因為 GitHub 會直接在瀏覽器裡顯示 `.pdf`，
> 那是讀者的一鍵路徑。**中文那份不提交**：這台機器沒有中日韓字型，
> 轉出來每個字都是空框（見下一節），中文版要從有字型的瀏覽器自己列印。

## AF3 的 MSA 階段實際吃多少資源（2026-12-02 實測）

排程宣告常常猜錯，這裡記實測值。

- **AF3 把四個資料庫的搜尋平行跑**（uniref90／uniprot／bfd／mgnify），
  每個一個 `jackhmmer` 行程，各吃 `--jackhmmer_n_cpu` 條；
  **但它不把不同鏈平行處理** —— 同時只有 4 個 `jackhmmer`，不是 8 個。
  （我一度以為是 8，那是計數迴圈的假象；去重 PID 之後是 4。）
- **真正的瓶頸是 NFS I/O，不是 CPU**：`--cpu 6` × 4 個行程，
  cgroup 的 `cpu.stat` 實測只用 **約 4 核**（10 秒 41 核秒）。
  要讀的四個庫合計約 305 GB，而 NFS 循序讀取實測 **284 MB/s**。
- 所以**宣告 8 核就夠**（2 倍實測值）。我這次宣告 24 是超額保留 ——
  安全方向，但對共用帳號是浪費。
- `jackhmmer` 的 task 數會遠多於 `--cpu`（實測 4 個行程共 536 個 task），
  **所以不要用 task 數估 CPU 用量**，要讀 cgroup 的 `cpu.stat`。
- 第一次排程時我寫 `--jackhmmer_n_cpu=16`，尖峰 4×16=64，
  既超過帳號的 32 核上限、又只向排程器宣告 16 —— **宣告不實**。
  已改成 6（尖峰 24）。教訓：**宣告之前先確認那個旗標會被乘以幾**。

## 114 的頁數檢查在這台機器上量不準中文（2026-12-04 發現）

`scripts/114_render_check.py` 用真實 Chromium 排版，這是對的；但**這台機器沒有安裝
任何中日韓字型**（`fc-list | grep -i cjk` 回 0，全機只有 71 個字型檔，都在
`/usr/share/fonts/truetype`）。所以中文版報告是用替代字形（豆腐框）量出來的，
字寬與真正的中文字型不同，**中文那一邊的「五頁」不是硬證據**。

- **英文版也不是用設計指定的字型量的**（2026-12-05 更正，原本這裡寫「不受影響」，講得太強）：
  樣板宣告 `Charter`／`Georgia`／`Helvetica Neue`，這台機器一個都沒有，`fc-match` 全部落到 DejaVu。
  所以英文版的「五頁」也是替代字型量的，只是 Latin 的替代字型度量相近，風險小得多。
  已改成量**容忍度**而不是只量一次，而且**做成 `114` 的旗標入庫**：
  `scripts/114_render_check.py --tolerance FINAL_REPORT.html FINAL_REPORT.zh.html`。

**步階必須分語言**，這是第一版寫錯的地方：對拉丁字母加 0.40 em 會變成十頁，毫無意義。

| | 風險是什麼 | 測到哪 | 結果 |
|---|---|---|---|
| 拉丁 | 別的字型寬幾個百分點 | +2% | 英文版仍五頁，最滿頁 267.7 mm |
| 中文 | 替代字形 **0.60 em** vs 真中文字型 **1.0 em**（全角） | **+0.40 em**（補回全角） | 中文版仍五頁，最滿頁 259.9 mm；+0.45 em 也還是五頁 |

0.60 em 這個數字是量出來的（在 zh 檔裡放一個 `font-size:100px` 的探針量中文字的平均前進寬度）。
**所以中文的五頁是一個上界，不只是兩個訊號剛好一致**：樣板的行高全是無單位倍數、由字級算出，
不隨字型變，換字型唯一會變的量就是字寬，而字寬已經被全角壓住。
仍有一項未測：真正的中文字型有自己的斷行規則（禁則），要印紙本前還是看一次。
- 中文版目前靠兩個互相獨立的訊號：114 的真實渲染（替代字形）說五頁，
  而 `113_estimate_pages.py`（自己算中文字寬，見其 `CJK` 正規式）說最滿的一頁 94%。
  兩邊一致才敢說五頁。
- **要印中文紙本之前**，在有中文字型的機器上再看一次版面。
- 想修掉這個限制：裝一套 CJK 字型（例如 conda-forge 的 `fonts-conda-ecosystem`
  或 Noto CJK）到 `env/render`，**但這是裝第三方套件，要先問負責人**。

## 調五頁版面時不要信 113 的圖頁估算（2026-12-05 實測）

主線版報告排版時，`113_estimate_pages.py` 與真實渲染對不上，而且方向不一致：

- 圖那一頁 113 估 **153.7 mm**，真實渲染 **258 mm** —— 低估 100 mm（它不知道 SVG 的長寬比）。
- 文字頁相反，113 會高估（某一頁估 108%，真實 95%）。

所以調頁面分配時要直接量，別用 113 當回饋迴圈：

```python
pg.emulate_media(media="print")
pg.evaluate("""() => [...document.querySelectorAll('.sheet')].map(
    s => s.getBoundingClientRect().height*25.4/96)""")   # mm
```

一頁能放的高度約 **273 mm**（A4 297 − 上下邊界 11/10，再扣掉邊界收合的誤差）；
量到 274 mm 就會溢成第六頁。113 仍有用（它自己算中文字寬，是中文版唯一的獨立訊號），
但「幾頁」只以 `114_render_check.py` 為準。
