#!/usr/bin/env python
"""步驟 340：接受家族定位，把毒性推理重做一遍。

規則來自 `results/340_PREREGISTRATION.md`（2026-12-03 00:46，**寫在算任何
DepMap 數字與查任何文獻之前**提交）。

`README.md` 自步驟 236 起就寫著「Treat it as a small-Maf-family binder, and
re-do the toxicity reasoning accordingly」。**那個 re-do 從來沒做。** 本支做它。

三問：
  Q1 會打到誰 —— 用步驟 338 的**實測**配對表（不重算）。
  Q2 打掉會怎樣（細胞株）—— DepMap 24Q4，含一個合併旁系緩衝量的檢定與隨機對照。
  Q3 打掉會怎樣（活體）—— PubMed 摘要**逐字**取句；取不到就標「未能逐字查證」。

零 GPU。用法：env/tonsilmcl/bin/python -I scripts/340_family_positioning.py
"""
# preflight-env: env/tonsilmcl
import argparse
import importlib.util as _u
import json
import os
import re
import ssl
import sys
import urllib.parse
import urllib.request

import numpy as np
import pandas as pd

BASE = "/raid/jupyter-alz.ee09/Tonsil_to_MCL"
RES = f"{BASE}/results"
DM = f"{BASE}/data/depmap"
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
TOOL = "regulatory-genomics-pipeline"   # 一般性客戶端名稱，不含任何個人資訊

SMAF = ["MAFG", "MAFK", "MAFF"]
TARGET = "MAFG"
POS_CTRL, NEG_CTRL = "RPL13A", "MAFA"
DEP_CUT = -0.5
EXPR_CUT = 1.0
N_NULL = 500
NULL_SEED = 0
G1_POS_MEDIAN, G1_POS_FRAC, G1_NEG_MEDIAN = -0.5, 0.90, -0.25
S234_RHO_MAFK = 0.094        # 步驟 234 的 MAFK 單獨版（V7 的比較基準，註冊寫定）
S234_JSON = f"{RES}/234_mafg_dossier.json"   # 合併版的原始數字從這裡讀，不寫死


def _s234_replication(rho_comb):
    """把本步驟的合併版與步驟 234 的合併版並排。

    **為什麼要有這一段**：預先註冊把「兩個旁系合計」寫成從未做過的檢定，
    而 234 的 S3 其實做過了。錯誤留在已提交的註冊裡改不掉，
    所以在輸出裡把它說清楚，並把它當成複驗來報。
    """
    try:
        with open(S234_JSON, encoding="utf-8") as fh:
            s3 = json.load(fh)["S3_family_redundancy"]
    except (OSError, KeyError, ValueError):
        return {"status": "讀不到 results/234_mafg_dossier.json 的 S3"}
    r234 = float(s3["spearman_r"])
    return {
        "prereg_said": ("步驟 234 只測過 `MAFK` 單獨（ρ = +0.094）——"
                        "**這句是錯的**，見下"),
        "step234_combined_rho": r234,
        "step234_combined_empirical_p": float(s3["empirical_p"]),
        "step234_null": {"n": int(s3["null_n"]), "matched": False,
                         "note": "999 個隨機基因，未依表現量配對"},
        "step234_method": "把 MAFF 與 MAFK 的 log2(TPM+1) **直接相加**",
        "this_step_method": "先轉回線性 TPM 相加、再取 log2(x+1)（容量相加）",
        "this_step_rho": float(rho_comb),
        "abs_difference": abs(float(rho_comb) - r234),
        "reading": ("所以本步驟的 Q2 **不是新檢定，是換算法重測**。"
                    "兩種算法差 %.4f，所以那個相關不是「把 log 相加」造成的假象 ——"
                    "這是複驗，而複驗的價值在於它本來可能不一致。"
                    % abs(float(rho_comb) - r234)),
        "what_this_changes_about_P3": ("P3 預測「合併版 > MAFK 單獨版」，而 234 的"
                                       "自有數字（合併 0.0776 < MAFK 0.0936）"
                                       "**本來就已經指向判否**。"
                                       "所以 P3 不是一個未知問題，是我沒去讀自己的舊結果。"),
    }
V7_FRACTION = 0.10

_SYS_CA = "/etc/ssl/certs/ca-certificates.crt"
CTX = (ssl.create_default_context(cafile=_SYS_CA)
       if os.path.exists(_SYS_CA) else ssl.create_default_context())

# G3：四條陳述，各自要一段摘要句**真的在斷言那件事**。
#
# 第一版的比對規則只要求「同一句裡有基因型關鍵詞 ＋ 表現型關鍵詞」，
# 結果四條全部「通過」，但其中兩條的句子根本沒在斷言該陳述 ——
# 例如三基因剔除那條撈到的是「developed normally until embryonic day 9.5」
# （那是「正常發育到 E9.5」，不是致死）。**這是我自己的守門精度不足**，
# 在把結論寫出去之前自己讀了每一句才抓到。
# 現在每條除了基因型與表現型，還要有一個**斷言詞**（assert），
# 而且會把前三個候選句一起存進輸出，讓讀者自己核對。
LIT_CLAIMS = {
    "triple_ko_embryonic_lethal": {
        "label": "三個小 MAF 全剔除 → 胚胎致死",
        "query": ("(MafF[tiab] AND MafG[tiab] AND MafK[tiab]) AND "
                  "(knockout[tiab] OR deficient[tiab]) AND "
                  "(embryonic[tiab] OR lethal[tiab] OR liver[tiab])"),
        "genotype": [r"triple[- ]?knockout", r"triple[- ]?mutant",
                     r"Maff.{0,30}Mafg.{0,30}Mafk",
                     r"MafF.{0,30}MafG.{0,30}MafK",
                     r"all three small Maf"],
        "phenotype": [r"lethal", r"died", r"death", r"hypoplasia"],
        "assert": [r"lethal", r"died", r"death"]},
    "mafg_single_ko_mild": {
        "label": "`Mafg` 單獨剔除 → 輕度表現型",
        "query": ("MafG[tiab] AND (knockout[tiab] OR null[tiab] OR "
                  "deficient[tiab]) AND (thrombocytopenia[tiab] OR "
                  "ataxia[tiab] OR platelet[tiab])"),
        "genotype": [r"MafG[- ]?(null|deficient|knockout)",
                     r"mafG[- ]?(null|deficient|knockout)",
                     r"Mafg\s*-?/-?", r"lacking MafG", r"MafG-deficient"],
        "phenotype": [r"thrombocytopenia", r"ataxia", r"platelet"],
        "assert": [r"\bmild", r"no (apparent|obvious) phenotype",
                   r"less severe"]},
    "mafg_mafk_compound_severe": {
        "label": "`Mafg`／`Mafk` 複合剔除 → 血小板低下等多重缺陷",
        "query": ("MafG[tiab] AND MafK[tiab] AND (thrombocytopenia[tiab] OR "
                  "platelet[tiab] OR megakaryocyte[tiab])"),
        "genotype": [r"Mafg.{0,40}Mafk", r"MafG.{0,40}MafK",
                     r"mafG.{0,40}mafK"],
        "phenotype": [r"thrombocytopenia", r"platelet", r"megakaryocyt"],
        "assert": [r"thrombocytopenia", r"cause", r"defect", r"lethality"]},
    "nfe2_arm_loss_causes_cytopenia": {
        "label": ("小 MAF 的夥伴臂 `NFE2`（p45）**被擾動**時與血小板低下／貧血相關"
                  "（**人類**遺傳學的關聯，不是小鼠；而且取回的那一篇是"
                  "**同型接合 in-frame 重複**，不是功能喪失 —— "
                  "所以這條只能支持「擾動 NFE2 臂在血液學上有代價」，"
                  "不能支持「阻斷 NFE2 臂等於這個表現型」）"),
        "query": ("(NFE2[tiab] OR NF-E2[tiab] OR p45[tiab]) AND "
                  "(thrombocytopenia[tiab] OR platelet[tiab] OR anemia[tiab]) "
                  "AND (deficien*[tiab] OR knockout[tiab] OR variant[tiab] OR "
                  "mutation[tiab] OR duplication[tiab])"),
        # NFE2 不可以匹配到 NFE2L1／NFE2L2／NFE2L3（那是夥伴的夥伴，不是同一個基因）
        "genotype": [r"NFE2(?!L)", r"NF-E2(?!L)", r"\bp45\b"],
        "phenotype": [r"thrombocytopenia", r"platelet", r"anemia", r"anaemia"],
        "assert": [r"thrombocytopenia", r"anemia", r"anaemia",
                   r"associated with", r"cause"]},
}


def log(*a):
    print("[340]", *a, flush=True)


def _load(name, path):
    s = _u.spec_from_file_location(name, path)
    m = _u.module_from_spec(s)
    m.__dict__["__name__"] = name
    s.loader.exec_module(m)
    return m


M306 = _load("_m306", f"{BASE}/scripts/306_gate_validator.py")


def spearman(x, y):
    x, y = np.asarray(x, float), np.asarray(y, float)
    ok = np.isfinite(x) & np.isfinite(y)
    if ok.sum() < 8:
        return float("nan")
    rx = pd.Series(x[ok]).rank().to_numpy()
    ry = pd.Series(y[ok]).rank().to_numpy()
    rx, ry = rx - rx.mean(), ry - ry.mean()
    d = np.sqrt((rx ** 2).sum() * (ry ** 2).sum())
    return float((rx * ry).sum() / d) if d else float("nan")


def pick(header, genes):
    out = {}
    for g in genes:
        for c in header.columns:
            if c.split(" (")[0] == g:
                out[g] = c
                break
    return out


def eutils(path, params):
    url = f"{EUTILS}/{path}?" + urllib.parse.urlencode(
        {**params, "tool": TOOL})
    with urllib.request.urlopen(url, timeout=60, context=CTX) as r:
        return r.read().decode("utf-8", "replace")


def pubmed_abstracts(query, retmax=8):
    """回傳 [(pmid, 標題, 摘要)]；查不到回空清單。純讀取，不轉載全文。"""
    try:
        js = json.loads(eutils("esearch.fcgi",
                               {"db": "pubmed", "term": query,
                                "retmax": retmax, "retmode": "json"}))
        ids = js["esearchresult"].get("idlist", [])
    except Exception as exc:                                  # noqa: BLE001
        log("  PubMed 查詢失敗：%s" % exc)
        return []
    if not ids:
        return []
    try:
        txt = eutils("efetch.fcgi", {"db": "pubmed", "id": ",".join(ids),
                                     "rettype": "abstract", "retmode": "text"})
    except Exception as exc:                                  # noqa: BLE001
        log("  PubMed 取摘要失敗：%s" % exc)
        return []
    out, blocks = [], re.split(r"\n\n(?=\d+\.\s)", txt)
    for b, pid in zip(blocks, ids):
        m = re.search(r"PMID:\s*(\d+)", b)
        out.append(((m.group(1) if m else pid), b.strip()))
    return out


def sentences(block):
    """切句。**跳過縮寫表**：摘要末尾的 Abbreviations 區塊會把不相關的基因名
    黏進同一「句」，第二版就是這樣撈到一篇 ITP 巨噬細胞的句子
    （裡面的 NFE2 其實是縮寫表裡的 NFE2L2）。"""
    body = re.sub(r"\s+", " ", block)
    body = re.split(r"Abbreviations?\b", body)[0]
    return [s.strip() for s in re.split(r"(?<=[.!?])\s+", body) if len(s) > 40]


def main():
    ap_ = argparse.ArgumentParser()
    ap_.add_argument("--outstem", default=f"{RES}/340_family_positioning")
    ap_.add_argument("--no-net", action="store_true",
                     help="跳過 PubMed（離線測試用；Q3 一律記為未查證）")
    a_ = ap_.parse_args()

    out = {"prereg": "results/340_PREREGISTRATION.md",
           "what_this_does": ("補上 README 第 151 行自己承諾、但從未做過的那半句："
                              "re-do the toxicity reasoning accordingly"),
           "zero_gpu": True}

    def write(rc):
        json.dump(out, open(f"{a_.outstem}.json", "w"), indent=2,
                  ensure_ascii=False)
        return rc

    # ================= Q1：會打到誰（用 338 的實測表，不重算） =================
    d338 = json.load(open(f"{RES}/338_negative_design.json"))
    q1 = d338["Q1_measured_family_separation"]
    engaged, spared = [], []
    for k, v in q1["by_family_pair"].items():
        if "sMAF" not in k:
            continue
        other = [p for p in k.split(" x ") if p != "sMAF"] or ["sMAF"]
        rec = {"partner_family": other[0], "n_pairs": v["n"],
               "n_binding": v["n_bind"], "bind_rate": v["bind_rate"],
               "strongest": v["pairs"][:3]}
        (engaged if v["n_bind"] > 0 else spared).append(rec)
    out["Q1_who_gets_engaged"] = {
        "source": "results/338_negative_design.json（實測親和力，不是模型分數）",
        "engaged_families": sorted(engaged, key=lambda r: -r["bind_rate"]),
        "spared_families": spared,
        "reading": ("打在小 MAF 拉鍊面上的分子，依實測會影響的是小 MAF 自己與"
                    "NFE2 類／BACH 這些**夥伴側**的配對；Jun／Fos 那一側本來就沒有配對"),
    }
    log("Q1 會被牽動的家族（實測有結合）：%s"
        % [(r["partner_family"], "%d/%d" % (r["n_binding"], r["n_pairs"]))
           for r in out["Q1_who_gets_engaged"]["engaged_families"]])
    log("Q1 本來就沒有配對的家族：%s"
        % [(r["partner_family"], "%d/%d" % (r["n_binding"], r["n_pairs"]))
           for r in spared])

    # ================= Q2：DepMap =================
    need = SMAF + [POS_CTRL, NEG_CTRL]
    he = pd.read_csv(f"{DM}/CRISPRGeneEffect.csv", nrows=0)
    ce = pick(he, need)
    E = pd.read_csv(f"{DM}/CRISPRGeneEffect.csv",
                    usecols=[he.columns[0]] + list(ce.values())
                    ).set_index(he.columns[0])
    E.columns = [c.split(" (")[0] for c in E.columns]
    hx = pd.read_csv(f"{DM}/OmicsExpressionProteinCodingGenesTPMLogp1.csv",
                     nrows=0)
    all_genes = [c for c in hx.columns[1:]]
    cx = pick(hx, need)
    rng = np.random.default_rng(NULL_SEED)

    # G1
    g1 = {}
    for g, lo in ((POS_CTRL, None), (NEG_CTRL, None)):
        v = E[g].dropna() if g in E.columns else pd.Series(dtype=float)
        g1[g] = {"n": int(len(v)),
                 "median": float(v.median()) if len(v) else None,
                 "frac_dependent": float((v < DEP_CUT).mean()) if len(v) else None}
    ok_pos = (g1[POS_CTRL]["median"] is not None
              and g1[POS_CTRL]["median"] <= G1_POS_MEDIAN
              and g1[POS_CTRL]["frac_dependent"] >= G1_POS_FRAC)
    ok_neg = (g1[NEG_CTRL]["median"] is not None
              and g1[NEG_CTRL]["median"] >= G1_NEG_MEDIAN)
    out["G1_depmap_controls"] = {
        "per_gene": g1, "requirements": {
            "positive": "%s 中位 ≤ %.2f 且依賴株比例 ≥ %.2f"
                        % (POS_CTRL, G1_POS_MEDIAN, G1_POS_FRAC),
            "negative": "%s 中位 ≥ %.2f" % (NEG_CTRL, G1_NEG_MEDIAN)},
        "pass": bool(ok_pos and ok_neg)}
    log("G1 %s 中位 %.3f／依賴株 %.3f；%s 中位 %.3f → %s"
        % (POS_CTRL, g1[POS_CTRL]["median"], g1[POS_CTRL]["frac_dependent"],
           NEG_CTRL, g1[NEG_CTRL]["median"],
           "過" if out["G1_depmap_controls"]["pass"] else "**不過**"))
    if not out["G1_depmap_controls"]["pass"]:
        out["verdict"] = {"call": "VOID_depmap_mismatch",
                          "reason": "DepMap 的已知答案對照不過"}
        log("*** 判定：VOID_depmap_mismatch ***")
        return write(1)

    # 各小 MAF 的依賴
    dep = {}
    for g in SMAF:
        v = E[g].dropna()
        dep[g] = {"n": int(len(v)), "median": float(v.median()),
                  "frac_dependent": float((v < DEP_CUT).mean()),
                  "n_dependent": int((v < DEP_CUT).sum())}
    sub = E[SMAF].dropna()
    any_dep = (sub < DEP_CUT).any(axis=1)
    out["Q2_dependency"] = {
        "dep_cut": DEP_CUT, "per_gene": dep,
        "n_lines_with_all_three_measured": int(len(sub)),
        "frac_lines_dependent_on_any_small_MAF": float(any_dep.mean()),
        "frac_lines_dependent_on_none": float(1 - any_dep.mean()),
        "single_knockout_caveat": (
            "**這是單基因剔除的結果，與同時阻斷三個的效果無關。** "
            "DepMap 沒有三基因同時剔除的資料，所以這些數字不能當成"
            "家族層級藥物的安全性證據（G4）"),
    }
    log("Q2 依賴株比例：%s；對三個都不依賴的株 %.3f"
        % ({g: round(dep[g]["frac_dependent"], 4) for g in SMAF},
           out["Q2_dependency"]["frac_lines_dependent_on_none"]))

    # 共同表現廣度
    X = pd.read_csv(f"{DM}/OmicsExpressionProteinCodingGenesTPMLogp1.csv",
                    usecols=[hx.columns[0]] + list(cx.values())
                    ).set_index(hx.columns[0])
    X.columns = [c.split(" (")[0] for c in X.columns]
    xs = X[SMAF].dropna()
    allexp = (xs > EXPR_CUT).all(axis=1)
    mod = pd.read_csv(f"{DM}/Model.csv").set_index("ModelID")
    lin = mod["OncotreeLineage"].astype(str).reindex(xs.index)
    by_lin = pd.DataFrame({"lineage": lin, "all3": allexp.values}).dropna()
    out["Q2_expression_breadth"] = {
        "expr_cut_log2tpm1": EXPR_CUT,
        "n_lines": int(len(xs)),
        "frac_lines_expressing_all_three": float(allexp.mean()),
        "per_gene_frac_expressing": {g: float((xs[g] > EXPR_CUT).mean())
                                     for g in SMAF},
        "n_lineages": int(by_lin.lineage.nunique()),
        "n_lineages_with_all_three_in_majority": int(
            (by_lin.groupby("lineage").all3.mean() > 0.5).sum()),
        "reading": ("若三個小 MAF 幾乎處處同時表現，**標的層面沒有腫瘤專一的窗口**；"
                    "腫瘤專一性只能靠遞送或靠下游（SLC7A11 的表現窗口）"),
    }
    log("Q2 三個小 MAF 同時表現的細胞株比例 %.4f；%d 個譜系中有 %d 個是多數株都同時表現"
        % (out["Q2_expression_breadth"]["frac_lines_expressing_all_three"],
           out["Q2_expression_breadth"]["n_lineages"],
           out["Q2_expression_breadth"]["n_lineages_with_all_three_in_majority"]))

    # 合併旁系緩衝量 vs MAFG 依賴
    def buffer_from(cols_log):
        lin_tpm = (2.0 ** cols_log) - 1.0
        return np.log2(lin_tpm.sum(axis=1) + 1.0)

    common = sorted(set(E.index) & set(X.index))
    y = E.loc[common, TARGET]
    buf = buffer_from(X.loc[common, ["MAFK", "MAFF"]])
    rho_comb = spearman(buf, y)
    rho_mafk = spearman(X.loc[common, "MAFK"], y)
    rho_maff = spearman(X.loc[common, "MAFF"], y)

    # 虛無：500 組隨機基因對，依平均表現十分位與 MAFK/MAFF 配對
    means_ref = None
    chunk = pd.read_csv(f"{DM}/OmicsExpressionProteinCodingGenesTPMLogp1.csv",
                        usecols=[hx.columns[0]] + all_genes[:1]).set_index(
                            hx.columns[0])
    del chunk
    # 為了配對十分位，先用一個隨機子樣本估全基因的平均表現分布
    samp = list(rng.choice(all_genes, size=min(3000, len(all_genes)),
                           replace=False))
    Xs = pd.read_csv(f"{DM}/OmicsExpressionProteinCodingGenesTPMLogp1.csv",
                     usecols=[hx.columns[0]] + samp).set_index(hx.columns[0])
    Xs = Xs.reindex(common)
    mu = Xs.mean(axis=0)
    ref_mu = [X.loc[common, "MAFK"].mean(), X.loc[common, "MAFF"].mean()]
    means_ref = [float(v) for v in ref_mu]
    q = mu.rank(pct=True)
    tol = 0.10
    pool = {}
    for i, r in enumerate(ref_mu):
        target_pct = float((mu < r).mean())
        pool[i] = [g for g in samp
                   if abs(float(q[g]) - target_pct) <= tol]
    null_rho = []
    for _ in range(N_NULL):
        if not pool[0] or not pool[1]:
            break
        g1n = rng.choice(pool[0])
        g2n = rng.choice(pool[1])
        if g1n == g2n:
            continue
        b = buffer_from(Xs[[g1n, g2n]])
        v = spearman(b, y)
        if np.isfinite(v):
            null_rho.append(v)
    null_rho = np.asarray(null_rho, float)
    emp_p = (float((np.abs(null_rho) >= abs(rho_comb)).mean())
             if len(null_rho) else float("nan"))
    shp = M306.shape(null_rho) if len(null_rho) > 5 else None
    out["Q2_paralogue_buffer"] = {
        "statistic": "Spearman(合併旁系緩衝量, MAFG gene effect)",
        "direction": "正值 = 旁系量多則 MAFG 依賴較淺（gene effect 較接近 0）",
        "n_lines": int(len(common)),
        "rho_combined": rho_comb, "rho_MAFK_only": rho_mafk,
        "rho_MAFF_only": rho_maff,
        "step234_rho_MAFK": S234_RHO_MAFK,
        # **預先註冊寫錯了一件事，照實記在這裡。** 註冊第 2 節說「步驟 234 只測過
        # `MAFK` 單獨」。不對：234 的 S3 **已經**測過兩個旁系合計（ρ = +0.07756、
        # 經驗 p = 0.0190），只是它把 log2(TPM+1) **直接相加**，而本步驟是先轉回
        # 線性 TPM 相加再取 log（容量相加）。所以本步驟的 Q2 不是新檢定，
        # 是**換算法重測**，而兩者差 0.0005 —— 這反而是一次有用的複驗：
        # 那個相關不是「把 log 相加」造成的假象。
        "replication_of_step234": _s234_replication(rho_comb),
        "null": {"n": int(len(null_rho)),
                 "sd": float(null_rho.std(ddof=1)) if len(null_rho) > 2 else None,
                 "mean": float(null_rho.mean()) if len(null_rho) else None,
                 "matched_on": "平均表現百分位（容差 %.2f）" % tol,
                 "reference_means_log2tpm1": means_ref,
                 "shape": ({k: shp[k] for k in
                            ("n", "sd", "max_gap", "main_n", "main_sd",
                             "gap_over_main_sd", "gap_crit_95",
                             "shape_verdict", "shape_verdict_why")}
                           if shp else None)},
        "empirical_p": emp_p,
        "v7_vs_step234": {
            "reference_rho": S234_RHO_MAFK,
            "ratio": (abs(rho_comb) / S234_RHO_MAFK) if S234_RHO_MAFK else None,
            "indistinguishable_from_single":
                bool(abs(abs(rho_comb) - S234_RHO_MAFK)
                     <= V7_FRACTION * S234_RHO_MAFK)},
        "call": ("paralogue_buffer_supported" if (np.isfinite(emp_p)
                                                  and emp_p < 0.05)
                 else "paralogue_buffer_not_supported"),
        "G2_pass": bool(np.isfinite(emp_p)),
    }
    log("Q2 緩衝：合併 ρ %+.4f（MAFK 單獨 %+.4f、MAFF 單獨 %+.4f；步驟 234 是 %+.3f）"
        "｜虛無 n=%d、sd %s｜經驗 p %s → %s"
        % (rho_comb, rho_mafk, rho_maff, S234_RHO_MAFK, len(null_rho),
           ("%.4f" % null_rho.std(ddof=1)) if len(null_rho) > 2 else "NA",
           ("%.4f" % emp_p) if np.isfinite(emp_p) else "NA",
           out["Q2_paralogue_buffer"]["call"]))

    # ================= Q3：文獻逐字查證 =================
    lit = {}
    for key, spec in LIT_CLAIMS.items():
        rec = {"label": spec["label"], "query": spec["query"],
               "verified": False, "evidence": None,
               "n_abstracts_scanned": 0, "pmids": [],
               "n_candidate_sentences": 0, "candidates_kept": []}
        if not a_.no_net:
            got = pubmed_abstracts(spec["query"])
            rec["n_abstracts_scanned"] = len(got)
            rec["pmids"] = [p for p, _ in got]
            cands = []
            for pmid, block in got:
                for sen in sentences(block):
                    hit_g = any(re.search(p, sen, re.I) for p in spec["genotype"])
                    hit_p = any(re.search(p, sen, re.I) for p in spec["phenotype"])
                    hit_a = any(re.search(p, sen, re.I) for p in spec["assert"])
                    if hit_g and hit_p and hit_a:
                        cands.append({"pmid": pmid, "sentence": sen[:400],
                                      "has_assertion_word": True})
                    elif hit_g and hit_p:
                        cands.append({"pmid": pmid, "sentence": sen[:400],
                                      "has_assertion_word": False})
            strong = [c for c in cands if c["has_assertion_word"]]
            rec["n_candidate_sentences"] = len(cands)
            rec["candidates_kept"] = (strong[:3] if strong else cands[:3])
            if strong:
                rec["verified"] = True
                rec["evidence"] = strong[0]
        rec["status"] = "逐字查證通過" if rec["verified"] else "未能逐字查證"
        lit[key] = rec
        log("Q3 %-45s %s%s"
            % (key, rec["status"],
               ("（PMID %s）" % rec["evidence"]["pmid"]) if rec["verified"] else ""))
        if rec["verified"]:
            log("     「%s」" % rec["evidence"]["sentence"][:200])
    n_ver = sum(1 for v in lit.values() if v["verified"])
    out["Q3_literature"] = {
        "source": "PubMed E-utilities，只取摘要文字",
        "rule": ("每一條毒性陳述都要指到一段**同時含基因型、表現型與斷言詞**的摘要句；"
                 "取不到就標「未能逐字查證」，不得寫成已知事實"),
        "verifier_limits": (
            "比對是關鍵詞層級的，**精度有限**：第一版只要求基因型＋表現型，"
            "四條全部「通過」，但其中兩句並沒有在斷言該陳述（三基因剔除那條"
            "撈到的是「developed normally until embryonic day 9.5」）。"
            "加了斷言詞之後仍然可能撈到否定句或方法句，所以每條都把前三個"
            "候選句一併存進輸出，而且我逐句讀過才寫結論。"
            "**關鍵詞比對不能代替閱讀。**"),
        "claims": lit, "n_verified": n_ver, "n_total": len(lit),
        "mouse_to_human_caveat": (
            "基因剔除是全身、永久、發育期的；藥是部分、可逆、成年的。"
            "小鼠表現型**不是**人類用藥毒性的預測值，只是「活體層級已知的後果」"),
        "G3_pass": bool(n_ver > 0)}
    if not out["Q3_literature"]["G3_pass"]:
        out["verdict"] = {"call": "VOID_literature_unverified",
                          "reason": "四條文獻陳述都取不到逐字句子，毒性段落只能寫未知"}
        log("*** 判定：VOID_literature_unverified ***")
        return write(1)

    # ================= 事先預測 =================
    preds = [
        {"id": "P1", "text": "G1 會過", "conf": 0.90,
         "hit": bool(out["G1_depmap_controls"]["pass"])},
        {"id": "P2", "text": "三個小 MAF 各自的依賴株比例都 < 5%", "conf": 0.80,
         "hit": bool(all(dep[g]["frac_dependent"] < 0.05 for g in SMAF)),
         "observed": {g: dep[g]["frac_dependent"] for g in SMAF}},
        {"id": "P3", "text": "合併緩衝量的 |ρ| 大於 MAFK 單獨版的 0.094",
         "conf": 0.60, "hit": bool(abs(rho_comb) > S234_RHO_MAFK),
         "observed": {"combined": rho_comb, "step234_MAFK": S234_RHO_MAFK}},
        {"id": "P4", "text": "G2 的經驗 p < 0.05", "conf": 0.60,
         "hit": bool(np.isfinite(emp_p) and emp_p < 0.05), "observed": emp_p},
        {"id": "P5", "text": "四條文獻陳述至少三條能逐字取回", "conf": 0.80,
         "hit": bool(n_ver >= 3), "observed": n_ver},
        {"id": "P6", "text": "三個小 MAF 同時表現的細胞株比例 > 0.90", "conf": 0.70,
         "hit": bool(out["Q2_expression_breadth"]
                     ["frac_lines_expressing_all_three"] > 0.90),
         "observed": out["Q2_expression_breadth"]
         ["frac_lines_expressing_all_three"]},
    ]
    out["predictions"] = {"rows": preds, "n_hit": sum(1 for p in preds if p["hit"]),
                          "n_total": len(preds)}
    for p in preds:
        log("預測 %s（信心 %.0f%%）：%s → %s"
            % (p["id"], 100 * p["conf"], p["text"],
               "中" if p["hit"] else "**不中**"))

    # ================= 重做後的毒性推理（結構化，供報告引用） =================
    tox = []
    tox.append({
        "level": "實測的分子範圍",
        "statement": ("打在小 MAF 拉鍊面上的分子，依實測親和力會進入的配對是"
                      "小 MAF 彼此（%d/%d）、NFE2 類（%d/%d）與 BACH（%d/%d）；"
                      "Jun／Fos 那一側實測 0/%d，**本來就不在範圍內**"
                      % (q1["by_family_pair"]["sMAF x sMAF"]["n_bind"],
                         q1["by_family_pair"]["sMAF x sMAF"]["n"],
                         q1["by_family_pair"]["NFE2-like x sMAF"]["n_bind"],
                         q1["by_family_pair"]["NFE2-like x sMAF"]["n"],
                         q1["by_family_pair"]["BACH x sMAF"]["n_bind"],
                         q1["by_family_pair"]["BACH x sMAF"]["n"],
                         q1["by_family_pair"]["Jun x sMAF"]["n"]
                         + q1["by_family_pair"]["Fos x sMAF"]["n"])),
        "evidence": "results/338_negative_design.json",
        "confidence": "實測（已發表親和力）"})
    tox.append({
        "level": "細胞株層級",
        "statement": ("單獨敲掉任一小 MAF，%d 株裡有 %.1f%% 對三個都不依賴；"
                      "各自的依賴株比例 %s。**但這是單基因剔除，"
                      "與同時阻斷三個無關**"
                      % (out["Q2_dependency"]["n_lines_with_all_three_measured"],
                         100 * out["Q2_dependency"]["frac_lines_dependent_on_none"],
                         {g: "%.1f%%" % (100 * dep[g]["frac_dependent"])
                          for g in SMAF})),
        "evidence": "results/340_family_positioning.json 的 Q2_dependency",
        "confidence": "實測（DepMap 24Q4），但只覆蓋單基因剔除"})
    tox.append({
        "level": "有沒有腫瘤專一的窗口",
        "statement": ("三個小 MAF 在 %.1f%% 的細胞株裡同時表現（%d 個譜系中 %d 個"
                      "是多數株都同時表現）→ **標的層面沒有腫瘤專一窗口**；"
                      "腫瘤專一性只能靠遞送或下游"
                      % (100 * out["Q2_expression_breadth"]
                         ["frac_lines_expressing_all_three"],
                         out["Q2_expression_breadth"]["n_lineages"],
                         out["Q2_expression_breadth"]
                         ["n_lineages_with_all_three_in_majority"])),
        "evidence": "results/340_family_positioning.json 的 Q2_expression_breadth",
        "confidence": "實測（DepMap 表現），細胞株不等於正常組織"})
    for key, rec in lit.items():
        tox.append({
            "level": "活體層級（小鼠遺傳學）",
            "statement": ("%s：%s"
                          % (key, rec["evidence"]["sentence"]
                             if rec["verified"] else "未能逐字查證，寫為未知")),
            "evidence": ("PMID %s" % rec["evidence"]["pmid"]
                         if rec["verified"] else "無"),
            "confidence": rec["status"]})
    out["redone_toxicity_reasoning"] = {
        "rows": tox,
        "bottom_line": ("家族定位把毒性的問法從「會不會打到 Jun」改成"
                        "「同時壓住三個小 MAF、連帶壓住 NFE2 類與 BACH 的配對，"
                        "在一個沒有組織窗口的標的上，代價是什麼」。"
                        "實測與細胞株能回答前半，活體層級只能引小鼠遺傳學，"
                        "而小鼠剔除不是人類用藥毒性的預測值。"),
        "what_would_decide": ("劑量可控的部分抑制（不是剔除）＋ 血小板與紅血球"
                              "生成的讀出；這不是計算能回答的"),
    }

    # ================= 判定 =================
    out["verdict"] = {
        "call": "family_level_toxicity_reasoning_rewritten",
        "reason": ("Jun 那一側實測本來就沒有配對（0/%d），所以家族定位的代價"
                   "全部落在小 MAF 自己與夥伴側；細胞株層級沒有腫瘤專一窗口"
                   "（%.1f%% 同時表現）；活體層級 %d/%d 條文獻陳述逐字查證通過。"
                   % (q1["by_family_pair"]["Jun x sMAF"]["n"]
                      + q1["by_family_pair"]["Fos x sMAF"]["n"],
                      100 * out["Q2_expression_breadth"]
                      ["frac_lines_expressing_all_three"], n_ver, len(lit))),
        "cannot_claim": [
            "不可以把「細胞株對單一小 MAF 不依賴」讀成「這個藥安全」——"
            "單基因剔除與同時阻斷三個是兩件事。",
            "不可以把小鼠剔除表現型當成人類用藥的毒性預測。",
            "不可以把 DepMap 的方向外推到病人腫瘤（風險 R4）。",
            "不可以宣稱我們的分子真的會以什麼程度結合三個小 MAF"
            "（三個共摺疊模型差距 −0.011～+0.051、方向不一致）。",
            "標成「未能逐字查證」的文獻陳述不得寫成已知事實。",
        ]}
    log("*** 判定：%s ***" % out["verdict"]["call"])
    log(out["verdict"]["reason"])

    pd.DataFrame(tox).to_csv(f"{a_.outstem}.csv", index=False)
    return write(0)


if __name__ == "__main__":
    sys.exit(main())
