#!/usr/bin/env python
"""步驟 292：設計出來的 binder 的 MHC-II 免疫原性風險（NetMHCIIpan-4.3）。

規則來自 `results/292_PREREGISTRATION.md`（在跑之前提交，commit ce82338）。

**引用義務**：任何由 NetMHCIIpan 產生的數字都必須引用
Nilsson et al., Science Advances, 2023-11-24, doi:10.1126/sciadv.adj6367。

主要讀數是**相對於天然人類 NRF2 片段**的比值 —— 因為文獻明確指出 MHC-II 預測
會高估真實抗原決定位數目，所以絕對數字不可解釋。

用法：
    python 292_mhcii.py --prep                      # 寫出 fasta 與等位基因分片
    python 292_mhcii.py --panel p300 --chunk 0      # 跑一個分片（供排程器切）
    python 292_mhcii.py --score_only                # 收結果與判定
"""
# preflight-env: env/tonsilmcl
import argparse
import glob
import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

BASE = "/raid/jupyter-alz.ee09/Tonsil_to_MCL"
RES = f"{BASE}/results"
CHAI = f"{RES}/150_chai_mut"
NLS = f"{RES}/150_chai_nls"
WORK = "/var/tmp/mhcii_292"
NMP = f"{BASE}/tools/netmhciipan/netMHCIIpan.sh"

CITATION = ("NetMHCIIpan-4.3: Nilsson et al., Science Advances, 2023-11-24, "
            "doi:10.1126/sciadv.adj6367 (PMID 38000035, PMC10672173)")

# 事先寫死的參數（預先註冊）
PEP_LEN = 15
SB_RANK = 1.0          # NetMHCIIpan 4.3 自己的強結合子預設門檻
SEC_RANKS = [2.0, 5.0]
N_PANEL = 300
PANEL_SEED = 292
N_SHUF = 100
SHUF_SEED0 = 29200
NULL_SEQS = ["M_R70A", "M_R70A_Nnls", "M_R70A_Cnls"]
# **NetMHCIIpan 把 FASTA 的名稱截斷到 15 字元**（2026-11-29 實測）。
# 原本的 `NULL_M_R70A_Nnls_000`（20 字元）會被截成 `NULL_M_R70A_Nnl`，
# 於是 100 條虛無序列併成 1 條（每等位基因 8,900 個胜肽而不是 89 個）。
# 被 G4 覆蓋閘門擋下（306 條只回來 108 條）。所以虛無序列一律用 12 字元的短名。
NAME_MAX = 15
NULL_TAG = {"M_R70A": "NUL_cand", "M_R70A_Nnls": "NUL_Nnls",
            "M_R70A_Cnls": "NUL_Cnls"}
REAL = ["M_R70A", "D1_best", "CTRLPOS_NRF2", "CTRLNEG_scram",
        "M_R70A_Nnls", "M_R70A_Cnls"]
SELF_REF = "CTRLPOS_NRF2"
T1_FACTOR = 2.0
T2_FACTOR = 1.25
T3_MAXZ = 2.0
T4_MIN_R = 0.9

# 對照（G1/G2）。G1 的依據：PDB 8PJE 是 HLA-DR1 呈現這條流感 HA306–318 胜肽。
CTRL_ALLELE = "DRB1_0101"
CTRL_PEPS = {"HA306_318": "PKYVKQNTLKLAT", "GS_negative": "GSGSGSGSGSGSG"}


def log(*a):
    print("[292]", *a, flush=True)


# --------------------------------------------------------------------------
# 序列：**一律從既有批次的實際 fasta 讀**。手打序列已經害過這個專案一次。
# --------------------------------------------------------------------------
def chain_b(path):
    chains, cur = [], None
    for line in Path(path).read_text().splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            cur = []
            chains.append(cur)
        else:
            cur.append(line)
    if len(chains) != 2:
        raise SystemExit(f"[292] {path} 應有兩條鏈，實際 {len(chains)}")
    return "".join(chains[1])


def unique_chain_b(pattern, label):
    files = sorted(glob.glob(pattern))
    if not files:
        raise SystemExit(f"[292] 找不到 {label} 的 fasta：{pattern}")
    seqs = {chain_b(f) for f in files}
    if len(seqs) != 1:
        raise SystemExit(
            f"[292] {label} 的序列在 {len(files)} 個 fasta 間不一致（{len(seqs)} 種）→ 不跑")
    return seqs.pop(), len(files)


def sequences():
    out = {}
    for b in ["M_R70A", "D1_best", "CTRLPOS_NRF2", "CTRLNEG_scram"]:
        s, n = unique_chain_b(f"{CHAI}/*__{b}.fasta", b)
        out[b] = s
        log("  %-14s %3d aa（%d 個 fasta 一致）" % (b, len(s), n))
    for b in ["M_R70A_Nnls", "M_R70A_Cnls"]:
        s, n = unique_chain_b(f"{NLS}/*__{b}.fasta", b)
        out[b] = s
        log("  %-14s %3d aa（%d 個 fasta 一致）" % (b, len(s), n))
    # 自檢：NLS 變體必須是「7 aa NLS + 6 aa 接頭 + 90 aa 候選」
    cand = out["M_R70A"]
    if out["M_R70A_Nnls"][-len(cand):] != cand:
        raise SystemExit("[292] M_R70A_Nnls 的 C 端不是候選本體 → 不跑")
    if out["M_R70A_Cnls"][:len(cand)] != cand:
        raise SystemExit("[292] M_R70A_Cnls 的 N 端不是候選本體 → 不跑")
    if len(out["M_R70A_Nnls"]) != len(cand) + 13:
        raise SystemExit("[292] NLS 變體長度不是候選 + 13 → 不跑")
    return out


def shuffles(seq, name):
    """保留組成的打亂。組成必須相同、順序必須不同。"""
    out = {}
    a = np.array(list(seq))
    for i in range(N_SHUF):
        rng = np.random.default_rng(SHUF_SEED0 + i)
        p = a.copy()
        rng.shuffle(p)
        s = "".join(p)
        if sorted(s) != sorted(seq):
            raise SystemExit("[292] 打亂改變了組成 → 不跑")
        out[f"{NULL_TAG[name]}_{i:03d}"] = s
    return out


def panels():
    alleles = [l.strip() for l in
               subprocess.run([NMP, "-list"], capture_output=True, text=True,
                              check=True).stdout.splitlines()
               if l.strip().startswith("DRB1_")]
    alleles = sorted(set(alleles))
    if len(alleles) < N_PANEL:
        raise SystemExit("[292] 支援的 DRB1 等位基因不足 %d 個" % N_PANEL)
    rng = np.random.default_rng(PANEL_SEED)
    p300 = sorted(rng.choice(np.array(alleles), size=N_PANEL,
                             replace=False).tolist())
    return {"p300": p300, "p2144": alleles}


# --------------------------------------------------------------------------
# 準備
# --------------------------------------------------------------------------
def do_prep():
    os.makedirs(f"{WORK}/in", exist_ok=True)
    os.makedirs(f"{WORK}/out", exist_ok=True)
    seqs = sequences()
    allseq = dict(seqs)
    for n in NULL_SEQS:
        allseq.update(shuffles(seqs[n], n))
    log("序列：%d 條真實 + %d 條虛無 = %d 條"
        % (len(seqs), len(allseq) - len(seqs), len(allseq)))

    def write_fasta(path, d):
        # **名稱檢查**：工具會截斷到 NAME_MAX 字元，截斷後若有碰撞就會把不同序列
        # 的結果合併，而那在下游看起來只是「胜肽數變多」，不會報錯。
        too_long = [k for k in d if len(k) > NAME_MAX]
        if too_long:
            raise SystemExit("[292] 這些名稱超過 %d 字元會被截斷：%s"
                             % (NAME_MAX, too_long[:5]))
        trunc = [k[:NAME_MAX] for k in d]
        if len(set(trunc)) != len(trunc):
            raise SystemExit("[292] 名稱截斷到 %d 字元後有碰撞 → 不跑" % NAME_MAX)
        with open(path, "w") as fh:
            for k, v in d.items():
                fh.write(">%s\n%s\n" % (k, v))

    write_fasta(f"{WORK}/in/p300.fsa", allseq)      # 真實 + 虛無
    write_fasta(f"{WORK}/in/p2144.fsa", seqs)       # 只有真實
    P = panels()
    # 分片：p300 → 30 片（各 10 個），p2144 → 27 片（各 ≤ 80 個）。
    # **`-a` 參數有 1024 字元上限**：108 個等位基因 = 1134 字元 → NetMHCIIpan 印
    # `Error. PTYPE_LINE parameter option -a too long. Max size 1024`
    # **而且它印了錯誤還是回 exit 0** —— 所以不能只看 rc，必須數輸出筆數（見 do_chunk）。
    chunks = {"p300": [P["p300"][i::30] for i in range(30)],
              "p2144": [P["p2144"][i::27] for i in range(27)]}
    for panel, cs in chunks.items():
        for i, c in enumerate(cs):
            n = len(",".join(c))
            if n > 1000:
                raise SystemExit(
                    "[292] %s 第 %d 片的 -a 字串 %d 字元 > 1000（工具上限 1024）"
                    "→ 不跑，請增加分片數" % (panel, i, n))
    json.dump({"panels": P, "chunks": chunks,
               "n_seq": {"p300": len(allseq), "p2144": len(seqs)}},
              open(f"{WORK}/in/plan.json", "w"), indent=1)
    log("等位基因：P300 = %d 個（%d 片）、P2144 = %d 個（%d 片）"
        % (len(P["p300"]), len(chunks["p300"]),
           len(P["p2144"]), len(chunks["p2144"])))
    log("寫出 %s/in/" % WORK)
    return 0


# --------------------------------------------------------------------------
# 跑一個分片
# --------------------------------------------------------------------------
HDR = ["Pos", "MHC", "Peptide", "Of", "Core", "Core_Rel", "Inverted",
       "Identity", "Score_EL", "Rank_EL"]


def parse(text):
    rows = []
    for line in text.splitlines():
        f = line.split()
        if len(f) < len(HDR) or not f[0].isdigit():
            continue
        try:
            rows.append({"pos": int(f[0]), "allele": f[1], "peptide": f[2],
                         "identity": f[7], "rank": float(f[9])})
        except ValueError:
            continue
    return pd.DataFrame(rows)


def run_nmp(fasta, alleles, tag):
    with tempfile.TemporaryDirectory(prefix="nmp_") as td:
        env = dict(os.environ)
        env["TMPDIR"] = td
        cmd = [NMP, "-f", fasta, "-inptype", "0", "-length", str(PEP_LEN),
               "-a", ",".join(alleles)]
        r = subprocess.run(cmd, capture_output=True, text=True, env=env)
    if r.returncode != 0:
        log("  %s 失敗 rc=%d：%s" % (tag, r.returncode, r.stderr[-400:]))
        return None
    df = parse(r.stdout)
    if df.empty:
        log("  %s 沒有解析出任何資料列" % tag)
        return None
    return df


def do_chunk(panel, k):
    plan = json.load(open(f"{WORK}/in/plan.json"))
    al = plan["chunks"][panel][k]
    fasta = f"{WORK}/in/{panel}.fsa"
    tag = "%s_%02d" % (panel, k)
    df = run_nmp(fasta, al, tag)
    if df is None:
        return 1
    # **這一關不可省**：NetMHCIIpan 遇到 `-a` 太長這類錯誤時會把訊息印在 stdout
    # 然後**回 exit 0**。只看 rc 會把失敗當成功，所以一定要數實際拿到的等位基因數。
    got = df.allele.nunique()
    if got != len(al):
        log("  %s 只拿到 %d/%d 個等位基因 → 失敗" % (tag, got, len(al)))
        return 1
    # 立刻縮成每（序列, 等位基因）的計數，不留 7.9M 列原始資料
    g = (df.assign(le1=(df["rank"] <= SB_RANK),
                   le2=(df["rank"] <= SEC_RANKS[0]),
                   le5=(df["rank"] <= SEC_RANKS[1]))
         .groupby(["identity", "allele"], as_index=False)
         .agg(n_pep=("rank", "size"), n_le1=("le1", "sum"),
              n_le2=("le2", "sum"), n_le5=("le5", "sum")))
    g.to_csv(f"{WORK}/out/{tag}_byallele.csv", index=False)
    # 只有真實序列留每 15-mer 的強結合等位基因數
    real = df[df.identity.isin(REAL)]
    if not real.empty:
        p = (real.assign(le1=(real["rank"] <= SB_RANK))
             .groupby(["identity", "pos", "peptide"], as_index=False)
             .agg(n_al=("rank", "size"), n_al_le1=("le1", "sum")))
        p.to_csv(f"{WORK}/out/{tag}_bypep.csv", index=False)
    log("  %s 完成：%d 個等位基因、%d 條序列" % (tag, got, df.identity.nunique()))
    return 0


# --------------------------------------------------------------------------
# 收結果與判定
# --------------------------------------------------------------------------
def controls():
    """G1／G2：兩條對照胜肽對 DRB1_0101。"""
    with tempfile.NamedTemporaryFile("w", suffix=".fsa", delete=False) as fh:
        for k, v in CTRL_PEPS.items():
            fh.write(">%s\n%s\n" % (k, v))
        p = fh.name
    try:
        # 對照胜肽是 13-mer，用 -inptype 1（直接給胜肽）避免被切成 15-mer
        env = dict(os.environ)
        with tempfile.TemporaryDirectory(prefix="nmp_") as td:
            env["TMPDIR"] = td
            r = subprocess.run([NMP, "-f", p, "-inptype", "1",
                                "-a", CTRL_ALLELE],
                               capture_output=True, text=True, env=env)
        if r.returncode != 0:
            return None, r.stderr[-400:]
        df = parse(r.stdout)
        if df.empty:
            return None, "沒有解析出資料列"
        # `-inptype 1`（直接給胜肽）**不會**帶 fasta 的名稱 —— Identity 欄全是
        # `Sequence`，兩條對照會被併成一筆。所以用胜肽序列本身對位。
        by_pep = df.groupby("peptide")["rank"].min().to_dict()
        got = {k: by_pep.get(v, float("nan")) for k, v in CTRL_PEPS.items()}
        miss = [k for k, v in got.items() if not np.isfinite(v)]
        if miss:
            return None, "輸出裡找不到對照胜肽：%s（拿到 %s）" % (miss,
                                                            list(by_pep))
        return got, None
    finally:
        os.unlink(p)


def load(panel):
    fs = sorted(glob.glob(f"{WORK}/out/{panel}_*_byallele.csv"))
    if not fs:
        return pd.DataFrame()
    return pd.concat([pd.read_csv(f) for f in fs], ignore_index=True)


def density(df, col="n_le1"):
    g = (df.groupby("identity", as_index=False)
         .agg(n_pep=("n_pep", "sum"), n_hit=(col, "sum"),
              n_allele=("allele", "nunique")))
    g["dens"] = g.n_hit / g.n_pep
    return g.set_index("identity")


def judge():
    out = {"prereg": "results/292_PREREGISTRATION.md", "citation": CITATION,
           "tool": "NetMHCIIpan-4.3", "pep_len": PEP_LEN,
           "sb_rank_threshold": SB_RANK,
           "limitation": ("等位基因的比例不等於人群的比例（沒有做頻率加權）；"
                          "MHC-II 預測會高估真實抗原決定位數目，"
                          "所以絕對數字不可解釋，主要讀數是相對於天然人類序列的比值")}

    # --- G1／G2 ---
    cv, err = controls()
    if cv is None:
        out["verdict"] = {"call": "VOID_tool_miscalibrated",
                          "reason": "對照胜肽跑不起來：%s" % err}
        json.dump(out, open(f"{RES}/292_mhcii.json", "w"), indent=2,
                  ensure_ascii=False)
        log("對照胜肽跑不起來 → VOID")
        return 1
    g1_val = cv.get("HA306_318", float("nan"))
    g2_val = cv.get("GS_negative", float("nan"))
    g1 = bool(np.isfinite(g1_val) and g1_val <= SB_RANK)
    g2 = bool(np.isfinite(g2_val) and g2_val > SEC_RANKS[1])
    out["G1_positive_control"] = {"peptide": CTRL_PEPS["HA306_318"],
                                  "allele": CTRL_ALLELE, "rank_EL": g1_val,
                                  "threshold": SB_RANK, "evidence": "PDB 8PJE",
                                  "pass": g1}
    out["G2_negative_control"] = {"peptide": CTRL_PEPS["GS_negative"],
                                  "allele": CTRL_ALLELE, "rank_EL": g2_val,
                                  "threshold": SEC_RANKS[1], "pass": g2}
    log("G1 HA306-318 對 %s 的 %%Rank_EL = %.2f（需 ≤ %.1f）→ %s"
        % (CTRL_ALLELE, g1_val, SB_RANK, "過" if g1 else "不過"))
    log("G2 GS 陰性胜肽的 %%Rank_EL = %.2f（需 > %.1f）→ %s"
        % (g2_val, SEC_RANKS[1], "過" if g2 else "不過"))
    if not (g1 and g2):
        out["verdict"] = {"call": ("VOID_tool_miscalibrated" if not g1
                                   else "VOID_no_discrimination")}
        json.dump(out, open(f"{RES}/292_mhcii.json", "w"), indent=2,
                  ensure_ascii=False)
        log("\n*** 判定：%s ***" % out["verdict"]["call"])
        return 1

    # --- G4 覆蓋 ---
    d3 = load("p300")
    if d3.empty:
        out["verdict"] = {"call": "VOID_no_output"}
        json.dump(out, open(f"{RES}/292_mhcii.json", "w"), indent=2,
                  ensure_ascii=False)
        log("P300 沒有任何輸出 → VOID_no_output")
        return 1
    plan = json.load(open(f"{WORK}/in/plan.json"))
    want = plan["n_seq"]["p300"] * len(plan["panels"]["p300"])
    have = len(d3.drop_duplicates(["identity", "allele"]))
    frac_missing = 1.0 - have / want
    g4 = bool(frac_missing <= 0.01)
    out["G4_coverage"] = {"expected_pairs": int(want), "got_pairs": int(have),
                          "frac_missing": float(frac_missing), "pass": g4}
    log("G4 覆蓋：%d/%d 個（序列, 等位基因）配對，缺 %.2f%% → %s"
        % (have, want, 100 * frac_missing, "過" if g4 else "不過"))
    if not g4:
        out["verdict"] = {"call": "VOID_incomplete"}
        json.dump(out, open(f"{RES}/292_mhcii.json", "w"), indent=2,
                  ensure_ascii=False)
        log("\n*** 判定：VOID_incomplete ***")
        return 1

    den = density(d3)
    den.reset_index().to_csv(f"{RES}/292_mhcii.csv", index=False)
    out["densities"] = {k: float(den.loc[k, "dens"]) for k in REAL
                        if k in den.index}
    for k in SEC_RANKS:
        col = "n_le2" if k == 2.0 else "n_le5"
        dk = density(d3, col)
        out["densities_rank_le%g" % k] = {s: float(dk.loc[s, "dens"])
                                          for s in REAL if s in dk.index}
    log("\n強結合子密度（%%Rank_EL ≤ %.1f，P300）：" % SB_RANK)
    for s in REAL:
        if s in den.index:
            log("  %-14s %.4f" % (s, den.loc[s, "dens"]))

    # --- G3 虛無有變異 ---
    nulls, g3_bad = {}, []
    for n in NULL_SEQS:
        v = np.array([den.loc[f"{NULL_TAG[n]}_{i:03d}", "dens"]
                      for i in range(N_SHUF)
                      if f"{NULL_TAG[n]}_{i:03d}" in den.index])
        nulls[n] = v
        sd = float(np.std(v, ddof=1)) if len(v) > 1 else 0.0
        if not (len(v) >= N_SHUF * 0.95 and sd > 0):
            g3_bad.append({"seq": n, "n": int(len(v)), "sd": sd})
    g3 = not g3_bad
    out["G3_null_variance"] = {
        "per_seq": {n: {"n": int(len(v)), "mean": float(np.mean(v)),
                        "sd": float(np.std(v, ddof=1)) if len(v) > 1 else 0.0}
                    for n, v in nulls.items()},
        "bad": g3_bad, "pass": g3}
    log("G3 虛無分布：")
    for n, v in nulls.items():
        log("  %-14s n=%d  平均 %.4f  sd %.5f"
            % (n, len(v), np.mean(v) if len(v) else float("nan"),
               np.std(v, ddof=1) if len(v) > 1 else 0.0))
    if not g3:
        out["verdict"] = {"call": "VOID_metric_invariant",
                          "reason": "打亂下指標不變或虛無樣本不足，拒絕報告 z"}
        json.dump(out, open(f"{RES}/292_mhcii.json", "w"), indent=2,
                  ensure_ascii=False)
        log("\n*** 判定：VOID_metric_invariant ***（拒絕報告 z）")
        return 1

    # --- T1 相對天然人類自體序列 ---
    self_d = float(den.loc[SELF_REF, "dens"])
    cand_d = float(den.loc["M_R70A", "dens"])
    ratio = cand_d / self_d if self_d > 0 else float("inf")
    t1 = bool(ratio <= T1_FACTOR)
    out["T1_vs_self"] = {"cand": cand_d, "self": self_d, "ratio": ratio,
                         "factor": T1_FACTOR, "pass": t1}
    log("\nT1 候選 %.4f ÷ 天然人類 NRF2 %.4f = %.2f 倍（門檻 ≤ %.1f）→ %s"
        % (cand_d, self_d, ratio, T1_FACTOR, "過" if t1 else "**不過**"))

    # --- T2 NLS 代價 ---
    rows = []
    for v in ["M_R70A_Nnls", "M_R70A_Cnls"]:
        vd = float(den.loc[v, "dens"])
        r = vd / cand_d if cand_d > 0 else float("inf")
        rows.append({"variant": v, "dens": vd, "ratio_to_cand": r,
                     "pass": bool(r <= T2_FACTOR)})
    t2 = all(r["pass"] for r in rows)
    out["T2_nls_cost"] = {"rows": rows, "factor": T2_FACTOR, "pass": bool(t2)}
    log("T2 加 NLS 的代價（相對候選本體，門檻 ≤ %.2f 倍）：" % T2_FACTOR)
    for r in rows:
        log("  %-14s %.4f  = %.2f 倍  %s"
            % (r["variant"], r["dens"], r["ratio_to_cand"],
               "過" if r["pass"] else "**不過**"))

    # --- T3 對自己的打亂虛無 ---
    t3rows = []
    for n in NULL_SEQS:
        v = nulls[n]
        mu, sd = float(np.mean(v)), float(np.std(v, ddof=1))
        obs = float(den.loc[n, "dens"])
        z = (obs - mu) / sd
        pct = float((v <= obs).mean())
        t3rows.append({"seq": n, "obs": obs, "null_mean": mu, "null_sd": sd,
                       "z": z, "pct_of_null_below": pct,
                       "pass": bool(abs(z) < T3_MAXZ)})
    t3 = all(r["pass"] for r in t3rows if r["seq"] == "M_R70A")
    out["T3_vs_shuffle_null"] = {"rows": t3rows, "max_abs_z": T3_MAXZ,
                                 "pass": bool(t3)}
    log("T3 對自己的 %d 次打亂虛無（門檻 |z| < %.1f）：" % (N_SHUF, T3_MAXZ))
    for r in t3rows:
        log("  %-14s 實測 %.4f  虛無 %.4f±%.5f  z = %+.2f  虛無中 %.0f%% 比它低  %s"
            % (r["seq"], r["obs"], r["null_mean"], r["null_sd"], r["z"],
               100 * r["pct_of_null_below"], "過" if r["pass"] else "**不過**"))

    # --- T4 P300 的代表性 ---
    d24 = load("p2144")
    out["T4_panel_representativeness"] = {"note": "P300 vs P2144 的密度相關"}
    if not d24.empty:
        da = density(d24)
        common = [s for s in REAL if s in den.index and s in da.index]
        if len(common) >= 4:
            x = np.array([den.loc[s, "dens"] for s in common])
            y = np.array([da.loc[s, "dens"] for s in common])
            r = float(np.corrcoef(x, y)[0, 1])
            out["T4_panel_representativeness"].update(
                {"n_seq": len(common), "pearson": r, "min_r": T4_MIN_R,
                 "pass": bool(r >= T4_MIN_R),
                 "p2144_densities": {s: float(da.loc[s, "dens"])
                                     for s in common}})
            log("T4 P300 與 P2144 在 %d 條序列上的 Pearson = %.3f（需 ≥ %.1f）→ %s"
                % (len(common), r, T4_MIN_R, "過" if r >= T4_MIN_R else "不過"))
        else:
            out["T4_panel_representativeness"]["n_seq"] = len(common)
            log("T4 P2144 只有 %d 條序列，不足以算相關" % len(common))
    else:
        log("T4 P2144 還沒有輸出，略過（描述性，不影響判定）")

    # --- 每 15-mer 的熱點（描述性）---
    pf = sorted(glob.glob(f"{WORK}/out/p300_*_bypep.csv"))
    if pf:
        pp = (pd.concat([pd.read_csv(f) for f in pf], ignore_index=True)
              .groupby(["identity", "pos", "peptide"], as_index=False)
              .agg(n_al=("n_al", "sum"), n_al_le1=("n_al_le1", "sum")))
        pp["frac"] = pp.n_al_le1 / pp.n_al
        hot = (pp[pp.frac >= 0.10].groupby("identity", as_index=False)
               .agg(promiscuous_count=("pos", "size")))
        out["promiscuous_count"] = dict(zip(hot.identity,
                                            hot.promiscuous_count.astype(int)))
        top = (pp[pp.identity == "M_R70A"].nlargest(5, "frac")
               [["pos", "peptide", "frac"]].to_dict("records"))
        out["M_R70A_top_hotspots"] = top
        pp.to_csv(f"{RES}/292_mhcii_bypep.csv", index=False)
        log("\n候選的前 5 個熱點 15-mer（有多少比例的等位基因強結合）：")
        for t in top:
            log("  第 %2d 位 %s  %.1f%%" % (t["pos"], t["peptide"],
                                            100 * t["frac"]))

    # --- 總判定 ---
    if t1 and t2 and t3:
        call = "no_excess_immunogenicity_risk_predicted"
    elif not t1:
        call = "T1_refuted_risk_above_self"
    elif not t2:
        call = "T2_refuted_nls_adds_risk"
    else:
        call = "T3_refuted_order_enriches_epitopes"
    out["verdict"] = {"call": call, "T1": t1, "T2": bool(t2), "T3": bool(t3)}
    log("\n*** 判定：%s ***" % call)
    if call != "no_excess_immunogenicity_risk_predicted":
        log("    這是一次事先註冊的預測被否決，寫進誠實清單。")
    log("    不得把這個結果講成「免疫原性的絕對風險」或「多少比例的人會有反應」。")
    log("    %s" % CITATION)
    json.dump(out, open(f"{RES}/292_mhcii.json", "w"), indent=2,
              ensure_ascii=False)
    log("寫出 results/292_mhcii.json、292_mhcii.csv")
    return 0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--prep", action="store_true")
    ap.add_argument("--panel", choices=["p300", "p2144"])
    ap.add_argument("--chunk", type=int)
    ap.add_argument("--score_only", action="store_true")
    a = ap.parse_args()
    if a.prep:
        return do_prep()
    if a.score_only:
        return judge()
    if a.panel is not None and a.chunk is not None:
        return do_chunk(a.panel, a.chunk)
    ap.error("要給 --prep、--score_only，或 --panel 與 --chunk")


if __name__ == "__main__":
    sys.exit(main())
