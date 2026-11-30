#!/usr/bin/env python
"""步驟 307：用**實測的** bZIP 配對當真值，問兩個模型分不分得出夥伴。

規則來自 `results/307_PREREGISTRATION.md`（算任何分數之前提交，commit a588ca1）。

真值：`Reinke et al., Science 2013;340:730-734` 的 solution FRET Kd，
經 `Potapov, Kaplan & Keating, PLoS Comput Biol 2015` 的 S2 Data 取得。
**該資料僅供本專案內部分析，不進版控、不再散布。**

**本步驟不設任何分數門檻**（尺規驗證 V1：模型輸出與 Kd 不是同一種物理量），
統計量是**區辨力 AUC-ROC ＋ 自助法區間**。

用法：
    env/protdes/bin/python -I scripts/307_measured_benchmark.py --prepare
    env/protdes/bin/python -I scripts/307_measured_benchmark.py --stage chai --gpu 3 --shard 0
    env/tonsilmcl/bin/python -I scripts/307_measured_benchmark.py --stage af3 --gpu 3 --shard 0
    env/protdes/bin/python -I scripts/307_measured_benchmark.py --score_only
"""
# preflight-env: env/protdes
import argparse
import csv
import glob
import json
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

BASE = "/raid/jupyter-alz.ee09/Tonsil_to_MCL"
RES = f"{BASE}/results"
AUX = f"{BASE}/data/aux/uniprot"
SCRATCH = os.environ.get("SCRATCH_DIR", "/tmp/claude-1024/-raid-jupyter-alz-"
                         "ee09-Tonsil-to-MCL/9ae81ad9-c395-4f50-ae2a-1fe459594860"
                         "/scratchpad")
S2 = f"{SCRATCH}/reinke_s2/s2.csv"
PAIRS = f"{RES}/307_pairs.csv"
CHAI_OUT = f"{RES}/150_chai_bench"
AF3_WORK = "/var/tmp/af3_307"
AF3_IN, AF3_OUT = f"{AF3_WORK}/in", f"{AF3_WORK}/out"
AF3_PY = f"{BASE}/tools/af3env/bin/python"
AF3_RUN = f"{BASE}/tools/alphafold3/run_alphafold.py"
AF3_MODEL = f"{BASE}/models/alphafold3"
AF3_COMPAT = f"{BASE}/tools/cuda_compat123/usr/local/cuda-12.3/compat"

WINDOW = 40                 # zipper 視窗：bZIP 標註區間的 C 端 40 個殘基
KD_CUT = 5000.0             # 作者定義的「不結合」門檻
SEEDS = [1, 2, 3, 4]
EXPECT_N = 20
N_STRATA = 4
PER_STRATUM = 4
N_NONBIND = 16
SAMPLE_SEED = 0
BOOT = 10000
# 集合 B：事先指名、與本專案直接相關的八對
SET_B = [("MAFG", "NFE2L2"), ("MAFG", "BACH1"), ("MAFG", "MAFF"),
         ("MAFG", "MAFG"), ("MAFG", "JUN"), ("MAFG", "FOS"),
         ("NFE2L2", "JUN"), ("NFE2L2", "FOS")]


def log(*a):
    print("[307]", *a, flush=True)


# --------------------------------------------------------------------------
# 序列：UniProt 的 bZIP 標註 → C 端 40 殘基視窗
# --------------------------------------------------------------------------
def fetch_uniprot(gene):
    """查 UniProt（人類、reviewed），存成 data/aux/uniprot/<GENE>.json。"""
    p = f"{AUX}/{gene}.json"
    if os.path.exists(p):
        return json.load(open(p))
    q = ("https://rest.uniprot.org/uniprotkb/search?query="
         "gene_exact:%s+AND+organism_id:9606+AND+reviewed:true"
         "&format=json&size=1" % gene)
    # **用 curl，不用 urllib**：這個環境的 python SSL 驗不到根憑證
    # （CERTIFICATE_VERIFY_FAILED），而 curl 可以。不要改成關閉驗證。
    r = subprocess.run(["curl", "-sS", "-L", "--max-time", "60",
                        "-A", "bzip-benchmark", q],
                       capture_output=True, text=True)
    if r.returncode != 0 or not r.stdout.strip():
        return None
    try:
        d = json.loads(r.stdout)
    except ValueError:
        return None
    if not d.get("results"):
        return None
    os.makedirs(AUX, exist_ok=True)
    json.dump(d["results"][0], open(p, "w"))
    return d["results"][0]


def zipper_window(gene):
    """回傳 (序列, 說明) 或 (None, 原因)。規則事先寫死：bZIP 標註的 C 端 40 殘基。"""
    d = fetch_uniprot(gene)
    if d is None:
        return None, "UniProt 查不到"
    seq = d.get("sequence", {}).get("value", "")
    doms = [f for f in d.get("features", [])
            if f.get("type") == "Domain"
            and "bZIP" in (f.get("description") or "")]
    if not doms:
        return None, "沒有 bZIP 結構域標註"
    b = max(x["location"]["end"]["value"] for x in doms)
    b = min(b, len(seq))
    a = b - WINDOW
    if a < 0:
        return None, "bZIP 標註太靠近 N 端，取不到 %d 殘基" % WINDOW
    w = seq[a:b]
    if len(w) != WINDOW:
        return None, "視窗長度 %d ≠ %d" % (len(w), WINDOW)
    return w, "%s:%d-%d" % (d.get("primaryAccession", "?"), a + 1, b)


# --------------------------------------------------------------------------
# 取樣（分層隨機 + 指名）
# --------------------------------------------------------------------------
def load_truth():
    rows = [r for r in csv.DictReader(open(S2))
            if r["Species1"] == "HS" and r["Species2"] == "HS"]
    out = []
    for r in rows:
        out.append({"p1": r["Protein1"], "p2": r["Protein2"],
                    "kd": float(r["Kd"])})
    return out


def prepare():
    truth = load_truth()
    names = sorted({r["p1"] for r in truth} | {r["p2"] for r in truth})
    win, drop = {}, {}
    for g in names:
        w, why = zipper_window(g)
        if w:
            win[g] = (w, why)
        else:
            drop[g] = why
    log("可取到 zipper 視窗的蛋白 %d 個；剔除 %d 個" % (len(win), len(drop)))
    for g, why in sorted(drop.items()):
        log("  剔除 %-8s %s" % (g, why))
    ok = [r for r in truth if r["p1"] in win and r["p2"] in win]
    binders = [r for r in ok if r["kd"] < KD_CUT]
    nonb = [r for r in ok if r["kd"] >= KD_CUT]
    log("可用配對 %d 組（會結合 %d、不結合 %d）" % (len(ok), len(binders), len(nonb)))

    rng = np.random.default_rng(SAMPLE_SEED)
    edges = [(1, 10), (10, 100), (100, 1000), (1000, KD_CUT)]
    # 分層數要與事先註冊的一致（preflight C5 會抓沒被用到的門檻常數）
    if len(edges) != N_STRATA:
        raise SystemExit("[307] 分層數 %d ≠ 事先註冊的 %d" % (len(edges), N_STRATA))
    picked = []
    for lo, hi in edges:
        pool = [r for r in binders if lo <= r["kd"] < hi]
        if len(pool) < PER_STRATUM:
            log("  **分層 %g–%g 只有 %d 對，全取**" % (lo, hi, len(pool)))
            sel = pool
        else:
            idx = rng.choice(len(pool), PER_STRATUM, replace=False)
            sel = [pool[i] for i in idx]
        for r in sel:
            picked.append(dict(r, set="A", stratum="%g-%g" % (lo, hi)))
    idx = rng.choice(len(nonb), min(N_NONBIND, len(nonb)), replace=False)
    for i in idx:
        picked.append(dict(nonb[i], set="A", stratum="nonbinder"))

    def find(a, b):
        for r in ok:
            if {r["p1"], r["p2"]} == {a, b} or (a == b and r["p1"] == a
                                                and r["p2"] == a):
                return r
        return None
    for a, b in SET_B:
        r = find(a, b)
        if r is None:
            log("  **集合 B 的 %s×%s 不在可用配對裡**" % (a, b))
            continue
        if any({x["p1"], x["p2"]} == {r["p1"], r["p2"]} for x in picked):
            continue
        picked.append(dict(r, set="B", stratum="named"))

    rows = []
    for r in picked:
        n1, n2 = r["p1"], r["p2"]
        rows.append({"name": "%s__%s" % (n1, n2), "p1": n1, "p2": n2,
                     "kd": r["kd"], "binder": int(r["kd"] < KD_CUT),
                     "set": r["set"], "stratum": r["stratum"],
                     "seq1": win[n1][0], "seq2": win[n2][0],
                     "src1": win[n1][1], "src2": win[n2][1]})
    df = pd.DataFrame(rows).drop_duplicates(subset=["name"])
    df.to_csv(PAIRS, index=False)
    log("寫出 %s：%d 對（A %d、B %d；會結合 %d、不結合 %d）"
        % (PAIRS, len(df), (df.set == "A").sum(), (df.set == "B").sum(),
           df.binder.sum(), (1 - df.binder).sum()))
    # G1 序列自檢
    bad = [r["name"] for _, r in df.iterrows()
           if len(r.seq1) != WINDOW or len(r.seq2) != WINDOW]
    if bad:
        raise SystemExit("[307] G1 不符：%s" % bad[:5])
    per = {}
    for _, r in df.iterrows():
        for n, s in ((r.p1, r.seq1), (r.p2, r.seq2)):
            if n in per and per[n] != s:
                raise SystemExit("[307] G1 不符：%s 的序列在不同列不一致" % n)
            per[n] = s
    log("G1 過：%d 個蛋白、每條 %d 殘基、跨列一致" % (len(per), WINDOW))
    return 0


# --------------------------------------------------------------------------
# 跑模型
# --------------------------------------------------------------------------
def shard_rows(shard, nshard):
    df = pd.read_csv(PAIRS)
    return df.iloc[shard::nshard]


def run_chai(shard, nshard, gpu):
    os.makedirs(CHAI_OUT, exist_ok=True)
    os.environ["CUDA_VISIBLE_DEVICES"] = str(gpu)
    from chai_lab.chai1 import run_inference
    import torch
    bad = []
    rows = shard_rows(shard, nshard)
    log("Chai-1 本片要跑 %d 對" % len(rows))
    for _, r in rows.iterrows():
        od = Path(f"{CHAI_OUT}/{r['name']}")
        if len(list(od.glob("scores.model_idx_*.npz"))) >= EXPECT_N:
            log("  %s 已完整，跳過" % r["name"])
            continue
        od.mkdir(parents=True, exist_ok=True)
        fa = Path(f"{CHAI_OUT}/{r['name']}.fasta")
        fa.write_text(f">protein|name=A\n{r['seq1']}\n>protein|name=B\n{r['seq2']}\n")
        log("  %s …" % r["name"])
        try:
            run_inference(fasta_file=fa, output_dir=od, num_trunk_recycles=3,
                          num_diffn_timesteps=200, num_diffn_samples=EXPECT_N,
                          seed=0, use_esm_embeddings=True, use_msa_server=False,
                          device="cuda:0", low_memory=True)
        except Exception as e:
            log("    失敗:", type(e).__name__, str(e)[:200])
        got = len(list(od.glob("scores.model_idx_*.npz")))
        if got < EXPECT_N:
            log("    **未完成** %s 只有 %d/%d" % (r["name"], got, EXPECT_N))
            bad.append(r["name"])
        torch.cuda.empty_cache()
    return 1 if bad else 0


def af3_n(name):
    return len(glob.glob(f"{AF3_OUT}/{name}/**/seed-*_sample-*/"
                         f"*_summary_confidences.json", recursive=True))


def run_af3(shard, nshard, gpu):
    os.makedirs(AF3_IN, exist_ok=True)
    os.makedirs(AF3_OUT, exist_ok=True)
    bad = []
    rows = shard_rows(shard, nshard)
    log("AF3 本片要跑 %d 對" % len(rows))
    for _, r in rows.iterrows():
        name = r["name"]
        if af3_n(name) >= EXPECT_N:
            log("  %s 已有 %d 樣本，跳過" % (name, af3_n(name)))
            continue
        j = {"name": name, "modelSeeds": SEEDS,
             "sequences": [
                 {"protein": {"id": "A", "sequence": r["seq1"],
                              "unpairedMsa": "", "pairedMsa": "",
                              "templates": []}},
                 {"protein": {"id": "B", "sequence": r["seq2"],
                              "unpairedMsa": "", "pairedMsa": "",
                              "templates": []}}],
             "dialect": "alphafold3", "version": 4}
        jp = f"{AF3_IN}/{name}.json"
        json.dump(j, open(jp, "w"), indent=1)
        od = f"{AF3_OUT}/{name}"
        os.makedirs(od, exist_ok=True)
        env = dict(os.environ)
        env["LD_LIBRARY_PATH"] = AF3_COMPAT
        env["XLA_PYTHON_CLIENT_PREALLOCATE"] = "false"
        env["CUDA_VISIBLE_DEVICES"] = str(gpu)
        lg = f"{RES}/307_af3_{name}.log"
        with open(lg, "w") as fh:
            rc = subprocess.call(
                [AF3_PY, AF3_RUN, f"--json_path={jp}", f"--output_dir={od}",
                 f"--model_dir={AF3_MODEL}", "--run_data_pipeline=false",
                 "--run_inference=true"], env=env, stdout=fh,
                stderr=subprocess.STDOUT)
        got = af3_n(name)
        if rc != 0 or got < EXPECT_N:
            log("  %s 失敗 rc=%d，樣本 %d/%d" % (name, rc, got, EXPECT_N))
            bad.append(name)
        else:
            log("  %s 完成（%d 樣本）" % (name, got))
    return 1 if bad else 0


# --------------------------------------------------------------------------
# 判定：AUC ＋ 自助法區間（不設分數門檻）
# --------------------------------------------------------------------------
def auc(y, s):
    """Mann-Whitney 形式的 AUC（含 ties 的 0.5 計分）。"""
    y, s = np.asarray(y), np.asarray(s, float)
    pos, neg = s[y == 1], s[y == 0]
    if not len(pos) or not len(neg):
        return float("nan")
    gt = (pos[:, None] > neg[None, :]).sum()
    eq = (pos[:, None] == neg[None, :]).sum()
    return float((gt + 0.5 * eq) / (len(pos) * len(neg)))


def auc_ci(y, s, b=BOOT, seed=0):
    y, s = np.asarray(y), np.asarray(s, float)
    rng = np.random.default_rng(seed)
    vals = []
    for _ in range(b):
        i = rng.integers(0, len(y), len(y))
        if len(set(y[i])) < 2:
            continue
        v = auc(y[i], s[i])
        if np.isfinite(v):
            vals.append(v)
    return (float(np.percentile(vals, 2.5)),
            float(np.percentile(vals, 97.5)), len(vals)) if vals else (
                float("nan"), float("nan"), 0)


def spearman(x, y):
    x, y = np.asarray(x, float), np.asarray(y, float)
    ok = np.isfinite(x) & np.isfinite(y)
    if ok.sum() < 4:
        return float("nan")
    rx = pd.Series(x[ok]).rank().values
    ry = pd.Series(y[ok]).rank().values
    if np.std(rx) == 0 or np.std(ry) == 0:
        return float("nan")
    return float(np.corrcoef(rx, ry)[0, 1])


def collect(model):
    df = pd.read_csv(PAIRS)
    rows = []
    for _, r in df.iterrows():
        nm = r["name"]
        if model == "chai":
            vs = []
            for f in glob.glob(f"{CHAI_OUT}/{nm}/scores.model_idx_*.npz"):
                try:
                    vs.append(float(np.asarray(np.load(f)["iptm"]).ravel()[0]))
                except (OSError, ValueError, KeyError):
                    pass
        else:
            vs = []
            ds = [d for d in glob.glob(f"{AF3_OUT}/{nm}/*") if os.path.isdir(d)]
            ds = sorted(ds, key=os.path.getmtime, reverse=True)
            for d in ds:
                fs = sorted(glob.glob(f"{d}/seed-*_sample-*/"
                                      f"*_summary_confidences.json"))
                if len(fs) >= EXPECT_N:
                    for f in fs:
                        try:
                            vs.append(float(json.load(open(f))["iptm"]))
                        except (OSError, ValueError, KeyError):
                            pass
                    break
        if vs:
            rows.append({"name": nm, "model": model, "n": len(vs),
                         "iptm_mean": float(np.mean(vs)),
                         "iptm_sd": float(np.std(vs, ddof=1)) if len(vs) > 1 else 0.0,
                         "kd": r["kd"], "binder": int(r["binder"]),
                         "set": r["set"], "stratum": r["stratum"]})
    return pd.DataFrame(rows)


def judge(outstem):
    out = {"prereg": "results/307_PREREGISTRATION.md",
           "truth_source": ("Reinke et al., Science 2013（經 Potapov/Keating "
                            "PLoS Comput Biol 2015 的 S2 Data）；solution FRET Kd"),
           "no_score_threshold": ("尺規驗證 V1：模型輸出與 Kd 不是同一種物理量，"
                                  "所以統計量是區辨力 AUC，不設門檻"),
           "window_rule": "UniProt bZIP 標註的 C 端 %d 殘基" % WINDOW,
           "v5_caveat": ("所餵序列是規則擷取的 zipper 視窗，"
                         "不是 Reinke 當年的構築，落差不可消除")}
    frames = {}
    for m in ("chai", "af3"):
        d = collect(m)
        frames[m] = d
        if not d.empty:
            d.to_csv(f"{outstem}_{m}.csv", index=False)
    df = pd.read_csv(PAIRS)
    out["coverage"] = {m: {"n_pairs_expected": int(len(df)),
                           "n_pairs_got": int(len(frames[m])),
                           "n_short": int((frames[m].n < EXPECT_N).sum())
                           if not frames[m].empty else None}
                       for m in frames}

    def write(rc):
        json.dump(out, open(f"{outstem}.json", "w"), indent=2, ensure_ascii=False)
        return rc

    missing = [m for m in frames if frames[m].empty
               or len(frames[m]) < len(df)
               or (frames[m].n < EXPECT_N).any()]
    if missing:
        out["verdict"] = {"call": "VOID_incomplete", "models": missing}
        log("*** 還沒跑完或樣本不足：%s ***" % missing)
        for m in missing:
            if not frames[m].empty:
                log("    %s：%d/%d 對" % (m, len(frames[m]), len(df)))
        return write(1)

    res = {}
    for m, d in frames.items():
        a = auc(d.binder.values, d.iptm_mean.values)
        lo, hi, nb = auc_ci(d.binder.values, d.iptm_mean.values)
        bind = d[d.binder == 1]
        sp = spearman(bind.iptm_mean.values, np.log10(bind.kd.values))
        res[m] = {"auc": a, "ci95": [lo, hi], "boot_used": nb,
                  "discriminates": bool(np.isfinite(lo) and lo > 0.5),
                  "spearman_iptm_vs_logKd_in_binders": sp,
                  "n_binders": int((d.binder == 1).sum()),
                  "n_nonbinders": int((d.binder == 0).sum()),
                  "mean_iptm_binders": float(d[d.binder == 1].iptm_mean.mean()),
                  "mean_iptm_nonbinders": float(d[d.binder == 0].iptm_mean.mean())}
        log("G3 %s：AUC = %.3f，95%% 區間 [%.3f, %.3f] → %s"
            % (m, a, lo, hi,
               "**有區辨力**" if res[m]["discriminates"] else "沒有證據具備區辨力"))
        log("    會結合者平均 iptm %.3f vs 不結合者 %.3f；"
            "會結合者內 iptm 對 log Kd 的 Spearman %.3f"
            % (res[m]["mean_iptm_binders"], res[m]["mean_iptm_nonbinders"], sp))
    out["G3_discrimination"] = res

    # G4 集合 B（描述性）
    g4 = {}
    for m, d in frames.items():
        b = d[d.set == "B"].sort_values("iptm_mean", ascending=False)
        rank = {r["name"]: int((d.iptm_mean > r["iptm_mean"]).sum()) + 1
                for _, r in b.iterrows()}
        g4[m] = [{"name": r["name"], "kd": r["kd"], "binder": int(r["binder"]),
                  "iptm_mean": r["iptm_mean"], "rank_of_%d" % len(d): rank[r["name"]]}
                 for _, r in b.iterrows()]
        log("\nG4 %s：集合 B 的逐對（實測不結合者若排在前面，就是模型的假陽性）" % m)
        for x in g4[m]:
            log("    %-18s Kd %7.1f %s  iptm %.3f  在 %d 對裡排第 %d"
                % (x["name"], x["kd"], "結合" if x["binder"] else "不結合",
                   x["iptm_mean"], len(d), x["rank_of_%d" % len(d)]))
    out["G4_set_B"] = g4

    anyd = [m for m in res if res[m]["discriminates"]]
    if anyd:
        out["verdict"] = {
            "call": "models_can_discriminate", "models": anyd,
            "caveat": ("這是「會不會結合」的區辨力，**不等於**可以判"
                       "0.01–0.2 量級的選擇性邊際；要用必須另外證明")}
        log("\n*** 判定：models_can_discriminate（%s）***" % anyd)
    else:
        out["verdict"] = {
            "call": "no_discrimination_on_measured_truth",
            "consequence": ("「不再用結構模型判捲曲螺旋伴侶選擇性」"
                            "從單點對照升級為有基準支撐的結論")}
        log("\n*** 判定：no_discrimination_on_measured_truth ***")
    return write(0)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--prepare", action="store_true")
    ap.add_argument("--stage", choices=["chai", "af3"])
    ap.add_argument("--gpu", default="3")
    ap.add_argument("--shard", type=int, default=0)
    ap.add_argument("--nshard", type=int, default=1)
    ap.add_argument("--score_only", action="store_true")
    ap.add_argument("--outstem", default=f"{RES}/307_benchmark")
    a = ap.parse_args()
    if a.prepare:
        return prepare()
    if a.score_only:
        return judge(a.outstem)
    if not os.path.exists(PAIRS):
        raise SystemExit("[307] 先跑 --prepare")
    if a.stage == "chai":
        return run_chai(a.shard, a.nshard, a.gpu)
    if a.stage == "af3":
        return run_af3(a.shard, a.nshard, int(a.gpu))
    raise SystemExit("[307] 要給 --prepare / --stage / --score_only")


if __name__ == "__main__":
    sys.exit(main())
