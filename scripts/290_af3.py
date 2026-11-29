#!/usr/bin/env python
"""步驟 290：`M_R70A` 的跨模型確認（AlphaFold3，設定 A：無 MSA）。

規則來自 `results/290_PREREGISTRATION.md`（在跑之前提交，commit 51d2ac0）。

主要分數是 `ranking_score`（全精度）；`iptm` 只有小數兩位，變異幾乎全是進位，
這點寫在預先註冊裡，不是跑完才改的。

用法（單一 target，供排程器切給多個 worker）：
    env/tonsilmcl/bin/python scripts/290_af3.py --gpu 6 --targets MAFG
全部跑完後收分數與判定：
    env/tonsilmcl/bin/python scripts/290_af3.py --score_only
"""
# preflight-env: env/tonsilmcl
import argparse
import glob
import json
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

BASE = "/raid/jupyter-alz.ee09/Tonsil_to_MCL"
RES = f"{BASE}/results"
CHAI = f"{RES}/150_chai_mut"            # 既有 Chai-1 批次（唯讀，絕不寫入）
WORK = "/var/tmp/af3_290"               # AF3 的輸入與輸出都在 /var/tmp
IN = f"{WORK}/in"
OUT = f"{WORK}/out"

AF3_PY = f"{BASE}/tools/af3env/bin/python"
AF3_RUN = f"{BASE}/tools/alphafold3/run_alphafold.py"
AF3_MODEL = f"{BASE}/models/alphafold3"
# cuda-compat-12-3 的 userspace libcuda。這台機器的核心驅動是 525，太舊，
# jax 0.10.2 會丟 CUDA_ERROR_INVALID_VALUE；用 forward compatibility 的
# userspace 驅動庫繞過，不動核心模組、不影響其他使用者。
# 不要換成 cuda-compat-12-6（560.35.03）—— 會丟 CUDA_ERROR_SYSTEM_DRIVER_MISMATCH。
AF3_COMPAT = f"{BASE}/tools/cuda_compat123/usr/local/cuda-12.3/compat"

ALL_TARGETS = ["MAFG", "MAFK", "MAFF", "BACH1", "NFE2L2",
               "JUN", "JUNB", "JUND", "FOS", "FOSL1", "FOSL2"]
AP1 = ["JUN", "JUNB", "JUND", "FOS", "FOSL1", "FOSL2"]
BINDERS = ["M_R70A", "D1_best", "CTRLPOS_NRF2", "CTRLNEG_scram"]
SEEDS = [1, 2, 3, 4]        # 4 seeds x 5 samples = n 20，與 Chai-1 的 n=20 對齊
N_PER_CELL = len(SEEDS) * 5
MIN_Z = 2.0


def log(*a):
    print("[290]", *a, flush=True)


# --------------------------------------------------------------------------
# 序列：**從既有 Chai-1 批次的 fasta 讀**，不自己重新產生。
# 步驟 269 整批 44 格作廢就是因為序列產生函式的參數寫錯（20,20 vs 28,7），
# 所以這裡刻意改成讀「實際跑過那一批」留下的 fasta —— 那是事實，不是重算。
# --------------------------------------------------------------------------
def read_chai_fasta(target, binder):
    """回傳 (chain_A_target_seq, chain_B_binder_seq)。"""
    p = Path(f"{CHAI}/{target}__{binder}.fasta")
    if not p.exists():
        raise SystemExit(f"[290] 找不到既有批次的 fasta：{p}")
    chains, cur = [], None
    for line in p.read_text().splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            cur = []
            chains.append(cur)
        else:
            if cur is None:
                raise SystemExit(f"[290] fasta 格式異常：{p}")
            cur.append(line)
    if len(chains) != 2:
        raise SystemExit(f"[290] {p} 應有兩條鏈，實際 {len(chains)}")
    return "".join(chains[0]), "".join(chains[1])


def seq_table():
    """11 個 target 片段 + 4 條 binder，從 44 個 fasta 交叉驗證出唯一一組。"""
    tseq, bseq = {}, {}
    for t in ALL_TARGETS:
        for b in BINDERS:
            a, c = read_chai_fasta(t, b)
            if t in tseq and tseq[t] != a:
                raise SystemExit(
                    f"[290] target {t} 的序列在不同 fasta 間不一致 → 不跑")
            if b in bseq and bseq[b] != c:
                raise SystemExit(
                    f"[290] binder {b} 的序列在不同 fasta 間不一致 → 不跑")
            tseq[t], bseq[b] = a, c
    return tseq, bseq


def verify_sequences():
    """開跑前的序列自檢。**不一致就不跑**（這是 269 整批作廢換來的規則）。"""
    tseq, bseq = seq_table()
    log("序列自檢：%d 個 target + %d 條 binder，由 %d 個既有 fasta 交叉確認一致"
        % (len(tseq), len(bseq), len(ALL_TARGETS) * len(BINDERS)))
    for b in BINDERS:
        log("  %-14s %3d aa  %s…%s" % (b, len(bseq[b]), bseq[b][:12], bseq[b][-6:]))
    # 天然 NRF2 必須是 108 aa（步驟 150 寫死的那條）
    if len(bseq["CTRLPOS_NRF2"]) != 108:
        raise SystemExit("[290] 天然 NRF2 不是 108 aa → 批次不可比，不跑")
    # 打亂對照必須與 D1_best 組成相同、順序不同
    if sorted(bseq["CTRLNEG_scram"]) != sorted(bseq["D1_best"]):
        raise SystemExit("[290] 打亂對照與 D1_best 的胺基酸組成不同 → 不跑")
    if bseq["CTRLNEG_scram"] == bseq["D1_best"]:
        raise SystemExit("[290] 打亂對照與 D1_best 逐字相同 → 沒有打亂，不跑")
    # M_R70A 必須與 D1_best 差恰好一個位置
    d = [i for i, (x, y) in enumerate(zip(bseq["M_R70A"], bseq["D1_best"]))
         if x != y]
    if len(bseq["M_R70A"]) != len(bseq["D1_best"]) or len(d) != 1:
        raise SystemExit(
            "[290] M_R70A 與 D1_best 的差異不是恰好一個位置（%d 處）→ 不跑" % len(d))
    log("  M_R70A 與 D1_best 差在 1-based 第 %d 位：%s→%s"
        % (d[0] + 1, bseq["D1_best"][d[0]], bseq["M_R70A"][d[0]]))
    return tseq, bseq


# --------------------------------------------------------------------------
# 跑 AF3
# --------------------------------------------------------------------------
def write_input(name, tgt_seq, bnd_seq):
    os.makedirs(IN, exist_ok=True)
    j = {"name": name,
         "modelSeeds": SEEDS,
         "sequences": [
             {"protein": {"id": "A", "sequence": tgt_seq,
                          "unpairedMsa": "", "pairedMsa": "", "templates": []}},
             {"protein": {"id": "B", "sequence": bnd_seq,
                          "unpairedMsa": "", "pairedMsa": "", "templates": []}},
         ],
         "dialect": "alphafold3", "version": 4}
    p = f"{IN}/{name}.json"
    with open(p, "w") as fh:
        json.dump(j, fh, indent=1)
    return p


def n_done(name):
    g = glob.glob(f"{OUT}/{name}/**/seed-*_sample-*/*_summary_confidences.json",
                  recursive=True)
    return len(g)


def run_cell(name, jpath, gpu):
    od = f"{OUT}/{name}"
    os.makedirs(od, exist_ok=True)
    env = dict(os.environ)
    env["LD_LIBRARY_PATH"] = AF3_COMPAT
    # 不要預佔九成顯存 —— 這張卡上同時有別的工作。
    env["XLA_PYTHON_CLIENT_PREALLOCATE"] = "false"
    env["CUDA_VISIBLE_DEVICES"] = str(gpu)
    cmd = [AF3_PY, AF3_RUN, f"--json_path={jpath}", f"--output_dir={od}",
           f"--model_dir={AF3_MODEL}",
           "--run_data_pipeline=false", "--run_inference=true"]
    lg = f"{RES}/290_run_{name}.log"
    with open(lg, "w") as fh:
        rc = subprocess.call(cmd, env=env, stdout=fh, stderr=subprocess.STDOUT)
    got = n_done(name)
    # **沈默不等於成功**：rc=0 也要數輸出。
    if rc != 0 or got < N_PER_CELL:
        log("  %s 失敗 rc=%d，樣本 %d/%d，見 %s" % (name, rc, got, N_PER_CELL, lg))
        return False
    log("  %s 完成（%d 樣本）" % (name, got))
    return True


def do_run(targets, gpu):
    tseq, bseq = verify_sequences()
    bad = []
    for t in targets:
        for b in BINDERS:
            name = f"{t}__{b}"
            if n_done(name) >= N_PER_CELL:
                log("  %s 已有 %d 樣本，跳過" % (name, n_done(name)))
                continue
            jp = write_input(name, tseq[t], bseq[b])
            if not run_cell(name, jp, gpu):
                bad.append(name)
    if bad:
        log("失敗的格：%s" % bad)
        return 1
    return 0


# --------------------------------------------------------------------------
# 收分數與判定
# --------------------------------------------------------------------------
def run_dirs(name):
    """這一格底下的 AF3 執行目錄，新的排在前面。

    **AF3 重跑同一格時會另開一個帶時間戳的目錄**（實測：`MAFG__D1_best`、
    `MAFG__D1_best_20261129_163906`、`..._164657` 三份並存）。
    如果直接遞迴 glob，**同一組 seed 會被數兩次** —— n 從 20 變 40，
    而「樣本數不足」的檢查只看 `n < 20`，所以會放行，
    然後標準差被扭曲（同一個值出現兩次），z 跟著失真。
    所以這裡只挑**一個**執行目錄，而不是把底下全部加起來。
    """
    ds = [d for d in glob.glob(f"{OUT}/{name}/*") if os.path.isdir(d)]
    return sorted(ds, key=os.path.getmtime, reverse=True)


def collect_af3():
    """**自己**從 AF3 的 summary_confidences.json 收分數，不呼叫別支腳本。"""
    rows, dupes = [], []
    for t in ALL_TARGETS:
        for b in BINDERS:
            name = f"{t}__{b}"
            ds = run_dirs(name)
            counts = [(d, len(glob.glob(f"{d}/seed-*_sample-*/"
                                        f"*_summary_confidences.json")))
                      for d in ds]
            full = [d for d, c in counts if c >= N_PER_CELL]
            if len(ds) > 1:
                dupes.append({"cell": name,
                              "dirs": [(os.path.basename(d), c)
                                       for d, c in counts],
                              "used": os.path.basename(full[0]) if full
                              else None})
            # 有完整的就用最新那一個；都不完整就用最新的（覆蓋檢查會抓到不足）
            pick = full[0] if full else (ds[0] if ds else None)
            if pick is None:
                continue
            for f in sorted(glob.glob(f"{pick}/seed-*_sample-*/"
                                      f"*_summary_confidences.json")):
                try:
                    d = json.load(open(f))
                except (OSError, ValueError) as e:
                    log("  讀不到 %s：%s" % (f, e))
                    continue
                if "ranking_score" not in d or "iptm" not in d:
                    continue
                rows.append({"target": t, "binder": b,
                             "score": float(d["ranking_score"]),
                             "iptm": float(d["iptm"]),
                             "clash": float(d.get("has_clash", 0))})
    if dupes:
        log("注意：%d 格有多個 AF3 執行目錄（重跑留下的），只採用其中一個：" % len(dupes))
        for x in dupes:
            log("  %s %s → 用 %s" % (x["cell"], x["dirs"], x["used"]))
    return pd.DataFrame(rows), dupes


def collect_chai():
    """既有 Chai-1 批次的 iptm（唯讀，供 H3 一致性用）。"""
    rows = []
    for t in ALL_TARGETS:
        for b in BINDERS:
            for f in sorted(glob.glob(f"{CHAI}/{t}__{b}/scores.model_idx_*.npz")):
                try:
                    z = np.load(f)
                    rows.append({"target": t, "binder": b,
                                 "iptm": float(np.asarray(z["iptm"]).ravel()[0])})
                except (OSError, ValueError, KeyError) as e:
                    log("  讀不到 %s：%s" % (f, e))
    if not rows:
        return pd.DataFrame(columns=["target", "binder", "iptm_chai"])
    return (pd.DataFrame(rows).groupby(["target", "binder"], as_index=False)
            .agg(iptm_chai=("iptm", "mean")))


def judge():
    df, dupes = collect_af3()
    out = {"prereg": "results/290_PREREGISTRATION.md", "model": "AlphaFold3",
           "config": "A_no_MSA", "primary_score": "ranking_score",
           "seeds": SEEDS, "n_per_cell": N_PER_CELL,
           "duplicate_run_dirs": dupes,
           "note": ("iptm 只有小數兩位，變異幾乎全是進位造成的，"
                    "所以主要分數用 ranking_score；見預先註冊")}
    if df.empty:
        out["verdict"] = {"call": "VOID_no_output"}
        json.dump(out, open(f"{RES}/290_af3.json", "w"), indent=2,
                  ensure_ascii=False)
        log("沒有任何輸出 → VOID_no_output")
        return 1

    g = (df.groupby(["target", "binder"], as_index=False)
         .agg(n=("score", "size"),
              score_mean=("score", "mean"), score_sd=("score", "std"),
              iptm_mean=("iptm", "mean"), iptm_sd=("iptm", "std"),
              clash_frac=("clash", "mean")))
    g.to_csv(f"{RES}/290_af3.csv", index=False)

    missing = [(t, b) for t in ALL_TARGETS for b in BINDERS
               if not ((g.target == t) & (g.binder == b)).any()]
    short = g[g.n < N_PER_CELL][["target", "binder", "n"]].to_dict("records")
    # n 應該**恰好**等於 N_PER_CELL。多出來代表同一組 seed 被數了兩次
    # （重跑留下的目錄），那會壓縮標準差、放大 z —— 所以超出也要擋。
    over = g[g.n > N_PER_CELL][["target", "binder", "n"]].to_dict("records")
    out["coverage"] = {"n_missing": len(missing), "missing": missing,
                       "n_short": len(short), "short": short,
                       "n_over": len(over), "over": over}
    if over:
        out["verdict"] = {"call": "VOID_duplicate_samples",
                          "reason": "有格子的樣本數超過 %d，同一組 seed 被重複計入"
                                    % N_PER_CELL}
        json.dump(out, open(f"{RES}/290_af3.json", "w"), indent=2,
                  ensure_ascii=False)
        log("*** 判定：VOID_duplicate_samples（%d 格樣本數超出）***" % len(over))
        return 1
    log("覆蓋：%d/%d 格有資料，%d 格樣本不足"
        % (len(g), len(ALL_TARGETS) * len(BINDERS), len(short)))
    if missing:
        out["verdict"] = {"call": "VOID_incomplete",
                          "reason": "有格子完全沒有輸出"}
        json.dump(out, open(f"{RES}/290_af3.json", "w"), indent=2,
                  ensure_ascii=False)
        log("*** 判定：VOID_incomplete（缺 %d 格）***" % len(missing))
        return 1

    def val(b, t, col="score_mean"):
        s = g[(g.binder == b) & (g.target == t)]
        return float(s[col].iloc[0]) if len(s) else float("nan")

    def z(b, t):
        ns, nsd = val("CTRLNEG_scram", t), val("CTRLNEG_scram", t, "score_sd")
        if not np.isfinite(nsd) or nsd <= 0:
            return float("nan")
        return (val(b, t) - ns) / nsd

    # --- A0 變異存在 ---
    zero_sd = [t for t in ALL_TARGETS
               if not (np.isfinite(val("CTRLNEG_scram", t, "score_sd"))
                       and val("CTRLNEG_scram", t, "score_sd") > 0)]
    a0 = len(zero_sd) <= 2
    out["A0_variance"] = {"targets_with_zero_sd": zero_sd, "pass": bool(a0)}
    log("A0 打亂對照 sd=0 的 target：%s → %s"
        % (zero_sd or "無", "過" if a0 else "不過"))

    # --- A1 陽性對照（外部事實：天然 NRF2 會和 MafG 形成異二聚體）---
    z1 = z("CTRLPOS_NRF2", "MAFG")
    a1 = bool(np.isfinite(z1) and z1 >= MIN_Z)
    out["A1_positive_control"] = {"z_NRF2_MAFG": z1, "threshold": MIN_Z,
                                  "pass": a1}
    log("A1 天然 NRF2 → MafG 的 z = %.2f（門檻 %.1f）→ %s"
        % (z1, MIN_Z, "過" if a1 else "不過"))

    if not (a0 and a1):
        out["verdict"] = {
            "call": "VOID_af3_unusable",
            "reason": ("AF3（無 MSA）重現不出天然 NRF2–MafG 異二聚體"
                       if not a1 else "打亂對照沒有變異"),
            "no_fourth_model": True}
        json.dump(out, open(f"{RES}/290_af3.json", "w"), indent=2,
                  ensure_ascii=False)
        log("\n*** 判定：VOID_af3_unusable ***")
        log("    依預先註冊：不再找第四個模型。"
            "唯一允許的升級是設定 B（只給天然 target 真實 MSA），"
            "且需先向負責人報備。")
        return 1

    # --- A2 檢定力守門：AF3 看不看得見 D1_best 在 FOSL1 上的缺口 ---
    d1_fosl1, nrf_fosl1 = val("D1_best", "FOSL1"), val("CTRLPOS_NRF2", "FOSL1")
    a2 = bool(d1_fosl1 > nrf_fosl1)
    out["A2_power"] = {"D1_best_FOSL1": d1_fosl1, "NRF2_FOSL1": nrf_fosl1,
                       "gap": d1_fosl1 - nrf_fosl1, "pass": a2}
    log("A2 D1_best 在 FOSL1 上 %.4f vs 天然 %.4f（差 %+.4f）→ %s"
        % (d1_fosl1, nrf_fosl1, d1_fosl1 - nrf_fosl1,
           "重現缺口" if a2 else "**未重現，沒有解析度**"))

    # --- H1 六個 AP-1 邊際（主要）---
    rows = []
    for t in AP1:
        delta = val("M_R70A", t) - val("CTRLPOS_NRF2", t)
        rows.append({"target": t, "cand": val("M_R70A", t),
                     "native": val("CTRLPOS_NRF2", t), "delta": delta,
                     "pass": bool(delta <= 0)})
    n_pass = sum(r["pass"] for r in rows)
    out["H1_AP1_margins"] = {"rows": rows, "n_pass": n_pass, "n_total": len(AP1),
                             "all_pass": bool(n_pass == len(AP1))}
    log("\nH1 `M_R70A` 對六個 AP-1 成員（相對天然 NRF2 的 ranking_score 差）：")
    for r in rows:
        log("  %-7s 候選 %.4f  天然 %.4f  差 %+.4f  %s"
            % (r["target"], r["cand"], r["native"], r["delta"],
               "過" if r["pass"] else "**不過**"))
    log("  六個裡過 %d 個" % n_pass)

    # --- H2 保留端 ---
    zg, zk = z("M_R70A", "MAFG"), z("M_R70A", "MAFK")
    h2 = bool(np.isfinite(zg) and np.isfinite(zk) and zg >= MIN_Z and zk >= MIN_Z)
    out["H2_retained"] = {"z_MAFG": zg, "z_MAFK": zk, "pass": h2}
    log("H2 `M_R70A` MafG z = %.2f、MafK z = %.2f → %s"
        % (zg, zk, "過" if h2 else "不過"))

    # --- H3 一致性（描述性）---
    ch = collect_chai()
    out["H3_agreement"] = {"note": "AF3 ranking_score vs Chai-1 iptm，44 格"}
    if not ch.empty:
        m = g.merge(ch, on=["target", "binder"], how="inner")
        if len(m) >= 6:
            r, p = spearmanr(m.score_mean, m.iptm_chai)
            out["H3_agreement"].update({"n_cells": int(len(m)),
                                        "spearman": float(r), "p": float(p)})
            log("H3 AF3 與 Chai-1 在 %d 格上的 Spearman = %.3f（p = %.2g）"
                % (len(m), r, p))
        else:
            out["H3_agreement"]["n_cells"] = int(len(m))

    # --- 總判定 ---
    if not a2:
        out["verdict"] = {"call": "no_cross_model_power",
                          "reason": ("AF3 重現不出 D1_best 在 FOSL1 上的缺口，"
                                     "所以它既不能確認也不能否證這次修復"),
                          "not_a_refutation_of_M_R70A": True}
        log("\n*** 判定：no_cross_model_power ***")
        log("    這**不是**對 `M_R70A` 的否證，是「這個工具在這個尺度上沒有解析度」。")
    elif out["H1_AP1_margins"]["all_pass"] and h2:
        out["verdict"] = {"call": "cross_model_confirmed"}
        log("\n*** 判定：cross_model_confirmed ***")
    else:
        out["verdict"] = {"call": "cross_model_refuted",
                          "n_AP1_pass": n_pass, "H2_pass": h2,
                          "action": "報告裡關於 M_R70A 的敘述必須降級"}
        log("\n*** 判定：cross_model_refuted ***")
        log("    依預先註冊第 2 條：這是一次否證，寫進誠實清單，"
            "報告裡 `M_R70A` 的敘述必須降級。")

    json.dump(out, open(f"{RES}/290_af3.json", "w"), indent=2, ensure_ascii=False)
    log("寫出 results/290_af3.json、290_af3.csv")
    return 0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gpu", type=int, default=6)
    ap.add_argument("--targets", default=",".join(ALL_TARGETS))
    ap.add_argument("--score_only", action="store_true")
    ap.add_argument("--verify_only", action="store_true")
    a = ap.parse_args()
    os.makedirs(OUT, exist_ok=True)
    if a.verify_only:
        verify_sequences()
        return 0
    if a.score_only:
        return judge()
    tg = [t for t in a.targets.split(",") if t]
    unknown = [t for t in tg if t not in ALL_TARGETS]
    if unknown:
        raise SystemExit("[290] 不認得的 target：%s" % unknown)
    return do_run(tg, a.gpu)


if __name__ == "__main__":
    sys.exit(main())
