#!/usr/bin/env python
"""步驟 297：把 RNF4 的 RING 模組接到黏合劑上，問「結合還在不在」（AlphaFold3）。

規則來自 `results/297_PREREGISTRATION.md`。

**這一步問的是結構可行性，不是降解活性。** AF3 不能預測泛素化；
本步驟唯一的問題是：**接上 71 個胺基酸的 E3 模組之後，黏合劑還抓不抓得住小 MAF。**

文獻依據（ARMeD，Ibrahim et al., Molecular Cell 2020）：把 RNF4 的 SUMO 辨識區
換成 nanobody、保留 RING，是已驗證的 bioPROTAC 格式；後續有 YAP nanobody–RNF4 RING
（Nat Commun 2025）與 TRIM21 版（HuR）。所以這裡的構築方向照文獻：
**黏合劑在 N 端、RING 在 C 端**，並刪掉四個 SUMO 交互作用模體（殘基 36–70）。

**主要量是長度不變的**：ipTM 會因為多了 71 個不接觸對面的殘基而機械性下降，
所以不能拿 ipTM 比。改用「母體界面位置上的接觸機率保留率」—— 見預先註冊。

用法：
    env/tonsilmcl/bin/python -I scripts/297_fusion.py --verify_only
    env/tonsilmcl/bin/python -I scripts/297_fusion.py --gpu 3 --pilot
    env/tonsilmcl/bin/python -I scripts/297_fusion.py --gpu 3 --targets MAFG
    env/tonsilmcl/bin/python -I scripts/297_fusion.py --score_only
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

BASE = "/raid/jupyter-alz.ee09/Tonsil_to_MCL"
RES = f"{BASE}/results"
CHAI = f"{RES}/150_chai_mut"
UNIPROT = f"{BASE}/data/aux/uniprot"
WORK = "/var/tmp/af3_297"
IN = f"{WORK}/in"
OUT = f"{WORK}/out"
PARENT_ROOT = "/var/tmp/af3_290/out"      # 母體（M_R70A、打亂）已跑完的 44 格

AF3_PY = f"{BASE}/tools/af3env/bin/python"
AF3_RUN = f"{BASE}/tools/alphafold3/run_alphafold.py"
AF3_MODEL = f"{BASE}/models/alphafold3"
AF3_COMPAT = f"{BASE}/tools/cuda_compat123/usr/local/cuda-12.3/compat"

TARGETS = ["MAFG", "MAFK", "MAFF", "FOSL1", "FOS"]
SMAF = ["MAFG", "MAFK", "MAFF"]
SEEDS = [1, 2, 3, 4]
N_PER_CELL = 20
LINKER = "GGSGGS"
NLS = "PKKKRKV"
RNF4_FROM, RNF4_TO = 120, 190             # 1-based，含 RING(132–177)，排除 SIM(36–70)
PARENT = "M_R70A"
NEG = "CTRLNEG_scram"
# 母體的「界面位置」定義：對該 target 的平均最大接觸機率 ≥ 此值
IFACE_P = 0.5
MIN_IFACE_POS = 10                        # G4：界面位置少於這個數，指標沒有支撐
RETAIN_MIN = 0.80                         # H1：保留率門檻
SCRAM_GAP = 0.10                          # G3：真黏合劑的保留率要比打亂版高這麼多
ZN_PER_RING = 2                           # RING 結構需要兩個鋅


def log(*a):
    print("[297]", *a, flush=True)


def read_chai_fasta(target, binder):
    p = Path(f"{CHAI}/{target}__{binder}.fasta")
    if not p.exists():
        raise SystemExit(f"[297] 找不到 fasta：{p}")
    ch, cur = [], None
    for line in p.read_text().splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            cur = []
            ch.append(cur)
        else:
            cur.append(line)
    if len(ch) != 2:
        raise SystemExit(f"[297] {p} 應有兩條鏈")
    return "".join(ch[0]), "".join(ch[1])


def rnf4_fragment():
    """從 UniProt JSON 取 RNF4 的 RING 片段。**不手打序列。**"""
    d = json.load(open(f"{UNIPROT}/RNF4.json"))
    s = d["sequence"]["value"]
    if d.get("primaryAccession") != "P78317" or len(s) != 190:
        raise SystemExit("[297] RNF4.json 不是預期的 P78317／190 aa → 不跑")
    ring = [f for f in d.get("features", [])
            if f["type"] == "Zinc finger"
            and "RING" in (f.get("description") or "")]
    if len(ring) != 1:
        raise SystemExit("[297] RNF4.json 裡找不到唯一的 RING-type zinc finger")
    rs = ring[0]["location"]["start"]["value"]
    re_ = ring[0]["location"]["end"]["value"]
    if not (RNF4_FROM <= rs and re_ <= RNF4_TO):
        raise SystemExit("[297] 取的片段 %d–%d 沒有完整包住 RING(%d–%d) → 不跑"
                         % (RNF4_FROM, RNF4_TO, rs, re_))
    return s[RNF4_FROM - 1:RNF4_TO], (rs, re_)


def constructs():
    """回傳 {名稱: binder 鏈序列}，以及 target 鏈序列表。"""
    tseq, bseq = {}, {}
    for t in TARGETS:
        for b in (PARENT, NEG):
            ts, bs = read_chai_fasta(t, b)
            if t in tseq and tseq[t] != ts:
                raise SystemExit(f"[297] {t} 的 target 鏈不一致")
            tseq[t], bseq[b] = ts, bs
    frag, ring_span = rnf4_fragment()
    c = {"F1_RING": bseq[PARENT] + LINKER + frag,
         "F2_RING_NLS": bseq[PARENT] + LINKER + frag + LINKER + NLS,
         "F3_scram_RING": bseq[NEG] + LINKER + frag}
    return tseq, bseq, c, frag, ring_span


def verify():
    """G1：序列自檢。不符就不跑。"""
    tseq, bseq, c, frag, span = constructs()
    n0, nf = len(bseq[PARENT]), len(frag)
    log("母體 %s %d aa、RNF4 片段 %d–%d 共 %d aa（RING %d–%d）"
        % (PARENT, n0, RNF4_FROM, RNF4_TO, nf, span[0], span[1]))
    want = {"F1_RING": n0 + len(LINKER) + nf,
            "F2_RING_NLS": n0 + len(LINKER) + nf + len(LINKER) + len(NLS),
            "F3_scram_RING": len(bseq[NEG]) + len(LINKER) + nf}
    for k, v in c.items():
        if len(v) != want[k]:
            raise SystemExit("[297] %s 長度 %d ≠ 預期 %d → 不跑" % (k, len(v), want[k]))
        # 前 90 個位置必須逐字等於母體（或打亂對照），指標就定義在這一段上
        head = bseq[NEG] if k.startswith("F3") else bseq[PARENT]
        if v[:len(head)] != head:
            raise SystemExit("[297] %s 的前 %d 個位置與母體不同 → 不跑"
                             % (k, len(head)))
        if frag not in v:
            raise SystemExit("[297] %s 裡沒有完整的 RNF4 片段 → 不跑" % k)
        log("  G1 %-14s %3d aa  過" % (k, len(v)))
    # SIM 區（36–70）必須不在片段裡：片段起點在 70 之後即可
    if RNF4_FROM <= 70:
        raise SystemExit("[297] 片段起點 %d 沒有排除 SUMO 交互作用模體（36–70）"
                         % RNF4_FROM)
    log("G1 過：四個 SIM（36–70）已排除，RING 完整保留")
    return tseq, c


def write_input(name, tgt, bnd, with_zn=True):
    os.makedirs(IN, exist_ok=True)
    seqs = [{"protein": {"id": "A", "sequence": tgt, "unpairedMsa": "",
                         "pairedMsa": "", "templates": []}},
            {"protein": {"id": "B", "sequence": bnd, "unpairedMsa": "",
                         "pairedMsa": "", "templates": []}}]
    if with_zn:
        # RING 結構域需要兩個 Zn²⁺。不給鋅，RING 幾乎一定摺不起來，
        # 而摺不起來的 71 個殘基可能垂到對面去，污染指標。
        for i, cid in enumerate(["C", "D"][:ZN_PER_RING]):
            seqs.append({"ligand": {"id": cid, "ccdCodes": ["ZN"]}})
    j = {"name": name, "modelSeeds": SEEDS, "sequences": seqs,
         "dialect": "alphafold3", "version": 4}
    p = f"{IN}/{name}.json"
    json.dump(j, open(p, "w"), indent=1)
    return p


def n_done(name):
    return len(glob.glob(f"{OUT}/{name}/**/seed-*_sample-*/"
                         f"*_summary_confidences.json", recursive=True))


def run_cell(name, jpath, gpu):
    od = f"{OUT}/{name}"
    os.makedirs(od, exist_ok=True)
    env = dict(os.environ)
    env["LD_LIBRARY_PATH"] = AF3_COMPAT
    env["XLA_PYTHON_CLIENT_PREALLOCATE"] = "false"
    env["CUDA_VISIBLE_DEVICES"] = str(gpu)
    cmd = [AF3_PY, AF3_RUN, f"--json_path={jpath}", f"--output_dir={od}",
           f"--model_dir={AF3_MODEL}",
           "--run_data_pipeline=false", "--run_inference=true"]
    lg = f"{RES}/297_run_{name}.log"
    with open(lg, "w") as fh:
        rc = subprocess.call(cmd, env=env, stdout=fh, stderr=subprocess.STDOUT)
    got = n_done(name)
    if rc != 0 or got < N_PER_CELL:
        log("  %s 失敗 rc=%d，樣本 %d/%d，見 %s" % (name, rc, got, N_PER_CELL, lg))
        return False
    log("  %s 完成（%d 樣本）" % (name, got))
    return True


def do_run(targets, gpu, only=None):
    tseq, c = verify()
    bad = []
    for t in targets:
        for k, seq in c.items():
            if only and k != only:
                continue
            name = f"{t}__{k}"
            if n_done(name) >= N_PER_CELL:
                log("  %s 已有 %d 樣本，跳過" % (name, n_done(name)))
                continue
            jp = write_input(name, tseq[t], seq)
            if not run_cell(name, jp, gpu):
                bad.append(name)
    if bad:
        log("失敗的格：%s" % bad)
        return 1
    return 0


# --------------------------------------------------------------------------
# 收分數：長度不變的保留率
# --------------------------------------------------------------------------
def pick(root, name):
    ds = [d for d in glob.glob(f"{root}/{name}/*") if os.path.isdir(d)]
    ds = sorted(ds, key=os.path.getmtime, reverse=True)
    for d in ds:
        if len(glob.glob(f"{d}/seed-*_sample-*/"
                         f"*_summary_confidences.json")) >= N_PER_CELL:
            return d
    return ds[0] if ds else None


def contact_profile(root, name, n_head):
    """前 n_head 個 binder 位置對 target 鏈的平均最大接觸機率。"""
    d = pick(root, name)
    if d is None:
        return None
    acc, cnt = None, 0
    for f in sorted(glob.glob(f"{d}/seed-*_sample-*/*_confidences.json")):
        if f.endswith("_summary_confidences.json"):
            continue
        try:
            j = json.load(open(f))
        except (OSError, ValueError):
            continue
        cp = np.asarray(j.get("contact_probs", []), dtype=float)
        ch = np.asarray(j.get("token_chain_ids", []))
        if cp.ndim != 2 or len(ch) != cp.shape[0]:
            continue
        a, b = ch == "A", ch == "B"
        if not a.any() or not b.any():
            continue
        mx = cp[np.ix_(b, a)].max(axis=1)[:n_head]
        if len(mx) < n_head:
            continue
        acc = mx if acc is None else acc + mx
        cnt += 1
    if not cnt:
        return None
    return acc / cnt, cnt


def iptm_mean(root, name):
    d = pick(root, name)
    if d is None:
        return None
    vs = []
    for f in sorted(glob.glob(f"{d}/seed-*_sample-*/"
                              f"*_summary_confidences.json")):
        try:
            vs.append(float(json.load(open(f))["iptm"]))
        except (OSError, ValueError, KeyError):
            continue
    return (float(np.mean(vs)), len(vs)) if vs else None


def judge(outstem):
    tseq, bseq, c, frag, span = constructs()
    n0 = len(bseq[PARENT])
    out = {"prereg": "results/297_PREREGISTRATION.md", "model": "AlphaFold3",
           "question": "接上 RNF4 RING 模組之後，黏合劑還抓不抓得住小 MAF（結構可行性，非降解活性）",
           "literature": ("ARMeD: Ibrahim et al., Molecular Cell 2020（nanobody 取代 "
                          "RNF4 的 SUMO 辨識區、保留 RING）；YAP nanobody–RNF4 RING, "
                          "Nat Commun 2025；TRIM21 版（HuR）"),
           "rnf4": {"accession": "P78317", "fragment": f"{RNF4_FROM}-{RNF4_TO}",
                    "ring_span": list(span), "frag_len": len(frag)},
           "constructs": {k: len(v) for k, v in c.items()},
           "primary_metric": ("母體界面位置上的接觸機率保留率（長度不變）；"
                              "ipTM 會因為多了不接觸的殘基而機械性下降，所以只列為次要"),
           "cells": {}, "rows": []}
    rows, missing = [], []
    for t in TARGETS:
        par = contact_profile(PARENT_ROOT, f"{t}__{PARENT}", n0)
        neg = contact_profile(PARENT_ROOT, f"{t}__{NEG}", n0)
        if par is None:
            missing.append(f"{t}__{PARENT}")
            continue
        pprof, pn = par
        iface = np.where(pprof >= IFACE_P)[0]
        for k in c:
            name = f"{t}__{k}"
            cur = contact_profile(OUT, name, n0)
            out["cells"][name] = (cur[1] if cur else 0)
            if cur is None:
                missing.append(name)
                continue
            prof, n = cur
            base = float(pprof[iface].mean()) if len(iface) else float("nan")
            if k.startswith("F3") and neg is not None:
                base_ref = float(neg[0][iface].mean()) if len(iface) else np.nan
            else:
                base_ref = base
            val = float(prof[iface].mean()) if len(iface) else float("nan")
            im = iptm_mean(OUT, name)
            imp = iptm_mean(PARENT_ROOT, f"{t}__{PARENT if not k.startswith('F3') else NEG}")
            rows.append({"target": t, "construct": k, "n_samples": n,
                         "n_iface_pos": int(len(iface)),
                         "parent_iface_contact": base,
                         "own_parent_iface_contact": base_ref,
                         "fusion_iface_contact": val,
                         "retention": (val / base_ref
                                       if base_ref and np.isfinite(base_ref)
                                       else float("nan")),
                         "iptm_fusion": im[0] if im else float("nan"),
                         "iptm_parent": imp[0] if imp else float("nan")})
    out["rows"] = rows
    out["coverage"] = {"expected": len(TARGETS) * len(c), "got": len(rows),
                       "missing": missing}
    if rows:
        pd.DataFrame(rows).to_csv(f"{outstem}.csv", index=False)

    def write(rc):
        json.dump(out, open(f"{outstem}.json", "w"), indent=2, ensure_ascii=False)
        return rc

    if missing or not rows:
        out["verdict"] = {"call": "VOID_incomplete", "missing": missing}
        log("*** 判定：VOID_incomplete（缺 %d 格）***" % len(missing))
        return write(1)

    df = pd.DataFrame(rows)
    short = df[df.n_samples < N_PER_CELL][["target", "construct", "n_samples"]]
    if len(short):
        out["verdict"] = {"call": "VOID_incomplete",
                          "short": short.to_dict("records")}
        log("*** 判定：VOID_incomplete（樣本不足）***")
        return write(1)

    # --- G4 界面位置支撐 ---
    thin = df[(df.target.isin(SMAF)) & (df.n_iface_pos < MIN_IFACE_POS)]
    out["G4_iface_support"] = {"min_positions": MIN_IFACE_POS,
                               "thin": thin[["target", "n_iface_pos"]]
                               .drop_duplicates().to_dict("records"),
                               "pass": bool(len(thin) == 0)}
    if len(thin):
        out["verdict"] = {"call": "VOID_no_iface_support"}
        log("*** 判定：VOID_no_iface_support ***")
        return write(1)

    # --- G3 打亂對照：真黏合劑的保留率要明顯高於打亂版 ---
    g3 = []
    for t in SMAF:
        r1 = float(df[(df.target == t) & (df.construct == "F1_RING")]
                   .retention.iloc[0])
        r3 = float(df[(df.target == t) & (df.construct == "F3_scram_RING")]
                   .fusion_iface_contact.iloc[0])
        b1 = float(df[(df.target == t) & (df.construct == "F1_RING")]
                   .parent_iface_contact.iloc[0])
        g3.append({"target": t, "F1_retention": r1,
                   "F3_contact_on_same_positions": r3,
                   "F1_contact": float(df[(df.target == t) &
                                          (df.construct == "F1_RING")]
                                       .fusion_iface_contact.iloc[0]),
                   "parent_contact": b1})
    sep = [x for x in g3
           if not (x["F1_contact"] - x["F3_contact_on_same_positions"]
                   >= SCRAM_GAP)]
    out["G3_scram_separation"] = {"gap_required": SCRAM_GAP, "rows": g3,
                                  "failed_targets": [x["target"] for x in sep],
                                  "pass": bool(len(sep) == 0)}
    log("G3 打亂對照分離（真 − 打亂，門檻 %.2f）：" % SCRAM_GAP)
    for x in g3:
        log("  %-6s 真 %.3f  打亂 %.3f  差 %+.3f  %s"
            % (x["target"], x["F1_contact"], x["F3_contact_on_same_positions"],
               x["F1_contact"] - x["F3_contact_on_same_positions"],
               "過" if x["target"] not in [y["target"] for y in sep] else "**不過**"))
    if sep:
        out["verdict"] = {"call": "VOID_metric_confounded",
                          "reason": "打亂版的融合在同一組位置上接觸得一樣好，"
                                    "所以這個指標量到的是 RING 或長度，不是黏合劑"}
        log("*** 判定：VOID_metric_confounded ***")
        return write(1)

    # --- H1 保留率 ---
    h1 = []
    for k in ("F1_RING", "F2_RING_NLS"):
        rr = {t: float(df[(df.target == t) & (df.construct == k)]
                       .retention.iloc[0]) for t in SMAF}
        h1.append({"construct": k, "retention": rr,
                   "min_retention": min(rr.values()),
                   "pass": bool(all(v >= RETAIN_MIN for v in rr.values()))})
    out["H1_retention"] = {"threshold": RETAIN_MIN, "rows": h1}
    log("\nH1 小 MAF 上的保留率（門檻 %.2f）：" % RETAIN_MIN)
    for r in h1:
        log("  %-14s %s  最低 %.3f  %s"
            % (r["construct"],
               "  ".join("%s %.3f" % (t, r["retention"][t]) for t in SMAF),
               r["min_retention"], "**過**" if r["pass"] else "不過"))

    # --- 次要：ipTM 的機械性下降（事先預測它會掉）---
    sec = []
    for k in ("F1_RING", "F2_RING_NLS"):
        for t in SMAF:
            row = df[(df.target == t) & (df.construct == k)].iloc[0]
            sec.append({"target": t, "construct": k,
                        "iptm_fusion": float(row.iptm_fusion),
                        "iptm_parent": float(row.iptm_parent),
                        "drop": float(row.iptm_parent - row.iptm_fusion)})
    out["secondary_iptm_dilution"] = {
        "note": "ipTM 含不接觸的殘基，所以下降不代表結合變差；事先預測它會掉 ≥ 0.05",
        "rows": sec,
        "median_drop": float(np.median([x["drop"] for x in sec]))}
    log("次要：ipTM 中位下降 %.3f（事先預測 ≥ 0.05，且**不**解讀為結合變差）"
        % out["secondary_iptm_dilution"]["median_drop"])

    # --- 描述性：AP-1 那兩個 target ---
    ap = df[df.target.isin(["FOSL1", "FOS"])][
        ["target", "construct", "retention", "fusion_iface_contact",
         "parent_iface_contact"]].to_dict("records")
    out["descriptive_AP1"] = ap

    ok = [r for r in h1 if r["pass"]]
    if ok:
        out["verdict"] = {"call": "fusion_preserves_sMAF_binding",
                          "constructs": [r["construct"] for r in ok],
                          "caveat": ("結構可行性，不是降解活性；AF3 不能預測泛素化。"
                                     "選擇性問題未被本步驟處理（見 2.39 節）")}
        log("\n*** 判定：fusion_preserves_sMAF_binding（%s）***"
            % ",".join(r["construct"] for r in ok))
    else:
        out["verdict"] = {"call": "fusion_breaks_sMAF_binding",
                          "action": "bioPROTAC 需要改接法（換端、換接頭長度或換 E3）"}
        log("\n*** 判定：fusion_breaks_sMAF_binding ***")
    return write(0)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gpu", type=int, default=3)
    ap.add_argument("--targets", default="")
    ap.add_argument("--pilot", action="store_true")
    ap.add_argument("--score_only", action="store_true")
    ap.add_argument("--verify_only", action="store_true")
    ap.add_argument("--outstem", default=f"{RES}/297_fusion")
    a = ap.parse_args()
    if a.verify_only:
        verify()
        return 0
    if a.score_only:
        return judge(a.outstem)
    os.makedirs(OUT, exist_ok=True)
    if a.pilot:
        # 試跑一格，只確認「含 ZN 配體的輸入格式跑得起來」。
        return do_run(["MAFG"], a.gpu, only="F1_RING")
    tg = [t for t in a.targets.split(",") if t]
    unknown = [t for t in tg if t not in TARGETS]
    if unknown:
        raise SystemExit("[297] 不認得的 target：%s" % unknown)
    if not tg:
        raise SystemExit("[297] 要給 --targets 或 --pilot 或 --score_only")
    return do_run(tg, a.gpu)


if __name__ == "__main__":
    sys.exit(main())
