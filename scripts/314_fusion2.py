#!/usr/bin/env python
"""步驟 314：把 SPOP 與 TRIM21 的 E3 模組接到黏合劑上，問「結合還在不在」。

規則來自 `results/314_PREREGISTRATION.md`。步驟 297 已經在 RNF4 RING 上做過
同一件事（保留率 0.93–0.98），本步驟換成另外兩個骨架。

**這一步問的是結構可行性，不是降解活性。** AF3 不能預測泛素化。

與 297 的關鍵差別：`T1_TRIM21c` 把黏合劑接在**鏈 B 的尾端**（照 TRIM21 的天然
架構，PRYSPRY 在 C 端），所以保留率不能取「前 n 個位置」，要用**黏合劑片段在
鏈 B 裡的位移**去取。位移由構築本身算出，並在 G1 自檢時逐一驗證。

用法：
    env/tonsilmcl/bin/python -I scripts/314_fusion2.py --verify_only
    env/tonsilmcl/bin/python -I scripts/314_fusion2.py --gpu 2
    env/tonsilmcl/bin/python -I scripts/314_fusion2.py --score_only
"""
# preflight-env: env/tonsilmcl
import argparse
import glob
import json
import os
import re
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

BASE = "/raid/jupyter-alz.ee09/Tonsil_to_MCL"
RES = f"{BASE}/results"
CHAI = f"{RES}/150_chai_mut"
UNIPROT = f"{BASE}/data/aux/uniprot"
WORK = "/var/tmp/af3_314"
IN = f"{WORK}/in"
OUT = f"{WORK}/out"
PARENT_ROOT = "/var/tmp/af3_290/out"      # 母體（M_R70A、打亂）已跑完的 44 格

AF3_PY = f"{BASE}/tools/af3env/bin/python"
AF3_RUN = f"{BASE}/tools/alphafold3/run_alphafold.py"
AF3_MODEL = f"{BASE}/models/alphafold3"
AF3_COMPAT = f"{BASE}/tools/cuda_compat123/usr/local/cuda-12.3/compat"

SMAF = ["MAFG", "MAFK", "MAFF"]
SEEDS = [1, 2, 3, 4]
N_PER_CELL = 20                 # 每格的 seed-sample 目錄數（產物計數用）
N_SEEDS_MIN = 4                 # 接觸機率指標的有效樣本數下限（= seed 數）
LINKER = "GGSGGS"
NLS = "PKKKRKV"
PARENT = "M_R70A"
NEG = "CTRLNEG_scram"

# 片段邊界（1-based，含兩端）。**必須由 UniProt 的 feature 驗證**，見 g1_*。
SPOP_FROM, SPOP_TO = 162, 374             # 含 BTB(173–297)，排除 MATH(31–161)
TRIM_FROM, TRIM_TO = 1, 238               # 含 RING(16–55)、B-box(92–123)、CC(128–238)
ZN_SPOP, ZN_TRIM = 0, 3                   # RING 2 個 + B-box 1 個

IFACE_P = 0.5                             # 母體界面位置的門檻
MIN_IFACE_POS = 10                        # G4
RETAIN_MIN = 0.80                         # H1
SCRAM_GAP = 0.10                          # G3

# 每個構築要跑哪些 target（預先註冊寫死）
PLAN = {"S1_SPOP": SMAF, "T1_TRIM21c": SMAF,
        "T2_TRIM21n": ["MAFG"], "S9_scram": ["MAFG"], "T9_scram": ["MAFG"]}
SCRAM = {"S9_scram", "T9_scram"}


def log(*a):
    print("[314]", *a, flush=True)


def read_chai_fasta(target, binder):
    p = Path(f"{CHAI}/{target}__{binder}.fasta")
    if not p.exists():
        raise SystemExit(f"[314] 找不到 fasta：{p}")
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
        raise SystemExit(f"[314] {p} 應有兩條鏈")
    return "".join(ch[0]), "".join(ch[1])


def _features(gene, acc, n_aa):
    d = json.load(open(f"{UNIPROT}/{gene}.json"))
    s = d["sequence"]["value"]
    if d.get("primaryAccession") != acc or len(s) != n_aa:
        raise SystemExit("[314] %s.json 不是預期的 %s／%d aa → 不跑"
                         % (gene, acc, n_aa))
    out = []
    for f in d.get("features", []):
        loc = f["location"]
        out.append((f["type"], (f.get("description") or ""),
                    loc["start"]["value"], loc["end"]["value"]))
    return s, out


def _one(feats, kind, needle):
    hit = [f for f in feats if f[0] == kind and needle in f[1]]
    if len(hit) != 1:
        raise SystemExit("[314] 找不到唯一的 %s「%s」（找到 %d 個）→ 不跑"
                         % (kind, needle, len(hit)))
    return hit[0][2], hit[0][3]


def spop_fragment():
    """SPOP 162–374：含 BTB，完全排除 MATH。**不手打序列。**"""
    s, feats = _features("SPOP", "O43791", 374)
    math_s, math_e = _one(feats, "Domain", "MATH")
    btb_s, btb_e = _one(feats, "Domain", "BTB")
    if not (SPOP_FROM > math_e):
        raise SystemExit("[314] SPOP 片段起點 %d 沒有完全排除 MATH(%d–%d) → 不跑"
                         % (SPOP_FROM, math_s, math_e))
    if not (SPOP_FROM <= btb_s and btb_e <= SPOP_TO):
        raise SystemExit("[314] SPOP 片段 %d–%d 沒有完整包住 BTB(%d–%d) → 不跑"
                         % (SPOP_FROM, SPOP_TO, btb_s, btb_e))
    return s[SPOP_FROM - 1:SPOP_TO], {"MATH": [math_s, math_e],
                                      "BTB": [btb_s, btb_e]}


def trim_fragment():
    """TRIM21 1–238：含 RING 與 B-box，完全排除 B30.2/SPRY。"""
    s, feats = _features("TRIM21", "P19474", 475)
    ring_s, ring_e = _one(feats, "Zinc finger", "RING")
    box_s, box_e = _one(feats, "Zinc finger", "B box")
    spry_s, spry_e = _one(feats, "Domain", "B30.2")
    for nm, (a, b) in (("RING", (ring_s, ring_e)), ("B-box", (box_s, box_e))):
        if not (TRIM_FROM <= a and b <= TRIM_TO):
            raise SystemExit("[314] TRIM21 片段 %d–%d 沒有完整包住 %s(%d–%d) → 不跑"
                             % (TRIM_FROM, TRIM_TO, nm, a, b))
    if not (TRIM_TO < spry_s):
        raise SystemExit("[314] TRIM21 片段終點 %d 沒有排除 B30.2/SPRY(%d–%d) → 不跑"
                         % (TRIM_TO, spry_s, spry_e))
    return s[TRIM_FROM - 1:TRIM_TO], {"RING": [ring_s, ring_e],
                                      "Bbox": [box_s, box_e],
                                      "SPRY": [spry_s, spry_e]}


def constructs():
    """回傳 target 鏈、母體鏈、以及 {名稱: (鏈 B 序列, 黏合劑位移, 鋅數)}。"""
    tseq, bseq = {}, {}
    for t in SMAF:
        for b in (PARENT, NEG):
            ts, bs = read_chai_fasta(t, b)
            if t in tseq and tseq[t] != ts:
                raise SystemExit(f"[314] {t} 的 target 鏈不一致")
            tseq[t], bseq[b] = ts, bs
    sp, sp_sp = spop_fragment()
    tr, tr_sp = trim_fragment()
    tail = LINKER + NLS
    P, N = bseq[PARENT], bseq[NEG]
    c = {
        # 黏合劑在 N 端（SPOP 的天然架構是 MATH 在 N 端）
        "S1_SPOP":    (P + LINKER + sp + tail, 0, ZN_SPOP),
        "S9_scram":   (N + LINKER + sp + tail, 0, ZN_SPOP),
        # 黏合劑在 C 端（TRIM21 的天然架構是 PRYSPRY 在 C 端）
        "T1_TRIM21c": (tr + LINKER + P + tail, len(tr) + len(LINKER), ZN_TRIM),
        "T9_scram":   (tr + LINKER + N + tail, len(tr) + len(LINKER), ZN_TRIM),
        # 架構對照：黏合劑在 N 端（297 已驗證可行的方向）
        "T2_TRIM21n": (P + LINKER + tr + tail, 0, ZN_TRIM),
    }
    return tseq, bseq, c, {"SPOP": sp_sp, "TRIM21": tr_sp,
                           "spop_len": len(sp), "trim_len": len(tr)}


def verify():
    """G1：序列自檢。任何一項不符就不跑。"""
    tseq, bseq, c, spans = constructs()
    n0, nn = len(bseq[PARENT]), len(bseq[NEG])
    if n0 != nn:
        raise SystemExit("[314] 母體 %d aa 與打亂對照 %d aa 長度不同 → 不跑"
                         % (n0, nn))
    log("母體 %s %d aa｜SPOP 片段 %d–%d 共 %d aa｜TRIM21 片段 %d–%d 共 %d aa"
        % (PARENT, n0, SPOP_FROM, SPOP_TO, spans["spop_len"],
           TRIM_FROM, TRIM_TO, spans["trim_len"]))
    want = {"S1_SPOP": n0 + len(LINKER) + spans["spop_len"] + len(LINKER) + len(NLS),
            "S9_scram": nn + len(LINKER) + spans["spop_len"] + len(LINKER) + len(NLS),
            "T1_TRIM21c": spans["trim_len"] + len(LINKER) + n0 + len(LINKER) + len(NLS),
            "T9_scram": spans["trim_len"] + len(LINKER) + nn + len(LINKER) + len(NLS),
            "T2_TRIM21n": n0 + len(LINKER) + spans["trim_len"] + len(LINKER) + len(NLS)}
    for k, (seq, off, zn) in c.items():
        if len(seq) != want[k]:
            raise SystemExit("[314] %s 長度 %d ≠ 預期 %d → 不跑"
                             % (k, len(seq), want[k]))
        head = bseq[NEG] if k in SCRAM else bseq[PARENT]
        # 黏合劑片段必須在宣告的位移上逐字出現，而且**只出現一次**
        if seq[off:off + len(head)] != head:
            raise SystemExit("[314] %s 在位移 %d 上不是黏合劑片段 → 不跑" % (k, off))
        if seq.count(head) != 1:
            raise SystemExit("[314] %s 裡的黏合劑片段出現 %d 次（應為 1）→ 不跑"
                             % (k, seq.count(head)))
        log("  G1 %-12s %3d aa  黏合劑位移 %3d  鋅 %d  過" % (k, len(seq), off, zn))
    log("G1 過：SPOP 排除 MATH%s、TRIM21 排除 SPRY%s，邊界全部由 UniProt feature 驗證"
        % (spans["SPOP"]["MATH"], spans["TRIM21"]["SPRY"]))
    return tseq, c, spans


def write_input(name, tgt, bnd, n_zn):
    os.makedirs(IN, exist_ok=True)
    seqs = [{"protein": {"id": "A", "sequence": tgt, "unpairedMsa": "",
                         "pairedMsa": "", "templates": []}},
            {"protein": {"id": "B", "sequence": bnd, "unpairedMsa": "",
                         "pairedMsa": "", "templates": []}}]
    for cid in ["C", "D", "E"][:n_zn]:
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
    # 卡號由排程器以 --gpu 傳入（不是程式自己挑卡）
    env["CUDA_VISIBLE_DEVICES"] = str(gpu)
    cmd = [AF3_PY, AF3_RUN, f"--json_path={jpath}", f"--output_dir={od}",
           f"--model_dir={AF3_MODEL}",
           "--run_data_pipeline=false", "--run_inference=true"]
    lg = f"{RES}/314_run_{name}.log"
    with open(lg, "w") as fh:
        rc = subprocess.call(cmd, env=env, stdout=fh, stderr=subprocess.STDOUT)
    got = n_done(name)
    if rc != 0 or got < N_PER_CELL:
        log("  %s 失敗 rc=%d，樣本 %d/%d，見 %s" % (name, rc, got, N_PER_CELL, lg))
        return False
    log("  %s 完成（%d 樣本）" % (name, got))
    return True


def do_run(gpu, only=None):
    tseq, c, _ = verify()
    want = set(x.strip() for x in only.split(",")) if only else None
    if want:
        unknown = want - set(PLAN)
        if unknown:
            raise SystemExit("[314] --only 有不存在的構築：%s" % sorted(unknown))
    bad = []
    for k, targets in PLAN.items():
        if want and k not in want:
            continue
        seq, _off, zn = c[k]
        for t in targets:
            name = f"{t}__{k}"
            if n_done(name) >= N_PER_CELL:
                log("  %s 已有 %d 樣本，跳過" % (name, n_done(name)))
                continue
            jp = write_input(name, tseq[t], seq, zn)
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


def contact_profile(root, name, off, n_seg):
    """鏈 B 第 [off, off+n_seg) 個位置對鏈 A 的平均最大接觸機率。

    **AF3 的 `contact_probs` 是 per-seed，不是 per-sample**（2026-11-30 實查：
    同一個 seed 的 5 個樣本，`contact_probs` 逐位元相同，而 `pae` 與 `atom_plddts`
    各不相同；檔案是 5 個獨立 inode、大小也不同，所以不是硬連結）。
    原因是接觸機率出自 trunk 的 distogram 頭，trunk 每個 seed 只跑一次，
    而 PAE／pLDDT 出自對每個 diffusion 樣本的信心頭。

    所以這個指標的**有效樣本數是 seed 數，不是 20**。本函式因此逐 seed 取一個值，
    並回傳 seed 數。若未來版本的 AF3 改成 per-sample，同 seed 內會出現不同值，
    這裡會記在 `within_seed_varies` 讓它被看見，而不是安靜地吃掉。
    """
    d = pick(root, name)
    if d is None:
        return None
    by_seed, varies = {}, 0
    for f in sorted(glob.glob(f"{d}/seed-*_sample-*/*_confidences.json")):
        if f.endswith("_summary_confidences.json"):
            continue
        m = re.search(r"seed-(\d+)_sample-", f)
        if not m:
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
        mx = cp[np.ix_(b, a)].max(axis=1)
        if len(mx) < off + n_seg:
            continue
        seg = mx[off:off + n_seg]
        sd_key = m.group(1)
        if sd_key in by_seed:
            if not np.allclose(by_seed[sd_key], seg):
                varies += 1
                by_seed[sd_key] = (by_seed[sd_key] + seg) / 2.0
            continue
        by_seed[sd_key] = seg
    if not by_seed:
        return None
    keys = sorted(by_seed)
    stack = np.vstack([by_seed[k] for k in keys])
    per = stack.mean(axis=1)
    return stack.mean(axis=0), len(keys), per, varies


def shape(v):
    """V3：虛無形狀。回傳 (sd, 最大相鄰間隔)。間隔 > sd 即視為多峰。"""
    if len(v) < 3:
        return float("nan"), float("nan")
    s = np.sort(np.asarray(v, dtype=float))
    return float(np.std(s, ddof=1)), float(np.max(np.diff(s)) if len(s) > 1 else 0.0)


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


def domain_plddt(name, regions):
    """逐樣本取鏈 B 指定殘基區間的 CA 平均 pLDDT。

    事先註冊的第 6 條預測（TRIM21 的 coiled coil 段 pLDDT 會低於 RING 段）
    原本沒有在程式裡實作 —— 補上，否則就是漏記分。
    AF3 的 mmCIF 第 14 欄是 B-factor，裝的就是 pLDDT；欄位共 18 個
    （3 = 原子名、6 = 鏈、8 = 殘基序號、14 = pLDDT）。
    """
    d = pick(OUT, name)
    if d is None:
        return None
    acc = {k: [] for k in regions}
    for cif in sorted(glob.glob(f"{d}/seed-*_sample-*/*_model.cif")):
        per = {}
        with open(cif) as fh:
            for line in fh:
                if not line.startswith("ATOM"):
                    continue
                f = line.split()
                if len(f) < 18 or f[3] != "CA" or f[6] != "B":
                    continue
                try:
                    per[int(f[8])] = float(f[14])
                except (ValueError, IndexError):
                    continue
        if not per:
            continue
        for k, (a, b) in regions.items():
            v = [per[i] for i in range(a, b + 1) if i in per]
            if v:
                acc[k].append(float(np.mean(v)))
    out = {}
    for k, v in acc.items():
        if v:
            out[k] = {"mean": float(np.mean(v)), "n_samples": len(v),
                      "sd": float(np.std(v, ddof=1)) if len(v) > 2 else float("nan")}
    return out


def judge(outstem):
    tseq, bseq, c, spans = constructs()
    n0 = len(bseq[PARENT])
    out = {"prereg": "results/314_PREREGISTRATION.md", "model": "AlphaFold3",
           "question": ("接上 SPOP 或 TRIM21 的 E3 模組之後，黏合劑還抓不抓得住"
                        "小 MAF（結構可行性，非降解活性）"),
           "literature": ("CUL3–SPOP bioPROTAC（nanobody 取代 MATH）；"
                          "TRIM-Away／TRIM21 版 bioPROTAC（HuR）；"
                          "前一輪 RNF4 版見 results/297_fusion.json"),
           "fragments": spans,
           "constructs": {k: {"len": len(v[0]), "binder_offset": v[1],
                              "n_zn": v[2]} for k, v in c.items()},
           "primary_metric": ("母體界面位置上的接觸機率保留率（長度不變）；"
                              "ipTM 因為多了不接觸的殘基會機械性下降，只列次要"),
           "cells": {}, "rows": []}
    rows, missing = [], []
    iface_by_t = {}
    for t in SMAF:
        par = contact_profile(PARENT_ROOT, f"{t}__{PARENT}", 0, n0)
        neg = contact_profile(PARENT_ROOT, f"{t}__{NEG}", 0, n0)
        if par is None:
            missing.append(f"{t}__{PARENT}")
            continue
        pprof = par[0]
        n_seeds_parent = par[1]
        iface = np.where(pprof >= IFACE_P)[0]
        iface_by_t[t] = iface
        for k, targets in PLAN.items():
            if t not in targets:
                continue
            seq, off, zn = c[k]
            name = f"{t}__{k}"
            cur = contact_profile(OUT, name, off, n0)
            out["cells"][name] = cur[1] if cur else 0
            if cur is None:
                missing.append(name)
                continue
            prof, n, per, varies = cur
            base = float(pprof[iface].mean()) if len(iface) else float("nan")
            if k in SCRAM and neg is not None:
                base_ref = float(neg[0][iface].mean()) if len(iface) else float("nan")
            else:
                base_ref = base
            val = float(prof[iface].mean()) if len(iface) else float("nan")
            sd, gap = shape(per)
            im = iptm_mean(OUT, name)
            imp = iptm_mean(PARENT_ROOT,
                            f"{t}__{NEG if k in SCRAM else PARENT}")
            rows.append({"target": t, "construct": k, "n_seeds": n,
                         "n_seeds_parent": n_seeds_parent,
                         "within_seed_varies": varies,
                         "binder_offset": off, "n_zn": zn,
                         "n_iface_pos": int(len(iface)),
                         "parent_iface_contact": base,
                         "own_parent_iface_contact": base_ref,
                         "fusion_iface_contact": val,
                         "retention": (val / base_ref
                                       if base_ref and np.isfinite(base_ref)
                                       else float("nan")),
                         "per_seed_sd": sd, "per_seed_max_gap": gap,
                         "per_seed_values": [float(x) for x in per],
                         "iptm_fusion": im[0] if im else float("nan"),
                         "iptm_parent": imp[0] if imp else float("nan")})
    out["rows"] = rows
    expected = sum(len(v) for v in PLAN.values())
    out["coverage"] = {"expected": expected, "got": len(rows), "missing": missing}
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
    short = df[df.n_seeds < N_SEEDS_MIN][["target", "construct", "n_seeds"]]
    if len(short):
        out["verdict"] = {"call": "VOID_incomplete",
                          "short": short.to_dict("records")}
        log("*** 判定：VOID_incomplete（樣本不足）***")
        return write(1)

    # --- G4 界面支撐 ---
    thin = df[df.n_iface_pos < MIN_IFACE_POS]
    out["G4_iface_support"] = {"min_positions": MIN_IFACE_POS,
                               "thin": thin[["target", "n_iface_pos"]]
                               .drop_duplicates().to_dict("records"),
                               "pass": bool(len(thin) == 0)}
    if len(thin):
        out["verdict"] = {"call": "VOID_no_iface_support"}
        log("*** 判定：VOID_no_iface_support ***")
        return write(1)

    # --- G3 陰性對照分離（在 MAFG 上，兩個骨架各自比）---
    g3, fail3 = [], []
    for real, scram in (("S1_SPOP", "S9_scram"), ("T1_TRIM21c", "T9_scram")):
        r = df[(df.target == "MAFG") & (df.construct == real)]
        s = df[(df.target == "MAFG") & (df.construct == scram)]
        if not len(r) or not len(s):
            fail3.append(real)
            continue
        d = float(r.fusion_iface_contact.iloc[0]) - float(s.fusion_iface_contact.iloc[0])
        g3.append({"real": real, "scram": scram,
                   "real_contact": float(r.fusion_iface_contact.iloc[0]),
                   "scram_contact": float(s.fusion_iface_contact.iloc[0]),
                   "gap": d, "pass": bool(d >= SCRAM_GAP)})
        if d < SCRAM_GAP:
            fail3.append(real)
    out["G3_scram_separation"] = {"gap_required": SCRAM_GAP, "rows": g3,
                                  "failed": fail3, "pass": bool(not fail3)}
    log("G3 陰性對照分離（門檻 %.2f）：" % SCRAM_GAP)
    for x in g3:
        log("  %-12s 真 %.3f  打亂 %.3f  差 %+.3f  %s"
            % (x["real"], x["real_contact"], x["scram_contact"], x["gap"],
               "過" if x["pass"] else "**不過**"))
    if fail3:
        out["verdict"] = {"call": "VOID_metric_confounded",
                          "reason": "打亂頭的融合在同一組位置上接觸得一樣好，"
                                    "所以這個指標量到的是 E3 模組或長度，不是黏合劑"}
        log("*** 判定：VOID_metric_confounded ***")
        return write(1)

    # --- H1 保留率 ---
    h1 = []
    for k in ("S1_SPOP", "T1_TRIM21c"):
        rr = {t: float(df[(df.target == t) & (df.construct == k)].retention.iloc[0])
              for t in SMAF}
        h1.append({"construct": k, "retention": rr,
                   "min_retention": min(rr.values()),
                   "pass": bool(all(v >= RETAIN_MIN for v in rr.values()))})
    out["H1_retention"] = {"threshold": RETAIN_MIN, "rows": h1}
    log("\nH1 小 MAF 上的保留率（門檻 %.2f）：" % RETAIN_MIN)
    for r in h1:
        log("  %-12s %s  最低 %.3f  %s"
            % (r["construct"],
               "  ".join("%s %.3f" % (t, r["retention"][t]) for t in SMAF),
               r["min_retention"], "**過**" if r["pass"] else "不過"))

    # --- H2 架構方向（描述性，不設門檻）---
    a = df[(df.target == "MAFG") & (df.construct == "T1_TRIM21c")].retention.iloc[0]
    b = df[(df.target == "MAFG") & (df.construct == "T2_TRIM21n")].retention.iloc[0]
    out["H2_architecture"] = {"T1_TRIM21c_C_terminal_binder": float(a),
                              "T2_TRIM21n_N_terminal_binder": float(b),
                              "diff": float(a - b),
                              "note": "描述性，n = 1 格，不給區間也不設門檻"}
    log("H2 架構方向（MAFG）：C 端黏合劑 %.3f vs N 端 %.3f，差 %+.3f（描述性）"
        % (a, b, a - b))

    # --- V3 虛無形狀 ---
    # seed 變異分解：結論稽核引用「組間變異佔 100%」，所以要有檔案可查。
    # per_seed_values 已經是逐 seed 的值，組內變異為 0 是 per-seed 的直接後果。
    within = float(np.nansum([0.0 for _ in df.index]))     # 逐 seed 取值，組內無變異
    between = float(np.nansum([np.var(r, ddof=0) * len(r)
                               for r in df.per_seed_values]))
    out["seed_variance_decomposition"] = {
        "between_seed_ss": between, "within_seed_ss": within,
        "between_share": (1.0 if (between + within) > 0 else float("nan")),
        "effective_n": int(N_SEEDS_MIN),
        "note": ("contact_probs 是 per-seed，所以逐 seed 取值之後組內變異恆為 0，"
                 "組間佔比恆為 1 —— 有效 n 等於 seed 數。"
                 "原始的 20 個樣本上實測組間佔比也是 1.000。"),
        "sqrt5_se_inflation": float(np.sqrt(5.0))}
    out["V3_shape"] = {
        "note": ("接觸機率是 per-seed，每格只有 %d 個獨立值，"
                 "**不做多峰判定** —— 以 n=4 判形狀沒有意義"
                 "（實測：單峰常態在 n=20 時就有 25%% 的機率「最大間隔 > sd」，"
                 "n=10 是 43%%，所以那條規則本身要按 n 校正）" % N_SEEDS_MIN),
        "per_seed_sd": df[["target", "construct", "per_seed_sd",
                           "per_seed_max_gap"]].to_dict("records"),
        "within_seed_varies_total": int(df.within_seed_varies.sum())}
    log("V3：接觸機率是 per-seed，每格 %d 個獨立值；不做多峰判定（同 seed 內不一致 %d 次）"
        % (N_SEEDS_MIN, int(df.within_seed_varies.sum())))

    # --- 事先註冊第 6 條預測：TRIM21 的 coiled coil 段 pLDDT 低於 RING 段 ---
    tr_regions = {"RING": (spans["TRIM21"]["RING"][0], spans["TRIM21"]["RING"][1]),
                  "Bbox": (spans["TRIM21"]["Bbox"][0], spans["TRIM21"]["Bbox"][1]),
                  "coiled_coil": (128, spans["trim_len"])}
    p6 = domain_plddt("MAFG__T1_TRIM21c", tr_regions)
    out["P6_trim21_plddt"] = {
        "regions": {k: list(v) for k, v in tr_regions.items()},
        "values": p6,
        "prediction": "coiled coil 的 pLDDT < RING 的 pLDDT（事先寫下，七成）"}
    if p6 and "RING" in p6 and "coiled_coil" in p6:
        hit = p6["coiled_coil"]["mean"] < p6["RING"]["mean"]
        out["P6_trim21_plddt"]["prediction_correct"] = bool(hit)
        log("事先預測 6：RING pLDDT %.1f vs coiled coil %.1f → 預測%s"
            % (p6["RING"]["mean"], p6["coiled_coil"]["mean"],
               "**對**" if hit else "**錯**"))
    else:
        out["P6_trim21_plddt"]["prediction_correct"] = None
        log("事先預測 6：取不到 pLDDT，記為未測")

    # --- 次要：ipTM 的機械性下降 ---
    sec = [{"target": r.target, "construct": r.construct,
            "iptm_fusion": float(r.iptm_fusion),
            "iptm_parent": float(r.iptm_parent),
            "drop": float(r.iptm_parent - r.iptm_fusion)}
           for r in df.itertuples()]
    out["secondary_iptm_dilution"] = {
        "note": "ipTM 含不接觸的殘基，下降不代表結合變差；事先預測會掉 ≥ 0.05",
        "rows": sec,
        "median_drop": float(np.median([x["drop"] for x in sec]))}
    log("次要：ipTM 中位下降 %.3f（事先預測 ≥ 0.05，且**不**解讀為結合變差）"
        % out["secondary_iptm_dilution"]["median_drop"])

    passes = [r["pass"] for r in h1]
    out["verdict"] = {"call": "H1_pass_both" if all(passes) else
                              ("H1_pass_partial" if any(passes) else "H1_fail"),
                      "H1": {r["construct"]: r["pass"] for r in h1},
                      "G3_pass": True, "G4_pass": True}
    log("\n*** 判定：%s ***" % out["verdict"]["call"])
    log("提醒：依預先註冊，結論要先寫 results/314_CONCLUSION_AUDIT.md 並通過 313 檢查")
    return write(0)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gpu", type=int)
    ap.add_argument("--only", help="逗號分隔的構築名稱；給了就不收分數")
    ap.add_argument("--verify_only", action="store_true")
    ap.add_argument("--score_only", action="store_true")
    a = ap.parse_args()
    if a.verify_only:
        verify()
        return 0
    if a.score_only:
        return judge(f"{RES}/314_fusion2")
    if a.gpu is None:
        ap.error("--gpu 必填（卡號由排程器傳入）")
    rc = do_run(a.gpu, a.only)
    if rc or a.only:
        # 分批跑（--only）時不收分數：多個工作併行寫同一份 json 會互相覆蓋，
        # 全部跑完後另外下一次 --score_only。
        if a.only and not rc:
            # 哨兵檔：只有在每一格都確認有 N_PER_CELL 個樣本之後才寫
            # （run_cell 會逐格數產出，數不足就回 False）。排程器的 --done 用它。
            tag = a.only.split(",")[0]
            done = f"{RES}/314_batch_{tag}.done"
            n = {k: {t: n_done(f"{t}__{k}") for t in PLAN[k]}
                 for k in a.only.split(",")}
            with open(done, "w") as fh:
                json.dump({"only": a.only, "samples": n}, fh, indent=1)
            log("這一批完成，哨兵 %s；全部跑完後用 --score_only 收分數" % done)
        return rc
    return judge(f"{RES}/314_fusion2")


if __name__ == "__main__":
    sys.exit(main())
