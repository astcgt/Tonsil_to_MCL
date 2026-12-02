#!/usr/bin/env python
"""步驟 342：共摺疊的**幾何**檢查 —— 平行還是反平行、定框對不對、還摺得起來嗎。

規則來自 `results/342_PREREGISTRATION.md`（在跑之前提交，commit ac01e52）。

**只讀形狀，不讀分數。** 不用 `ranking_score`／`iptm`／`pLDDT`／`PAE`，理由是本專案
自己的實測：同一組實測真值上 AF3 的區辨力 0.509 [0.323, 0.691]、Chai-1 0.66 [0.48, 0.82]
（`results/307_benchmark.json`），步驟 301 另外量到兩模型都看不見 4.6 kcal/mol 的
刻意破壞（`VOID_models_blind`）。G6 把這條寫成守門。

方向那把尺逐字沿用步驟 311 的公式與步驟 316 校準過的帶寬 0.20
（`7X5E` 共結晶實測 0.820／0.870 判平行）。

用法：
    env/protdes/bin/python -I scripts/342_cofold_geometry.py --stage all
分段（供排程器切）：
    ... --stage af3 ／ --stage chai ／ --stage score
"""
# preflight-env: env/protdes
import argparse
import glob
import importlib.util as _u
import json
import os
import re
import subprocess
import sys

import numpy as np
import pandas as pd

BASE = "/raid/jupyter-alz.ee09/Tonsil_to_MCL"
RES = f"{BASE}/results"

AF3_PY = f"{BASE}/tools/af3env/bin/python"
AF3_RUN = f"{BASE}/tools/alphafold3/run_alphafold.py"
AF3_MODEL = f"{BASE}/models/alphafold3"
# cuda-compat-12-3 的 userspace libcuda（核心驅動 525 太舊）。
# **不要**換成 12-6：會丟 CUDA_ERROR_SYSTEM_DRIVER_MISMATCH。
AF3_COMPAT = f"{BASE}/tools/cuda_compat123/usr/local/cuda-12.3/compat"
AF3_WORK = "/var/tmp/af3_342"
CHAI_WORK = "/var/tmp/chai_342"
CRYSTAL = f"{BASE}/data/structures/7x5e.pdb"
# 7X5E 的兩套獨立異二聚體（MAFG = A/E、NRF2 = B/F），沿用步驟 316 的對應
CRYSTAL_PAIRS = [("A", "B"), ("E", "F")]

TARGETS = ["MAFG", "MAFK", "MAFF"]
SCAFFOLD = "NFE2L2"
NAT = "NAT_NFE2L2"
NEG = "CTRLNEG_scram"
BINDER_ALAYERS = {NAT: None, "D_4ASN": "NNVNLN", "D_1ASN": "IIVNLL", NEG: None}
BINDER_ORDER = [NAT, "D_4ASN", "D_1ASN", NEG]
SCRAM_SEED = 0

# 預先註冊第「資料與構築」節逐字寫下的序列。**當成已知答案來核對**，
# 不是當成資料來源 —— 序列由同一套規則現場推導，推導結果必須與這張表相同。
PREREG_SEQS = {
    NAT: "NIVELEQDLDHLKDEKEKLLKEKGENDKSLHLLKKQLSTL",
    "D_4ASN": "NNVELEQDNDHLKDEVEKLLKENGENDKSLHLLKKQNSTL",
    "D_1ASN": "NIVELEQDIDHLKDEVEKLLKENGENDKSLHLLKKQLSTL",
}

SEEDS = [1, 2, 3, 4]
SAMPLES_PER_SEED = 5
N_MIN = 20                      # G5
BAND = 0.20                     # 方向：|cos| ≤ BAND 判 unclear（316 校準值）
# 定框：最近標的 CA 的距離上限（Å）。
# **預先註冊寫 12.0，實作時改成 8.0**，理由是跑任何主結果之前在共結晶上量到的事實：
# 12 Å 會把**完全暴露的 f 層**也掃進來並給它 1.00（把 binder 取樣位置往前移 2 個殘基
# ——  a−2 就是 f —— 兩套複本都還是 1.000），也就是 12 Å 版**沒有解析度**。
# 改 8.0 之後 f 層得到「無資料」（分母 0）而不是一個漂亮的數字。
# 這個修正記在輸出的 `register_cutoff_amendment`、結論稽核與誠實清單，
# 預先註冊本身不改（它是記錄）。
CONTACT_CUT = 8.0
HELIX_LO, HELIX_HI = 5.0, 7.0   # 螺旋：d(CA_i, CA_i+4) 的區間（Å）
REGISTER_CHANCE = 6.0 / 40.0    # 定框的機會水準 = 標的 40 位裡 6 個 a 位
G2_MIN_GAP = 0.15               # 陰性對照要比天然低這麼多
G3_MIN_REGISTER = 0.50          # 天然的定框已知答案
G4_MIN_HELIX = 0.80             # 天然的螺旋已知答案
V7_ORIENT_SCALE = 1.753         # 316 實測：天然 +0.784 對 90 殘基設計 −0.969
V7_REGISTER_SCALE = 0.85        # 310 實測：既有設計 0% a–a′，天然定框應接近 1.0
V7_FRACTION = 0.10
HELIX_MIN_CONTRAST = 0.10       # 天然 vs 亂序的螺旋差距，低於此判該讀數無檢定力

# G6：判定函式只准看到這些欄位
GEOM_FIELDS = ("cos_orientation", "aa_register_fraction", "helix_fraction_binder")
FORBIDDEN = re.compile(r"ranking_score|iptm|\bptm\b|plddt|\bpae\b|confidence", re.I)


def _load(name, path):
    sp = _u.spec_from_file_location(name, path)
    m = _u.module_from_spec(sp)
    m.__dict__["__name__"] = name
    sp.loader.exec_module(m)
    return m


M341 = _load("_m341", f"{BASE}/scripts/341_stability_term.py")
M309, M307 = M341.M309, M341.M307
M306 = _load("_m306", f"{BASE}/scripts/306_gate_validator.py")


def log(*a):
    print("[342]", *a, flush=True)


# ------------------------------------------------------------------ 序列

def build_sequences():
    """用與 338／341 完全相同的規則現場推導，再與預先註冊的表核對。"""
    win, fr = {}, {}
    for g in TARGETS + [SCAFFOLD]:
        w, _why = M307.zipper_window(g)
        if not w:
            raise SystemExit("取不到 %s 的 zipper 視窗" % g)
        win[g] = w
        fr[g] = M309.best_frame(w)[0]
    apos = M309.positions(win[SCAFFOLD], fr[SCAFFOLD], "a")
    binders = {NAT: win[SCAFFOLD]}
    for name, combo in BINDER_ALAYERS.items():
        if combo is None:
            continue
        s = list(win[SCAFFOLD])
        for i, x in zip(apos, combo):
            s[i] = x
        binders[name] = "".join(s)
    rng = np.random.default_rng(SCRAM_SEED)
    arr = np.frombuffer(binders["D_1ASN"].encode(), dtype="S1")
    binders[NEG] = "".join(x.decode() for x in rng.permutation(arr))
    mismatch = {k: (binders[k], v) for k, v in PREREG_SEQS.items()
                if binders.get(k) != v}
    return binders, win, fr, apos, mismatch


def cell_name(target, binder):
    return "%s__%s" % (target, binder)


# ------------------------------------------------------------------ cif 解析

def ca_by_chain(cif):
    """回傳 {鏈: {殘基序號: xyz}}，**用欄名解析**不數欄位。

    AF3 與 Chai-1 的 `_atom_site` 欄序不同（AF3 18 欄、Chai 19 欄，
    label_asym_id 位置也不同）。步驟 311 第一版就是數錯欄位、整批回 NaN。
    """
    cols, out, in_loop = [], {}, False
    with open(cif, encoding="utf-8") as fh:
        for ln in fh:
            if ln.startswith("_atom_site."):
                cols.append(ln.strip().split(".", 1)[1])
                in_loop = True
                continue
            if in_loop and (ln.startswith("ATOM") or ln.startswith("HETATM")):
                f = ln.split()
                if len(f) != len(cols):
                    continue
                d = dict(zip(cols, f))
                if d.get("label_atom_id") != "CA":
                    continue
                ch = d.get("label_asym_id")
                try:
                    num = int(d["label_seq_id"])
                    xyz = np.array([float(d["Cartn_x"]), float(d["Cartn_y"]),
                                    float(d["Cartn_z"])])
                except (KeyError, ValueError):
                    continue
                out.setdefault(ch, {})[num] = xyz
            elif in_loop and ln.strip() in ("#", "") and out:
                break
    return out


def _chain_pair(ca, n_target, n_binder):
    """哪條鏈是標的、哪條是 binder。長度相同（都 40），所以靠鏈名順序：
    兩個模型的輸入都是「第一條 = 標的、第二條 = binder」。"""
    ks = sorted(ca, key=lambda c: (len(ca[c]) < 10, c))
    ks = [c for c in ks if len(ca[c]) >= 10]
    if len(ks) < 2:
        return None, None
    return ks[0], ks[1]


def readouts(cif, tgt_apos_1b, bnd_apos_1b, n_res):
    """三個幾何讀數。回傳 dict 或 None。"""
    ca = ca_by_chain(cif)
    tc, bc = _chain_pair(ca, n_res, n_res)
    if tc is None:
        return None
    T, B = ca[tc], ca[bc]

    # 1. 方向（311 的公式）
    tn, tx = min(T), max(T)
    bn, bx = min(B), max(B)
    va, vb = T[tx] - T[tn], B[bx] - B[bn]
    na, nb = np.linalg.norm(va), np.linalg.norm(vb)
    cos = float(np.dot(va, vb) / (na * nb)) if na and nb else None

    # 2. 定框：binder 的 a 位，最近的標的 CA 是不是也在 a 位上
    hit = tot = 0
    tnums = sorted(T)
    tarr = np.stack([T[k] for k in tnums])
    for p in bnd_apos_1b:
        if p not in B:
            continue
        d = np.linalg.norm(tarr - B[p], axis=1)
        j = int(np.argmin(d))
        if d[j] > CONTACT_CUT:
            continue
        tot += 1
        if tnums[j] in tgt_apos_1b:
            hit += 1
    reg = (hit / tot) if tot else None

    # 3. 螺旋：binder 的 d(CA_i, CA_i+4)
    ok = n = 0
    for i in sorted(B):
        if i + 4 in B:
            n += 1
            if HELIX_LO <= float(np.linalg.norm(B[i + 4] - B[i])) <= HELIX_HI:
                ok += 1
    hel = (ok / n) if n else None

    return {"cos_orientation": cos, "aa_register_fraction": reg,
            "helix_fraction_binder": hel, "register_denominator": tot,
            "n_ca_target": len(T), "n_ca_binder": len(B)}


AA3 = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
       "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
       "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
       "TYR": "Y", "VAL": "V"}


def _crystal_ca():
    ca = {}
    with open(CRYSTAL, encoding="utf-8") as fh:
        for ln in fh:
            if not ln.startswith("ATOM") or ln[12:16].strip() != "CA":
                continue
            res = ln[17:20].strip()
            if res not in AA3:
                continue
            ca.setdefault(ln[21], {})[int(ln[22:26])] = (
                AA3[res], np.array([float(ln[30:38]), float(ln[38:46]),
                                    float(ln[46:54])]))
    return ca


def crystal_register_control(win, fr, shift=0):
    """**跑任何模型之前**：把定框這個讀數套到 7X5E 共結晶上。

    這是在實作時補上的（預先註冊 V4 把定框的可達性寫成「跑之前不確定」）。
    補的位置是**對照**，不是結果 —— 查對照不算偷看答案，而且它把這個讀數
    從「沒有外部校準」變成「有」，與步驟 316 對方向那把尺做的事相同。
    """
    try:
        ca = _crystal_ca()
    except OSError as e:
        return {"status": "讀不到 %s：%s" % (CRYSTAL, e), "pass": False}
    rows = []
    for tch, bch in CRYSTAL_PAIRS:
        if tch not in ca or bch not in ca:
            continue

        def locate(chain, window):
            nums = sorted(ca[chain])
            seq = "".join(ca[chain][n][0] for n in nums)
            i = seq.find(window)
            if i < 0:
                i = seq.find(window[:12])     # 晶體末端可能有缺口
            return nums[i:i + len(window)] if i >= 0 else None

        tn = locate(tch, win["MAFG"])
        bn = locate(bch, win[SCAFFOLD])
        if not tn or not bn:
            rows.append({"copy": "%s-%s" % (tch, bch),
                         "status": "序列對不上晶體"})
            continue
        tap = {tn[i] for i in M309.positions(win["MAFG"], fr["MAFG"], "a")
               if i < len(tn)}
        bap = [bn[i + shift]
               for i in M309.positions(win[SCAFFOLD], fr[SCAFFOLD], "a")
               if 0 <= i + shift < len(bn)]
        tarr = np.stack([ca[tch][k][1] for k in tn])
        hit = tot = 0
        pairs = []
        for pos in bap:
            d = np.linalg.norm(tarr - ca[bch][pos][1], axis=1)
            j = int(np.argmin(d))
            if d[j] > CONTACT_CUT:
                continue
            tot += 1
            on_a = tn[j] in tap
            hit += int(on_a)
            pairs.append({"binder_res": int(pos),
                          "binder_aa": ca[bch][pos][0],
                          "nearest_target_res": int(tn[j]),
                          "target_aa": ca[tch][tn[j]][0],
                          "distance_A": round(float(d[j]), 2),
                          "on_target_a_layer": bool(on_a)})
        rows.append({"copy": "%s-%s" % (tch, bch), "n_scored": tot,
                     "n_on_a_layer": hit,
                     "aa_register_fraction": (hit / tot) if tot else None,
                     "pairs": pairs})
    vals = [r["aa_register_fraction"] for r in rows
            if r.get("aa_register_fraction") is not None]
    return {"source": "data/structures/7x5e.pdb（NRF2–MafG 共結晶，兩套獨立複本）",
            "added_at_implementation": True,
            "why": ("預先註冊 V4 把定框的可達性寫成「跑之前不確定」。"
                    "這一段把它測掉，並讓這個讀數有外部校準（與 316 對方向做的事相同）。"),
            "rows": rows, "min_required": G3_MIN_REGISTER,
            "min_seen": (min(vals) if vals else None),
            "pass": bool(vals and min(vals) >= G3_MIN_REGISTER)}


# ------------------------------------------------------------------ 跑模型

def af3_input(name, tgt_seq, bnd_seq):
    os.makedirs(f"{AF3_WORK}/in", exist_ok=True)
    j = {"name": name, "modelSeeds": SEEDS,
         "sequences": [
             {"protein": {"id": "A", "sequence": tgt_seq,
                          "unpairedMsa": "", "pairedMsa": "", "templates": []}},
             {"protein": {"id": "B", "sequence": bnd_seq,
                          "unpairedMsa": "", "pairedMsa": "", "templates": []}}],
         "dialect": "alphafold3", "version": 4}
    p = f"{AF3_WORK}/in/{name}.json"
    json.dump(j, open(p, "w", encoding="utf-8"), indent=1)
    return p


def af3_cifs(name):
    return sorted(glob.glob(f"{AF3_WORK}/out/{name}/**/seed-*_sample-*/*_model.cif",
                            recursive=True))


def run_af3(binders, win):
    done, fail = [], []
    for t in TARGETS:
        for b in BINDER_ORDER:
            nm = cell_name(t, b)
            if len(af3_cifs(nm)) >= N_MIN:
                log("AF3 %s 已有 %d 個樣本，跳過" % (nm, len(af3_cifs(nm))))
                done.append(nm)
                continue
            p = af3_input(nm, win[t], binders[b])
            od = f"{AF3_WORK}/out/{nm}"
            os.makedirs(od, exist_ok=True)
            env = dict(os.environ)
            env["LD_LIBRARY_PATH"] = AF3_COMPAT
            env["XLA_PYTHON_CLIENT_PREALLOCATE"] = "false"
            # **不設 CUDA_VISIBLE_DEVICES**：排程器只給一張卡，工作裡就是 device 0。
            lg = f"{RES}/342_af3_{nm}.log"
            with open(lg, "w", encoding="utf-8") as fh:
                rc = subprocess.call(
                    [AF3_PY, AF3_RUN, "--json_path=%s" % p, "--output_dir=%s" % od,
                     "--model_dir=%s" % AF3_MODEL,
                     "--run_data_pipeline=false", "--run_inference=true"],
                    env=env, stdout=fh, stderr=subprocess.STDOUT)
            got = len(af3_cifs(nm))
            # **沈默不等於成功**：rc=0 也要數輸出。
            if rc != 0 or got < N_MIN:
                log("AF3 %s **失敗** rc=%d、樣本 %d/%d，見 %s"
                    % (nm, rc, got, N_MIN, lg))
                fail.append({"cell": nm, "rc": rc, "n": got, "log": lg})
            else:
                log("AF3 %s 完成（%d 樣本）" % (nm, got))
                done.append(nm)
    return done, fail


def chai_cifs(name):
    return sorted(glob.glob(f"{CHAI_WORK}/{name}/seed-*/pred.model_idx_*.cif"))


def run_chai(binders, win):
    from pathlib import Path
    import torch
    from chai_lab.chai1 import run_inference
    done, fail = [], []
    for t in TARGETS:
        for b in BINDER_ORDER:
            nm = cell_name(t, b)
            if len(chai_cifs(nm)) >= N_MIN:
                log("Chai %s 已有 %d 個樣本，跳過" % (nm, len(chai_cifs(nm))))
                done.append(nm)
                continue
            for s in SEEDS:
                od = Path(f"{CHAI_WORK}/{nm}/seed-{s}")
                if len(glob.glob(str(od / "pred.model_idx_*.cif"))) >= SAMPLES_PER_SEED:
                    continue
                od.mkdir(parents=True, exist_ok=True)
                fa = Path(f"{CHAI_WORK}/{nm}/seed-{s}.fasta")
                fa.write_text(">protein|name=A\n%s\n>protein|name=B\n%s\n"
                              % (win[t], binders[b]))
                try:
                    run_inference(fasta_file=fa, output_dir=od,
                                  num_trunk_recycles=3, num_diffn_timesteps=200,
                                  num_diffn_samples=SAMPLES_PER_SEED, seed=s,
                                  use_esm_embeddings=True, use_msa_server=False,
                                  device="cuda:0", low_memory=True)
                except Exception as e:                       # noqa: BLE001
                    log("Chai %s seed %d 失敗：%s %s"
                        % (nm, s, type(e).__name__, str(e)[:200]))
                torch.cuda.empty_cache()
            got = len(chai_cifs(nm))
            if got < N_MIN:
                log("Chai %s **樣本不足** %d/%d" % (nm, got, N_MIN))
                fail.append({"cell": nm, "n": got})
            else:
                log("Chai %s 完成（%d 樣本）" % (nm, got))
                done.append(nm)
    return done, fail


# ------------------------------------------------------------------ 判定

def call_orientation(cos_median):
    if cos_median is None or not np.isfinite(cos_median):
        return "no_data"
    if cos_median > BAND:
        return "parallel"
    if cos_median < -BAND:
        return "antiparallel"
    return "unclear"


def decide(geom):
    """**G6：這個函式只准看到幾何欄位。** 多一個分數欄位就判作廢。"""
    bad = sorted(k for k in geom if k not in GEOM_FIELDS or FORBIDDEN.search(k))
    if bad:
        return {"call": "VOID_confidence_score_leaked", "offending_fields": bad}
    return {"call": call_orientation(geom.get("cos_orientation")),
            "fields_read": sorted(geom)}


def summarise(rows, model):
    out = []
    for t in TARGETS:
        for b in BINDER_ORDER:
            d = rows[(rows.target == t) & (rows.binder == b)]
            rec = {"model": model, "target": t, "binder": b,
                   "n_samples": int(len(d))}
            for f in GEOM_FIELDS:
                v = pd.to_numeric(d[f], errors="coerce").dropna().values
                rec["%s_median" % f] = float(np.median(v)) if len(v) else None
                rec["%s_n" % f] = int(len(v))
                if f == "cos_orientation" and len(v):
                    shp = M306.shape(v)
                    rec.update({
                        "cos_sd": float(v.std(ddof=1)) if len(v) > 1 else 0.0,
                        "cos_shape_verdict": shp["shape_verdict"],
                        "cos_max_gap": shp["max_gap"],
                        "cos_main_sd": shp["main_sd"],
                        "cos_gap_crit_95": shp["gap_crit_95"],
                        "cos_multimodal": shp["shape_verdict"] == "是",
                        "n_parallel": int((v > BAND).sum()),
                        "n_antiparallel": int((v < -BAND).sum()),
                        "n_unclear": int((np.abs(v) <= BAND).sum())})
            geom = {f: rec["%s_median" % f] for f in GEOM_FIELDS}
            rec["orientation_call"] = decide(geom)["call"]
            rec["fields_the_verdict_read"] = sorted(geom)
            out.append(rec)
    return pd.DataFrame(out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", default="all",
                    choices=["af3", "chai", "score", "all"])
    ap.add_argument("--outstem", default=f"{RES}/342_cofold_geometry")
    ap.add_argument("--inject-score-field", action="store_true",
                    help="僅供 scripts/342_gatetest.py 使用：對判定函式餵一個分數欄位")
    ap.add_argument("--force-helix-contrast", type=float, default=None,
                    help="僅供 scripts/342_gatetest.py 使用")
    ap.add_argument("--shift-register-by", type=int, default=0,
                    help="僅供 scripts/342_gatetest.py 使用：把**定框讀數**用的"
                         "binder a 位整體位移這麼多殘基（序列不動）——"
                         "這正是「定框算錯」那一類實作錯誤")
    a_ = ap.parse_args()

    binders, win, fr, apos, mismatch = build_sequences()
    out = {
        "prereg": "results/342_PREREGISTRATION.md",
        "prereg_commit": "ac01e52",
        "reads_only_geometry": True,
        "why_no_confidence_scores": (
            "本專案實測：同一組實測真值上 AF3 的 AUC 0.509 [0.323, 0.691]、"
            "Chai-1 0.66 [0.48, 0.82]（results/307_benchmark.json），兩者都不區辨；"
            "步驟 301 另外量到兩模型都看不見 4.6 kcal/mol 的刻意破壞。"
            "文獻同向：Mitic et al., Protein Science 2025（PMC12723748）。"),
        "orientation_ruler": (
            "步驟 311 的公式（兩鏈首尾 CA 的 N→C 向量夾角餘弦），"
            "帶寬 0.20 由步驟 316 用 7X5E 共結晶校準（實測 0.820／0.870 判平行）"),
        "binder_sequences": binders,
        "target_windows": {t: win[t] for t in TARGETS},
        "scaffold_a_positions_0based": [int(i) for i in apos],
        "scramble_seed": SCRAM_SEED,
        "sequence_crosscheck_vs_prereg": {
            "all_match": not mismatch,
            "mismatches": {k: {"derived": v[0], "prereg": v[1]}
                           for k, v in mismatch.items()}},
    }

    def write(rc):
        json.dump(out, open(f"{a_.outstem}.json", "w", encoding="utf-8"), indent=2,
                  ensure_ascii=False, default=str)
        log("輸出：%s.json" % a_.outstem)
        return rc

    if mismatch:
        out["verdict"] = {"call": "VOID_sequence_mismatch_vs_prereg",
                          "reason": "現場推導的序列與預先註冊寫下的不同，不跑任何運算"}
        log("*** 判定：VOID_sequence_mismatch_vs_prereg ***")
        return write(1)
    log("序列與預先註冊逐字相同（%d 條 binder、%d 個標的）"
        % (len(binders), len(TARGETS)))

    # ---------------- G0：定框讀數的外部校準（跑任何模型之前）----------------
    out["register_cutoff_amendment"] = {
        "prereg_value_A": 12.0, "used_value_A": CONTACT_CUT,
        "amended_before_any_main_result": True,
        "evidence": ("12 Å 版在共結晶上對**完全暴露的 f 層**（binder 取樣位置 a−2）"
                     "兩套複本都給 1.000 —— 沒有解析度。8 Å 版對同一個位移回報"
                     "「無資料」（分母 0），這才是正確行為。"),
        "where_recorded": ["results/342_cofold_geometry.json",
                           "results/342_CONCLUSION_AUDIT.md",
                           "REPORT_v3.md 第六節"]}
    # 讀數的解析度：把 binder 的取樣位置前後位移，看晶體對照掉多少。
    out["register_resolution_scan"] = {
        str(sh): crystal_register_control(win, fr, shift=sh)
        for sh in (-3, -2, -1, 0, 1, 2, 3)}
    out["register_resolution_scan"]["reading"] = (
        "這把尺解析得出 +1 以上與 ±2 以上的定框錯誤，但**對 −1 是盲的**："
        "a−1 就是 g 層，而 g 層本來就緊貼核心（g↔e′ 靜電就是這麼來的），"
        "所以它與 a 層的最近鄰相同是物理事實，不是程式錯誤。"
        "**後果**：定框結論只能說「不是差 2 個以上的大錯」，"
        "不能說「正好是 a 對 a′ 而不是 g 對 a′」。")
    out["G0_crystal_register_control"] = crystal_register_control(
        win, fr, shift=a_.shift_register_by)
    if a_.shift_register_by:
        out["G0_crystal_register_control"]["register_shift_applied"] = \
            int(a_.shift_register_by)
    g0 = out["G0_crystal_register_control"]
    log("G0 晶體定框對照：%s（要 ≥ %.2f）→ %s"
        % ("、".join("%s %s" % (r.get("copy"),
                               ("%.3f" % r["aa_register_fraction"])
                               if r.get("aa_register_fraction") is not None
                               else r.get("status", "無"))
                     for r in g0.get("rows", [])),
           G3_MIN_REGISTER, "過" if g0["pass"] else "**不過**"))
    if not g0["pass"]:
        out["verdict"] = {
            "call": "VOID_register_readout_invalid",
            "reason": ("定框這個讀數在已知答案（NRF2–MafG 共結晶）上就達不到門檻，"
                       "所以它不是一把有效的尺 —— 不跑模型，也不產生定框結論")}
        log("*** 判定：VOID_register_readout_invalid（在跑模型之前擋下）***")
        return write(1)

    if a_.stage in ("af3", "all"):
        d, f = run_af3(binders, win)
        out["af3_run"] = {"done": d, "failed": f}
        if f:
            log("AF3 有 %d 格失敗" % len(f))
    if a_.stage in ("chai", "all"):
        d, f = run_chai(binders, win)
        out["chai_run"] = {"done": d, "failed": f}
        if f:
            log("Chai 有 %d 格失敗" % len(f))
    if a_.stage not in ("score", "all"):
        return write(0)

    # ---------------- 收幾何 ----------------
    tgt_apos = {t: set(i + 1 for i in M309.positions(win[t], fr[t], "a"))
                for t in TARGETS}
    bnd_apos = [int(i) + 1 + a_.shift_register_by for i in apos]
    rows = []
    for model, lister in (("AF3", af3_cifs), ("Chai-1", chai_cifs)):
        for t in TARGETS:
            for b in BINDER_ORDER:
                nm = cell_name(t, b)
                for cif in lister(nm):
                    r = readouts(cif, tgt_apos[t], bnd_apos, len(win[t]))
                    if r is None:
                        continue
                    r.update({"model": model, "target": t, "binder": b,
                              "cell": nm, "cif": os.path.relpath(cif, "/var/tmp")})
                    rows.append(r)
    if not rows:
        out["verdict"] = {"call": "VOID_no_structures",
                          "reason": "沒有任何可解析的結構檔"}
        log("*** 判定：VOID_no_structures ***")
        return write(1)
    df = pd.DataFrame(rows)
    df.to_csv(f"{a_.outstem}.csv", index=False)
    summ = pd.concat([summarise(df[df.model == m], m)
                      for m in df.model.unique()], ignore_index=True)
    out["per_cell"] = json.loads(summ.to_json(orient="records"))
    out["n_samples_parsed"] = int(len(df))
    log("解析 %d 個結構樣本、%d 格" % (len(df), len(summ)))

    def cell(model, t, b, key):
        s = summ[(summ.model == model) & (summ.target == t) & (summ.binder == b)]
        return (s[key].iloc[0] if len(s) and key in s else None)

    # ---------------- G5 覆蓋 ----------------
    short = [{"model": r.model, "cell": "%s__%s" % (r.target, r.binder),
              "n": int(r.n_samples)}
             for r in summ.itertuples() if r.n_samples < N_MIN]
    out["G5_coverage"] = {"n_min": N_MIN, "n_cells": int(len(summ)),
                          "cells_short": short, "pass": bool(not short)}
    log("G5 覆蓋：%d 格，樣本不足的 %d 格 → %s"
        % (len(summ), len(short), "過" if out["G5_coverage"]["pass"] else "**不過**"))

    # ---------------- G6 不得讀分數 ----------------
    probe = {f: 0.5 for f in GEOM_FIELDS}
    if a_.inject_score_field:
        probe["iptm"] = 0.9
    g6 = decide(probe)
    out["G6_no_confidence_fields"] = {
        "fields_allowed": list(GEOM_FIELDS),
        "fields_the_verdict_read": g6.get("fields_read", []),
        "probe_call": g6["call"],
        "offending_fields": g6.get("offending_fields", []),
        "parsed_columns": sorted(df.columns),
        "forbidden_in_parsed_columns": sorted(
            c for c in df.columns if FORBIDDEN.search(c)),
        "pass": bool(g6["call"] != "VOID_confidence_score_leaked"
                     and not any(FORBIDDEN.search(c) for c in df.columns))}
    log("G6 判定讀到的欄位 %s → %s"
        % (g6.get("fields_read", g6.get("offending_fields")),
           "過" if out["G6_no_confidence_fields"]["pass"] else "**不過**"))
    if not out["G6_no_confidence_fields"]["pass"]:
        out["verdict"] = {"call": "VOID_confidence_score_leaked",
                          "reason": "判定函式拿到了信心分數欄位，依註冊整步作廢"}
        log("*** 判定：VOID_confidence_score_leaked ***")
        return write(1)

    # ---------------- G1 方向的已知答案 ----------------
    g1 = {}
    for model in summ.model.unique():
        v = cell(model, "MAFG", NAT, "cos_orientation_median")
        g1[model] = {"cos_median": v, "call": call_orientation(v),
                     "band": BAND, "pass": bool(v is not None and v > BAND)}
        log("G1 %s：天然 NFE2L2×MAFG cos 中位 %s → %s %s"
            % (model, "%.4f" % v if v is not None else "無",
               g1[model]["call"], "過" if g1[model]["pass"] else "**不過**"))
    g1["reference_316_af3"] = 0.7842065673985473
    g1["reference_7X5E_crystal"] = [0.819843708700957, 0.8699661788747179]
    g1["pass"] = bool(all(g1[m]["pass"] for m in summ.model.unique()))
    out["G1_orientation_known_answer"] = g1

    # ---------------- G3／G4 定框與螺旋的已知答案 ----------------
    g3, g4 = {}, {}
    for model in summ.model.unique():
        r = cell(model, "MAFG", NAT, "aa_register_fraction_median")
        g3[model] = {"median": r, "min_required": G3_MIN_REGISTER,
                     "chance_level": REGISTER_CHANCE,
                     "pass": bool(r is not None and r >= G3_MIN_REGISTER)}
        hs = [cell(model, t, NAT, "helix_fraction_binder_median") for t in TARGETS]
        hs = [x for x in hs if x is not None]
        h = float(np.median(hs)) if hs else None
        g4[model] = {"median": h, "min_required": G4_MIN_HELIX,
                     "pass": bool(h is not None and h >= G4_MIN_HELIX)}
        log("G3 %s 天然定框中位 %s（要 ≥ %.2f，機會水準 %.2f）→ %s"
            % (model, "%.3f" % r if r is not None else "無", G3_MIN_REGISTER,
               REGISTER_CHANCE, "過" if g3[model]["pass"] else "**不過**"))
        log("G4 %s 天然螺旋中位 %s（要 ≥ %.2f）→ %s"
            % (model, "%.3f" % h if h is not None else "無", G4_MIN_HELIX,
               "過" if g4[model]["pass"] else "**不過**"))
    g3["pass"] = bool(all(g3[m]["pass"] for m in summ.model.unique()))
    g4["pass"] = bool(all(g4[m]["pass"] for m in summ.model.unique()))
    out["G3_register_known_answer"] = g3
    out["G4_helix_known_answer"] = g4

    # ---------------- G2 陰性對照（掛在定框，不掛在方向）----------------
    g2 = {}
    for model in summ.model.unique():
        nat = cell(model, "MAFG", NAT, "aa_register_fraction_median")
        neg = cell(model, "MAFG", NEG, "aa_register_fraction_median")
        gap = (nat - neg) if (nat is not None and neg is not None) else None
        g2[model] = {"natural": nat, "scrambled": neg, "gap": gap,
                     "min_gap": G2_MIN_GAP,
                     "pass": bool(gap is not None and gap >= G2_MIN_GAP)}
        log("G2 %s 定框 天然 %s − 亂序 %s = %s（要 ≥ %.2f）→ %s"
            % (model, "%.3f" % nat if nat is not None else "無",
               "%.3f" % neg if neg is not None else "無",
               "%.3f" % gap if gap is not None else "無", G2_MIN_GAP,
               "過" if g2[model]["pass"] else "**不過**"))
    g2["pass"] = bool(all(g2[m]["pass"] for m in summ.model.unique()))
    g2["why_not_on_orientation"] = (
        "步驟 316 已量到亂序序列在**方向**上 cos 中位 0.808、19/20 判平行 —— "
        "方向這個讀數對「序列有沒有意義」是盲的，所以把陰性對照掛在方向上"
        "等於「對照沒有訊號可降」。預先註冊 V2 已先寫明這一點。")
    out["G2_negative_control_on_register"] = g2

    # ---------------- G7 兩個模型不得合併 ----------------
    models = sorted(summ.model.unique())
    agree, disagree = [], []
    if len(models) >= 2:
        for t in TARGETS:
            for b in BINDER_ORDER:
                c = [cell(m, t, b, "orientation_call") for m in models]
                (agree if len(set(c)) == 1 else disagree).append(
                    {"cell": "%s__%s" % (t, b),
                     "calls": dict(zip(models, c))})
    out["G7_models_reported_separately"] = {
        "models": models, "n_agree": len(agree), "n_disagree": len(disagree),
        "disagreeing_cells": disagree,
        "rule": ("不取多數。不一致的格不產生方向結論，"
                 "「不一致」本身當成結果報出來。")}
    log("G7 兩模型方向判定：一致 %d 格、不一致 %d 格" % (len(agree), len(disagree)))

    # ---------------- V7 尺度 ----------------
    v7 = {}
    for model in models:
        nat = cell(model, "MAFG", NAT, "cos_orientation_median")
        spread = []
        for b in ("D_4ASN", "D_1ASN"):
            v = cell(model, "MAFG", b, "cos_orientation_median")
            if nat is not None and v is not None:
                spread.append(abs(nat - v))
        v7[model] = {
            "orientation_effect_vs_natural": (max(spread) if spread else None),
            "orientation_known_scale": V7_ORIENT_SCALE,
            "orientation_ratio": ((max(spread) / V7_ORIENT_SCALE)
                                  if spread else None),
            "register_known_scale": V7_REGISTER_SCALE,
            "v7_fraction": V7_FRACTION}
    out["V7_scale"] = v7

    # 螺旋讀數的檢定力：天然 vs 亂序的對比
    hp = {}
    for model in models:
        a = cell(model, "MAFG", NAT, "helix_fraction_binder_median")
        b = cell(model, "MAFG", NEG, "helix_fraction_binder_median")
        c = (abs(a - b) if (a is not None and b is not None) else None)
        if a_.force_helix_contrast is not None:
            c = float(a_.force_helix_contrast)
        hp[model] = {"natural": a, "scrambled": b, "contrast": c,
                     "min_contrast": HELIX_MIN_CONTRAST,
                     "powered": bool(c is not None and c >= HELIX_MIN_CONTRAST)}
        log("螺旋讀數檢定力 %s：天然 %s 對亂序 %s，對比 %s（要 ≥ %.2f）→ %s"
            % (model, "%.3f" % a if a is not None else "無",
               "%.3f" % b if b is not None else "無",
               "%.3f" % c if c is not None else "無", HELIX_MIN_CONTRAST,
               "有檢定力" if hp[model]["powered"] else "**無檢定力**"))
    out["helix_readout_power"] = hp

    # ---------------- 判定 ----------------
    if not out["G5_coverage"]["pass"]:
        out["verdict"] = {"call": "VOID_insufficient_samples",
                          "cells_short": short}
    elif not g1["pass"]:
        out["verdict"] = {
            "call": "VOID_orientation_ruler_or_model_invalid",
            "reason": "天然 NFE2L2×MAFG 沒有判平行，而 bZIP 拉鍊必然平行；"
                      "本步驟不產生任何方向結論"}
    else:
        orient = {m: {"%s__%s" % (t, b): cell(m, t, b, "orientation_call")
                      for t in TARGETS for b in BINDER_ORDER} for m in models}
        reg_ok = g3["pass"] and g2["pass"]
        out["verdict"] = {
            "call": "cofold_geometry_measured",
            "orientation_by_model": orient,
            "register_conclusions_allowed": bool(reg_ok),
            "register_blocked_because": (
                None if reg_ok else
                ("天然定框沒過已知答案（G3）" if not g3["pass"]
                 else "亂序對照與天然在定框上分不開（G2）")),
            "helix_conclusions_allowed": {m: hp[m]["powered"] for m in models},
            "cannot_claim": [
                "不可以讀成親和力、Kd 或 ΔG —— 本步驟只有形狀。",
                "不可以說任何設計「會結合」或「有選擇性」：沒有量結合，也沒有比較標的。",
                "不可以用模型的信心分數支持任何結論（G6 強制，判定只讀三個幾何欄位）。",
                "不可以把「判平行」讀成「這條分子可用」—— 平行只是那把能量尺適用的前提；"
                "亂序對照預期也判平行。",
                "不可以用本步驟推翻或復活既有 17 條 90 殘基候選的任何判定"
                "（不同的分子類別，預先註冊 V5）。",
                "不可以把 helix_fraction_binder 讀成「這條肽在溶液裡是螺旋」——"
                "它是模型座標的幾何統計，不是圓二色或 NMR。",
                "不可以把兩個模型一致讀成「所以是對的」：它們共享訓練資料與歸納偏誤。",
                "不可以因為看到螺旋就說 4-Asn 那條沒問題：模型傾向把任何序列折成理想螺旋"
                "（Mitic 2025 的批評內容）。",
            ]}
    log("\n*** 判定：%s ***" % out["verdict"]["call"])
    return write(0)


if __name__ == "__main__":
    sys.exit(main())
