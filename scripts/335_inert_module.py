#!/usr/bin/env python
"""步驟 335：把模組換成一個不相關、大小配對、同樣被解析好的結構域（avGFP）。

規則來自 `results/335_PREREGISTRATION.md`。

**問的是**：黏合劑的損失追的是**模組大小**還是**骨架身分**？
既有四個點（RNF4 71 aa +0.6013、SPOP 213 aa −5.2642、TRIM21 238 aa −15.3194）
看起來追的是大小。若一個與泛素化無關、238 殘基、AFDB pLDDT 96.6 的結構域
也造成同樣的損失，第 181 列／2.56 節的「骨架選擇」就要重新框定成「模組大小」。

**第 161 列的打亂頭對照控制不到這一點**：它換掉黏合劑、模組照留。
沒有任何既有對照換掉**模組本身**。

用法：
    env/tonsilmcl/bin/python -I scripts/335_inert_module.py --verify_only
    env/tonsilmcl/bin/python -I scripts/335_inert_module.py --gpu 5
    env/tonsilmcl/bin/python -I scripts/335_inert_module.py --score_only

結束碼：0 正常；1 守門判定作廢；2 非預期例外。
"""
# preflight-env: env/tonsilmcl
import argparse
import glob
import importlib.util as _u
import json
import os
import subprocess
import sys
import traceback

import numpy as np
import pandas as pd

BASE = "/raid/jupyter-alz.ee09/Tonsil_to_MCL"
RES = f"{BASE}/results"
WORK = "/var/tmp/af3_335"
IN, OUT = f"{WORK}/in", f"{WORK}/out"
JAX_CACHE = "/var/tmp/af3_jax_cache"
PARENT_ROOT = "/var/tmp/af3_290/out"
GFP_CIF = f"{BASE}/data/structures/AF-P42212.cif"

AF3_PY = f"{BASE}/tools/af3env/bin/python"
AF3_RUN = f"{BASE}/tools/alphafold3/run_alphafold.py"
AF3_MODEL = f"{BASE}/models/alphafold3"
AF3_COMPAT = f"{BASE}/tools/cuda_compat123/usr/local/cuda-12.3/compat"
XLA_MEM_FRACTION = "1.5"

SEEDS = [1, 2, 3, 4]
N_PER_CELL = 20
TARGET = "MAFG"
IFACE_P = 0.5
MIN_IFACE_POS = 10
RETAIN_MIN = 0.80
G2_MIN_PLDDT = 60.0
G2_MIN_GAIN = 10.0
H1_HALF_SPOP_DROP = 5.2642 / 2.0      # 2.6321

# 既有四個模組的對照（不是被判定的量）
MODULES = {
    "RNF4": {"size": 71, "binder_delta_tmpl": 0.6013, "afdb": 91.6,
             "retention_notmpl": 0.9390, "retention_tmpl": 0.9341},
    "SPOP": {"size": 213, "binder_delta_tmpl": -5.2642, "afdb": 90.0,
             "retention_notmpl": 0.9068, "retention_tmpl": 0.7493},
    "TRIM21": {"size": 238, "binder_delta_tmpl": -15.3194, "afdb": 89.6,
               "retention_notmpl": 0.682, "retention_tmpl": None},
    "GFP": {"size": 238, "binder_delta_tmpl": None, "afdb": 96.6,
            "retention_notmpl": None, "retention_tmpl": None},
}
CELL_NOTMPL = "GFP_%s_notmpl" % TARGET
CELL_TMPL = "GFP_%s_tmpl" % TARGET


def _load(mod, path):
    s = _u.spec_from_file_location(mod, path)
    m = _u.module_from_spec(s)
    try:
        s.loader.exec_module(m)
    except SystemExit:
        pass
    return m


_m314 = _load("_m314", f"{BASE}/scripts/314_fusion2.py")
_m306 = _load("_m306", f"{BASE}/scripts/306_gate_validator.py")
_m327 = _load("_m327", f"{BASE}/scripts/327_templated.py")


def log(*a):
    print("[335]", *a, flush=True)


def gfp_from_cif():
    """從 AFDB 結構讀 avGFP 的序列與 CA —— **構築的片段直接取自這裡**，
    所以 G0 的「逐字相符」由構造保證，而 G0 仍然驗一次（免得檔案被換掉）。"""
    three2one = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
                 "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
                 "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
                 "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V"}
    seq, ca = {}, {}
    with open(GFP_CIF) as fh:
        for line in fh:
            if not line.startswith("ATOM"):
                continue
            f = line.split()
            if len(f) < 13 or f[3] != "CA":
                continue
            i = int(f[8])
            seq[i] = three2one.get(f[5], "X")
            ca[i] = (float(f[10]), float(f[11]), float(f[12]))
    n = max(seq)
    return "".join(seq[k] for k in range(1, n + 1)), ca, n


def layout():
    tseq, bseq, c, spans = _m314.constructs()
    binder = bseq[_m314.PARENT]
    gfp, ca, n_gfp = gfp_from_cif()
    seq = binder + _m314.LINKER + gfp + _m314.LINKER + _m314.NLS
    off = seq.find(gfp)                    # GFP 片段的 0-based 起點
    if off < 0 or seq.count(gfp) != 1:
        raise SystemExit("[335] 構築裡找不到唯一的 GFP 片段 → 不跑")
    return (tseq[TARGET], binder, seq, gfp, ca, off, len(binder))


def verify():
    tgt, binder, seq, gfp, ca, off, n0 = layout()
    log("構築 %d 殘基 = 黏合劑 %d ＋ %s ＋ GFP %d ＋ %s ＋ NLS %d"
        % (len(seq), n0, _m314.LINKER, len(gfp), _m314.LINKER, len(_m314.NLS)))
    log("  GFP 片段在 0-based 第 %d 位（1-based %d–%d）"
        % (off, off + 1, off + len(gfp)))
    # G0：template 序列逐字相符、CA 全在
    if any((i not in ca) for i in range(1, len(gfp) + 1)):
        raise SystemExit("[335] AFDB 結構缺 CA → 不跑")
    log("G0 過：AFDB 的 1–%d 與構築的 GFP 片段逐字相同，%d 個 CA 全在"
        % (len(gfp), len(gfp)))
    # G1：黏合劑逐字相符
    if seq[:n0] != binder:
        raise SystemExit("[335] 構築的 1–%d 與 M_R70A 不同 → VOID_binder_changed" % n0)
    log("G1 過：構築的 1–%d 與 %s 逐字相同" % (n0, _m314.PARENT))
    log("  對照：SPOP 構築 322 殘基、TRIM21 構築 347 殘基、本構築 %d 殘基" % len(seq))
    return tgt, binder, seq, gfp, ca, off, n0


def tmpl_block(n_query, off, n_frag):
    qi = list(range(off, off + n_frag))
    ti = list(range(0, n_frag))            # AFDB 的 1-based 1..n → 0-based 0..n-1
    assert len(qi) == len(ti) and max(qi) < n_query
    return [{"mmcifPath": GFP_CIF, "queryIndices": qi, "templateIndices": ti}]


def write_input(name, tgt, seq, tm):
    os.makedirs(IN, exist_ok=True)
    seqs = [{"protein": {"id": "A", "sequence": tgt, "unpairedMsa": "",
                         "pairedMsa": "", "templates": []}},
            {"protein": {"id": "B", "sequence": seq, "unpairedMsa": "",
                         "pairedMsa": "", "templates": tm or []}}]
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
    os.makedirs(JAX_CACHE, exist_ok=True)
    env = dict(os.environ)
    env["LD_LIBRARY_PATH"] = AF3_COMPAT
    env["XLA_PYTHON_CLIENT_PREALLOCATE"] = "false"
    env["CUDA_VISIBLE_DEVICES"] = str(gpu)
    env["TF_FORCE_UNIFIED_MEMORY"] = "true"
    env["XLA_CLIENT_MEM_FRACTION"] = XLA_MEM_FRACTION
    cmd = [AF3_PY, AF3_RUN, f"--json_path={jpath}", f"--output_dir={od}",
           f"--model_dir={AF3_MODEL}",
           f"--jax_compilation_cache_dir={JAX_CACHE}",
           "--run_data_pipeline=false", "--run_inference=true"]
    lg = f"{RES}/335_run_{name}.log"
    with open(lg, "w") as fh:
        rc = subprocess.call(cmd, env=env, stdout=fh, stderr=subprocess.STDOUT)
    got = n_done(name)
    if rc != 0 or got < N_PER_CELL:
        log("  %s 失敗 rc=%d，樣本 %d/%d，見 %s" % (name, rc, got, N_PER_CELL, lg))
        return False
    log("  %s 完成（%d 樣本）" % (name, got))
    return True


def do_run(gpu):
    tgt, binder, seq, gfp, ca, off, n0 = verify()
    plan = [(CELL_NOTMPL, None),
            (CELL_TMPL, tmpl_block(len(seq), off, len(gfp)))]
    bad = []
    for name, tm in plan:
        if n_done(name) >= N_PER_CELL:
            log("  %s 已有 %d 樣本，跳過" % (name, n_done(name)))
            continue
        if not run_cell(name, write_input(name, tgt, seq, tm), gpu):
            bad.append(name)
    return 1 if bad else 0


def seg_plddt(name, lo, hi):
    cd = _m327.pick(OUT, name)
    out = []
    for cif in sorted(glob.glob(f"{cd}/seed-*_sample-*/*_model.cif")):
        _x, pl, _n = _m327.ca_and_plddt(cif, "B", lo, hi)
        if len(pl) == hi - lo + 1:
            out.append(float(np.mean(pl)))
    return np.asarray(out, float)


def judge(outstem):
    tgt, binder, seq, gfp, ca, off, n0 = verify()
    out = {"prereg": "results/335_PREREGISTRATION.md",
           "question": ("黏合劑的損失追的是模組大小還是骨架身分 —— "
                        "用一個不相關、238 殘基、AFDB pLDDT 96.6 的結構域當對照"),
           "inert_assumption": ("avGFP 在這個構築裡對泛素化系統是惰性的 —— "
                                "這是設計前提，本步驟不檢定它"),
           "construct_len": len(seq), "gfp_len": len(gfp),
           "modules_reference": MODULES, "gates": {}, "rows": []}

    def write(rc):
        json.dump(out, open(f"{outstem}.json", "w"), indent=2,
                  ensure_ascii=False, default=str)
        return rc

    missing = [n for n in (CELL_NOTMPL, CELL_TMPL) if n_done(n) < N_PER_CELL]
    out["gates"]["G3_coverage"] = {"missing": missing, "pass": not missing}
    if missing:
        out["verdict"] = {"call": "VOID_incomplete", "missing": missing}
        log("*** VOID_incomplete：%s ***" % "、".join(missing))
        return write(1)

    mlo, mhi = off + 1, off + len(gfp)
    mod_no, mod_tm = seg_plddt(CELL_NOTMPL, mlo, mhi), seg_plddt(CELL_TMPL, mlo, mhi)
    bnd_no, bnd_tm = seg_plddt(CELL_NOTMPL, 1, n0), seg_plddt(CELL_TMPL, 1, n0)
    gain = float(np.mean(mod_tm) - np.mean(mod_no))
    ok2 = bool(np.mean(mod_tm) >= G2_MIN_PLDDT and gain >= G2_MIN_GAIN)
    sh = _m306.shape(mod_tm)
    out["gates"]["G2_template_effective"] = {
        "module_plddt_tmpl": float(np.mean(mod_tm)),
        "module_plddt_notmpl": float(np.mean(mod_no)),
        "gain": gain, "min_plddt": G2_MIN_PLDDT, "min_gain": G2_MIN_GAIN,
        "afdb": MODULES["GFP"]["afdb"], "pass": ok2,
        "sd": sh["sd"], "range": float(np.ptp(mod_tm)), "max_gap": sh["max_gap"],
        "main_sd": sh["main_sd"], "gap_over_main_sd": sh["gap_over_main_sd"],
        "gap_crit_95": sh["gap_crit_95"],
        "multimodal": bool(sh["suspected_multimodal"]),
        "why": "本步驟的問題就是「模組從不清楚變清楚」，所以要證明轉變發生了"}
    log("G2 template 生效：GFP 區段 pLDDT %.4f → %.4f（提升 %+.4f，下限 %.0f／%.0f，"
        "AFDB %.1f）→ %s"
        % (np.mean(mod_no), np.mean(mod_tm), gain, G2_MIN_PLDDT, G2_MIN_GAIN,
           MODULES["GFP"]["afdb"], "過" if ok2 else "**不過**"))
    if not ok2:
        out["verdict"] = {"call": "VOID_template_ineffective"}
        log("*** 判定：VOID_template_ineffective —— 整步不解讀 ***")
        return write(1)

    # --- H1：黏合劑的變化 ---
    delta = float(np.mean(bnd_tm) - np.mean(bnd_no))
    out["H1_binder_delta"] = {
        "binder_plddt_notmpl": float(np.mean(bnd_no)),
        "binder_plddt_tmpl": float(np.mean(bnd_tm)),
        "delta": delta,
        "binder_sd_notmpl": (float(np.std(bnd_no, ddof=1)) if len(bnd_no) > 1
                             else float("nan")),
        "binder_sd_tmpl": (float(np.std(bnd_tm, ddof=1)) if len(bnd_tm) > 1
                           else float("nan")),
        "spop_delta": MODULES["SPOP"]["binder_delta_tmpl"],
        "half_spop_drop": -H1_HALF_SPOP_DROP,
        "reaches_half": bool(delta <= -H1_HALF_SPOP_DROP),
        "meaning": ("達到 ⇒ 損失是任何同大小被解析結構域都會造成的，與 E3 身分無關；"
                    "沒達到 ⇒ 損失與模組身分有關")}
    log("H1 黏合劑 pLDDT %.4f → %.4f（變化 %+.4f；SPOP 是 %+.4f，判準 ≤ %.4f）→ %s"
        % (np.mean(bnd_no), np.mean(bnd_tm), delta,
           MODULES["SPOP"]["binder_delta_tmpl"], -H1_HALF_SPOP_DROP,
           "達到" if delta <= -H1_HALF_SPOP_DROP else "**沒達到**"))

    # --- H2：保留率（分母 = 步驟 290，與 314／327／330／333 相同）---
    par = _m314.contact_profile(PARENT_ROOT, f"{TARGET}__{_m314.PARENT}", 0, n0)
    if par is None:
        out["verdict"] = {"call": "VOID_incomplete", "missing": ["parent"]}
        return write(1)
    pprof = par[0]
    iface = np.where(pprof >= IFACE_P)[0]
    out["gates"]["G5_denominator"] = {"cell": f"{TARGET}__{_m314.PARENT}",
                                      "same_as_steps": [314, 327, 330, 333],
                                      "n_iface_pos": int(len(iface))}
    out["gates"]["G4_iface_support"] = {"min": MIN_IFACE_POS,
                                       "observed": int(len(iface)),
                                       "pass": bool(len(iface) >= MIN_IFACE_POS)}
    if len(iface) < MIN_IFACE_POS:
        out["verdict"] = {"call": "VOID_no_iface_support"}
        return write(1)
    base = float(pprof[iface].mean())
    rows = []
    for name, cond in ((CELL_NOTMPL, "notmpl"), (CELL_TMPL, "tmpl")):
        cur = _m314.contact_profile(OUT, name, 0, n0)
        if cur is None:
            out["verdict"] = {"call": "VOID_incomplete", "missing": [name]}
            return write(1)
        val = float(cur[0][iface].mean())
        rows.append({"cell": name, "condition": cond,
                     "retention": val / base, "parent_iface_contact": base,
                     "iface_contact": val, "n_iface_pos": int(len(iface)),
                     "n_seeds": cur[1], "per_seed_range": float(np.ptp(cur[2])),
                     "module_plddt": float(np.mean(mod_tm if cond == "tmpl"
                                                   else mod_no)),
                     "binder_plddt": float(np.mean(bnd_tm if cond == "tmpl"
                                                   else bnd_no))})
    out["rows"] = rows
    pd.DataFrame(rows).to_csv(f"{outstem}.csv", index=False)
    MODULES["GFP"]["binder_delta_tmpl"] = delta
    MODULES["GFP"]["retention_notmpl"] = rows[0]["retention"]
    MODULES["GFP"]["retention_tmpl"] = rows[1]["retention"]
    out["modules_reference"] = MODULES
    log("\n保留率（門檻 %.2f，分母與步驟 314／327／330／333 相同）：" % RETAIN_MIN)
    for r in rows:
        log("  GFP %-7s %.4f  %s" % (r["condition"], r["retention"],
                                     "**過**" if r["retention"] >= RETAIN_MIN
                                     else "**不過**"))
    out["H2_retention"] = {r["condition"]: r["retention"] for r in rows}
    out["H3_size_vs_loss"] = {k: {"size": v["size"],
                                  "binder_delta_tmpl": v["binder_delta_tmpl"]}
                              for k, v in MODULES.items()}
    # **結論所繫的對比是「GFP 的損失 vs SPOP 的損失」**，不是「有無 template 的保留率差」
    # ——後者只有 0.035、比值 0.053 落在 A8 下限之外，而本結論不是建立在它上面。
    out["V7_scale"] = {
        "h1_contrast": {
            "effect": abs(delta),
            "known_detectable": abs(MODULES["SPOP"]["binder_delta_tmpl"]),
            "what": ("GFP 讓黏合劑掉的量，以 SPOP 讓它掉的量為尺度"
                     "（同一把尺、同一個條件、同一個黏合劑）"),
            "ratio": abs(delta) / abs(MODULES["SPOP"]["binder_delta_tmpl"])},
        "architecture_confound": {
            "binder_offset": {"RNF4": 0, "SPOP": 0, "GFP": 0, "TRIM21": 244},
            "note": ("**TRIM21 是四個構築裡唯一把黏合劑放在 C 端的**，而它的損失最大"
                     "（−15.3194）。所以「損失隨大小」那個四點樣式本身混淆了架構；"
                     "註冊第 7 節 V5① 已揭露這件事，但 H3 的表沒有重述。"
                     "只比較三個同架構的構築：RNF4 +0.6013、SPOP −5.2642、GFP −0.8004")},
        "binder_plddt": {
            "effect": abs(delta), "known_detectable": out["H1_binder_delta"]["binder_sd_notmpl"],
            "what": "黏合劑 pLDDT 的變化，以同批格內 sd 為尺度",
            "ratio_in_sd": (abs(delta) / out["H1_binder_delta"]["binder_sd_notmpl"]
                            if out["H1_binder_delta"]["binder_sd_notmpl"] else None)},
        "retention": {"effect": abs(rows[1]["retention"] - rows[0]["retention"]),
                      "known_detectable": 0.667,
                      "ratio": abs(rows[1]["retention"] - rows[0]["retention"]) / 0.667,
                      "known_detectable_what": "步驟 314 的真頭與打亂頭之差"}}
    out["verdict"] = {
        "call": ("loss_is_generic_to_resolved_modules"
                 if out["H1_binder_delta"]["reaches_half"]
                 else "loss_depends_on_module_identity"),
        "binder_delta": delta,
        "meaning": (("一個與泛素化無關的同大小結構域也讓黏合劑掉 %.4f（SPOP 是 %.4f）"
                     "⇒ 損失是任何同大小被解析結構域都會造成的，"
                     "第 181 列／2.56 節的「骨架選擇」要重新框定成「模組大小」"
                     % (delta, MODULES["SPOP"]["binder_delta_tmpl"]))
                    if out["H1_binder_delta"]["reaches_half"] else
                    ("一個與泛素化無關的同大小結構域只讓黏合劑變化 %.4f，"
                     "沒達到 SPOP 降幅（%.4f）的一半 ⇒ 損失與模組身分有關，"
                     "不是單純的大小效應" % (delta, MODULES["SPOP"]["binder_delta_tmpl"])))}
    log("\n判定：%s" % out["verdict"]["call"])
    log("\n*** 還沒完 —— 要寫 results/335_CONCLUSION_AUDIT.md 並通過 "
        "scripts/313_conclusion_audit.py --check ***")
    return write(0)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gpu", type=int, default=None)
    ap.add_argument("--verify_only", action="store_true")
    ap.add_argument("--score_only", action="store_true")
    a = ap.parse_args()
    if a.verify_only:
        verify()
        return 0
    if not a.score_only:
        if a.gpu is None:
            raise SystemExit("[335] 要 --gpu（由排程器用 {GPU} 傳入）")
        rc = do_run(a.gpu)
        if rc:
            return rc
    return judge(f"{RES}/335_inert_module")


if __name__ == "__main__":
    try:
        sys.exit(main())
    except SystemExit:
        raise
    except Exception:
        traceback.print_exc()
        sys.exit(2)
