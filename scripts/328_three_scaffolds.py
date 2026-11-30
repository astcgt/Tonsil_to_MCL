#!/usr/bin/env python
"""步驟 328：三個骨架都加 template，重做對等的比較。

規則來自 `results/328_PREREGISTRATION.md`。

步驟 327 只給 SPOP 加了 template，所以它留下的比較仍然不對等。本支把
TRIM21 與 RNF4 也加上各自的 AFDB template，SPOP 的值沿用 327（並由批次對照綁住）。

**跑之前就知道的事（已在註冊揭露）**：AFDB 對三個模組的信心是 90.0／89.6／91.6，
所以 template 對三者都該生效；差別在各自「先前被忽略的體積」。

**兩個設定依負責人 2026-12-01 的偏好加上**：
統一記憶體（讓工作塞進比較小的卡）與 JAX 持久編譯快取（本專案的格很多、每格都在重編譯）。
倍數刻意用 1.5 而不是原廠建議的 3.2，因為帳號的 cgroup 記憶體上限是 128 GB。

用法：
    env/tonsilmcl/bin/python -I scripts/328_three_scaffolds.py --verify_only
    env/tonsilmcl/bin/python -I scripts/328_three_scaffolds.py --gpu 2
    env/tonsilmcl/bin/python -I scripts/328_three_scaffolds.py --score_only
"""
# preflight-env: env/tonsilmcl
import argparse
import glob
import importlib.util as _u
import json
import os
import subprocess
import sys

import numpy as np
import pandas as pd

BASE = "/raid/jupyter-alz.ee09/Tonsil_to_MCL"
RES = f"{BASE}/results"
WORK = "/var/tmp/af3_328"
IN, OUT = f"{WORK}/in", f"{WORK}/out"
PARENT_ROOT = "/var/tmp/af3_290/out"
JAX_CACHE = "/var/tmp/af3_jax_cache"

AF3_PY = f"{BASE}/tools/af3env/bin/python"
AF3_RUN = f"{BASE}/tools/alphafold3/run_alphafold.py"
AF3_MODEL = f"{BASE}/models/alphafold3"
AF3_COMPAT = f"{BASE}/tools/cuda_compat123/usr/local/cuda-12.3/compat"
# 原廠建議 3.2，但 40 GB 的卡 × 3.2 ≈ 131 GB 會超過帳號的 cgroup 上限 128 GB
XLA_MEM_FRACTION = "1.5"

SMAF = ["MAFG", "MAFK", "MAFF"]
SEEDS = [1, 2, 3, 4]
N_PER_CELL = 20
IFACE_P = 0.5
MIN_IFACE_POS = 10
RETAIN_MIN = 0.80
G1_MIN_PLDDT = 60.0
G1_MIN_GAIN = 10.0
G3_MAX_RMSD = 5.0
G2_REF_SPOP_MAFG = 0.7493        # 步驟 327 的值
G2_TOL = 0.02
# 未加 template 的既有保留率（註冊第 2 節列出）
REF_NO_TMPL = {
    "SPOP": {"MAFG": 0.9068, "MAFK": 0.9371, "MAFF": 0.9490},
    "TRIM21": {"MAFG": 0.682, "MAFK": 0.747, "MAFF": 0.555},
    "RNF4": {"MAFG": 0.9390, "MAFK": 0.9742, "MAFF": 0.9648},
}
REF_TMPL_SPOP = {"MAFG": 0.7493, "MAFK": 0.8527, "MAFF": 0.8387}   # 步驟 327
AFDB_MODULE = {"SPOP": 90.0, "TRIM21": 89.6, "RNF4": 91.6}

_sp14 = _u.spec_from_file_location("_m314", f"{BASE}/scripts/314_fusion2.py")
_m314 = _u.module_from_spec(_sp14)
_sp97 = _u.spec_from_file_location("_m297", f"{BASE}/scripts/297_fusion.py")
_m297 = _u.module_from_spec(_sp97)
_sp27 = _u.spec_from_file_location("_m327", f"{BASE}/scripts/327_templated.py")
_m327 = _u.module_from_spec(_sp27)
_sp06 = _u.spec_from_file_location("_m306", f"{BASE}/scripts/306_gate_validator.py")
_m306 = _u.module_from_spec(_sp06)
for _s, _mm in ((_sp14, _m314), (_sp97, _m297), (_sp27, _m327), (_sp06, _m306)):
    try:
        _s.loader.exec_module(_mm)
    except SystemExit:
        pass


def log(*a):
    print("[328]", *a, flush=True)


def scaffolds():
    """三個骨架：構築序列、模組片段、template、鋅數、黏合劑位移、模組位移。"""
    tseq, bseq, c314, _sp = _m314.constructs()
    _t97, _b97, c297, rnf4_frag, _span = _m297.constructs()
    spop, _ = _m314.spop_fragment()
    trim, _ = _m314.trim_fragment()
    out = {}
    for name, seq, frag, cif, uni, zn, binder_off in (
            ("SPOP", c314["S1_SPOP"][0], spop, "AF-O43791.cif", 162, 0, 0),
            ("TRIM21", c314["T1_TRIM21c"][0], trim, "AF-P19474.cif", 1, 3,
             c314["T1_TRIM21c"][1]),
            ("RNF4", c297["F2_RING_NLS"], rnf4_frag, "AF-P78317.cif", 120, 2, 0)):
        i = seq.find(frag)
        if i < 0 or seq.count(frag) != 1:
            raise SystemExit("[328] %s 的構築裡找不到唯一的模組片段 → 不跑" % name)
        out[name] = {"seq": seq, "frag": frag, "cif": f"{BASE}/data/structures/{cif}",
                     "uniprot_from": uni, "n_zn": zn,
                     "binder_off": binder_off, "module_off": i}
    return tseq, bseq, out


def tmpl_ca(path):
    d = {}
    with open(path) as fh:
        for line in fh:
            if not line.startswith("ATOM"):
                continue
            f = line.split()
            if len(f) < 13 or f[3] != "CA":
                continue
            try:
                d[int(f[8])] = (float(f[10]), float(f[11]), float(f[12]))
            except (ValueError, IndexError):
                continue
    return d


def verify():
    tseq, bseq, sc = scaffolds()
    three2one = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
                 "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
                 "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
                 "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V"}
    for name, d in sc.items():
        names, ca = {}, tmpl_ca(d["cif"])
        with open(d["cif"]) as fh:
            for line in fh:
                if line.startswith("ATOM"):
                    f = line.split()
                    if f[3] == "CA":
                        names[int(f[8])] = three2one.get(f[5], "X")
        lo, n = d["uniprot_from"], len(d["frag"])
        t = "".join(names.get(lo + k, "X") for k in range(n))
        if t != d["frag"]:
            raise SystemExit("[328] %s 的 template %d–%d 與片段不同 → 不跑"
                             % (name, lo, lo + n - 1))
        miss = [lo + k for k in range(n) if (lo + k) not in ca]
        if miss:
            raise SystemExit("[328] %s 的 template 缺 %d 個 CA → 不跑"
                             % (name, len(miss)))
        log("G0 %-7s 構築 %3d 殘基｜模組 %3d aa 在 0-based 第 %3d 位｜"
            "黏合劑位移 %3d｜鋅 %d｜template %s %d–%d 逐字相符"
            % (name, len(d["seq"]), n, d["module_off"], d["binder_off"],
               d["n_zn"], os.path.basename(d["cif"]), lo, lo + n - 1))
    return tseq, bseq, sc


def write_input(name, chains, n_zn):
    os.makedirs(IN, exist_ok=True)
    seqs = []
    for cid, s, tm in chains:
        seqs.append({"protein": {"id": cid, "sequence": s, "unpairedMsa": "",
                                 "pairedMsa": "", "templates": tm or []}})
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
    os.makedirs(JAX_CACHE, exist_ok=True)
    env = dict(os.environ)
    env["LD_LIBRARY_PATH"] = AF3_COMPAT
    env["XLA_PYTHON_CLIENT_PREALLOCATE"] = "false"
    # 統一記憶體：寧可溢出到主機記憶體變慢，也不要 OOM（負責人 2026-12-01 偏好）
    env["TF_FORCE_UNIFIED_MEMORY"] = "true"
    env["XLA_CLIENT_MEM_FRACTION"] = XLA_MEM_FRACTION
    env["CUDA_VISIBLE_DEVICES"] = str(gpu)      # 卡號由排程器傳入
    cmd = [AF3_PY, AF3_RUN, f"--json_path={jpath}", f"--output_dir={od}",
           f"--model_dir={AF3_MODEL}",
           f"--jax_compilation_cache_dir={JAX_CACHE}",
           "--run_data_pipeline=false", "--run_inference=true"]
    lg = f"{RES}/328_run_{name}.log"
    with open(lg, "w") as fh:
        rc = subprocess.call(cmd, env=env, stdout=fh, stderr=subprocess.STDOUT)
    got = n_done(name)
    if rc != 0 or got < N_PER_CELL:
        log("  %s 失敗 rc=%d，樣本 %d/%d，見 %s" % (name, rc, got, N_PER_CELL, lg))
        return False
    log("  %s 完成（%d 樣本）" % (name, got))
    return True


def plan_cells(tseq, sc):
    plan = []
    for name in ("TRIM21", "RNF4"):
        d = sc[name]
        tm = [{"mmcifPath": d["cif"],
               "queryIndices": list(range(d["module_off"],
                                          d["module_off"] + len(d["frag"]))),
               "templateIndices": list(range(d["uniprot_from"] - 1,
                                             d["uniprot_from"] - 1
                                             + len(d["frag"])))}]
        for t in SMAF:
            plan.append(("Q_%s_%s" % (name, t),
                         [("A", tseq[t], None), ("B", d["seq"], tm)],
                         d["n_zn"]))
    d = sc["SPOP"]
    tm = [{"mmcifPath": d["cif"],
           "queryIndices": list(range(d["module_off"],
                                      d["module_off"] + len(d["frag"]))),
           "templateIndices": list(range(d["uniprot_from"] - 1,
                                         d["uniprot_from"] - 1 + len(d["frag"])))}]
    plan.append(("Q_SPOP_MAFG_ctrl",
                 [("A", tseq["MAFG"], None), ("B", d["seq"], tm)], d["n_zn"]))
    return plan


def do_run(gpu):
    tseq, _bseq, sc = verify()
    bad = []
    for name, chains, zn in plan_cells(tseq, sc):
        if n_done(name) >= N_PER_CELL:
            log("  %s 已有 %d 樣本，跳過" % (name, n_done(name)))
            continue
        if not run_cell(name, write_input(name, chains, zn), gpu):
            bad.append(name)
    if bad:
        log("失敗的格：%s" % bad)
        return 1
    return 0


def module_stats(cell, sc_name, sc):
    """模組區段的 pLDDT 與對 template 的 RMSD，以及黏合劑自己的 pLDDT。"""
    d = sc[sc_name]
    cd = _m327.pick(OUT, cell)
    if cd is None:
        return None
    ca = tmpl_ca(d["cif"])
    tgt = np.asarray([ca[d["uniprot_from"] + k] for k in range(len(d["frag"]))],
                     float)
    mod, rms, bnd = [], [], []
    for cif in sorted(glob.glob(f"{cd}/seed-*_sample-*/*_model.cif")):
        xyz, pl, _num = _m327.ca_and_plddt(cif, "B")
        if len(pl) < len(d["seq"]) - 5:
            continue
        i, n = d["module_off"], len(d["frag"])
        b = d["binder_off"]
        mod.append(float(np.mean(pl[i:i + n])))
        rms.append(_m327.kabsch_rmsd(xyz[i:i + n], tgt))
        bnd.append(float(np.mean(pl[b:b + 90])))
    return (np.asarray(mod, float), np.asarray(rms, float),
            np.asarray(bnd, float))


def untemplated_module_plddt(sc_name, sc):
    """從既有的 314／297 輸出量「未加 template」的模組 pLDDT，不寫死。"""
    d = sc[sc_name]
    roots = {"SPOP": ("/var/tmp/af3_314/out", "MAFG__S1_SPOP"),
             "TRIM21": ("/var/tmp/af3_314/out", "MAFG__T1_TRIM21c"),
             "RNF4": ("/var/tmp/af3_297/out", "MAFG__F2_RING_NLS")}
    root, cell = roots[sc_name]
    cd = _m327.pick(root, cell)
    if cd is None:
        return float("nan")
    vals = []
    for cif in sorted(glob.glob(f"{cd}/seed-*_sample-*/*_model.cif")):
        _xyz, pl, _n = _m327.ca_and_plddt(cif, "B")
        if len(pl) < len(d["seq"]) - 5:
            continue
        i, n = d["module_off"], len(d["frag"])
        vals.append(float(np.mean(pl[i:i + n])))
    return float(np.mean(vals)) if vals else float("nan")


def judge(outstem):
    tseq, bseq, sc = scaffolds()
    n0 = len(bseq[_m314.PARENT])
    out = {"prereg": "results/328_PREREGISTRATION.md", "model": "AlphaFold3",
           "question": "三個骨架都加 template 之後，保留率的排序是什麼",
           "settings": {"unified_memory": True,
                        "XLA_CLIENT_MEM_FRACTION": XLA_MEM_FRACTION,
                        "jax_compilation_cache_dir": JAX_CACHE,
                        "why": ("負責人 2026-12-01 偏好「讓工作塞進真的空的卡」；"
                                "倍數用 1.5 而非原廠的 3.2，因 cgroup 上限 128 GB")},
           "afdb_module_plddt": AFDB_MODULE,
           "ref_no_template": REF_NO_TMPL, "ref_template_spop": REF_TMPL_SPOP,
           "gates": {}, "rows": []}

    def write(rc):
        json.dump(out, open(f"{outstem}.json", "w"), indent=2, ensure_ascii=False)
        return rc

    cells = [n for n, _c, _z in plan_cells(tseq, sc)]
    missing = [n for n in cells if n_done(n) < N_PER_CELL]
    out["coverage"] = {"expected": len(cells), "missing": missing}
    if missing:
        out["verdict"] = {"call": "VOID_incomplete", "missing": missing}
        log("*** VOID_incomplete：%s ***" % "、".join(missing))
        return write(1)

    # --- G1／G3 逐骨架 ---
    excluded = []
    for name in ("TRIM21", "RNF4", "SPOP"):
        cell = ("Q_SPOP_MAFG_ctrl" if name == "SPOP"
                else "Q_%s_MAFG" % name)
        st = module_stats(cell, name, sc)
        if st is None:
            excluded.append(name)
            continue
        mod, rms, bnd = st
        base = untemplated_module_plddt(name, sc)
        shm = _m306.shape(mod)
        ok1 = bool(np.mean(mod) >= G1_MIN_PLDDT
                   and (np.mean(mod) - base) >= G1_MIN_GAIN)
        ok3 = bool(np.mean(rms) < G3_MAX_RMSD)
        out["gates"].setdefault("per_scaffold", {})[name] = {
            "module_plddt": float(np.mean(mod)),
            "module_plddt_untemplated": base,
            "gain": float(np.mean(mod) - base),
            "afdb_reference": AFDB_MODULE[name],
            "resolution_deficit": AFDB_MODULE[name] - base,
            "rmsd_to_template": float(np.mean(rms)),
            "binder_plddt": float(np.mean(bnd)),
            "sd": shm["sd"], "range": float(np.ptp(mod)),
            "max_gap": shm["max_gap"], "main_sd": shm["main_sd"],
            "gap_over_main_sd": shm["gap_over_main_sd"],
            "gap_crit_95": shm["gap_crit_95"],
            "multimodal": bool(shm["suspected_multimodal"]),
            "G1_pass": ok1, "G3_pass": ok3}
        log("G1/G3 %-7s 模組 pLDDT %5.1f（未加 %5.1f、提升 %+5.1f、AFDB %4.1f、"
            "缺口 %+5.1f）｜RMSD %.2f Å｜黏合劑自己 %5.1f → %s"
            % (name, np.mean(mod), base, np.mean(mod) - base, AFDB_MODULE[name],
               AFDB_MODULE[name] - base, np.mean(rms), np.mean(bnd),
               "過" if (ok1 and ok3) else "**不過，排除在比較之外**"))
        if not (ok1 and ok3):
            excluded.append(name)
    out["excluded_scaffolds"] = excluded

    # --- 保留率 ---
    rows = []
    for name in ("SPOP", "TRIM21", "RNF4"):
        if name in excluded:
            continue
        d = sc[name]
        for t in SMAF:
            if name == "SPOP":
                rows.append({"scaffold": name, "target": t,
                             "retention": REF_TMPL_SPOP[t],
                             "source": "步驟 327（沿用，由 G2 綁住）",
                             "ref_no_template": REF_NO_TMPL[name][t],
                             "delta": REF_TMPL_SPOP[t] - REF_NO_TMPL[name][t],
                             "n_iface_pos": 41 if t != "MAFF" else 40,
                             "n_seeds": 4})
                continue
            par = _m314.contact_profile(PARENT_ROOT, f"{t}__{_m314.PARENT}", 0, n0)
            cur = _m314.contact_profile(OUT, "Q_%s_%s" % (name, t),
                                        d["binder_off"], n0)
            if par is None or cur is None:
                out["verdict"] = {"call": "VOID_incomplete",
                                  "missing": ["Q_%s_%s" % (name, t)]}
                return write(1)
            pprof = par[0]
            iface = np.where(pprof >= IFACE_P)[0]
            base = float(pprof[iface].mean())
            val = float(cur[0][iface].mean())
            rows.append({"scaffold": name, "target": t,
                         "retention": val / base if base else float("nan"),
                         "source": "本步驟",
                         "parent_iface_contact": base,
                         "templated_iface_contact": val,
                         "ref_no_template": REF_NO_TMPL[name][t],
                         "delta": (val / base if base else np.nan)
                                  - REF_NO_TMPL[name][t],
                         "n_iface_pos": int(len(iface)),
                         "n_seeds": cur[1],
                         "per_seed_range": float(np.ptp(cur[2]))})
    out["rows"] = rows
    # **三個骨架全被排除時 rows 是空的** —— 第一版在這裡直接取 df.n_iface_pos
    # 而當掉（rc=2）。空的 DataFrame 沒有欄位，所以要先出判定再碰欄位。
    # 「沒有一個骨架通過守門」是個合法的結果，不是程式錯誤，要講出來而不是當掉。
    if not rows:
        out["verdict"] = {
            "call": "VOID_all_scaffolds_excluded",
            "excluded": {k: v for k, v in out.get("gates", {}).items()},
            "meaning": ("三個骨架都沒通過 G1／G3，所以沒有任何一個進到比較裡 ——"
                        "H1／H2 無從判定。七格各 20 樣本都跑完了，"
                        "作廢的是守門規格，不是運算")}
        log("*** 判定：VOID_all_scaffolds_excluded —— 三個骨架都被排除，"
            "H1／H2 不解讀 ***")
        return write(1)
    df = pd.DataFrame(rows)
    df.to_csv(f"{outstem}.csv", index=False)

    # --- G5 界面支撐（註冊裡寫了，第一版漏實作，由 preflight C5 抓到）---
    thin = df[df.n_iface_pos < MIN_IFACE_POS]
    out["gates"]["G5_iface_support"] = {
        "min_positions": MIN_IFACE_POS,
        "thin": thin[["scaffold", "target", "n_iface_pos"]].to_dict("records"),
        "pass": bool(len(thin) == 0),
        "observed_range": [int(df.n_iface_pos.min()), int(df.n_iface_pos.max())]}
    log("G5 界面支撐：界面位置數 %d–%d（下限 %d）→ %s"
        % (df.n_iface_pos.min(), df.n_iface_pos.max(), MIN_IFACE_POS,
           "過" if len(thin) == 0 else "**不過**"))
    if len(thin):
        out["verdict"] = {"call": "VOID_no_iface_support",
                          "thin": out["gates"]["G5_iface_support"]["thin"]}
        log("*** 判定：VOID_no_iface_support ***")
        return write(1)

    # --- G2 批次對照 ---
    ctrl = _m314.contact_profile(OUT, "Q_SPOP_MAFG_ctrl", 0, n0)
    par = _m314.contact_profile(PARENT_ROOT, f"MAFG__{_m314.PARENT}", 0, n0)
    iface = np.where(par[0] >= IFACE_P)[0]
    ctrl_ret = float(ctrl[0][iface].mean() / par[0][iface].mean())
    ok2 = bool(abs(ctrl_ret - G2_REF_SPOP_MAFG) <= G2_TOL)
    out["gates"]["G2_batch_control"] = {
        "retention": ctrl_ret, "reference_327": G2_REF_SPOP_MAFG,
        "tol": G2_TOL, "pass": ok2}
    log("\nG2 批次對照（SPOP × MAFG 重跑）：保留率 %.4f（327 是 %.4f，容差 ±%.2f）→ %s"
        % (ctrl_ret, G2_REF_SPOP_MAFG, G2_TOL, "過" if ok2 else "**不過**"))
    if not ok2:
        out["verdict"] = {"call": "VOID_batch_mismatch",
                          "meaning": "本批與步驟 327 不可比，而 SPOP 的值是從 327 借來的"}
        log("*** 判定：VOID_batch_mismatch ***")
        return write(1)

    log("\n加 template 後的保留率（門檻 %.2f）：" % RETAIN_MIN)
    for name in ("SPOP", "TRIM21", "RNF4"):
        s = df[df.scaffold == name]
        if not len(s):
            log("  %-7s （已排除）" % name)
            continue
        log("  %-7s %s  最小 %.4f  %s"
            % (name, "  ".join("%s %.4f(%+.4f)" % (r.target, r.retention, r.delta)
                               for r in s.itertuples()),
               s.retention.min(),
               "**全部 ≥ 門檻**" if (s.retention >= RETAIN_MIN).all() else "不合格"))

    qual = [n for n in ("SPOP", "TRIM21", "RNF4")
            if len(df[df.scaffold == n])
            and (df[df.scaffold == n].retention >= RETAIN_MIN).all()]
    order_tmpl = df[df.target == "MAFG"].sort_values(
        "retention", ascending=False).scaffold.tolist()
    order_no = sorted(REF_NO_TMPL, key=lambda k: -REF_NO_TMPL[k]["MAFG"])
    out["H1_ordering"] = {"with_template_by_MAFG": order_tmpl,
                          "without_template_by_MAFG": order_no,
                          "changed": bool(order_tmpl != [x for x in order_no
                                                         if x in order_tmpl])}
    out["H2_qualifying"] = {"scaffolds": qual, "threshold": RETAIN_MIN}
    defi = {n: out["gates"]["per_scaffold"][n]["resolution_deficit"]
            for n in out["gates"].get("per_scaffold", {})
            if n not in excluded}
    drops = {n: float(df[df.scaffold == n].delta.mean())
             for n in defi if len(df[df.scaffold == n])}
    out["H3_deficit_vs_drop"] = {"resolution_deficit": defi, "mean_delta": drops,
                                 "note": "描述性；缺口越大是否掉得越多"}
    log("\nH1 排序（以 MAFG）：加 template %s｜未加 %s → %s"
        % (" > ".join(order_tmpl), " > ".join(order_no),
           "**改變**" if out["H1_ordering"]["changed"] else "未改變"))
    log("H2 三個標的都 ≥ %.2f 的骨架：%s" % (RETAIN_MIN, qual or "**沒有**"))
    log("H3 解析度缺口 vs 平均變化：%s"
        % "、".join("%s 缺口 %+.1f／變化 %+.4f" % (k, defi[k], drops.get(k, float('nan')))
                    for k in defi))
    out["verdict"] = {
        "call": ("one_scaffold_survives" if len(qual) == 1 else
                 ("no_scaffold_survives" if not qual else "multiple_survive")),
        "qualifying": qual,
        "meaning": ("三個骨架都加 template 之後，%s。"
                    "**這是「同樣處理之下的比較」，不是控制了所有變數的比較**"
                    "（模組長度 213／238／71、鋅數 0／3／2、黏合劑位置不同）"
                    % ("只有 %s 在三個標的上都合格" % qual[0] if len(qual) == 1
                       else ("沒有骨架在三個標的上都合格" if not qual
                             else "合格的有 %s" % "、".join(qual))))}
    log("\n*** 判定：%s ***" % out["verdict"]["call"])
    log("提醒：結論要先寫 results/328_CONCLUSION_AUDIT.md 並通過 313 檢查")
    return write(0)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gpu", type=int)
    ap.add_argument("--verify_only", action="store_true")
    ap.add_argument("--score_only", action="store_true")
    a = ap.parse_args()
    if a.verify_only:
        verify()
        return 0
    if a.score_only:
        return judge(f"{RES}/328_three_scaffolds")
    if a.gpu is None:
        ap.error("--gpu 必填（卡號由排程器傳入）")
    rc = do_run(a.gpu)
    if rc:
        return rc
    return judge(f"{RES}/328_three_scaffolds")


if __name__ == "__main__":
    try:
        sys.exit(main())
    except SystemExit:
        raise
    except Exception:                                   # noqa: BLE001
        import traceback
        traceback.print_exc()
        sys.exit(2)      # 守門作廢回 1、意外崩潰回 2
