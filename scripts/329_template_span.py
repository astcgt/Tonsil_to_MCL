#!/usr/bin/env python
"""步驟 329：把「模組摺起來」與「這條鏈上有 template」拆開。

規則來自 `results/329_PREREGISTRATION.md`。

步驟 327 一次改了兩件事（模組從攤開變摺疊、鏈上多了一個 template 特徵），
而我把保留率的下降歸因給前者。327 的稽核已自承分不開。

**用既有產物量到的座標事實不支持遮蔽說**：模組在兩種情況下都貼著 target
（最短原子距約 2 Å），8 Å 內的原子數幾乎逐一相同（237.80 對 237.45），
而黏合劑自己的 pLDDT 掉了 5.53 分 —— 是格內 sd 的 7–15 倍。

本支用 **template 跨距**當自變數：給模組前 20／60 個殘基 template ——
這麼短摺不成 213 殘基的結構域，所以「鏈上有 template」成立而「模組摺起來」不成立。
**構築序列在四個臂裡逐字相同**，唯一的差別是餵給模型的 template 跨距。

兩道新守門：**G1** 短 template 真的被套用（RMSD —— 這是本設計最可能無聲失效的地方，
「AF3 根本沒理那 20 個殘基」長得跟「有 template 但沒影響」一模一樣）；
**G2** 模組仍然攤開（操弄檢查 —— 若短 template 竟然把結構域摺起來，該臂失去用途）。

用法：
    env/tonsilmcl/bin/python -I scripts/329_template_span.py --verify_only
    env/tonsilmcl/bin/python -I scripts/329_template_span.py --gpu 3
    env/tonsilmcl/bin/python -I scripts/329_template_span.py --score_only

結束碼：0 正常；1 守門判定作廢；2 非預期例外（不要把例外當成作廢，
步驟 323 踩過 —— `--ok-codes 0,1` 會把當掉標成 gated_void）。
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
WORK = "/var/tmp/af3_329"
IN, OUT = f"{WORK}/in", f"{WORK}/out"
JAX_CACHE = f"{WORK}/jaxcache"
PARENT_ROOT = "/var/tmp/af3_290/out"
ROOT_314 = "/var/tmp/af3_314/out"
ROOT_327 = "/var/tmp/af3_327/out"

AF3_PY = f"{BASE}/tools/af3env/bin/python"
AF3_RUN = f"{BASE}/tools/alphafold3/run_alphafold.py"
AF3_MODEL = f"{BASE}/models/alphafold3"
AF3_COMPAT = f"{BASE}/tools/cuda_compat123/usr/local/cuda-12.3/compat"
XLA_MEM_FRACTION = "1.5"     # 40 GB × 3.2（原廠建議）會超過 cgroup 的 128 GB

SEEDS = [1, 2, 3, 4]
N_PER_CELL = 20
TARGETS = ["MAFG", "MAFK"]
SPANS = [20, 60]                 # 要跑的短跨距
FULL_SPAN_CTRL = ("S213_MAFG_ctrl", "MAFG")

# G1（修訂一）：差值式 —— 絕對門檻在融合構築裡既不可達（跨距 60 的全跨距
# template 自己也只到 7.529 Å）又永遠放行（跨距 20 無 template 本來就 4.374 Å）。
# 改成：短跨距臂在自己的子段上，RMSD 必須比「同標的、無 template 的臂」低，
# 降幅 ≥「全跨距 template 在同一子段達到的降幅」的一半。
# 下面的值是預先註冊的期望值，**跑的時候由既有臂現場重算**，偏離就看得見。
G1_PREREG_REF = {20: {"baseline": 4.374, "full_span": 2.894, "margin": 0.740},
                 60: {"baseline": 14.326, "full_span": 7.529, "margin": 3.399}}
G1_MARGIN_FRACTION = 0.5
G2_MAX_MODULE_PLDDT = 60.0       # 模組仍然攤開（操弄檢查）
G3_CTRL_RETENTION = 0.7493       # 步驟 327 的 MAFG
G3_TOL = 0.02
MIN_IFACE_POS = 10
RETAIN_MIN = 0.80                # 沿用步驟 314
IFACE_P = 0.5
OCCLUSION_CUTOFF = 8.0           # 「靠近 target」的距離界

# 既有兩個端點（本支會重新量一次並存檔，不沿用印象中的數字）
REF_BINDER_PLDDT_NO_TMPL = 78.7530
REF_BINDER_DROP_FULL = 5.5324
H1_HALF_DROP = REF_BINDER_DROP_FULL / 2.0
REF_RETENTION_314 = {"MAFG": 0.9068, "MAFK": 0.9371}
REF_RETENTION_DROP_FULL = 0.1575
H2_HALF_DROP = REF_RETENTION_DROP_FULL / 2.0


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
    print("[329]", *a, flush=True)


def layout():
    """target 序列、構築序列、SPOP 片段、片段在構築裡的 0-based 起點、黏合劑長度。"""
    tseq, bseq, c, _spans = _m314.constructs()
    seq = c["S1_SPOP"][0]
    spop, _ = _m314.spop_fragment()
    off = seq.find(spop)
    if off < 0 or seq.count(spop) != 1:
        raise SystemExit("[329] 在構築裡找不到唯一的 SPOP 片段 → 不跑")
    return tseq, seq, spop, off, len(bseq[_m314.PARENT])


def verify():
    tseq, seq, spop, off, n0 = layout()
    tca = _m327.template_ca()
    log("構築 %d aa；黏合劑段 1–%d；SPOP 模組段 %d–%d（%d aa）"
        % (len(seq), n0, off + 1, off + len(spop), len(spop)))
    for sp in SPANS + [len(spop)]:
        miss = [_m327.SPOP_UNIPROT_FROM + k for k in range(sp)
                if (_m327.SPOP_UNIPROT_FROM + k) not in tca]
        if miss:
            raise SystemExit("[329] 跨距 %d 的 template 缺 CA：%s → 不跑"
                             % (sp, miss[:5]))
        log("  跨距 %3d：queryIndices %d–%d ↔ templateIndices %d–%d（0-based）"
            % (sp, off, off + sp - 1, _m327.SPOP_UNIPROT_FROM - 1,
               _m327.SPOP_UNIPROT_FROM - 2 + sp))
    log("G0 過：三個跨距的 template 殘基 CA 都在")
    return tseq, seq, spop, off, n0


def plan():
    out = []
    for sp in SPANS:
        for t in TARGETS:
            out.append(("S%03d_%s" % (sp, t), sp, t))
    out.append((FULL_SPAN_CTRL[0], None, FULL_SPAN_CTRL[1]))   # None = 全跨距
    return out


def write_input(name, tseq_t, seq, off, span):
    os.makedirs(IN, exist_ok=True)
    tb = _m327.tmpl_block(len(seq), off, span)
    seqs = [{"protein": {"id": "A", "sequence": tseq_t, "unpairedMsa": "",
                         "pairedMsa": "", "templates": []}},
            {"protein": {"id": "B", "sequence": seq, "unpairedMsa": "",
                         "pairedMsa": "", "templates": tb}}]
    j = {"name": name, "modelSeeds": SEEDS, "sequences": seqs,
         "dialect": "alphafold3", "version": 4}
    p = f"{IN}/{name}.json"
    json.dump(j, open(p, "w"), indent=1)
    return p


def n_done(root, name):
    return len(glob.glob(f"{root}/{name}/**/seed-*_sample-*/"
                         f"*_summary_confidences.json", recursive=True))


def run_cell(name, jpath, gpu):
    od = f"{OUT}/{name}"
    os.makedirs(od, exist_ok=True)
    os.makedirs(JAX_CACHE, exist_ok=True)
    env = dict(os.environ)
    env["LD_LIBRARY_PATH"] = AF3_COMPAT
    env["XLA_PYTHON_CLIENT_PREALLOCATE"] = "false"
    env["CUDA_VISIBLE_DEVICES"] = str(gpu)      # 卡號由排程器傳入
    env["TF_FORCE_UNIFIED_MEMORY"] = "true"
    env["XLA_CLIENT_MEM_FRACTION"] = XLA_MEM_FRACTION
    cmd = [AF3_PY, AF3_RUN, f"--json_path={jpath}", f"--output_dir={od}",
           f"--model_dir={AF3_MODEL}", f"--jax_compilation_cache_dir={JAX_CACHE}",
           "--run_data_pipeline=false", "--run_inference=true"]
    lg = f"{RES}/329_run_{name}.log"
    with open(lg, "w") as fh:
        rc = subprocess.call(cmd, env=env, stdout=fh, stderr=subprocess.STDOUT)
    got = n_done(OUT, name)
    if rc != 0 or got < N_PER_CELL:
        log("  %s 失敗 rc=%d，樣本 %d/%d，見 %s" % (name, rc, got, N_PER_CELL, lg))
        return False
    log("  %s 完成（%d 樣本）" % (name, got))
    return True


def do_run(gpu):
    tseq, seq, spop, off, _n0 = verify()
    bad = []
    for name, span, t in plan():
        if n_done(OUT, name) >= N_PER_CELL:
            log("  %s 已有 %d 樣本，跳過" % (name, n_done(OUT, name)))
            continue
        sp = len(spop) if span is None else span
        if not run_cell(name, write_input(name, tseq[t], seq, off, sp), gpu):
            bad.append(name)
    if bad:
        log("失敗的格：%s" % bad)
        return 1
    return 0


def all_atoms(cif):
    """全原子（不只 CA）：{鏈: [(殘基號, (x,y,z))]}。AF3 的 cif 是 18 欄。"""
    d = {}
    with open(cif) as fh:
        for line in fh:
            if not line.startswith("ATOM"):
                continue
            f = line.split()
            if len(f) < 18:
                continue
            try:
                d.setdefault(f[6], []).append(
                    (int(f[8]), (float(f[10]), float(f[11]), float(f[12]))))
            except (ValueError, IndexError):
                continue
    return d


def cifs_of(root, cell):
    out = []
    for d in sorted(glob.glob(f"{root}/{cell}/*")):
        if os.path.isdir(d):
            out += sorted(glob.glob(f"{d}/seed-*_sample-*/*_model.cif"))
    return out


def per_sample(root, cell, off, n0, n_mod, span, tca):
    """逐樣本量：黏合劑 pLDDT、模組 pLDDT、各子段對 template 的 RMSD、遮蔽量。

    **RMSD 對每一個子段都算，不只算這一格自己的跨距** —— 差值式的 G1 需要
    「無 template 的臂在同一個子段上」的值當基線，而那一格自己沒有 template。
    """
    rows = []
    tgt_full = np.asarray([tca[_m327.SPOP_UNIPROT_FROM + k] for k in range(n_mod)],
                          float)
    for cif in cifs_of(root, cell):
        at = all_atoms(cif)
        if "A" not in at or "B" not in at:
            continue
        A = np.asarray([x for _i, x in at["A"]], float)
        bnd = np.asarray([x for i, x in at["B"] if 1 <= i <= n0], float)
        mod = np.asarray([x for i, x in at["B"]
                          if off + 1 <= i <= off + n_mod], float)
        bx, bpl, _ = _m327.ca_and_plddt(cif, "B", 1, n0)
        mx, mpl, _ = _m327.ca_and_plddt(cif, "B", off + 1, off + n_mod)
        if len(bpl) != n0 or len(mpl) != n_mod or not len(A):
            continue
        dm = np.sqrt(((mod[:, None, :] - A[None, :, :]) ** 2).sum(-1))
        rec = {}
        for sp in SPANS + [n_mod]:
            sx, _p, _n = _m327.ca_and_plddt(cif, "B", off + 1, off + sp)
            rec["rmsd_s%03d" % sp] = (_m327.kabsch_rmsd(sx, tgt_full[:sp])
                                      if len(sx) == sp else float("nan"))
        rec.update({
            "binder_plddt": float(np.mean(bpl)),
            "module_plddt": float(np.mean(mpl)),
            "span_rmsd": (rec.get("rmsd_s%03d" % span, float("nan"))
                          if span else float("nan")),
            "module_full_rmsd": _m327.kabsch_rmsd(mx, tgt_full),
            "min_dist_module_target": float(dm.min()),
            "n_module_atoms_near_target": int((dm.min(axis=1)
                                               < OCCLUSION_CUTOFF).sum()),
            "centroid_dist_module_binder": float(
                np.linalg.norm(mod.mean(axis=0) - bnd.mean(axis=0))),
        })
        rows.append(rec)
    return pd.DataFrame(rows)


def summarise(df, key):
    if not len(df) or df[key].isna().all():
        return {"n": 0}
    v = df[key].dropna().to_numpy(float)
    sh = _m306.shape(v)
    return {"mean": float(v.mean()), "sd": sh["sd"], "n": int(len(v)),
            "range": float(np.ptp(v)), "max_gap": sh["max_gap"],
            "main_sd": sh["main_sd"], "gap_over_main_sd": sh["gap_over_main_sd"],
            "gap_crit_95": sh["gap_crit_95"],
            "multimodal": bool(sh["suspected_multimodal"])}


def retention(root, cell, target, n0):
    par = _m314.contact_profile(PARENT_ROOT, f"{target}__{_m314.PARENT}", 0, n0)
    if par is None:
        return None
    pprof, n_seeds_par = par[0], par[1]
    iface = np.where(pprof >= IFACE_P)[0]
    cur = _m314.contact_profile(root, cell, 0, n0)
    if cur is None:
        return None
    prof, n_seeds, per, varies = cur
    base = float(pprof[iface].mean())
    val = float(prof[iface].mean())
    return {"n_iface_pos": int(len(iface)), "parent_iface_contact": base,
            "iface_contact": val,
            "retention": val / base if base else float("nan"),
            "n_seeds": n_seeds, "n_seeds_parent": n_seeds_par,
            "within_seed_varies": varies,
            "per_seed_values": [float(x) for x in per],
            "per_seed_range": float(np.ptp(per)),
            "per_seed_sd": (float(np.std(per, ddof=1)) if len(per) > 1
                            else float("nan"))}


def judge(outstem):
    tseq, seq, spop, off, n0 = layout()
    n_mod = len(spop)
    tca = _m327.template_ca()
    out = {"prereg": "results/329_PREREGISTRATION.md", "model": "AlphaFold3",
           "question": ("保留率的下降是「模組摺起來」造成的，還是「這條鏈上有"
                        "template」造成的 —— 步驟 327 的稽核自承分不開這兩者"),
           "design": ("template 跨距當自變數；20／60 個殘基摺不成 213 殘基的"
                      "結構域，所以鏈上有 template 而模組仍攤開。"
                      "構築序列在四個臂裡逐字相同"),
           "metric": ("主要量：母體界面位置上的接觸機率保留率（per-seed，有效 "
                      "n = 4，第 157 列）；次要量：黏合劑段 1–%d 的平均 pLDDT"
                      "（per-sample，n = 20）" % n0),
           "cutoff_occlusion_angstrom": OCCLUSION_CUTOFF,
           "arms": {}, "gates": {}, "rows": []}

    def write(rc):
        json.dump(out, open(f"{outstem}.json", "w"), indent=2,
                  ensure_ascii=False, default=str)
        return rc

    # --- 覆蓋度（G4）---
    missing = [n for n, _s, _t in plan() if n_done(OUT, n) < N_PER_CELL]
    out["gates"]["G4_coverage"] = {"missing": missing,
                                   "pass": bool(not missing)}
    if missing:
        out["verdict"] = {"call": "VOID_incomplete", "missing": missing}
        log("*** VOID_incomplete：%s ***" % "、".join(missing))
        return write(1)

    # --- 四個臂：兩個既有端點 ＋ 本批 ---
    arms = []
    for t in TARGETS:
        arms.append(("span000_%s" % t, 0, t, ROOT_314, "%s__S1_SPOP" % t, None))
    for sp in SPANS:
        for t in TARGETS:
            arms.append(("span%03d_%s" % (sp, t), sp, t, OUT,
                         "S%03d_%s" % (sp, t), sp))
    for t in TARGETS:
        arms.append(("span213_%s_327" % t, n_mod, t, ROOT_327, "P1_%s" % t,
                     n_mod))
    arms.append(("span213_MAFG_ctrl", n_mod, "MAFG", OUT, FULL_SPAN_CTRL[0],
                 n_mod))

    frames = {}
    for key, sp, t, root, cell, tspan in arms:
        if n_done(root, cell) < N_PER_CELL:
            log("  臂 %s 的來源 %s/%s 只有 %d 樣本 → 跳過（不當作零）"
                % (key, root, cell, n_done(root, cell)))
            continue
        df = per_sample(root, cell, off, n0, n_mod, tspan, tca)
        frames[key] = df
        rec = {"template_span": sp, "target": t, "source_root": root,
               "cell": cell, "n_samples": int(len(df)),
               "binder_plddt": summarise(df, "binder_plddt"),
               "module_plddt": summarise(df, "module_plddt"),
               "span_rmsd": summarise(df, "span_rmsd"),
               "rmsd_by_span": {"s%03d" % sp: summarise(df, "rmsd_s%03d" % sp)
                                for sp in SPANS + [n_mod]},
               "module_full_rmsd": summarise(df, "module_full_rmsd"),
               "min_dist_module_target": summarise(df, "min_dist_module_target"),
               "n_module_atoms_near_target": summarise(
                   df, "n_module_atoms_near_target"),
               "centroid_dist_module_binder": summarise(
                   df, "centroid_dist_module_binder")}
        r = retention(root, cell, t, n0)
        if r is None:
            out["verdict"] = {"call": "VOID_incomplete",
                              "missing": ["%s 的保留率" % key]}
            return write(1)
        rec["retention"] = r
        out["arms"][key] = rec
        out["rows"].append({
            "arm": key, "template_span": sp, "target": t,
            "binder_plddt": rec["binder_plddt"].get("mean"),
            "binder_plddt_sd": rec["binder_plddt"].get("sd"),
            "module_plddt": rec["module_plddt"].get("mean"),
            "span_rmsd": rec["span_rmsd"].get("mean"),
            "atoms_near_target": rec["n_module_atoms_near_target"].get("mean"),
            "retention": r["retention"], "n_iface_pos": r["n_iface_pos"]})

    df_all = pd.DataFrame(out["rows"])
    df_all.to_csv(f"{outstem}.csv", index=False)
    log("\n臂別摘要：")
    for r in out["rows"]:
        log("  %-20s 跨距 %3d %-5s | 黏合劑 pLDDT %7.4f | 模組 pLDDT %7.4f "
            "| 段 RMSD %6s | 8Å 內原子 %6.2f | 保留率 %.4f"
            % (r["arm"], r["template_span"], r["target"], r["binder_plddt"],
               r["module_plddt"],
               ("%.3f" % r["span_rmsd"]) if (r["span_rmsd"] is not None
                                             and r["span_rmsd"] == r["span_rmsd"])
               else "n/a",
               r["atoms_near_target"], r["retention"]))

    # --- G5 界面支撐 ---
    thin = [k for k, v in out["arms"].items()
            if v["retention"]["n_iface_pos"] < MIN_IFACE_POS]
    out["gates"]["G5_iface_support"] = {"min_positions": MIN_IFACE_POS,
                                        "failing": thin,
                                        "pass": bool(not thin)}
    if thin:
        out["verdict"] = {"call": "VOID_no_iface_support", "failing": thin}
        log("*** VOID_no_iface_support：%s ***" % thin)
        return write(1)

    # --- G3 批次對照 ---
    ctrl = out["arms"].get("span213_MAFG_ctrl", {}).get("retention", {})
    cv = ctrl.get("retention", float("nan"))
    ok3 = bool(abs(cv - G3_CTRL_RETENTION) <= G3_TOL)
    out["gates"]["G3_batch_control"] = {
        "ctrl_retention": cv, "target_327": G3_CTRL_RETENTION,
        "tolerance": G3_TOL, "deviation": float(cv - G3_CTRL_RETENTION),
        "pass": ok3,
        "why": "跨距 0 與 213 兩個端點借自別批，批次不符就整步不可比"}
    log("G3 批次對照：重跑的跨距 213 MAFG 保留率 %.4f，327 是 %.4f（容差 %.2f）→ %s"
        % (cv, G3_CTRL_RETENTION, G3_TOL, "過" if ok3 else "**不過**"))
    if not ok3:
        out["verdict"] = {"call": "VOID_batch_mismatch"}
        log("*** 判定：VOID_batch_mismatch —— 整步不解讀 ***")
        return write(1)

    # --- G1 短 template 真的被套用 ---
    g1 = {}
    for sp in SPANS:
        col = "s%03d" % sp
        for t in TARGETS:
            k = "span%03d_%s" % (sp, t)
            if k not in out["arms"]:
                continue

            def _m(arm):
                return out["arms"].get(arm, {}).get("rmsd_by_span", {}).get(
                    col, {}).get("mean", float("nan"))

            base, full = _m("span000_%s" % t), _m("span213_%s_327" % t)
            obs = _m(k)
            margin = (base - full) * G1_MARGIN_FRACTION
            red = base - obs
            pr = G1_PREREG_REF.get(sp, {})
            g1[k] = {
                "sub_span": sp, "baseline_no_template": base,
                "full_span_template": full, "observed": obs,
                "reduction": float(red), "required_margin": float(margin),
                "prereg_baseline": pr.get("baseline"),
                "prereg_full_span": pr.get("full_span"),
                "prereg_margin": pr.get("margin"),
                "margin_deviation_from_prereg": (
                    float(margin - pr["margin"]) if pr.get("margin") else None),
                "pass": bool(margin > 0 and red == red and red >= margin)}
    applied = [k for k, v in g1.items() if v["pass"]]
    out["gates"]["G1_template_applied"] = {
        "rule": ("差值式：RMSD 相對同標的無 template 臂的降幅，必須 ≥ 全跨距"
                 "template 在同一子段達到的降幅的一半（修訂一）"),
        "margin_fraction": G1_MARGIN_FRACTION,
        "per_arm": g1, "applied_arms": applied, "pass": bool(applied),
        "why": ("20 個殘基的 template 可能被 AF3 忽略，而「被忽略」與"
                "「有 template 但沒影響」長得一樣。絕對門檻在融合構築裡"
                "行不通：對跨距 60 不可達、對跨距 20 永遠放行")}
    for k, v in g1.items():
        log("G1 %s：子段 %d 的 RMSD %.3f Å（無 template %.3f、全跨距 %.3f）"
            "｜降幅 %.3f，要求 ≥ %.3f → %s"
            % (k, v["sub_span"], v["observed"], v["baseline_no_template"],
               v["full_span_template"], v["reduction"], v["required_margin"],
               "過" if v["pass"] else "**不過，該臂排除**"))
    if not applied:
        out["verdict"] = {"call": "VOID_template_never_applied"}
        log("*** 判定：VOID_template_never_applied —— 沒有任何短跨距臂可解讀 ***")
        return write(1)

    # --- G2 模組仍然攤開（操弄檢查）---
    g2 = {}
    for k in applied:
        m = out["arms"][k]["module_plddt"].get("mean", float("nan"))
        g2[k] = {"module_plddt": m, "max_allowed": G2_MAX_MODULE_PLDDT,
                 "pass": bool(m == m and m < G2_MAX_MODULE_PLDDT)}
    folded = [k for k, v in g2.items() if not v["pass"]]
    out["gates"]["G2_module_still_extended"] = {
        "per_arm": g2, "folded_arms": folded, "pass": bool(not folded),
        "why": ("若短 template 把整個結構域摺起來了，該臂就不是"
                "「有 template、模組沒摺」，失去用途")}
    for k, v in g2.items():
        log("G2 %s：模組段 pLDDT %.4f（上限 %.1f）→ %s"
            % (k, v["module_plddt"], G2_MAX_MODULE_PLDDT,
               "過（仍攤開）" if v["pass"] else "**不過，模組被摺起來了**"))
    if folded:
        out["verdict"] = {"call": "VOID_short_template_folded_module",
                          "folded": folded}
        log("*** 判定：VOID_short_template_folded_module —— 整步不解讀 ***")
        return write(1)

    # --- H1／H2：在模組還攤開的跨距上，黏合劑 pLDDT 與保留率掉了多少 ---
    usable = [k for k in applied if k in g2 and g2[k]["pass"]]
    h1, h2 = {}, {}
    for k in usable:
        t = out["arms"][k]["target"]
        b0 = out["arms"].get("span000_%s" % t, {}).get(
            "binder_plddt", {}).get("mean", float("nan"))
        r0 = out["arms"].get("span000_%s" % t, {}).get(
            "retention", {}).get("retention", float("nan"))
        bd = b0 - out["arms"][k]["binder_plddt"]["mean"]
        rd = r0 - out["arms"][k]["retention"]["retention"]
        sd0 = out["arms"].get("span000_%s" % t, {}).get(
            "binder_plddt", {}).get("sd", float("nan"))
        h1[k] = {"binder_plddt_drop": float(bd),
                 "half_of_full_span_drop": H1_HALF_DROP,
                 "drop_in_within_cell_sd": float(bd / sd0) if sd0 else None,
                 "reaches_half": bool(bd >= H1_HALF_DROP)}
        h2[k] = {"retention_drop": float(rd),
                 "half_of_full_span_drop": H2_HALF_DROP,
                 "reaches_half": bool(rd >= H2_HALF_DROP),
                 "retention": out["arms"][k]["retention"]["retention"],
                 "above_threshold": bool(
                     out["arms"][k]["retention"]["retention"] >= RETAIN_MIN)}
    out["H1_binder_degradation_without_folding"] = h1
    out["H2_retention_drop_without_folding"] = h2

    # H4：遮蔽量在各跨距上動不動
    occ = {k: out["arms"][k]["n_module_atoms_near_target"].get("mean")
           for k in out["arms"]}
    out["H4_occlusion_by_span"] = {
        "atoms_near_target": occ,
        "note": ("若遮蔽量在各跨距上都不動，遮蔽說在本資料上沒有支持；"
                 "但這是模型預測的構型，不是真實分子")}

    # V7：兩種尺度都寫，並說明為什麼黏合劑 pLDDT 換尺度
    out["V7_scale"] = {
        "retention": {"effect": H2_HALF_DROP, "known_detectable": 0.667,
                      "ratio": H2_HALF_DROP / 0.667},
        "binder_plddt_vs_template_gain": {
            "effect": H1_HALF_DROP, "known_detectable": 51.2492,
            "ratio": H1_HALF_DROP / 51.2492,
            "note": "比值 < 0.10，所以不用這個參照"},
        "binder_plddt_vs_within_cell_sd": {
            "effect": H1_HALF_DROP,
            "known_detectable": out["arms"].get("span000_MAFG", {}).get(
                "binder_plddt", {}).get("sd"),
            "note": "改用同一批資料的格內 sd，合法且不循環"}}

    # 觀測到的尺度（上面的 V7_scale 記的是「門檻」，稽核要引用的是「實測效應」）
    obs = {}
    for k in usable:
        obs[k] = {
            "retention_drop": h2[k]["retention_drop"],
            "known_detectable": 0.667,
            "ratio_vs_known_detectable": h2[k]["retention_drop"] / 0.667,
            "binder_plddt_drop": h1[k]["binder_plddt_drop"],
            "binder_drop_in_within_cell_sd": h1[k]["drop_in_within_cell_sd"]}
    out["V7_scale_observed"] = {
        "per_arm": obs,
        "note": ("保留率用步驟 314 的真頭／打亂頭之差 0.667 當已知可偵測效應；"
                 "黏合劑 pLDDT 的那個參照比值 < 0.10，所以改用格內 sd（預先註冊第 7 節）")}
    # 每個標的「相對自己全跨距降幅」的一半 —— 預先註冊把門檻寫成 MAFG 推出的固定值，
    # 這一欄是**事後**的逐標的版本，只作紀錄，不改判定。
    out["posthoc_per_target_half"] = {
        "not_preregistered": True,
        "MAFK": {"own_full_span_drop": 0.0844, "own_half": 0.0422,
                 "observed_drop": h2.get("span060_MAFK", {}).get("retention_drop"),
                 "would_reach": bool(h2.get("span060_MAFK", {}).get(
                     "retention_drop", 0) >= 0.0422)},
        "why": ("註冊寫的是「相對 78.7530 的降幅 ≥ 5.5324 的一半」與「0.1575 的一半」，"
                "兩個基準都是 MAFG 的，所以 H1／H2 如註冊是 MAFG 的判定；"
                "MAFK 用同一個固定值比較是規格不精確之處，逐標的版本列在這裡供參")}

    reaches_h1 = [k for k, v in h1.items() if v["reaches_half"]]
    reaches_h2 = [k for k, v in h2.items() if v["reaches_half"]]
    if reaches_h1 or reaches_h2:
        call = "degradation_does_not_require_folding"
        meaning = ("在模組還攤開的跨距上，黏合劑 pLDDT 或保留率就已經掉了"
                   "全跨距降幅的一半以上 —— 所以步驟 327 把下降歸因給"
                   "「模組摺起來擋住界面」**有混淆**，第 178 列與 2.55 節的"
                   "歸因要改寫，2.47 節的收窄要重新評估。"
                   "數值不變，改的是歸因")
    else:
        call = "degradation_requires_folding"
        meaning = ("短跨距的 template 被套用了（G1 過）、模組仍攤開（G2 過），"
                   "而黏合劑 pLDDT 與保留率都沒有掉到一半 —— 所以下降確實"
                   "要模組摺起來才發生，步驟 327 的歸因**被強化**")
    out["verdict"] = {"call": call, "meaning": meaning,
                      "usable_arms": usable,
                      "arms_reaching_half_H1": reaches_h1,
                      "arms_reaching_half_H2": reaches_h2}
    log("\n判定：%s\n%s" % (call, meaning))
    log("\n*** 還沒完 —— 要寫 results/329_CONCLUSION_AUDIT.md 並通過 "
        "scripts/313_conclusion_audit.py --check 才可以把結論說出去 ***")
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
            raise SystemExit("[329] 要 --gpu（由排程器用 {GPU} 傳入）")
        rc = do_run(a.gpu)
        if rc:
            return rc
    return judge(f"{RES}/329_template_span")


if __name__ == "__main__":
    try:
        sys.exit(main())
    except SystemExit:
        raise
    except Exception:
        traceback.print_exc()
        sys.exit(2)      # 2 = 非預期例外，不是守門作廢
