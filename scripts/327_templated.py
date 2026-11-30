#!/usr/bin/env python
"""步驟 327：把 SPOP 模組摺起來之後，它還擋不擋在界面上。

規則來自 `results/327_PREREGISTRATION.md`。

第 167 列的替代解釋：步驟 314 的「SPOP 勝出」可能是因為 AF3 把那 213 個殘基
擺成一團沒結構的東西、所以不擋在界面上。步驟 324／325 證明**換模型答不了**
（兩個 MSA-free 工具都摺不出來，而 AFDB 用完整 MSA 是 90.0）。
所以本支在**同一個模型裡**把模組摺起來（餵 AFDB 的結構當 template），
再用**與步驟 314 逐字相同**的指標與門檻量一次保留率。

兩道可失敗的守門：**G1** template 讓 pLDDT 升起來；
**G3** 預測真的靠近 template（RMSD，與信心分數無關的獨立檢查）。

用法：
    env/tonsilmcl/bin/python -I scripts/327_templated.py --verify_only
    env/tonsilmcl/bin/python -I scripts/327_templated.py --gpu 2
    env/tonsilmcl/bin/python -I scripts/327_templated.py --score_only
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
WORK = "/var/tmp/af3_327"
IN, OUT = f"{WORK}/in", f"{WORK}/out"
PARENT_ROOT = "/var/tmp/af3_290/out"
TEMPLATE_CIF = f"{BASE}/data/structures/AF-O43791.cif"

AF3_PY = f"{BASE}/tools/af3env/bin/python"
AF3_RUN = f"{BASE}/tools/alphafold3/run_alphafold.py"
AF3_MODEL = f"{BASE}/models/alphafold3"
AF3_COMPAT = f"{BASE}/tools/cuda_compat123/usr/local/cuda-12.3/compat"

SMAF = ["MAFG", "MAFK", "MAFF"]
SEEDS = [1, 2, 3, 4]
N_PER_CELL = 20
SPOP_UNIPROT_FROM = 162          # 片段在 UniProt 上的起點（template 的對應基準）
G1_MIN_PLDDT = 60.0             # template 生效：相對步驟 324 的 40.6 提升 ≥ 19.4
G3_MAX_RMSD = 5.0               # template 真的被用上
RETAIN_MIN = 0.80               # 沿用步驟 314
IFACE_P = 0.5                   # 沿用步驟 314
MIN_IFACE_POS = 10              # 沿用步驟 314
# 步驟 314 未加 template 的參考值
REF_314 = {"MAFG": 0.9068, "MAFK": 0.9371, "MAFF": 0.9490}
REF_324_MONO_PLDDT = 40.6
BATCH_TOL = 0.02

_sp = _u.spec_from_file_location("_m314", f"{BASE}/scripts/314_fusion2.py")
_m314 = _u.module_from_spec(_sp)
try:
    _sp.loader.exec_module(_m314)
except SystemExit:
    pass

_sp6 = _u.spec_from_file_location("_m306", f"{BASE}/scripts/306_gate_validator.py")
_m306 = _u.module_from_spec(_sp6)
try:
    _sp6.loader.exec_module(_m306)
except SystemExit:
    pass


def log(*a):
    print("[327]", *a, flush=True)


def template_ca():
    """AFDB template 的 CA 座標，依 UniProt 殘基編號。"""
    out = {}
    with open(TEMPLATE_CIF) as fh:
        for line in fh:
            if not line.startswith("ATOM"):
                continue
            f = line.split()
            if len(f) < 13 or f[3] != "CA":
                continue
            try:
                out[int(f[8])] = (float(f[10]), float(f[11]), float(f[12]))
            except (ValueError, IndexError):
                continue
    return out


def layout():
    """回傳 target 序列、構築序列、以及 SPOP 片段在構築裡的 0-based 起點。

    **偏移由程式定位，不寫死** —— 步驟 318 後來補了起始甲硫胺酸、構築長度變成 323，
    而本步驟必須與步驟 314 的 322 殘基版本比，所以一律用 314 的 constructs()。
    """
    tseq, bseq, c, spans = _m314.constructs()
    seq = c["S1_SPOP"][0]
    spop, _ = _m314.spop_fragment()
    i = seq.find(spop)
    if i < 0 or seq.count(spop) != 1:
        raise SystemExit("[327] 在構築裡找不到唯一的 SPOP 片段 → 不跑")
    return tseq, seq, spop, i


def verify():
    tseq, seq, spop, off = layout()
    tca = template_ca()
    log("構築 %d 殘基；SPOP 片段 %d aa 在 0-based 第 %d 位（1-based %d–%d）"
        % (len(seq), len(spop), off, off + 1, off + len(spop)))
    # template 的那一段序列必須與片段逐字相同
    three2one = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
                 "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
                 "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
                 "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V"}
    names = {}
    with open(TEMPLATE_CIF) as fh:
        for line in fh:
            if line.startswith("ATOM"):
                f = line.split()
                if f[3] == "CA":
                    names[int(f[8])] = three2one.get(f[5], "X")
    tmpl_seq = "".join(names.get(SPOP_UNIPROT_FROM + k, "X")
                       for k in range(len(spop)))
    if tmpl_seq != spop:
        raise SystemExit("[327] template 的 %d–%d 與片段不同 → 不跑"
                         % (SPOP_UNIPROT_FROM,
                            SPOP_UNIPROT_FROM + len(spop) - 1))
    missing = [SPOP_UNIPROT_FROM + k for k in range(len(spop))
               if (SPOP_UNIPROT_FROM + k) not in tca]
    if missing:
        raise SystemExit("[327] template 缺這些殘基的 CA：%s → 不跑" % missing[:5])
    log("G0 過：template 的 %d–%d 與片段逐字相同，%d 個 CA 全在"
        % (SPOP_UNIPROT_FROM, SPOP_UNIPROT_FROM + len(spop) - 1, len(spop)))
    log("   對應：queryIndices %d–%d ↔ templateIndices %d–%d（0-based）"
        % (off, off + len(spop) - 1, SPOP_UNIPROT_FROM - 1,
           SPOP_UNIPROT_FROM - 2 + len(spop)))
    return tseq, seq, spop, off


def tmpl_block(n_query, off, n_frag):
    """AF3 的 templates 欄位。索引都是 0-based。"""
    qi = list(range(off, off + n_frag))
    ti = list(range(SPOP_UNIPROT_FROM - 1, SPOP_UNIPROT_FROM - 1 + n_frag))
    assert len(qi) == len(ti) and max(qi) < n_query
    return [{"mmcifPath": TEMPLATE_CIF, "queryIndices": qi,
             "templateIndices": ti}]


def write_input(name, chains):
    """chains: [(id, sequence, templates_or_None)]"""
    os.makedirs(IN, exist_ok=True)
    seqs = []
    for cid, s, tm in chains:
        seqs.append({"protein": {"id": cid, "sequence": s, "unpairedMsa": "",
                                 "pairedMsa": "", "templates": tm or []}})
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
    env["CUDA_VISIBLE_DEVICES"] = str(gpu)      # 卡號由排程器傳入
    cmd = [AF3_PY, AF3_RUN, f"--json_path={jpath}", f"--output_dir={od}",
           f"--model_dir={AF3_MODEL}",
           "--run_data_pipeline=false", "--run_inference=true"]
    lg = f"{RES}/327_run_{name}.log"
    with open(lg, "w") as fh:
        rc = subprocess.call(cmd, env=env, stdout=fh, stderr=subprocess.STDOUT)
    got = n_done(name)
    if rc != 0 or got < N_PER_CELL:
        log("  %s 失敗 rc=%d，樣本 %d/%d，見 %s" % (name, rc, got, N_PER_CELL, lg))
        return False
    log("  %s 完成（%d 樣本）" % (name, got))
    return True


def do_run(gpu):
    tseq, seq, spop, off = verify()
    plan = [("P0_spop_templated",
             [("A", spop, tmpl_block(len(spop), 0, len(spop)))])]
    for t in SMAF:
        plan.append(("P1_%s" % t,
                     [("A", tseq[t], None),
                      ("B", seq, tmpl_block(len(seq), off, len(spop)))]))
    bad = []
    for name, chains in plan:
        if n_done(name) >= N_PER_CELL:
            log("  %s 已有 %d 樣本，跳過" % (name, n_done(name)))
            continue
        if not run_cell(name, write_input(name, chains), gpu):
            bad.append(name)
    if bad:
        log("失敗的格：%s" % bad)
        return 1
    return 0


def pick(root, name):
    ds = sorted([d for d in glob.glob(f"{root}/{name}/*") if os.path.isdir(d)],
                key=os.path.getmtime, reverse=True)
    for d in ds:
        if len(glob.glob(f"{d}/seed-*_sample-*/"
                         f"*_summary_confidences.json")) >= N_PER_CELL:
            return d
    return ds[0] if ds else None


def ca_and_plddt(cif, chain, lo=None, hi=None):
    """AF3 的 cif：18 欄，3=原子名、6=鏈、8=殘基序號、10/11/12=xyz、14=pLDDT。"""
    xyz, pl, num = [], [], []
    with open(cif) as fh:
        for line in fh:
            if not line.startswith("ATOM"):
                continue
            f = line.split()
            if len(f) < 18 or f[3] != "CA" or f[6] != chain:
                continue
            try:
                i = int(f[8])
            except (ValueError, IndexError):
                continue
            if lo is not None and not (lo <= i <= hi):
                continue
            try:
                xyz.append([float(f[10]), float(f[11]), float(f[12])])
                pl.append(float(f[14]))
                num.append(i)
            except (ValueError, IndexError):
                continue
    return np.asarray(xyz, float), np.asarray(pl, float), num


def kabsch_rmsd(P, Q):
    """剛體最佳疊合後的 RMSD。"""
    if len(P) != len(Q) or len(P) < 3:
        return float("nan")
    P = P - P.mean(axis=0)
    Q = Q - Q.mean(axis=0)
    V, _S, W = np.linalg.svd(P.T @ Q)
    d = np.sign(np.linalg.det(V @ W))
    D = np.diag([1.0, 1.0, d])
    R = V @ D @ W
    return float(np.sqrt(np.mean(np.sum((P @ R - Q) ** 2, axis=1))))


def judge(outstem):
    tseq, seq, spop, off = layout()
    tca = template_ca()
    out = {"prereg": "results/327_PREREGISTRATION.md", "model": "AlphaFold3",
           "question": ("把 SPOP 模組用 AFDB 的結構當 template 摺起來之後，"
                        "它還擋不擋在界面上 —— 這一步回答誠實清單第 167 列"),
           "template": {"file": "data/structures/AF-O43791.cif",
                        "source": "AlphaFold DB v6（完整 MSA）",
                        "uniprot_from": SPOP_UNIPROT_FROM,
                        "n_residues": len(spop)},
           "metric": ("母體界面位置上的接觸機率保留率，門檻與界面定義"
                      "與步驟 314 逐字相同；contact_probs 是 per-seed，"
                      "所以保留率的有效 n = 4（第 157 列）"),
           "ref_314_no_template": REF_314, "gates": {}, "rows": []}

    def write(rc):
        json.dump(out, open(f"{outstem}.json", "w"), indent=2, ensure_ascii=False)
        return rc

    missing = [n for n in ["P0_spop_templated"] + ["P1_%s" % t for t in SMAF]
               if n_done(n) < N_PER_CELL]
    out["coverage"] = {"missing": missing}
    if missing:
        out["verdict"] = {"call": "VOID_incomplete", "missing": missing}
        log("*** VOID_incomplete：%s ***" % "、".join(missing))
        return write(1)

    # --- G1／G3：template 生效且真的被用上 ---
    d = pick(OUT, "P0_spop_templated")
    pls, rmsds = [], []
    tgt = np.asarray([tca[SPOP_UNIPROT_FROM + k] for k in range(len(spop))],
                     float)
    for cif in sorted(glob.glob(f"{d}/seed-*_sample-*/*_model.cif")):
        xyz, pl, _num = ca_and_plddt(cif, "A")
        if len(pl) == len(spop):
            pls.append(float(np.mean(pl)))
            rmsds.append(kabsch_rmsd(xyz, tgt))
    pls, rmsds = np.asarray(pls, float), np.asarray(rmsds, float)
    sh_p, sh_r = _m306.shape(pls), _m306.shape(rmsds)
    m_pl, m_rm = float(np.mean(pls)), float(np.mean(rmsds))
    ok1, ok3 = bool(m_pl >= G1_MIN_PLDDT), bool(m_rm < G3_MAX_RMSD)
    out["gates"]["G1_template_effective"] = {
        "spop_plddt": m_pl, "min_required": G1_MIN_PLDDT,
        "ref_324_untemplated": REF_324_MONO_PLDDT, "gain": m_pl - REF_324_MONO_PLDDT,
        "n": int(len(pls)), "sd": sh_p["sd"], "range": float(np.ptp(pls)),
        "max_gap": sh_p["max_gap"], "main_sd": sh_p["main_sd"],
        "gap_over_main_sd": sh_p["gap_over_main_sd"],
        "gap_crit_95": sh_p["gap_crit_95"],
        "multimodal": bool(sh_p["suspected_multimodal"]), "pass": ok1}
    out["gates"]["G3_template_used"] = {
        "rmsd_to_template": m_rm, "max_allowed": G3_MAX_RMSD,
        "n": int(len(rmsds)), "sd": sh_r["sd"], "range": float(np.ptp(rmsds)),
        "pass": ok3,
        "why": "pLDDT 升高也可能只是模型更有信心；RMSD 直接量有沒有靠近 template"}
    log("G1 template 生效：SPOP 區段 pLDDT %.1f（門檻 %.0f，未加 template 是 %.1f，"
        "提升 %+.1f）→ %s"
        % (m_pl, G1_MIN_PLDDT, REF_324_MONO_PLDDT, m_pl - REF_324_MONO_PLDDT,
           "過" if ok1 else "**不過**"))
    log("G3 template 真的被用上：與 template 的 RMSD %.2f Å（上限 %.1f）→ %s"
        % (m_rm, G3_MAX_RMSD, "過" if ok3 else "**不過**"))
    if not ok1:
        out["verdict"] = {"call": "VOID_template_not_effective"}
        log("*** 判定：VOID_template_not_effective —— H1 不解讀 ***")
        return write(1)
    if not ok3:
        out["verdict"] = {"call": "VOID_template_not_used"}
        log("*** 判定：VOID_template_not_used —— H1 不解讀 ***")
        return write(1)

    # --- H1：沿用步驟 314 的保留率 ---
    n0 = len(_m314.constructs()[1][_m314.PARENT])
    rows = []
    for t in SMAF:
        par = _m314.contact_profile(PARENT_ROOT, f"{t}__{_m314.PARENT}", 0, n0)
        if par is None:
            out["verdict"] = {"call": "VOID_incomplete",
                              "missing": [f"{t}__{_m314.PARENT}"]}
            return write(1)
        pprof, n_seeds_par = par[0], par[1]
        iface = np.where(pprof >= IFACE_P)[0]
        # 黏合劑在 S1_SPOP 構築的最前面，所以位移是 0（SPOP 的 off 只給 template 用）
        cur = _m314.contact_profile(OUT, "P1_%s" % t, 0, n0)
        if cur is None:
            out["verdict"] = {"call": "VOID_incomplete", "missing": ["P1_%s" % t]}
            return write(1)
        prof, n_seeds, per, varies = cur
        base = float(pprof[iface].mean())
        val = float(prof[iface].mean())
        rows.append({"target": t, "n_seeds": n_seeds,
                     "n_seeds_parent": n_seeds_par,
                     "within_seed_varies": varies,
                     "n_iface_pos": int(len(iface)),
                     "parent_iface_contact": base,
                     "templated_iface_contact": val,
                     "retention": val / base if base else float("nan"),
                     "ref_314_retention": REF_314[t],
                     "delta_vs_314": (val / base if base else np.nan) - REF_314[t],
                     "per_seed_values": [float(x) for x in per],
                     # 稽核會引用逐 seed 的全距，所以存下來（不要只存原始值
                     # 再讓人自己減 —— 那就是我兩次憑印象填數字的來源）
                     "per_seed_range": float(np.ptp(per)),
                     "per_seed_sd": (float(np.std(per, ddof=1))
                                     if len(per) > 1 else float("nan"))})
    out["rows"] = rows
    df = pd.DataFrame(rows)
    df.to_csv(f"{outstem}.csv", index=False)

    thin = df[df.n_iface_pos < MIN_IFACE_POS]
    out["gates"]["G4_iface_support"] = {"pass": bool(len(thin) == 0),
                                        "min_positions": MIN_IFACE_POS}
    if len(thin):
        out["verdict"] = {"call": "VOID_no_iface_support"}
        log("*** 判定：VOID_no_iface_support ***")
        return write(1)
    # V5 的批次偏移檢查：母體參照與 314 的差
    drift = {r["target"]: r["parent_iface_contact"] for r in rows}
    out["V5_batch_drift"] = {"parent_iface_contact": drift,
                             "note": ("母體參照取自步驟 290 的既有格，與 314 相同，"
                                      "所以不會有批次偏移；本欄留作紀錄")}
    log("\nH1 保留率（門檻 %.2f）：" % RETAIN_MIN)
    for r in rows:
        log("  %-6s 加 template %.4f  ｜314 未加 %.4f  ｜變化 %+.4f  %s"
            % (r["target"], r["retention"], r["ref_314_retention"],
               r["delta_vs_314"],
               "**過**" if r["retention"] >= RETAIN_MIN else "**不過**"))
    passed = bool((df.retention >= RETAIN_MIN).all())
    out["H1"] = {"threshold": RETAIN_MIN, "pass": passed,
                 "failing": df.loc[df.retention < RETAIN_MIN,
                                   "target"].tolist()}
    out["H2_delta"] = {r["target"]: r["delta_vs_314"] for r in rows}
    out["V7_scale"] = {"known_detectable": 0.667,
                       "change_of_interest": 0.107,
                       "ratio": 0.107 / 0.667}
    out["verdict"] = {
        "call": ("alternative_explanation_excluded" if passed
                 else "spop_win_partly_artefactual"),
        "meaning": (("模組摺起來之後保留率仍然 ≥ %.2f —— 第 167 列那個"
                     "「它贏在被模型忽略」的替代解釋**被排除**；"
                     "但這只排除那一個解釋，不代表 SPOP 在細胞裡可用"
                     % RETAIN_MIN) if passed else
                    ("模組摺起來之後保留率跌破 %.2f —— 步驟 314 的「SPOP 勝出」"
                     "**確實有一部分是模組被忽略造成的**，2.47 節與第 161 列要收窄，"
                     "三個骨架的比較要在都加 template 的條件下重做" % RETAIN_MIN))}
    log("\n*** 判定：%s ***" % out["verdict"]["call"])
    log("提醒：結論要先寫 results/327_CONCLUSION_AUDIT.md 並通過 313 檢查")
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
        return judge(f"{RES}/327_templated")
    if a.gpu is None:
        ap.error("--gpu 必填（卡號由排程器傳入）")
    rc = do_run(a.gpu)
    if rc:
        return rc
    return judge(f"{RES}/327_templated")


if __name__ == "__main__":
    try:
        sys.exit(main())
    except SystemExit:
        raise
    except Exception:                                   # noqa: BLE001
        import traceback
        traceback.print_exc()
        sys.exit(2)      # 守門作廢回 1、意外崩潰回 2，排程器的標籤才誠實
