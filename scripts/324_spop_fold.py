#!/usr/bin/env python
"""步驟 324：SPOP 模組為什麼摺不出來 —— 缺二聚體夥伴、缺 CUL3，還是模型不行。

規則來自 `results/324_PREREGISTRATION.md`。

步驟 320 量到 `S1_SPOP` 裡的 SPOP 模組平均 pLDDT 只有 38.4、0% 的殘基 ≥ 70，
而 SPOP 正是步驟 314 的勝出骨架 —— 第 167 列因此記下一個未排除的替代解釋：
**「它贏在被模型忽略」**。本支去排除它。

構築邊界取自實驗結構 `data/structures/4eoz.pdb`（SPOP BTB 177–319 ＋ CUL3 NTD 20–381，
各兩份 —— 兩份這件事本身就是「缺二聚體夥伴」這個候選解釋的依據），**不自己猜**。

**G1 是決定性守門**：先單獨摺 CUL3。若 AF3 無 MSA 連這個同源序列充分、
結構研究充分的 cullin repeat 結構域都摺不出來，那麼「SPOP 摺不出來」
就不是 SPOP 的性質而是模型對這一類結構域的普遍限制，其餘比較一律不解讀。

用法：
    env/tonsilmcl/bin/python -I scripts/324_spop_fold.py --verify_only
    env/tonsilmcl/bin/python -I scripts/324_spop_fold.py --gpu 3
    env/tonsilmcl/bin/python -I scripts/324_spop_fold.py --score_only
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
UNIPROT = f"{BASE}/data/aux/uniprot"
WORK = "/var/tmp/af3_324"
IN, OUT = f"{WORK}/in", f"{WORK}/out"

AF3_PY = f"{BASE}/tools/af3env/bin/python"
AF3_RUN = f"{BASE}/tools/alphafold3/run_alphafold.py"
AF3_MODEL = f"{BASE}/models/alphafold3"
AF3_COMPAT = f"{BASE}/tools/cuda_compat123/usr/local/cuda-12.3/compat"

SEEDS = [1, 2, 3, 4]
N_PER_CELL = 20
SPOP_FROM, SPOP_TO = 162, 374      # 沿用步驟 314（含 BTB 173–297、排除 MATH 31–161）
CUL3_FROM, CUL3_TO = 20, 381       # 取自 4EOZ 的 COMPND／DBREF
G1_MIN_CUL3_PLDDT = 70.0           # 決定性守門
H1_MIN_GAIN = 15.0                 # H1：相對單體的 pLDDT 提升
G4_MIN_IPTM = 0.30                 # 介面存在性

_sp6 = _u.spec_from_file_location("_m306", f"{BASE}/scripts/306_gate_validator.py")
_m306 = _u.module_from_spec(_sp6)
try:
    _sp6.loader.exec_module(_m306)
except SystemExit:
    pass


def log(*a):
    print("[324]", *a, flush=True)


def fragment(gene, acc, n_aa, lo, hi, need=()):
    """從 UniProt JSON 取片段並驗邊界。**不手打序列。**"""
    d = json.load(open(f"{UNIPROT}/{gene}.json"))
    s = d["sequence"]["value"]
    if d.get("primaryAccession") != acc or len(s) != n_aa:
        raise SystemExit("[324] %s.json 不是預期的 %s／%d aa → 不跑"
                         % (gene, acc, n_aa))
    spans = {}
    for kind, needle, inside in need:
        hit = [f for f in d.get("features", [])
               if f["type"] == kind and needle in (f.get("description") or "")]
        if len(hit) != 1:
            raise SystemExit("[324] %s 找不到唯一的 %s「%s」→ 不跑"
                             % (gene, kind, needle))
        a = hit[0]["location"]["start"]["value"]
        b = hit[0]["location"]["end"]["value"]
        spans[needle] = (a, b)
        if inside and not (lo <= a and b <= hi):
            raise SystemExit("[324] %s 的片段 %d–%d 沒有完整包住 %s(%d–%d) → 不跑"
                             % (gene, lo, hi, needle, a, b))
        if (not inside) and not (hi < a or b < lo):
            raise SystemExit("[324] %s 的片段 %d–%d 與應排除的 %s(%d–%d) 重疊 → 不跑"
                             % (gene, lo, hi, needle, a, b))
    return s[lo - 1:hi], spans


def build():
    spop, sp_spans = fragment("SPOP", "O43791", 374, SPOP_FROM, SPOP_TO,
                              need=(("Domain", "BTB", True),
                                    ("Domain", "MATH", False)))
    cul3, _c_spans = fragment("CUL3", "Q13618", 768, CUL3_FROM, CUL3_TO)
    if len(cul3) != CUL3_TO - CUL3_FROM + 1:
        raise SystemExit("[324] CUL3 片段長度 %d ≠ %d → 不跑"
                         % (len(cul3), CUL3_TO - CUL3_FROM + 1))
    # 每一格：名稱 → [(chain_id, 序列), ...]，以及 SPOP 所在的鏈
    cells = {
        "A1_spop_mono": ([("A", spop)], ["A"]),
        "A2_spop_dimer": ([("A", spop), ("B", spop)], ["A", "B"]),
        "A3_spop_cul3": ([("A", spop), ("B", cul3)], ["A"]),
        "A4_cul3_alone": ([("A", cul3)], []),
    }
    return cells, {"spop_len": len(spop), "cul3_len": len(cul3),
                   "spop_spans": sp_spans,
                   "spop_fragment": [SPOP_FROM, SPOP_TO],
                   "cul3_fragment": [CUL3_FROM, CUL3_TO],
                   "boundaries_from": "data/structures/4eoz.pdb 的 COMPND／DBREF"}


def verify():
    cells, meta = build()
    log("SPOP 片段 %d–%d 共 %d aa（BTB %s、排除 MATH %s）"
        % (SPOP_FROM, SPOP_TO, meta["spop_len"],
           meta["spop_spans"]["BTB"], meta["spop_spans"]["MATH"]))
    log("CUL3 片段 %d–%d 共 %d aa（邊界取自 4EOZ）"
        % (CUL3_FROM, CUL3_TO, meta["cul3_len"]))
    for nm, (chains, spop_ch) in cells.items():
        log("  G3 %-16s %d 鏈、%4d 殘基，SPOP 在鏈 %s  過"
            % (nm, len(chains), sum(len(s) for _i, s in chains),
               spop_ch or "（無）"))
    return cells, meta


def write_input(name, chains):
    os.makedirs(IN, exist_ok=True)
    j = {"name": name, "modelSeeds": SEEDS,
         "sequences": [{"protein": {"id": cid, "sequence": s, "unpairedMsa": "",
                                    "pairedMsa": "", "templates": []}}
                       for cid, s in chains],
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
    lg = f"{RES}/324_run_{name}.log"
    with open(lg, "w") as fh:
        rc = subprocess.call(cmd, env=env, stdout=fh, stderr=subprocess.STDOUT)
    got = n_done(name)
    if rc != 0 or got < N_PER_CELL:
        log("  %s 失敗 rc=%d，樣本 %d/%d，見 %s" % (name, rc, got, N_PER_CELL, lg))
        return False
    log("  %s 完成（%d 樣本）" % (name, got))
    return True


def do_run(gpu, only=None):
    cells, _meta = verify()
    bad = []
    for nm, (chains, _s) in cells.items():
        if only and nm != only:
            continue
        if n_done(nm) >= N_PER_CELL:
            log("  %s 已有 %d 樣本，跳過" % (nm, n_done(nm)))
            continue
        if not run_cell(nm, write_input(nm, chains), gpu):
            bad.append(nm)
    if bad:
        log("失敗的格：%s" % bad)
        return 1
    return 0


def pick(name):
    ds = sorted([d for d in glob.glob(f"{OUT}/{name}/*") if os.path.isdir(d)],
                key=os.path.getmtime, reverse=True)
    for d in ds:
        if len(glob.glob(f"{d}/seed-*_sample-*/"
                         f"*_summary_confidences.json")) >= N_PER_CELL:
            return d
    return ds[0] if ds else None


def chain_plddt(name, chain_ids):
    """逐樣本：指定鏈的 CA pLDDT 平均。cif 第 14 欄是 B-factor（= pLDDT），共 18 欄。"""
    d = pick(name)
    if d is None:
        return np.asarray([], float)
    vals = []
    for cif in sorted(glob.glob(f"{d}/seed-*_sample-*/*_model.cif")):
        per = []
        with open(cif) as fh:
            for line in fh:
                if not line.startswith("ATOM"):
                    continue
                f = line.split()
                if len(f) < 18 or f[3] != "CA" or f[6] not in chain_ids:
                    continue
                try:
                    per.append(float(f[14]))
                except (ValueError, IndexError):
                    continue
        if per:
            vals.append(float(np.mean(per)))
    return np.asarray(vals, float)


def iptm_mean(name):
    d = pick(name)
    if d is None:
        return float("nan")
    vs = []
    for f in sorted(glob.glob(f"{d}/seed-*_sample-*/"
                              f"*_summary_confidences.json")):
        try:
            # **單鏈的格，AF3 把 `iptm` 寫成 null**（沒有介面可言），
            # 所以不能直接 float()。第一版沒防，一碰到 A1_spop_mono 就 TypeError。
            v = json.load(open(f)).get("iptm")
            if v is None:
                continue
            vs.append(float(v))
        except (OSError, ValueError, KeyError, TypeError):
            continue
    return float(np.mean(vs)) if vs else float("nan")


def judge(outstem):
    cells, meta = build()
    out = {"prereg": "results/324_PREREGISTRATION.md", "model": "AlphaFold3",
           "question": ("SPOP 模組為什麼摺不出來 —— 缺二聚體夥伴、缺 CUL3，"
                        "還是 AF3 無 MSA 對這類結構域就是不行"),
           "metric": "SPOP 區域的 CA pLDDT，20 個樣本平均（pLDDT 是 per-sample）",
           "fragments": meta, "rows": [], "gates": {}}

    def write(rc):
        json.dump(out, open(f"{outstem}.json", "w"), indent=2, ensure_ascii=False)
        return rc

    # --- G2 覆蓋 ---
    missing = [nm for nm in cells if n_done(nm) < N_PER_CELL]
    out["coverage"] = {"expected": len(cells), "missing": missing}
    if missing:
        out["verdict"] = {"call": "VOID_incomplete", "missing": missing}
        log("*** VOID_incomplete：%s ***" % "、".join(missing))
        return write(1)

    # --- G1 決定性：AF3 無 MSA 做不做得了 CUL3 ---
    cul3 = chain_plddt("A4_cul3_alone", {"A"})
    m_cul3 = float(np.mean(cul3)) if len(cul3) else float("nan")
    ok1 = bool(np.isfinite(m_cul3) and m_cul3 >= G1_MIN_CUL3_PLDDT)
    sh1 = _m306.shape(cul3) if len(cul3) else {}
    out["gates"]["G1_model_capability"] = {
        "cul3_alone_plddt": m_cul3, "min_required": G1_MIN_CUL3_PLDDT,
        "n": int(len(cul3)), "pass": ok1,
        "sd": sh1.get("sd"), "max_gap": sh1.get("max_gap"),
        "main_sd": sh1.get("main_sd"),
        "gap_over_main_sd": sh1.get("gap_over_main_sd"),
        "gap_crit_95": sh1.get("gap_crit_95"),
        "multimodal": bool(sh1.get("suspected_multimodal", False)),
        "range": [float(np.min(cul3)), float(np.max(cul3))] if len(cul3) else None,
        "shape_note": ("逐樣本範圍只有 1 分上下，所以即使被判多峰也動不了"
                       "與門檻（相差 20 分以上）的比較"),
        "why": ("CUL3 NTD 同源序列充分、結構研究充分；若連它都摺不出來，"
                "「SPOP 摺不出來」就不是 SPOP 的性質")}
    # **依註冊「其餘比較一律不解讀」，但仍把數字記下來** ——
    # 目的是檢查 G1 那句話本身成不成立：若某一臂其實很高，就表示我的
    # 判定下得太強。記錄不等於解讀，所以欄位名明寫 not_interpreted。
    arms = {}
    for nm2, (_ch2, sp2) in cells.items():
        v2 = chain_plddt(nm2, set(sp2) if sp2 else {"A"})
        if not len(v2):
            continue
        arms[nm2] = {"plddt": float(np.mean(v2)),
                     "sd": float(np.std(v2, ddof=1)),
                     "chain_measured": "SPOP" if sp2 else "CUL3",
                     "iptm": iptm_mean(nm2)}
    out["arms_recorded_not_interpreted"] = {
        "values": arms,
        "why": ("註冊規定 G1 不過就不解讀其餘比較；這裡記錄是為了檢查 G1 的"
                "敘述是否被其他臂反駁 —— 若全部同樣低，G1 的結論成立"),
        "reference_from_320": 38.4}
    log("G1 模型能力：CUL3 單獨的平均 pLDDT %.1f（門檻 %.0f）→ %s"
        % (m_cul3, G1_MIN_CUL3_PLDDT, "過" if ok1 else "**不過**"))
    if not ok1:
        out["verdict"] = {
            "call": "VOID_model_cannot_do_this_class",
            "meaning": ("AF3 無 MSA 連 CUL3 NTD 都摺不出來，所以第 167 列那個"
                        "替代解釋無法用這個方法排除；其餘比較不解讀")}
        log("*** 判定：VOID_model_cannot_do_this_class ***")
        return write(1)

    # --- 各臂的 SPOP pLDDT ---
    base = None
    for nm, (_chains, spop_ch) in cells.items():
        if not spop_ch:
            continue
        v = chain_plddt(nm, set(spop_ch))
        sh = _m306.shape(v)
        row = {"cell": nm, "n": int(len(v)),
               "spop_plddt": float(np.mean(v)), "sd": sh["sd"],
               "max_gap": sh["max_gap"], "main_sd": sh["main_sd"],
               "gap_over_main_sd": sh["gap_over_main_sd"],
               "gap_crit_95": sh["gap_crit_95"],
               "multimodal": bool(sh["suspected_multimodal"]),
               "iptm": iptm_mean(nm)}
        if nm == "A1_spop_mono":
            base = row["spop_plddt"]
        out["rows"].append(row)
    for r in out["rows"]:
        r["gain_vs_mono"] = r["spop_plddt"] - base
    df = pd.DataFrame(out["rows"])
    df.to_csv(f"{outstem}.csv", index=False)
    log("\nSPOP 區域的平均 pLDDT（相對單體的提升）：")
    for r in out["rows"]:
        log("  %-16s %5.1f  提升 %+5.1f  iptm %.3f%s"
            % (r["cell"], r["spop_plddt"], r["gain_vs_mono"], r["iptm"],
               "  （多峰）" if r["multimodal"] else ""))
    log("  （參考）步驟 320 在 S1_SPOP 構築裡量到的模組 pLDDT 是 38.4")

    # --- G4 介面存在性 ---
    d2 = df[df.cell == "A2_spop_dimer"]
    i2 = float(d2.iptm.iloc[0]) if len(d2) else float("nan")
    out["gates"]["G4_dimer_interface"] = {
        "A2_iptm": i2, "min_required": G4_MIN_IPTM,
        "interpretable": bool(np.isfinite(i2) and i2 >= G4_MIN_IPTM),
        "note": ("iptm 低於門檻表示兩條鏈沒有形成介面，那一臂的 pLDDT 比較"
                 "記錄但不下結論")}
    log("G4 二聚體介面：A2 的 iptm %.3f（門檻 %.2f）→ %s"
        % (i2, G4_MIN_IPTM,
           "可解讀" if out["gates"]["G4_dimer_interface"]["interpretable"]
           else "**不可解讀**"))

    # --- H1／H2 ---
    gains = {r["cell"]: r["gain_vs_mono"] for r in out["rows"]
             if r["cell"] != "A1_spop_mono"}
    best = max(gains, key=gains.get) if gains else None
    passed = bool(any(v >= H1_MIN_GAIN for v in gains.values()))
    out["H1"] = {"min_gain": H1_MIN_GAIN, "gains": gains,
                 "best_arm": best, "pass": passed,
                 "margin_origin": ("步驟 320 的 78.8 對 38.4 落差 40.4 點、"
                                   "步驟 314 已認定為清楚發現的 28.0 點；"
                                   "15 是後者的 54%")}
    out["H2_which_cause"] = {
        "best_arm": best,
        "reading": ("A2 最高 → 缺二聚體夥伴；A3 最高 → 缺 CUL3；"
                    "兩者都低 → 兩個解釋都不成立")}
    out["V7_scale"] = {"known_detectable": 40.4,
                       "threshold": H1_MIN_GAIN,
                       "ratio": H1_MIN_GAIN / 40.4}
    log("\nH1（提升 ≥ %.0f 點為過）：%s → %s"
        % (H1_MIN_GAIN, "、".join("%s %+.1f" % (k, v) for k, v in gains.items()),
           "**過**" if passed else "不過"))
    mono = float(df[df.cell == "A1_spop_mono"].spop_plddt.iloc[0])
    out["verdict"] = {
        "call": ("alternative_explanation_addressed" if passed
                 else "neither_partner_rescues_the_fold"),
        "mono_plddt": mono,
        "meaning": (("給了 %s 之後 SPOP 區域的 pLDDT 提升 %.1f 點 —— "
                     "所以 320 看到的低信心主要是「缺夥伴」，"
                     "**不是**「這個模組本來就沒結構」；"
                     "第 167 列那個替代解釋因此被削弱但未完全排除"
                     % (best, gains[best])) if passed else
                    ("二聚體與 CUL3 都沒有讓 SPOP 區域的 pLDDT 提升 %.0f 點，"
                     "所以第 167 列那個替代解釋**維持開放** —— "
                     "AF3 在這個模組上就是沒有解析度" % H1_MIN_GAIN))}
    log("\n*** 判定：%s ***" % out["verdict"]["call"])
    log("提醒：結論要先寫 results/324_CONCLUSION_AUDIT.md 並通過 313 檢查")
    return write(0)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gpu", type=int)
    ap.add_argument("--only")
    ap.add_argument("--verify_only", action="store_true")
    ap.add_argument("--score_only", action="store_true")
    a = ap.parse_args()
    if a.verify_only:
        verify()
        return 0
    if a.score_only:
        return judge(f"{RES}/324_spop_fold")
    if a.gpu is None:
        ap.error("--gpu 必填（卡號由排程器傳入）")
    rc = do_run(a.gpu, a.only)
    if rc:
        return rc
    return judge(f"{RES}/324_spop_fold")


if __name__ == "__main__":
    sys.exit(main())
