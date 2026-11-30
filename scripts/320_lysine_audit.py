#!/usr/bin/env python
"""步驟 320：表面賴胺酸盤點 —— 挑出可以 K→R 的位置。零新運算。

規則來自 `results/320_PREREGISTRATION.md`。

要解決的衝突：bioPROTAC 會自我泛素化、把自己的劑量吃掉，文獻的對策是把容易被
標記的賴胺酸改成精胺酸；但我們的黏合劑賴胺酸含量 10.0%（人類平均的 1.7 倍），
而必須接上的 NLS `PKKKRKV` 七個殘基裡四個是賴胺酸 —— 那些正是它能入核的原因。
D-022 查證後否決了換成 PY-NLS 的繞道（M9 是雙向穿梭訊號），
所以 **NLS 不動，只改黏合劑與 E3 模組上的賴胺酸**。本支挑出改哪些。

**座標是 per-sample 的真實 20 個樣本**（第 157 列：per-seed 的是 `contact_probs`），
所以這一步的 n = 20 成立。

用法：env/protdes/bin/python -I scripts/320_lysine_audit.py
"""
# preflight-env: env/protdes
import copy
import glob
import importlib.util as _u
import json
import os
import sys
import warnings

import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")

BASE = "/raid/jupyter-alz.ee09/Tonsil_to_MCL"
RES = f"{BASE}/results"

# 兩個構築：名稱 → (AF3 輸出根目錄, 格名, 來源步驟)
CELLS = {"S1_SPOP": ("/var/tmp/af3_314/out", "MAFG__S1_SPOP", "314"),
         "F2_RNF4_NLS": ("/var/tmp/af3_297/out", "MAFG__F2_RING_NLS", "297")}

N_SAMPLES = 20
SASA_MIN = 30.0          # 篩選 1：側鏈 SASA 門檻（慣例值，見註冊 V7）
PLDDT_MIN = 70.0         # 篩選 2：預測可信度
IFACE_BURIAL = 10.0      # 篩選 3／G2：埋藏量門檻（Å²）
NEIGH_R = 10.0           # G1：鄰居數的半徑
G1_MAX_R = -0.5          # G1：SASA 與鄰居數的相關必須低於此
G2_MIN_IFACE = 10        # G2：界面殘基數下限
G4_MIN_CANDIDATES = 5    # G4：可操作性
BACKBONE = {"N", "CA", "C", "O", "OXT"}
SASA_LADDER = (20.0, 30.0, 40.0, 50.0)   # V7：印出各門檻下的候選數

_sp6 = _u.spec_from_file_location("_m306", f"{BASE}/scripts/306_gate_validator.py")
_m306 = _u.module_from_spec(_sp6)
try:
    _sp6.loader.exec_module(_m306)
except SystemExit:
    pass


def log(*a):
    print("[320]", *a, flush=True)


def load_segments():
    """從 314／297 的構築函式取出各段邊界，**不手打**。"""
    segs = {}
    for step, path, key in (("314", "scripts/314_fusion2.py", "S1_SPOP"),
                            ("297", "scripts/297_fusion.py", "F2_RING_NLS")):
        sp = _u.spec_from_file_location("m" + step, f"{BASE}/{path}")
        m = _u.module_from_spec(sp)
        sp.loader.exec_module(m)
        got = m.constructs()
        if step == "314":
            _t, bseq, c, _spans = got
            seq, off = c[key][0], c[key][1]
        else:
            _t, bseq, c, _frag, _span = got
            seq, off = c[key], 0
        binder = bseq[m.PARENT]
        nls = m.NLS
        i_nls = seq.rfind(nls)
        if i_nls < 0:
            raise SystemExit("[320] %s 裡找不到 NLS" % key)
        name = "S1_SPOP" if step == "314" else "F2_RNF4_NLS"
        segs[name] = {"len": len(seq), "binder": (off + 1, off + len(binder)),
                      "nls": (i_nls + 1, i_nls + len(nls)),
                      "seq": seq, "linker": m.LINKER}
        log("%s：%d 殘基｜黏合劑 %d-%d｜NLS %d-%d"
            % (name, len(seq), off + 1, off + len(binder),
               i_nls + 1, i_nls + len(nls)))
    return segs


def seg_of(pos, seg):
    if seg["binder"][0] <= pos <= seg["binder"][1]:
        return "binder"
    if seg["nls"][0] <= pos <= seg["nls"][1]:
        return "NLS"
    return "module_or_linker"


def per_model(cif):
    """一個模型：回傳 chain B 每個殘基的側鏈 SASA、埋藏量、pLDDT、鄰居數。"""
    from Bio.PDB import MMCIFParser
    from Bio.PDB.SASA import ShrakeRupley
    st = MMCIFParser(QUIET=True).get_structure("x", cif)[0]
    ids = [c.id for c in st]
    if "A" not in ids or "B" not in ids:
        return None
    sr = ShrakeRupley()

    def sidechain_sasa(chain):
        out = {}
        for r in chain:
            v = sum(a.sasa for a in r if a.get_id() not in BACKBONE)
            out[r.id[1]] = float(v)
        return out

    sr.compute(st, level="A")
    bound = sidechain_sasa(st["B"])
    alone = copy.deepcopy(st["B"])
    sr.compute(alone, level="A")
    free = sidechain_sasa(alone)

    # pLDDT：CA 的 B-factor
    plddt, resname, centroid = {}, {}, {}
    for r in st["B"]:
        resname[r.id[1]] = r.get_resname()
        ca = [a for a in r if a.get_id() == "CA"]
        if ca:
            plddt[r.id[1]] = float(ca[0].get_bfactor())
        sc = [a.coord for a in r if a.get_id() not in BACKBONE]
        centroid[r.id[1]] = (np.mean(sc, axis=0) if sc
                             else (ca[0].coord if ca else None))

    # 鄰居數：**獨立於 ShrakeRupley** 的幾何量，用來驗算 SASA（G1）
    all_atoms = np.array([a.coord for ch in st for r in ch for a in r
                         if a.element != "H"], dtype=float)
    own = {r.id[1]: np.array([a.coord for a in r], dtype=float) for r in st["B"]}
    neigh = {}
    for i, cpt in centroid.items():
        if cpt is None:
            continue
        d = np.linalg.norm(all_atoms - np.asarray(cpt, float), axis=1)
        n_all = int((d < NEIGH_R).sum())
        do = np.linalg.norm(own[i] - np.asarray(cpt, float), axis=1)
        neigh[i] = n_all - int((do < NEIGH_R).sum())      # 扣掉自己

    rows = []
    for i in sorted(bound):
        rows.append({"resi": i, "resname": resname.get(i, "?"),
                     "sasa_bound": bound[i],
                     "sasa_free": free.get(i, float("nan")),
                     "burial": free.get(i, np.nan) - bound[i],
                     "plddt": plddt.get(i, float("nan")),
                     "neighbours": neigh.get(i, float("nan"))})
    return pd.DataFrame(rows)


def main():
    out = {"prereg": "results/320_PREREGISTRATION.md", "zero_new_compute": True,
           "metric": ("側鏈 SASA（Å²，ShrakeRupley，排除主鏈 N/CA/C/O），"
                      "20 個樣本平均；座標是 per-sample，所以 n=20 成立"),
           "thresholds": {"sasa_min": SASA_MIN, "plddt_min": PLDDT_MIN,
                          "interface_burial": IFACE_BURIAL},
           "nls_excluded_why": ("NLS 的賴胺酸正是它能入核的原因；D-022 查證後"
                                "否決了換成 PY-NLS 的繞道（M9 是雙向穿梭訊號）"),
           "constructs": {}, "candidates": [], "gates": {}}

    def write(rc):
        json.dump(out, open(f"{RES}/320_lysine_audit.json", "w"), indent=2,
                  ensure_ascii=False)
        return rc

    segs = load_segments()
    allrows, g1, g2 = [], {}, {}
    for name, (root, cell, step) in CELLS.items():
        cifs = sorted(glob.glob(f"{root}/{cell}/*/seed-*_sample-*/*_model.cif"))
        if len(cifs) < N_SAMPLES:
            out["verdict"] = {"call": "VOID_incomplete",
                              "detail": "%s 只有 %d 個模型" % (name, len(cifs))}
            log("*** VOID_incomplete：%s 只有 %d 個模型 ***" % (name, len(cifs)))
            return write(1)
        frames = []
        for c in cifs[:N_SAMPLES]:
            df = per_model(c)
            if df is None:
                continue
            frames.append(df)
        if len(frames) < N_SAMPLES:
            out["verdict"] = {"call": "VOID_incomplete",
                              "detail": "%s 只解析出 %d 個模型" % (name, len(frames))}
            log("*** VOID_incomplete：%s 只解析出 %d ***" % (name, len(frames)))
            return write(1)
        cat = pd.concat(frames)
        agg = cat.groupby("resi").agg(
            resname=("resname", "first"), sasa=("sasa_bound", "mean"),
            sasa_sd=("sasa_bound", "std"), burial=("burial", "mean"),
            plddt=("plddt", "mean"), neighbours=("neighbours", "mean")
        ).reset_index()
        agg["construct"] = name
        agg["segment"] = agg.resi.map(lambda i: seg_of(i, segs[name]))
        allrows.append(agg)

        # --- G1：SASA 與鄰居數的獨立驗算 ---
        ok = np.isfinite(agg.sasa) & np.isfinite(agg.neighbours)
        r1 = float(np.corrcoef(agg.sasa[ok], agg.neighbours[ok])[0, 1])
        g1[name] = {"r": r1, "n": int(ok.sum()), "pass": bool(r1 < G1_MAX_R)}
        log("G1 %s：側鏈 SASA vs 10 Å 內鄰居數 r = %+.3f（門檻 < %.1f）→ %s"
            % (name, r1, G1_MAX_R, "過" if r1 < G1_MAX_R else "**不過**"))

        # --- G2：界面殘基必須埋掉 SASA ---
        iface = agg[agg.burial >= IFACE_BURIAL]
        rest = agg[agg.burial < IFACE_BURIAL]
        from math import erfc, sqrt
        a, b = iface.burial.values, rest.burial.values
        if len(a) >= 3 and len(b) >= 3:
            allv = np.concatenate([a, b])
            order = np.argsort(allv, kind="mergesort")
            ranks = np.empty(len(allv), float)
            sv = allv[order]
            i = 0
            while i < len(sv):
                j = i
                while j + 1 < len(sv) and sv[j + 1] == sv[i]:
                    j += 1
                ranks[order[i:j + 1]] = 0.5 * (i + j) + 1.0
                i = j + 1
            n1, n2 = len(a), len(b)
            u1 = ranks[:n1].sum() - n1 * (n1 + 1) / 2.0
            mu = n1 * n2 / 2.0
            var = n1 * n2 * (n1 + n2 + 1) / 12.0
            p2 = 0.5 * erfc(((u1 - mu - 0.5) / sqrt(var)) / sqrt(2.0))
        else:
            p2 = float("nan")
        g2[name] = {"n_interface": int(len(iface)), "min_required": G2_MIN_IFACE,
                    "mean_burial_interface": float(iface.burial.mean()) if len(iface) else float("nan"),
                    "mean_burial_rest": float(rest.burial.mean()) if len(rest) else float("nan"),
                    "mannwhitney_one_sided_p": float(p2),
                    "pass": bool(len(iface) >= G2_MIN_IFACE and np.isfinite(p2) and p2 < 0.01)}
        log("G2 %s：埋藏 ≥ %.0f Å² 的殘基 %d 個（下限 %d），平均埋藏 %.1f vs %.1f，"
            "單尾 p = %.3g → %s"
            % (name, IFACE_BURIAL, len(iface), G2_MIN_IFACE,
               g2[name]["mean_burial_interface"], g2[name]["mean_burial_rest"],
               p2, "過" if g2[name]["pass"] else "**不過**"))
        out["constructs"][name] = {
            "source_step": step, "cell": cell, "n_models": len(frames),
            "n_residues": int(len(agg)),
            "n_lysines": int((agg.resname == "LYS").sum()),
            "segments": {k: v for k, v in segs[name].items() if k != "seq"}}

    out["gates"]["G1_sasa_vs_neighbours"] = g1
    out["gates"]["G2_interface_burial"] = g2
    if not all(v["pass"] for v in g1.values()):
        out["verdict"] = {"call": "VOID_sasa_implausible"}
        log("*** 判定：VOID_sasa_implausible ***")
        return write(1)
    if not all(v["pass"] for v in g2.values()):
        out["verdict"] = {"call": "VOID_no_interface_signal"}
        log("*** 判定：VOID_no_interface_signal ***")
        return write(1)

    df = pd.concat(allrows, ignore_index=True)
    df.to_csv(f"{RES}/320_lysine_audit.csv", index=False)
    lys = df[(df.resname == "LYS") & (df.segment != "NLS")].copy()
    lys["pass_sasa"] = lys.sasa >= SASA_MIN
    lys["pass_plddt"] = lys.plddt >= PLDDT_MIN
    lys["pass_notiface"] = lys.burial < IFACE_BURIAL
    lys["candidate"] = lys.pass_sasa & lys.pass_plddt & lys.pass_notiface

    # V2／V3：虛無（全部殘基的側鏈 SASA）的形狀
    sh = _m306.shape(df.sasa.dropna().values)
    out["V3_null_shape"] = {k: sh[k] for k in
                            ("n", "sd", "max_gap", "main_sd",
                             "gap_over_main_sd", "gap_crit_95",
                             "suspected_multimodal")}
    log("\nV2／V3 虛無（全部殘基側鏈 SASA，n=%d）：sd %.2f、間隔／主群 sd %.2f、"
        "臨界 %.2f → %s" % (sh["n"], sh["sd"], sh["gap_over_main_sd"],
                            sh["gap_crit_95"],
                            "多峰" if sh["suspected_multimodal"] else "非多峰"))
    out["V7_scale"] = {"sasa_max": float(df.sasa.max()),
                       "sasa_min": float(df.sasa.min()),
                       "note": "完全暴露與完全埋藏的差距，就是這把尺的動態範圍"}
    ladder = {}
    for t in SASA_LADDER:
        ladder["%.0f" % t] = int(((lys.sasa >= t) & lys.pass_plddt
                                  & lys.pass_notiface).sum())
    out["V7_threshold_ladder"] = ladder
    log("V7 動態範圍 %.1f–%.1f Å²；各 SASA 門檻下的候選數：%s"
        % (df.sasa.min(), df.sasa.max(),
           "、".join("%s Å² → %d" % (k, v) for k, v in ladder.items())))

    log("\n逐個賴胺酸（排除 NLS）：")
    for r in lys.sort_values(["construct", "resi"]).itertuples():
        log("  %-12s K%-4d %-18s SASA %6.1f  pLDDT %5.1f  埋藏 %5.1f  → %s"
            % (r.construct, r.resi, r.segment, r.sasa, r.plddt, r.burial,
               "**候選**" if r.candidate else
               "擋於 " + "／".join(
                   x for x, ok in (("SASA", r.pass_sasa),
                                   ("pLDDT", r.pass_plddt),
                                   ("界面", r.pass_notiface)) if not ok)))

    cands = lys[lys.candidate].sort_values("sasa", ascending=False)
    out["candidates"] = cands[["construct", "resi", "segment", "sasa", "sasa_sd",
                               "plddt", "burial"]].to_dict("records")
    blocked = {"SASA 不足": int((~lys.pass_sasa).sum()),
               "pLDDT 不足": int((~lys.pass_plddt).sum()),
               "在界面上": int((~lys.pass_notiface).sum())}
    out["blocked_by"] = blocked
    out["gates"]["G4_actionable"] = {"n_candidates": int(len(cands)),
                                     "min_required": G4_MIN_CANDIDATES,
                                     "pass": bool(len(cands) >= G4_MIN_CANDIDATES)}
    log("\n擋下的理由分布（可重複計數）：%s"
        % "、".join("%s %d" % (k, v) for k, v in blocked.items()))
    log("K→R 候選共 %d 個（下限 %d）" % (len(cands), G4_MIN_CANDIDATES))
    if len(cands) < G4_MIN_CANDIDATES:
        out["verdict"] = {"call": "no_actionable_candidates",
                          "blocked_by": blocked}
        log("*** 判定：no_actionable_candidates ***")
        return write(0)
    out["verdict"] = {"call": "candidates_identified",
                      "n": int(len(cands)),
                      "meaning": ("這些位置暴露、預測可信、且不在 MAFG 界面上；"
                                  "**不代表改了就會減少自我泛素化**，也**不代表**"
                                  "改了不影響結合 —— 後者要另跑一輪共摺疊")}
    log("\n*** 判定：candidates_identified（%d 個）***" % len(cands))
    log("提醒：結論要先寫 results/320_CONCLUSION_AUDIT.md 並通過 313 檢查")
    return write(0)


if __name__ == "__main__":
    sys.exit(main())
