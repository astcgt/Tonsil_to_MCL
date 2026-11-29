#!/usr/bin/env python
"""步驟 300：用**實測的耦合能**（不是模型分數）選多點重設計的位置與殘基。

為什麼需要這一支（這是本步驟存在的理由）：
`Mitic, Rowell, Litfin, Michie & Jacques, Protein Science 2025`
（doi:10.1002/pro.70438，PMC12723748，CC-BY）實測顯示 AlphaFold 的信心分數
**無法區分 leucine zipper 伴侶相容性**：FosB 同二聚體在體內因界面負電排斥不能形成，
AF2-Multimer 仍給它 L-zip 區平均 pLDDT **94.6**（異二聚體 97.7、JunD 同二聚體 94.9）；
刻意把 e／g 位全填負電的合成 peptide 對，平均 pLDDT **96.6**、最高 ipTM **0.83**、
與 FosB–JunD 晶體結構對齊 RMSD **0.984 Å**。作者原文：
「Thus far, AlphaFold2-Multimer appears to be unable to distinguish between L-zip
constructs that are likely or unlikely to form in vivo.」

**所以單靠（甚至兩個）結構預測模型的分數來挑選擇性，方法上站不住。**
本步驟因此加入一個**與模型完全無關**的判準：實測的 a–a′ 耦合能。

數字來源（**開放取用、已逐格核對原文表格**）：
`Vinson, Acharya & Taparowsky, Biochim Biophys Acta 1759:4-12 (2006)`，Table 1，
原始量測為 `Acharya, Rishi & Vinson, Biochemistry 45:11324-11332 (2006)`（a–a′）
與 `Krylov et al.`（g↔e′）。單位 kcal/mol，相對於 A↔A 的 ΔΔΔG_int，**正值 = 去穩定**。

作者自己的兩個限制（必須跟著結論走）：
1. 「a position regulation of homodimerization is easier to predict than
   heterodimerization」—— 而我們要的正是**異**二聚體的專一性。
2. 表格是在特定 host（A-RR34／B-EE34）上量的，不是在我們這條序列上。

用法：env/tonsilmcl/bin/python -I scripts/300_coupling_design.py
"""
# preflight-env: env/tonsilmcl
import itertools
import json
import os
import sys

import numpy as np
import pandas as pd

BASE = "/raid/jupyter-alz.ee09/Tonsil_to_MCL"
RES = f"{BASE}/results"
SMAF = ["MAFG", "MAFK", "MAFF"]
AP1 = ["JUN", "JUNB", "JUND", "FOS", "FOSL1", "FOSL2"]

# --- Vinson 2006 BBA Table 1，a–a′（列 = B-EE34(X)、欄 = A-RR34(Y)）---
# **矩陣不對稱**：I↔N 在一個方向是 +4.9、另一個方向是 +4.3
# （兩條鏈的 host 不同）。所以兩個方向都算，取平均並報範圍。
AA = {
    "I": {"I": -0.9, "V": +0.4, "L": +0.9, "N": +4.9, "K": -0.4},
    "V": {"I": +0.2, "V": -0.7, "L": +0.2, "N": +3.2, "K": -0.5},
    "L": {"I": +0.5, "V": +0.2, "L": -0.6, "N": +2.8, "K": -0.1},
    "N": {"I": +4.3, "V": +3.0, "L": +2.6, "N": -0.5, "K": -0.2},
    "K": {"I": -0.7, "V": -0.5, "L": -0.2, "N": -0.3, "K": +0.3},
}
# g↔e′（列 = g、欄 = e′），全距 −1.1 ～ +0.8，明顯小於 a–a′ 的 −0.9 ～ +4.9
GE = {
    "E": {"E": +0.7, "Q": +0.2, "R": -0.5, "K": -0.3},
    "Q": {"E": +0.2, "Q": -0.0, "R": +0.3, "K": +0.3},
    "R": {"E": -1.1, "Q": +0.4, "R": +0.7, "K": +0.8},
    "K": {"E": -0.9, "Q": +0.3, "R": -0.6, "K": +0.6},
}
CAND = ["I", "V", "L", "N", "K"]       # 表格覆蓋的殘基
# binder 的核心接觸位置（由步驟 299 從 AF3 接觸矩陣量出，兩個模型都同意是界面）
CORE = [15, 22, 29, 36, 43, 50]


def log(*a):
    print("[300]", *a, flush=True)


def ddg(x, y):
    """X（我們這條）與 Y（夥伴）的 a–a′ 耦合能；兩個方向平均，回傳 (平均, 低, 高)。"""
    v = []
    if x in AA and y in AA[x]:
        v.append(AA[x][y])
    if y in AA and x in AA[y]:
        v.append(AA[y][x])
    if not v:
        return None
    return float(np.mean(v)), min(v), max(v)


def main():
    pt = pd.read_csv(f"{RES}/299_partner_table.csv")
    rat = json.load(open(f"{RES}/299_design_rationale.json"))
    cons = set(rat.get("two_model_consensus", {}).get("both_contact_AP1", []))
    rows, cover = [], []
    for p in CORE:
        r = pt[pt.pos == p]
        if not len(r):
            continue
        r = r.iloc[0]
        cur = r.res
        faces = {t: r[f"{t}_face"][0] for t in SMAF + AP1}
        for x in CAND:
            sm, ap, miss = [], [], 0
            for t in SMAF:
                d = ddg(x, faces[t])
                if d is None:
                    miss += 1
                else:
                    sm.append(d[0])
            for t in AP1:
                d = ddg(x, faces[t])
                if d is None:
                    miss += 1
                else:
                    ap.append(d[0])
            if not sm or not ap:
                continue
            rows.append({
                "pos": p, "cur": cur, "to": x,
                "in_two_model_consensus": bool(p in cons),
                "n_pairs_missing_from_table": miss,
                "ddg_sMAF": float(np.mean(sm)), "ddg_AP1": float(np.mean(ap)),
                "selectivity_gain": float(np.mean(ap) - np.mean(sm)),
                "sMAF_faces": "".join(faces[t] for t in SMAF),
                "AP1_faces": "".join(faces[t] for t in AP1)})
        cover.append({"pos": int(p), "cur": cur,
                      "faces": {t: faces[t] for t in SMAF + AP1}})
    df = pd.DataFrame(rows).sort_values("selectivity_gain", ascending=False)
    df.to_csv(f"{RES}/300_coupling_scan.csv", index=False)

    log("每個核心位置、每個候選殘基的實測耦合能（正 = 去穩定；想要 AP-1 高、小 MAF 低）")
    log("位置 現況→候選  小MAF   AP-1   選擇性增益  共識區  表格未覆蓋的對數")
    for _, r in df.iterrows():
        log("  %3d  %s→%s     %+.2f  %+.2f   %+.2f      %s      %d"
            % (r.pos, r.cur, r.to, r.ddg_sMAF, r.ddg_AP1, r.selectivity_gain,
               "是" if r.in_two_model_consensus else "否",
               r.n_pairs_missing_from_table))

    # 現況（未突變）的基準：每個位置用現有殘基算
    base = {}
    for c in cover:
        x = c["cur"]
        sm = [ddg(x, c["faces"][t]) for t in SMAF]
        ap = [ddg(x, c["faces"][t]) for t in AP1]
        sm = [v[0] for v in sm if v]
        ap = [v[0] for v in ap if v]
        if sm and ap:
            base[c["pos"]] = {"res": x, "ddg_sMAF": float(np.mean(sm)),
                              "ddg_AP1": float(np.mean(ap))}
    log("\n未突變的基準（只算表格覆蓋得到的位置）：")
    for p, b in base.items():
        log("  %3d %s  小MAF %+.2f  AP-1 %+.2f  選擇性 %+.2f"
            % (p, b["res"], b["ddg_sMAF"], b["ddg_AP1"],
               b["ddg_AP1"] - b["ddg_sMAF"]))

    # 以「相對於現況的增益」排序單點，再組合
    gains = []
    for _, r in df.iterrows():
        if r.pos not in base or r.to == r.cur:
            continue
        b = base[r.pos]
        gains.append({"pos": int(r.pos), "cur": r.cur, "to": r.to,
                      "d_sMAF": r.ddg_sMAF - b["ddg_sMAF"],
                      "d_AP1": r.ddg_AP1 - b["ddg_AP1"],
                      "net": (r.ddg_AP1 - b["ddg_AP1"])
                      - (r.ddg_sMAF - b["ddg_sMAF"])})
    gains.sort(key=lambda g: -g["net"])
    log("\n**相對於現況的淨選擇性增益**（AP-1 變差多少 − 小 MAF 變差多少）：")
    for g in gains[:10]:
        log("  %3d %s→%s  小MAF %+.2f  AP-1 %+.2f  淨 %+.2f"
            % (g["pos"], g["cur"], g["to"], g["d_sMAF"], g["d_AP1"], g["net"]))

    # 多點組合：每個位置最多取一個替換，列出最佳的 2／3／4 點組合
    bypos = {}
    for g in gains:
        if g["net"] > 0 and (g["pos"] not in bypos
                             or g["net"] > bypos[g["pos"]]["net"]):
            bypos[g["pos"]] = g
    best = sorted(bypos.values(), key=lambda g: -g["net"])
    combos = []
    for k in (1, 2, 3, 4):
        if len(best) >= k:
            sel = best[:k]
            combos.append({
                "n_mut": k,
                "muts": [[g["pos"], g["to"]] for g in sel],
                "name": "_".join("%s%d%s" % (g["cur"], g["pos"], g["to"])
                                 for g in sel),
                "sum_d_sMAF": float(sum(g["d_sMAF"] for g in sel)),
                "sum_d_AP1": float(sum(g["d_AP1"] for g in sel)),
                "sum_net": float(sum(g["net"] for g in sel))})
    log("\n**多點組合（每個位置取淨增益最高的一個替換）**：")
    for c in combos:
        log("  %d 點 %-22s 小MAF %+.2f  AP-1 %+.2f  淨 %+.2f"
            % (c["n_mut"], c["name"], c["sum_d_sMAF"], c["sum_d_AP1"],
               c["sum_net"]))

    out = {"source": ("Vinson, Acharya & Taparowsky, BBA 1759:4-12 (2006) Table 1"
                      "（開放取用，逐格核對）；原始量測 Acharya, Rishi & Vinson, "
                      "Biochemistry 45:11324-11332 (2006)"),
           "units": "kcal/mol，相對 A↔A 的 ΔΔΔG_int，正值 = 去穩定",
           "matrix_is_asymmetric": True,
           "aa_range": [min(min(v.values()) for v in AA.values()),
                        max(max(v.values()) for v in AA.values())],
           "ge_range": [min(min(v.values()) for v in GE.values()),
                        max(max(v.values()) for v in GE.values())],
           "model_free": True,
           "caveats": [
               "作者原文：a 位對**同**二聚體的預測比**異**二聚體容易，而我們要的是異二聚體專一性",
               "表格在 A-RR34／B-EE34 host 上量的，不是我們這條序列",
               "我們這一側的七肽字母（a 還是 d）未定；只用「實測接觸到的夥伴殘基」配對",
               "夥伴殘基不在 {I,V,L,N,K} 的配對無法計分（已記 n_pairs_missing_from_table）"],
           "core_positions": cover, "baseline": base,
           "single_gains": gains, "combos": combos,
           "model_caution": ("Mitic et al., Protein Science 2025 (PMC12723748)："
                             "AF2-Multimer 無法區分體內能否形成的 L-zip；"
                             "刻意電荷衝突的設計仍得 pLDDT 96.6／ipTM 0.83。"
                             "所以結構模型的分數不能單獨用來判選擇性")}
    json.dump(out, open(f"{RES}/300_coupling_design.json", "w"), indent=2,
              ensure_ascii=False)
    log("\n寫出 results/300_coupling_design.json、300_coupling_scan.csv")
    return 0


if __name__ == "__main__":
    sys.exit(main())
