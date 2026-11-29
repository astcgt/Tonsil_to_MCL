#!/usr/bin/env python
"""步驟 299：從既有 AF3 結構算出「多點重設計該動哪些位置」（零新運算）。

**描述性，不下判定。** 這一步是步驟 300 的設計依據，本身不產生科學宣稱。
資料來源：步驟 290／294 已經跑完的 44 格 AF3 輸出（`contact_probs` 矩陣）。

要回答三個問題：
1. AP-1 與小 MAF 各自佔用 binder 的哪一段？（**footprint 不對稱**）
2. binder 的每一個界面位置，在小 MAF 與 AP-1 上各自面對哪一個夥伴殘基？
   （電荷互補設計需要這張表）
3. 過去那些突變（67／70／86／87／88）落在哪一段？

用法：env/tonsilmcl/bin/python -I scripts/299_design_rationale.py
"""
# preflight-env: env/tonsilmcl
import glob
import json
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

BASE = "/raid/jupyter-alz.ee09/Tonsil_to_MCL"
RES = f"{BASE}/results"
CHAI = f"{RES}/150_chai_mut"
AF3_OUT = "/var/tmp/af3_290/out"
SMAF = ["MAFG", "MAFK", "MAFF"]
AP1 = ["JUN", "JUNB", "JUND", "FOS", "FOSL1", "FOSL2"]
REF = "D1_best"
N_PER_CELL = 20
IFACE_P = 0.5
PAST_MUT = [67, 70, 86, 87, 88]      # 步驟 269／281／295 動過的位置


def log(*a):
    print("[299]", *a, flush=True)


def read_fasta(target, binder):
    p = Path(f"{CHAI}/{target}__{binder}.fasta")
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
    return "".join(ch[0]), "".join(ch[1])


def pick(name):
    ds = [d for d in glob.glob(f"{AF3_OUT}/{name}/*") if os.path.isdir(d)]
    ds = sorted(ds, key=os.path.getmtime, reverse=True)
    for d in ds:
        if len(glob.glob(f"{d}/seed-*_sample-*/"
                         f"*_summary_confidences.json")) >= N_PER_CELL:
            return d
    return ds[0] if ds else None


def mean_matrix(name):
    """binder × target 的平均接觸機率矩陣（20 個樣本平均）。"""
    d = pick(name)
    if d is None:
        return None, 0
    acc, n = None, 0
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
        sub = cp[np.ix_(b, a)]
        acc = sub if acc is None else acc + sub
        n += 1
    return (acc / n if n else None), n


def main():
    _, d1 = read_fasta("MAFG", REF)
    L = len(d1)
    mats, tseqs = {}, {}
    for t in SMAF + AP1:
        m, n = mean_matrix(f"{t}__{REF}")
        if m is None or n < N_PER_CELL:
            log("缺資料：%s__%s（%d 個樣本）" % (t, REF, n))
            return 1
        mats[t] = m
        tseqs[t] = read_fasta(t, REF)[0]
    log("讀到 %d 個 target × %d 樣本，binder 長 %d" % (len(mats), N_PER_CELL, L))

    # --- 1. footprint 不對稱 ---
    rows = []
    for p in range(1, L + 1):
        sm = float(np.mean([mats[t][p - 1].max() for t in SMAF]))
        ap = float(np.mean([mats[t][p - 1].max() for t in AP1]))
        rows.append({"pos": p, "res": d1[p - 1], "contact_sMAF": sm,
                     "contact_AP1": ap, "diff_AP1_minus_sMAF": ap - sm})
    df = pd.DataFrame(rows)
    df.to_csv(f"{RES}/299_design_rationale.csv", index=False)
    sm_i = df[df.contact_sMAF >= IFACE_P].pos.tolist()
    ap_i = df[df.contact_AP1 >= IFACE_P].pos.tolist()
    only_sm = sorted(set(sm_i) - set(ap_i))
    out = {"zero_new_compute": True, "descriptive_only": True,
           "source": "步驟 290／294 的 44 格 AF3 contact_probs",
           "binder_len": L, "iface_threshold": IFACE_P,
           "footprint": {
               "sMAF_positions": sm_i, "AP1_positions": ap_i,
               "sMAF_only_positions": only_sm,
               "sMAF_span": [min(sm_i), max(sm_i)] if sm_i else None,
               "AP1_span": [min(ap_i), max(ap_i)] if ap_i else None}}
    log("小 MAF 的 footprint：%d 個位置，範圍 %d–%d"
        % (len(sm_i), min(sm_i), max(sm_i)))
    log("AP-1 的 footprint：%d 個位置，範圍 %d–%d"
        % (len(ap_i), min(ap_i), max(ap_i)))
    log("**只有小 MAF 碰得到的位置**：%s" % only_sm)

    # --- 3. 過去的突變落在哪一段 ---
    past = []
    for p in PAST_MUT:
        r = df[df.pos == p].iloc[0]
        past.append({"pos": p, "res": r.res,
                     "contact_sMAF": float(r.contact_sMAF),
                     "contact_AP1": float(r.contact_AP1),
                     "in_AP1_footprint": bool(p in ap_i),
                     "in_sMAF_footprint": bool(p in sm_i)})
    out["past_mutations"] = past
    log("\n過去動過的位置（步驟 269／281／295）：")
    for r in past:
        log("  %3d %s  小MAF %.2f  AP-1 %.2f  在 AP-1 footprint 內：%s"
            % (r["pos"], r["res"], r["contact_sMAF"], r["contact_AP1"],
               "是" if r["in_AP1_footprint"] else "**否**"))
    n_out = sum(0 if r["in_AP1_footprint"] else 1 for r in past)
    out["past_mutations_outside_AP1_footprint"] = n_out
    log("  → %d/%d 個落在 **AP-1 根本碰不到** 的區域" % (n_out, len(past)))

    # --- 2. 每個界面位置面對的夥伴殘基 ---
    partner = []
    for p in sorted(set(sm_i) | set(ap_i)):
        rec = {"pos": p, "res": d1[p - 1]}
        for t in SMAF + AP1:
            v = mats[t][p - 1]
            i = int(np.argmax(v))
            rec[f"{t}_face"] = f"{tseqs[t][i]}{i + 1}"
            rec[f"{t}_p"] = round(float(v[i]), 3)
        sm_aa = [rec[f"{t}_face"][0] for t in SMAF]
        ap_aa = [rec[f"{t}_face"][0] for t in AP1]
        basic = set("KR")
        polar = set("KRDEQNHYSTCW")
        hydroph = set("AVILMFCT")
        # **不要只給 yes/no**：區分力是程度問題，而且「有任何一個 AP-1 成員
        # 也是鹼性」就足以讓電荷互補反效果 —— 步驟 295 的 E67A 讓脫靶升高
        # 就是這一類錯誤（第 140 列）。所以鹼性的 AP-1 成員要計入懲罰。
        rec["n_sMAF_basic"] = sum(a in basic for a in sm_aa)
        rec["n_sMAF_polar"] = sum(a in polar for a in sm_aa)
        rec["n_AP1_hydrophobic"] = sum(a in hydroph for a in ap_aa)
        rec["n_AP1_basic"] = sum(a in basic or a == "H" for a in ap_aa)
        rec["score_charge"] = (rec["n_sMAF_basic"] / 3.0
                               * rec["n_AP1_hydrophobic"] / 6.0
                               * (0.0 if rec["n_AP1_basic"] else 1.0))
        rec["score_polar"] = (rec["n_sMAF_polar"] / 3.0
                              * rec["n_AP1_hydrophobic"] / 6.0
                              * (0.0 if rec["n_AP1_basic"] else 1.0))
        partner.append(rec)
    pd.DataFrame(partner).to_csv(f"{RES}/299_partner_table.csv", index=False)
    def rank(key):
        return sorted([r for r in partner if r[key] > 0],
                      key=lambda r: -r[key])
    out["discriminating_positions"] = {
        "rule": ("小 MAF 面對鹼性（K／R）或極性殘基、AP-1 面對疏水殘基 → "
                 "可用電荷／極性互補區分；**任一 AP-1 成員也是鹼性就歸零**"
                 "（E67A 讓脫靶升高就是這一類錯誤）"),
        "charge_ranked": [{"pos": r["pos"], "res": r["res"],
                           "score": round(r["score_charge"], 3),
                           "sMAF_faces": [r[f"{t}_face"] for t in SMAF],
                           "AP1_faces": [r[f"{t}_face"] for t in AP1]}
                          for r in rank("score_charge")],
        "polar_ranked": [{"pos": r["pos"], "res": r["res"],
                          "score": round(r["score_polar"], 3),
                          "sMAF_faces": [r[f"{t}_face"] for t in SMAF],
                          "AP1_faces": [r[f"{t}_face"] for t in AP1]}
                         for r in rank("score_polar")][:8]}
    log("\n**電荷互補排序**（小 MAF 面對 K／R、AP-1 面對疏水、無鹼性 AP-1）：")
    for r in rank("score_charge")[:6]:
        log("  %3d %s  分 %.2f  小MAF %s  AP-1 %s"
            % (r["pos"], r["res"], r["score_charge"],
               "/".join(r[f"{t}_face"] for t in SMAF),
               "/".join(r[f"{t}_face"] for t in AP1)))
    log("**極性互補排序**（小 MAF 面對極性、AP-1 面對疏水）：")
    for r in rank("score_polar")[:6]:
        log("  %3d %s  分 %.2f  小MAF %s  AP-1 %s"
            % (r["pos"], r["res"], r["score_polar"],
               "/".join(r[f"{t}_face"] for t in SMAF),
               "/".join(r[f"{t}_face"] for t in AP1)))
    # --- 4. 兩個模型的 footprint 共識（負責人 2026-11-30 決定判準要兩個模型都過，
    #        所以設計位置也只能挑兩個模型都同意的）---
    p268 = f"{RES}/268_fosl1_contacts.csv"
    if os.path.exists(p268):
        c = pd.read_csv(p268)
        m = c.merge(df, left_on="resnum", right_on="pos")
        both_ap1 = sorted(m[(m.freq_FOSL1 >= 0.5)
                            & (m.contact_AP1 >= 0.4)].pos.tolist())
        both_smaf_only = sorted(m[(m.freq_FOSL1 <= 0.2) & (m.freq_MAFG >= 0.8)
                                  & (m.contact_AP1 < 0.35)
                                  & (m.contact_sMAF >= 0.8)].pos.tolist())
        chai_only = sorted(m[(m.freq_FOSL1 >= 0.8)
                             & (m.contact_AP1 < 0.2)].pos.tolist())
        out["two_model_consensus"] = {
            "chai_source": "results/268_fosl1_contacts.csv（步驟 268，Chai-1 結構）",
            "both_contact_AP1": both_ap1,
            "both_sMAF_only": both_smaf_only,
            "chai_says_AP1_af3_says_no": chai_only,
            "past_mutations_in_disputed_set": sorted(set(PAST_MUT) & set(chai_only)),
            "note": ("過去的設計位置落在「只有 Chai-1 說碰得到 AP-1」那一組，"
                     "也就是兩個模型分歧的地方；共識區是 8–71 的螺旋界面")}
        log("\n兩個模型都說碰得到 AP-1 的位置（%d 個）：%s"
            % (len(both_ap1), both_ap1))
        log("兩個模型都說只有小 MAF 碰得到：%s" % both_smaf_only)
        log("**只有 Chai-1 說碰得到 AP-1、AF3 說碰不到**：%s" % chai_only)
        log("  其中過去動過的位置：%s"
            % sorted(set(PAST_MUT) & set(chai_only)))

    json.dump(out, open(f"{RES}/299_design_rationale.json", "w"), indent=2,
              ensure_ascii=False)
    log("\n寫出 results/299_design_rationale.{csv,json}、299_partner_table.csv")
    return 0


if __name__ == "__main__":
    sys.exit(main())
