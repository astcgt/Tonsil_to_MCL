#!/usr/bin/env python
"""步驟 339：換結合面可不可行 —— EHR 在 DNA 結合狀態下還剩多少面，而且它是誰的面。

規則來自 `results/339_PREREGISTRATION.md`（2026-12-03 00:34，**寫在算任何
面積與同一性之前**提交）。**不設計任何分子**、零 GPU、零新運算。

結構：`data/structures/7x5e.pdb`（MafG 21–123 ＋ NRF2 452–560 ＋ 16 bp MARE，
兩套獨立複本 A/B/C/D 與 E/F/G/H）。
量法：側鏈 SASA（`Bio.PDB.SASA.ShrakeRupley`，與步驟 320 同一套），
每個殘基在「完整複合體」與「MafG 單獨」各算一次。

用法：env/protdes/bin/python -I scripts/339_surface_feasibility.py
"""
# preflight-env: env/protdes
import argparse
import copy
import importlib.util as _u
import json
import sys
import warnings

import numpy as np
import pandas as pd

BASE = "/raid/jupyter-alz.ee09/Tonsil_to_MCL"
RES = f"{BASE}/results"
PDB = f"{BASE}/data/structures/7x5e.pdb"
AUX = f"{BASE}/data/aux/uniprot"

# 事先寫死的區段（1-based，UniProt O15525 編號）
EHR = (21, 50)            # 晶體構築起點 21 ～ UniProt bZIP 標註前一位 50
ZIP = (75, 114)           # 步驟 307／309／338 的同一個視窗規則
BASIC = (51, 74)          # 鹼性區，只作為描述，不是主要量
# G2（序列專一性）用的查詢區段。**與結構用的區段分開定義**，
# 這樣 339_gatetest.py 可以單獨測分類器的兩個方向，不會連帶動到結構那一側。
SPEC_SEGMENTS = {"EHR": EHR, "zipper": ZIP}

COPIES = [("A", "B", ("C", "D")), ("E", "F", ("G", "H"))]
SMALL_MAF = ["MAFG", "MAFK", "MAFF"]
LARGE_MAF = ["MAF", "MAFB"]
AP1 = ["JUN", "JUNB", "JUND", "FOS", "FOSL1", "FOSL2"]
PARTNERS = ["NFE2L2", "BACH1"]

BACKBONE = {"N", "CA", "C", "O", "OXT"}
EXPOSED_MIN = 10.0        # 側鏈 SASA ≥ 此值算「露出」（描述性二分，見註冊 V1）
DNA_CUT = 4.0             # 重原子距離 ≤ 此值算碰到 DNA
PATCH_CUT = 8.0           # Cβ–Cβ ≤ 此值連邊
G1_RHO = 0.80
G1_AGREE = 0.80
G3_RATIO = 0.50
G2_FAMILY_FRACTION = 0.70
G4B_MIN = 100.0           # G4b：被配體埋住的區段，移除配體後至少要多露出這麼多 Å²


def log(*a):
    print("[339]", *a, flush=True)


def _load(name, path):
    s = _u.spec_from_file_location(name, path)
    m = _u.module_from_spec(s)
    m.__dict__["__name__"] = name
    s.loader.exec_module(m)
    return m


M306 = _load("_m306", f"{BASE}/scripts/306_gate_validator.py")


def spearman(x, y):
    x, y = np.asarray(x, float), np.asarray(y, float)
    ok = np.isfinite(x) & np.isfinite(y)
    if ok.sum() < 4:
        return float("nan")
    rx = pd.Series(x[ok]).rank().to_numpy()
    ry = pd.Series(y[ok]).rank().to_numpy()
    rx, ry = rx - rx.mean(), ry - ry.mean()
    d = np.sqrt((rx ** 2).sum() * (ry ** 2).sum())
    return float((rx * ry).sum() / d) if d else float("nan")


def seg(resid, span):
    return span[0] <= resid <= span[1]


def sidechain_sasa(chain):
    out = {}
    for r in chain:
        if r.id[0] != " ":
            continue
        v = sum(a.sasa for a in r if a.get_id() not in BACKBONE)
        out[r.id[1]] = float(v)
    return out


def cb_coord(res):
    for n in ("CB", "CA"):
        if n in res:
            return res[n].get_coord()
    return None


def helix_ranges(pdb_path):
    """從 PDB 的 HELIX 記錄讀出每條鏈的螺旋區間（實作時補上的診斷）。"""
    out = {}
    for ln in open(pdb_path):
        if ln.startswith("HELIX "):
            ch = ln[19]
            try:
                a, b = int(ln[21:25]), int(ln[33:37])
            except ValueError:
                continue
            out.setdefault(ch, []).append((a, b))
    return out


def missing_residues(pdb_path):
    """REMARK 465：晶體裡沒解到的殘基（實作時補上的診斷）。"""
    out, on = {}, False
    for ln in open(pdb_path):
        if ln.startswith("REMARK 465") and "SSSEQI" in ln:
            on = True
            continue
        if on and ln.startswith("REMARK 465"):
            f = ln[10:].split()
            if len(f) >= 3 and f[-1].lstrip("-").isdigit():
                out.setdefault(f[-2], []).append(int(f[-1]))
        elif on and not ln.startswith("REMARK 465"):
            on = False
    return out


def main():
    ap_ = argparse.ArgumentParser()
    ap_.add_argument("--outstem", default=f"{RES}/339_surface_feasibility")
    ap_.add_argument("--pdb", default=PDB)
    a_ = ap_.parse_args()

    out = {"prereg": "results/339_PREREGISTRATION.md",
           "structure": a_.pdb.replace(BASE + "/", ""),
           "segments": {"EHR": list(EHR), "basic": list(BASIC), "zipper": list(ZIP)},
           "segment_definition_source": (
               "EHR = 晶體構築起點 21 ～ UniProt bZIP 標註（51–114）前一位 50；"
               "UniProt 沒有 EHR 這個 feature，所以不假裝有標註"),
           "method": ("側鏈 SASA，Bio.PDB.SASA.ShrakeRupley，"
                      "完整複合體與 MafG 單獨各算一次（與步驟 320 同一套）"),
           "zero_gpu": True, "zero_new_compute": True,
           "designs_nothing": True}

    def write(rc):
        json.dump(out, open(f"{a_.outstem}.json", "w"), indent=2,
                  ensure_ascii=False)
        return rc

    # ---------------- 結構 ----------------
    warnings.filterwarnings("ignore")
    from Bio.PDB import PDBParser
    from Bio.PDB.SASA import ShrakeRupley

    st = PDBParser(QUIET=True).get_structure("7x5e", a_.pdb)[0]
    sr = ShrakeRupley()
    hel = helix_ranges(a_.pdb)
    miss = missing_residues(a_.pdb)

    def in_helix(ch, rid):
        return any(a <= rid <= b for a, b in hel.get(ch, []))

    per_copy, rows = {}, []
    for maf, nrf, dna in COPIES:
        # 完整複合體（這一套複本：MafG ＋ NRF2 ＋ 兩條 DNA）
        comp = copy.deepcopy(st)
        for ch in list(comp):
            if ch.id not in (maf, nrf) + tuple(dna):
                comp.detach_child(ch.id)
        sr.compute(comp, level="R")
        s_complex = sidechain_sasa(comp[maf])

        # MafG 單獨
        alone = copy.deepcopy(st)
        for ch in list(alone):
            if ch.id != maf:
                alone.detach_child(ch.id)
        sr.compute(alone, level="R")
        s_alone = sidechain_sasa(alone[maf])

        # 只移除 DNA（G4 的對照之一）＋ 只移除 NRF2
        s_nodna, s_nonrf = {}, {}
        for drop, dst in ((tuple(dna), s_nodna), ((nrf,), s_nonrf)):
            sub = copy.deepcopy(st)
            for ch in list(sub):
                if ch.id in drop or ch.id not in (maf, nrf) + tuple(dna):
                    sub.detach_child(ch.id)
            sr.compute(sub, level="R")
            dst.update(sidechain_sasa(sub[maf]))

        # DNA 接觸（重原子 ≤ 4 Å）
        dna_atoms = np.array([a.get_coord() for d in dna for r in comp[d]
                              for a in r])
        touch = {}
        for r in comp[maf]:
            if r.id[0] != " ":
                continue
            xyz = np.array([a.get_coord() for a in r])
            dmin = np.sqrt(((xyz[:, None, :] - dna_atoms[None, :, :]) ** 2)
                           .sum(-1)).min()
            touch[r.id[1]] = float(dmin)

        for rid in sorted(s_complex):
            which = ("EHR" if seg(rid, EHR) else
                     "basic" if seg(rid, BASIC) else
                     "zipper" if seg(rid, ZIP) else "other")
            rows.append({
                "copy": maf, "resid": rid,
                "resname": comp[maf][rid].get_resname(),
                "segment": which,
                "sasa_complex": s_complex[rid],
                "sasa_alone": s_alone.get(rid, np.nan),
                "sasa_no_dna": s_nodna.get(rid, np.nan),
                "sasa_no_partner": s_nonrf.get(rid, np.nan),
                "buried_by_complex": s_alone.get(rid, np.nan) - s_complex[rid],
                "min_dist_to_dna": touch.get(rid, np.nan),
                "touches_dna": bool(touch.get(rid, 1e9) <= DNA_CUT),
                "in_helix": bool(in_helix(maf, rid)),
                "exposed": bool(s_complex[rid] >= EXPOSED_MIN)})
        per_copy[maf] = {"n_res": len(s_complex)}
    df = pd.DataFrame(rows)
    df.to_csv(f"{a_.outstem}.csv", index=False)
    out["coverage"] = {
        "n_rows": int(len(df)),
        "per_copy_n_res": {k: v["n_res"] for k, v in per_copy.items()},
        "n_res_per_segment": df[df["copy"] == COPIES[0][0]]
        .segment.value_counts().to_dict()}
    log("兩套複本各 %s 個殘基；分段 %s"
        % (out["coverage"]["per_copy_n_res"], out["coverage"]["n_res_per_segment"]))

    # ---------------- G1：兩套複本一致 ----------------
    a = df[df["copy"] == COPIES[0][0]].set_index("resid")
    e = df[df["copy"] == COPIES[1][0]].set_index("resid")
    common = sorted(set(a.index) & set(e.index))
    rho = spearman(a.loc[common, "sasa_complex"], e.loc[common, "sasa_complex"])
    agree = float((a.loc[common, "exposed"].to_numpy()
                   == e.loc[common, "exposed"].to_numpy()).mean())
    out["G1_copy_agreement"] = {
        "n_common_residues": len(common), "spearman": rho,
        "exposed_call_agreement": agree,
        "min_spearman": G1_RHO, "min_agreement": G1_AGREE,
        "marginal": bool(G1_RHO <= rho < 0.85),
        "marginal_note": ("Spearman 只比門檻高一點 —— 要寫成「勉強過」，"
                          "較強的那一項是露出／埋藏二分類一致率"),
        "pass": bool(rho >= G1_RHO and agree >= G1_AGREE)}
    log("G1 兩套複本：Spearman %.4f（要 ≥ %.2f）、露出／埋藏一致率 %.4f（要 ≥ %.2f）→ %s"
        % (rho, G1_RHO, agree, G1_AGREE,
           "過" if out["G1_copy_agreement"]["pass"] else "**不過**"))
    if not out["G1_copy_agreement"]["pass"]:
        out["verdict"] = {"call": "VOID_copies_disagree",
                          "reason": "兩套複本的表面圖不一致，面積數字不可用"}
        log("*** 判定：VOID_copies_disagree ***")
        return write(1)

    # ---------------- 可用面積（主要量） ----------------
    def area(sub, cond=True):
        s = sub[sub.exposed & (~sub.touches_dna if cond else True)]
        return float(s.sasa_complex.sum()), int(len(s))

    def patch(sub, chain_id):
        """最大連通面：露出、不碰 DNA 的殘基，Cβ 距離 ≤ 8 Å 連邊。"""
        ids = [int(r.resid) for r in sub.itertuples()
               if r.exposed and not r.touches_dna]
        if not ids:
            return 0.0, 0, []
        ch = st[chain_id]
        xyz = {}
        for i in ids:
            c = cb_coord(ch[i])
            if c is not None:
                xyz[i] = c
        ids = sorted(xyz)
        adj = {i: set() for i in ids}
        for i in ids:
            for j in ids:
                if i < j and np.linalg.norm(xyz[i] - xyz[j]) <= PATCH_CUT:
                    adj[i].add(j)
                    adj[j].add(i)
        seen, best = set(), []
        for i in ids:
            if i in seen:
                continue
            stack, comp_ = [i], []
            seen.add(i)
            while stack:
                u = stack.pop()
                comp_.append(u)
                for v in adj[u]:
                    if v not in seen:
                        seen.add(v)
                        stack.append(v)
            if len(comp_) > len(best):
                best = comp_
        sasa = float(sub[sub.resid.isin(best)].sasa_complex.sum())
        return sasa, len(best), sorted(best)

    areas = {}
    for maf, _, _ in COPIES:
        sub = df[df["copy"] == maf]
        d = {}
        for name, span in (("EHR", EHR), ("zipper", ZIP), ("basic", BASIC)):
            s = sub[sub.segment == ("EHR" if name == "EHR" else
                                    "zipper" if name == "zipper" else "basic")]
            av, nav = area(s)
            tot, ntot = area(s, cond=False)
            pa, pn, pres = patch(s, maf)
            d[name] = {
                "n_res": int(len(s)),
                "available_area": av, "n_available_res": nav,
                "exposed_area_including_dna_contacts": tot,
                "n_exposed_res": ntot,
                "largest_patch_area": pa, "largest_patch_n_res": pn,
                "largest_patch_residues": pres,
                "n_touching_dna": int(s.touches_dna.sum()),
                "frac_touching_dna": float(s.touches_dna.mean()),
                "mean_buried_by_complex": float(s.buried_by_complex.mean())}
        areas[maf] = d
    out["areas"] = areas
    for maf in areas:
        for nm in ("EHR", "zipper", "basic"):
            v = areas[maf][nm]
            log("  %s %-7s 殘基 %2d｜可用面積 %7.1f Å²（%d 殘基）｜最大連通面 %7.1f Å²"
                "（%d 殘基）｜碰 DNA %d/%d｜被複合體埋掉 %.1f Å²/殘基"
                % (maf, nm, v["n_res"], v["available_area"],
                   v["n_available_res"], v["largest_patch_area"],
                   v["largest_patch_n_res"], v["n_touching_dna"], v["n_res"],
                   v["mean_buried_by_complex"]))

    # ---------------- 剛性與幾何（實作時補上的診斷） ----------------
    rigid = {}
    for maf, _, _ in COPIES:
        sub = df[df["copy"] == maf]
        d = {}
        for nm in ("EHR", "zipper", "basic"):
            sg = sub[sub.segment == nm]
            pres = areas[maf][nm]["largest_patch_residues"]
            pat = sg[sg.resid.isin(pres)]
            d[nm] = {
                "frac_in_helix": float(sg.in_helix.mean()),
                "patch_frac_in_helix": (float(pat.in_helix.mean())
                                        if len(pat) else None),
                "min_dist_to_dna": float(sg.min_dist_to_dna.min()),
                "median_dist_to_dna": float(sg.min_dist_to_dna.median()),
                "patch_min_dist_to_dna": (float(pat.min_dist_to_dna.min())
                                          if len(pat) else None)}
        d["helix_ranges"] = hel.get(maf, [])
        d["missing_residues"] = miss.get(maf, [])
        rigid[maf] = d
    out["rigidity_and_geometry"] = {
        "added_at_implementation": True,
        "why": ("面積夠不代表打得到：黏合劑要的是**剛性**抗原決定位。"
                "所以把 HELIX 記錄、沒解到的殘基、以及該面離 DNA 多遠一起報。"),
        "per_copy": rigid}
    for maf in rigid:
        for nm in ("EHR", "zipper"):
            v = rigid[maf][nm]
            log("  %s %-7s 在螺旋裡的比例 %.2f（連通面 %.2f）｜離 DNA 最近 %.1f Å"
                "（中位 %.1f Å，連通面最近 %.1f Å）"
                % (maf, nm, v["frac_in_helix"], v["patch_frac_in_helix"] or float("nan"),
                   v["min_dist_to_dna"], v["median_dist_to_dna"],
                   v["patch_min_dist_to_dna"] or float("nan")))
        log("  %s 沒解到的殘基 %s；螺旋區間 %s"
            % (maf, rigid[maf]["missing_residues"], rigid[maf]["helix_ranges"]))

    # ---------------- G4：移除配體後面積必須增加 ----------------
    g4 = {}
    for maf, _, _ in COPIES:
        sub = df[(df["copy"] == maf) & (df.segment == "EHR")]
        g4[maf] = {
            "sum_sasa_complex": float(sub.sasa_complex.sum()),
            "sum_sasa_no_dna": float(sub.sasa_no_dna.sum()),
            "sum_sasa_alone": float(sub.sasa_alone.sum())}
        g4[maf]["increases_when_dna_removed"] = bool(
            g4[maf]["sum_sasa_no_dna"] > g4[maf]["sum_sasa_complex"])
        g4[maf]["increases_when_all_removed"] = bool(
            g4[maf]["sum_sasa_alone"] > g4[maf]["sum_sasa_complex"])
    out["G4_sasa_pipeline"] = {
        "per_copy": g4,
        "as_preregistered": True,
        "weak_control_note": (
            "**這一關的訊號很小**：EHR 只有 1/28 個殘基碰得到 DNA，"
            "所以「移除 DNA 後面積會增加」在這個區段上本來就只增加 2–3%。"
            "這正是「對照放在沒有訊號可降的區段上」那一類設計錯誤，"
            "由 scripts/339_gatetest.py 抓出來。保留原註冊的這一關（它過了，"
            "但只能算勉強過），另加 G4b 當真正的管線對照。"),
        "pass": bool(all(v["increases_when_dna_removed"]
                         and v["increases_when_all_removed"] for v in g4.values()))}

    # G4b（實作時補上）：把對照放在**真的會被配體埋掉**的區段上。
    # 鹼性區有 12–14/24 個殘基在 DNA 的 4 Å 內、拉鍊面被 NRF2 壓住，
    # 所以「移除該配體 → 面積明顯增加」在這兩個區段上是物理上必然且幅度大。
    g4b = {}
    for maf, _, _ in COPIES:
        sub = df[df["copy"] == maf]
        bas = sub[sub.segment == "basic"]
        zp = sub[sub.segment == "zipper"]
        d_dna = float(bas.sasa_no_dna.sum() - bas.sasa_complex.sum())
        d_nrf = float(zp.sasa_no_partner.sum() - zp.sasa_complex.sum())
        g4b[maf] = {
            "basic_gain_when_dna_removed": d_dna,
            "zipper_gain_when_partner_removed": d_nrf,
            "min_required": G4B_MIN,
            "pass": bool(d_dna >= G4B_MIN and d_nrf >= G4B_MIN)}
    out["G4b_pipeline_control_with_signal"] = {
        "added_at_implementation": True,
        "why": ("原註冊的 G4 放在幾乎不碰 DNA 的區段上，訊號只有 2–3%；"
                "這一關改放在鹼性區（讀 DNA）與拉鍊面（被 NRF2 壓住），"
                "方向與幅度都是物理上必然的"),
        "per_copy": g4b,
        "pass": bool(all(v["pass"] for v in g4b.values()))}
    log("G4b 鹼性區移除 DNA 後增加 %s Å²；拉鍊面移除 NRF2 後增加 %s Å²（各要 ≥ %.0f）→ %s"
        % ({k: round(v["basic_gain_when_dna_removed"]) for k, v in g4b.items()},
           {k: round(v["zipper_gain_when_partner_removed"]) for k, v in g4b.items()},
           G4B_MIN, "過" if out["G4b_pipeline_control_with_signal"]["pass"] else "**不過**"))
    if not out["G4b_pipeline_control_with_signal"]["pass"]:
        out["verdict"] = {"call": "VOID_sasa_pipeline_broken",
                          "reason": ("有訊號的管線對照不過：移除配體之後，"
                                     "本來被它埋住的區段面積沒有明顯增加")}
        log("*** 判定：VOID_sasa_pipeline_broken ***")
        return write(1)
    log("G4 移除 DNA 後 EHR 總 SASA %s → %s"
        % ({k: "%.0f→%.0f" % (v["sum_sasa_complex"], v["sum_sasa_no_dna"])
            for k, v in g4.items()},
           "過" if out["G4_sasa_pipeline"]["pass"] else "**不過**"))
    if not out["G4_sasa_pipeline"]["pass"]:
        out["verdict"] = {"call": "VOID_sasa_pipeline_broken",
                          "reason": "移除配體後面積沒有增加，埋藏量算錯"}
        log("*** 判定：VOID_sasa_pipeline_broken ***")
        return write(1)

    # ---------------- G3：面積比值 ----------------
    ratios = {}
    for maf in areas:
        z = areas[maf]["zipper"]["available_area"]
        ratios[maf] = {
            "zipper_available_area": z,
            "EHR_available_area": areas[maf]["EHR"]["available_area"],
            "ratio": (areas[maf]["EHR"]["available_area"] / z) if z > 0 else None,
            "patch_ratio": (areas[maf]["EHR"]["largest_patch_area"]
                            / areas[maf]["zipper"]["largest_patch_area"])
            if areas[maf]["zipper"]["largest_patch_area"] > 0 else None,
            "denominator_nonzero": bool(z > 0)}
    rs = [v["ratio"] for v in ratios.values() if v["ratio"] is not None]
    out["G3_area_ratio"] = {
        "per_copy": ratios, "min_ratio": G3_RATIO,
        "mean_ratio": float(np.mean(rs)) if rs else None,
        "pass": bool(rs and min(rs) >= G3_RATIO),
        "necessary_not_sufficient": ("面積夠不代表打得到：形狀、極性、口袋深度與"
                                     "可設計性本步驟一項都沒做"),
    }
    log("G3 EHR ÷ 拉鍊面 可用面積比 %s（要 ≥ %.2f）→ %s"
        % ({k: (round(v["ratio"], 3) if v["ratio"] is not None else None)
            for k, v in ratios.items()}, G3_RATIO,
           "過" if out["G3_area_ratio"]["pass"] else "**不過**"))

    # 每個殘基 SASA 的分布形狀（V3）
    shp = {}
    for maf in areas:
        for nm in ("EHR", "zipper"):
            v = df[(df["copy"] == maf) & (df.segment == nm)].sasa_complex.to_numpy()
            s = M306.shape(v)
            shp[f"{maf}_{nm}"] = {k: s[k] for k in
                                  ("n", "sd", "max_gap", "main_n", "main_sd",
                                   "gap_over_main_sd", "gap_crit_95",
                                   "shape_verdict", "shape_verdict_why")}
    out["V3_sasa_shape"] = shp

    # ---------------- G2：EHR 是誰的面 ----------------
    from Bio.Align import PairwiseAligner, substitution_matrices
    al = PairwiseAligner()
    al.substitution_matrix = substitution_matrices.load("BLOSUM62")
    al.open_gap_score, al.extend_gap_score, al.mode = -10.0, -0.5, "global"

    def useq(g):
        return json.load(open(f"{AUX}/{g}.json"))["sequence"]["value"]

    def identity(q, s):
        aln = al.align(q, s)[0]
        a1, a2 = str(aln[0]), str(aln[1])
        n = sum(1 for x, y in zip(a1, a2) if x == y and x != "-")
        return n / len(q)

    mafg = useq("MAFG")
    qs = {k: mafg[v[0] - 1:v[1]] for k, v in SPEC_SEGMENTS.items()}
    ident = {}
    for nm, q in qs.items():
        ident[nm] = {}
        for g in SMALL_MAF[1:] + LARGE_MAF + AP1 + PARTNERS:
            ident[nm][g] = identity(q, useq(g))
    grp = {}
    for nm in qs:
        grp[nm] = {
            "within_small_MAF": float(np.mean([ident[nm][g] for g in SMALL_MAF[1:]])),
            "to_large_MAF": float(np.mean([ident[nm][g] for g in LARGE_MAF])),
            "to_AP1": float(np.mean([ident[nm][g] for g in AP1])),
            "to_partners": float(np.mean([ident[nm][g] for g in PARTNERS]))}
    fam = grp["EHR"]["to_large_MAF"] >= G2_FAMILY_FRACTION * grp["EHR"]["within_small_MAF"]
    out["G2_specificity"] = {
        "query": {k: {"span": list(SPEC_SEGMENTS[k]), "seq": v}
                  for k, v in qs.items()},
        "per_protein_identity": ident, "by_group": grp,
        "family_fraction_threshold": G2_FAMILY_FRACTION,
        "EHR_is_family_wide": bool(fam),
        "call": ("EHR_is_family_wide_not_small_MAF_specific" if fam
                 else "EHR_is_small_MAF_specific"),
        "note": ("同一性是序列事實，**不可**用來推論會不會交叉結合 —— "
                 "那要實測（步驟 338 的 Q1）")}
    log("G2 同一性（以 MafG 的該段為查詢）：")
    for nm in qs:
        log("   %-7s 小 MAF 之間 %.3f｜對大 MAF %.3f｜對 AP-1 %.3f｜對夥伴 %.3f"
            % (nm, grp[nm]["within_small_MAF"], grp[nm]["to_large_MAF"],
               grp[nm]["to_AP1"], grp[nm]["to_partners"]))
    log("G2 判定：%s" % out["G2_specificity"]["call"])

    # ---------------- 事先預測 ----------------
    frac_dna = float(np.mean([areas[m]["EHR"]["frac_touching_dna"] for m in areas]))
    zip_avail = float(np.mean([areas[m]["zipper"]["available_area"] for m in areas]))
    ehr_total = float(np.mean([areas[m]["EHR"]["exposed_area_including_dna_contacts"]
                               for m in areas]))
    preds = [
        {"id": "P1", "text": "G1 兩套複本一致", "conf": 0.85,
         "hit": bool(out["G1_copy_agreement"]["pass"]),
         "observed": {"spearman": rho, "agreement": agree}},
        {"id": "P2", "text": "EHR 不是小 MAF 特有（對大 MAF ≥ 小 MAF 之間的 0.70 倍）",
         "conf": 0.70, "hit": bool(fam),
         "observed": {"within_small_MAF": grp["EHR"]["within_small_MAF"],
                      "to_large_MAF": grp["EHR"]["to_large_MAF"],
                      "ratio": grp["EHR"]["to_large_MAF"]
                      / grp["EHR"]["within_small_MAF"]}},
        {"id": "P3", "text": "G3 會過（EHR 可用面積 ≥ 拉鍊面的一半）", "conf": 0.50,
         "hit": bool(out["G3_area_ratio"]["pass"]),
         "observed": out["G3_area_ratio"]["mean_ratio"]},
        {"id": "P4", "text": "EHR ≥ 1/3 的殘基直接碰 DNA", "conf": 0.65,
         "hit": bool(frac_dna >= 1 / 3), "observed": frac_dna},
        {"id": "P5", "text": "拉鍊面在複合體裡的可用面積明顯小於 EHR 的總露出面積",
         "conf": 0.70, "hit": bool(zip_avail < ehr_total),
         "observed": {"zipper_available": zip_avail,
                      "EHR_exposed_total": ehr_total}},
    ]
    out["predictions"] = {"rows": preds, "n_hit": sum(1 for p in preds if p["hit"]),
                          "n_total": len(preds)}
    for p in preds:
        log("預測 %s（信心 %.0f%%）：%s → %s"
            % (p["id"], 100 * p["conf"], p["text"], "中" if p["hit"] else "**不中**"))

    # ---------------- 判定 ----------------
    mean_ratio = out["G3_area_ratio"]["mean_ratio"] or 0.0
    if out["G3_area_ratio"]["pass"]:
        call = "surface_area_does_not_refute_the_route"
        scale = "≥ 0.50"
    elif mean_ratio < 0.05:
        call = "surface_too_small_to_target"
        scale = "< 0.05（與拉鍊面不在同一個量級）"
    else:
        call = "surface_too_small_to_target"
        scale = "0.05–0.50（小於一半）"
    out["verdict"] = {
        "call": call,
        "area_ratio_mean": mean_ratio, "v7_band": scale,
        "specificity": out["G2_specificity"]["call"],
        "frac_EHR_touching_dna": frac_dna,
        "reason": ("EHR 在 DNA 結合狀態下的可用面積是拉鍊面的 %.2f 倍（%s）；"
                   "序列層級判定 %s；EHR 有 %.0f%% 的殘基直接碰 DNA。"
                   % (mean_ratio, scale, out["G2_specificity"]["call"],
                      100 * frac_dna)),
        "cannot_claim": [
            "面積是必要非充分條件 —— 本步驟沒有做形狀、極性、口袋深度或可設計性。",
            "沒有設計任何分子，也沒有評任何既有候選。",
            "對 MafG 的 124–162 不做任何陳述（晶體沒涵蓋）。",
            "晶體的靜態 SASA 不等於活體內的可及性（一個構象、一個條件）。",
            "同一性是序列事實，不可用來推論會不會交叉結合。",
        ]}
    log("*** 判定：%s ***" % call)
    log(out["verdict"]["reason"])
    return write(0)


if __name__ == "__main__":
    sys.exit(main())
