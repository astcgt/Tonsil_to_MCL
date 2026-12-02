#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""步驟 336：把 eRegulon 的「顯著清單」拆成彼此獨立的 motif 群，並從原始檔重算它的連結數。

為什麼有這一步
--------------
交件版（`docs/report_template.html`）2.2 節引用 `results/81_eregulon_gc_adjusted.csv`
（577 個 TF）的顯著清單，並把它敘述成「富集的這一組並非增殖訊號，而是**同一個位點**
被多個家族自不同方向寫入：TGACTCA」。2026-12-02 為交件版每個帶數字的主張掛出處
（`scripts/115_claim_provenance.py`）時逐列核對，發現三件事：

1. 交件版列在「校正後富集」第一個的 `FOS::JUN`，padj_up = 0.2795，**不在那 54 個裡**
   —— 而同一段卻以「不耐校正」為由把七個 POU motif 降級為「趨勢」。
2. `BACH1` 與 `FOS::JUNB` 在 gained／lost／obs_frac／exp_frac_gcmatched 四欄**逐位元相同**，
   是同一組連結，不是兩筆獨立證據。這不是個案：577 列裡有多組這樣的重複，
   因為結合輪廓相同的 TF 共用同一組 peak 命中。
3. 把 54 列併成獨立群之後數目更小，而且最強的幾群不在 AP-1 家族裡。

所以「富集的這一組就是同一個位點」這句話，是把一張**列與列不獨立**的表當成獨立證據的
清單在讀。本步驟把這件事算成有腳本可依的輸出，讓交件版的更正句子指得出出處。

同時處理一個更根本的問題：**沒有任何腳本產生 `81_eregulon_gc_adjusted.csv`。**
工作目錄、git 全歷史（`git log --all -S'exp_frac_gcmatched'` 只命中加入該 CSV 本身的
那個 commit）、`results/*.log`、以及全部會話記錄裡都沒有產生它的程式；檔案 mtime 是
2026-11-21 21:52，早於編號腳本制度。它那一半可以重算：`gained`／`lost` 是
「帶該 motif 的 peak 上有幾條新生／喪失連結」，可由 `79_peak_motif_hits.csv.gz`
（6,030 peak × 816 motif 的布林矩陣）與 `52_rewiring_annotated.csv.gz`
（217,705 條 gene–peak 配對，含 gained／lost 旗標）重算。
另一半不行：`exp_frac_gcmatched`（GC 配對的期望比例）的產生程式不在倉庫，照實標明。

沒有預先註冊
------------
本步驟不檢定任何假說，只把一張既有表格重新描述並驗算，發現來自掛出處的過程而不是
事先註冊的檢定。這一點與兩項更正本身記在 `REPORT_v3.md` 第六節第 199／200 列。

用法
----
    python3 -I scripts/336_motif_group_audit.py            # 算完寫出 JSON
    python3 -I scripts/336_motif_group_audit.py --no-recompute   # 跳過重算（快）
"""
import csv
import gzip
import json
import os
import re
import sys
from collections import defaultdict

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(BASE, "results")
TABLE = os.path.join(RES, "81_eregulon_gc_adjusted.csv")
HITS = os.path.join(RES, "79_peak_motif_hits.csv.gz")
LINKS = os.path.join(RES, "52_rewiring_annotated.csv.gz")
OUT = os.path.join(RES, "336_motif_groups.json")
ALPHA = 0.05

# 交件版 2.2 節點名的 TF（含更正前列出的 FOS::JUN）
QUOTED = ["FOS::JUN", "FOS::JUNB", "FOS::JUND", "JUN", "FOSL1::JUN", "BACH1",
          "POU2F3", "POU5F1"]

# 家族歸類只看 TF 名稱，規則寫在這裡以便覆核。「其他」不細分 —— 本步驟的結論
# 不依賴它的內部組成，只依賴「AP-1 不是全部」這件事。
FAMILY = [
    ("干擾素（STAT／IRF）", r"^(STAT1::STAT2|STAT\d|IRF\d)$"),
    ("AP-1／MARE（TGACTCA）",
     r"^(FOS|FOSB|FOSL1|FOSL2|JUN|JUNB|JUND|BATF|BATF3|ATF3|BACH1|BACH2|BNC2)$"
     r"|^(FOS|FOSB|FOSL1|FOSL2|BATF)::(JUN|JUNB|JUND)$"),
    ("CREB／ATF（TGACGTCA）", r"^(CREB1|CREB3L\d|CREM|ATF1|ATF2|ATF4|ATF7)$"),
    ("GC-box（SP／KLF 等）", r"^(SP\d|KLF\d+|PATZ1|NRF1|ZFX|YY\d|GMEB1|EGR\d)$"),
]


def family_of(tfs):
    for name, pat in FAMILY:
        if any(re.match(pat, t) for t in tfs):
            return name
    return "其他"


def load_table():
    rows = list(csv.DictReader(open(TABLE, encoding="utf-8")))
    for r in rows:
        for k in ("gained", "lost"):
            r[k] = int(r[k])
        for k in ("obs_frac", "exp_frac_gcmatched", "enr", "padj_up", "padj_dn"):
            r[k] = float(r[k])
    return rows


def collapse(rows):
    """逐欄完全相同的列合成一群 —— 它們是同一組連結，不是獨立證據。"""
    g = defaultdict(list)
    for r in rows:
        g[(r["gained"], r["lost"], round(r["obs_frac"], 12),
           round(r["exp_frac_gcmatched"], 12))].append(r)
    return list(g.values())


def recompute():
    """從原始檔重算每個 motif 的 gained／lost 計數。

    定義是試出來的，不是文件寫的（產生那張表的程式不在倉庫）：數的是**帶該 motif 的
    不重複 peak 數**，不是連結數。按連結數算會整體高出 7–8%（6,417 條連結分布在
    6,041 個 peak 上）；按 peak 數算，577 個 TF 裡有 235 個與表格完全相符，其餘只差
    1–10 個 peak —— 殘差方向一致（表格比重算少），最可能是表格丟掉了少數取不到
    GC 值的 peak。所以這張表的計數**實質上可以從原始檔復原**，
    只有 `exp_frac_gcmatched` 那一欄不行。
    """
    with gzip.open(HITS, "rt", errors="replace") as fh:
        hdr = fh.readline().rstrip("\n").split(",")
        motifs = hdr[1:]
        peaks_with = {m: set() for m in motifs}
        n_peaks = 0
        for line in fh:
            parts = line.rstrip("\n").split(",")
            pid = parts[0]
            n_peaks += 1
            for m, v in zip(motifs, parts[1:]):
                if v == "True":
                    peaks_with[m].add(pid)
    gp, lp, n_links = set(), set(), 0
    with gzip.open(LINKS, "rt", errors="replace") as fh:
        for row in csv.DictReader(fh):
            n_links += 1
            if str(row["gained"]).strip().lower() in ("true", "1"):
                gp.add(row["peak_id"])
            elif str(row["lost"]).strip().lower() in ("true", "1"):
                lp.add(row["peak_id"])
    return {"n_peaks_in_matrix": n_peaks, "n_motif_columns": len(motifs),
            "n_links_scanned": n_links,
            "n_gained_peaks": len(gp), "n_lost_peaks": len(lp),
            "counting_unit": "帶該 motif 的不重複 peak 數（試出來的定義，見 docstring）",
            "per_motif": {m: {"gained": len(gp & peaks_with[m]),
                              "lost": len(lp & peaks_with[m])} for m in motifs}}


def main():
    rows = load_table()
    up = [r for r in rows if r["padj_up"] < ALPHA]
    dn = [r for r in rows if r["padj_dn"] < ALPHA]
    gu, gd = collapse(up), collapse(dn)
    dups = [g for g in collapse(rows) if len(g) > 1]

    fam = defaultdict(lambda: {"groups": 0, "enr": []})
    for grp in gu:
        f = family_of([r["tf"] for r in grp])
        fam[f]["groups"] += 1
        fam[f]["enr"].append(grp[0]["enr"])
    families = {f: {"groups": v["groups"],
                    "pct_of_groups": round(100.0 * v["groups"] / len(gu), 1),
                    "mean_enr": round(sum(v["enr"]) / len(v["enr"]), 4),
                    "max_enr": round(max(v["enr"]), 4)}
                for f, v in fam.items()}

    by = {r["tf"]: r for r in rows}
    quoted = {}
    for t in QUOTED:
        r = by.get(t)
        if r is None:
            continue
        same = sorted(x["tf"] for g in dups for x in g
                      if any(y["tf"] == t for y in g) and x["tf"] != t)
        quoted[t] = {"enr": round(r["enr"], 4), "padj_up": r["padj_up"],
                     "padj_dn": r["padj_dn"], "gained": r["gained"], "lost": r["lost"],
                     "enriched_after_correction": bool(r["padj_up"] < ALPHA),
                     "depleted_after_correction": bool(r["padj_dn"] < ALPHA),
                     "identical_rows": same}

    # 49 群的 enr 值自己是什麼形狀 —— 結論稽核的 A5 要這一行，而且它會決定
    # 結論敢寫到什麼程度：若呈雙峰，「AP-1 一堆、其餘一堆」才講得通；
    # 若連續，就只能比區塊大小與平均值。判定規則不在這裡複製，呼叫步驟 306。
    import importlib.util as _u
    _sp = _u.spec_from_file_location("gv", os.path.join(
        os.path.dirname(os.path.abspath(__file__)), "306_gate_validator.py"))
    _gv = _u.module_from_spec(_sp)
    _argv, sys.argv = sys.argv, ["306"]
    try:
        _sp.loader.exec_module(_gv)
    except SystemExit:
        pass
    sys.argv = _argv
    _sh = _gv.shape(sorted(g[0]["enr"] for g in gu))

    top = sorted(gu, key=lambda g: -g[0]["enr"])[:6]
    out = {
        "step": 336,
        "source_table": "results/81_eregulon_gc_adjusted.csv",
        "source_table_has_no_script_in_repo": True,
        "alpha": ALPHA,
        "n_tf_rows": len(rows),
        "n_enriched_tf": len(up),
        "n_depleted_tf": len(dn),
        "n_independent_groups_enriched": len(gu),
        "n_independent_groups_depleted": len(gd),
        "n_duplicate_groups_whole_table": len(dups),
        "n_tf_in_duplicate_groups": sum(len(g) for g in dups),
        "families_enriched": families,
        "top_groups_enriched": [
            {"enr": round(g[0]["enr"], 4), "padj_up": g[0]["padj_up"],
             "gained": g[0]["gained"], "lost": g[0]["lost"],
             "tfs": sorted(r["tf"] for r in g),
             "family": family_of([r["tf"] for r in g])} for g in top],
        "quoted_in_deliverable": quoted,
        "enr_shape_of_independent_groups": {
            "n": int(_sh["n"]), "sd": round(float(_sh["sd"]), 4),
            "max_gap": round(float(_sh["max_gap"]), 4),
            "main_sd": round(float(_sh["main_sd"]), 4),
            "gap_over_main_sd": round(float(_sh["gap_over_main_sd"]), 4),
            "gap_crit": round(float(_sh["gap_crit_95"]), 4),
            "verdict": _sh["shape_verdict"], "why": _sh["shape_verdict_why"],
            "min": round(min(g[0]["enr"] for g in gu), 4),
            "max": round(max(g[0]["enr"] for g in gu), 4)},
        "cannot_be_recomputed": [
            "exp_frac_gcmatched：GC 配對期望比例，產生它的程式不在倉庫"],
    }
    if "--no-recompute" not in sys.argv:
        rc = recompute()
        agree, differ = [], []
        for t, r in by.items():
            pm = rc["per_motif"].get(t)
            if pm is None:
                continue
            (agree if (pm["gained"] == r["gained"] and pm["lost"] == r["lost"])
             else differ).append(t)
        rc["n_tf_checked"] = len(agree) + len(differ)
        rc["n_tf_agree"] = len(agree)
        rc["n_tf_differ"] = len(differ)
        # 不相符的那些差多少 —— 只說「不符」會把「差 1 個 peak」和「差一個數量級」
        # 混為一談，而這裡全部是前者
        d = [max(abs(rc["per_motif"][t]["gained"] - by[t]["gained"]),
                 abs(rc["per_motif"][t]["lost"] - by[t]["lost"])) for t in differ]
        rc["differ_abs_max"] = max(d) if d else 0
        rc["differ_abs_median"] = sorted(d)[len(d) // 2] if d else 0
        rc["differ_direction"] = ("重算一律 ≥ 表格" if all(
            rc["per_motif"][t]["gained"] >= by[t]["gained"] and
            rc["per_motif"][t]["lost"] >= by[t]["lost"] for t in differ)
            else "方向不一致")
        rc["differ_examples"] = {t: {"table": {"gained": by[t]["gained"],
                                               "lost": by[t]["lost"]},
                                     "recomputed": rc["per_motif"][t]}
                                 for t in sorted(differ)[:8]}
        del rc["per_motif"]
        out["recompute_from_primary_files"] = rc
    json.dump(out, open(OUT, "w", encoding="utf-8"), ensure_ascii=False, indent=1,
              sort_keys=True)

    print("步驟 336：eRegulon 顯著清單的獨立性稽核")
    print("  表格 %d 列；校正後富集 %d 個 TF → **%d 個獨立群**；耗竭 %d 個 → %d 群"
          % (len(rows), len(up), len(gu), len(dn), len(gd)))
    print("  整張表有 %d 組逐欄完全相同的列，涵蓋 %d 個 TF"
          % (len(dups), sum(len(g) for g in dups)))
    print("  富集群的家族組成：")
    for f, v in sorted(families.items(), key=lambda kv: -kv[1]["groups"]):
        print("    %-22s %2d 群（%4.1f%%）平均 enr %.2f 最高 %.2f"
              % (f, v["groups"], v["pct_of_groups"], v["mean_enr"], v["max_enr"]))
    sh = out["enr_shape_of_independent_groups"]
    print("  49 群 enr 的形狀：sd %.4f、最大相鄰間隔 %.4f、主群 sd %.4f → 多峰判定「%s」"
          % (sh["sd"], sh["max_gap"], sh["main_sd"], sh["verdict"]))
    print("  最強的三群：")
    for g in out["top_groups_enriched"][:3]:
        print("    enr %.4f  %-28s %s" % (g["enr"], "、".join(g["tfs"]), g["family"]))
    print("  交件版點名的 TF：")
    for t, v in quoted.items():
        print("    %-11s enr %.4f padj_up %.3g  %s%s"
              % (t, v["enr"], v["padj_up"],
                 "校正後富集" if v["enriched_after_correction"] else "**校正後不顯著**",
                 "；與 %s 逐欄相同" % "、".join(v["identical_rows"])
                 if v["identical_rows"] else ""))
    if "recompute_from_primary_files" in out:
        rc = out["recompute_from_primary_files"]
        print("  從原始檔重算（數 peak 數）：%d 個 TF 裡 %d 個完全相符；"
              "其餘 %d 個最大差 %d 個 peak、中位差 %d 個（%s）"
              % (rc["n_tf_checked"], rc["n_tf_agree"], rc["n_tf_differ"],
                 rc["differ_abs_max"], rc["differ_abs_median"], rc["differ_direction"]))
    print("  寫出 %s" % os.path.relpath(OUT, BASE))


if __name__ == "__main__":
    main()
