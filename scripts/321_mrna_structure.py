#!/usr/bin/env python
"""步驟 321：設計的 mRNA 5′ 端會不會把轉譯起始擋住。

規則來自 `results/321_PREREGISTRATION.md`。

步驟 318 的限制欄位第 3 條明寫「不含二級結構計算」，而那是 B 路線（mRNA–LNP）
最該檢查的一件事。本支補上它：摺前 120 nt，量起始密碼子 ±15 nt 的平均未配對機率，
並用 **200 次同義重編碼**（保護蛋白質序列）當虛無。

**唯一可失敗的守門是 G1**：把一段強 GC 莖環插進 5′UTR，可及性必須明顯下降 ——
偵測不到故意插入的莖環，就表示這把尺沒有在量結構。
天然 α-globin 是**參考點不是守門**（天然 mRNA 常比隨機序列更有結構）。

用法：env/tonsilmcl/bin/python -I scripts/321_mrna_structure.py
"""
# preflight-env: env/tonsilmcl
import importlib.util as _u
import json
import os
import sys

import numpy as np
import pandas as pd

BASE = "/raid/jupyter-alz.ee09/Tonsil_to_MCL"
RES = f"{BASE}/results"

WINDOW = 120             # 摺的視窗（nt）：5′UTR 37 ＋ CDS 前 83
FLANK = 15               # 起始密碼子 ±FLANK
N_NULL = 200             # 同義重編碼次數
CODON_FLOOR = 0.10       # 候選同義碼的家族內比例下限（與 318 相同）
SEED = 0
G1_MIN_DROP = 0.10       # G1：插入莖環後可及性至少要掉這麼多
H1_PCTL = 0.10           # H1：不得落在自己虛無的最低這個比例
# G1 用的強 GC 莖環：12 nt 莖 ＋ 4 nt 環 ＋ 反向互補
HAIRPIN_STEM = "GGGCGCGCGCCC"
HAIRPIN_LOOP = "AAAA"

_sp = _u.spec_from_file_location("_m318", f"{BASE}/scripts/318_mrna_design.py")
_m318 = _u.module_from_spec(_sp)
try:
    _sp.loader.exec_module(_m318)
except SystemExit:
    pass

_sp6 = _u.spec_from_file_location("_m306", f"{BASE}/scripts/306_gate_validator.py")
_m306 = _u.module_from_spec(_sp6)
try:
    _sp6.loader.exec_module(_m306)
except SystemExit:
    pass


def log(*a):
    print("[321]", *a, flush=True)


def revcomp(s):
    return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def accessibility(dna, start_pos):
    """起始密碼子 ±FLANK 的平均未配對機率。start_pos 是 1-based 的 A。"""
    import RNA
    rna = dna.replace("T", "U")
    fc = RNA.fold_compound(rna)
    fc.pf()
    bpp = fc.bpp()
    n = len(rna)
    paired = np.zeros(n + 2)
    for i in range(1, n + 1):
        row = bpp[i]
        for j in range(i + 1, n + 1):
            p = row[j]
            if p:
                paired[i] += p
                paired[j] += p
    unp = 1.0 - paired[1:n + 1]
    lo = max(0, start_pos - 1 - FLANK)
    hi = min(n, start_pos - 1 + FLANK + 1)
    seg = unp[lo:hi]
    return float(np.mean(seg)) if len(seg) else float("nan")


def synonymous_variants(cds, fam, rng, n):
    """對 cds 做 n 次同義重編碼（蛋白質不變）。"""
    aa = _m318.translate(cds)
    cand = {}
    for a, lst in fam.items():
        keep = [c for c, f in lst if f >= CODON_FLOOR]
        cand[a] = keep if keep else [lst[0][0]]
    out = []
    for _ in range(n):
        out.append("".join(cand[x][rng.integers(len(cand[x]))] for x in aa))
    return out


def main():
    out = {"prereg": "results/321_PREREGISTRATION.md",
           "tool": "ViennaRNA（已裝，裝後以 GGGGAAAACCCC 的已知答案自檢通過）",
           "window_nt": WINDOW, "flank": FLANK, "n_null": N_NULL, "seed": SEED,
           "metric": ("起始密碼子 ±%d nt 的平均未配對機率（配分函數），"
                      "摺前 %d nt" % (FLANK, WINDOW)),
           "null": "同義重編碼（蛋白質不變），用步驟 315 的密碼子表",
           "alpha_globin_is_reference_not_gate":
               "天然 mRNA 常比隨機序列更有結構，所以不當守門",
           "rows": [], "gates": {}}

    def write(rc):
        json.dump(out, open(f"{RES}/321_mrna_structure.json", "w"), indent=2,
                  ensure_ascii=False)
        return rc

    src = f"{RES}/318_mrna.json"
    if not os.path.exists(src):
        sys.exit("[321] 缺 %s —— 先跑 scripts/318_mrna_design.py" % src)
    d318 = json.load(open(src))
    u5 = d318["utrs"]["five_prime"]["seq"]
    fam = _m318.load_table()
    rng = np.random.default_rng(SEED)
    start = len(u5) + 1                      # 1-based：CDS 第一個鹼基就是 A
    log("5′UTR %d nt（%s），起始密碼子在第 %d 位；視窗 %d nt"
        % (len(u5), d318["utrs"]["five_prime"]["gene"], start, WINDOW))

    # --- G0：錨點必須真的是起始密碼子（可能失敗）---
    # 第一版**假設**了 `start` 位置是 AUG 的 A 卻沒有檢查，而 318 第一版輸出的
    # 五個構築以 `CTG` 起始（設計的黏合劑是 de novo 序列、以白胺酸開頭），
    # 所以量到的是「CDS 起點附近」而不是「起始密碼子附近」。
    # 318 現在有 G4 擋這件事，而本步驟也要自己檢查，不依賴上游。
    bad0 = []
    for nm in sorted(d318["constructs"]):
        c = d318["constructs"][nm]["cds"]
        if not c.startswith("ATG"):
            bad0.append(nm)
    out["gates"]["G0_anchor_is_start_codon"] = {
        "pass": bool(not bad0), "failed": bad0,
        "why": "錨點不是 AUG 的話，這個指標量的不是起始密碼子的可及性"}
    log("G0 錨點檢查：%d/%d 個構築的 CDS 以 ATG 起始 → %s"
        % (len(d318["constructs"]) - len(bad0), len(d318["constructs"]),
           "過" if not bad0 else "**不過**（%s）" % "、".join(bad0)))
    if bad0:
        out["verdict"] = {"call": "VOID_anchor_not_start_codon", "failed": bad0}
        log("*** 判定：VOID_anchor_not_start_codon ***")
        return write(1)

    # --- 獨立性檢查：視窗內有幾條不同的序列 ---
    # 第一版報了「六個構築都通過」，但視窗只有 120 nt，而五個構築都以同一段黏合劑
    # 開頭、318 的最佳化又是決定性的 —— 所以視窗內其實只有**兩條**不同的序列。
    # 「六個」是膨脹的計數，必須數出來並照實報。
    windows = {}
    for nm in sorted(d318["constructs"]):
        w = (u5 + d318["constructs"][nm]["cds"])[:WINDOW]
        windows.setdefault(w, []).append(nm)
    out["independence"] = {
        "n_constructs": len(d318["constructs"]),
        "n_distinct_windows": len(windows),
        "groups": [{"constructs": v, "cds_head": k[len(u5):len(u5) + 30]}
                   for k, v in windows.items()],
        "note": ("視窗內相同的構築不是獨立的量測；H1 的「幾個通過」要按"
                 "**不同序列數**而不是構築數來讀")}
    log("獨立性：%d 個構築在 %d nt 視窗內只有 **%d 條不同的序列**"
        % (len(d318["constructs"]), WINDOW, len(windows)))
    for g in out["independence"]["groups"]:
        log("   %d 個構築共用同一視窗：%s" % (len(g["constructs"]),
                                            "、".join(g["constructs"])))

    # --- G1：已知答案（插入**與起始區互補**的序列）---
    # 第一版插的是自我配對的莖環，它不作用在被量的位置上（見註冊增補一）：
    # 莖環自己被偵測為有結構（它那 28 nt 的未配對機率 0.1433），但起始密碼子
    # 的可及性沒有被遮住。**陽性對照必須擾動被量的那個量。**
    names = sorted(d318["constructs"])
    probe = names[0]
    cds0 = d318["constructs"][probe]["cds"]
    plain = (u5 + cds0)[:WINDOW]
    acc_plain = accessibility(plain, start)
    target = (u5 + cds0)[start - 1 - 10:start - 1 + 11]   # 起始密碼子 ±10
    occl = revcomp(target)
    u5_occ = u5[:5] + occl + u5[5:]
    start_occ = len(u5_occ) + 1
    acc_occ = accessibility((u5_occ + cds0)[:WINDOW + len(occl)], start_occ)
    drop = acc_plain - acc_occ
    ok1 = bool(drop >= G1_MIN_DROP)
    # 附加診斷（不再當守門）：自我配對的莖環 —— 保留它是為了記錄工具在結構
    # 所在的位置確實偵測得到結構。
    hp = HAIRPIN_STEM + HAIRPIN_LOOP + revcomp(HAIRPIN_STEM)
    u5_hp = u5[:10] + hp + u5[10:]
    acc_hp = accessibility((u5_hp + cds0)[:WINDOW + len(hp)], len(u5_hp) + 1)
    out["gates"]["G1_occluder_detected"] = {
        "probe_construct": probe, "occluder_len": len(occl),
        "occluder_is": "起始密碼子 ±10 的反向互補，所以與被量的視窗配對",
        "acc_plain": acc_plain, "acc_occluded": acc_occ,
        "drop": drop, "min_drop": G1_MIN_DROP, "pass": ok1,
        "blind": False,
        "disclosure": ("更換後的對照在寫增補時已試過（0.5053 → 0.0797），"
                       "所以不是盲的；門檻維持原本的 0.10，未因已知效果而調整")}
    out["diagnostic_selfpairing_hairpin"] = {
        "acc_hairpinned_start_codon": acc_hp,
        "delta_vs_plain": acc_hp - acc_plain,
        "why_it_failed": ("莖環自我配對，不遮住下游的起始密碼子，"
                          "甚至可能讓它更可及；工具本身是靈敏的")}
    log("G1 插入 %d nt「起始區反向互補」序列：可及性 %.4f → %.4f"
        "（下降 %.4f，門檻 %.2f）→ %s"
        % (len(occl), acc_plain, acc_occ, drop, G1_MIN_DROP,
           "過" if ok1 else "**不過**"))
    log("   附加診斷（舊對照，已不當守門）：自我配對莖環讓起始密碼子可及性 "
        "%.4f → %.4f（%+.4f）—— 擾動沒作用在被量的位置上"
        % (acc_plain, acc_hp, acc_hp - acc_plain))
    if not ok1:
        out["verdict"] = {"call": "VOID_tool_not_sensitive",
                          "meaning": "連與起始區互補的插入都遮不住，這把尺沒有在量結構"}
        log("*** 判定：VOID_tool_not_sensitive ***")
        return write(1)

    # --- 各構築 ＋ 同義虛無 ---
    rows, best = [], {}
    for nm in names:
        cds = d318["constructs"][nm]["cds"]
        real = accessibility((u5 + cds)[:WINDOW], start)
        n_cds = WINDOW - len(u5)
        seg = cds[:n_cds - (n_cds % 3)]      # 只重編碼完整的密碼子
        variants = synonymous_variants(seg, fam, rng, N_NULL)
        accs, seqs = [], []
        for v in variants:
            full = (u5 + v + cds[len(seg):])[:WINDOW]
            a = accessibility(full, start)
            if np.isfinite(a):
                accs.append(a)
                seqs.append(v)
        accs = np.asarray(accs, float)
        if len(accs) < N_NULL * 0.9:
            out["verdict"] = {"call": "VOID_incomplete",
                              "detail": "%s 只算出 %d/%d 個同義變體"
                                        % (nm, len(accs), N_NULL)}
            log("*** VOID_incomplete：%s 只算出 %d ***" % (nm, len(accs)))
            return write(1)
        sh = _m306.shape(accs)
        pctl = float((accs < real).mean())
        i_best = int(np.argmax(accs))
        best[nm] = {"gain": float(accs[i_best] - real),
                    "recoded_cds_window": seqs[i_best]}
        rows.append({"construct": nm, "accessibility": real,
                     "null_median": float(np.median(accs)),
                     "null_sd": sh["sd"], "null_max_gap": sh["max_gap"],
                     "null_main_sd": sh["main_sd"],
                     "null_gap_over_main_sd": sh["gap_over_main_sd"],
                     "null_gap_crit_95": sh["gap_crit_95"],
                     "null_multimodal": bool(sh["suspected_multimodal"]),
                     "n_null": int(len(accs)), "percentile": pctl,
                     "pass_H1": bool(pctl > H1_PCTL),
                     "best_variant_gain": best[nm]["gain"]})
        log("  %-16s 可及性 %.4f｜虛無中位 %.4f（sd %.4f）｜百分位 %.3f → %s"
            "｜最佳同義變體 +%.4f"
            % (nm, real, np.median(accs), sh["sd"], pctl,
               "過" if pctl > H1_PCTL else "**不過**", best[nm]["gain"]))

    # --- α-globin 參考點（不是守門）---
    tri = _m318.split_utrs(_m318.Fasta(_m318.FA, _m318.FAI), "HBA1")
    ref = None
    if tri is not None:
        ru5, _ru3, rcds = tri
        ref_acc = accessibility((ru5 + rcds)[:WINDOW], len(ru5) + 1)
        n_cds = WINDOW - len(ru5)
        rseg = rcds[:n_cds - (n_cds % 3)]
        rvars = synonymous_variants(rseg, fam, rng, N_NULL)
        racc = [accessibility((ru5 + v + rcds[len(rseg):])[:WINDOW], len(ru5) + 1)
                for v in rvars]
        racc = np.asarray([x for x in racc if np.isfinite(x)], float)
        ref = {"gene": "HBA1", "accessibility": ref_acc,
               "null_median": float(np.median(racc)),
               "percentile": float((racc < ref_acc).mean()),
               "below_own_null_median": bool(ref_acc < np.median(racc))}
        log("\n參考點 天然 HBA1：可及性 %.4f｜自己的同義虛無中位 %.4f｜百分位 %.3f"
            "（事先預測它會低於虛無中位：%s）"
            % (ref_acc, np.median(racc), ref["percentile"],
               "**對**" if ref["below_own_null_median"] else "**錯**"))
    out["alpha_globin_reference"] = ref

    df = pd.DataFrame(rows)
    df.to_csv(f"{RES}/321_mrna_structure.csv", index=False)
    out["rows"] = rows
    out["best_synonymous_variants"] = best

    # --- V7：檢定力（虛無型結論）---
    floor = float(df.null_sd.median())
    out["V7_power"] = {"hairpin_effect": drop, "detectable_floor_null_sd": floor,
                       "ratio": (drop / floor if floor > 0 else float("inf")),
                       "underpowered": bool(drop < floor)}
    log("V7 檢定力：莖環效應 %.4f vs 虛無 sd 中位 %.4f（比值 %.1f）→ %s"
        % (drop, floor, drop / floor if floor > 0 else float("inf"),
           "**無檢定力**" if drop < floor else "有檢定力"))

    n_fail = int((~df.pass_H1).sum())
    mm = int(df.null_multimodal.sum())
    if mm:
        log("V3 提醒：%d 個構築的同義虛無疑似多峰，那些只看百分位不看 sd" % mm)
    out["H1"] = {"threshold_percentile": H1_PCTL,
                 "n_constructs": int(len(df)), "n_failing": n_fail,
                 "failing": df.loc[~df.pass_H1, "construct"].tolist(),
                 "pass": bool(n_fail == 0)}
    if out["V7_power"]["underpowered"]:
        call = "no_power"
    elif n_fail == 0:
        call = "no_unusual_5prime_structure"
    else:
        call = "some_constructs_unusually_structured"
    out["verdict"] = {
        "call": call,
        "meaning": ("六個構築都沒有落在自己同義虛無的最低 10% —— "
                    "**只代表「不比同義隨機更差」，不代表結構很好**"
                    if call == "no_unusual_5prime_structure" else
                    ("莖環效應小於虛無 sd，這把尺分不出來"
                     if call == "no_power" else
                     "有構築落在自己虛無的最低 10%，已輸出可及性最高的同義變體"))}
    log("\n*** 判定：%s ***" % call)
    log("提醒：結論要先寫 results/321_CONCLUSION_AUDIT.md 並通過 313 檢查")
    return write(0)


if __name__ == "__main__":
    sys.exit(main())
