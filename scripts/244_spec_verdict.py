#!/usr/bin/env python
"""步驟 244：依 `results/240_PREREGISTRATION.md`（含修正案 A1）判定新規格。

規格（D-007 決議 A）：**`MafG` + `MafK` 雙覆蓋，且不得交叉反應到 AP-1。**
本檔不新增任何判準，只執行預先註冊寫定的那些。所有門檻在看到 `_n20` 的
四個新 AP-1 成員分數之前就已固定。

尺度：各 target 用**自己**的打亂序列陰性對照當分母
    z = (iptm_mean − iptm_mean_scram) / iptm_sd_scram
（每個 target 自給自足，所以跨 target、跨執行混用在尺度上合法，前提是 n 與 seed 相同
 —— 修正案 A1 正是為了讓它們都是 n=20、seed=0。）

判準
----
C0 尺度自檢：打亂序列對自己的 z 必須恆為 0。
C1 陽性對照（守門）：天然 `NRF2` → `MAFG` 的 z ≥ 2.0。不過 → 尺度不可用，作廢。
C2 取樣穩定性：依修正案 A1 **降級為沿用既有 n=20 的判定**
   （`MAFG`、`MAFK` 都必須 ≥ 2.0），不再是跨取樣數的新檢定。
S1 `MafG` 覆蓋：z ≥ 2.0
S2 `MafK` 覆蓋：z ≥ 2.0
S3 AP-1 不交叉反應：對 `JUN`／`JUNB`／`JUND`／`FOS`／`FOSL1`／`FOSL2` 的**每一個**，
   要求 z(設計品) ≤ z(天然 NRF2) 在**同一個**成員上。
   （用「相對天然夥伴」而非絕對門檻的理由寫在預先註冊裡：天然 `NRF2` 自己對 `FOS`
    的 z 就是 7.91，絕對門檻會把生理上正常的親和力判成 off-target。）
S4 `MafF`：測量並記錄，不列入通過條件。

判定
----
`meets_corrected_spec`：C0–C2 全過，且 S1、S2、S3 全過
`fails_on_AP1`：S1、S2 過但 S3 有成員違反 → 需要重新設計，並指出是哪個成員
`fails_on_coverage`：S1 或 S2 不過
`VOID_*`：守門未過

事先預測（寫在 240_PREREGISTRATION.md，此處只覆述以便對照）
1. C1、C2 會過。
2. **`D1_best` 會在 S3 上失敗**，而且失敗的成員是 `FOS` 以外的至少一個
   —— 四個新成員裡至少一個超過天然夥伴的機率我給**六成**。
3. 若 `D1_best` 通過 S3，則它是這個專案第一個在有實證依據的規格下合格的候選。
4. `D2_second` 仍然失敗（既有 `FOS` z = 16.63 超過天然夥伴一倍以上）。

輸出 results/244_spec_verdict.json
"""
import json
import sys

import numpy as np
import pandas as pd

BASE = "/raid/jupyter-alz.ee09/Tonsil_to_MCL"
RES = f"{BASE}/results"
SUMMARY = f"{RES}/150_chai_summary_n20.csv"

NEG, POSB = "CTRLNEG_scram", "CTRLPOS_NRF2"
DESIGNS = ["D1_best", "D2_second"]
COVER = ["MAFG", "MAFK"]
AP1 = ["JUN", "JUNB", "JUND", "FOS", "FOSL1", "FOSL2"]
RECORD_ONLY = ["MAFF", "BACH1", "NFE2L2"]
Z_CUT = 2.0


def log(*a):
    print("[244]", *a, flush=True)


def main():
    d = pd.read_csv(SUMMARY)
    need = {"binder", "target", "n", "iptm_mean", "iptm_sd"}
    if not need.issubset(d.columns):
        raise SystemExit("彙總檔欄位不符：%s" % list(d.columns))
    log("讀入 %s：%d 列、%d 個 target、%d 個 binder"
        % (SUMMARY.split("/")[-1], len(d), d.target.nunique(), d.binder.nunique()))

    # 取樣數一致性：修正案 A1 的前提
    ns = sorted(d.n.unique())
    log("各複合體的取樣數: %s" % ns)
    if len(ns) != 1:
        log("⚠ 取樣數不一致 —— 修正案 A1 要求全部 n 相同，否則 z 不可跨 target 比較")

    neg = d[d.binder == NEG].set_index("target")

    def z(binder, target):
        r = d[(d.binder == binder) & (d.target == target)]
        if r.empty or target not in neg.index:
            return np.nan
        sd = float(neg.loc[target, "iptm_sd"])
        if not np.isfinite(sd) or sd <= 0:
            return np.nan
        return float((r.iptm_mean.iloc[0] - neg.loc[target, "iptm_mean"]) / sd)

    out = {"source": SUMMARY, "n_per_complex": [int(x) for x in ns],
           "prereg": "results/240_PREREGISTRATION.md（含修正案 A1）"}
    targets = COVER + AP1 + [t for t in RECORD_ONLY if t in set(d.target)]
    missing = [t for t in COVER + AP1 if t not in set(d.target)]
    if missing:
        out["verdict"] = "VOID_missing_targets"
        out["missing"] = missing
        log("缺少判定必需的 target：%s → 作廢" % missing)
        json.dump(out, open(f"{RES}/244_spec_verdict.json", "w"),
                  indent=2, ensure_ascii=False)
        return 1

    Z = {b: {t: z(b, t) for t in targets} for b in DESIGNS + [POSB, NEG]}
    out["z"] = Z

    log("\n=== z（各 target 以自己的打亂序列陰性對照為單位）===")
    hdr = "%-14s" + " %8s" * len(targets)
    log(hdr % ("binder", *targets))
    for b in [POSB] + DESIGNS + [NEG]:
        log(("%-14s" + " %8.2f" * len(targets)) % (b, *[Z[b][t] for t in targets]))
    log("（覆蓋要求 %s ≥ %.1f；AP-1 %s 要求 ≤ 天然 NRF2 同欄）"
        % (COVER, Z_CUT, AP1))

    # ----------------------------------------------------- C0 ---
    c0 = bool(all(abs(Z[NEG][t]) < 1e-9 for t in targets))
    out["C0_scale_sanity"] = {"pass": c0}
    # ----------------------------------------------------- C1 ---
    zp = Z[POSB]["MAFG"]
    c1 = bool(np.isfinite(zp) and zp >= Z_CUT)
    out["C1_positive_control"] = {"z_NRF2_on_MAFG": zp, "pass": c1}
    log("\nC0 尺度自檢 → %s" % ("過" if c0 else "不過"))
    log("C1 陽性對照（天然 NRF2 → MAFG z = %.2f）→ %s" % (zp, "過" if c1 else "不過"))
    if not (c0 and c1):
        out["verdict"] = "VOID_controls_failed"
        log("\n*** 判定：VOID_controls_failed —— 尺度不可用，不下任何結論 ***")
        json.dump(out, open(f"{RES}/244_spec_verdict.json", "w"),
                  indent=2, ensure_ascii=False)
        return 1

    # ----------------------------------------------------- 逐設計品 ---
    res = {}
    for b in DESIGNS:
        cov = {t: Z[b][t] for t in COVER}
        cov_ok = {t: bool(np.isfinite(v) and v >= Z_CUT) for t, v in cov.items()}
        ap1 = {}
        for t in AP1:
            zd, zn = Z[b][t], Z[POSB][t]
            ok = bool(np.isfinite(zd) and np.isfinite(zn) and zd <= zn)
            ap1[t] = {"z_design": zd, "z_natural_NRF2": zn,
                      "within_natural": ok,
                      "excess_over_natural": (float(zd - zn)
                                              if np.isfinite(zd) and np.isfinite(zn)
                                              else None)}
        viol = [t for t, v in ap1.items() if not v["within_natural"]]
        s1, s2 = cov_ok["MAFG"], cov_ok["MAFK"]
        s3 = bool(not viol)
        if not (s1 and s2):
            call = "fails_on_coverage"
        elif not s3:
            call = "fails_on_AP1"
        else:
            call = "meets_corrected_spec"
        res[b] = {"S1_MAFG": {"z": cov["MAFG"], "pass": s1},
                  "S2_MAFK": {"z": cov["MAFK"], "pass": s2},
                  "S3_AP1": {"per_member": ap1, "violations": viol, "pass": s3},
                  "S4_MAFF_recorded_only": Z[b].get("MAFF"),
                  "call": call}
        log("\n=== %s ===" % b)
        log("  S1 `MafG` z = %.2f → %s" % (cov["MAFG"], "過" if s1 else "不過"))
        log("  S2 `MafK` z = %.2f → %s" % (cov["MAFK"], "過" if s2 else "不過"))
        log("  S3 AP-1（每個成員都要 ≤ 天然 NRF2）：")
        for t in AP1:
            v = ap1[t]
            log("     %-7s 設計 %7.2f  vs 天然 %7.2f  超出 %+7.2f  %s"
                % (t, v["z_design"], v["z_natural_NRF2"],
                   v["excess_over_natural"] if v["excess_over_natural"] is not None else float("nan"),
                   "" if v["within_natural"] else "← 違反"))
        log("     → %s" % ("全部在天然夥伴之內" if s3 else "違反的成員：%s" % viol))
        log("  S4 `MafF` z = %s（只記錄，不列入條件）"
            % (("%.2f" % Z[b]["MAFF"]) if "MAFF" in Z[b] and np.isfinite(Z[b]["MAFF"]) else "—"))
        log("  **%s**" % call)

    out["per_design"] = res
    # C2（修正案 A1 降級版）：沿用既有判定
    c2 = bool(res["D1_best"]["S1_MAFG"]["pass"] and res["D1_best"]["S2_MAFK"]["pass"])
    out["C2_sampling_stability_carried_over"] = {
        "note": "修正案 A1 降級：n 統一為 20，不再有跨取樣數的獨立複製",
        "pass": c2}

    best = res["D1_best"]["call"]
    out["verdict"] = {"D1_best": best, "D2_second": res["D2_second"]["call"],
                      "any_meets_spec": [b for b in DESIGNS
                                         if res[b]["call"] == "meets_corrected_spec"]}
    log("\n" + "=" * 62)
    log("*** 判定：D1_best = %s｜D2_second = %s ***"
        % (best, res["D2_second"]["call"]))
    if best == "meets_corrected_spec":
        log("    `D1_best` 在有實證依據的新規格下**合格** ——")
        log("    這是這個專案第一個通過的候選。事先預測（六成會失敗）判錯。")
    elif best == "fails_on_AP1":
        log("    `D1_best` 的 AP-1 交叉反應超過它要取代的天然蛋白，成員：%s"
            % res["D1_best"]["S3_AP1"]["violations"])
        log("    → 需要重新設計，而且現在知道要壓住哪一個。事先預測判對。")
    elif best == "fails_on_coverage":
        log("    `D1_best` 連 `MafG`／`MafK` 的覆蓋都沒過 —— 與既有 n=20 的判定不符，需查。")

    json.dump(out, open(f"{RES}/244_spec_verdict.json", "w"),
              indent=2, ensure_ascii=False)
    log("\n→ results/244_spec_verdict.json")
    return 0


if __name__ == "__main__":
    sys.exit(main())
