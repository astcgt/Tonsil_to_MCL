#!/usr/bin/env python
"""步驟 281：六個合格突變體上完整 11 標的檢定盤。

規則來自 `results/281_PREREGISTRATION.md`（在跑之前提交，commit f9cd7a3）。
z 的定義與 `scripts/269_redesign.py`、`244_spec_verdict.py` 逐字相同：
    z(b, t) = (iptm_mean(b, t) − iptm_mean(scram, t)) / iptm_sd(scram, t)
"""
import glob
import json
import sys

import numpy as np
import pandas as pd

BASE = "/raid/jupyter-alz.ee09/Tonsil_to_MCL"
RES = f"{BASE}/results"
OUT = f"{RES}/150_chai_mut"

ALL_TARGETS = ["MAFG", "MAFK", "MAFF", "BACH1", "NFE2L2",
               "JUN", "JUNB", "JUND", "FOS", "FOSL1", "FOSL2"]
AP1 = ["JUN", "JUNB", "JUND", "FOS", "FOSL1", "FOSL2"]
RECORD_ONLY = ["MAFF", "BACH1", "NFE2L2"]
MUTANTS = ["M_R70A", "M_E67A", "M_RRRtoAAA", "M_allArgA",
           "M_RRRtoEEE", "M_R70A_E67A"]
REFS = ["D1_best", "CTRLPOS_NRF2", "CTRLNEG_scram"]
T_MIN_Z = 2.0
EXPECT_N = 20


def log(*a):
    print("[281]", *a, flush=True)


def collect():
    """**自己**從 npz 收分數，不呼叫別人的腳本。

    為什麼（2026-11-28 實測，代價很高）：原本這裡呼叫
    `269_redesign.py --score_only --targets <11 個>`，而那支在守門判否時會
    **覆寫它自己的 `results/269_redesign.json`** —— 當時 11 個 target 還沒跑完，
    新 target 的 z 是 NaN、C0 判否，於是它把**已經成功的判定覆寫成 VOID**。
    那個檔還沒提交，git 救不回來（靠備份的摘要與 npz 原始檔才完全重建）。
    教訓：一支腳本不可以去觸發另一支會改寫共用輸出的腳本。
    本步驟只讀 npz、只寫自己的 `281_*`。
    """
    rows = []
    for t in ALL_TARGETS:
        for b in MUTANTS + REFS:
            fs = sorted(glob.glob(f"{OUT}/{t}__{b}/scores.model_idx_*.npz"))
            for f in fs:
                try:
                    z = np.load(f)
                    rows.append({"target": t, "binder": b,
                                 "iptm": float(np.asarray(z["iptm"]).ravel()[0])})
                except Exception:
                    continue
    if not rows:
        raise SystemExit("沒有收到任何分數")
    D = pd.DataFrame(rows)
    S = (D.groupby(["binder", "target"])
          .agg(n=("iptm", "size"), iptm_mean=("iptm", "mean"),
               iptm_sd=("iptm", "std")).reset_index())
    S.to_csv(f"{RES}/281_summary_11targets.csv", index=False)
    log("自行收分數：%d 格、%d 個 target、%d 個 binder"
        % (len(S), S.target.nunique(), S.binder.nunique()))
    return S


def main():
    S = collect()

    # **取樣數閘門**：不完整的複合體進了平均會安靜產生錯的 iptm_mean
    bad_n = S[S.n != EXPECT_N]
    if len(bad_n):
        log("⚠ 取樣數不是 %d 的複合體 %d 個：" % (EXPECT_N, len(bad_n)))
        for _, r in bad_n.head(10).iterrows():
            log("   %s__%s n=%d" % (r.target, r.binder, r.n))

    def val(b, t, col="iptm_mean"):
        m = S[(S.binder == b) & (S.target == t)]
        return float(m[col].iloc[0]) if len(m) else np.nan

    def z(b, t):
        ns, nsd = val("CTRLNEG_scram", t), val("CTRLNEG_scram", t, "iptm_sd")
        return ((val(b, t) - ns) / nsd
                if nsd and np.isfinite(nsd) and nsd > 0 else np.nan)

    out = {"prereg": "results/281_PREREGISTRATION.md",
           "targets": ALL_TARGETS, "mutants": MUTANTS,
           "n_incomplete_complexes": int(len(bad_n)),
           "incomplete": bad_n[["target", "binder", "n"]].to_dict("records")}

    # ---- 覆蓋度：缺任何一格就不判 ----
    missing = [(b, t) for b in MUTANTS + REFS for t in ALL_TARGETS
               if not np.isfinite(val(b, t))]
    out["coverage"] = {"n_expected": len(MUTANTS + REFS) * len(ALL_TARGETS),
                       "n_missing": len(missing),
                       "missing": ["%s__%s" % (t, b) for b, t in missing[:30]]}
    log("覆蓋度：缺 %d / %d 格" % (len(missing), len(MUTANTS + REFS) * len(ALL_TARGETS)))
    if missing or len(bad_n):
        out["verdict"] = {"call": "INCOMPLETE_not_judged",
                          "note": "缺格或取樣數不足 → 不判定（取樣不完整的平均會安靜出錯）"}
        json.dump(out, open(f"{RES}/281_fullpanel.json", "w"), indent=1,
                  ensure_ascii=False)
        log("\n*** 判定：INCOMPLETE_not_judged ***")
        return 0

    # ---- C0 / C1 / C2 ----
    c0 = bool(all(abs(z("CTRLNEG_scram", t)) < 1e-9 for t in ALL_TARGETS))
    c1z = z("CTRLPOS_NRF2", "MAFG")
    c1 = bool(c1z >= T_MIN_Z)
    c2 = bool(val("D1_best", "FOSL1") > val("CTRLPOS_NRF2", "FOSL1"))
    out["C0_scale"] = {"pass": c0}
    out["C1_positive_control"] = {"z_NRF2_MAFG": float(c1z), "pass": c1}
    out["C2_reference_reproduces_gap"] = {
        "D1_FOSL1": val("D1_best", "FOSL1"),
        "NRF2_FOSL1": val("CTRLPOS_NRF2", "FOSL1"), "pass": c2}
    log("\nC0 尺度自檢 → %s" % ("過" if c0 else "**否**"))
    log("C1 天然 NRF2 → MAFG 的 z = %.2f → %s" % (c1z, "過" if c1 else "**否**"))
    log("C2 未突變 D1_best 在 FOSL1 上 %.4f vs 天然 %.4f → %s"
        % (val("D1_best", "FOSL1"), val("CTRLPOS_NRF2", "FOSL1"),
           "重現缺口" if c2 else "**未重現，批次不可比**"))
    if not (c0 and c1 and c2):
        out["verdict"] = {"call": "VOID_controls_failed"}
        json.dump(out, open(f"{RES}/281_fullpanel.json", "w"), indent=1,
                  ensure_ascii=False)
        log("\n*** 判定：VOID_controls_failed ***")
        return 0

    # ---- T1 / T2 / T3 ----
    log("\n=== 完整檢定盤（T3：六個 AP-1 成員每一個都要 ≤ 天然 NRF2）===")
    hdr = "%-14s %7s %7s  " % ("binder", "MafG z", "MafK z")
    hdr += " ".join("%8s" % t for t in AP1) + "   完整合格"
    log(hdr)
    rows, passing = [], []
    for b in ["D1_best"] + MUTANTS:
        zg, zk = z(b, "MAFG"), z(b, "MAFK")
        over = {t: val(b, t) - val("CTRLPOS_NRF2", t) for t in AP1}
        viol = [t for t in AP1 if over[t] > 0]
        ok = bool(zg >= T_MIN_Z and zk >= T_MIN_Z and not viol)
        if b in MUTANTS and ok:
            passing.append(b)
        line = "%-14s %7.2f %7.2f  " % (b, zg, zk)
        line += " ".join("%+8.4f" % over[t] for t in AP1)
        line += "   %s" % ("**是**" if ok else ("違反:" + ",".join(viol) if viol
                                                else "z 不足"))
        log(line)
        rows.append(dict(binder=b, z_mafg=zg, z_mafk=zk,
                         **{"over_" + t: over[t] for t in AP1},
                         violations=";".join(viol), full_pass=ok))
    out["T_results"] = rows
    out["T4_record_only"] = {b: {t: z(b, t) for t in RECORD_ONLY}
                             for b in ["CTRLPOS_NRF2", "D1_best"] + MUTANTS}
    log("\nT4（只記錄）%s 的 z：" % "／".join(RECORD_ONLY))
    for b in ["CTRLPOS_NRF2", "D1_best"] + MUTANTS:
        log("  %-14s %s" % (b, "  ".join("%s %6.2f" % (t, z(b, t))
                                         for t in RECORD_ONLY)))

    pd.DataFrame(rows).to_csv(f"{RES}/281_fullpanel.csv", index=False)
    out["verdict"] = {
        "call": ("full_panel_passed" if passing else "full_panel_all_failed"),
        "n_passing": len(passing), "passing": passing,
        "n_tested": len(MUTANTS)}
    json.dump(out, open(f"{RES}/281_fullpanel.json", "w"), indent=1,
              ensure_ascii=False)
    log("\n" + "=" * 62)
    log("*** 判定：%s —— 完整 11 標的合格 %d/%d ***"
        % (out["verdict"]["call"], len(passing), len(MUTANTS)))
    if passing:
        log("    通過完整檢定盤：%s" % passing)
    log("→ results/281_fullpanel.json、281_fullpanel.csv")
    return 0


if __name__ == "__main__":
    sys.exit(main())
