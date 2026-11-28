#!/usr/bin/env python
"""步驟 276：Q2 的跨癌種變異是不是統計量自己的假象。

規則來自 `results/276_PREREGISTRATION.md`（在跑之前提交，commit dcc524e）。
零新運算 —— 只用步驟 266 已產出的逐資料集表。
注意：該預先註冊已聲明本步驟的假設是**診斷產生的，不是盲測**。
"""
import json
import sys

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

BASE = "/raid/jupyter-alz.ee09/Tonsil_to_MCL"
RES = f"{BASE}/results"
MIN_CT = 3
MIN_USABLE = 10
BONF_P = 0.0125
H1_MIN_R = 0.5


def log(*a):
    print("[276]", *a, flush=True)


def main():
    D = pd.read_csv(f"{RES}/266_narrowing.csv")
    out = {"prereg": "results/276_PREREGISTRATION.md",
           "note": "假設為診斷產生，非盲測；現有公開資料已用盡，無法做保留集確認",
           "n_total": int(len(D))}

    # ---- G0 退化排除 ----
    deg = (D.n_celltypes_normal < MIN_CT) | (D.narrowing_ratio == 1.0)
    U = D[~deg].copy()
    out["G0"] = {"n_excluded": int(deg.sum()),
                 "excluded": D.loc[deg, "tumour"].tolist(),
                 "n_usable": int(len(U)),
                 "rule": "n_celltypes_normal >= %d 且 narrowing_ratio != 1.0" % MIN_CT,
                 "underpowered": bool(len(U) < MIN_USABLE)}
    log("G0 排除 %d 個退化資料集：%s"
        % (deg.sum(), "、".join(D.loc[deg, "tumour"].tolist()) or "無"))
    log("   可用 %d 個（門檻 ≥%d）" % (len(U), MIN_USABLE))
    if len(U) < MIN_USABLE:
        out["verdict"] = {"call": "underpowered"}
        json.dump(out, open(f"{RES}/276_narrowing_confound.json", "w"),
                  indent=1, ensure_ascii=False)
        log("*** 判定：underpowered ***")
        return 0

    U["imbalance"] = np.log10(U.n_tumour / U.n_normal)
    CANDS = [("ect_heldout_normal", "天花板效應（正常參照的多樣度）"),
             ("recovery_heldout", "對照準確度（保留正常細胞的還原率）"),
             ("n_celltypes_normal", "標註粒度"),
             ("imbalance", "細胞數不平衡 log10(腫瘤/正常)")]
    rows = []
    log("\n=== 四個事先寫死的候選（Bonferroni 門檻 p < %.4f）===" % BONF_P)
    for col, desc in CANDS:
        r, p = spearmanr(U[col], U.narrowing_ratio)
        sig = bool(abs(r) > H1_MIN_R and p < BONF_P)
        rows.append(dict(candidate=col, description=desc, spearman_r=float(r),
                         p=float(p), n=int(len(U)), passes=sig))
        log("  %-20s r = %+.3f｜p = %.4f → %s   （%s）"
            % (col, r, p, "**顯著**" if sig else "不顯著", desc))
    out["H2_ranking"] = sorted(rows, key=lambda x: -abs(x["spearman_r"]))
    winners = [x for x in rows if x["passes"]]
    h1 = bool(winners)
    out["H1"] = {"rule": "至少一個 |r| > %.1f 且 p < %.4f" % (H1_MIN_R, BONF_P),
                 "n_passing": len(winners),
                 "passing": [x["candidate"] for x in winners],
                 "confirmed": h1}
    log("\nH1 %s —— 通過的候選：%s"
        % ("**成立**" if h1 else "判否", [x["candidate"] for x in winners] or "無"))

    # ---- H3 扣掉最強候選後還剩什麼 ----
    if h1:
        best = max(winners, key=lambda x: abs(x["spearman_r"]))["candidate"]
        x = U[best].to_numpy(dtype=float)
        y = U.narrowing_ratio.to_numpy(dtype=float)
        # 用秩迴歸取殘差，和 Spearman 同一個尺度
        rx = pd.Series(x).rank().to_numpy()
        ry = pd.Series(y).rank().to_numpy()
        b = np.polyfit(rx, ry, 1)
        resid = ry - np.polyval(b, rx)
        rest = []
        for col, _ in CANDS:
            if col == best:
                continue
            r2, p2 = spearmanr(U[col], resid)
            rest.append(dict(candidate=col, spearman_r_vs_resid=float(r2),
                             p=float(p2)))
        out["H3_after_removing_best"] = {"best": best, "others_vs_residual": rest,
                                         "resid_sd_rank_units": float(np.std(resid))}
        log("\nH3 扣掉 `%s` 的秩效應後，其他候選與殘差的相關：" % best)
        for x2 in rest:
            log("  %-20s r = %+.3f（p = %.3f）"
                % (x2["candidate"], x2["spearman_r_vs_resid"], x2["p"]))

    U[["tumour", "narrowing_ratio", "ect_heldout_normal", "recovery_heldout",
       "n_celltypes_normal", "imbalance"]].to_csv(
        f"{RES}/276_narrowing_confound.csv", index=False)
    out["verdict"] = {
        "call": ("cross_cancer_variation_confounded" if h1
                 else "variation_not_explained_by_these_four"),
        "scope": "診斷，非獨立檢定；不得因判否再換第五個變數"}
    json.dump(out, open(f"{RES}/276_narrowing_confound.json", "w"), indent=1,
              ensure_ascii=False)
    log("\n" + "=" * 62)
    log("*** 判定：%s ***" % out["verdict"]["call"])
    log("→ results/276_narrowing_confound.json、276_narrowing_confound.csv")
    return 0


if __name__ == "__main__":
    sys.exit(main())
