#!/usr/bin/env python
"""步驟 289：液性負擔掃描。

規則來自 `results/289_PREREGISTRATION.md`（在跑之前提交，commit a70b7bc）。
全部指標都是既有的（Guruprasad 1990 的不穩定指數、Kyte–Doolittle、標準基序規則），
由 Biopython 的 ProtParam 算出 —— 直接採用，不自創。
**明確不做**：MHC-II 免疫原性（需要 NetMHCIIpan，本機沒有）。
"""
# preflight-env: env/protdes
import json
import os
import random
import re
import sys

import numpy as np
import pandas as pd
from Bio.SeqUtils.ProtParam import ProteinAnalysis

BASE = "/raid/jupyter-alz.ee09/Tonsil_to_MCL"
RES = f"{BASE}/results"
N_NULL = 1000
SEED = 0
WINDOW = 9
C0_MIN_SD = 2.0
H1_MAX_INSTAB_RISE = 10.0
INSTAB_UNSTABLE = 40.0

# Kyte–Doolittle 疏水性標尺（標準值）
KD = {"A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5, "Q": -3.5,
      "E": -3.5, "G": -0.4, "H": -3.2, "I": 4.5, "L": 3.8, "K": -3.9,
      "M": 1.9, "F": 2.8, "P": -1.6, "S": -0.8, "T": -0.7, "W": -0.9,
      "Y": -1.3, "V": 4.2}

import importlib.util as _u
_sp = _u.spec_from_file_location("_m287", os.path.join(BASE, "scripts",
                                                       "287_nls.py"))
_m287 = _u.module_from_spec(_sp)
try:
    _sp.loader.exec_module(_m287)
except SystemExit:
    pass


def log(*a):
    print("[289]", *a, flush=True)


def max_hydrophobic_window(seq, w=WINDOW):
    v = [KD.get(c, 0.0) for c in seq]
    if len(v) < w:
        return float(np.mean(v))
    return float(max(np.convolve(v, np.ones(w) / w, mode="valid")))


def net_charge(seq, ph=7.0):
    """標準 Henderson–Hasselbalch 近似（側鏈 pKa 用常用值）。"""
    pka_pos = {"K": 10.5, "R": 12.5, "H": 6.0}
    pka_neg = {"D": 3.9, "E": 4.3, "C": 8.3, "Y": 10.1}
    q = 0.0
    for c in seq:
        if c in pka_pos:
            q += 1.0 / (1.0 + 10 ** (ph - pka_pos[c]))
        elif c in pka_neg:
            q -= 1.0 / (1.0 + 10 ** (pka_neg[c] - ph))
    q += 1.0 / (1.0 + 10 ** (ph - 8.0))      # N 端
    q -= 1.0 / (1.0 + 10 ** (3.6 - ph))      # C 端
    return float(q)


def metrics(seq):
    p = ProteinAnalysis(seq)
    tryp = len(re.findall(r"[KR](?!P)", seq))
    chym = len(re.findall(r"[FWY](?!P)", seq))
    nglyc = len(re.findall(r"N[^P][ST]", seq))
    return dict(length=len(seq),
                instability=float(p.instability_index()),
                gravy=float(p.gravy()),
                pI=float(p.isoelectric_point()),
                aromaticity=float(p.aromaticity()),
                mw_kda=float(p.molecular_weight()) / 1000.0,
                net_charge_ph7=net_charge(seq),
                max_hydrophobic_window=max_hydrophobic_window(seq),
                trypsin_sites=tryp, chymotrypsin_sites=chym,
                n_glyc_sequons=nglyc, free_cys=seq.count("C"))


def main():
    B = _m287.binders()
    names = ["M_R70A", "M_R70A_Nnls", "M_R70A_Cnls", "D1_best",
             "CTRLPOS_NRF2", "CTRLNEG_scram"]
    out = {"prereg": "results/289_PREREGISTRATION.md",
           "not_done": {"mhc_ii_immunogenicity":
                        "需要 NetMHCIIpan（學術免費但要下載並接受授權），本機沒有 —— "
                        "本步驟不做，也不用任何替代性猜測充當它"},
           "proxies": {"aggregation": "proxy_not_aggrescan：9 殘基視窗的最大 "
                                      "Kyte–Doolittle 疏水值"},
           "seen_before_registration": {
               "note": "確認 Biopython 可用時已對 D1_best 跑過一次",
               "D1_best_instability": 53.1, "D1_best_gravy": -0.526,
               "D1_best_pI": 5.29}}

    rows = [dict(name=n, **metrics(B[n])) for n in names]
    M = pd.DataFrame(rows).set_index("name")
    log("=== 六條序列的負擔指標 ===")
    show = ["length", "instability", "gravy", "net_charge_ph7",
            "max_hydrophobic_window", "trypsin_sites", "free_cys"]
    log(M[show].round(2).to_string())

    # ---- C0 指標敏感度（虛無：1,000 次打亂，組成不變）----
    rng = random.Random(SEED)
    base = list(B["M_R70A"])
    nulls = []
    for _ in range(N_NULL):
        rng.shuffle(base)
        nulls.append(metrics("".join(base)))
    N = pd.DataFrame(nulls)
    sd = float(N.instability.std())
    c0 = bool(sd > C0_MIN_SD)
    out["C0_metric_sensitivity"] = {
        "n_null": N_NULL, "instability_sd_under_shuffle": sd,
        "instability_mean_null": float(N.instability.mean()),
        "rule": "標準差 > %.1f" % C0_MIN_SD, "pass": c0}
    log("\nC0 不穩定指數在 %d 次打亂上的標準差 = %.2f（門檻 >%.1f）"
        "｜虛無平均 %.1f → %s"
        % (N_NULL, sd, C0_MIN_SD, N.instability.mean(), "過" if c0 else "**否**"))
    if not c0:
        out["verdict"] = {"call": "VOID_metric_composition_only"}
        json.dump(out, open(f"{RES}/289_liability.json", "w"), indent=1,
                  ensure_ascii=False)
        log("\n*** 判定：VOID_metric_composition_only ***")
        return 0

    # ---- H1 NLS 是否惡化負擔 ----
    log("\n=== H1 兩個 NLS 版本相對母體 `M_R70A` 的變化 ===")
    base_m = M.loc["M_R70A"]
    h1 = {}
    for v in ["M_R70A_Nnls", "M_R70A_Cnls"]:
        d = M.loc[v] - base_m
        ok_instab = bool(d.instability <= H1_MAX_INSTAB_RISE)
        ok_hydro = bool(d.max_hydrophobic_window <= 0)
        h1[v] = {"d_instability": float(d.instability),
                 "d_gravy": float(d.gravy),
                 "d_net_charge": float(d.net_charge_ph7),
                 "d_max_hydrophobic_window": float(d.max_hydrophobic_window),
                 "d_trypsin_sites": int(d.trypsin_sites),
                 "instability_abs": float(M.loc[v].instability),
                 "still_above_40": bool(M.loc[v].instability > INSTAB_UNSTABLE),
                 "rule": "不穩定指數增加 ≤ %.0f 且最大疏水視窗不增加"
                         % H1_MAX_INSTAB_RISE,
                 "pass": bool(ok_instab and ok_hydro)}
        log("  %-14s Δ不穩定 %+6.2f（絕對 %.1f）｜Δ淨電荷 %+5.2f｜"
            "Δ疏水視窗 %+5.3f｜Δ胰蛋白酶切位 %+3d → %s"
            % (v, d.instability, M.loc[v].instability, d.net_charge_ph7,
               d.max_hydrophobic_window, int(d.trypsin_sites),
               "未顯著惡化" if h1[v]["pass"] else "**惡化**"))
    out["H1_nls_burden"] = h1

    # ---- H2 百分位 ----
    log("\n=== H2 在 1,000 次打亂分布中的百分位（描述性）===")
    # **先檢查哪些指標在打亂下根本不會變** —— 那種指標的百分位沒有意義。
    # GRAVY 是逐殘基值的平均，所以它**只取決於組成**、打亂不會改變它；
    # 把它的百分位印成 0.0 會誤導（實測第一版就是這樣）。
    # 這和「不可能失敗的守門」是同一族的錯：一個結構上不會變的量。
    invariant = [c for c in ["instability", "gravy", "max_hydrophobic_window"]
                 if float(N[c].std()) < 1e-9]
    out["H2_invariant_under_shuffle"] = {
        "metrics": invariant,
        "note": "這些指標在打亂下不變（只取決於胺基酸組成），"
                "所以它們的百分位沒有意義，不報"}
    if invariant:
        log("  ⚠ 下列指標在打亂下不變、百分位無意義，不報：%s"
            % "、".join(invariant))
    pc = {}
    for n in names:
        pc[n] = {}
        for col in ["instability", "gravy", "max_hydrophobic_window"]:
            if col in invariant:
                pc[n][col] = None
                continue
            pc[n][col] = float((N[col] < M.loc[n, col]).mean() * 100)
        log("  %-14s 不穩定 %s 百分位｜疏水視窗 %s"
            % (n,
               ("%5.1f" % pc[n]["instability"]) if pc[n]["instability"] is not None else "  n/a",
               ("%5.1f" % pc[n]["max_hydrophobic_window"]) if pc[n]["max_hydrophobic_window"] is not None else "  n/a"))
    out["H2_percentiles"] = pc
    out["metrics"] = M.reset_index().to_dict("records")
    M.reset_index().to_csv(f"{RES}/289_liability.csv", index=False)

    nat = float(M.loc["CTRLPOS_NRF2"].instability)
    out["natural_reference"] = {
        "CTRLPOS_NRF2_instability": nat,
        "below_40": bool(nat < INSTAB_UNSTABLE),
        "note": "天然人類胜肽當參照 —— 若它也 > 40，說明這個門檻對這類序列偏嚴"}
    log("\n天然人類胜肽（NRF2 片段）的不穩定指數 = %.1f → %s"
        % (nat, "< 40（比設計品穩定）" if nat < 40 else "**也 > 40**"))

    allpass = all(v["pass"] for v in h1.values())
    out["verdict"] = {
        "call": ("nls_does_not_worsen_burden" if allpass
                 else "nls_worsens_burden"),
        "per_variant": {k: v["pass"] for k, v in h1.items()},
        "scope": "負擔篩檢，不是可開發性預測；MHC-II 未做"}
    json.dump(out, open(f"{RES}/289_liability.json", "w"), indent=1,
              ensure_ascii=False)
    log("\n" + "=" * 62)
    log("*** 判定：%s ***" % out["verdict"]["call"])
    return 0


if __name__ == "__main__":
    sys.exit(main())
