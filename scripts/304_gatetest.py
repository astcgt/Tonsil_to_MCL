#!/usr/bin/env python
"""步驟 304 的閘門可失敗性實測（合成 PAE 資料）。

用法：env/protdes/bin/python -I scripts/304_gatetest.py
"""
# preflight-env: env/protdes
import importlib.util
import json
import os
import shutil
import sys
import tempfile

import numpy as np

BASE = "/raid/jupyter-alz.ee09/Tonsil_to_MCL"
SCRIPT = f"{BASE}/scripts/304_ipsae.py"
spec = importlib.util.spec_from_file_location("m304", SCRIPT)
M = importlib.util.module_from_spec(spec)
spec.loader.exec_module(M)
# 合成資料每格只有 6 個樣本，所以把門檻一起調小（真實資料仍是 20）
M.N_PER_CELL = 6

# 合成資料刻意用**小**系統與少樣本：閘門與矩陣大小無關，而 189x189 的 JSON
# 寫 8580 份會變成幾 GB（第一次就是這樣跑爆 120 秒）。
NA, NB = 20, 15
SEEDS, SAMPLES = [1, 2], [0, 1, 2]


def write_cell(root, t, b, q, jitter=0.01, n=6):
    """q 高 = 界面好。

    **合成的 PAE 必須有一塊真正的界面區域**，不能用 iid 雜訊：
    ipSAE 是「對 i 取最大」，所以在 iid 雜訊下，任何矩陣都會有某一列剛好
    撈到幾個極低 PAE 的配對，分數就飽和了（第一、二版合成資料都是這樣壞的）。
    真實的 PAE 矩陣是「界面低、其餘高」的結構，所以這裡照這個結構造。
    """
    K = 8                      # 界面區塊大小
    od = f"{root}/{t}__{b}/run"
    rng = np.random.default_rng(abs(hash((t, b))) % (2 ** 32))
    pairs = [(s, k) for s in SEEDS for k in SAMPLES][:n]
    for s, k in pairs:
        qq = float(np.clip(q + rng.normal(0, jitter), 0.01, 0.99))
        p_int = 0.5 + 3.0 * (1.0 - qq)          # 界面區塊的 PAE（q 高則低）
        p_off = 20.0 + 8.0 * (1.0 - qq)         # 其餘部分（也隨 q 單調，供 G1 驗證）
        pae = np.full((NA + NB, NA + NB), 1.0)
        inter = np.full((NA, NB), p_off) + rng.normal(0, 0.5, (NA, NB))
        inter[:K, :K] = p_int + rng.normal(0, 0.05, (K, K))
        pae[:NA, NA:] = np.clip(inter, 0.2, 31.0)
        inter2 = np.full((NB, NA), p_off) + rng.normal(0, 0.5, (NB, NA))
        inter2[:K, :K] = p_int + rng.normal(0, 0.05, (K, K))
        pae[NA:, :NA] = np.clip(inter2, 0.2, 31.0)
        ch = np.array(["A"] * NA + ["B"] * NB)
        sd = f"{od}/seed-{s}_sample-{k}"
        os.makedirs(sd, exist_ok=True)
        json.dump({"pae": pae.tolist(), "token_chain_ids": ch.tolist(),
                   "token_res_ids": list(range(1, NA + 1)) + list(range(1, NB + 1))},
                  open(f"{sd}/x_seed-{s}_sample-{k}_confidences.json", "w"))
        json.dump({"iptm": round(qq, 4), "ptm": 0.6, "has_clash": 0.0,
                   "fraction_disordered": 0.3, "ranking_score": 0.7},
                  open(f"{sd}/x_seed-{s}_sample-{k}_summary_confidences.json", "w"))


def build(tmp, mode):
    new, old = f"{tmp}/{mode}/new", f"{tmp}/{mode}/old"
    for t in M.TARGETS:
        base = 0.80 if t in M.SMAF else 0.45
        for b in M.REFS:
            q = {"CTRLNEG_scram": 0.20, "CTRLPOS_NRF2": base - 0.1,
                 "D1_best": base}[b]
            if mode == "impl_broken" and b == "D1_best" and t in M.SMAF:
                q = 0.10            # 真實序列比打亂還差 → G1 的分離檢查不過
            write_cell(old, t, b, q)
        for b in M.NEW_BINDERS:
            q = base
            if b == "S1_M29I" and mode == "sees" and t in M.SMAF:
                q = 0.35            # 明顯變差 → ipSAE 應該看得見
            write_cell(new, t, b, q)
    return new, old


CASES = [
    ("ipSAE 也看不見（應 both_metrics_blind）", "blind", "both_metrics_blind"),
    ("ipSAE 看得見（應 sees）", "sees", "ipsae_sees_what_iptm_missed"),
    ("實作／對位壞掉（應 VOID）", "impl_broken", "VOID_implementation_unverified"),
]


def main():
    tmp = tempfile.mkdtemp(prefix="304_gatetest_")
    bad = []
    try:
        for label, mode, want in CASES:
            new, old = build(tmp, mode)
            stem = f"{tmp}/out_{mode}"
            rc = M.judge(new, old, stem)
            got = "(no json)"
            if os.path.exists(f"{stem}.json"):
                got = json.load(open(f"{stem}.json"))["verdict"]["call"]
            ok = got == want
            print("%-42s rc=%d  judgement=%s  %s"
                  % (label, rc, got, "OK" if ok else "**不符預期**"))
            if not ok:
                bad.append((label, want, got))
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    if bad:
        for label, want, got in bad:
            print("  %s：期待 %s，實得 %s" % (label, want, got))
        return 1
    print("\n三個案例全部符合預期。")
    return 0


if __name__ == "__main__":
    sys.exit(main())
