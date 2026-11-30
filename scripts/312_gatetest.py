#!/usr/bin/env python
"""步驟 312 的閘門可失敗性實測（合成接觸矩陣）。

用法：env/tonsilmcl/bin/python -I scripts/312_gatetest.py
"""
# preflight-env: env/tonsilmcl
import importlib.util
import json
import os
import shutil
import sys
import tempfile

import numpy as np

BASE = "/raid/jupyter-alz.ee09/Tonsil_to_MCL"
SCRIPT = f"{BASE}/scripts/312_dna_block.py"
spec = importlib.util.spec_from_file_location("m312", SCRIPT)
M = importlib.util.module_from_spec(spec)
spec.loader.exec_module(M)

NA, NB, ND = 20, 15, 8      # 合成用小系統；判定只看鏈別與接觸機率
SEEDS, SAMPLES = [1, 2], [0, 1, 2]
M.EXPECT_N = 6


def write_cell(root, name, p_dna_a, p_dna_b, has_b, rng, n=6):
    od = f"{root}/{name}/run"
    ch = ["A"] * NA + (["B"] * NB if has_b else []) + ["C"] * ND + ["D"] * ND
    n_tok = len(ch)
    ia = [i for i, c in enumerate(ch) if c == "A"]
    ib = [i for i, c in enumerate(ch) if c == "B"]
    idna = [i for i, c in enumerate(ch) if c in ("C", "D")]
    pairs = [(s, k) for s in SEEDS for k in SAMPLES][:n]
    for s, k in pairs:
        cp = np.full((n_tok, n_tok), 0.02)
        for i in idna:
            for j in ia:
                cp[i, j] = cp[j, i] = np.clip(p_dna_a + rng.normal(0, 0.01), 0, 1)
            for j in ib:
                cp[i, j] = cp[j, i] = np.clip(p_dna_b + rng.normal(0, 0.01), 0, 1)
        sd = f"{od}/seed-{s}_sample-{k}"
        os.makedirs(sd, exist_ok=True)
        json.dump({"contact_probs": cp.tolist(), "token_chain_ids": ch,
                   "token_res_ids": list(range(1, n_tok + 1))},
                  open(f"{sd}/x_seed-{s}_sample-{k}_confidences.json", "w"))
        json.dump({"iptm": 0.7, "ptm": 0.6, "has_clash": 0.0},
                  open(f"{sd}/x_seed-{s}_sample-{k}_summary_confidences.json", "w"))


def build(tmp, mode):
    root = f"{tmp}/{mode}"
    rng = np.random.default_rng(0)
    # 預設：已知陽性高、虛無低
    cfg = {"A1_MAFG2_WT": (0.80, 0.80, True),
           "A2_NRF2_MAFG_WT": (0.85, 0.75, True),
           "A3_MAFG2_MUT": (0.25, 0.25, True),
           "C1_MAFG1_WT": (0.20, 0.0, False),
           "B1_D1best_MAFG_WT": (0.30, 0.05, True),
           "B2_MR70A_MAFG_WT": (0.30, 0.05, True),
           "B3_SCRAM_MAFG_WT": (0.70, 0.10, True)}
    if mode == "no_block":
        cfg["B1_D1best_MAFG_WT"] = (0.84, 0.05, True)
        cfg["B2_MR70A_MAFG_WT"] = (0.83, 0.05, True)
    if mode == "worst":
        cfg["B1_D1best_MAFG_WT"] = (0.30, 0.90, True)
        cfg["B2_MR70A_MAFG_WT"] = (0.30, 0.88, True)
    if mode == "control_fail":
        cfg["A2_NRF2_MAFG_WT"] = (0.20, 0.75, True)   # 天然三元反而最低
    for name, (pa, pb, hb) in cfg.items():
        n = 2 if (mode == "incomplete" and name == "A1_MAFG2_WT") else 6
        write_cell(root, name, pa, pb, hb, rng, n=n)
    return root


CASES = [
    ("設計序列擋住 DNA（應 blocks）", "normal", "blocks_dna_engagement"),
    ("設計序列擋不住（應 does_not_block）", "no_block",
     "does_not_block_dna_engagement"),
    ("設計序列自己黏 DNA（應 最壞情況）", "worst",
     "designed_binder_engages_DNA_itself"),
    ("已知陽性對照失敗（應 VOID）", "control_fail", "VOID_control_failed"),
    ("樣本不足（應 VOID）", "incomplete", "VOID_incomplete"),
]


def main():
    tmp = tempfile.mkdtemp(prefix="312_gatetest_")
    bad = []
    try:
        for label, mode, want in CASES:
            M.OUT = build(tmp, mode)
            stem = f"{tmp}/out_{mode}"
            rc = M.judge(stem)
            got = "(no json)"
            if os.path.exists(f"{stem}.json"):
                got = json.load(open(f"{stem}.json"))["verdict"]["call"]
            ok = got == want
            print("%-40s rc=%d  judgement=%s  %s"
                  % (label, rc, got, "OK" if ok else "**不符預期**"))
            if not ok:
                bad.append((label, want, got))
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    if bad:
        for l, w, g in bad:
            print("  %s：期待 %s，實得 %s" % (l, w, g))
        return 1
    print("\n五個案例全部符合預期。")
    return 0


if __name__ == "__main__":
    sys.exit(main())
