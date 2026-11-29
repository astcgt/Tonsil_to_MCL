#!/usr/bin/env python
"""步驟 301 的閘門可失敗性實測：用合成資料把每一個閘門各打下來一次。

不可能失敗的守門比沒有守門更糟，而「守門寫對了」不能靠讀程式碼確認。
用法：env/protdes/bin/python -I scripts/301_gatetest.py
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
SCRIPT = f"{BASE}/scripts/301_twomodel_redesign.py"
spec = importlib.util.spec_from_file_location("m301", SCRIPT)
M = importlib.util.module_from_spec(spec)
try:
    spec.loader.exec_module(M)
except SystemExit:
    pass

T, AP1, SMAF, REFS = M.ALL_TARGETS, M.AP1, M.SMAF, M.REFS
MUTS = list(M.MUTS)
SEEDS, SAMPLES = M.SEEDS, [0, 1, 2, 3, 4]
GAP = M.G4_GAP_REF


def mean_of(t, b, mode):
    if b == M.NEG:
        return 0.23
    if b == M.NAT:
        return 0.55 if t in SMAF else (0.50 if t in AP1 else 0.40)
    base_sm, base_ap = 0.74, 0.45
    if b == M.REF:
        # D1_best：FOSL1 上比天然高一個已知缺口 → 規格不過，G4 的參照
        return base_sm if t in SMAF else (0.50 + GAP if t == "FOSL1"
                                          else (base_ap if t in AP1 else 0.45))
    if b == "S1_M29I":
        sm = base_sm if mode == "blind" else base_sm - 0.10   # 掉 5 個打亂 sd
        return sm if t in SMAF else (base_ap if t in AP1 else 0.45)
    if b == "S2_M29V":
        return (base_sm - 0.05 if t in SMAF
                else (base_ap if t in AP1 else 0.45))
    if mode == "winner" and b == "R3_M29N_A50N":
        return base_sm if t in SMAF else (base_ap if t in AP1 else 0.45)
    # 其餘候選：與 D1_best 同樣在 FOSL1 上不過
    return base_sm if t in SMAF else (0.50 + GAP if t == "FOSL1"
                                      else (base_ap if t in AP1 else 0.45))


def jit(key):
    return np.random.default_rng(abs(hash(key)) % (2 ** 32))


def write_chai(root, t, b, mu, n=20):
    od = f"{root}/{t}__{b}"
    os.makedirs(od, exist_ok=True)
    rng = jit((t, b, "chai"))
    for i in range(n):
        v = float(np.clip(mu + rng.normal(0, 0.02), 0, 1))
        np.savez(f"{od}/scores.model_idx_{i}.npz", iptm=np.array([v]))


def write_af3(root, t, b, mu, n=20, dirname="run"):
    od = f"{root}/{t}__{b}/{dirname}"
    rng = jit((t, b, "af3", dirname))
    pairs = [(s, k) for s in SEEDS for k in SAMPLES][:n]
    for s, k in pairs:
        v = float(np.clip(mu + rng.normal(0, 0.02), 0, 1))
        sd = f"{od}/seed-{s}_sample-{k}"
        os.makedirs(sd, exist_ok=True)
        json.dump({"iptm": round(v, 4), "ptm": 0.6,
                   "fraction_disordered": 0.3, "has_clash": 0.0,
                   "ranking_score": 0.7},
                  open(f"{sd}/x_seed-{s}_sample-{k}_summary_confidences.json", "w"))


def build(tmp, mode):
    chai, af3n, af3o = f"{tmp}/{mode}/chai", f"{tmp}/{mode}/af3", f"{tmp}/{mode}/old"
    for t in T:
        for b in MUTS + REFS:
            mu = mean_of(t, b, mode)
            if mode == "controls_fail" and b == M.REF and t == "FOSL1":
                mu = 0.40                      # 缺口消失
            n = 20
            if mode == "incomplete" and (t, b) == ("JUNB", "R1_M29N"):
                n = 11
            write_chai(chai, t, b, mu, n=n)
            if b in REFS:
                write_af3(af3o, t, b, mu)
            else:
                write_af3(af3n, t, b, mu, n=n)
                if mode == "dup" and (t, b) == ("MAFG", "R1_M29N"):
                    write_af3(af3n, t, b, mu, n=5, dirname="run2")
                    src = f"{af3n}/{t}__{b}/run/seed-1_sample-0"
                    dst = f"{af3n}/{t}__{b}/run/seed-9_sample-9"
                    if os.path.isdir(src) and not os.path.isdir(dst):
                        shutil.copytree(src, dst)
    return chai, af3n, af3o


CASES = [
    ("正常（沒有候選過兩個模型）", "normal", "no_candidate_passes_both_models"),
    ("有一個候選過兩個模型", "winner", "candidate_passes_both_models"),
    ("兩個模型都看不見 S1 的破壞（應 VOID）", "blind", "VOID_models_blind"),
    ("這一批的 D1_best 缺口消失（應 VOID）", "controls_fail", "VOID_controls_failed"),
    ("樣本不足（應 VOID）", "incomplete", "VOID_incomplete"),
    ("AF3 重複計入（應 VOID）", "dup", "VOID_duplicate_samples"),
]


def main():
    tmp = tempfile.mkdtemp(prefix="301_gatetest_")
    bad = []
    try:
        for label, mode, want in CASES:
            chai, af3n, af3o = build(tmp, mode)
            M.CHAI_OUT, M.AF3_OUT, M.AF3_OLD = chai, af3n, af3o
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
        print("\n不符預期：")
        for label, want, got in bad:
            print("  %s：期待 %s，實得 %s" % (label, want, got))
        return 1
    print("\n六個案例全部符合預期：每個閘門都能被打下來。")
    return 0


if __name__ == "__main__":
    sys.exit(main())
