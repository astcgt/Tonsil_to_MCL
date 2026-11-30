#!/usr/bin/env python
"""步驟 307 的閘門可失敗性實測（合成分數）。

用法：env/protdes/bin/python -I scripts/307_gatetest.py
"""
# preflight-env: env/protdes
import importlib.util
import json
import os
import shutil
import sys
import tempfile

import numpy as np
import pandas as pd

BASE = "/raid/jupyter-alz.ee09/Tonsil_to_MCL"
SCRIPT = f"{BASE}/scripts/307_measured_benchmark.py"
spec = importlib.util.spec_from_file_location("m307", SCRIPT)
M = importlib.util.module_from_spec(spec)
spec.loader.exec_module(M)

SEEDS, SAMPLES = [1, 2], [0, 1, 2]
NPC = 6
M.EXPECT_N = NPC


def write_chai(root, name, mu, rng):
    od = f"{root}/{name}"
    os.makedirs(od, exist_ok=True)
    for i in range(NPC):
        v = float(np.clip(mu + rng.normal(0, 0.02), 0, 1))
        np.savez(f"{od}/scores.model_idx_{i}.npz", iptm=np.array([v]))


def write_af3(root, name, mu, rng, n=NPC):
    od = f"{root}/{name}/run"
    pairs = [(s, k) for s in SEEDS for k in SAMPLES][:n]
    for s, k in pairs:
        v = float(np.clip(mu + rng.normal(0, 0.02), 0, 1))
        sd = f"{od}/seed-{s}_sample-{k}"
        os.makedirs(sd, exist_ok=True)
        json.dump({"iptm": round(v, 4), "ptm": 0.6, "has_clash": 0.0},
                  open(f"{sd}/x_seed-{s}_sample-{k}_summary_confidences.json", "w"))


def build(tmp, mode):
    pairs = pd.read_csv(M.PAIRS)
    chai, af3 = f"{tmp}/{mode}/chai", f"{tmp}/{mode}/af3"
    rng = np.random.default_rng(0)
    for i, (_, r) in enumerate(pairs.iterrows()):
        if mode == "perfect":
            mu = 0.75 if r["binder"] else 0.25
        elif mode == "random":
            mu = 0.50                     # 與真值無關 → AUC 應該含 0.5
        else:                             # incomplete
            mu = 0.75 if r["binder"] else 0.25
        write_chai(chai, r["name"], mu, rng)
        n = 2 if (mode == "incomplete" and i == 0) else NPC
        write_af3(af3, r["name"], mu, rng, n=n)
    return chai, af3


CASES = [
    ("模型完美區辨（應 can_discriminate）", "perfect", "models_can_discriminate"),
    ("模型與真值無關（應 no_discrimination）", "random",
     "no_discrimination_on_measured_truth"),
    ("樣本不足（應 VOID）", "incomplete", "VOID_incomplete"),
]


def main():
    if not os.path.exists(M.PAIRS):
        print("先跑 --prepare")
        return 1
    tmp = tempfile.mkdtemp(prefix="307_gatetest_")
    bad = []
    try:
        for label, mode, want in CASES:
            chai, af3 = build(tmp, mode)
            M.CHAI_OUT, M.AF3_OUT = chai, af3
            stem = f"{tmp}/out_{mode}"
            rc = M.judge(stem)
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
        for l, w, g in bad:
            print("  %s：期待 %s，實得 %s" % (l, w, g))
        return 1
    print("\n三個案例全部符合預期。")
    return 0


if __name__ == "__main__":
    sys.exit(main())
