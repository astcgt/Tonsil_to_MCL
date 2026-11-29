#!/usr/bin/env python
"""步驟 294 的閘門可失敗性實測：用合成資料把每一個閘門各打下來一次。

為什麼要有這支：**一個不可能失敗的守門比沒有守門更糟**，而「守門寫對了」
不能靠讀程式碼確認。這支造假資料，讓每個閘門各自觸發一次，印出實際判定。

用法：env/tonsilmcl/bin/python scripts/294_gatetest.py
"""
# preflight-env: env/tonsilmcl
import json
import os
import shutil
import subprocess
import sys
import tempfile

import numpy as np

BASE = "/raid/jupyter-alz.ee09/Tonsil_to_MCL"
PY = f"{BASE}/env/tonsilmcl/bin/python"
SCRIPT = f"{BASE}/scripts/294_af3_iptm.py"

TARGETS = ["MAFG", "MAFK", "MAFF", "BACH1", "NFE2L2",
           "JUN", "JUNB", "JUND", "FOS", "FOSL1", "FOSL2"]
AP1 = ["JUN", "JUNB", "JUND", "FOS", "FOSL1", "FOSL2"]
BINDERS = ["M_R70A", "D1_best", "CTRLPOS_NRF2", "CTRLNEG_scram"]
SEEDS = [1, 2, 3, 4]
SAMPLES = [0, 1, 2, 3, 4]
SMAF = ["MAFG", "MAFK", "MAFF"]


def base_mean(t, b):
    """合成資料的「真實」平均值：一組會讓所有閘門都過的設定。"""
    if b == "CTRLNEG_scram":
        return 0.23
    if b == "CTRLPOS_NRF2":
        return 0.52 if t in SMAF else 0.35
    if b == "D1_best":
        if t == "FOSL1":
            return 0.40           # A2 要的缺口：高於天然 0.35
        return 0.50 if t in SMAF else 0.33
    if b == "M_R70A":
        return 0.50 if t in SMAF else 0.30   # AP-1 上低於天然 → H1 過
    raise AssertionError(b)


def write_cell(root, t, b, mean, jitter, n_samples=None, dirname="run"):
    rng = np.random.default_rng(abs(hash((t, b, dirname))) % (2 ** 32))
    od = f"{root}/{t}__{b}/{dirname}"
    os.makedirs(od, exist_ok=True)
    pairs = [(s, k) for s in SEEDS for k in SAMPLES]
    if n_samples is not None:
        pairs = pairs[:n_samples]
    lines = ["seed,sample,ranking_score"]
    for s, k in pairs:
        if callable(jitter):
            v = mean + jitter(rng, s, k)
        else:
            v = mean + rng.uniform(-jitter, jitter)
        iptm = round(float(np.clip(v, 0.0, 1.0)), 2)     # AF3 真的只寫兩位小數
        ptm = round(iptm + 0.05, 2)
        fd = 0.30
        rs = 0.8 * iptm + 0.2 * ptm + 0.5 * fd
        sd = f"{od}/seed-{s}_sample-{k}"
        os.makedirs(sd, exist_ok=True)
        json.dump({"iptm": iptm, "ptm": ptm, "fraction_disordered": fd,
                   "has_clash": 0.0, "ranking_score": round(rs, 2)},
                  open(f"{sd}/x_seed-{s}_sample-{k}_summary_confidences.json", "w"))
        lines.append(f"{s},{k},{rs:.16f}")
    open(f"{od}/x_ranking_scores.csv", "w").write("\n".join(lines) + "\n")


def build(root, mode):
    for t in TARGETS:
        for b in BINDERS:
            mean, jit, ns, dn = base_mean(t, b), 0.03, None, "run"
            if mode == "zero_var" and b == "CTRLNEG_scram":
                jit = 0.0
            if mode == "quantized" and b == "CTRLNEG_scram":
                # 只讓 1/20 個樣本差一個進位單位 → sd > 0 但遠小於 0.0087
                jit = (lambda rng, s, k: 0.01 if (s, k) == (1, 0) else 0.0)
            if mode == "af3_broken" and b == "CTRLPOS_NRF2" and t in ("MAFK", "MAFF"):
                mean = 0.235                     # 貼在打亂地板上
            if mode == "no_gap" and b == "D1_best" and t == "FOSL1":
                mean = 0.30                      # 低於天然 → A2 不過
            if mode == "floor_floor" and t == "FOSL1":
                if b == "CTRLPOS_NRF2":
                    mean = 0.235                 # 天然自己在地板
                if b == "D1_best":
                    mean = 0.245                 # 「高於天然」但兩邊都是地板
            if mode == "refuted" and b == "M_R70A" and t in AP1:
                mean = 0.45                      # 候選比天然更黏 AP-1
            if mode == "incomplete" and (t, b) == ("JUND", "M_R70A"):
                ns = 12
            write_cell(root, t, b, mean, jit, n_samples=ns, dirname=dn)
    if mode == "duplicate":
        # 重跑留下第二個完整目錄：遞迴 glob 會把同一組 seed 數兩次
        for t in TARGETS:
            for b in BINDERS:
                write_cell(root, t, b, base_mean(t, b), 0.03,
                           dirname="run_20261130_0400")
        # 讓兩個目錄的內容被合起來數：把第二份搬到第一份底下會破壞結構，
        # 所以改成直接把樣本複製進第一個目錄的額外 seed 名稱
        for t in TARGETS:
            for b in BINDERS:
                src = f"{root}/{t}__{b}/run/seed-1_sample-0"
                dst = f"{root}/{t}__{b}/run/seed-9_sample-9"
                if os.path.isdir(src) and not os.path.isdir(dst):
                    shutil.copytree(src, dst)


CASES = [
    ("正常資料（應 confirmed）", "normal", "cross_model_confirmed"),
    ("打亂對照零變異（應 VOID）", "zero_var", "VOID_no_variance"),
    ("打亂對照只有進位變異（應 VOID）", "quantized", "VOID_iptm_quantized"),
    ("NRF2 在盲的小 MAF 上貼地板（應 VOID）", "af3_broken", "VOID_af3_unusable"),
    ("D1_best 沒有 FOSL1 缺口（應 no_power）", "no_gap", "no_cross_model_power"),
    ("FOSL1 兩邊都在地板（應 no_power）", "floor_floor", "no_cross_model_power"),
    ("候選反而黏更多 AP-1（應 refuted）", "refuted", "cross_model_refuted"),
    ("樣本被重複計入（應 VOID）", "duplicate", "VOID_duplicate_samples"),
    ("樣本不足（應 VOID）", "incomplete", "VOID_incomplete"),
]


def main():
    tmp = tempfile.mkdtemp(prefix="294_gatetest_")
    bad = []
    try:
        for label, mode, want in CASES:
            root = f"{tmp}/{mode}"
            build(root, mode)
            stem = f"{tmp}/out_{mode}"
            r = subprocess.run([PY, SCRIPT, "--indir", root, "--outstem", stem],
                               capture_output=True, text=True)
            got = "(no json)"
            if os.path.exists(f"{stem}.json"):
                got = json.load(open(f"{stem}.json"))["verdict"]["call"]
            ok = got == want
            print("%-38s rc=%d  judgement=%s  %s"
                  % (label, r.returncode, got, "OK" if ok else "**不符預期**"))
            if not ok:
                bad.append((label, want, got, r.stdout[-600:]))
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    if bad:
        print("\n不符預期的案例：")
        for label, want, got, tail in bad:
            print("  %s：期待 %s，實得 %s\n%s" % (label, want, got, tail))
        return 1
    print("\n九個案例全部符合預期：每個閘門都能被打下來。")
    return 0


if __name__ == "__main__":
    sys.exit(main())
