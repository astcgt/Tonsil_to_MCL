#!/usr/bin/env python
"""步驟 295 的閘門可失敗性實測：用合成資料把每一個閘門各打下來一次。

一個不可能失敗的守門比沒有守門更糟，而「守門寫對了」不能靠讀程式碼確認。

用法：env/tonsilmcl/bin/python scripts/295_gatetest.py
"""
# preflight-env: env/tonsilmcl
import importlib.util
import json
import os
import shutil
import subprocess
import sys
import tempfile

import numpy as np

BASE = "/raid/jupyter-alz.ee09/Tonsil_to_MCL"
PY = f"{BASE}/env/tonsilmcl/bin/python"
SCRIPT = f"{BASE}/scripts/295_af3_mutants.py"

spec = importlib.util.spec_from_file_location("m295", SCRIPT)
M = importlib.util.module_from_spec(spec)
spec.loader.exec_module(M)

T = M.ALL_TARGETS
AP1 = M.AP1
SMAF = ["MAFG", "MAFK", "MAFF"]
MUT = M.MUTANTS
SEEDS, SAMPLES = [1, 2, 3, 4], [0, 1, 2, 3, 4]


def mean_of(t, b, mode):
    if b == M.NEG:
        return 0.23
    if b == M.NAT:
        return 0.52 if t in SMAF else (0.35 if t in AP1 else 0.30)
    if b == M.REF:
        return 0.75 if t in SMAF else (0.45 if t in AP1 else 0.40)
    # 突變體：預設與 D1_best 同水準（AP-1 上 0.45 > 天然 0.35 → 規格不過）
    v = 0.75 if t in SMAF else (0.45 if t in AP1 else 0.40)
    if mode in ("normal", "survive", "dup", "incomplete", "oldbad") \
            and b == "M_RRRtoEEE" and t == "MAFF":
        v = 0.60          # 製造一格可偵測差異，讓 G4 過（也讓機制預測命中）
    if mode == "survive" and b == "M_E67A" and t in AP1:
        v = 0.30          # 這一個通過完整規格
    return v


def write_cell(root, t, b, mean, jkey, n_samples=None, dirname="run"):
    rng = np.random.default_rng(abs(hash(jkey)) % (2 ** 32))
    od = f"{root}/{t}__{b}/{dirname}"
    os.makedirs(od, exist_ok=True)
    pairs = [(s, k) for s in SEEDS for k in SAMPLES][:(n_samples or 20)]
    for s, k in pairs:
        iptm = round(float(np.clip(mean + rng.uniform(-0.03, 0.03), 0, 1)), 2)
        sd = f"{od}/seed-{s}_sample-{k}"
        os.makedirs(sd, exist_ok=True)
        json.dump({"iptm": iptm, "ptm": round(iptm + 0.05, 2),
                   "fraction_disordered": 0.30, "has_clash": 0.0,
                   "ranking_score": round(0.8 * iptm + 0.2 * (iptm + 0.05) + 0.15, 2)},
                  open(f"{sd}/x_seed-{s}_sample-{k}_summary_confidences.json", "w"))


def build(tmp, mode):
    old, new, rep = f"{tmp}/{mode}/old", f"{tmp}/{mode}/new", f"{tmp}/{mode}/rep"
    for t in T:
        for b in (M.REF, M.NAT, M.NEG):
            ns = 12 if (mode == "oldbad" and (t, b) == ("JUN", M.REF)) else None
            write_cell(old, t, b, mean_of(t, b, mode), (t, b, "old"), n_samples=ns)
        for b in MUT:
            ns = 9 if (mode == "incomplete" and (t, b) == ("FOS", "M_E67A")) else None
            # no_power：突變體的抖動鍵與 D1_best 相同 → 數值逐樣本相同，分不出來
            jkey = (t, M.REF, "old") if mode == "no_power" else (t, b, "new")
            write_cell(new, t, b, mean_of(t, b, mode), jkey, n_samples=ns)
            if mode == "dup":
                write_cell(new, t, b, mean_of(t, b, mode), (t, b, "dup"),
                           dirname="run_20261130_0500")
                src = f"{new}/{t}__{b}/run/seed-1_sample-0"
                dst = f"{new}/{t}__{b}/run/seed-9_sample-9"
                if os.path.isdir(src) and not os.path.isdir(dst):
                    shutil.copytree(src, dst)
    # G3 的兩格重現性對照
    for b in (M.NAT, M.NEG):
        mu = mean_of("MAFG", b, mode)
        if mode == "repro_shift":
            mu = mu + 0.20                     # 偏移 0.20 ≫ 門檻 0.05
        if mode == "repro_flat" and b == M.NAT:
            mu = mean_of("MAFG", M.NEG, mode)   # 天然與打亂一樣高 → z < 2
        write_cell(rep, "MAFG", b, mu, ("MAFG", b, "rep", mode))
    return old, new, rep


CASES = [
    ("正常資料（五個都不過規格）", "normal", "no_candidate_passes_two_model_spec"),
    ("有一個通過完整規格", "survive", "candidates_survive_both_models"),
    ("新 seeds 整體偏移（應 VOID）", "repro_shift", "VOID_not_reproducible"),
    ("新 seeds 的天然掉到打亂水準（應 VOID）", "repro_flat", "VOID_not_reproducible"),
    ("突變體與 D1_best 分不出來（應 no_power）", "no_power", "no_cross_model_power"),
    ("新批次樣本不足（應 VOID）", "incomplete", "VOID_incomplete"),
    ("新批次樣本重複計入（應 VOID）", "dup", "VOID_duplicate_samples"),
    ("舊批次對照格不完整（應 VOID）", "oldbad", "VOID_incomplete"),
]


def g1_test():
    """G1：把事先寫死的突變位置改錯一碼，verify_sequences 必須擋下來。"""
    spec2 = importlib.util.spec_from_file_location("m295b", SCRIPT)
    m = importlib.util.module_from_spec(spec2)
    spec2.loader.exec_module(m)
    m.EXPECTED_MUT["M_E67A"] = [(68, "E", "A")]      # 真正的位置是 67
    try:
        m.verify_sequences()
    except SystemExit as e:
        ok = "SEQ_MISMATCH" in str(e)
        print("%-38s %s" % ("G1 突變位置寫錯（應擋下）",
                            "OK" if ok else "**擋下但訊息不對**：%s" % e))
        return 0 if ok else 1
    print("%-38s **沒擋下，G1 是一個不可能失敗的守門**" % "G1 突變位置寫錯（應擋下）")
    return 1


def main():
    tmp = tempfile.mkdtemp(prefix="295_gatetest_")
    bad = []
    try:
        rc_g1 = g1_test()
        for label, mode, want in CASES:
            old, new, rep = build(tmp, mode)
            stem = f"{tmp}/out_{mode}"
            r = subprocess.run([PY, SCRIPT, "--score_only", "--indir", new,
                                "--olddir", old, "--reprodir", rep,
                                "--outstem", stem],
                               capture_output=True, text=True)
            got = "(no json)"
            if os.path.exists(f"{stem}.json"):
                got = json.load(open(f"{stem}.json"))["verdict"]["call"]
            ok = got == want
            print("%-38s rc=%d  judgement=%s  %s"
                  % (label, r.returncode, got, "OK" if ok else "**不符預期**"))
            if not ok:
                bad.append((label, want, got, r.stdout[-700:]))
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    if bad or rc_g1:
        for label, want, got, tail in bad:
            print("\n%s：期待 %s，實得 %s\n%s" % (label, want, got, tail))
        return 1
    print("\n九個案例全部符合預期：每個閘門都能被打下來。")
    return 0


if __name__ == "__main__":
    sys.exit(main())
