#!/usr/bin/env python
# preflight-env: env/tonsilmcl
"""步驟 290 的閘門實測：用合成資料確認每一個守門都**真的會判否**。

這支對應 `scripts/277_preflight.py` 列出的手動第四條（「這個守門有可能失敗嗎」）。
**不寫任何真實輸出** —— 判定被導到暫存目錄，Chai-1 的讀取被換成空表。

用法：env/tonsilmcl/bin/python -I scripts/290_gatetest.py
"""
import importlib.util, json, os, sys, tempfile
import numpy as np, pandas as pd

spec = importlib.util.spec_from_file_location(
    "m290", "/raid/jupyter-alz.ee09/Tonsil_to_MCL/scripts/290_af3.py")
m = importlib.util.module_from_spec(spec)
spec.loader.exec_module(m)

TMP = tempfile.mkdtemp()
m.RES = TMP                        # 判定只寫到暫存目錄
m.collect_chai = lambda: pd.DataFrame(columns=["target", "binder", "iptm_chai"])

rng = np.random.default_rng(0)

def synth(scram_sd=0.02, nrf2_mafg_lift=0.30, d1_fosl1_lift=0.10,
          cand_ap1_lift=-0.10):
    """造 44 格 x 20 樣本。lift 是相對打亂底線的平均位移。"""
    rows = []
    for t in m.ALL_TARGETS:
        base = 0.5 + 0.01 * m.ALL_TARGETS.index(t)
        for b in m.BINDERS:
            if b == "CTRLNEG_scram":
                mu, sd = base, scram_sd
            elif b == "CTRLPOS_NRF2":
                mu = base + (nrf2_mafg_lift if t == "MAFG" else 0.20)
                sd = 0.02
            elif b == "D1_best":
                mu = base + 0.20 + (d1_fosl1_lift if t == "FOSL1" else 0.0)
                sd = 0.02
            else:  # M_R70A
                mu = base + 0.20 + (cand_ap1_lift if t in m.AP1 else 0.10)
                sd = 0.02
            for _ in range(m.N_PER_CELL):
                rows.append({"target": t, "binder": b,
                             "score": float(mu + rng.normal(0, sd)),
                             "iptm": round(mu, 2), "clash": 0.0})
    return pd.DataFrame(rows)

def run(label, **kw):
    df = synth(**kw)
    m.collect_af3 = lambda: (df, [])
    buf = []
    orig = m.log
    m.log = lambda *a: buf.append(" ".join(str(x) for x in a))
    try:
        rc = m.judge()
    finally:
        m.log = orig
    d = json.load(open(os.path.join(TMP, "290_af3.json")))
    print("%-34s rc=%d  judgement=%s" % (label, rc, d["verdict"]["call"]))
    return d["verdict"]["call"]

ok = True
c = run("正常資料（應 confirmed）")
ok &= c == "cross_model_confirmed"
c = run("打亂對照零變異（應 VOID）", scram_sd=0.0)
ok &= c == "VOID_af3_unusable"
c = run("NRF2-MafG 貼在底線（應 VOID）", nrf2_mafg_lift=0.0)
ok &= c == "VOID_af3_unusable"
c = run("D1_best 沒有 FOSL1 缺口（應 no_power）", d1_fosl1_lift=-0.05)
ok &= c == "no_cross_model_power"
c = run("候選反而黏更多 AP-1（應 refuted）", cand_ap1_lift=+0.10)
ok &= c == "cross_model_refuted"

# 新增：同一組 seed 被數兩次（重跑留下的目錄）應該擋下
import pandas as pd
df = synth()
dup = pd.concat([df, df], ignore_index=True)
m.collect_af3 = lambda: (dup, [])
buf=[]; orig=m.log; m.log=lambda *a: buf.append("")
try: rc=m.judge()
finally: m.log=orig
import json, os
d=json.load(open(os.path.join(TMP,"290_af3.json")))
print("%-34s rc=%d  judgement=%s" % ("樣本被重複計入（應 VOID）", rc, d["verdict"]["call"]))
ok &= d["verdict"]["call"] == "VOID_duplicate_samples"
print("\n所有閘門都能真的判否：", "是" if ok else "**不是 —— 有假閘門**")
sys.exit(0 if ok else 1)
