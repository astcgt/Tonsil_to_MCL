#!/usr/bin/env python
"""步驟 286a：用 ESM-2 算 `D1_best` 全部 1,710 個單點變異的遮罩邊際分數。

在 env/esmfold 跑（torch 2.7.1）。方法沿用 Meier 等人 2021 的標準做法，不自創。
模型已在本機快取，不下載。輸出給 286_plm_interface.py 做判定。
用法：env/esmfold/bin/python -I scripts/286_plm_scan.py <輸出.csv>

規則來自 `results/286_PREREGISTRATION.md`（在跑之前提交，commit 5c8bde2）。
"""
# preflight-env: env/esmfold
import os
import sys

os.environ.setdefault("HF_HOME", "/raid/jupyter-alz.ee09/.cache/huggingface")
os.environ.setdefault("HF_HUB_OFFLINE", "1")      # 只用本機快取，不連網
for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "8")

import numpy as np
import torch
from transformers import AutoTokenizer, EsmForMaskedLM

MODEL = "facebook/esm2_t33_650M_UR50D"
AA = list("ACDEFGHIKLMNPQRSTVWY")
# `D1_best` 的序列 —— 與 scripts/269_redesign.py 的 binders() 逐字相同（90 aa）。
# 來源：results/87_meta.json 的 R1_mafg_dna_block_90_2_model_1_m4
SEQ = ("LAAGGSVDTEKLAELQKKLEEMELELAKMQQELAELQKELEKLQKELAEAEAEMKAAGIPAKL"
       "SEEERARLLHWAALVEAPLHRVRRRPL")


def log(*a):
    print("[286a]", *a, flush=True)


def main():
    out = sys.argv[1] if len(sys.argv) > 1 else "/var/tmp/286_plm_scan.csv"
    assert len(SEQ) == 90, len(SEQ)
    log("序列長度 %d｜模型 %s（本機快取、離線）" % (len(SEQ), MODEL))
    tok = AutoTokenizer.from_pretrained(MODEL)
    mod = EsmForMaskedLM.from_pretrained(MODEL)
    mod.eval()
    dev = "cuda" if torch.cuda.is_available() else "cpu"
    mod.to(dev)
    log("裝置 %s" % dev)

    ids = tok(SEQ, return_tensors="pt")["input_ids"].to(dev)
    aa_ids = {a: tok.convert_tokens_to_ids(a) for a in AA}
    mask_id = tok.mask_token_id
    rows = []
    with torch.no_grad():
        for i in range(len(SEQ)):
            x = ids.clone()
            x[0, i + 1] = mask_id            # +1：跳過 <cls>
            lp = torch.log_softmax(mod(x).logits[0, i + 1], dim=-1)
            wt = SEQ[i]
            wt_lp = float(lp[aa_ids[wt]])
            top = AA[int(np.argmax([float(lp[aa_ids[a]]) for a in AA]))]
            for a in AA:
                if a == wt:
                    continue
                rows.append(dict(resnum=i + 1, wt=wt, mut=a,
                                 score=float(lp[aa_ids[a]]) - wt_lp,
                                 wt_logp=wt_lp, plm_top=top))
            if (i + 1) % 20 == 0:
                log("  %d / %d 個位置" % (i + 1, len(SEQ)))
    import csv
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    log("寫出 %d 個變異 → %s" % (len(rows), out))
    return 0


if __name__ == "__main__":
    sys.exit(main())
