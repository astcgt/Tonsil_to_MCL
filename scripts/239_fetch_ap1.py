#!/usr/bin/env python
"""步驟 239：補齊 AP-1 家族的 UniProt 記錄，供步驟 150 的擴充特異性盤使用。

為什麼需要
----------
D-007 決議 A 把規格改成「`MafG` + `MafK` 雙覆蓋，且**不得交叉反應到 AP-1**」。
但 `data/aux/uniprot/` 目前只有 `JUN` 與 `FOS` 兩個 AP-1 成員，
而報告第 2 節富集到的是整組（`FOS::JUN` 1.39×、`FOS::JUNB` 1.38×、
`FOS::JUND` 1.36×、`JUN` 1.32×、`FOSL1::JUN` 1.30×），
且步驟 238 顯示活性真正改變的是 **`FOSL1`**（+0.518／+0.612，兩位捐贈者同方向）。
只測 `JUN`／`FOS` 不足以判定「不交叉反應到 AP-1」。

查詢原則：不帶任何個人姓名或電子郵件，客戶端名稱用一般性字串。
每個記錄抓下來後**必須驗證基因名相符且含 bZIP Domain**，否則不寫入
（抓錯 accession 會安靜地讓整個特異性盤比對到錯的蛋白）。
"""
import json
import os
import ssl
import sys
import urllib.parse
import urllib.request

BASE = "/raid/jupyter-alz.ee09/Tonsil_to_MCL"
AUX = f"{BASE}/data/aux/uniprot"
WANT = ["JUNB", "JUND", "FOSL1", "FOSL2"]

_SYS_CA = "/etc/ssl/certs/ca-certificates.crt"
CTX = (ssl.create_default_context(cafile=_SYS_CA)
       if os.path.exists(_SYS_CA) else ssl.create_default_context())
UA = "regulatory-genomics-pipeline"


def log(*a):
    print("[239]", *a, flush=True)


def search(gene):
    q = ('gene_exact:%s AND organism_id:9606 AND reviewed:true' % gene)
    url = ("https://rest.uniprot.org/uniprotkb/search?"
           + urllib.parse.urlencode({"query": q, "format": "json", "size": 5}))
    req = urllib.request.Request(url, headers={"User-Agent": UA})
    with urllib.request.urlopen(req, timeout=45, context=CTX) as r:
        return json.load(r).get("results", [])


def main():
    os.makedirs(AUX, exist_ok=True)
    ok, bad = [], []
    for g in WANT:
        p = f"{AUX}/{g}.json"
        if os.path.exists(p):
            log("%-7s 已存在，跳過" % g)
            ok.append(g)
            continue
        try:
            hits = search(g)
        except Exception as e:
            log("%-7s 查詢失敗：%s" % (g, e))
            bad.append(g)
            continue
        chosen = None
        for h in hits:
            names = [h.get("genes", [{}])[0].get("geneName", {}).get("value", "")]
            names += [s.get("value", "") for s in
                      h.get("genes", [{}])[0].get("synonyms", [])]
            if g not in [n.upper() for n in names if n]:
                continue
            doms = [f for f in h.get("features", [])
                    if f.get("type") == "Domain"
                    and f.get("description") == "bZIP"]
            if not doms:
                continue
            chosen = h
            break
        if chosen is None:
            log("%-7s 找不到同時符合『基因名相符』與『含 bZIP Domain』的 reviewed 記錄 → 不寫入" % g)
            bad.append(g)
            continue
        acc = chosen.get("primaryAccession")
        seq = chosen["sequence"]["value"]
        dom = [f for f in chosen["features"]
               if f.get("type") == "Domain" and f.get("description") == "bZIP"][0]
        json.dump(chosen, open(p, "w"))
        log("%-7s %s｜長度 %d｜bZIP %d-%d → 已寫入"
            % (g, acc, len(seq),
               dom["location"]["start"]["value"], dom["location"]["end"]["value"]))
        ok.append(g)

    log("\n取得 %d / %d：%s" % (len(ok), len(WANT), ok))
    if bad:
        log("缺：%s —— 擴充盤會自動略過這些成員，並在輸出裡記錄" % bad)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
