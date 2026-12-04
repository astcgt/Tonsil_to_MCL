#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""118 — 圖譜來源與樣本數的出處記錄。

為什麼要這一支：交件版要寫出「圖譜有幾位捐贈者」。這個數字必須從**下載下來的
原始檔**數出來，不是從論文正文抄。`data/` 在 .gitignore 裡，所以原始檔不能直接
當建置出處（助教 clone 下來沒有那份檔，115 的 R2 會說檔不存在）。這一支把數目、
檔案雜湊與 Zenodo record 寫進 `results/118_atlas_provenance.json`，交件版引那一份。

原始檔缺少時**直接失敗**，不寫任何猜測值——沈默不等於成功。

    python3 -I scripts/118_atlas_provenance.py
"""
import csv
import hashlib
import io
import json
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DONOR_CSV = os.path.join(ROOT, "data", "raw_zenodo", "tonsil_atlas_donor_metadata.csv")
OUT = os.path.join(ROOT, "results", "118_atlas_provenance.json")

# 下載來源。00_download.sh 用的就是這些 record，改了那裡要改這裡。
RECORDS = {
    "tonsil_atlas": "8373756",
    "mcl_subclones": "18200523",
    "mcl_somatic_mutations": "16098829",
    "mcl_multiome_zip": "10373041",
}


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    if not os.path.exists(DONOR_CSV):
        sys.exit("[118] 找不到 %s —— 先跑 scripts/00_download.sh" % DONOR_CSV)
    with io.open(DONOR_CSV, encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    if not rows:
        sys.exit("[118] %s 沒有資料列" % DONOR_CSV)
    if "donor_id" not in rows[0]:
        sys.exit("[118] %s 沒有 donor_id 欄，欄位是 %s" % (DONOR_CSV, list(rows[0])))

    donors = [r["donor_id"].strip() for r in rows if r["donor_id"].strip()]
    cohorts = {}
    for r in rows:
        cohorts[r.get("cohort_type", "").strip() or "unspecified"] = \
            cohorts.get(r.get("cohort_type", "").strip() or "unspecified", 0) + 1
    sexes = {}
    for r in rows:
        sexes[r.get("sex", "").strip() or "unspecified"] = \
            sexes.get(r.get("sex", "").strip() or "unspecified", 0) + 1

    out = {
        "_what": "圖譜與 MCL 資料的來源記錄；捐贈者數目自下載檔數出，不自論文抄",
        "donor_metadata": {
            "path": os.path.relpath(DONOR_CSV, ROOT),
            "sha256": sha256(DONOR_CSV),
            "n_bytes": os.path.getsize(DONOR_CSV),
            "n_rows": len(rows),
            "n_donors_unique": len(set(donors)),
            "cohort_type_counts": cohorts,
            "sex_counts": sexes,
            "columns": list(rows[0].keys()),
        },
        "zenodo_records": RECORDS,
        "download_script": "scripts/00_download.sh",
        "note_version": (
            "作者自建的 Zenodo 存放處（record 8373756）即本研究所用的註解版本；"
            "未走 Bioconductor HCATonsilData 路徑，故無該套件的 annotation version 字串。"
        ),
        "note_not_counted_here": (
            "圖譜總細胞數（>556,000）未在此重算，沿用論文所述並以外部引用標註；"
            "本專案只載入 B 細胞區塊，沒有把全圖譜讀進來過。"
        ),
    }
    with io.open(OUT, "w", encoding="utf-8") as fh:
        json.dump(out, fh, ensure_ascii=False, indent=1)
        fh.write("\n")
    d = out["donor_metadata"]
    print("[118] %s：%d 資料列、%d 位不重複捐贈者 %s"
          % (d["path"], d["n_rows"], d["n_donors_unique"], d["cohort_type_counts"]))
    print("[118] 寫出 %s" % os.path.relpath(OUT, ROOT))


if __name__ == "__main__":
    main()
