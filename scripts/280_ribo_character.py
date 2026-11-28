#!/usr/bin/env python
"""步驟 280：常規標記清單被轉譯機器汙染嗎 —— 26 個全新公開資料集。

規則來自 `results/280_PREREGISTRATION.md`（在下載任何新資料之前提交，commit 40b30a4）。
與步驟 275 共用逐資料集管線（`process`），只換判定層。
"""
import json
import os
import sys

for _v in ("SSL_CERT_FILE", "REQUESTS_CA_BUNDLE", "CURL_CA_BUNDLE"):
    os.environ[_v] = "/etc/ssl/certs/ca-certificates.crt"
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "8"

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import _compat  # noqa

import numpy as np
import pandas as pd
from scipy.stats import wilcoxon

import importlib.util as _u
_sp = _u.spec_from_file_location(
    "_m275", os.path.join(os.path.dirname(os.path.abspath(__file__)),
                          "275_markers_heldout.py"))
_m275 = _u.module_from_spec(_sp)
_sp.loader.exec_module(_m275)

BASE = "/raid/jupyter-alz.ee09/Tonsil_to_MCL"
RES = f"{BASE}/results"
IDX = os.environ.get("CXG_INDEX", "/var/tmp/cxg_datasets.json")
DL = os.environ.get("RIBO_DL", "/var/tmp/cxg_ribo")
CACHE = os.environ.get("RIBO_CACHE", "/var/tmp/cxg_ribo_cache")

CAP_MB = 1200
MIN_CELLS = 2000
MAX_SEL = 40
RICH_MIN = 0.10          # 富核糖體子集的門檻
MIN_RICH = 8             # 子集小於這個數就算檢定力不足
G2_MAX_P = 0.05
H1_MIN_FRAC = 0.80
H1_MAX_RIBO_Z = 0.05
H2_MAX_P = 0.01


def log(*a):
    print("[280]", *a, flush=True)


def select():
    """事先寫死的選取規則 —— 完全確定，無挑選空間。"""
    idx = json.load(open(IDX))
    recs = idx if isinstance(idx, list) else idx.get("datasets", idx)
    used = set(pd.read_csv(f"{RES}/255_tilt_per_dataset.csv").dataset_id) | \
        set(pd.read_csv(f"{RES}/255_tilt_per_dataset_heldout.csv").dataset_id)
    used_dis = set(pd.read_csv(f"{RES}/255_tilt_per_dataset.csv").disease) | \
        set(pd.read_csv(f"{RES}/255_tilt_per_dataset_heldout.csv").disease)
    by = {}
    for r in recs:
        orgs = [o.get("label") for o in (r.get("organism") or [])]
        if "Homo sapiens" not in orgs or r.get("tombstone") or r.get("spatial"):
            continue
        ds = [d.get("label") for d in (r.get("disease") or [])]
        nn = [x for x in ds if x != "normal"]
        if "normal" not in ds or len(nn) != 1:
            continue
        if (r.get("cell_count") or 0) < MIN_CELLS or r["dataset_id"] in used:
            continue
        a = [x for x in (r.get("assets") or [])
             if str(x.get("filetype", "")).upper() == "H5AD"]
        if not a:
            continue
        mb = float(a[0].get("filesize", 0)) / 1e6
        if not (20 <= mb <= CAP_MB):
            continue
        by.setdefault(nn[0], []).append(
            dict(dataset_id=r["dataset_id"], disease=nn[0],
                 n_cells=int(r["cell_count"]), size_mb=mb, url=a[0].get("url")))
    sel = []
    for dis in sorted(by):
        v = sorted(by[dis], key=lambda x: -x["n_cells"])[0]
        v["disease_also_new"] = bool(dis not in used_dis)
        sel.append(v)
    return pd.DataFrame(sel[:MAX_SEL]), len(used), len(used_dis)


def main():
    os.makedirs(DL, exist_ok=True)
    os.makedirs(CACHE, exist_ok=True)
    rng = np.random.default_rng(0)
    S, n_used, n_used_dis = select()
    log("排除已用過的 %d 個資料集（%d 種疾病）後，依事先寫死的規則選出 %d 個"
        % (n_used, n_used_dis, len(S)))
    log("總下載量 %.1f GB（逐個下載、用完即刪）｜疾病名稱也全新的有 %d 個"
        % (S.size_mb.sum() / 1000, int(S.disease_also_new.sum())))

    rows, failed = [], []
    for _, h in S.iterrows():
        did = h.dataset_id
        cf = f"{CACHE}/{did}.json"
        if os.path.exists(cf):
            c = json.load(open(cf))
            (rows if "error" not in c else failed).append(c)
            continue
        try:
            _m275.DL = DL
            r = _m275.process({"dataset_id": did, "disease": h.disease,
                               "url": h.url, "size_mb": h.size_mb}, rng)
            r["disease_also_new"] = bool(h.disease_also_new)
            json.dump(r, open(cf, "w"))
            rows.append(r)
            log("  %s %-30s R_raw %.3f → R_z %.3f｜虛無 N_raw %.3f"
                % (did[:8], str(h.disease)[:30], r["ribo_raw"], r["ribo_z"],
                   r["null_ribo_raw"]))
        except Exception as e:
            msg = "%s: %s" % (type(e).__name__, e)
            transient = isinstance(e, (OSError, IOError, TimeoutError)) or \
                "無法開啟" in str(e) or "truncated" in str(e).lower()
            if not transient:
                json.dump({"dataset_id": did, "error": msg}, open(cf, "w"))
            failed.append({"dataset_id": did, "error": msg,
                           "transient_not_cached": bool(transient)})
            log("  %s 失敗%s：%s" % (did[:8],
                                     "（暫時性，未快取）" if transient else "",
                                     msg[:110]))
        finally:
            for ext in (".h5ad", ".h5ad.part"):
                p = f"{DL}/{did}{ext}"
                if os.path.exists(p):
                    os.remove(p)

    out = {"prereg": "results/280_PREREGISTRATION.md",
           "n_selected": int(len(S)), "n_ok": len(rows), "n_failed": len(failed),
           "failures": failed, "rich_threshold": RICH_MIN}
    D = pd.DataFrame(rows)
    if len(D):
        D.to_csv(f"{RES}/280_ribo_character.csv", index=False)
    if len(D) == 0:
        out["verdict"] = {"call": "VOID_no_usable_dataset"}
        json.dump(out, open(f"{RES}/280_ribo_character.json", "w"), indent=1,
                  ensure_ascii=False)
        log("*** 判定：VOID_no_usable_dataset ***")
        return 0

    # ---- G0 / G1 ----
    # G0（核糖體基因數 ≥ 20）是在 `process()` 裡**以例外**擋下的，被擋的資料集
    # 根本不會進到 D 裡。所以用 `D.n_ribo_available >= 20` 當 G0 會**恆為真**
    # —— 又是一個不可能失敗的閘門（275 已經踩過一次同類）。
    # 正確的計數要從 failures 裡抓那個訊息，而不是從 D。
    n_g0 = sum(1 for f in failed if "核糖體" in str(f.get("error", "")))
    D["G1"] = D.sd_vs_bin_spearman > 0.5
    U = D[D.G1].copy()
    out["G0_G1"] = {"n_reached_judging": int(len(D)),
                    "n_excluded_G0_upstream": int(n_g0),
                    "n_excluded_G1": int((~D.G1).sum()),
                    "n_usable": int(len(U)),
                    "note": "G0 在 process() 以例外擋下，不會進入 D"}
    log("\nG0（上游以例外排除）%d｜G1 排除 %d → 可用 %d/%d（進入判定的）"
        % (n_g0, (~D.G1).sum(), len(U), len(D)))

    R = U[U.ribo_raw >= RICH_MIN].copy()
    out["H3_descriptive"] = {
        "n_rich": int(len(R)), "n_usable": int(len(U)),
        "rule": "R_raw >= %.2f" % RICH_MIN,
        "n_rich_disease_also_new": int(R.disease_also_new.sum())
        if "disease_also_new" in R.columns else None}
    log("富核糖體子集（R_raw ≥ %.2f）：**%d/%d**（其中疾病名稱也全新的 %d 個）"
        % (RICH_MIN, len(R), len(U),
           int(R.disease_also_new.sum()) if "disease_also_new" in R.columns else -1))
    if len(R) < MIN_RICH:
        out["verdict"] = {"call": "underpowered_rich_subset", "n_rich": int(len(R))}
        json.dump(out, open(f"{RES}/280_ribo_character.json", "w"), indent=1,
                  ensure_ascii=False)
        log("*** 判定：underpowered_rich_subset（子集 %d < %d）***" % (len(R), MIN_RICH))
        return 0

    # ---- G2 區辨守門 ----
    g2p = float(wilcoxon(R.ribo_raw, R.null_ribo_raw,
                         alternative="greater").pvalue)
    g2 = bool(g2p < G2_MAX_P)
    out["G2_character_from_contrast"] = {
        "median_real_raw": float(R.ribo_raw.median()),
        "median_null_raw": float(R.null_ribo_raw.median()),
        "p_one_sided": g2p, "rule": "單側 p < %.2f" % G2_MAX_P, "pass": g2}
    log("\nG2 真實未校正中位 %.3f vs 虛無未校正中位 %.3f｜單側 p = %.3g → %s"
        % (R.ribo_raw.median(), R.null_ribo_raw.median(), g2p,
           "過" if g2 else "**否**"))
    if not g2:
        out["verdict"] = {"call": "VOID_ribosomal_character_not_from_contrast"}
        json.dump(out, open(f"{RES}/280_ribo_character.json", "w"), indent=1,
                  ensure_ascii=False)
        log("\n*** 判定：VOID_ribosomal_character_not_from_contrast ***")
        return 0

    # ---- H1 / H2 ----
    frac = float((R.ribo_z < H1_MAX_RIBO_Z).mean())
    h1 = bool(frac >= H1_MIN_FRAC)
    h2p = float(wilcoxon(R.ribo_raw, R.ribo_z, alternative="greater").pvalue)
    h2 = bool(h2p < H2_MAX_P)
    out["H1_correction_removes"] = {
        "n_below": int((R.ribo_z < H1_MAX_RIBO_Z).sum()), "n": int(len(R)),
        "fraction": frac, "rule": "≥ %.2f" % H1_MIN_FRAC, "confirmed": h1}
    out["H2_paired_magnitude"] = {
        "median_raw": float(R.ribo_raw.median()),
        "median_z": float(R.ribo_z.median()),
        "p_one_sided": h2p, "rule": "單側 p < %.2f" % H2_MAX_P, "confirmed": h2}
    log("H1 z 校正後 < %.2f 的資料集：%d/%d（%.1f%%，門檻 ≥%.0f%%）→ %s"
        % (H1_MAX_RIBO_Z, (R.ribo_z < H1_MAX_RIBO_Z).sum(), len(R), frac * 100,
           H1_MIN_FRAC * 100, "過" if h1 else "否"))
    log("H2 配對幅度：中位 %.3f → %.3f｜單側 p = %.3g → %s"
        % (R.ribo_raw.median(), R.ribo_z.median(), h2p, "過" if h2 else "否"))

    N = R[R.disease_also_new] if "disease_also_new" in R.columns else R.iloc[:0]
    if len(N) >= 5:
        out["H3_strict_disease_novel"] = {
            "n": int(len(N)), "median_raw": float(N.ribo_raw.median()),
            "median_z": float(N.ribo_z.median()),
            "median_null_raw": float(N.null_ribo_raw.median()),
            "frac_below": float((N.ribo_z < H1_MAX_RIBO_Z).mean())}
        log("更嚴子集（疾病名稱也全新，n=%d）：中位 %.3f → %.3f、虛無 %.3f"
            % (len(N), N.ribo_raw.median(), N.ribo_z.median(),
               N.null_ribo_raw.median()))

    out["verdict"] = {
        "call": ("marker_lists_contaminated_by_translation_machinery"
                 if (h1 and h2) else "partial" if (h1 or h2) else "not_supported"),
        "H1": h1, "H2": h2,
        "scope": "26 個與既有 40 個完全不重疊的公開資料集；"
                 "不得宣稱任何已發表結論因此改變"}
    json.dump(out, open(f"{RES}/280_ribo_character.json", "w"), indent=1,
              ensure_ascii=False)
    log("\n" + "=" * 62)
    log("*** 判定：%s ***" % out["verdict"]["call"])
    log("→ results/280_ribo_character.json、280_ribo_character.csv")
    return 0


if __name__ == "__main__":
    sys.exit(main())
