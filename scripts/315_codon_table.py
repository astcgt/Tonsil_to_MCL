#!/usr/bin/env python
"""步驟 315：從 GENCODE v44 ＋ GRCh38 自己算一張人類密碼子使用表。

**這是資源建置，不是科學結論**，所以沒有預先註冊；但有三道已知答案的守門，
算錯（最常見的是股向或讀框弄反）會被擋下來。

為什麼要自己算：`data/genome/gencode.v44.transcripts.fa.gz` 的標頭**沒有 CDS 區間**，
所以無法直接從轉錄本 FASTA 取出編碼區。改從 GTF 的 `CDS` 記錄取座標，
再用 `.fai` 索引逐段從基因組 FASTA 讀序列（不把 3.1 GB 整個載進記憶體）。

選用哪些轉錄本：只取帶 `tag "MANE_Select"` 的（每個蛋白質編碼基因一條，
NCBI 與 Ensembl 共同認定的代表轉錄本）。這樣每個基因只算一次，
不會因為某些基因有二十條轉錄本而被加權。

守門（任一不過就不寫出表）：
  G1 讀框：被選用的 CDS 要有 ≥ 95% 同時滿足「長度可被 3 整除、起始是 ATG」，
     **而且獨立的 `stop_codon` feature 取出來真的是 TAA/TAG/TGA**。
     不滿足的個別轉錄本丟掉並記數。
     **注意**：GENCODE 的 `CDS` 記錄**不含終止密碼子**（第一版在這裡判錯，
     19,028 條被誤判為「沒有終止碼」，守門擋下、沒有寫出錯表）。
     所以 CDS 的每一個密碼子都是有義密碼子，不必扣掉最後一個；
     終止密碼子的使用量另外從 `stop_codon` feature 數。
  G2 樣本量：累計密碼子數 ≥ 1,000,000。
  G3 已知答案：人類最常用的 Leu 密碼子必須是 **CTG**、Glu 是 **GAG**、
     最常用的終止密碼子是 **TGA**，且 GC3 落在 0.50–0.75。
     這三件事是文獻上穩定的事實，算錯股向或讀框就會對不上。

用法：
    python3 -I scripts/315_codon_table.py
輸出：`results/315_codon_usage.tsv`、`results/315_codon_usage.json`
"""
import collections
import gzip
import json
import os
import re
import sys

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(BASE, "results")
GEN = os.path.join(BASE, "data", "genome")
GTF = os.path.join(GEN, "gencode.v44.annotation.gtf.gz")
FA = os.path.join(GEN, "GRCh38.primary_assembly.genome.fa")
FAI = FA + ".fai"

MIN_CODONS = 1_000_000
MIN_FRAME_OK = 0.95
STOPS = ("TAA", "TAG", "TGA")
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")

CODON2AA = {}
_B = "TCAG"
_AA = ("FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG")
_i = 0
for _a in _B:
    for _b in _B:
        for _c in _B:
            CODON2AA[_a + _b + _c] = _AA[_i]
            _i += 1


def log(*a):
    print("[315]", *a, flush=True)


class Fasta(object):
    """用 .fai 索引隨機存取的極簡 FASTA 讀取器。"""

    def __init__(self, path, fai):
        self.fh = open(path, "rb")
        self.idx = {}
        with open(fai) as f:
            for line in f:
                p = line.rstrip("\n").split("\t")
                if len(p) >= 5:
                    self.idx[p[0]] = (int(p[1]), int(p[2]), int(p[3]), int(p[4]))

    def get(self, chrom, start, end):
        """1-based 含兩端。"""
        if chrom not in self.idx:
            return None
        ln, off, lb, lw = self.idx[chrom]
        if start < 1 or end > ln or end < start:
            return None
        n = end - start + 1
        s0 = start - 1
        pos = off + (s0 // lb) * lw + (s0 % lb)
        need = n + (n // lb + 2) * (lw - lb)
        self.fh.seek(pos)
        raw = self.fh.read(need).decode("ascii", "replace")
        seq = re.sub(r"[^A-Za-z]", "", raw)[:n]
        return seq if len(seq) == n else None


def read_cds():
    """回傳 {transcript_id: (chrom, strand, [(start, end, frame), ...])}，只取 MANE_Select。"""
    tx = {}
    with gzip.open(GTF, "rt") as fh:
        for line in fh:
            if line[0] == "#":
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] not in ("CDS", "stop_codon"):
                continue
            attr = f[8]
            if 'tag "MANE_Select"' not in attr:
                continue
            m = re.search(r'transcript_id "([^"]+)"', attr)
            if not m:
                continue
            t = m.group(1)
            rec = tx.setdefault(t, (f[0], f[6], [], []))
            rec[2 if f[2] == "CDS" else 3].append((int(f[3]), int(f[4])))
    return tx


def main():
    for p in (GTF, FA, FAI):
        if not os.path.exists(p):
            sys.exit("[315] 缺檔案：%s" % p)
    log("讀 GTF 的 MANE_Select CDS …")
    tx = read_cds()
    log("  %d 條 MANE_Select 轉錄本" % len(tx))
    if len(tx) < 10000:
        sys.exit("[315] MANE_Select 轉錄本只有 %d 條，GTF 可能不對 → 不寫出表"
                 % len(tx))

    fa = Fasta(FA, FAI)
    counts = collections.Counter()
    n_ok = n_bad = 0
    bad_reason = collections.Counter()
    gc3_num = gc3_den = 0
    def pull(chrom, strand, blocks):
        blocks = sorted(blocks)
        parts = []
        for s, e in blocks:
            sub = fa.get(chrom, s, e)
            if sub is None:
                return None
            parts.append(sub.upper())
        seq = "".join(parts)
        return seq.translate(COMP)[::-1] if strand == "-" else seq

    for t, (chrom, strand, exons, stopb) in tx.items():
        seq = pull(chrom, strand, exons)
        if seq is None:
            n_bad += 1
            bad_reason["seq_unavailable"] += 1
            continue
        # G1：讀框自檢。GENCODE 的 CDS 不含終止密碼子，所以不檢查結尾。
        if len(seq) % 3 or not seq.startswith("ATG"):
            n_bad += 1
            bad_reason["frame_or_start"] += 1
            continue
        # 終止密碼子來自獨立的 stop_codon feature；它同時驗證股向與讀框
        stop = pull(chrom, strand, stopb) if stopb else None
        if stop is None or len(stop) != 3 or stop not in STOPS:
            n_bad += 1
            bad_reason["stop_feature_bad"] += 1
            continue
        n_ok += 1
        for i in range(0, len(seq), 3):          # CDS 全部是有義密碼子
            cd = seq[i:i + 3]
            if cd in CODON2AA:
                counts[cd] += 1
                gc3_den += 1
                if cd[2] in "GC":
                    gc3_num += 1
        counts["STOP_" + stop] += 1

    total = sum(v for k, v in counts.items() if not k.startswith("STOP_"))
    frac_ok = n_ok / float(n_ok + n_bad) if (n_ok + n_bad) else 0.0
    gc3 = gc3_num / float(gc3_den) if gc3_den else float("nan")
    log("G1 讀框：%d 條可用、%d 條丟掉（%.1f%% 可用）%s"
        % (n_ok, n_bad, 100 * frac_ok, dict(bad_reason)))
    log("G2 樣本量：%d 個密碼子" % total)
    log("   GC3 = %.3f" % gc3)

    fails = []
    if frac_ok < MIN_FRAME_OK:
        fails.append("G1 只有 %.1f%% 的 CDS 通過讀框自檢（門檻 %.0f%%）"
                     % (100 * frac_ok, 100 * MIN_FRAME_OK))
    if total < MIN_CODONS:
        fails.append("G2 密碼子數 %d < %d" % (total, MIN_CODONS))

    # G3：已知答案
    by_aa = collections.defaultdict(dict)
    for cd, n in counts.items():
        if cd.startswith("STOP_"):
            continue
        by_aa[CODON2AA[cd]][cd] = n
    top = {aa: max(d, key=d.get) for aa, d in by_aa.items()}
    stop_counts = {k[5:]: v for k, v in counts.items() if k.startswith("STOP_")}
    top_stop = max(stop_counts, key=stop_counts.get) if stop_counts else None
    known = [("Leu 最常用 = CTG", top.get("L"), "CTG"),
             ("Glu 最常用 = GAG", top.get("E"), "GAG"),
             ("最常用終止 = TGA", top_stop, "TGA")]
    for label, got, want in known:
        mark = "過" if got == want else "**不過**"
        log("G3 %s：實際 %s  %s" % (label, got, mark))
        if got != want:
            fails.append("G3 %s，實際 %s —— 股向或讀框可能弄反了" % (label, got))
    if not (0.50 <= gc3 <= 0.75):
        fails.append("G3 GC3 = %.3f 不在 0.50–0.75" % gc3)

    if fails:
        for f in fails:
            log("不通過：%s" % f)
        log("*** 不寫出密碼子表 ***")
        return 1

    rows = []
    # 每個胺基酸內的相對使用度（RSCU 的分子部分：該密碼子佔同義家族的比例）
    for aa in sorted(by_aa):
        fam = by_aa[aa]
        s = float(sum(fam.values()))
        for cd in sorted(fam, key=fam.get, reverse=True):
            rows.append({"codon": cd, "aa": aa, "count": fam[cd],
                         "frac_in_family": fam[cd] / s,
                         "per_thousand": 1000.0 * fam[cd] / total})
    out_tsv = os.path.join(RES, "315_codon_usage.tsv")
    with open(out_tsv, "w") as fh:
        fh.write("codon\taa\tcount\tfrac_in_family\tper_thousand\n")
        for r in rows:
            fh.write("%s\t%s\t%d\t%.6f\t%.4f\n"
                     % (r["codon"], r["aa"], r["count"], r["frac_in_family"],
                        r["per_thousand"]))
    meta = {"source": "GENCODE v44 MANE_Select CDS on GRCh38.primary_assembly",
            "n_transcripts_used": n_ok, "n_transcripts_dropped": n_bad,
            "drop_reasons": dict(bad_reason), "n_codons": total,
            "gc3": gc3, "stop_usage": stop_counts,
            "most_used_per_aa": top,
            "gates": {"G1_frame_ok_frac": frac_ok, "G2_min_codons": MIN_CODONS,
                      "G3_known_answers": [{"check": k, "got": g, "want": w,
                                            "pass": g == w}
                                           for k, g, w in known]},
            "rows": rows}
    json.dump(meta, open(os.path.join(RES, "315_codon_usage.json"), "w"),
              indent=2)
    log("寫出 %s（%d 個密碼子條目）" % (out_tsv, len(rows)))
    log("三道守門全過；這張表可以當步驟 316 的輸入")
    return 0


if __name__ == "__main__":
    sys.exit(main())
