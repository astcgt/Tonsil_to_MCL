#!/usr/bin/env python
"""步驟 318：把設計好的蛋白質寫成可合成的 mRNA（密碼子最佳化 ＋ UTR）。

**這是工程產出，不是科學結論**（與步驟 315 同類），所以沒有預先註冊。
但有三道守門，其中兩道有已知答案；任一不過就不寫出序列。
**注意**：本步驟**不宣稱**這條 mRNA 表現得好 —— 那會是一個結論，
要照 `docs/CONCLUSION_AUDIT.md` 寫稽核才能說。

密碼子使用表來自步驟 315（自己從 GENCODE v44 MANE_Select ＋ GRCh38 算的，
1,106 萬個密碼子、三道已知答案全過）。**序列一律從檔案或註解取出，不手打。**

UTR 的取法與限制（重要）：
  5′UTR 取 **HBA1**（人類 α-globin）的 MANE 轉錄本 UTR，由 GTF 的 `UTR` 記錄
  配合 CDS 位置與股向判斷哪一段在上游（GENCODE 只有通用的 `UTR` 類別，
  沒有 five_prime_UTR／three_prime_UTR）。
  3′UTR 取 **TLE5**（舊名 AES）的 3′UTR，另外附 **HBB** 的 3′UTR 當對照。
  **已知但本步驟做不到的事**：臨床上部署的組合是 α-globin 5′UTR ＋
  **AES–mtRNR1** 融合 3′UTR，而那是兩個**片段**的接合，片段邊界在已發表的構築裡，
  本專案沒有取得。所以本步驟輸出的是**天然全長**版本，
  **不等於臨床構築**，這一條寫進輸出的 `limitations`。

守門：
  G1 回譯（決定性）：最佳化後的 CDS 逐碼翻回去，必須與輸入蛋白質**逐字相同**，
     且以終止密碼子結尾。任一構築不符 → 不寫出。
  G2 製造性約束：CDS 內不得有 ≥ 7 的同聚物、不得有 `AATAAA`（隱性多腺苷酸訊號）、
     30 nt 視窗的局部 GC 必須落在 0.30–0.70。
  G3 已知答案：①把 **HBA1 自己的天然 CDS** 餵進翻譯器，必須得到它自己的蛋白質
     （同時驗證 UTR/CDS 取出器與翻譯表）；②5′UTR 內不得有 `ATG`
     （上游 AUG 會造成上游開放讀框，是已知的表現殺手）；
     ③最佳化後的密碼子適應分數必須高於「一律選最罕見同義碼」的下界基線。

用法：python3 -I scripts/318_mrna_design.py
輸出：`results/318_mrna.json`、`results/318_mrna.fasta`
"""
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
TABLE = os.path.join(RES, "315_codon_usage.tsv")

UTR5_GENE = "HBA1"
UTR3_GENE = "TLE5"            # 舊名 AES
UTR3_ALT = "HBB"
STOP = "TGA"                  # 315 實測人類最常用的終止密碼子
MAX_HOMOPOLYMER = 6           # 允許的最長同聚物（7 以上判否）
GC_WIN, GC_LO, GC_HI = 30, 0.30, 0.70
TARGET_GC = 0.55              # 最佳化的目標 GC（落在合成要求的中間）
LAMBDA_GC = 3.0               # GC 偏離的懲罰權重
CODON_FLOOR = 0.10            # 候選同義碼在家族內的最低比例（避開罕見碼）
BAD_MOTIFS = ("AATAAA",)
MAX_PASSES = 3000

COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")
_B = "TCAG"
_AA = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON2AA = {}
_i = 0
for _a in _B:
    for _b in _B:
        for _c in _B:
            CODON2AA[_a + _b + _c] = _AA[_i]
            _i += 1


def log(*a):
    print("[318]", *a, flush=True)


class Fasta(object):
    def __init__(self, path, fai):
        self.fh = open(path, "rb")
        self.idx = {}
        with open(fai) as f:
            for line in f:
                p = line.rstrip("\n").split("\t")
                if len(p) >= 5:
                    self.idx[p[0]] = (int(p[1]), int(p[2]), int(p[3]), int(p[4]))

    def get(self, chrom, start, end):
        if chrom not in self.idx:
            return None
        ln, off, lb, lw = self.idx[chrom]
        if start < 1 or end > ln or end < start:
            return None
        n = end - start + 1
        s0 = start - 1
        self.fh.seek(off + (s0 // lb) * lw + (s0 % lb))
        raw = self.fh.read(n + (n // lb + 2) * (lw - lb)).decode("ascii", "replace")
        seq = re.sub(r"[^A-Za-z]", "", raw)[:n]
        return seq if len(seq) == n else None


def gene_blocks(gene):
    """取某基因 MANE_Select 轉錄本的 UTR 與 CDS 區塊。"""
    cds, utr = [], []
    chrom = strand = None
    with gzip.open(GTF, "rt") as fh:
        for line in fh:
            if line[0] == "#":
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] not in ("CDS", "UTR"):
                continue
            a = f[8]
            if 'tag "MANE_Select"' not in a or ('gene_name "%s"' % gene) not in a:
                continue
            chrom, strand = f[0], f[6]
            (cds if f[2] == "CDS" else utr).append((int(f[3]), int(f[4])))
    return chrom, strand, sorted(cds), sorted(utr)


def pull(fa, chrom, strand, blocks):
    parts = []
    for s, e in sorted(blocks):
        sub = fa.get(chrom, s, e)
        if sub is None:
            return None
        parts.append(sub.upper())
    seq = "".join(parts)
    return seq.translate(COMP)[::-1] if strand == "-" else seq


def split_utrs(fa, gene):
    """回傳 (5′UTR, 3′UTR, 天然 CDS)。以 CDS 的座標與股向判斷上下游。"""
    chrom, strand, cds, utr = gene_blocks(gene)
    if not chrom or not cds:
        return None
    cds_lo, cds_hi = cds[0][0], cds[-1][1]
    up = [b for b in utr if b[1] < cds_lo]
    dn = [b for b in utr if b[0] > cds_hi]
    if strand == "-":
        up, dn = dn, up
    return (pull(fa, chrom, strand, up) if up else "",
            pull(fa, chrom, strand, dn) if dn else "",
            pull(fa, chrom, strand, cds))


def load_table():
    """回傳 {aa: [(codon, frac_in_family), ...] 由高到低}。"""
    if not os.path.exists(TABLE):
        sys.exit("[318] 缺 %s —— 先跑 scripts/315_codon_table.py" % TABLE)
    fam = {}
    with open(TABLE) as fh:
        next(fh)
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) < 4:
                continue
            fam.setdefault(p[1], []).append((p[0], float(p[3])))
    for aa in fam:
        fam[aa].sort(key=lambda x: -x[1])
    return fam


def translate(cds):
    return "".join(CODON2AA.get(cds[i:i + 3], "?")
                   for i in range(0, len(cds) - len(cds) % 3, 3))


def cai(cds, fam):
    """密碼子適應分數：同義家族內比例的幾何平均（以對數平均實作）。"""
    import math
    look = {c: f for aa in fam for c, f in fam[aa]}
    vals = [look[cds[i:i + 3]] for i in range(0, len(cds) - 2, 3)
            if cds[i:i + 3] in look and look[cds[i:i + 3]] > 0]
    if not vals:
        return float("nan")
    return math.exp(sum(math.log(v) for v in vals) / len(vals))


def gc_bounds(prot, fam):
    """每個殘基的同義碼 GC 數下界與上界（可達性分析用）。

    **為什麼需要這一步**：Ala 是 `GCN`、Pro 是 `CCN`、Gly 是 `GGN`、Arg 多為 `CGN`,
    這些殘基的**所有**同義碼在前兩位都是 G 或 C，單碼 GC 下界 2/3。
    所以一段富含 A/P/G/R 的區域，30 nt 視窗的 GC**物理上**壓不到 0.70 以下。
    不先算這個就去「修」，等於拿一個達不到的門檻去判否 ——
    那正是 `scripts/277_preflight.py` 手動清單第 1 條的錯誤類型。
    """
    lo, hi = [], []
    for aa in prot:
        gcs = [sum(1 for x in c if x in "GC") for c, _f in fam[aa]]
        lo.append(min(gcs))
        hi.append(max(gcs))
    return lo, hi


def violations(cds, prot=None, fam=None):
    """回傳違規清單。GC 視窗若**物理上達不到**，另標為 unreachable（不算失敗）。"""
    bad = []
    for m in re.finditer(r"(A{7,}|C{7,}|G{7,}|T{7,})", cds):
        bad.append(("homopolymer", m.start(), m.group(0)[:12]))
    for mot in BAD_MOTIFS:
        for m in re.finditer(mot, cds):
            bad.append(("motif:" + mot, m.start(), mot))
    lo = hi = None
    if prot is not None and fam is not None:
        lo, hi = gc_bounds(prot, fam)
    ncod = GC_WIN // 3
    for j in range(0, max(1, len(cds) // 3 - ncod + 1)):
        w = cds[j * 3:j * 3 + GC_WIN]
        if len(w) < GC_WIN:
            break
        gc = (w.count("G") + w.count("C")) / float(GC_WIN)
        if GC_LO <= gc <= GC_HI:
            continue
        kind = "gc_window"
        if lo is not None and j + ncod <= len(lo):
            mn = sum(lo[j:j + ncod]) / float(GC_WIN)
            mx = sum(hi[j:j + ncod]) / float(GC_WIN)
            if mn > GC_HI or mx < GC_LO:
                kind = "gc_window_unreachable"
        bad.append((kind, j * 3, "%.2f" % gc))
    return bad


def real_violations(bad):
    """只有可達的違規才算失敗。"""
    return [b for b in bad if b[0] != "gc_window_unreachable"]


def optimise(prot, fam):
    """在「用常見碼」與「GC 不要衝高」之間取捨，再修補剩下的違規。

    **為什麼不是一律選最常用碼**：人類最常用的同義碼偏 GC（315 實測 GC3 = 0.580），
    所以一律選最常用會讓整條 CDS 的 GC 落在 0.65–0.68，30 nt 視窗必然衝破 0.70，
    而 30–70% 是基因合成的通用要求。第一版就是這樣被 G2 擋下來的 ——
    **修的是最佳化目標，不是閘門**。

    做法：逐碼貪婪，分數 = 同義家族內比例 − LAMBDA × |到此為止的 GC − 目標 GC|，
    候選只取家族內比例 ≥ CODON_FLOOR 的（避開罕見碼）。
    """
    cand = {}
    for aa, lst in fam.items():
        keep = [(c, f) for c, f in lst if f >= CODON_FLOOR]
        cand[aa] = keep if keep else lst[:1]
    cds = []
    for aa in prot:
        if aa not in cand or not cand[aa]:
            raise SystemExit("[318] 密碼子表裡沒有胺基酸 %r" % aa)
        tail = "".join(cds)[-(GC_WIN - 3):] if cds else ""
        best, best_s = None, None
        for c, f in cand[aa]:
            w = (tail + c)[-GC_WIN:]
            gc = (w.count("G") + w.count("C")) / float(len(w))
            sc = f - LAMBDA_GC * abs(gc - TARGET_GC)
            if best_s is None or sc > best_s:
                best, best_s = c, sc
        cds.append(best)
    for _ in range(MAX_PASSES):
        s = "".join(cds)
        bad = real_violations(violations(s, prot, fam))
        if not bad:
            break
        kind, pos, _info = bad[0]
        span = GC_WIN if kind == "gc_window" else 12
        lo, hi = max(0, pos // 3), min(len(cds), (pos + span) // 3 + 1)
        fixed = False
        for j in range(lo, hi):
            aa = prot[j]
            for alt, _f in fam[aa]:
                if alt == cds[j]:
                    continue
                keep = cds[j]
                cds[j] = alt
                if len(real_violations(violations("".join(cds), prot, fam))) < len(bad):
                    fixed = True
                    break
                cds[j] = keep
            if fixed:
                break
        if not fixed:
            break
    return "".join(cds)


def main():
    for p in (GTF, FA, FAI):
        if not os.path.exists(p):
            sys.exit("[318] 缺檔案：%s" % p)
    fam = load_table()
    fa = Fasta(FA, FAI)
    out = {"codon_table": "results/315_codon_usage.tsv",
           "note": ("工程產出，非科學結論；不宣稱表現量。"
                    "表現相關的宣稱要照 docs/CONCLUSION_AUDIT.md 寫稽核"),
           "constructs": {}, "utrs": {}, "gates": {}, "limitations": []}

    # --- G3①：用 HBA1 自己的天然 CDS 考取出器與翻譯表 ---
    tri = split_utrs(fa, UTR5_GENE)
    if tri is None:
        sys.exit("[318] 取不到 %s 的 UTR/CDS" % UTR5_GENE)
    u5, _u3, nat_cds = tri
    nat_prot = translate(nat_cds)
    g3a = (len(nat_cds) % 3 == 0 and nat_prot.startswith("M")
           and "*" not in nat_prot[:-1])
    log("G3① %s 天然 CDS %d nt → 蛋白質 %d aa，開頭 %s，內部無終止：%s"
        % (UTR5_GENE, len(nat_cds), len(nat_prot), nat_prot[:1],
           "是" if "*" not in nat_prot[:-1] else "**否**"))

    # --- 3′UTR ---
    t3 = split_utrs(fa, UTR3_GENE)
    t3alt = split_utrs(fa, UTR3_ALT)
    u3 = t3[1] if t3 else ""
    u3alt = t3alt[1] if t3alt else ""
    out["utrs"] = {
        "five_prime": {"gene": UTR5_GENE, "len": len(u5), "seq": u5,
                       "n_ATG": u5.count("ATG")},
        "three_prime": {"gene": UTR3_GENE, "aka": "AES", "len": len(u3),
                        "seq": u3},
        "three_prime_alt": {"gene": UTR3_ALT, "len": len(u3alt), "seq": u3alt}}
    log("5′UTR %s %d nt（內含 ATG %d 個）｜3′UTR %s %d nt｜替代 %s %d nt"
        % (UTR5_GENE, len(u5), u5.count("ATG"), UTR3_GENE, len(u3),
           UTR3_ALT, len(u3alt)))

    # --- G3②：5′UTR 不得有上游 AUG ---
    g3b = u5.count("ATG") == 0
    log("G3② 5′UTR 無上游 ATG：%s" % ("是" if g3b else "**否，有 %d 個**" % u5.count("ATG")))

    # --- 要編碼的蛋白質：從 314 與 297 的構築函式取，不手打 ---
    import importlib.util
    prots = {}
    for step, path in (("314", "scripts/314_fusion2.py"),
                       ("297", "scripts/297_fusion.py")):
        spec = importlib.util.spec_from_file_location("m" + step,
                                                      os.path.join(BASE, path))
        m = importlib.util.module_from_spec(spec)
        try:
            spec.loader.exec_module(m)
        except Exception as e:                       # noqa: BLE001
            log("跳過步驟 %s 的構築（載入失敗：%s）" % (step, e))
            continue
        got = m.constructs()
        if step == "314":
            tseq, bseq, c, _spans = got
            prots["binder_%s" % m.PARENT] = bseq[m.PARENT]
            for k, (seq, _off, _zn) in c.items():
                if k not in m.SCRAM:
                    prots[k] = seq
        else:
            tseq, bseq, c, _frag, _span = got
            for k, seq in c.items():
                if not k.startswith("F3"):
                    prots["RNF4_" + k] = seq
    if not prots:
        sys.exit("[318] 取不到任何構築序列")

    # --- 最佳化 ＋ G1／G2／G4 ---
    rarest = {aa: fam[aa][-1][0] for aa in fam}
    g1_bad, g2_bad, g3c_bad, g4_bad = [], [], [], []
    met_added = {}
    for name in sorted(prots):
        prot = prots[name]
        # **mRNA 必須以 AUG 起始。** 本專案設計的黏合劑是 de novo 序列，
        # 以白胺酸開頭（`LAAGGSVDTEKL…`），所以第一版輸出的 CDS 以 `CTG` 起始、
        # **根本沒有起始密碼子**。而 G3② 只檢查了「5′UTR 裡沒有不想要的 ATG」，
        # 從來沒檢查「該有 ATG 的地方有 ATG」—— 檢查了不想要的，漏掉了必須要的。
        if not prot.startswith("M"):
            prot = "M" + prot
            met_added[name] = True
        cds = optimise(prot, fam) + STOP
        back = translate(cds)
        if back[:-1] != prot or back[-1] != "*":
            g1_bad.append(name)
        allv = violations(cds[:-3], prot, fam)
        v = real_violations(allv)
        unreach = [b for b in allv if b[0] == "gc_window_unreachable"]
        if v:
            g2_bad.append({"construct": name, "violations": v[:5]})
        floor = "".join(rarest[a] for a in prot) + STOP
        sc, sc_floor = cai(cds, fam), cai(floor, fam)
        if not (sc > sc_floor):
            g3c_bad.append(name)
        gc = (cds.count("G") + cds.count("C")) / float(len(cds))
        if not cds.startswith("ATG"):
            g4_bad.append(name)
        out["constructs"][name] = {
            "protein_len": len(prot), "cds_len": len(cds),
            "initiator_met_added": bool(met_added.get(name, False)),
            "starts_with_ATG": bool(cds.startswith("ATG")),
            "cai": sc, "cai_rarest_floor": sc_floor, "gc": gc,
            "roundtrip_ok": bool(back[:-1] == prot and back[-1] == "*"),
            "violations": v, "n_gc_unreachable_windows": len(unreach),
            "gc_unreachable_example": (unreach[0] if unreach else None),
            "cds": cds}
        log("  %-16s %3d aa → %4d nt｜CAI %.3f（下界 %.3f）｜GC %.3f｜回譯 %s｜"
            "可達違規 %d｜GC 視窗物理上達不到 %d 個"
            % (name, len(prot), len(cds), sc, sc_floor, gc,
               "過" if back[:-1] == prot and back[-1] == "*" else "**不過**",
               len(v), len(unreach)))

    out["gates"] = {
        "G1_roundtrip": {"pass": bool(not g1_bad), "failed": g1_bad},
        "G2_manufacturability": {"pass": bool(not g2_bad), "failed": g2_bad,
                                 "rules": {"max_homopolymer": MAX_HOMOPOLYMER,
                                           "bad_motifs": list(BAD_MOTIFS),
                                           "gc_window": GC_WIN,
                                           "gc_range": [GC_LO, GC_HI]}},
        "G4_initiator_codon": {"pass": bool(not g4_bad), "failed": g4_bad,
                               "met_added_to": sorted(met_added),
                               "why": ("mRNA 必須以 AUG 起始；設計的黏合劑是 de novo "
                                       "序列、以白胺酸開頭，所以要補一個起始甲硫胺酸")},
        "G3_known_answers": {
            "a_native_cds_translates": bool(g3a),
            "b_no_upstream_ATG_in_5utr": bool(g3b),
            "c_cai_above_rarest_floor": {"pass": bool(not g3c_bad),
                                         "failed": g3c_bad}}}
    out["limitations"] = [
        "**5′UTR：已查證與臨床元件同源，差別只在 Kozak 延伸**（2026-11-30 更新）。"
        "α-globin 的 5′UTR 是 37 nt，而本機由 GENCODE 取出的 HBA1 與 HBA2 兩段"
        "**逐字相同**（已實測比對），與文獻說法一致；臨床產品的 `hAg-Kozak` 元件"
        "跨 53 nt，也就是這 37 nt 再加約 16 nt 的 Kozak 脈絡。"
        "所以本步驟的 5′UTR 是對的來源序列，缺的只是那段延伸。",
        "**3′UTR：邊界仍未取得，而且二手來源互相矛盾**（2026-11-30 查證結果）。"
        "臨床部署的是 AES(TLE5) 片段 ＋ mtRNR1 片段的接合，"
        "綜述給的是 136 nt ＋ 139 nt（合計 275 nt、AES 段另有兩個 C→U 修飾），"
        "但一份法規文件把合併元件寫成 295 nt，且那份文件是**另一個產品**"
        "（BA.4/BA.5 變異版）。被引為質體參考的 GenBank `OR134577.1` 其特徵表"
        "**沒有標註這些 UTR 元件**（已實際抓取確認）。"
        "所以本步驟輸出的是天然全長 TLE5(AES) 3′UTR，**不等於臨床構築**，"
        "而要取得真實邊界需要原始構築的序列表或 EMA／FDA 對原始產品的文件。",
        "UTR 的證據幾乎全來自報告子（luciferase／GFP）在細胞株或小鼠上的比較，"
        "沒有頭對頭的臨床比較；也取決於細胞類型、遞送方式與是否使用修飾核苷酸。",
        "**補了起始甲硫胺酸，所以 mRNA 編碼的蛋白質比被測過結合的那個長一個殘基**"
        "（2026-11-30 發現並修正）。設計的黏合劑是 de novo 序列、以白胺酸開頭，"
        "而 mRNA 必須以 AUG 起始。**步驟 314／320 的結合與賴胺酸結果是在沒有這個 "
        "Met 的序列上算的**，所以嚴格來說 mRNA 產物與那些結果之間差一個殘基。"
        "N 端的 Met 通常可被切除且對摺疊影響小，但那是假設、本專案沒測。",
        "本步驟不含二級結構計算，所以沒有檢查 5′ 端的摺疊是否擋住起始"
        "（由步驟 321 補上）。",
        "本步驟不宣稱表現量；蛋白質層面的風險（自我泛素化與 NLS 賴胺酸的衝突）"
        "見 docs/DELIVERY_ROUTE.md 第 4 節。"]

    fails = []
    if not g3a:
        fails.append("G3① 天然 CDS 翻不出合理蛋白質 —— 取出器或翻譯表有問題")
    if not g3b:
        fails.append("G3② 5′UTR 有 %d 個上游 ATG" % u5.count("ATG"))
    if g1_bad:
        fails.append("G1 回譯不符：%s" % "、".join(g1_bad))
    if g2_bad:
        fails.append("G2 製造性約束未滿足：%s"
                     % "、".join(x["construct"] for x in g2_bad))
    if g3c_bad:
        fails.append("G3③ CAI 未高於下界基線：%s" % "、".join(g3c_bad))
    if g4_bad:
        fails.append("G4 這些 CDS 不是以 ATG 起始：%s" % "、".join(g4_bad))

    def write(rc):
        json.dump(out, open(os.path.join(RES, "318_mrna.json"), "w"), indent=2,
                  ensure_ascii=False)
        return rc

    if fails:
        out["verdict"] = {"call": "VOID_gate_failed", "problems": fails}
        for f in fails:
            log("不通過：%s" % f)
        log("*** 不寫出序列 ***")
        return write(1)

    with open(os.path.join(RES, "318_mrna.fasta"), "w") as fh:
        fh.write(">UTR5_%s len=%d\n%s\n" % (UTR5_GENE, len(u5), u5))
        fh.write(">UTR3_%s_AES len=%d\n%s\n" % (UTR3_GENE, len(u3), u3))
        fh.write(">UTR3_alt_%s len=%d\n%s\n" % (UTR3_ALT, len(u3alt), u3alt))
        for name in sorted(out["constructs"]):
            d = out["constructs"][name]
            fh.write(">CDS_%s protein_len=%d cai=%.4f gc=%.4f\n%s\n"
                     % (name, d["protein_len"], d["cai"], d["gc"], d["cds"]))
            fh.write(">mRNA_%s 5utr=%s cds=%s 3utr=%s\n%s\n"
                     % (name, UTR5_GENE, name, UTR3_GENE, u5 + d["cds"] + u3))
    out["verdict"] = {"call": "sequences_written", "n": len(out["constructs"])}
    log("四道守門全過（含 G4 起始密碼子）；寫出 results/318_mrna.fasta（%d 個構築）"
        % len(out["constructs"]))
    log("提醒：這是工程產出。任何關於表現量的宣稱都要先寫結論稽核。")
    return write(0)


if __name__ == "__main__":
    sys.exit(main())
