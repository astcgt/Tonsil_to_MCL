#!/usr/bin/env python
"""步驟 326：把 AlphaFold3 的序列資料庫抓到 NAS（負責人 2026-12-01 同意）。

**這是資料取得，不是分析**，所以沒有預先註冊；但有完整性檢查，見下。

為什麼需要：步驟 324 與 325 證明**手上兩個 MSA-free 的工具都摺不出這一類結構域**
（AF3 無 MSA 的 CUL3 45.4、Boltz-2 無 MSA 52.5，而 AFDB 用完整 MSA 是 93.7）。

**為什麼不直接用原廠的 `tools/alphafold3/fetch_databases.sh`**：
它把 wget 的輸出直接管給 zstd，**所以不可續傳** —— 任何一個檔在幾小時的下載中斷掉，
就得整個重抓（最大的 mgnify 壓縮後 64.6 GB）。本支改成：
先用 `wget -c` 落地、**驗大小**、再解壓、再刪壓縮檔，且每一步都可以重跑續接。

放哪裡：**NAS（`/mnt/af3_databases`）**。理由是本專案 `/raid` 有 750 GB 的自訂上限
（CLAUDE.md 紅線 4），而這批資料解壓後約 630 GB —— 放 NAS 不吃那個額度，
NAS 也有 12 TB 可用。

用法：
    python3 -I scripts/326_fetch_af3_db.py --status
    python3 -I scripts/326_fetch_af3_db.py          # 可重複執行，會續接
"""
import argparse
import json
import os
import subprocess
import sys
import time
import urllib.request

SOURCE = "https://storage.googleapis.com/alphafold-databases/v3.0"
DB_DIR = os.environ.get("AF3_DB_DIR", "/mnt/af3_databases")
STATE = os.path.join(DB_DIR, "_fetch_state.json")
UA = "research-data-fetch"

# (檔名, 是否為要解開的 tar)
FILES = [
    ("pdb_seqres_2022_09_28.fasta", False),
    ("rfam_14_9_clust_seq_id_90_cov_80_rep_seq.fasta", False),
    ("rnacentral_active_seq_id_90_cov_80_linclust.fasta", False),
    ("bfd-first_non_consensus_sequences.fasta", False),
    ("nt_rna_2023_02_23_clust_seq_id_90_cov_80_rep_seq.fasta", False),
    ("uniref90_2022_05.fa", False),
    ("uniprot_all_2021_04.fa", False),
    ("pdb_2022_09_28_mmcif_files.tar", True),
    ("mgy_clusters_2022_05.fa", False),
]
# 小檔排前面：先讓狀態檔有東西，早點看出流程對不對，再去啃 64 GB 的那個。


def log(*a):
    print("[326]", time.strftime("%H:%M:%S"), *a, flush=True)


def remote_size(url):
    req = urllib.request.Request(url, method="HEAD",
                                 headers={"User-Agent": UA})
    with urllib.request.urlopen(req, timeout=120) as r:
        n = r.headers.get("Content-Length")
    return int(n) if n else None


def load_state():
    try:
        with open(STATE) as fh:
            return json.load(fh)
    except (OSError, ValueError):
        return {}


def save_state(st):
    os.makedirs(DB_DIR, exist_ok=True)
    tmp = STATE + ".part"
    with open(tmp, "w") as fh:
        json.dump(st, fh, indent=2, ensure_ascii=False)
    os.replace(tmp, STATE)


def drop_cache(path):
    """把寫出去的檔案從頁快取裡請求釋放掉。

    **為什麼必須做**：寫 630 GB 到 NFS 會把帳號 cgroup 的頁快取填滿 ——
    2026-12-01 實測 `memory.current` 衝到 131,067／131,072 MiB，其中
    `inactive_file` 佔 126,804 MiB、`anon` 只有 3,348 MiB、`oom_kill` 是 0。
    那些快取是可回收的、不會造成 OOM，**但共用排程器 `gpusched` 讀的是
    `memory.current`**，所以它以為帳號只剩 27 MiB，拒絕排任何宣告記憶體的工作 ——
    我們的 GPU 工作因此被自己的下載擋住。
    `posix_fadvise(DONTNEED)` 之後實測降到 7,398 MiB。

    **要遞迴進 mmcif 的 20 萬個檔，而我一度以為不行**（2026-12-01 更正）：
    第一次量到「每秒 2.8 個檔、整棵樹要 20 小時」，於是寫下「刻意不遞迴」。
    **那個量測是錯的**：它用 `os.walk` 從最上層開始，而最上層的前幾個「檔案」是
    101 GB 與 75 GB 的 `.fa` —— 對一個完全被快取的 101 GB 檔做 fadvise 要掃掉
    幾百萬個頁，95 秒幾乎全花在那裡，不是小檔慢。
    用互不重疊的檔案重測（這點也很重要：同一批檔重測第二輪時快取已經被放掉，
    fadvise 變成無操作，會量出假的高速）：
    **1 執行緒 329 檔/秒、8 執行緒 361、32 執行緒 535** ——
    整棵樹 **6–10 分鐘**，不是 20 小時。
    而小檔的快取正是大頭：2026-12-01 實測，只放掉最上層那 359 GB 的大檔
    只降了 839 MiB，而 `inactive_file` 當時是 109,814 MiB。
    """
    from concurrent.futures import ThreadPoolExecutor

    def one(q):
        try:
            fd = os.open(q, os.O_RDONLY)
        except OSError:
            return 0
        try:
            os.posix_fadvise(fd, 0, 0, os.POSIX_FADV_DONTNEED)
            return 1
        except OSError:
            return 0
        finally:
            os.close(fd)

    todo = []
    for root, _dirs, files in os.walk(path):
        todo.extend(os.path.join(root, f) for f in files)
    # 8 條執行緒：瓶頸是 NFS 的每檔 open 延遲，平行化有效；不開到 32 是因為
    # 帳號只有 32 核而且還有別的工作在跑。
    with ThreadPoolExecutor(max_workers=8) as ex:
        n = sum(ex.map(one, todo))
    log("  已請求釋放 %d 個檔案的頁快取（避免填滿 cgroup 記帳）" % n)


def mmcif_dir():
    """回傳**真正裝著 .cif 的那個目錄**。

    **這個 tar 自己帶了一層 `mmcif_files/`**，而本支是用 `--directory=mmcif_files`
    解壓的，所以實際路徑是 `mmcif_files/mmcif_files/*.cif` —— 深了一層。
    2026-12-01 實測確認（`/mnt/af3_databases/mmcif_files/mmcif_files/5obw.cif`）。
    兩種版面都要認得：已經攤平的，以及還巢狀的。
    """
    outer = os.path.join(DB_DIR, "mmcif_files")
    inner = os.path.join(outer, "mmcif_files")
    if os.path.isdir(inner) and count_upto(inner, 1) > 0:
        return inner
    return outer


def count_upto(d, limit):
    """數到 limit 就停。**不要用 `os.listdir`** —— 這個目錄有約 20 萬個檔，
    而且在 NFS 上，整個列出來既慢又會把頁快取灌滿。"""
    n = 0
    try:
        with os.scandir(d) as it:
            for e in it:
                if e.is_file():
                    n += 1
                    if n >= limit:
                        return n
    except OSError:
        return 0
    return n


def flatten_mmcif():
    """把巢狀的 `mmcif_files/mmcif_files` 搬上一層，用兩次 rename，不搬檔案。

    **為什麼一定要做**：AF3 的 `--db_dir` 預期 `<db_dir>/mmcif_files/*.cif`，
    巢狀之後路徑不對，資料等於放錯地方。
    rename 是同一個檔案系統內的目錄改名，O(1)，不會複製 20 萬個檔。
    **只在 `.zst` 已經不存在（解壓完成）時才做**，否則會打斷正在進行的解壓。
    """
    outer = os.path.join(DB_DIR, "mmcif_files")
    inner = os.path.join(outer, "mmcif_files")
    if not (os.path.isdir(inner) and count_upto(inner, 1) > 0):
        return False
    if os.path.exists(os.path.join(DB_DIR, "pdb_2022_09_28_mmcif_files.tar.zst")):
        log("  mmcif 還在解壓（.zst 仍在），先不攤平")
        return False
    tmp = os.path.join(DB_DIR, "_mmcif_flatten")
    os.rename(inner, tmp)
    os.rmdir(outer)                      # 這時應該是空的；不空就讓它噴錯
    os.rename(tmp, outer)
    log("  已把 mmcif_files 攤平一層（AF3 的 --db_dir 需要這個版面）")
    return True


def done_marker(name, is_tar):
    """已完成的判斷。

    **「檔案存在且非零」不足以判定完成** —— 這是本專案 preflight C4 的既有教訓
    （被中斷的檔過得了大小門檻），而我在第一版只把它用在 `.zst` 上、沒用在解壓的產物上。
    2026-12-01 實際中招：解壓 `uniref90` 進行到一半被中斷，`.fa` 已存在且非零，
    於是 `--status` 報它完成 —— 一個可能截斷的 60 GB 資料庫會安靜地產生壞 MSA。

    **改成三個條件**：①產物存在且非零；②**沒有殘留的 `.zst`**
    （成功解壓後才刪，所以殘留等於沒解完）；③若狀態檔記了 `final_size`，大小要相符。
    """
    zst = os.path.join(DB_DIR, name + ".zst")
    if os.path.exists(zst):
        return False                      # 殘留壓縮檔 ⇒ 上一次沒解完
    if is_tar:
        # 第一版數的是 `mmcif_files/` 底下的項目，而那裡只有一個巢狀目錄，
        # 所以 `> 1000` 永遠為假 —— 這個 53 GB 的檔會**每次重跑都重抓重解**。
        return count_upto(mmcif_dir(), 1001) > 1000
    p = os.path.join(DB_DIR, name)
    if not (os.path.exists(p) and os.path.getsize(p) > 0):
        return False
    rec = load_state().get(name, {})
    exp = rec.get("final_size")
    if exp and os.path.getsize(p) != exp:
        return False
    return True


def fetch_one(name, is_tar, st):
    url = "%s/%s.zst" % (SOURCE, name)
    zst = os.path.join(DB_DIR, name + ".zst")
    rec = st.setdefault(name, {})
    if done_marker(name, is_tar):
        rec.update(status="done", skipped=True)
        log("  %s 已完成，跳過" % name)
        return True
    exp = rec.get("remote_size") or remote_size(url)
    rec["remote_size"] = exp
    rec["status"] = "downloading"
    save_state(st)
    log("  %s：下載（壓縮後 %.1f GB）…"
        % (name, (exp or 0) / 1073741824.0))
    # `-c` 續傳；`--tries` 讓暫時性網路錯誤自己重試
    # wget 寫 .zst 的過程本身就會填快取（最大的檔壓縮後 64.6 GB），
    # 所以下載期間每 60 秒釋放一次，而不是等整個檔下載完才處理。
    proc = subprocess.Popen(["wget", "-c", "-q", "--tries=10",
                             "--user-agent=" + UA, "-O", zst, url])
    while proc.poll() is None:
        time.sleep(60)
        drop_cache(DB_DIR)
    rc = proc.returncode
    if rc != 0:
        rec.update(status="download_failed", wget_rc=rc)
        save_state(st)
        log("  %s 下載失敗 rc=%d（下次執行會續傳）" % (name, rc))
        return False
    got = os.path.getsize(zst) if os.path.exists(zst) else 0
    rec["downloaded_size"] = got
    # **大小不符就不要解壓** —— 壞檔解出半個資料庫比沒有更糟
    if exp and got != exp:
        rec.update(status="size_mismatch")
        save_state(st)
        log("  %s 大小不符（拿到 %d、預期 %d）→ 不解壓，下次續傳" % (name, got, exp))
        return False
    rec["status"] = "decompressing"
    save_state(st)
    log("  %s：解壓…" % name)
    if is_tar:
        d = os.path.join(DB_DIR, "mmcif_files")
        os.makedirs(d, exist_ok=True)
        rc = subprocess.call(["tar", "--no-same-owner", "--no-same-permissions",
                              "--use-compress-program=zstd", "-xf", zst,
                              "--directory=" + d])
    else:
        out = os.path.join(DB_DIR, name)
        with open(out, "wb") as fh:
            rc = subprocess.call(["zstd", "--decompress", "--stdout", zst],
                                 stdout=fh)
    if rc != 0:
        rec.update(status="decompress_failed", rc=rc)
        save_state(st)
        log("  %s 解壓失敗 rc=%d" % (name, rc))
        return False
    os.remove(zst)
    if is_tar:
        flatten_mmcif()
    drop_cache(DB_DIR)
    # tar 那一支不記 final_size（目錄裡上萬個檔，逐一加總太慢且沒必要 ——
    # 它的完整性由「沒有殘留 .zst」＋「目錄裡超過 1000 個檔」判斷）。
    # 第一版這裡寫成 `os.listdir(...)[:1]` 只取第一個檔的大小，是個會誤導的數字。
    rec.update(status="done", skipped=False,
               final_size=(None if is_tar
                           else os.path.getsize(os.path.join(DB_DIR, name))))
    save_state(st)
    log("  %s 完成" % name)
    return True


def status(du=False):
    st = load_state()
    tot = len(FILES)
    done = sum(1 for n, t in FILES if done_marker(n, t))
    print("AF3 資料庫（%s）：%d/%d 完成" % (DB_DIR, done, tot))
    for n, t in FILES:
        r = st.get(n, {})
        mark = "✓" if done_marker(n, t) else " "
        print("  %s %-62s %s" % (mark, n, r.get("status", "未開始")))
    # **`du` 預設不跑。** 2026-12-01 事故：這支的 `--status` 被當成 gpusched 的
    # `--done` 檢查，而 `du -sh` 要掃 342 GB／約 20 萬個檔的 NFS 樹 ——
    # 工作本體 06:12:07 正常結束，完成檢查卻卡住不回，於是排程器報
    # 「程式已不存在但沒有完成紀錄」的 ALERT。
    # **完成檢查必須便宜**：要看佔用就自己加 `--du`。
    if du and os.path.exists(DB_DIR):
        out = subprocess.run(["du", "-sh", DB_DIR], capture_output=True,
                             text=True)
        print("目前佔用：%s" % out.stdout.strip())
    return 0 if done == tot else 1


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--status", action="store_true")
    ap.add_argument("--du", action="store_true",
                    help="順便算磁碟佔用（慢，會掃整棵 NFS 樹；完成檢查不要用）")
    a = ap.parse_args()
    if a.status:
        return status(a.du)
    os.makedirs(DB_DIR, exist_ok=True)
    # **先攤平**：若上一次是用舊版（會留下巢狀的 mmcif_files/mmcif_files）解壓的，
    # 這裡補做。放在 fetch_one 之外，因為 done_marker 判完成時會跳過 fetch_one，
    # 攤平就永遠不會被執行。
    flatten_mmcif()
    st = load_state()
    log("目標 %s；%d 個檔案（壓縮後合計約 222 GB、解壓後約 630 GB）"
        % (DB_DIR, len(FILES)))
    bad = []
    for name, is_tar in FILES:
        if not fetch_one(name, is_tar, st):
            bad.append(name)
    done = sum(1 for n, t in FILES if done_marker(n, t))
    log("完成 %d/%d" % (done, len(FILES)))
    if bad:
        log("這些還沒好（重跑本支會續接）：%s" % "、".join(bad))
        return 1
    log("全部完成。AF3 跑 MSA 時用 --db_dir=%s" % DB_DIR)
    return 0


if __name__ == "__main__":
    sys.exit(main())
