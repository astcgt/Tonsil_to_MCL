#!/usr/bin/env python
"""步驟 260：資源感知排程器 —— 同時管 CPU 與 GPU，並把今天踩到的坑寫進設計。

為什麼不沿用 199_pack_daemon.sh
--------------------------------
199 只管 GPU，而且它的顯存估計（`EST_MIB=1400`）是為 scVI 校準的。
今天用它跑 Chai-1（n=5 就吃 8.5 GB）時，它會讓第二個工作擠進同一張卡 ——
我只好在每個指令外面包 `flock` 當補丁。本支把那件事變成一等公民。

而且這個專案的主力運算其實是 **CPU**（256 執行緒、1 TB RAM），
199 完全沒有 CPU 這個資源類別。

寫進設計的六個坑（全部今天實際踩到）
------------------------------------
1. **清空佇列不等於停掉工作**。已被取走、正在等資源的工作不在佇列裡，
   也不在 `nvidia-smi` 上（還沒配置顯存）。
   → 本支把「正在跑什麼」寫成 `run/<name>.json`（含 PID 與資源），
     所以狀態是**查得到的事實**，不必靠 `pgrep` 或卡況去猜。
2. **顯存預估錯會讓兩個大工作擠同一張卡**。
   → 每張卡有**保留額**（`reserve/gpu<N>.json`）；取走工作時先扣，結束才還。
     兩個 worker 不可能同時看到同一塊「空閒」顯存。
3. **錯的成功標記比沒有標記更危險**。rc=0 不代表產出完整
   （Chai 的第一個 score 檔在真正跑完前 7 分鐘就出現）。
   → 工作可以附 `done_check` 指令；rc=0 但 done_check 失敗會被標成
     `rc0_but_incomplete`，**不當成功**。
4. **`rc=[1-9]` 會把自己下的 kill 當崩潰**。143/130 是人為停止。
   → 分開記錄，不混進崩潰統計。
5. **`pgrep -f` 會匹配到迴圈自己**。→ 全程用確切 PID（`kill -0`）。
6. **執行中的 .sh 不要編輯**。→ 本支是 Python，且所有可調參數走命令列或佇列檔。

用法
----
    # 啟動（背景）
    python 260_scheduler.py run --cpu-threads 200 --gpus 3,4,5,6 --workers 10
    # 排工作
    python 260_scheduler.py add --name q3_scan --res cpu --threads 32 \\
        --cmd 'env/tonsilmcl/bin/python -I scripts/262_redundancy_gap.py' \\
        --done 'test -f results/262_redundancy_gap.json'
    python 260_scheduler.py add --name chai_fosl1 --res gpu --vram 12000 \\
        --cmd 'env/protdes/bin/python -I scripts/150_chai_specificity.py --gpu {GPU} ...'
    # 看狀態 / 停止
    python 260_scheduler.py status
    python 260_scheduler.py stop
"""
import argparse
import json
import os
import shlex
import signal
import subprocess
import sys
import time
import uuid

BASE = "/raid/jupyter-alz.ee09/Tonsil_to_MCL"
SD = f"{BASE}/results/sched"
Q = f"{SD}/queue.jsonl"
RUN = f"{SD}/run"
RES = f"{SD}/reserve"
DONE = f"{SD}/done.jsonl"
STOP = f"{SD}/STOP"
LOG = f"{SD}/scheduler.log"
LOCK = f"{SD}/.lock"


def ts():
    return time.strftime("%H:%M:%S")


def log(*a):
    line = "[260] %s %s" % (ts(), " ".join(str(x) for x in a))
    print(line, flush=True)
    with open(LOG, "a") as fh:
        fh.write(line + "\n")


def ensure():
    for d in (SD, RUN, RES):
        os.makedirs(d, exist_ok=True)
    for f in (Q, DONE):
        if not os.path.exists(f):
            open(f, "a").close()


class Flock:
    def __enter__(self):
        import fcntl
        self.fh = open(LOCK, "a+")
        fcntl.flock(self.fh, fcntl.LOCK_EX)
        return self

    def __exit__(self, *a):
        import fcntl
        fcntl.flock(self.fh, fcntl.LOCK_UN)
        self.fh.close()


# ---------------------------------------------------------------- 狀態 ---
def live_jobs():
    """正在跑的工作 —— 由 run/*.json 的 PID 實際存活決定，不靠 pgrep 或卡況。"""
    out = []
    for fn in sorted(os.listdir(RUN)):
        if not fn.endswith(".json"):
            continue
        p = f"{RUN}/{fn}"
        try:
            j = json.load(open(p))
        except Exception:
            continue
        alive = False
        try:
            os.kill(j["pid"], 0)
            alive = True
        except Exception:
            alive = False
        j["_alive"] = alive
        j["_file"] = p
        out.append(j)
    return out


def gpu_free(max_util=None):
    """每張卡的實際可用顯存（MiB），已扣掉本排程器的保留額。

    `max_util`：**共用機器的禮貌規則**。這台機器有別的使用者 ——
    2026-11-28 10:00 另一位使用者在卡 1/3/4/5/6 上跑 8 個 `zone_train.py`，
    各約 5.7 GB、使用率 97–100%。顯存還有 29 GB「空著」，但 SM 已經滿載，
    硬擠進去只會兩邊都變慢。所以顯存足夠**不是**唯一條件：
    使用率超過 `max_util` 的卡一律視為不可用。"""
    try:
        o = subprocess.run(
            ["nvidia-smi",
             "--query-gpu=index,memory.total,memory.used,utilization.gpu",
             "--format=csv,noheader,nounits"],
            capture_output=True, text=True, timeout=30).stdout
    except Exception:
        return {}
    free = {}
    for ln in o.strip().splitlines():
        try:
            i, tot, used, util = [int(x.strip()) for x in ln.split(",")]
        except Exception:
            continue
        if max_util is not None and util > max_util:
            free[i] = 0          # 別人在用，整張卡視為不可用
            continue
        free[i] = tot - used
    for fn in os.listdir(RES):
        if not fn.startswith("gpu"):
            continue
        try:
            j = json.load(open(f"{RES}/{fn}"))
        except Exception:
            continue
        g = j.get("gpu")
        if g in free:
            free[g] -= int(j.get("vram", 0))
    return free


def cpu_reserved():
    n = 0
    for j in live_jobs():
        if j["_alive"] and j.get("res") == "cpu":
            n += int(j.get("threads", 1))
    return n


# ------------------------------------------------------------------ 記憶體 ---
# **這台機器的真正記憶體瓶頸是 cgroup，不是主機。**
# 2026-11-28 實測：`free` 顯示 878 GB 可用、`/proc/pressure/memory` 全 0.00，
# 但 /sys/fs/cgroup/system.slice/jupyter-alz.ee09.service/memory.max = **128 GB**，
# 而 memory.events 記著 `oom_kill 4` —— 三個 CPU 工作被 OOM 殺掉（rc=137），
# 原因是 14 個 Chai 工作各約 10 GB 把 cgroup 吃到 98 GB，只剩 29 GB。
# 所以排程器必須把**記憶體當成第三種資源**來管，而且要讀 cgroup 不要讀 free。
def cgroup_mem():
    """回傳 (上限 MiB, 已用 MiB)；讀不到就回 (None, None)。"""
    try:
        with open("/proc/self/cgroup") as fh:
            path = [ln.split(":", 2)[2].strip()
                    for ln in fh if ln.startswith("0::")][0]
    except Exception:
        return None, None
    d = "/sys/fs/cgroup" + path
    for _ in range(6):
        try:
            mx = open(os.path.join(d, "memory.max")).read().strip()
            cur = int(open(os.path.join(d, "memory.current")).read().strip())
            if mx != "max":
                return int(mx) // 1048576, cur // 1048576
        except Exception:
            pass
        nd = os.path.dirname(d)
        if nd == d or not nd.startswith("/sys/fs/cgroup"):
            break
        d = nd
    return None, None


def tree_rss(pgid, pid):
    """整個 process group 的 RSS 總和（MiB）。

    **只量記錄下來的那個 pid 是不夠的。** 2026-11-29 實測：步驟 290 的 AF3 工作
    是「父行程 python（166 MB）＋ 子行程 af3env/python（10.3 GB）」，
    所以用 `/proc/<pid>/statm` 只看到 166 MB，於是 `ram_free` 以為
    那個宣告 12,000 MiB 的工作「還沒長起來」，又扣了 11,834 MiB 的差額 ——
    而它真正的 10.3 GB 早就算在 `memory.current` 裡了。
    **五個 AF3 工作就重複扣掉 59 GB，`ram_free` 變成負數，
    於是 31 個 CPU 工作全部取不走、四個池集體待命。**（看守與日誌都不會報錯，
    因為這在排程器眼裡是「資源不足」這個正常狀態。）
    """
    kb = 0
    pg = int(pgid) if pgid else None
    try:
        page_kb = os.sysconf("SC_PAGE_SIZE") // 1024
    except Exception:
        page_kb = 4
    if pg is None:
        try:
            r = int(open("/proc/%d/statm" % pid).read().split()[1])
            return r * page_kb // 1024
        except Exception:
            return 0
    for d in os.listdir("/proc"):
        if not d.isdigit():
            continue
        try:
            with open("/proc/%s/stat" % d) as fh:
                s = fh.read()
            # comm 欄位可能含空白與括號，所以從最後一個 ')' 之後開始切
            f = s[s.rindex(")") + 2:].split()
            if int(f[2]) != pg:          # f[0]=state, f[1]=ppid, f[2]=pgrp
                continue
            with open("/proc/%s/statm" % d) as fh:
                kb += int(fh.read().split()[1]) * page_kb
        except Exception:
            continue
    return kb // 1024


def ram_free(margin_mib):
    """cgroup 的可用記憶體（MiB），已扣掉安全邊際與本排程器登記的保留額。"""
    mx, cur = cgroup_mem()
    if mx is None:
        return None
    free = mx - cur - margin_mib
    for j in live_jobs():
        if j["_alive"]:
            # 已經在跑的工作，它的用量已經反映在 memory.current 裡，
            # 但**剛啟動還沒長到峰值**的要用宣告值補上差額。
            claim = int(j.get("ram", 0))
            if claim:
                free -= max(0, claim - tree_rss(j.get("pgid"), j["pid"]))
    return int(free)

# ---------------------------------------------------------------- 佇列 ---
def add(args):
    ensure()
    job = {"id": uuid.uuid4().hex[:8], "name": args.name, "res": args.res,
           "threads": args.threads, "vram": args.vram, "ram": args.ram,
           "cmd": args.cmd,
           "done_check": args.done, "added": time.time(),
           "priority": args.priority,
           "ok_codes": [int(x) for x in str(args.ok_codes).split(",") if x.strip()]}
    with Flock():
        with open(Q, "a") as fh:
            fh.write(json.dumps(job, ensure_ascii=False) + "\n")
    print("已排入 %s（%s，%s）" % (job["name"], job["res"], job["id"]))


def read_queue():
    out = []
    if not os.path.exists(Q):
        return out
    for ln in open(Q):
        ln = ln.strip()
        if ln:
            try:
                out.append(json.loads(ln))
            except Exception:
                pass
    return out


def write_queue(jobs):
    tmp = Q + ".tmp"
    with open(tmp, "w") as fh:
        for j in jobs:
            fh.write(json.dumps(j, ensure_ascii=False) + "\n")
    os.replace(tmp, Q)


def take_job(cpu_cap, gpus, max_util=None, ram_margin=8192, prefer_gpu=None,
             prefer_tier=()):
    """取一個**當下資源滿足**的工作；高優先、先排先取。原子操作。

    資源有三種：CPU 執行緒、GPU 顯存、**cgroup 記憶體**。
    少管第三種的後果見 `cgroup_mem()` 的註解（三個工作被 OOM 殺掉）。

    `prefer_gpu`：**接力用**（負責人 2026-11-30 要求「一個任務跑完緊接著下一個，
    避免卡被別人搶走」）。剛跑完工作的 worker 把那張卡傳進來，在資源條件
    **同樣**滿足的前提下優先用它。**不放寬任何檢查** ——
    使用率門檻與記憶體檢查照舊，否則會擠掉別人的工作（這台機器是共用的）。

    `prefer_tier`：**分層優先**（負責人 2026-11-30：「gpu0-6 都可以用，但 3-6 優先」）。
    同樣滿足資源條件時，先從這一層挑（層內挑最空的），這一層沒有才用其餘的卡。
    接力與分層的關係：**剛用過的卡若本身就在優先層、或優先層此刻無卡可用，
    才沿用它**；否則讓位給優先層 —— 兩條指示都照顧到。
    """
    with Flock():
        jobs = read_queue()
        if not jobs:
            return None
        jobs.sort(key=lambda j: (-int(j.get("priority", 0)), j.get("added", 0)))
        used = cpu_reserved()
        free = gpu_free(max_util)
        rfree = ram_free(ram_margin)
        for k, j in enumerate(jobs):
            need_ram = int(j.get("ram", 0))
            if need_ram and rfree is not None and need_ram > rfree:
                continue          # 記憶體不夠，先跳過這個工作
            if j["res"] == "cpu":
                if used + int(j.get("threads", 1)) <= cpu_cap:
                    jobs.pop(k)
                    write_queue(jobs)
                    return j, None
            else:
                need = int(j.get("vram", 0))
                cand = [g for g in gpus if free.get(g, 0) >= need]
                if cand:
                    tier1 = [g for g in cand if g in prefer_tier]
                    if (prefer_gpu is not None and prefer_gpu in cand
                            and (prefer_gpu in prefer_tier or not tier1)):
                        g = prefer_gpu          # 接力（且不違反分層優先）
                    elif tier1:
                        g = max(tier1, key=lambda x: free.get(x, 0))  # 優先層最空的
                    else:
                        g = max(cand, key=lambda x: free.get(x, 0))  # 後備層最空的
                    jobs.pop(k)
                    write_queue(jobs)
                    # 立刻登記保留額，避免另一個 worker 看到同一塊空閒顯存
                    json.dump({"gpu": g, "vram": need, "job": j["id"]},
                              open(f"{RES}/gpu{g}_{j['id']}.json", "w"))
                    return j, g
        return None


def release(job, gpu):
    if gpu is not None:
        p = f"{RES}/gpu{gpu}_{job['id']}.json"
        if os.path.exists(p):
            os.remove(p)


# -------------------------------------------------------------- worker ---
# 接力參數（負責人 2026-11-30 要求「一個任務跑完緊接著下一個」）
GRACE_TRIES = 8          # 剛放手後最多快速重試幾次
GRACE_SLEEP = 2          # 每次間隔（秒）—— 合計約 16 秒，覆蓋使用率殘影的衰減


def worker(wid, cpu_cap, gpus, idle_sleep, max_util=None,
           ram_margin=8192, prefer_tier=()):
    idle = 0
    last_gpu = None          # 剛跑完的那張卡（接力用）
    grace = 0                # 接力寬限：剛放手時用短間隔快速重試，不要睡滿
    while True:
        if os.path.exists(STOP):
            log("worker %d 收到停止哨兵，收工" % wid)
            return
        got = take_job(cpu_cap, gpus, max_util, ram_margin,
                       prefer_gpu=last_gpu, prefer_tier=prefer_tier)
        if not got:
            # **接力（負責人 2026-11-30 要求）**：一個工作剛跑完時，
            # `nvidia-smi` 讀到的使用率還可能是我們自己那個工作的殘影，
            # 於是 `take_job` 會判「卡在忙」而回 None，接著睡滿 idle_sleep（20 秒）——
            # 那 20 秒就是別人把卡搶走的窗口。
            # 所以剛放手後給 GRACE_TRIES 次短間隔重試，**且不放寬任何資源檢查**
            # （使用率門檻與記憶體檢查照舊，否則會擠掉別人的工作）。
            if grace > 0:
                grace -= 1
                time.sleep(GRACE_SLEEP)
                continue
            last_gpu = None
            idle += 1
            if idle % 20 == 1:
                log("worker %d 待命（佇列無可執行工作，已等 %d 秒）"
                    % (wid, idle * idle_sleep))
            time.sleep(idle_sleep)
            continue
        idle = 0
        job, gpu = got
        cmd = job["cmd"].replace("{GPU}", str(gpu) if gpu is not None else "")
        rf = f"{RUN}/{job['id']}.json"
        t0 = time.time()
        env = dict(os.environ)
        if job["res"] == "cpu":
            for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
                env[v] = str(job.get("threads", 1))
        else:
            env["CUDA_VISIBLE_DEVICES"] = str(gpu)
        log("worker %d ← %s（%s%s）" % (wid, job["name"], job["res"],
                                        "/gpu%d" % gpu if gpu is not None else ""))
        try:
            # `start_new_session=True`：每個工作自成一個 process group。
            # 為什麼必須這樣（2026-11-28 實測踩到）：帶輸出重導向的指令
            # （`python … > log 2>&1`）會讓 bash **留著**管重導向，所以這裡拿到的
            # pid 是 **bash** 而不是 python。對它送 SIGTERM 只殺掉 bash，
            # **python 變成孤兒繼續跑** —— 當時一個舊程式碼的孤兒寫出了結果檔、
            # 又和新執行的實例搶同一批下載檔，造成檔案截斷與 OOM。
            # 沒有重導向時 bash 會 exec 掉，pid 才是 python（所以現象時好時壞）。
            # 自成 group 之後，停止工作一律用 `kill --name`（killpg），不要 kill 單一 pid。
            pr = subprocess.Popen(["bash", "-c", cmd], cwd=BASE, env=env,
                                  stdout=subprocess.DEVNULL,
                                  stderr=subprocess.DEVNULL,
                                  start_new_session=True)
            json.dump({**job, "pid": pr.pid, "pgid": pr.pid, "gpu": gpu,
                       "worker": wid, "started": t0}, open(rf, "w"))
            rc = pr.wait()
        except Exception as e:
            rc = -1
            log("worker %d 啟動失敗：%s" % (wid, e))
        mins = (time.time() - t0) / 60
        # 坑 3：rc=0 不等於產出完整
        status = "ok"
        ok_codes = job.get("ok_codes") or [0]
        if rc in (143, 130, -15, -2):
            status = "stopped_by_signal"          # 坑 4：人為停止，不是崩潰
        elif rc not in ok_codes:
            status = "crashed"
        elif rc != 0:
            # 事先註冊的守門擋下 → 合法結果，不是崩潰（實測 q3_redundancy 被誤標）
            status = "gated_void"
        elif job.get("done_check"):
            dc = subprocess.run(["bash", "-c", job["done_check"]], cwd=BASE,
                                capture_output=True)
            if dc.returncode != 0:
                status = "rc0_but_incomplete"
        log("worker %d ✓ %s rc=%d status=%s（%.1f 分）"
            % (wid, job["name"], rc, status, mins))
        with Flock():
            with open(DONE, "a") as fh:
                fh.write(json.dumps({**job, "rc": rc, "status": status,
                                     "minutes": round(mins, 2),
                                     "gpu": gpu, "finished": time.time()},
                                    ensure_ascii=False) + "\n")
        release(job, gpu)
        if os.path.exists(rf):
            os.remove(rf)
        # 接力：記住這張卡，並開啟寬限期，讓下一個工作緊接著上
        last_gpu = gpu
        grace = GRACE_TRIES if gpu is not None else 0


def reap_orphans():
    """清掉上一次排程器死掉留下的孤兒狀態檔，並釋放它們佔住的 GPU 保留額。

    為什麼需要：排程器若被 session 結束連帶殺掉，`run/*.json` 會留著，
    而 `reserve/gpu*.json` 會讓那些顯存永遠算成被佔用 —— 下一次啟動就排不進工作。
    """
    n_run, n_res = 0, 0
    for j in live_jobs():
        if not j["_alive"]:
            try:
                os.remove(j["_file"])
                n_run += 1
            except Exception:
                pass
    live_ids = {j["id"] for j in live_jobs() if j["_alive"]}
    for fn in os.listdir(RES):
        if not fn.startswith("gpu"):
            continue
        try:
            jid = json.load(open(f"{RES}/{fn}")).get("job")
        except Exception:
            jid = None
        if jid not in live_ids:
            try:
                os.remove(f"{RES}/{fn}")
                n_res += 1
            except Exception:
                pass
    if n_run or n_res:
        log("清掉孤兒：%d 個狀態檔、%d 個 GPU 保留額" % (n_run, n_res))


def run(args):
    ensure()
    reap_orphans()
    # PID 檔：讓「排程器還活著嗎」是查得到的事實，而不是靠 pgrep 猜
    pool = getattr(args, "pool", "scheduler") or "scheduler"
    with open(f"{SD}/{pool}.pid", "w") as fh:
        fh.write(str(os.getpid()))
    if os.path.exists(STOP):
        print("哨兵 %s 還在 —— 刻意不自己移除（不要悄悄取消別人下的停）。\n"
              "確認要啟動就先 rm -f %s" % (STOP, STOP))
        return 1
    gpus = [int(x) for x in args.gpus.split(",") if x.strip() != ""]
    tier = [int(x) for x in getattr(args, "gpus_preferred", "").split(",")
            if x.strip() != ""]
    tier = [g for g in tier if g in gpus]     # 優先層必須是可用卡的子集
    log("排程器[%s]啟動：CPU 上限 %d 執行緒｜GPU %s（優先層 %s；"
        "使用率 > %d%% 視為他人佔用）｜%d 個 worker｜佇列 %d 項"
        % (pool, args.cpu_threads, gpus, tier or "無", args.gpu_max_util,
           args.workers, len(read_queue())))
    import threading
    ths = []
    for i in range(args.workers):
        t = threading.Thread(target=worker,
                             args=(i + 1, args.cpu_threads, gpus,
                                   args.idle_sleep, args.gpu_max_util,
                                   args.ram_margin, tuple(tier)),
                             daemon=False)
        t.start()
        ths.append(t)
        time.sleep(0.4)
    for t in ths:
        t.join()
    log("全部 worker 收工")
    return 0


def kill_job(args):
    """停掉一個執行中的工作 —— 殺整個 process group，不是單一 pid。

    直接 kill 排程器記錄的 pid 會在有輸出重導向時只殺到 bash 包裝，
    留下仍在寫檔的 python 孤兒（2026-11-28 實際造成結果檔被舊程式碼覆寫）。
    """
    import signal as _sig
    hit = 0
    for j in live_jobs():
        if args.name and j.get("name") != args.name:
            continue
        if not j["_alive"]:
            continue
        g = j.get("pgid") or j.get("pid")
        try:
            os.killpg(g, _sig.SIGTERM)
            print("已對 %s 的 process group %d 送 SIGTERM" % (j["name"], g))
            hit += 1
        except ProcessLookupError:
            print("%s 的 group %d 已不存在" % (j["name"], g))
        except PermissionError as e:
            print("%s 的 group %d 無法送訊號：%s" % (j["name"], g, e))
    if not hit:
        print("沒有符合且存活的工作：%s" % (args.name or "(全部)"))
        return 1
    print("注意：舊版排程器啟動的工作沒有自己的 group，"
          "這個指令對它們只會殺到 bash 包裝 —— 那些要手動確認子行程。")
    return 0


def status(args):
    ensure()
    # 可以有多個池（GPU 池與 CPU 池分開），每個池一個 PID 檔。
    # 為什麼分池：worker 是共用的執行緒池，10 個 GPU 工作會把 worker 佔滿，
    # 害 CPU 工作在 200 個執行緒全空的情況下乾等（2026-11-28 實際發生）。
    pids = sorted(f for f in os.listdir(SD) if f.endswith(".pid"))
    alive = False
    if not pids:
        print("=== 排程器：**未啟動**（無 PID 檔）===")
    for f in pids:
        nm = f[:-4]
        try:
            pid = int(open(f"{SD}/{f}").read().strip())
            os.kill(pid, 0)
            alive = True
            print("=== 池 %s：**存活**（PID %d）===" % (nm, pid))
        except Exception:
            print("=== 池 %s：**已死**（PID 檔還在，但行程不存在）===" % nm)
    if not alive:
        print("    啟動方式（必須 setsid 脫離 session，否則 session 結束會連帶殺掉）：")
        print("    setsid nohup env/tonsilmcl/bin/python -I scripts/260_scheduler.py run \\")
        print("      --cpu-threads 200 --gpus 3,4,5,6 --workers 10 >> results/sched/run.log 2>&1 &")
        print("    CPU 專用池（不吃 GPU 工作，避免 worker 被 GPU 工作佔滿）：")
        print("    setsid nohup env/tonsilmcl/bin/python -I scripts/260_scheduler.py run \\")
        print("      --pool cpu_pool --gpus '' --cpu-threads 200 --workers 6 \\")
        print("      >> results/sched/cpu_pool.log 2>&1 &")
    q = read_queue()
    lv = live_jobs()
    free = gpu_free()
    print("=== 佇列 %d 項 ===" % len(q))
    for j in sorted(q, key=lambda x: (-int(x.get("priority", 0)), x.get("added", 0))):
        print("  %-18s %-4s thr=%-4s vram=%-6s %s"
              % (j["name"], j["res"], j.get("threads"), j.get("vram"),
                 j["cmd"][:60]))
    print("\n=== 執行中 %d 項（依 PID 實查）===" % len(lv))
    for j in lv:
        print("  %-18s pid=%-8d %-4s gpu=%-4s %s  已跑 %.1f 分"
              % (j["name"], j["pid"], j["res"], j.get("gpu"),
                 "存活" if j["_alive"] else "**已死（孤兒狀態檔）**",
                 (time.time() - j["started"]) / 60))
    print("\n=== 資源 ===")
    print("  CPU 已保留 %d 執行緒" % cpu_reserved())
    mx, cur = cgroup_mem()
    if mx:
        print("  cgroup 記憶體：%d / %d MiB（餘裕 %d MiB）**真正的瓶頸在這裡，不是 free**"
              % (cur, mx, mx - cur))
    else:
        print("  cgroup 記憶體：讀不到上限")
    print("  GPU 可用顯存（已扣保留額，未套使用率門檻）: %s" % free)
    busy = gpu_free(25)
    blocked = [g for g, v in busy.items() if v == 0 and free.get(g, 0) > 1000]
    if blocked:
        print("  ⚠ 使用率過高、視為他人佔用而不排工作的卡: %s" % blocked)
    if os.path.exists(DONE):
        d = [json.loads(l) for l in open(DONE) if l.strip()]
        if d:
            from collections import Counter
            c = Counter(x.get("status") for x in d)
            print("\n=== 已完成 %d 項：%s ===" % (len(d), dict(c)))
            bad = [x for x in d if x.get("status") in ("crashed", "rc0_but_incomplete")]
            voids = [x for x in d if x.get("status") == "gated_void"]
            for x in voids[-4:]:
                print("  ⓘ %-18s rc=%-4s 事先註冊的守門擋下（合法結果）"
                      % (x["name"], x["rc"]))
            for x in bad[-6:]:
                print("  ⚠ %-18s rc=%-4s %s" % (x["name"], x["rc"], x["status"]))
    return 0


def stop(args):
    ensure()
    open(STOP, "w").close()
    print("已下停止哨兵 %s —— worker 完成當前工作後收工。" % STOP)
    print("重啟前務必 rm -f 它（本支刻意不自己移除）。")
    return 0


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run")
    r.add_argument("--cpu-threads", type=int, default=200)
    r.add_argument("--gpus", default="3,4,5,6")
    r.add_argument("--gpus-preferred", default="3,4,5,6",
                   help="優先使用的卡（負責人 2026-11-30：0–6 都可用，但 3–6 優先）。"
                        "同樣滿足資源條件時先用這一層，層內挑最空的")
    r.add_argument("--workers", type=int, default=10)
    r.add_argument("--pool", default="scheduler",
                   help="池名，決定 PID 檔名。要跑 CPU 專用池就給不同的名字並把 "
                        "--gpus 設成空字串；多個池共用同一個佇列與同一份資源帳，"
                        "由 flock 保證不會重複取走同一個工作。")
    r.add_argument("--idle-sleep", type=int, default=20)
    r.add_argument("--ram-margin", type=int, default=8192,
                   help="cgroup 記憶體的安全邊際（MiB），預設 8192。")
    r.add_argument("--gpu-max-util", type=int, default=25,
                   help="卡的使用率超過這個百分比就視為別人在用、不排工作進去。"
                        "共用機器的禮貌規則，預設 25。")
    r.set_defaults(fn=run)
    k = sub.add_parser("kill")
    k.add_argument("--name", required=True,
                   help="要停掉的工作名稱。殺整個 process group，不是單一 pid。")
    k.set_defaults(fn=kill_job)
    a = sub.add_parser("add")
    a.add_argument("--name", required=True)
    a.add_argument("--res", choices=["cpu", "gpu"], required=True)
    a.add_argument("--cmd", required=True)
    a.add_argument("--threads", type=int, default=8)
    a.add_argument("--ram", type=int, default=0,
                   help="這個工作的記憶體宣告（MiB）。cgroup 餘裕不足時"
                        "就不會被取走。0 = 不管（舊行為）。"
                        "實測值：Chai-1 約 10,000、單細胞下載分析約 12,000。")
    a.add_argument("--vram", type=int, default=0)
    a.add_argument("--done", default="")
    a.add_argument("--priority", type=int, default=0)
    a.add_argument("--ok-codes", default="0",
                   help="視為正常結束的 exit code，逗號分隔。"
                        "本專案的腳本在**事先註冊的守門擋下時**會以 rc=1 退出 —— "
                        "那是合法結果不是崩潰，所以這種工作要寫 --ok-codes 0,1。"
                        "假警報會訓練人忽略回報，等於把看守廢掉。")
    a.set_defaults(fn=add)
    s = sub.add_parser("status")
    s.set_defaults(fn=status)
    t = sub.add_parser("stop")
    t.set_defaults(fn=stop)
    args = ap.parse_args()
    return args.fn(args) or 0


if __name__ == "__main__":
    sys.exit(main())
