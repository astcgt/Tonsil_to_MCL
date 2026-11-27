#!/usr/bin/env bash
# 步驟 241：看守 _n40 特異性盤的 GPU 工作。
#
# 兩個觸發條件，缺一不可：
#   A) 崩潰訊號出現  —— rc=非0 / Traceback / CUDA out of memory 等
#   B) 空轉但沒產出  —— 佇列 0、沒有 chai 行程、完成數 < 預期，且持續超過 IDLE_LIMIT 分鐘
#
# **為什麼 B 和 A 一樣重要**：只盯「成功標記」的看守，在工作崩潰時會完全不出聲 ——
# 沈默不等於成功。本專案已經踩過這個坑，所以 A 與 B 兩條都要。
#
# 另外兩個本專案踩過的坑，這裡都避開了：
#   1. `pgrep -f` 會匹配到迴圈自己 → 樣式字串刻意切開寫。
#   2. 日誌裡本來就有舊的 rc= 行 → 啟動時記下基準行數，只掃新增的部分。
set -u
cd /raid/jupyter-alz.ee09/Tonsil_to_MCL

LOG="${1:-logs/199_pack_20261128_0320.log}"
EXPECT="${2:-32}"           # 8 個 target × 4 個 binder
PER_COMPLEX="${5:-40}"      # 每個複合體應有的 scores.model_idx_*.npz 個數（= --samples）
IDLE_LIMIT="${3:-15}"       # 分鐘
MAX_MIN="${4:-300}"
OUTDIR="${6:-results/150_chai_n20}"   # 輸出目錄要可傳入：改取樣數就會換 tag，
                                      # 寫死會讓看守盯著空目錄然後誤報停滯
Q=results/DAEMON_queue.txt
ST=results/DAEMON_status.txt

# rc=143（SIGTERM）與 rc=130（SIGINT）代表**有人刻意停掉**，不是崩潰。
# 第一版用 rc=[1-9] 一網打盡，結果把我自己下的 kill 當崩潰回報（實測 04:10:16）。
# 假警報會訓練人忽略看守，等於把看守廢掉，所以兩者分開。
CRASH='Traceback|CUDA out of memory|OutOfMemoryError|torch\.cuda\.OutOfMemoryError|RuntimeError'
RC_BAD='rc=([1-9][0-9]?|1[0-2][0-9]|1[3-9][1-9]|[2-9][0-9][0-9])\b'
RC_SIGNAL='rc=(143|130)\b'

base_log=$(wc -l < "$LOG" 2>/dev/null || echo 0)
base_st=$(wc -l < "$ST" 2>/dev/null || echo 0)
say() { echo "[241] $(date +%H:%M:%S) $*"; }
say "開始看守：log=$LOG（基準 $base_log 行）、輸出目錄 $OUTDIR"
say "預期 $EXPECT 個複合體 × 每個 $PER_COMPLEX 個取樣｜空轉上限 $IDLE_LIMIT 分｜總上限 $MAX_MIN 分"

# 完成 = 該複合體有 PER_COMPLEX 個 score 檔。
# **不可以只看 scores.model_idx_0.npz 存在** —— 實測它在 CPU 尾段最前面就出現，
# 距真正完成還有 7 分鐘以上（跑完的有 40 個檔，正在寫的只有 32–34 個）。
# 用它當成功標記會提前宣告完成，而 --score_only 合併會把取樣不完整的複合體算進平均，
# 安靜地產生錯誤的 iptm_mean —— 這是「錯的成功標記」比「沒有標記」更危險的例子。
done_count() { ls -d "$OUTDIR"/*__*/ 2>/dev/null | while read d; do
    c=$(ls "$d"/scores.model_idx_*.npz 2>/dev/null | wc -l)
    [ "$c" -ge "$PER_COMPLEX" ] && echo x; done | wc -l; }
partial_count() { ls -d "$OUTDIR"/*__*/ 2>/dev/null | while read d; do
    c=$(ls "$d"/scores.model_idx_*.npz 2>/dev/null | wc -l)
    [ "$c" -gt 0 ] && [ "$c" -lt "$PER_COMPLEX" ] && echo x; done | wc -l; }

# pgrep 樣式切開，避免匹配到這支腳本自己
chai_running() { pgrep -cf '150_chai_spec''ificity.py' 2>/dev/null || echo 0; }

idle_min=0
for i in $(seq 1 "$MAX_MIN"); do
  sleep 60

  # ---------- A) 崩潰訊號 ----------
  newlog=$(tail -n +$((base_log + 1)) "$LOG" 2>/dev/null | grep -E "$CRASH" | head -12)
  newst=$(tail -n +$((base_st + 1)) "$ST" 2>/dev/null \
            | grep -E "$RC_BAD" | grep -vE "$RC_SIGNAL" | head -8)
  sigst=$(tail -n +$((base_st + 1)) "$ST" 2>/dev/null | grep -cE "$RC_SIGNAL")
  if [ "${sigst:-0}" -gt 0 ]; then
    say "注意：日誌裡有 $sigst 筆 rc=143/130（被人為停掉，非崩潰）—— 記錄但不當崩潰回報"
  fi
  if [ -n "$newlog" ] || [ -n "$newst" ]; then
    say "!!! 崩潰訊號 !!!"
    [ -n "$newst" ] && { say "--- DAEMON_status 的非零 rc ---"; echo "$newst"; }
    [ -n "$newlog" ] && { say "--- 守衛日誌的錯誤 ---"; echo "$newlog"; }
    say "完成 $(done_count)/$EXPECT｜佇列 $(wc -l < "$Q" 2>/dev/null)｜chai 行程 $(chai_running)"
    say "N40_CRASH"
    exit 2
  fi

  q=$(wc -l < "$Q" 2>/dev/null || echo 0)
  run=$(chai_running)
  dn=$(done_count)

  # ---------- 完成 ----------
  if [ "$dn" -ge "$EXPECT" ]; then
    say "全部完成：$dn/$EXPECT 個複合體"
    say "N40_COMPLETE"
    exit 0
  fi

  # ---------- B') 行程全沒了 → 無論完成數多少都回報 ----------
  if [ "$q" -eq 0 ] && [ "$run" -eq 0 ] && [ "$dn" -lt "$EXPECT" ]; then
    idle_min=$((idle_min + 1))
    if [ "$idle_min" -ge 3 ]; then
      say "!!! 所有 chai 行程都結束了，但只有 $dn/$EXPECT 個複合體達到 $PER_COMPLEX 個取樣 !!!"
      say "另有 $(partial_count) 個複合體取樣不完整 —— 這些不可以算進平均。"
      say "--- 守衛日誌最後 20 行 ---"; tail -20 "$LOG"
      say "N40_INCOMPLETE"
      exit 5
    fi
  fi

  # ---------- B) 空轉但沒產出 ----------
  if [ "$q" -eq 0 ] && [ "$run" -eq 0 ]; then
    idle_min=$((idle_min + 1))
    if [ "$idle_min" -ge "$IDLE_LIMIT" ]; then
      say "!!! 佇列已空、沒有 chai 行程，但只完成 $dn/$EXPECT —— 空轉 $idle_min 分 !!!"
      say "沈默不等於成功：工作可能根本沒被取走，或取走後安靜地死了。"
      say "--- 守衛日誌最後 15 行 ---"; tail -15 "$LOG"
      say "N40_STALLED"
      exit 3
    fi
  else
    idle_min=0
  fi

  [ $((i % 10)) -eq 1 ] && say "進度 $dn/$EXPECT 完整（另 $(partial_count) 個在寫）｜佇列 $q｜chai 行程 $run｜已看守 $i 分"
done

say "達到時間上限 $MAX_MIN 分，完成 $(done_count)/$EXPECT"
say "N40_TIMEOUT"
exit 4
