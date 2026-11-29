#!/usr/bin/env bash
# 等步驟 292 的 50 個分片都寫出結果，然後判定。
# 失敗路徑：沒有存活也沒有排隊的 mhc_* 工作卻未完成 → 不判定（沈默不等於成功）。
# 不用 pgrep -f（會匹配迴圈自己）；存活判定一律 kill -0。
set -u
cd /raid/jupyter-alz.ee09/Tonsil_to_MCL
W=/var/tmp/mhcii_292/out
# 期望分片數**從 plan.json 算出**，不要寫死 —— 寫死 50 之後 p2144 改成 27 片就不一致了。
EXPECT=$(python3 -c "import json;p=json.load(open('/var/tmp/mhcii_292/in/plan.json'));print(sum(len(v) for v in p['chunks'].values()))")
MAX=360
say(){ echo "[293] $(date +%H:%M:%S) $*"; }
done_n(){ ls "$W"/*_byallele.csv 2>/dev/null | wc -l; }
alive(){ local n=0 p f
  for f in results/sched/run/*.json; do
    [ -f "$f" ] || continue
    # **只比對分片工作**。放寬成 "mhc" 會匹配到看守自己（mhc_score），
    # 那樣 alive() 永遠 ≥ 1，失敗路徑就永遠不會觸發 —— 又是一個不可能失敗的守門。
    grep -qE '"name": "(mhc_p300_|mhc2_)' "$f" || continue
    p=$(python3 -c "import json;print(json.load(open('$f'))['pid'])" 2>/dev/null) || continue
    kill -0 "$p" 2>/dev/null && n=$((n+1))
  done; echo $n; }
queued(){ grep -cE '"name": "(mhc_p300_|mhc2_)' results/sched/queue.jsonl 2>/dev/null || echo 0; }
for i in $(seq 1 "$MAX"); do
  sleep 60
  n=$(done_n); a=$(alive); q=$(queued)
  [ "$n" -ge "$EXPECT" ] && { say "全部完成 $n/$EXPECT → 判定"; break; }
  if [ "$a" -eq 0 ] && [ "$q" -eq 0 ] && [ "$i" -gt 3 ]; then
    say "!!! 沒有存活也沒有排隊的 mhc_* 工作，但只完成 $n/$EXPECT → 不判定 !!!"
    say "MHCII_INCOMPLETE"; exit 5
  fi
  [ $((i % 10)) -eq 1 ] && say "進度 $n/$EXPECT 分片｜存活 $a｜排隊 $q｜已等 $i 分"
done
say "跑步驟 292 判定"
env/tonsilmcl/bin/python -I scripts/292_mhcii.py --score_only
say "MHCII_DONE"
