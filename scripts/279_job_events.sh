#!/bin/bash
# 步驟 279：排程事件流 —— 每個工作終止就吐一行，供自動喚醒下一步分析。
#
# 設計理由（CLAUDE.md 第 4 節：沈默不等於成功）：
#   **吐出每一種終止狀態**，不只成功。只報成功的看守遇到 crash／OOM／人為停止
#   會完全不出聲，而「沒出聲」和「還在跑」長得一模一樣。
# 不用 pgrep -f（會匹配迴圈自己）；存活判定一律 kill -0。
set -u
cd /raid/jupyter-alz.ee09/Tonsil_to_MCL
DONE=results/sched/done.jsonl
BASE_N=$(wc -l < "$DONE" 2>/dev/null || echo 0)
ONLY="${1:-}"          # 可選：只盯名稱前綴
echo "EVENTS_ARMED 起點 $BASE_N 行｜過濾='${ONLY:-全部}'"

alive_n(){ local n=0 p f
  for f in results/sched/run/*.json; do
    [ -f "$f" ] || continue
    p=$(python3 -c "import json;print(json.load(open('$f'))['pid'])" 2>/dev/null) || continue
    kill -0 "$p" 2>/dev/null && n=$((n+1))
  done; echo $n; }

LAST_IDLE=0
while true; do
  N=$(wc -l < "$DONE" 2>/dev/null || echo 0)
  if [ "$N" -gt "$BASE_N" ]; then
    tail -n +$((BASE_N+1)) "$DONE" | python3 -c "
import json,sys,os
only=os.environ.get('ONLY','')
for ln in sys.stdin:
    ln=ln.strip()
    if not ln: continue
    try: d=json.loads(ln)
    except Exception: continue
    if only and not d.get('name','').startswith(only): continue
    print('JOB_END %-20s status=%-18s rc=%-5s %.1f 分'%(
        d.get('name'),d.get('status'),d.get('rc'),d.get('minutes',0)),flush=True)
" ONLY="$ONLY"
    BASE_N=$N
  fi
  Q=$(wc -l < results/sched/queue.jsonl 2>/dev/null || echo 0)
  A=$(alive_n)
  if [ "$Q" -eq 0 ] && [ "$A" -eq 0 ]; then
    if [ "$LAST_IDLE" -eq 0 ]; then
      echo "ALL_IDLE 佇列 0、無存活工作 —— 該排下一批"
      LAST_IDLE=1
    fi
  else
    LAST_IDLE=0
  fi
  sleep 20
done
