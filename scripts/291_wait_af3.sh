#!/usr/bin/env bash
# 等步驟 290 的 44 格各自達到 20 個取樣，然後判定。
# 失敗路徑：沒有存活的 af3_* 工作卻未完成 → 不判定（沈默不等於成功）。
# 不用 pgrep -f（會匹配迴圈自己）；存活判定一律 kill -0。
set -u
cd /raid/jupyter-alz.ee09/Tonsil_to_MCL
OUT=/var/tmp/af3_290/out
PER=20; EXPECT=44; MAX=360
say(){ echo "[291] $(date +%H:%M:%S) $*"; }
TGT="MAFG MAFK MAFF BACH1 NFE2L2 JUN JUNB JUND FOS FOSL1 FOSL2"
BND="M_R70A D1_best CTRLPOS_NRF2 CTRLNEG_scram"
done_n(){ local n=0 t b c
  for t in $TGT; do for b in $BND; do
    c=$(find "$OUT/${t}__${b}" -path '*seed-*_sample-*' \
          -name '*_summary_confidences.json' 2>/dev/null | wc -l)
    [ "$c" -ge "$PER" ] && n=$((n+1))
  done; done; echo $n; }
alive(){ local n=0 p f
  for f in results/sched/run/*.json; do
    [ -f "$f" ] || continue
    grep -q '"name": "af3_[A-Z]' "$f" || continue
    p=$(python3 -c "import json;print(json.load(open('$f'))['pid'])" 2>/dev/null) || continue
    kill -0 "$p" 2>/dev/null && n=$((n+1))
  done; echo $n; }
queued(){ grep -c '"name": "af3_[A-Z]' results/sched/queue.jsonl 2>/dev/null || echo 0; }
for i in $(seq 1 "$MAX"); do
  sleep 60
  n=$(done_n); a=$(alive); q=$(queued)
  [ "$n" -ge "$EXPECT" ] && { say "全部完整 $n/$EXPECT → 判定"; break; }
  if [ "$a" -eq 0 ] && [ "$q" -eq 0 ] && [ "$i" -gt 3 ]; then
    say "!!! 沒有存活也沒有排隊的 af3_* 工作，但只完成 $n/$EXPECT → 不判定 !!!"
    say "AF3_INCOMPLETE"; exit 5
  fi
  [ $((i % 10)) -eq 1 ] && say "進度 $n/$EXPECT 完整｜存活 $a｜排隊 $q｜已等 $i 分"
done
say "跑步驟 290 判定"
env/tonsilmcl/bin/python -I scripts/290_af3.py --score_only
say "AF3_DONE"
