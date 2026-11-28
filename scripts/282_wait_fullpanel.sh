#!/usr/bin/env bash
# 等完整檢定盤的 63 個新複合體各自達到 20 個取樣，然後跑步驟 281 的判定。
# 失敗路徑：沒有執行中的 fp_* 工作卻未完成 → 不判定（沈默不等於成功）。
# 不用 pgrep -f（會匹配迴圈自己）；存活判定一律 kill -0。
set -u
cd /raid/jupyter-alz.ee09/Tonsil_to_MCL
OUT=results/150_chai_mut
PER=20; EXPECT=99; MAX=240
say(){ echo "[282] $(date +%H:%M:%S) $*"; }
TGT="MAFG MAFK MAFF BACH1 NFE2L2 JUN JUNB JUND FOS FOSL1 FOSL2"
BND="M_R70A M_E67A M_RRRtoAAA M_allArgA M_RRRtoEEE M_R70A_E67A D1_best CTRLPOS_NRF2 CTRLNEG_scram"
done_n(){ local n=0 t b c
  for t in $TGT; do for b in $BND; do
    c=$(ls "$OUT/${t}__${b}"/scores.model_idx_*.npz 2>/dev/null | wc -l)
    [ "$c" -ge "$PER" ] && n=$((n+1))
  done; done; echo $n; }
alive_fp(){ local n=0 p f
  for f in results/sched/run/*.json; do
    [ -f "$f" ] || continue
    grep -q '"name": "fp_' "$f" || continue
    p=$(python3 -c "import json;print(json.load(open('$f'))['pid'])" 2>/dev/null) || continue
    kill -0 "$p" 2>/dev/null && n=$((n+1))
  done; echo $n; }
for i in $(seq 1 "$MAX"); do
  sleep 60
  n=$(done_n); a=$(alive_fp)
  [ "$n" -ge "$EXPECT" ] && { say "全部完整 $n/$EXPECT → 判定"; break; }
  if [ "$a" -eq 0 ] && [ "$i" -gt 3 ]; then
    say "!!! 沒有存活的 fp_* 工作但只完成 $n/$EXPECT → 不判定 !!!"
    say "FULLPANEL_INCOMPLETE"; exit 5
  fi
  [ $((i % 10)) -eq 1 ] && say "進度 $n/$EXPECT 完整｜存活 fp 工作 $a｜已等 $i 分"
done
say "跑步驟 281 判定"
env/protdes/bin/python -I scripts/281_fullpanel.py
say "FULLPANEL_DONE"
