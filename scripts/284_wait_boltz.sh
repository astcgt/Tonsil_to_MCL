#!/usr/bin/env bash
# 等 Boltz 的 44 個複合體各自達到 10 個取樣，然後跑步驟 283 的判定。
# 失敗路徑：沒有存活的 bz_* 工作卻未完成 → 不判定（沈默不等於成功）。
set -u
cd /raid/jupyter-alz.ee09/Tonsil_to_MCL
PER=10; EXPECT=44; MAX=300
say(){ echo "[284] $(date +%H:%M:%S) $*"; }
TGT="MAFG MAFK MAFF BACH1 NFE2L2 JUN JUNB JUND FOS FOSL1 FOSL2"
BND="M_R70A D1_best CTRLPOS_NRF2 CTRLNEG_scram"
done_n(){ local n=0 t b c
  for t in $TGT; do for b in $BND; do
    c=$(ls results/283_boltz/$t/boltz_results_inputs/predictions/${t}__${b}/*.cif 2>/dev/null | wc -l)
    [ "$c" -ge "$PER" ] && n=$((n+1))
  done; done; echo $n; }
alive_bz(){ local n=0 p f
  for f in results/sched/run/*.json; do
    [ -f "$f" ] || continue
    grep -q '"name": "bz_[A-Z]' "$f" || continue
    p=$(python3 -c "import json;print(json.load(open('$f'))['pid'])" 2>/dev/null) || continue
    kill -0 "$p" 2>/dev/null && n=$((n+1))
  done; echo $n; }
for i in $(seq 1 "$MAX"); do
  sleep 60
  n=$(done_n); a=$(alive_bz)
  [ "$n" -ge "$EXPECT" ] && { say "全部完整 $n/$EXPECT → 判定"; break; }
  if [ "$a" -eq 0 ] && [ "$i" -gt 3 ]; then
    say "!!! 沒有存活的 bz_* 工作但只完成 $n/$EXPECT → 不判定 !!!"
    say "BOLTZ_INCOMPLETE"; exit 5
  fi
  [ $((i % 10)) -eq 1 ] && say "進度 $n/$EXPECT 完整｜存活 bz 工作 $a｜已等 $i 分"
done
say "跑步驟 283 判定"
env/tonsilmcl/bin/python -I scripts/283_crossmodel.py --score_only
say "BOLTZ_DONE"
