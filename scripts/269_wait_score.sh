#!/usr/bin/env bash
# 等 269 的 44 個複合體各自達到 20 個取樣，然後收分數並判定。
# **只在完整時才評分** —— 取樣不完整的複合體進了平均會安靜產生錯誤的 iptm_mean。
set -u
cd /raid/jupyter-alz.ee09/Tonsil_to_MCL
OUT=results/150_chai_mut
EXPECT=44; PER=20; MAX=180
say(){ echo "[269w] $(date +%H:%M:%S) $*"; }
done_n(){ ls -d "$OUT"/*__*/ 2>/dev/null | while read d; do
  c=$(ls "$d"/scores.model_idx_*.npz 2>/dev/null | wc -l)
  [ "$c" -ge "$PER" ] && echo x; done | wc -l; }
for i in $(seq 1 "$MAX"); do
  sleep 60
  n=$(done_n)
  run=$(pgrep -cf '269_redes''ign.py' 2>/dev/null || echo 0)
  if grep -qE 'CUDA out of memory|OutOfMemoryError|Traceback' results/269_run.log 2>/dev/null; then
    say "!!! 偵測到崩潰訊號，不評分 !!!"; grep -m5 -E 'CUDA out of memory|OutOfMemoryError|Traceback' results/269_run.log; say "REDESIGN_CRASH"; exit 2
  fi
  [ "$n" -ge "$EXPECT" ] && { say "全部完整 $n/$EXPECT → 評分"; break; }
  if [ "$run" -eq 0 ] && [ "$i" -gt 3 ]; then
    say "!!! 沒有執行中的行程但只完成 $n/$EXPECT → 不評分 !!!"; say "REDESIGN_INCOMPLETE"; exit 5
  fi
  [ $((i % 10)) -eq 1 ] && say "進度 $n/$EXPECT 完整｜行程 $run｜已等 $i 分"
done
say "收分數與判定"
env/protdes/bin/python -I scripts/269_redesign.py --score_only --targets MAFG,MAFK,FOSL1,FOS
say "REDESIGN_DONE"
