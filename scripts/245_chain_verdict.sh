#!/usr/bin/env bash
# 步驟 245：等 _n20 跑完 → 合併 → 直接判定。一條鏈，不需要人介入。
#
# 為什麼要鏈起來而不是等人來按下一步：GPU 結果放著不處理沒有意義，
# 而「等完成」與「合併＋判定」之間是機械性的，沒有需要判斷的地方。
# 但**合併與判定只在看守回報「完整完成」時才執行** ——
# 如果是崩潰、停滯或完成數不足，就**不合併**，因為取樣不完整的複合體
# 一旦進了平均就會安靜地產生錯誤的 iptm_mean（見 241 的註解）。
set -u
cd /raid/jupyter-alz.ee09/Tonsil_to_MCL

LOG="${1:-logs/199_pack_20261128_0320.log}"
EXPECT="${2:-44}"
PER="${3:-20}"
OUTDIR="${4:-results/150_chai_n20}"
ALL_TARGETS="MAFG,MAFF,MAFK,BACH1,NFE2L2,JUN,JUNB,JUND,FOS,FOSL1,FOSL2"

say() { echo "[245] $(date +%H:%M:%S) $*"; }

say "等 $OUTDIR 的 $EXPECT 個複合體各自達到 $PER 個取樣…"
bash scripts/241_watch_n40.sh "$LOG" "$EXPECT" 15 240 "$PER" "$OUTDIR"
rc=$?
say "看守退出 rc=$rc"

if [ "$rc" -ne 0 ]; then
  say "**不合併、不判定** —— 看守不是『完整完成』（rc=$rc）。"
  say "  rc=2 崩潰｜rc=3 停滯｜rc=4 逾時｜rc=5 行程結束但完成數不足"
  say "取樣不完整的複合體進了平均會安靜產生錯誤的 iptm_mean，所以這裡刻意停住。"
  say "CHAIN_ABORTED"
  exit "$rc"
fi

say "完整完成 → 合併全部 11 個 target（--score_only，不重算）"
env/protdes/bin/python -I scripts/150_chai_specificity.py \
    --gpu 3 --samples "$PER" --tag "_n${PER}" \
    --targets "$ALL_TARGETS" --score_only 2>&1 | tail -20
mrc=$?
if [ "$mrc" -ne 0 ]; then
  say "合併失敗 rc=$mrc → 不判定"
  say "CHAIN_MERGE_FAILED"
  exit 6
fi

say "合併完成 → 依 240_PREREGISTRATION.md 判定"
env/tonsilmcl/bin/python -I scripts/244_spec_verdict.py
vrc=$?
say "判定腳本 rc=$vrc"
say "CHAIN_DONE"
exit "$vrc"
