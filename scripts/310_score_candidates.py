#!/usr/bin/env python
"""步驟 310：用**已校準**的無模型耦合能尺，量我們自己的候選。

規則來自 `results/310_PREREGISTRATION.md`（commit `c5cb5ee`，2026-11-30 11:10 —
**寫在算任何候選分數之前**）。計分器**不重寫**：直接匯入 `scripts/309_coupling_benchmark.py`
的函式（`best_frame`／`positions`／`score_pair`／`ddg`／`ge`），所以參數逐字相同。
那把尺在 602 組實測配對上的區辨力是 **AUC 0.807 [0.773, 0.840]**（步驟 309）。

**零 GPU、零新運算**：只讀既有 fasta（`results/150_chai_*`）與既有 UniProt JSON。

實作時補上的三項操作化（預先註冊沒寫到這一層，**在算任何分數之前就寫定**，
並在輸出裡以 `added_at_implementation` 標明）：
  A. **定框層位診斷**：每條候選的突變位置落在七肽的哪一位（a／d／e／g／其他），
     以及計分器實際讀到的是哪些位置。預先註冊假定「換了殘基分數就會動」，
     而這件事必須查，不能假定。
  B. **軸向位移敏感度**：`score_pair` 把兩條鏈的 a 位**按序號配對**（第 i 個對第 i 個）。
     90 殘基的設計序列對 40 殘基的視窗，這個配對等於選了一個特定的軸向框。
     所以把所有可能的位移都算一遍，報全距。
  C. **層位對照（針對步驟 300）**：步驟 300 用同一張表挑設計位置，但它的配對來自
     `299_partner_table.csv` 的接觸面。查那些面在標的自己的定框裡是哪一位 ——
     a–a′ 的量測基礎只涵蓋 a 位。

用法：env/protdes/bin/python -I scripts/310_score_candidates.py
"""
# preflight-env: env/protdes
import argparse
import importlib.util as _u
import json
import os
import sys

import numpy as np
import pandas as pd

BASE = "/raid/jupyter-alz.ee09/Tonsil_to_MCL"
RES = f"{BASE}/results"

SMAF = ["MAFG", "MAFK", "MAFF"]
AP1 = ["JUN", "JUNB", "JUND", "FOS", "FOSL1", "FOSL2"]
OTHER = ["BACH1", "NFE2L2"]
TARGETS = SMAF + AP1 + OTHER

D1_LEN = 90
NAT_LEN = 108
CORE = [15, 22, 29, 36, 43, 50]     # 步驟 299 由兩個模型的接觸矩陣量出
NSHUF = 100
NULL_SD_FLOOR = 1e-9          # 虛無 sd 的容差；見 G2（浮點殘渣不算變異）
SHUF_SEED = 0

# V4／V7 的尺度參照：步驟 309 實測「會結合」平均 −1.00、「不結合」+1.74
V7_BINDERS_MEAN = -0.9964864864864866
V7_NONBINDERS_MEAN = 1.73621103117506
V7_SCALE = V7_NONBINDERS_MEAN - V7_BINDERS_MEAN       # 2.7327
V7_MIN = 0.27                                          # 預先註冊寫死的 10% 門檻

REDESIGN = f"{RES}/150_chai_redesign"
MUT = f"{RES}/150_chai_mut"

# 預先註冊列出的候選（**逐條照抄**，不多不少）
CAND_SRC = {
    "D1_best": REDESIGN,
    "M_R70A": MUT,
    "M_R70A_E67A": MUT, "M_E67A": MUT, "M_allArgA": MUT,
    "M_RRRtoAAA": MUT, "M_RRRtoEEE": MUT,
    "R1_M29N": REDESIGN, "R2_A50N": REDESIGN, "R3_M29N_A50N": REDESIGN,
    "R4_M29N_A50N_L36V": REDESIGN, "R5_M29N_A50N_L36V_L43N": REDESIGN,
    "R6_L15N": REDESIGN, "R7_Q44E": REDESIGN, "R8_M29N_A50N_Q44E": REDESIGN,
    "S1_M29I": REDESIGN, "S2_M29V": REDESIGN,
}
REF = "D1_best"
NAT = "CTRLPOS_NRF2"        # G4 的已知答案對照（天然 NRF2 片段）
NEG = "CTRLNEG_scram"       # 參照（非閘門）
EXTRA_SRC = {NAT: REDESIGN, NEG: REDESIGN}


def log(*a):
    print("[310]", *a, flush=True)


def _load(name, path):
    s = _u.spec_from_file_location(name, path)
    m = _u.module_from_spec(s)
    m.__dict__["__name__"] = name
    s.loader.exec_module(m)
    return m


M309 = _load("_m309", f"{BASE}/scripts/309_coupling_benchmark.py")
M307 = M309._m307
M300 = M309._m300
best_frame, positions, score_pair = M309.best_frame, M309.positions, M309.score_pair
ddg, ge = M309.ddg, M309.ge


# --------------------------------------------------------------------------
# 序列：唯讀既有 fasta，並跨 11 個標的交叉確認同一條 binder 逐字相同
# --------------------------------------------------------------------------
def read_chai_fasta(d, target, binder):
    p = f"{d}/{target}__{binder}.fasta"
    if not os.path.exists(p):
        return None
    chains, cur = [], None
    for line in open(p).read().splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            cur = []
            chains.append(cur)
        else:
            if cur is None:
                raise SystemExit(f"[310] fasta 格式異常：{p}")
            cur.append(line)
    if len(chains) != 2:
        raise SystemExit(f"[310] {p} 應有兩條鏈，實際 {len(chains)}")
    return "".join(chains[0]), "".join(chains[1])


def binder_seq(name, d):
    """跨所有存在的標的 fasta 交叉驗證，不一致就停（269 整批作廢換來的規則）。"""
    seqs, seen = {}, []
    for t in TARGETS:
        r = read_chai_fasta(d, t, name)
        if r is None:
            continue
        seen.append(t)
        seqs.setdefault(r[1], []).append(t)
    if not seen:
        raise SystemExit(f"[310] 找不到任何 {name} 的既有 fasta（{d}）→ 不跑")
    if len(seqs) != 1:
        raise SystemExit(f"[310] {name} 的 binder 鏈在不同 fasta 間不一致："
                         f"{[(len(k), v) for k, v in seqs.items()]} → 不跑")
    return list(seqs)[0], seen


def layer_of(pos1, frame):
    """1-based 位置在七肽中的位（a/b/c/d/e/f/g）。"""
    return "abcdefg"[(pos1 - 1 - frame) % 7]


def mutations_vs_ref(ref, seq):
    return [(i + 1, ref[i], seq[i]) for i in range(len(ref)) if ref[i] != seq[i]]


# --------------------------------------------------------------------------
# 計分（主要統計量：與步驟 309 逐字相同的 score_pair，with_ge=False）
# --------------------------------------------------------------------------
def score_vs_targets(seq, frame, win, frames, with_ge=False):
    out = {}
    for t in TARGETS:
        sc, k = score_pair(seq, frame, win[t], frames[t], with_ge=with_ge)
        out[t] = (float(sc), int(k))
    return out


def sel_from(scores):
    ap = float(np.mean([scores[t][0] for t in AP1]))
    sm = float(np.mean([scores[t][0] for t in SMAF]))
    return ap - sm, ap, sm


def score_pair_offset(s1, f1, s2, f2, off):
    """B：把 s1 的 a 位整體位移 off 個七肽再配對。off=0 等於 309 的做法。"""
    a1, a2 = positions(s1, f1, "a"), positions(s2, f2, "a")
    tot, k = 0.0, 0
    for i in range(len(a2)):
        j = i + off
        if j < 0 or j >= len(a1):
            continue
        v = ddg(s1[a1[j]], s2[a2[i]])
        if v is not None:
            tot += v
            k += 1
    return tot, k


def _c_layer_check(out, pt_path, fr_ref, frames, win, M307):
    """C：步驟 300 的層位對照。a–a′ 的量測基礎只涵蓋 a 位，查接觸面實際是哪一位。"""
    pt = pd.read_csv(pt_path)
    rows = []
    span0 = {t: int(M307.zipper_window(t)[1].split(":")[1].split("-")[0])
             for t in TARGETS}
    for _, r in pt.iterrows():
        p = int(r["pos"])
        bl = layer_of(p, fr_ref)
        for t in TARGETS:
            col = f"{t}_face"
            if col not in pt.columns or not isinstance(r[col], str):
                continue
            num = "".join(ch for ch in r[col] if ch.isdigit())
            if not num:
                continue
            idx = int(num) - span0[t]          # 0-based index inside the window
            if idx < 0 or idx >= len(win[t]):
                continue
            rows.append({"binder_pos": p, "binder_layer": bl, "target": t,
                         "face": r[col], "target_layer": layer_of(idx + 1, frames[t]),
                         "p": float(r[f"{t}_p"])})
    fl = pd.DataFrame(rows)
    core_faces = fl[fl.binder_pos.isin(CORE)] if len(fl) else fl
    out["C_step300_layer_check"] = {
        "added_at_implementation": True,
        "why": ("步驟 300 用同一張 a–a′ 表挑設計位置，配對取自 299 的接觸面。"
                "a–a′ 的量測基礎只涵蓋 a 位 —— 所以要查那些面實際上是哪一位。"),
        "n_face_pairs": int(len(fl)),
        "n_faces_outside_window": int(
            sum(1 for _, r in pt.iterrows() for t in TARGETS
                if isinstance(r.get(f"{t}_face"), str)) - len(fl)),
        "core_positions_binder_layer": sorted(set(core_faces.binder_layer))
        if len(core_faces) else [],
        "core_faces_target_layer_counts":
            core_faces.target_layer.value_counts().to_dict() if len(core_faces) else {},
        "all_faces_target_layer_counts":
            fl.target_layer.value_counts().to_dict() if len(fl) else {},
        "a_to_a_prime_fraction_at_core": float(
            ((core_faces.binder_layer == "a") & (core_faces.target_layer == "a")).mean())
        if len(core_faces) else float("nan"),
    }
    c = out["C_step300_layer_check"]
    log("C 步驟 300 的核心位置在 binder 定框裡是 %s 位；接觸面在標的定框裡的分佈 "
        "%s；真正是 a–a′ 的比例 %.1f%%"
        % (c["core_positions_binder_layer"], c["core_faces_target_layer_counts"],
           100 * c["a_to_a_prime_fraction_at_core"]))


def main():
    ap_ = argparse.ArgumentParser()
    ap_.add_argument("--outstem", default=f"{RES}/310_candidate_scores")
    a_ = ap_.parse_args()

    out = {
        "prereg": "results/310_PREREGISTRATION.md",
        "prereg_commit": "c5cb5ee",
        "scorer": ("步驟 309 的函式，逐字匯入（Vinson 2006 BBA Table 1 的 a–a′ "
                   "耦合能，兩方向平均，7 框法定框）"),
        "scorer_calibration": {"source": "步驟 309", "auc": 0.8074340527577938,
                               "ci95": [0.7728073711271879, 0.8401191583029338],
                               "n_measured_pairs": 602},
        "zero_gpu": True, "zero_new_compute": True,
        "added_at_implementation": [
            "A 定框層位診斷（突變位置落在七肽哪一位、計分器實際讀到哪些位置）",
            "B 軸向位移敏感度（score_pair 的按序號配對等於固定一個軸向框）",
            "C 步驟 300 的層位對照（接觸面在標的定框裡是哪一位）",
        ],
    }

    def write(rc):
        json.dump(out, open(f"{a_.outstem}.json", "w"), indent=2,
                  ensure_ascii=False)
        return rc

    # ---------------- 標的視窗與定框（與 307／309 同一條規則） -------------
    win, frames = {}, {}
    for t in TARGETS:
        w, why = M307.zipper_window(t)
        if not w:
            out["verdict"] = {"call": "VOID_target_window_missing",
                              "reason": f"{t}：{why}"}
            log("*** 判定：VOID_target_window_missing（%s） ***" % t)
            return write(1)
        win[t], frames[t] = w, best_frame(w)[0]
    out["targets"] = {t: {"window": win[t], "frame": frames[t],
                          "n_a_positions": len(positions(win[t], frames[t], "a"))}
                      for t in TARGETS}
    log("11 個標的視窗取到，a 位個數 %s"
        % sorted({len(positions(win[t], frames[t], 'a')) for t in TARGETS}))

    # ---------------- 候選序列 ----------------
    seqs, src_seen = {}, {}
    for name, d in list(CAND_SRC.items()) + list(EXTRA_SRC.items()):
        s, seen = binder_seq(name, d)
        seqs[name], src_seen[name] = s, {"dir": os.path.basename(d),
                                         "n_fasta_cross_checked": len(seen)}
    out["sequence_sources"] = src_seen
    out["n_candidates_scored"] = len(CAND_SRC)
    out["prereg_said_16"] = {
        "listed_in_prereg": len(CAND_SRC),
        "note": ("預先註冊的文字列出 D1_best ＋ M_R70A ＋ 295 的五個 ＋ 301 的八個 "
                 "＋ 兩個靈敏度對照 = **17** 條，但摘要句寫「合計 16 條」。"
                 "**算術筆誤，照清單跑 17 條**，差異記在這裡而不是悄悄對齊。"),
    }
    log("候選 %d 條（預先註冊摘要句寫 16，清單實際列 17 —— 照清單跑）"
        % len(CAND_SRC))

    # ---------------- G1：長度、定框、與結構證據一致 ----------------
    bad_len = {n: len(seqs[n]) for n in CAND_SRC if len(seqs[n]) != D1_LEN}
    fr = {n: best_frame(seqs[n])[0] for n in list(CAND_SRC) + [NAT, NEG]}
    core_layer = {p: layer_of(p, fr[REF]) for p in CORE}
    core_ok = all(v in ("a", "d") for v in core_layer.values())
    out["G1_sequences"] = {
        "required_len": D1_LEN, "bad_len": bad_len,
        "native_len": len(seqs[NAT]), "native_len_required": NAT_LEN,
        "D1_best_frame": fr[REF],
        "core_positions": CORE, "core_layer_under_D1_frame": core_layer,
        "core_in_a_or_d": core_ok,
        "frames": fr,
        "pass": bool(not bad_len and core_ok and len(seqs[NAT]) == NAT_LEN),
    }
    log("G1 長度 %s；D1_best 定框 %d，核心位置 %s → %s"
        % ("全部 90 aa" if not bad_len else f"**不符 {bad_len}**",
           fr[REF], core_layer, "過" if out["G1_sequences"]["pass"] else "**不過**"))
    if not out["G1_sequences"]["pass"]:
        out["verdict"] = {"call": "VOID_register_inconsistent",
                          "reason": "定框與結構證據矛盾或長度不符，分數不可信"}
        log("*** 判定：VOID_register_inconsistent ***")
        return write(1)

    # ---------------- A：層位診斷（實作時補上） ----------------
    a_read = {}
    for n in list(CAND_SRC) + [NAT]:
        a_pos = positions(seqs[n], fr[n], "a")
        # score_pair 只讀前 min(len(a_binder), len(a_target)) 個 a 位
        n_read = min(len(a_pos), min(len(positions(win[t], frames[t], "a"))
                                     for t in TARGETS))
        a_read[n] = [p + 1 for p in a_pos[:n_read]]
    muts = {n: mutations_vs_ref(seqs[REF], seqs[n]) for n in CAND_SRC if n != REF}
    diag = {}
    for n, ms in muts.items():
        rows = []
        for p, x, y in ms:
            rows.append({"pos": p, "from": x, "to": y,
                         "layer": layer_of(p, fr[n]),
                         "read_by_scorer": bool(p in a_read[n])})
        diag[n] = {"n_mut": len(ms), "mutations": rows,
                   "n_read_by_scorer": sum(1 for r in rows if r["read_by_scorer"])}
    out["A_register_layer_diagnostic"] = {
        "added_at_implementation": True,
        "a_positions_read_by_scorer": a_read[REF],
        "per_candidate": diag,
        "n_candidates_with_any_mutation_read": sum(
            1 for v in diag.values() if v["n_read_by_scorer"] > 0),
        "n_candidates_with_mutations": len(diag),
    }
    log("A 計分器實際讀到的 binder 位置（1-based）：%s" % a_read[REF])
    log("A 有突變落在被讀到的位置上的候選：%d / %d"
        % (out["A_register_layer_diagnostic"]["n_candidates_with_any_mutation_read"],
           len(diag)))

    # ---------------- G4：已知答案對照（可能失敗的守門） ----------------
    nat_sc = score_vs_targets(seqs[NAT], fr[NAT], win, frames)
    nat_smaf = float(np.mean([nat_sc[t][0] for t in SMAF]))
    out["G4_known_case"] = {
        "native_NRF2_vs_sMAF_mean": nat_smaf,
        "per_target": {t: nat_sc[t][0] for t in SMAF},
        "binders_mean_ref": V7_BINDERS_MEAN,
        "nonbinders_mean_ref": V7_NONBINDERS_MEAN,
        "requirement": "< 0（落在實測會結合側）",
        "pass": bool(nat_smaf < 0),
    }
    log("G4 天然 NRF2 片段對三個小 MAF 的平均分 %+.3f（實測會結合側是 < 0）→ %s"
        % (nat_smaf, "過" if nat_smaf < 0 else "**不過**"))
    if not out["G4_known_case"]["pass"]:
        # 預先註冊寫定：G4 不過 → **不得用這把尺評候選**。
        # 所以 G2／G3 不算（記成「未執行」，不是「通過」），
        # 只做**關於這把尺本身**的診斷：它在哪一種表示法下成立、在哪一種不成立。
        out["G2_null"] = {"status": "未執行（G4 不過，依預先註冊不得評候選）"}
        out["G3_selectivity"] = {"status": "未執行（G4 不過，依預先註冊不得評候選）"}

        # D1：換成**這把尺被校準時的表示法** —— UniProt bZIP 標註的 40 殘基視窗。
        # NFE2L2–MAFG／MAFK／MAFF 這幾對本來就在步驟 309 的 602 組裡。
        d1 = {}
        for t in SMAF:
            sc, k = score_pair(win["NFE2L2"], frames["NFE2L2"],
                               win[t], frames[t], with_ge=False)
            d1[t] = {"score": float(sc), "n_a_pairs": int(k)}
        d1_mean = float(np.mean([v["score"] for v in d1.values()]))

        # D2：天然 NRF2 片段的軸向位移掃描 —— 108 殘基的片段對 40 殘基的視窗，
        # 按序號配對等於任意挑了一個軸向框。有沒有哪個框讓它落到會結合側？
        a_nat = positions(seqs[NAT], fr[NAT], "a")
        d2 = {}
        for off in range(max(1, len(a_nat) - 1)):
            v = [score_pair_offset(seqs[NAT], fr[NAT], win[t], frames[t], off)[0]
                 for t in SMAF]
            d2[off] = {"mean_sMAF": float(np.mean(v)),
                       "first_binder_pos_1based": a_nat[off] + 1}
        d2_vals = [v["mean_sMAF"] for v in d2.values()]
        n_neg = sum(1 for v in d2_vals if v < 0)

        V_ = _load("_m306", f"{BASE}/scripts/306_gate_validator.py")
        d2_shape = V_.shape(d2_vals)
        out["diagnosis_of_G4_failure"] = {
            "added_at_implementation": True,
            "D2_shape": {k: d2_shape[k] for k in
                         ("n", "sd", "max_gap", "main_n", "main_sd",
                          "gap_over_main_sd", "gap_crit_95", "shape_verdict",
                          "shape_verdict_why")},
            "D1_calibrated_representation": {
                "what": ("把天然 NRF2 換成這把尺被校準時用的表示法："
                         "UniProt bZIP 標註的 C 端 40 殘基視窗（NFE2L2）"),
                "per_target": d1, "mean_sMAF": d1_mean,
                "lands_on_binding_side": bool(d1_mean < 0),
            },
            "D2_axial_offset_scan_of_native_fragment": {
                "what": ("108 殘基的天然片段對 40 殘基視窗，a 位按序號配對"
                         "等於固定一個軸向框；把所有框都算一遍"),
                "per_offset": d2,
                "range": [min(d2_vals), max(d2_vals)],
                "n_offsets_on_binding_side": n_neg,
                "n_offsets": len(d2_vals),
            },
            "reading": ("這把尺在**它被校準的表示法**上成立與否，見 D1；"
                        "在**我們的構築表示法**（90／108 殘基片段）上，"
                        "分數由一個沒有證據的軸向框決定，見 D2。"),
        }
        log("D1 換成校準時的表示法（NFE2L2 的 40 殘基視窗）對小 MAF 平均 %+.3f → %s"
            % (d1_mean, "會結合側" if d1_mean < 0 else "**仍在不結合側**"))
        log("D2 天然片段的軸向位移掃描：平均分 %+.3f ～ %+.3f，%d / %d 個框落在會結合側"
            % (min(d2_vals), max(d2_vals), n_neg, len(d2_vals)))

        preds = [
            {"id": "P1", "text": "G4 會過", "conf": 0.80, "hit": False},
            {"id": "P2", "text": "G1 定框一致會過", "conf": 0.70,
             "hit": bool(out["G1_sequences"]["pass"])},
            {"id": "P3", "text": "sel 為正的候選不到一半", "conf": 0.65,
             "hit": None, "status": "未評（G4 不過，不得評候選）"},
            {"id": "P4", "text": "sel 的最大值 < 1.0 kcal/mol", "conf": 0.70,
             "hit": None, "status": "未評（G4 不過，不得評候選）"},
            {"id": "P5", "text": "S1_M29I 對小 MAF 的分數比 D1_best 高 ≥ 2",
             "conf": 0.85, "hit": False,
             "status": ("**結構上不可能中**：A 顯示第 29 位是 d 位，"
                        "計分器讀的是 a 位（%s），所以任何在 29 位的替換"
                        "對分數的影響恰好是 0 —— 不是尺不靈敏，是尺讀不到。"
                        % a_read[REF])},
        ]
        out["predictions"] = {
            "rows": preds,
            "n_hit": sum(1 for p in preds if p["hit"] is True),
            "n_evaluable": sum(1 for p in preds if p["hit"] is not None),
            "n_total": len(preds)}
        for p in preds:
            log("預測 %s（信心 %.0f%%）：%s → %s"
                % (p["id"], 100 * p["conf"], p["text"],
                   "中" if p["hit"] else ("不中" if p["hit"] is False
                                          else p.get("status", "未評"))))

        out["verdict"] = {
            "call": "VOID_scorer_fails_known_case",
            "reason": ("這把尺把天然 NRF2–小 MAF（實測 2.9 nM 的強配對）算到"
                       "**不結合側**（+%.3f）。依預先註冊：它在我們這個系統上"
                       "不成立，**不得用它評候選**。" % nat_smaf),
            "what_this_does_not_mean": [
                "不代表步驟 309 的 AUC 0.807 有錯 —— 那是在 40 殘基視窗對 "
                "40 殘基視窗、定框有 UniProt 標註可錨的條件下量的。",
                "不代表候選有或沒有選擇性 —— 本步驟沒有評候選。",
            ],
            "cannot_claim": [
                "不可以用本步驟推翻或復活步驟 294／295／301／304 的任何判定。",
                "不可以把這把尺用在 90 殘基的設計序列上 —— 它的已知答案對照不過。",
            ],
        }
        log("*** 判定：VOID_scorer_fails_known_case ***")
        log(out["verdict"]["reason"])
        # A 與 C 的診斷仍要寫出來（它們是關於這把尺，不是關於候選的選擇性）
        _c_layer_check(out, pt_path=f"{RES}/299_partner_table.csv",
                       fr_ref=fr[REF], frames=frames, win=win, M307=M307)
        return write(1)

    # ---------------- G3：選擇性分數 ＋ G2：打亂虛無 ----------------
    rows, nulls = [], {}
    for n in list(CAND_SRC) + [NEG]:
        sc = score_vs_targets(seqs[n], fr[n], win, frames)
        sc_ge = score_vs_targets(seqs[n], fr[n], win, frames, with_ge=True)
        sel, apm, smm = sel_from(sc)
        sel_ge, apm_ge, smm_ge = sel_from(sc_ge)
        rng = np.random.default_rng(SHUF_SEED)
        nv = []
        arr = np.frombuffer(seqs[n].encode(), dtype="S1")
        for _ in range(NSHUF):
            sh = "".join(x.decode() for x in rng.permutation(arr))
            f2 = best_frame(sh)[0]
            s2 = score_vs_targets(sh, f2, win, frames)
            nv.append(sel_from(s2)[0])
        nv = np.asarray(nv, float)
        nulls[n] = nv
        pct = float((nv < sel).mean() * 100)
        rows.append({
            "candidate": n, "frame": fr[n], "n_mut": len(muts.get(n, [])) if n != NEG else None,
            "sel": sel, "mean_AP1": apm, "mean_sMAF": smm,
            "sel_with_ge": sel_ge, "mean_AP1_with_ge": apm_ge,
            "mean_sMAF_with_ge": smm_ge,
            "d_sel_vs_D1": None, "null_mean": float(nv.mean()),
            "null_sd": float(nv.std(ddof=1)), "pctile_in_null": pct,
            "scorable_a_pairs_MAFG": sc["MAFG"][1],
        })
    df = pd.DataFrame(rows)
    ref_sel = float(df.loc[df.candidate == REF, "sel"].iloc[0])
    df["d_sel_vs_D1"] = df["sel"] - ref_sel
    ref_sel_ge = float(df.loc[df.candidate == REF, "sel_with_ge"].iloc[0])
    df["d_sel_ge_vs_D1"] = df["sel_with_ge"] - ref_sel_ge
    df.to_csv(f"{a_.outstem}.csv", index=False)

    out["G2_null"] = {
        "n_shuffles": NSHUF, "seed": SHUF_SEED,
        "null_is_pipeline_level": ("打亂後**重新定框**再計分 —— 虛無走完整條管線，"
                                   "不是只換殘基"),
        "per_candidate_sd": {r["candidate"]: r["null_sd"] for r in rows},
        "per_candidate_n_distinct": {n: int(len(np.unique(np.round(nulls[n], 10))))
                                     for n in nulls},
        # **容差不可以是 0。** poly-L 這種退化序列打亂後每次都一樣，
        # 但 np.std 會給 2.8e-17 的浮點殘渣，`> 0` 於是放行 ——
        # 由 scripts/310_gatetest.py 的情境 3 實測抓到。
        "sd_floor": NULL_SD_FLOOR,
        "pass": bool(all(r["null_sd"] > NULL_SD_FLOOR for r in rows)
                     and all(len(np.unique(np.round(nulls[n], 10))) >= 2
                             for n in nulls)),
    }
    if not out["G2_null"]["pass"]:
        out["verdict"] = {"call": "VOID_null_degenerate",
                          "reason": ("有候選的打亂虛無退化（sd ≤ %g 或只有一個不同值）"
                                     % NULL_SD_FLOOR)}
        log("*** 判定：VOID_null_degenerate ***")
        return write(1)
    log("G2 打亂虛無 sd 範圍 %.3f–%.3f → 過"
        % (min(r["null_sd"] for r in rows), max(r["null_sd"] for r in rows)))

    # V3 虛無形狀（每條候選）
    V = _load("_m306", f"{BASE}/scripts/306_gate_validator.py")
    shp = {n: V.shape(nulls[n]) for n in nulls}
    n_multi = sum(1 for s in shp.values() if s["shape_verdict"] == "是")
    out["V3_null_shape"] = {
        "n_multimodal": n_multi, "n_total": len(shp),
        "per_candidate": {n: {k: s[k] for k in
                              ("n", "sd", "main_sd", "gap_over_main_sd",
                               "gap_crit_95", "shape_verdict",
                               "shape_verdict_why")}
                          for n, s in shp.items()},
        "bias_direction": ("虛無只用來報百分位，不是本步驟的判定依據；"
                           "多峰會讓 sd 膨脹、百分位偏保守"),
    }
    log("V3 打亂虛無多峰 %d / %d 條" % (n_multi, len(shp)))

    # ---------------- 主結果：候選之間有沒有差別 ----------------
    cand_rows = df[df.candidate.isin(CAND_SRC)]
    d = cand_rows["d_sel_vs_D1"].to_numpy()
    spread = float(np.abs(d).max())
    n_distinct = int(len(np.unique(np.round(cand_rows["sel"].to_numpy(), 10))))
    n_pos = int((cand_rows["sel"] > 0).sum())
    # **框內差 vs 框間差。** `best_frame()` 是逐條序列各自選的，所以一個
    # 計分器讀不到的突變仍可能把整條序列換到另一個七肽框、讓分數跳動。
    # 那種跳動不是「這個設計比較好」，是尺在量定框。
    by_frame = {}
    for r in cand_rows.itertuples():
        by_frame.setdefault(int(r.frame), []).append(round(float(r.sel), 10))
    within = max(max(v) - min(v) for v in by_frame.values())
    frame_artefact = bool(spread > 0 and within == 0.0 and len(by_frame) > 1)
    out["G3_selectivity"] = {
        "definition": "sel = mean(對六個 AP-1) − mean(對三個小 MAF)；正值 = 好",
        "rows": cand_rows.to_dict("records"),
        "D1_best_sel": ref_sel,
        "n_distinct_sel_values": n_distinct,
        "max_abs_difference_vs_D1": spread,
        "n_sel_positive": n_pos, "n_candidates": int(len(cand_rows)),
        "frame_grouping": {
            "sel_values_by_frame": {str(k): sorted(set(v))
                                    for k, v in by_frame.items()},
            "max_within_frame_spread": float(within),
            "spread_is_frame_reassignment": frame_artefact,
            "why": ("框內差 0 而框間差 > 0 表示分數完全由 best_frame 選到的"
                    "七肽框決定，與被設計的殘基無關"),
        },
        "max_sel": float(cand_rows["sel"].max()),
    }
    out["V7_scale"] = {
        "known_detectable_effect": V7_SCALE,
        "known_detectable_effect_source": "步驟 309：實測會結合 vs 不結合的平均分差",
        "threshold_written_in_prereg": V7_MIN,
        "observed_spread_between_candidates": spread,
        "verdict": ("無檢定力" if spread < V7_MIN else "幅度足以判讀"),
        "note": ("預先註冊寫 0.27；2.7327 的 10% 是 0.2733，差異不影響判定"),
    }
    log("G3 17 條候選的 sel 只有 %d 個不同的值；與 D1_best 的最大差 %.4f "
        "kcal/mol（可偵測尺度 %.2f，門檻 %.2f）→ %s"
        % (n_distinct, spread, V7_SCALE, V7_MIN, out["V7_scale"]["verdict"]))

    # ---------------- B：軸向位移敏感度（實作時補上） ----------------
    a_ref = positions(seqs[REF], fr[REF], "a")
    off_struct = None
    for j, p in enumerate(a_ref):
        if p + 1 >= CORE[0]:
            off_struct = j
            break
    offs = {}
    for off in range(0, max(1, len(a_ref) - 1)):
        sm, apv = [], []
        for t in SMAF:
            sm.append(score_pair_offset(seqs[REF], fr[REF], win[t],
                                        frames[t], off)[0])
        for t in AP1:
            apv.append(score_pair_offset(seqs[REF], fr[REF], win[t],
                                         frames[t], off)[0])
        offs[off] = {"sel": float(np.mean(apv) - np.mean(sm)),
                     "mean_sMAF": float(np.mean(sm)),
                     "mean_AP1": float(np.mean(apv)),
                     "first_binder_pos_1based": a_ref[off] + 1}
    out["B_axial_offset_sensitivity"] = {
        "added_at_implementation": True,
        "why": ("score_pair 把兩條鏈的 a 位按序號配對；90 殘基對 40 殘基的視窗，"
                "等於固定了一個軸向框。所有位移都算一遍，報全距。"),
        "offset_used_by_scorer": 0,
        "offset_aligning_core_region": off_struct,
        "per_offset_D1_best": offs,
        "sel_range": [min(v["sel"] for v in offs.values()),
                      max(v["sel"] for v in offs.values())],
        "sMAF_range": [min(v["mean_sMAF"] for v in offs.values()),
                       max(v["mean_sMAF"] for v in offs.values())],
    }
    log("B 軸向位移 0–%d：D1_best 的 sel 全距 %.3f ～ %.3f（計分器用 0，"
        "對齊核心區要 %s）"
        % (len(offs) - 1, out["B_axial_offset_sensitivity"]["sel_range"][0],
           out["B_axial_offset_sensitivity"]["sel_range"][1], off_struct))

    # ---------------- C：步驟 300 的層位對照（實作時補上） ----------------
    _c_layer_check(out, pt_path=f"{RES}/299_partner_table.csv",
                   fr_ref=fr[REF], frames=frames, win=win, M307=M307)

    # ---------------- 事先預測 ----------------
    s1_smaf = float(df.loc[df.candidate == "S1_M29I", "mean_sMAF"].iloc[0])
    ref_smaf = float(df.loc[df.candidate == REF, "mean_sMAF"].iloc[0])
    preds = [
        {"id": "P1", "text": "G4 會過", "conf": 0.80,
         "hit": bool(out["G4_known_case"]["pass"])},
        {"id": "P2", "text": "G1 定框一致會過", "conf": 0.70,
         "hit": bool(out["G1_sequences"]["pass"])},
        {"id": "P3", "text": "sel 為正的候選不到一半", "conf": 0.65,
         "hit": bool(n_pos < len(cand_rows) / 2),
         "observed": "%d / %d 為正" % (n_pos, len(cand_rows))},
        {"id": "P4", "text": "sel 的最大值 < 1.0 kcal/mol", "conf": 0.70,
         "hit": bool(cand_rows["sel"].max() < 1.0),
         "observed": float(cand_rows["sel"].max())},
        {"id": "P5", "text": "S1_M29I 對小 MAF 的分數比 D1_best 高 ≥ 2",
         "conf": 0.85, "hit": bool(s1_smaf - ref_smaf >= 2.0),
         "observed": s1_smaf - ref_smaf,
         "why_it_matters": ("這條是這把尺的內部一致性檢查。它沒中，原因不是"
                            "「尺不敏感」而是「尺讀不到那個位置」—— 見 A。")},
    ]
    out["predictions"] = {"rows": preds,
                          "n_hit": sum(1 for p in preds if p["hit"]),
                          "n_total": len(preds)}
    for p in preds:
        log("預測 %s（信心 %.0f%%）：%s → %s%s"
            % (p["id"], 100 * p["conf"], p["text"],
               "中" if p["hit"] else "**不中**",
               ("（實際 %s）" % p["observed"]) if "observed" in p else ""))

    # ---------------- 判定 ----------------
    blind = out["A_register_layer_diagnostic"][
        "n_candidates_with_any_mutation_read"] == 0
    if blind and frame_artefact:
        # 這一支是 scripts/310_gatetest.py 情境 1 抓到的：G4 若過，
        # 原本的邏輯會因為 0.65 的框間差而判「候選在校準過的尺上有差別」，
        # 而那 0.65 完全來自重新定框（框內差 0）。
        call = "ruler_sees_only_frame_reassignment"
        reason = ("候選的分數只有 %d 個不同值，且**框內差為 0**："
                  "差別完全由 best_frame 選到的七肽框造成，"
                  "沒有任何被設計的位置落在計分器讀得到的 a 位上。"
                  "所以 %.4f kcal/mol 的「候選間差距」不是選擇性訊號。"
                  % (n_distinct, spread))
    elif blind and spread == 0.0:
        call = "ruler_cannot_see_these_candidates"
        reason = ("17 條候選在這把尺上的分數**逐位元相同**：沒有任何一個被改過的"
                  "位置落在計分器讀得到的 a 位上。這不是「候選等價」，"
                  "是**這把尺讀不到我們改的地方**。")
    elif spread < V7_MIN:
        call = "no_resolution_between_candidates"
        reason = ("候選之間的最大差 %.4f kcal/mol，低於預先註冊寫死的 %.2f "
                  "（可偵測尺度 %.2f 的 10%%）→ 依尺規驗證 V7 判無檢定力。"
                  % (spread, V7_MIN, V7_SCALE))
    else:
        call = "candidates_differ_on_calibrated_ruler"
        reason = ("候選之間最大差 %.4f kcal/mol，超過 V7 門檻 %.2f。"
                  % (spread, V7_MIN))
    out["verdict"] = {
        "call": call, "reason": reason,
        "D1_best_sel": ref_sel,
        "cannot_claim": [
            "不可以宣稱任何候選「有選擇性」：AUC 0.81 是對「會不會結合」，"
            "不是對候選之間的細微排序；而候選落在訓練序列空間之外（V5）。",
            "不可以用本步驟推翻或復活步驟 294／295／301／304 的任何判定。",
            "不可以把「分數相同」讀成「結合行為相同」。",
        ],
    }
    log("*** 判定：%s ***" % call)
    log(reason)
    return write(0)


if __name__ == "__main__":
    sys.exit(main())
