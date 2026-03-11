#!/bin/bash
# SPDX-License-Identifier: BSD-3-Clause
# Copyright (c) 2025, Takeshi Nishikawa
#=============================================================================
# Test_fuller.sh — Julia フラーレンMDシミュレーション動作検証スクリプト
#
# 全4種のシミュレーションプログラムを最小ステップ数で実行し、以下を検証:
#   - 終了コード 0
#   - OVITO出力ファイルの生成（有効時）
#   - リスタートの保存・読み込みサイクル
#
# 使い方:
#   ./Test_fuller.sh [--quick]
#     --quick: より少ないステップ数で実行（デフォルト: 既に最小）
#=============================================================================

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
BASE_DIR="$(dirname "$SCRIPT_DIR")"
JULIA="julia --project=$BASE_DIR"

PASS=0; FAIL=0; TOTAL=0
TMPDIR=$(mktemp -d)

pass() { echo "  [PASS] $1"; PASS=$((PASS+1)); TOTAL=$((TOTAL+1)); }
fail() { echo "  [FAIL] $1"; FAIL=$((FAIL+1)); TOTAL=$((TOTAL+1)); }
run_test() {
    local name="$1"; shift
    echo "--- $name ---"
    if eval "$@" > "$TMPDIR/out_${name}.log" 2>&1; then
        pass "$name"
    else
        fail "$name (終了コード $?)"
        tail -5 "$TMPDIR/out_${name}.log"
    fi
}

cd "$TMPDIR"

echo "========================================================================"
echo "  Fuller MD Julia — 動作検証テスト"
echo "  作業ディレクトリ: $TMPDIR"
echo "========================================================================"
echo ""

# --- 1. コアLJ ---
echo "=== 1. fuller_LJ_core ==="
run_test "core_basic" "$JULIA $SCRIPT_DIR/fuller_LJ_core.jl --cell=2"

# --- 2. 完全版LJ ---
echo ""
echo "=== 2. fuller_LJ_npt_md ==="
run_test "lj_basic" "$JULIA $SCRIPT_DIR/fuller_LJ_npt_md.jl --cell=2 --step=100 --libdir=$BASE_DIR/FullereneLib"

# LJ OVITO出力テスト
run_test "lj_ovito" "$JULIA $SCRIPT_DIR/fuller_LJ_npt_md.jl --cell=2 --step=100 --ovito=50 --libdir=$BASE_DIR/FullereneLib"
if ls ovito_traj_LJ_*.xyz 1>/dev/null 2>&1; then
    pass "lj_ovito_file_exists"
else
    fail "lj_ovito_file_exists (xyzファイルなし)"
fi

# LJ リスタートサイクル
run_test "lj_restart_save" "$JULIA $SCRIPT_DIR/fuller_LJ_npt_md.jl --cell=2 --step=100 --restart=50 --libdir=$BASE_DIR/FullereneLib"
RST=$(ls restart_LJ_*.rst 2>/dev/null | head -1)
if [ -n "$RST" ]; then
    pass "lj_restart_file_exists"
    run_test "lj_restart_load" "$JULIA $SCRIPT_DIR/fuller_LJ_npt_md.jl --cell=2 --step=200 --resfile=$RST --libdir=$BASE_DIR/FullereneLib"
else
    fail "lj_restart_file_exists (rstファイルなし)"
fi

# --- 3. AIREBO ---
echo ""
echo "=== 3. fuller_airebo_npt_md ==="
run_test "airebo_basic" "$JULIA $SCRIPT_DIR/fuller_airebo_npt_md.jl --cell=2 --step=50 --libdir=$BASE_DIR/FullereneLib"

run_test "airebo_ovito" "$JULIA $SCRIPT_DIR/fuller_airebo_npt_md.jl --cell=2 --step=50 --ovito=25 --libdir=$BASE_DIR/FullereneLib"
if ls ovito_traj_airebo_*.xyz 1>/dev/null 2>&1; then
    pass "airebo_ovito_file_exists"
else
    fail "airebo_ovito_file_exists (xyzファイルなし)"
fi

# --- 4. MMMD ---
echo ""
echo "=== 4. fuller_LJ_npt_mmmd ==="
run_test "mmmd_basic" "$JULIA $SCRIPT_DIR/fuller_LJ_npt_mmmd.jl --cell=2 --step=50 --libdir=$BASE_DIR/FullereneLib"

run_test "mmmd_ovito" "$JULIA $SCRIPT_DIR/fuller_LJ_npt_mmmd.jl --cell=2 --step=50 --ovito=25 --libdir=$BASE_DIR/FullereneLib"
if ls ovito_traj_mmmd_*.xyz 1>/dev/null 2>&1; then
    pass "mmmd_ovito_file_exists"
else
    fail "mmmd_ovito_file_exists (xyzファイルなし)"
fi

# --- 結果サマリ ---
echo ""
echo "========================================================================"
echo "  結果: $PASS 成功, $FAIL 失敗, $TOTAL 合計"
echo "========================================================================"

# 後片付け
rm -rf "$TMPDIR"

[ $FAIL -eq 0 ] && exit 0 || exit 1
