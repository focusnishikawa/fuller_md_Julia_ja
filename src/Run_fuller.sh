#!/bin/bash
# SPDX-License-Identifier: BSD-3-Clause
# Copyright (c) 2025, Takeshi Nishikawa
#=============================================================================
# Run_fuller.sh — Julia フラーレンMDシミュレーション実行スクリプト
#
# 使い方:
#   ./Run_fuller.sh <プログラム名> [オプション]
#
# プログラム:
#   fuller_LJ_core         コアLJ剛体MD（固定パラメータ）
#   fuller_LJ_npt_md       完全版LJ剛体NPT-MD
#   fuller_airebo_npt_md   AIREBO (REBO-II + LJ) NPT-MD
#   fuller_LJ_npt_mmmd     分子力学 + LJ NPT-MD
#
# 実行例:
#   ./Run_fuller.sh fuller_LJ_core --cell=3
#   ./Run_fuller.sh fuller_LJ_npt_md --temp=500 --step=10000
#   ./Run_fuller.sh fuller_airebo_npt_md --temp=300 --step=5000
#   ./Run_fuller.sh fuller_LJ_npt_mmmd --temp=300 --dt=0.1 --step=20000
#
# 環境変数:
#   JULIA_NUM_THREADS=N    JACCスレッドバックエンド用のスレッド数を設定
#=============================================================================

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
BASE_DIR="$(dirname "$SCRIPT_DIR")"

if [ $# -lt 1 ]; then
    echo "使い方: $0 <プログラム名> [オプション]"
    echo "プログラム: fuller_LJ_core, fuller_LJ_npt_md, fuller_airebo_npt_md, fuller_LJ_npt_mmmd"
    exit 1
fi

PROG="$1"
shift

exec julia --project="$BASE_DIR" "$SCRIPT_DIR/${PROG}.jl" "$@"
