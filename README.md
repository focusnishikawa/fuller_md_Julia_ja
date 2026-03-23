# fuller_md_Julia — フラーレン結晶 NPT 分子動力学 (Julia版)

C60/C70/C72/C74/C76/C84 フラーレン結晶の NPT 分子動力学シミュレーション (Julia版)。
[JACC.jl](https://github.com/JuliaORNL/JACC.jl) を使用した CPU/GPU ポータブル実行に対応。

C++ 版 [fuller_md](https://github.com/focusnishikawa/fuller_md) の Julia 移植版。
OpenMP/OpenACC のコンパイル時切替を JACC.jl のランタイムバックエンド選択に置き換え、コードの重複を完全に排除。

## 他言語・他バージョン

| リポジトリ | 言語 | 説明 |
|-----------|------|------|
| [fuller_md](https://github.com/focusnishikawa/fuller_md) | C++ (日本語) | C++版 日本語 |
| [fuller_md_en](https://github.com/focusnishikawa/fuller_md_en) | C++ (English) | C++版 英語 |
| [fuller_md_Julia](https://github.com/focusnishikawa/fuller_md_Julia) | Julia (English) | Julia版 英語 |
| [fuller_md_Julia_ja](https://github.com/focusnishikawa/fuller_md_Julia_ja) | Julia (日本語) | このリポジトリ |
| [fuller_md_fortran](https://github.com/focusnishikawa/fuller_md_fortran) | Fortran 95 (日本語) | Fortran版 日本語 |
| [fuller_md_fortran_en](https://github.com/focusnishikawa/fuller_md_fortran_en) | Fortran 95 (English) | Fortran版 英語 |

## プログラム一覧

| プログラム | 説明 | 力場 |
|-----------|------|------|
| `fuller_LJ_core.jl` | LJ 剛体コア版 (固定パラメータ) | LJ 分子間 |
| `fuller_LJ_npt_md.jl` | LJ 剛体フル NPT-MD | LJ 分子間 |
| `fuller_airebo_npt_md.jl` | AIREBO 全原子 NPT-MD | REBO-II + LJ |
| `fuller_LJ_npt_mmmd.jl` | 分子力学 NPT-MD | Bond+Angle+Dihedral+Improper+LJ |

## セットアップ

```bash
# 1. JACC をインストールしバックエンドを設定
julia setup.jl threads    # CPU (デフォルト)
julia setup.jl cuda       # NVIDIA GPU
julia setup.jl amdgpu     # AMD GPU
julia setup.jl oneapi     # Intel GPU
```

## 実行方法

```bash
# 実行スクリプトを使用
cd src
./Run_fuller.sh fuller_LJ_npt_md --temp=500 --step=10000

# Julia から直接実行
julia --project=.. fuller_LJ_npt_md.jl --temp=500 --step=10000

# マルチスレッド (threads バックエンド)
JULIA_NUM_THREADS=4 julia --project=.. fuller_LJ_npt_md.jl --step=10000
```

## ランタイムオプション一覧

全プログラム共通で `--key=value` 形式のオプションを受け付ける。

| オプション | 説明 | デフォルト |
|-----------|------|-----------|
| `--fullerene=<名前>` | フラーレン種 | C60 |
| `--crystal=<fcc\|hcp\|bcc>` | 結晶構造 | fcc |
| `--cell=<N>` | 単位胞の繰り返し数 | 3 |
| `--temp=<K>` | 目標温度 [K] | 298.0 |
| `--pres=<GPa>` | 目標圧力 [GPa] | 0.0 |
| `--step=<N>` | 本計算ステップ数 | 10000 |
| `--dt=<fs>` | 時間刻み [fs] | 1.0 / 0.5 / 0.1 |
| `--coldstart=<N>` | 低温(4K)ステップ数 | 0 |
| `--warmup=<N>` | 昇温ステップ数 | 0 |
| `--ovito=<N>` | OVITO XYZ出力間隔 | 0 (無効) |
| `--restart=<N>` | リスタート保存間隔 | 0 (無効) |
| `--resfile=<path>` | リスタートファイルから再開 | |
| `--libdir=<path>` | FullereneLib ディレクトリ | FullereneLib |

## 選択可能なフラーレン

C60 (Ih), C70 (D5h), C72 (D6d), C74 (D3h), C76 (D2, Td), C84 (No.01-24)

## 実行例

```bash
# 基本的な C60 FCC 結晶 (298K)
./Run_fuller.sh fuller_LJ_npt_md

# 高温実行 + OVITO 出力
./Run_fuller.sh fuller_LJ_npt_md --temp=500 --step=50000 --ovito=100

# 低温開始 + 昇温 + 本計算
./Run_fuller.sh fuller_airebo_npt_md --coldstart=5000 --warmup=5000 --step=20000

# C84 フラーレン + BCC 結晶
./Run_fuller.sh fuller_LJ_npt_md --fullerene=C84:5 --crystal=bcc --cell=4

# 分子力学力場 + カスタムパラメータ
./Run_fuller.sh fuller_LJ_npt_mmmd --ff_kb=500 --ff_kth=70 --step=50000

# リスタート保存と再開
./Run_fuller.sh fuller_LJ_npt_md --step=50000 --restart=10000
./Run_fuller.sh fuller_LJ_npt_md --resfile=restart_LJ_julia_010000.rst
```

## 停止制御

実行中にカレントディレクトリにディレクトリを作成して制御:
- `mkdir abort.md` — 即座に停止（リスタート有効時は保存してから終了）
- `mkdir stop.md` — 次のリスタートチェックポイントで停止

## 動作検証

```bash
cd src
./Test_fuller.sh
```

## ディレクトリ構造

```
fuller_md_Julia/
├── Project.toml              # Julia プロジェクト定義
├── LocalPreferences.toml.example  # JACC バックエンド設定例
├── setup.jl                  # 初期セットアップスクリプト
├── README.md
├── .gitignore
├── FullereneLib/             # フラーレン座標ライブラリ
│   ├── C60-76/
│   └── C84/
└── src/
    ├── FullerMD.jl           # 共有モジュール (定数、I/O、ユーティリティ)
    ├── fuller_LJ_core.jl     # LJ 剛体コア版
    ├── fuller_LJ_npt_md.jl   # LJ 剛体フル NPT-MD
    ├── fuller_airebo_npt_md.jl  # AIREBO NPT-MD
    ├── fuller_LJ_npt_mmmd.jl # 分子力学 NPT-MD
    ├── Run_fuller.sh          # 実行ヘルパースクリプト
    └── Test_fuller.sh         # 動作検証スクリプト
```

## 単位系

A (距離), amu (質量), eV (エネルギー), fs (時間), K (温度), GPa (圧力)

## ライセンス

本プロジェクトは [BSD 3-Clause License](LICENSE) の下で公開されています。
