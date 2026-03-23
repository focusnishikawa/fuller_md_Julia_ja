# fuller_md_Julia — フラーレン結晶 NPT 分子動力学 (Julia版)

C60/C70/C72/C74/C76/C84 フラーレン結晶の NPT 分子動力学シミュレーションコード (Julia版)。
3種の力場モデル（LJ剛体・分子力学・AIREBO）を実装し、
[JACC.jl](https://github.com/JuliaORNL/JACC.jl) を使用した CPU/GPU ポータブル実行に対応。
[C++版 fuller_md](https://github.com/focusnishikawa/fuller_md) からの移植。

## ディレクトリ構造

```
fuller_md_Julia/
├── README.md
├── Project.toml              ← Julia プロジェクト定義
├── LocalPreferences.toml.example  ← JACC バックエンド設定例
├── setup.jl                  ← 初期セットアップスクリプト
├── FullereneLib/             ← フラーレン分子座標データ (.cc1)
│   ├── C60-76/               ←   C60(Ih), C70(D5h), C72(D6d), C74(D3h), C76(D2,Td)
│   └── C84/                  ←   C84 No.01〜No.24 (24異性体)
└── src/
    ├── FullerMD.jl            ← 共有モジュール (定数、I/O、ユーティリティ)
    ├── fuller_LJ_core.jl      [1] LJ剛体コア版
    ├── fuller_LJ_npt_md.jl    [2] LJ剛体フル NPT-MD
    ├── fuller_LJ_npt_mmmd.jl  [3] 分子力学フル NPT-MD
    ├── fuller_airebo_npt_md.jl [4] AIREBO NPT-MD
    ├── Run_fuller.sh           ← 実行ヘルパースクリプト
    └── Test_fuller.sh          ← 動作検証スクリプト
```

## ソースファイル一覧

### コア版 [1] — 学習・ベンチマーク用

パラメータはソースコード内に固定（T=300K, P=0GPa, dt=1fs, 1000ステップ）。
引数は `nc`（セルサイズ）のみ。

| # | ファイル | 説明 |
|---|---------|------|
| 1 | `fuller_LJ_core.jl` | LJ剛体コア版。JACC.jl によるCPU/GPU切替対応 |

### フル版 [2][3][4] — 本番計算用

全ランタイムオプション対応。リスタート保存/再開、OVITO XYZ出力、停止制御（abort.md/stop.md）を実装。

| # | ファイル | 力場 | dt既定値 |
|---|---------|------|----------|
| 2 | `fuller_LJ_npt_md.jl` | LJ 剛体分子間ポテンシャル | 1.0 fs |
| 3 | `fuller_LJ_npt_mmmd.jl` | 分子力学 (Bond+Angle+Dihedral+Improper+LJ) | 0.1 fs |
| 4 | `fuller_airebo_npt_md.jl` | AIREBO (REBO-II + LJ) | 0.5 fs |

## セットアップ

```bash
# JACC をインストールしバックエンドを設定
julia setup.jl threads    # CPU (デフォルト)
julia setup.jl cuda       # NVIDIA GPU
julia setup.jl amdgpu     # AMD GPU
julia setup.jl oneapi     # Intel GPU
```

## 実行方法

### コア版

```bash
cd src
./Run_fuller.sh fuller_LJ_core
./Run_fuller.sh fuller_LJ_core --cell=5
```

### フル版 — 基本実行

```bash
cd src

# LJ剛体 (デフォルト: C60, FCC 3x3x3, 298K, 0GPa, 10000ステップ)
./Run_fuller.sh fuller_LJ_npt_md

# 温度・圧力・ステップ数を指定
./Run_fuller.sh fuller_LJ_npt_md --temp=500 --pres=1.0 --step=50000

# 低温開始(4K) + 昇温 + 本計算
./Run_fuller.sh fuller_LJ_npt_md --coldstart=2000 --warmup=3000 --step=20000

# マルチスレッド (threads バックエンド)
JULIA_NUM_THREADS=4 julia --project=.. fuller_LJ_npt_md.jl --step=10000
```

### フル版 — OVITO出力

```bash
./Run_fuller.sh fuller_LJ_npt_md --step=10000 --ovito=100
./Run_fuller.sh fuller_LJ_npt_mmmd --step=20000 --ovito=200
./Run_fuller.sh fuller_airebo_npt_md --step=10000 --ovito=100
```

### フル版 — リスタート

```bash
# リスタート保存
./Run_fuller.sh fuller_LJ_npt_md --step=50000 --restart=10000

# リスタートファイルから再開
./Run_fuller.sh fuller_LJ_npt_md --resfile=restart_LJ_julia_010000.rst
```

### フル版 — 停止制御

```bash
mkdir abort.md    # 即座に停止（リスタート有効時は保存してから終了）
mkdir stop.md     # 次のリスタートチェックポイントで停止
```

## 動作検証

```bash
cd src
./Test_fuller.sh
```

## ランタイムオプション一覧（フル版共通）

| オプション | 説明 | デフォルト |
|-----------|------|-----------|
| `--fullerene=<名前>` | フラーレン種 | C60 |
| `--crystal=<fcc\|hcp\|bcc>` | 結晶構造 | fcc |
| `--cell=<N>` | 単位胞の繰り返し数 | 3 |
| `--temp=<K>` | 目標温度 [K] | 298.0 |
| `--pres=<GPa>` | 目標圧力 [GPa] | 0.0 |
| `--step=<N>` | 本計算ステップ数 | 10000 |
| `--dt=<fs>` | 時間刻み [fs] | 力場依存 |
| `--coldstart=<N>` | 低温(4K)ステップ数 | 0 |
| `--warmup=<N>` | 昇温ステップ数 4K→T | 0 |
| `--ovito=<N>` | OVITO XYZ出力間隔 (0=無効) | 0 |
| `--restart=<N>` | リスタート保存間隔 (0=無効) | 0 |
| `--resfile=<path>` | リスタートファイルから再開 | — |
| `--libdir=<path>` | フラーレンライブラリ | FullereneLib |

### 分子力学版 [3] 追加オプション

| オプション | 説明 | デフォルト |
|-----------|------|-----------|
| `--ff_kb=<kcal/mol>` | 結合伸縮力定数 | 469.0 |
| `--ff_kth=<kcal/mol>` | 角度曲げ力定数 | 63.0 |
| `--ff_v2=<kcal/mol>` | 二面角力定数 | 14.5 |
| `--ff_kimp=<kcal/mol>` | 不適切二面角力定数 | 15.0 |

## 選択可能なフラーレン

C60 (Ih), C70 (D5h), C72 (D6d), C74 (D3h), C76 (D2, Td), C84 (No.01-24)

## 物理モデル

- **アンサンブル**: NPT (等温等圧)
- **熱浴**: Nose-Hoover chain
- **圧力制御**: Parrinello-Rahman
- **時間積分**: Velocity-Verlet
- **周期境界条件**: 3次元 (triclinic cell)
- **近接リスト**: 対称フルリスト

### LJ剛体版 [1][2]
- 分子間: Lennard-Jones (C-C, sigma=3.4A, epsilon=2.63meV)
- 剛体回転: 四元数表現

### 分子力学版 [3]
- 分子内: Bond stretching + Angle bending + Dihedral + Improper
- 分子間: LJ + Coulomb
- 全原子自由度

### AIREBO版 [4]
- REBO-II (Brenner 2002): 共有結合 (結合次数ポテンシャル)
- LJ (Stuart 2000): 分子間 van der Waals
- 全原子自由度

## 単位系

| 物理量 | 単位 |
|--------|------|
| 距離 | A (オングストローム) |
| 質量 | amu (原子質量単位) |
| エネルギー | eV (電子ボルト) |
| 時間 | fs (フェムト秒) |
| 温度 | K (ケルビン) |
| 圧力 | GPa (ギガパスカル) |

## 動作環境

- Julia 1.9+ (JACC.jl 対応)
- CPU: threads バックエンド
- NVIDIA GPU: CUDA バックエンド
- AMD GPU: AMDGPU バックエンド
- Intel GPU: oneAPI バックエンド

## ライセンス

本プロジェクトは [BSD 3-Clause License](LICENSE) の下で公開されています。

## 他言語・他バージョン

| リポジトリ | 言語 | 説明 |
|-----------|------|------|
| [fuller_md](https://github.com/focusnishikawa/fuller_md) | C++ (日本語) | C++版 日本語 |
| [fuller_md_en](https://github.com/focusnishikawa/fuller_md_en) | C++ (English) | C++版 英語 |
| [fuller_md_Julia](https://github.com/focusnishikawa/fuller_md_Julia) | Julia (English) | Julia版 英語 |
| [fuller_md_Julia_ja](https://github.com/focusnishikawa/fuller_md_Julia_ja) | Julia (日本語) | このリポジトリ |
| [fuller_md_fortran](https://github.com/focusnishikawa/fuller_md_fortran) | Fortran 95 (日本語) | Fortran版 日本語 |
| [fuller_md_fortran_en](https://github.com/focusnishikawa/fuller_md_fortran_en) | Fortran 95 (English) | Fortran版 英語 |
