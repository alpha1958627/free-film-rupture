# free-film-rupture —— 自由液膜（液–气–液）破碎与二维热毛细波

> 本文件是仓库的技术总览。根目录 `README.md` 当前内容损坏（正文被重复追加 11 次），
> 干净版本见提交 `d5977933`；本文件按同一份内容重写并补全数值方法与程序清单。

## 物理问题

液–气–液体系：**两个深液层之间夹一层薄气层**，两个界面都是自由液面（无固壁），故称 free film。
求解对象是气层厚度 `h(x,y,t)`。`basilisk/gas_film.c` 首行注释即写明
"Symmetric thickness mode of a planar gas film between two deep liquids"。

算例只覆盖**接触前（pre-contact）的近平面阶段**：

- **二维无涨落正则模** —— 验证长波色散关系
- **二维热毛细波（TCW）** —— 稳定平膜（`a = 0`）上热噪声驱动的厚度涨落谱

## 控制方程

无量纲厚度 `H = h/h0`，平膜对应 `H = 1`：

```
∂_{t*} H = −M P(H)
P(H)     = −½ ∇_*² H + a (H⁻³ − 1)
```

### 迁移率

Fourier 乘子形式，`M(0) = 0`：

```
M(q) = q_d² ( 1/(12 μ_g) + 1/(4 μ_ℓ q) )
```

- 气层 Poiseuille 项 `1/(12 μ_g)`
- 两侧半无限液层的 Stokes 表面流项 `1/(4 μ_ℓ q)`
- 代码中 `1/.24` 即 `1/(12 μ_g)`，参数取 `μ_g = 0.02`、`μ_ℓ = 1`、`γ = 1`

### 色散与不稳定带

```
s* = M(q) (3a − ½ q²)        不稳定带 0 < q < √(6a)
```

离散时用 `q_d = 2 sin(q Δx/2) / Δx`，`M` 外侧的 `q²` 也换成 `q_{d,x}² + q_{d,y}²`。

## 数值方法

### JAM 求解器 `jam/jam_gas_film_2d.py`（`GasFilm2D.advance`）

迁移率**冻结在平膜**，因此线性算子在 Fourier 空间可**精确对角化消元**：

- `gain = (1 + ½Δt s) / (1 − ½Δt s)` 作用于 `u^n` 得 `base`
- `pressure = −Δt M / (1 − ½Δt s)`
- `a = 0` 时直接返回 `1 + base`，纯线性、精确

`a > 0` 时：

| 环节 | 做法 |
|---|---|
| 外层 | Newton 式迭代，≤ 8 次，残差容差 `2e-13` |
| 非线性余项 | `a·u²·(6 + u(8 + 3u)) / h³`，即 `a[(1+u)⁻³ − 1]` 扣除线性项 `−3au` 后的精确余项 |
| 解析雅可比 | `3a(1 − h⁻⁴)`（余项的导数） |
| 内层 | ≤ 12 次 **Richardson 定点迭代**，以平膜符号为预条件，**非矩阵求解**，容差 `2e-14` |
| 噪声 | 显式加 `√(2θΔt M) / (Δx (1 − half))`，逐模态开方；构造时校验 `half < 1` |

### Basilisk 求解器 `basilisk/gas_film_midpoint_2d.c`

- `qcc` 编译，含 `grid/multigrid.h`、`periodic(right)` / `periodic(top)`
- 用 `gas_fft_2d.h` 中**自带的 radix-2 二维 FFT**（改编自 `bm_fft1`，带列 stride）
- 符号与 JAM **完全一致**，但非线性用**纯定点迭代**（无雅可比），≤ 16 次，容差 `2e-13`
- 与 JAM 的逐点误差约 `1e-15`（`run_tcw.py` 断言 `< 1e-10`）

命令行 9 个参数：`N  L  a  theta  dt  steps  stride  noisy_steps`。
`N` 须为 `[16, 512]` 内的 2 的幂。

**二进制 I/O 协议**：

- stdin —— 先读 1 个初始厚度场（`N²` 个 double），随后每个 noisy step 读 1 个标准高斯场
- stdout —— 在 `t = 0`、step 1、每 `stride` 步、末步输出厚度帧
- 保护 —— `|H − 1| > 0.08` 或出现非有限值即退出（status 3）

## 关键假设

- 长波润滑近似
- 二维周期边界
- **冻结迁移率**（取平膜值），因此二维版**没有**乘性噪声的 Itô 漂移
- 范德华吸引以 `a(H⁻³ − 1)` 进入，保留**完全非线性**
- 无惯性、无重力

### 两种加噪协议

| 协议 | `noisy_steps` | 行为 |
|---|---|---|
| 持续加噪 | `= steps` | 每步新噪声场，谱趋向平衡 `S_on` |
| 仅首步加噪 | `= 1` | 自第 2 步起噪声项置零，`S_off = S(q,t0) e^{2s(t−t0)}`，`t0 = Δt` |

### 一维与二维的差异

二维主求解器冻结迁移率；**一维参考程序不冻结**：

- `jam/jam_gas_film.py` —— `h` 依赖的迁移率、面平均、完整 Itô 噪声 + 离散漂移，Newton + 解析雅可比
- `basilisk/gas_film.c` —— 支持 `3 × 2^m` 网格、参考毛细算子的精确指数传播子、Itô 漂移，输出 CSV 模态历史

## 程序清单

| 文件 | 作用 |
|---|---|
| `jam/jam_gas_film_2d.py` | 二维冻结迁移率隐式中点主求解器（解析雅可比） |
| `jam/jam_gas_film.py` | 一维参考求解器（非冻结迁移率 + 完整 Itô 漂移） |
| `basilisk/gas_film_midpoint_2d.c` | 二维 Basilisk 定点迭代求解器，与 JAM 逐点等价 |
| `basilisk/gas_fft_2d.h` | 自带 radix-2 二维 FFT |
| `basilisk/gas_film.c` | 一维 Basilisk 参考程序（指数传播子 + Itô 漂移） |
| `postprocess/run_tcw.py` | 向两个求解器传相同初态与随机场，做配对运行、Fourier 壳平均谱、计时基准 |
| `postprocess/tcw.ipynb` | 复现 TCW 主图 |
| `postprocess/正则模.ipynb` | 复现正则模主图 |
| `postprocess/plot_style.py` | 共享 matplotlib / LaTeX 样式 |
| `postprocess/data/validation_64.json` | 验证数据（含 (4,5) 模态对照） |
| `postprocess/data/normal_mode_2d*.npz` | 正则模数据 |
| `postprocess/data/tcw_64_continuous.csv` | 持续加噪 TCW 谱 |
| `postprocess/data/benchmark.json` | 计时基准 |

## 运行

### 依赖

`numpy`、`matplotlib`、`ipykernel`、LaTeX（`text.usetex`）、Jupyter 内核、Basilisk `qcc`。

```sh
python -m pip install -r requirements.txt

mkdir -p build
qcc -O3 -disable-dimensions -I"$PWD/basilisk" \
    basilisk/gas_film_midpoint_2d.c -o build/gas_film_midpoint_2d -lm

# 512² 算例，30 对轨迹；加 --benchmark 出计时
python postprocess/run_tcw.py build/gas_film_midpoint_2d runs/tcw_512 --n 512 --replicas 30
```

### 512² 算例的固定参数

`run_tcw.py` 内部固定 `GasFilm2D(n, 2n, 8., theta=1e-5)`（即 `a = 0`），对应：

- `L* = 1024`，`Δx* = 2`，`Δt* = 8`
- 160 步，每种协议 30 对轨迹（每对含 JAM 与 Basilisk）
- 波数上限 `|q| h0 ≤ π/6` 内共 **84** 个完整非零 Fourier 壳，
  由 `floor((π/6) L/(2π) − 0.5)` 得出

### 计时（外推）

本机 `512²` 网格每种协议实测 3 次、每次 32 步，按同一进程串行外推：

| 协议 | 墙钟 |
|---|---|
| 持续加噪 | ≈ 884 s（≈ 15 min） |
| 仅首步加噪 | ≈ 497 s（≈ 8 min） |

外推覆盖推进与噪声输入准备，完整输出与谱统计另有少量开销。

## 相关仓库

| 仓库 | 关系 |
|---|---|
| [supported-film-rupture](https://github.com/alpha1958627/supported-film-rupture) | 附壁膜（单自由面 + 固壁），迁移率为实空间局部 `m = h³` |
| [sle-tcw](https://github.com/alpha1958627/sle-tcw) | 附壁膜 SLE，含液滴与稀有事件 |
| [electric-sle](https://github.com/alpha1958627/electric-sle) | 电场驱动的薄膜 SLE |
