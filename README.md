# auxetic-transferability — 受控 QE 输入与 CI 工作流

配套论文《Auxetic labels are outputs of the calculation protocol: a cross-database audit and a controlled ladder over k-grid, smearing, strain amplitude and ion relaxation》的 Quantum ESPRESSO 输入与 GitHub Actions 工作流。

仓库只存输入与工作流定义，输出以 CI artifact 形式取回，不进版本库。归档输出、汇总脚本与跨库配对表见 Zenodo，concept DOI `10.5281/zenodo.24309576`，总是指向最新版。

## 层级

以 `plan/jobs.json` 为准，共 **153 个作业**。

| 层 | 内容 | job 数 |
|---|---|---|
| A | HfRh：k 20³ / 24³ 展宽 0.010；k24 PBEsol；k24 h = 0.001；k24 结构弛豫及弛豫胞对照 | 11 |
| B | BN / HfAl / SnS / Zr₂Cu（6 个 Voigt 模式）与 InP（2 个），k = 6³ / 12³ / 16³ | 78 |
| C | 同上 5 个材料，k = 24³ | 26 |
| D | InP 弛豫离子单点（εxx / εyy / εzz / εyz，±1%） | 5 |
| E | SnS 原始 Pnma 胞 k 12×12×8 复跑 | 6 |
| F | SnS 固定占据（`occupations='fixed'`）对照 | 6 |
| G | SnS 零应变校验点（MP 胞、vc-relax 胞、k12 检查） | 3 |
| H | SnS vc-relax 平衡胞 k6 / k12 / k16 三档 × 6 模式 | 18 |
| 合计 |  | **153** |

A–D 四层合计 **120 个作业**，这是论文里的计划数。E–H 四层 33 个作业是 SnS 晶胞修复与校验，2026-11-22 之后追加。

## 归档口径

A–D 的 120 个作业里回来 **108 个**，在 Zenodo 包里占 **129 个输出目录、217 个 `.out` 文件**（108 个 `m.out`、108 个 `p.out`、1 个 `r.out`）。差额与拆分逐条写在 Zenodo 包的 `MISSING.md`。

- 缺 12 个：HfAl 24³ 与 SnS 24³ 各 6 个，均因单作业撞到 350 分钟时限，没有产出 artifact。
- 19 个作业按 ±h 拆成两半上传，占 38 个目录；其中 2 个作业（`B_hfal_k16_d020_pbe_j4`、`B_sns_k16_d020_pbe_j5`）另有合并目录，属残缺输出，对应正文里"该格沿用表值"的两处。
- E–H 层的 33 个作业不产出 artifact，结果以纯文本应力表 `qe_controlled/sns_k_ladder_2026-11-22.txt` 存放。

论文正文与 Zenodo 元数据统一按这个口径写：**计划 120、归档 108、目录 129、`.out` 217**。不要引用某个单次 run 页面上的 artifact 计数——那是某一次触发的结果，不是计划的规模。

## 执行环境

计算分散在三处，输出最后都汇进 Zenodo 包；仓库只存 GitHub Actions 那批的输入。

| 平台 | 跑了什么 | 输入 / 输出在哪 |
|---|---|---|
| 本机（Windows，Python 3.12 + pymatgen） | 结构准备、跨库统计、k24 参考单点、后处理 | 脚本在 Zenodo 的 `analysis_scripts/` |
| Google Colab | 2026-11-15 那批（NbN 与 HfRh，k6 / k12 / k16）、11-17 上午 HfRh 展宽 0.02 的 k20 / k24、PBE 与 PBEsol 泛函对照 | 笔记本由 Zenodo 的 `analysis_scripts/_mk_qe_*.py` 生成（含 PRESEED，可在新 runtime 续跑）；结果按批次存 `qe_controlled/qe_2026-11-15/`、`qe_2026-11-17_k24/`、`pbesol/`，不进本仓库 |
| GitHub Actions | A–D 层 120 个作业（回来 108 个）、E–H 层 33 个 SnS 修复作业 | 输入在本仓库 `runs/`，输出为 CI artifact，归档成 Zenodo 的 `qe_controlled/artifacts/` 与纯文本应力表 |

因此"仓库只存输入"应读作"只存 Actions 那批的输入"：Colab 那批的输入是笔记本里的 `pw.x` 输入块，随 Zenodo 的生成脚本走。11-16 的 k24 段与 11-17 下午展宽 0.015 那组的平台待核，核完再补进上表。

## 计算约定

与 `03_程序/qe_k24_strain.ipynb` 完全一致，保证新旧数字可直接同表。

- `eps[j,j] = s*h`（j=0,1,2，单轴），`eps[k,l] = 0.5*s*h`（j=3,4,5，剪切），`cell' = cell @ (I + eps)`，`h = 0.01`
- `C[:, j] = (σ(+) − σ(−)) / (2h)`，`σ = −0.1 × QE 应力`（kbar → GPa，压为正取反）
- 立方只跑 j=0（C11/C12）与 j=3（C44），其余晶系跑 6 个 Voigt 模式
- 固定离子 `calculation='scf'`；`ecutwfc 60 / ecutrho 480`；`smearing='mv', degauss=0.020`（A 层 0.010 两档）；`conv_thr 1e-8`；`disk_io='none'`
- 赝势统一 PSLibrary 1.0.0 的 PBE 版，运行时从官方站点下载，不入库

## 运行

Actions → **QE SCF** → Run workflow：

- `plan`：层字母 `A`–`H` 或 `ALL`（workflow 描述里只写了 A/B/C/ALL，但 `make_matrix.py` 按 `layer` 字段过滤，D–H 同样可用）
- `only`：可选子串过滤，如 `_k24_`、`_sns_`
- `max_parallel`：默认 20（免费账户上限）
- `side`：`both` / `m` / `p`——**这个开关就是 129 个目录的来源**。`timeout-minutes: 350`，接近上限的作业改成只跑单侧，artifact 名随之变成 `job_m` / `job_p`，于是 19 个作业各占两个目录

结果：每个 artifact 对应一个作业（或一个作业的一侧），内含 `m.out` / `p.out`。上传步骤是 `if: always()`，但作业被 timeout 杀掉时来不及上传——上面 12 个缺号就是这么来的。

## 本地脚本

```
python scripts/fetch_structures.py   # 从 MP 取常规胞（需 D:\aiwork\cail\.mp_key）
python scripts/gen_inputs.py         # 生成 runs/ 与 plan/jobs.json
python scripts/gen_relax_jobs.py     # 生成 D 层弛豫离子单点
python scripts/make_matrix.py --plan A
python scripts/parse_results.py      # 汇总 artifact → results/qe_summary.csv
python scripts/fetch_artifacts.py    # 从 Actions 批量取回 artifact
```

## 引用

数据与代码：Tian, Y. *Auxetic labels as outputs of the calculation protocol: dataset and code (v4.0)*. Zenodo. `10.5281/zenodo.24309576`

论文：Tian, Y. *Auxetic labels are outputs of the calculation protocol: a cross-database audit and a controlled ladder over k-grid, smearing, strain amplitude and ion relaxation*（投稿中）
