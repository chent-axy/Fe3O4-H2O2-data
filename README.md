# Fe₃O₄(001) 表面活化 H₂O₂ 的结构与计算数据

本仓库对应结构化学课程论文《四氧化三铁表面活化过氧化氢时的配位变化与质子重排》。在同一含一分子水的 SCV 重构表面上，比较吸附态 R、候选铁氧中间体 I 和双羟基态 P1。公开 VASP 结构提供理论参照，本地 CP2K 弛豫结构用于测量和作图。

| 构型 | 公开参照 | 本地弛豫结构 | 最后一次几何更新 | O96–O97 / Å | Fe1–O96 / Å | Fe1 配位数 |
|---|---|---|---|---:|---:|---:|
| R | [VASP](data/VASP_R.cif) | [CP2K](data/CP2K_R.cif) | [R-g037](cp2k/round5/jobs/R-g037) | 1.471 | 3.424 | 5 |
| I | [VASP](data/VASP_I.cif) | [CP2K](data/CP2K_I.cif) | [I-g001](cp2k/round6/jobs/I-g001) | 2.655 | 1.677 | 6 |
| P1 | [VASP](data/VASP_P1.cif) | [CP2K](data/CP2K_P1.cif) | [P1-g033](cp2k/round5/jobs/P1-g033) | 2.550 | 1.797 | 6 |

表中数值取自 CP2K 末态。各结构沿用同一套 102 个原子的全局编号，从 1 开始。Fe1 和 Fe14 为表面位点。O96、O97、H99、H102 来自 H₂O₂，O98、H100、H101 来自水。距离按最小镜像计算，Fe1 的配位截断为 2.50 Å。吸附态中 O41 的最近镜像位于相邻晶胞。

## 从论文查找数据

| 位置 | 对应文件 |
|---|---|
| 表 1、表 2 | [原始 CONTCAR 与 INCAR](vasp)、[六份带位点编号的 CIF](data) |
| 图 1、图 2 | [反应位点](figures/sites.pdf)、[配位多面体](figures/shells.pdf)、[六张原始视图](figures) |
| 表 3、五配位指数 | [近邻次序与距离](data/neighbours.csv)、[配位角及质子桥角](data/angles.csv) |
| 表 4、图 3 | [18 项理论距离与偏差](data/distances.csv)、[距离对照图](figures/distances.pdf) |
| 第 4.2 节 | [单点能量](cp2k/round7/tables/jobs.csv)、[分支能差](cp2k/round7/tables/pairs.csv)、[分层效应](cp2k/round7/tables/effects.csv) |

## 复核数据

在仓库根目录使用 Python 3.10 或更高版本执行以下命令。

```bash
python -m pip install ase numpy matplotlib
python verify.py
```

`verify.py` 对照原始坐标核验六份 CIF，检查 18 份 CP2K 输入的摘要、坐标及输出能量，在临时目录重算三张几何表，并用八个单点重算交叉对照。六组原子对在三态中的平均绝对相对偏差为 0.96%，最大值为 3.03%，分母为相应的 VASP 理论距离。

运行 `python measure.py` 可重写三张几何表和图 3。图 1、图 2 的归档 PNG 及拼版 PDF 可直接查看。采图脚本 `capture.py` 使用 Windows Edge 和 [DFTViz](https://github.com/chent-axy/DTFViz)，在环境变量 `DFTVIZ_DIR` 中指定含 `structure.py` 的本地目录，安装对应软件依赖后运行 `python -B capture.py`。默认查找同级目录 `../DTFViz`。图中颜色、相机、周期近邻展开及配位多面体的辅助棱由采图脚本设置。

## 本地计算记录

[作业索引](cp2k/index.csv) 列出轮次、作业名、初猜来源、总能量（Ha）、自洽步数、警告数及输入和初猜的 SHA-256 摘要。各作业目录含 `run.inp`、`start.xyz`、`run.out`。外部优化器逐步调用 CP2K 的 `ENERGY_FORCE`，因此每个 `start.xyz` 是该次单点实际使用的结构。能量以同目录 `run.out` 中 `ENERGY|` 行为准，XYZ 注释可能沿用前一步信息。日志略去本机账号、主机、进程和路径字段。仓库提供数值复核所需的数据，二进制重启波函数及 CP2K 运行环境另需准备。

- [第五轮](cp2k/round5) 收录 R、I、P1 的弛豫轨迹、试步记录及力检查。R 首次复核的最大力分量偏大，保留 `R-final`、`R-repeat1`、`R-repeat2` 三次记录，末次复核采用 `R-repeat2`。P1 采用 `P1-final`。
- [第六轮](cp2k/round6) 收录 I 的续算、末态复核与两组原始插值单点。I 在固定偶极参考面 26.85 Å 下续算至 `I-g001`，同坐标复核为 `I-final`。
- [第七轮](cp2k/round7) 收录两个交叉几何的四个新增单点。按起始 R 中的高度划分深层晶格原子（z < 8.9 Å，共 42 个），其余 60 个原子归入反应面。`upper`、`deep` 分别表示两组坐标取自 RI-38 或 RI-40。

所选弛豫末态与分支计算使用 CP2K 2026.2，移植了 [Γ 点 Löwdin 力修正](https://github.com/cp2k/cp2k/commit/617be45fc17049d0e3d662055d936478c44379d8)。计算采用 UKS、PBE+U（Fe 的 U−J 为 3.8 eV）、D3、450/40 Ry、净电荷 0、多重度 61。具体设置见各作业输入。

交叉对照中 ΔE = E(new) − E(I)，负值表示正向新解更低。此处 I 标记反向初猜的来源。按原计算的换算系数 1 Ha = 27211.3838565563 meV，从 38 换至 40，仅换深层使 ΔE 平均增加 26.34 meV，仅换反应面使其平均增加 0.82 meV。这些数值描述固定插值几何上的电子解排序，反应势垒仍需路径优化及振动核验。

## 公开数据来源与署名

Sanchez, V. M., Lima Jr, E., Grassano, J. S., Lustemberg, P. G., Morales Ovalle, M. A., Vasquez Mansilla, M., Daneri, J., Estrin, D., Winkler, E., & Ganduglia-Pirovano, M. V. (2025). *Structures for “Fenton-like Reactivity on Fe₃O₄ Nanozymes Driven by Charge Transfer and Interfacial Water”*. Zenodo. [原始数据](https://doi.org/10.5281/zenodo.17406050) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) · [对应论文](https://doi.org/10.1002/smll.202507717)

`vasp/` 保留数据集 `STRs.zip` 中 `STRs/{R,I,P1}/1w/` 的原始 `CONTCAR.txt` 和 `INCAR.txt`。`data/VASP_*.cif` 为本项目转换并添加全局标签的副本。`data/CP2K_*.cif`、本地计算记录、几何测量和图表由本项目基于这些起始结构生成。引用公开结构时请保留原作者、数据 DOI、许可链接及改动说明。
