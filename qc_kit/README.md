# qc_kit｜对接四联指标可复现工具包

> 状态：**v0.1.0（S07 验收通过，2026-12-12）**。来源：`27.N1p_对接协议静默失效与QC审计` 项目的一次性复算脚本，按 S07 闸门拆成可安装的最小资产。

它把下面四件事从"某个课题组的脚本"变成"别人能跑、能对照、能引用"：

| 模块 | 输入 | 输出字段 | 判读规则（冻结） |
|---|---|---|---|
| `box_geometry.py` | 受体 PDBQT（Vina）+ 可选已知位点配体 | `centre_x/y/z, cover_pct, cover_all_pct, site_d, site_max, in_box` | 盒心 = 受体全部原子几何中心；`cover_pct` = 盒心 15 Å 内重原子占比；`site_d` = 位点配体重原子质心到盒心距离；`site_max` = 位点配体最远重原子距离；`site_max≤15 Å` 才算位点在盒内。`cover<30%` 只覆盖局部，`>70%` 盒相对受体过小，`site_d>15` 盒外，`site_max>15` 位点被切边 |
| `pose_rmsd.py` | 两个同分子 pose | `rmsd_sym, rmsd_raw, n_atoms, n_matches, method` | **参考系直接距离，不做任何叠合**；对称等价原子由"全原子/全键泛化"子结构匹配取最小 RMSD；不同分子返回不可计算，不硬算 |
| `assembly_audit.py` | 源晶体 PDB + 受体 PDBQT +（可选）位点配体 | `chains_in_file, chains_in_receptor, assembly, interface_cut, judgement` | 源 PDB 有链、受体里缺失 → `interface_cut`；缺失链距位点 ≤10 Å → "界面可能被删掉" |
| `positive_control.py` | 受体 + 共晶配体 + 重对接 pose | `pc_rmsd, pc_threshold(2.0), pass` | 重对接 RMSD >2 Å 说明该靶点上协议无法自证，任何"无命中"结论不可解释 |
| `cli.py` | `cases.csv` 一条命令 | `qc_summary.csv`（字段见下） | `run` 跑全部 case；`selftest` 与冻结期望逐项比对 |

## 安装

```bash
# 干净环境
python -m venv venv && . venv/Scripts/activate    # Windows
pip install -e .
# 只有算 pose RMSD / 阳性对照才需要 RDKit
pip install -e ".[rdkit]"
```

依赖：Python ≥3.9，标准库即可跑 box/assembly；RDKit 仅用于 `pose_rmsd` / `positive_control`（缺 RDKit 时这两项返回 `None` + 说明，不报错）。

## 数据路径

包内不放受体。`cases.csv` 里的相对路径按 `$QC_KIT_DATA` 解析（默认当前目录）：

```bash
export QC_KIT_DATA=/path/to/docking/output   # 含 receptors/ 与 _gate1/crystal/
```

## 一条命令跑通

```bash
qc-kit run --cases examples/inputs/cases_17.csv --out out/
qc-kit selftest --cases examples/inputs/cases_17.csv \
                 --expected examples/expected/table1_expected.csv --out out/
qc-kit selftest --cases examples/inputs/cases_positive_control.csv \
                 --expected examples/expected/positive_control_expected.csv --out out_pc/
```

`examples/inputs/cases_17.csv`：17 个 N1p 靶点的受体与晶体配体；
`examples/expected/table1_expected.csv`：冻结的盒几何期望值（与审计报告 Table 1 同源）；
`cases_positive_control.csv`：阳性对照两组——ID8 自比对（期望 0.000 Å）与 mefenamate 对 ID8（期望"不可计算"，因为两者重原子数 17 vs 18，不是同一分子）。

## `qc_summary.csv` 字段

`case_id, gene, pdb_id, n_receptor_atoms, n_receptor_heavy, centre_x, centre_y, centre_z, cover_pct, cover_all_pct, site_n_atoms, site_d, site_max, in_box, geometry_judgement, assembly, chains_in_file, interface_cut, assembly_judgement, pc_rmsd, pc_pass, pc_note`

- `cover_pct` 为**重原子**口径（与审计主表一致）；`cover_all_pct` 为全原子口径，仅作对照。
- 无位点配体的 case：`site_d/site_max/in_box` 留空，`geometry_judgement = "undefined: no drug-like site ligand"`——**不伪造距离**。
- `in_box` 严格按 `site_max ≤ 15 Å`（15 Å 为冻结阈值）。

## 局限（务必读）

1. **同分子前提**：`pose_rmsd`/`positive_control` 要求两个文件是同一分子（重原子组成一致）。组成不同直接返回不可计算——本包不做元素替换或原子删减的"近似对齐"。审计中 PTGS2 的 mefenamate 重对接就因此被判"不可计算"：Vina 输入配体只有 14 个碳，而晶体 ID8 有 15 个碳。
2. **受体坐标必须与对接时一致**：盒心取 PDBQT 全部原子中心，换一个受体准备（加氢/去水/截链）盒心会移动；请固定受体文件。
3. **assembly 是启发式**：只数链与距离，不做界面埋藏面积计算；"界面可能被删"需要人工确认。
4. **不评估打分函数、不重对接、不判断化合物活性**：只看搜索空间与位姿几何。
5. **RDKit 读取器**：Vina/OpenBabel 写的 SDF 可能带非 UTF-8 标题行或多模型，本包按首个 `$$$$` 块解析、去氢后匹配。

## 许可证

MIT，见 `LICENSE`。

## 出处

本包由 `27.N1p_对接协议静默失效与QC审计`（2026-12-12）的 S07 步骤拆出；数值口径与该项目 `00_SOP/protocol.md`、`log/stepS04.md`–`log/stepS08.md` 一致。
