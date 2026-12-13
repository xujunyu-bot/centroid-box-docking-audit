# S06 M4 六字段编码规则 v1.2（裁定版）

- **冻结时间**：2026-12-12（Asia/Shanghai）
- **裁决人**：lead（S06 主编码员 / 本项目负责人）
- **依据的一致性报告**：`output/kappa_v11_report.md`（v1.1 规则下 6 篇 × 6 字段 = 36 判定：B2↔D 逐字段 Cohen κ = F1 1.000、F2 1.000、F3 不可估、F4 1.000、F5 不可估、F6 0.667，池化 0.9391；三编码员 Fleiss κ = 0.8356；不一致 4 格）
- **前序版本**：v1.0（六字段冻结口径，见 `output/extraction_notes.md` 与 `literature_sample.xlsx` 的 `field_definitions` 表）→ v1.1（边界澄清，`output/coding_rules_v1.1.md`）→ **v1.2（本文件）**
- **本版性质**：不改字段定义、不改阈值、不改满分、不改 evidence 规则；只把 v1.1 判定路径未覆盖/易误判的边界写成**裁定条款**（§1.4、§2.5、§3.5、§4.4、§4.5、§5.4、§6.4、§6.5），并记录裁定实例。v1.2 与 v1.1 冲突处以本文件为准。

## 0. 总则（与 v1.1 相同）

只认正文（Methods / Results / 表 1–5）；只在补充材料出现的内容不计分（F2、F6 记 0.5 并在 evidence 注 `in supplementary only`）；正文完全未提 = `NOT REPORTED` = 0。evidence 必须为正文英文原文短摘录（≤120 字符），逐字可 grep。**Results 段对"结合发生在某口袋"的事后叙述不构成位点定义（见 §6.5）。**

## 1. F1 软件与版本（0–1）

判定路径：
1. 正文出现「对接引擎 + 版本号」（如 `AutoDock Vina 1.2.5`、`AutoDock 4.2.6`、`Glide 9.5`、`LeDock 1.0`）→ **1**。
2. 只写引擎无版本；或只写前处理工具版本（AutoDockTools 1.5.7 / MGLTools / PyMOL / Discovery Studio）→ **0**。
3. 版本号明显不存在（如 Vina 1.5.2）仍按「写了版本」记 1，但在 `notes` 标 `version_implausible`，进入 S12 版本可信度敏感性分析。
4. **【v1.2 裁定用例】** Guo G 2026（PMID 42123407）"AutoDock Vina (v 1.5.2)"：Vina 发行序列为 1.1.1 / 1.1.2 / 1.2.0 / 1.2.5 等，1.5.2 不存在 → **记 1 + `version_implausible`**，不降分；S12 敏感性分析单列该篇（三编码员一致 1，不构成 κ 分歧）。

## 2. F2 盒心与尺寸（0–1）

判定路径（三步，先看有没有盒）：
1. 盲对接（blind docking）或无任何盒信息 → **0**。
2. 同时满足「盒心可指认」且「尺寸有数值」→ **1**。
   - 盒心可指认 = 给出数字坐标；或写明由**某可指认对象**定心（具体残基编号 / 具体晶体配体名或 CCD 码 / 具体 PDB ID）。
   - 尺寸有数值 = 给出 x×y×z（Å）或明确边长。
3. 只满足其一（常见：给了 25×25×25 Å 但盒心只写 `substrate-binding pocket` / `active site` / `crystallographic coordinates of binding site` 而无法指认到具体残基或配体）→ **0.5**。
4. 只写「centered on the binding site」既无坐标也无尺寸 → **0**。
5. **【v1.2 裁定】"0.5 vs 1"之争一律 0.5，不得因有盒长单独升 1。** 盒心若只给口袋名 / 晶体坐标 / "被删除的原生配体所在腔体"而无残基编号、配体名、CCD 或 PDB ID，即属"盒心不可指认"，即使有 x×y×z 也只给 **0.5**（裁定实例：Zuo A 2026 `substrate-binding pocket` + 25×25×25 Å、Souza JADCR 2025 `crystallographic coordinates of … binding site` + 15×15×15 Å，三编码员一致 0.5，v1.2 固化为 0.5）。
6. **【v1.2 新增·逆情形】盒心半可指认（"removed the original ligand … active center"之类）但无配体名/CCD/PDB ID、且无任何盒尺寸 → 走 §2.1 记 0。** 裁定实例：Guo G 2026（全文无 grid box 参数）→ **0**。

## 3. F3 阳性对照重对接（0–2）

判定路径：
1. 报告**原生配体（native/crystal ligand）再对接**的 RMSD 数值 + 阈值 → **2**。
2. 报告原生配体再对接 RMSD 数值、无阈值 → **1**。
3. 无原生配体再对接 RMSD；或 RMSD 只用于「选姿/聚类/筛选」（如 `poses with RMSD ≤ 2 Å were selected`）→ **0**（v1.0 案例 4 的宽松判定作废）。
4. 只给「已知配体结合能」而无 RMSD → **0**。
5. **【v1.2 裁定用例】** Souza JADCR 2025：`The most stable binding conformations were selected based on root-mean-square deviation (RMSD) values ≤ 2.0 Å` 属 §3.3 选姿阈值；与 native ligand 只有结合能对比（−6.7 vs −5.9 kcal/mol）→ **0**。本 6 篇样本 F3 全为 0，三编码员零方差，**加权 κ 不可估**（在报告里用一致率 6/6 表述，不虚报 κ）。

## 4. F4 配体质子化/电荷（0–1）

判定路径：
1. 明确质子化状态 / pH（`pH 7.4`、`deprotonated`、`neutralized`）或明确电荷模型（`Gasteiger charges`、`AM1-BCC`、`MMFF94 charges`）→ **1**。
2. 只写「加氢 / hydrogen addition / hydrogenated」→ **0**（加氢 ≠ 质子化状态或电荷模型）。
3. 只写软件名（Discovery Studio / AutoDockTools）→ **0**。
4. **【v1.2 裁定·`md_section_charge`】对接段未写电荷处理，但正文（同一对接/MD 方法节或 MD 参数化节）给出具名电荷方法（RESP / AM1-BCC / Gasteiger 等）→ 记 1，并在 `notes` 标 `md_section_charge`**；S12 敏感性分析把"对接前处理明确电荷模型"与"仅 MD 段电荷模型"分开报告，防止把 MD 设置误读为对接前处理质量。裁定实例：Ren W 2026（PMID 43021992）`ligand charges calculated by the RESP method` → **1 + `md_section_charge`**（推翻编码员 B 的 0；B2/D 的 1 采纳）。
5. **【v1.2 裁定·软件能力句不算】** 只出现"软件允许做 charge operations"之类的**软件功能描述**，既无具名电荷模型、也无 pH/质子化状态 → **0**。裁定实例：Zhang Y 2026（PMID 41828402）`The Autodock software allows one to store the Binding Energy data, export the docking file, perform molecular docking, hydrogenation, and charge operations on compounds and proteins` → **0**（三编码员一致）。

## 5. F5 受体装配（0–1）

判定路径：
1. 明确装配处理：单体/多聚体选择、保留或删除哪些链、界面链处理、跨膜段截断、缺失残基建模 → **1**。
2. 只写「结构来自 PDB / 从 RCSB 下载 / 用某 PDB ID」→ **0**。
3. 只写去水、去配体、加氢 → **0**（这些归 F2/F4 相关前处理，不算装配决策）。
4. **【v1.2 裁定用例】** 多亚基受体（如 Souza JADCR 2025 的 NMDAR/GRIN1）若正文未交代所用结构保留哪些链、是否取单体 → 仍记 **0**；"结构天然是多聚体"不构成装配描述。本 6 篇 F5 全为 0，三编码员零方差，κ 不可估（报一致率 6/6）。

## 6. F6 位点定义来源（0–1）

判定路径：
1. 明确、**可指认**的来源：共晶配体名或 CCD 码、PDB 注释位点、具名预测工具（P2Rank / fpocket / AlphaFold-ligand / SiteMap 等）→ **1**。
2. 只给「活性位点 / 底物口袋 / 结合口袋 / 晶体坐标」等命名，但**未指认任何配体、CCD、PDB ID 或工具** → **0.5**（`named_pocket_only`）。
3. 未提 → **0**。
4. **【v1.2 裁定】"0.5 vs 1"之争一律 0.5。** 以共晶配体定心但**未具名**（无配体名/CCD/PDB ID）→ **0.5**，不上调为 1。裁定实例：Guo G 2026 `The original ligand of the target proteins active center was removed` → **0.5**（编码员 B 的 1 驳回）。
5. **【v1.2 裁定·Results 事后叙述不算】** Results 中"配体结合于某蛋白的 binding pocket 并形成氢键"之类句子不是位点定义 → 记 **0**（`NOT REPORTED`）。裁定实例：Yuan Y 2025（PMID 40303931）`ART formed multiple hydrogen bonds within the binding pockets of certain target proteins` 出自 Results（:74），Methods 无任何位点来源 → **0**（编码员 D 的 0.5 驳回）。

## 7. 复算与产出

- 总分 = F1+F2+F3+F4+F5+F6（**0–6**，每个字段 0 / 0.5 / 1；F3 为二值：full=1、absent=0）。
  （旧 v1.0 的 0–12 / F3 权重 2 口径已废止，不得再用于统计或作图。）
- 编码输出：v1.2 起使用 `recheck_v12_<coder>.csv`（列同 v1.1）；一致性按 `kappa_v11_report.md` 的方法复算（`code/06_kappa_v11.py`）。
- v1.1 已完成的 6 篇编码**不重抽**：仅按本文件 §1.4/§2.6/§4.4/§6.4/§6.5 的裁定值更新最终分（结果见 `kappa_v11_report.md` §4 表）。
- 30 篇首遍表（`literature_sample_v1.1.csv`）是否按 v1.2 回填，由 lead 决定；回填影响见 `kappa_v11_report.md` §6 第 4 条（Zuo F6 0→0.5、Guo F6 0→0.5、Ren F4 0→1，其余不变）。**未获指示前不得改动该文件。**
- 结论口径：κ≥0.6 视为规则可复现（v1.1 已达标：池化 0.939 / Fleiss 0.836）；v1.2 只收敛残余边界，不重开规则设计。

## 8. 版本变更记录

| 版本 | 日期 | 变更 | 触发 |
|---|---|---|---|
| v1.0 | 2026-12-12 | 六字段冻结口径 | 抽样设计 |
| v1.1 | 2026-12-12 | 澄清 F1/F2/F3/F4/F5/F6 判定路径（三步式），不改阈值 | v1.0 下 B↔A κ=0.398 < 0.6 |
| **v1.2** | **2026-12-12** | 新增 §1.4（Guo 版本不可信仍记 1）、§2.5（F2 0.5↔1 一律 0.5）、§2.6（盒心半可指认+无尺寸 → 0）、§3.5（选姿 RMSD 用例）、§4.4（MD 段电荷模型记 1 标 `md_section_charge`）、§4.5（软件能力句 → 0）、§5.4（多亚基未写装配仍 0）、§6.4（共晶配体未具名 → 0.5）、§6.5（Results 事后叙述 → 0）；§7 产出与回填规则 | v1.1 下 36 判定仍有 4 格分歧（`kappa_v11_report.md`） |

裁定清单（v1.2 冻结值，6 篇）：Yuan 0 / Zuo 2 / Zhang 1 / Guo 1.5 / Souza 2 / Ren 1；均值 1.25 / 12。
