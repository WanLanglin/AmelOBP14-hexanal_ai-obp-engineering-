# AI-Guided Engineering of Insect Odorant Binding Proteins for Aldehyde VOC Detection

## 项目概述

利用计算蛋白质设计工具（RFdiffusion + ProteinMPNN），从蜜蜂气味结合蛋白 AmelOBP14 骨架出发，微调结合口袋以增强对脂质氧化醛类标志物（hexanal、nonanal、heptanal）的结合亲和力与选择性。应用场景覆盖肺癌呼气早筛和食品氧化变质检测。通过 GNINA 对接 + MD 多层计算筛选选出 top 5-10 候选序列，外包合成并用 1-NPN 荧光竞争法实验验证。

## 科学背景

### 为什么选 OBP？
- 昆虫 OBP 极小（~14 kDa, ~130 氨基酸），水溶性好，热稳定性极高（室温数月不降解）
- 不需要细胞膜环境（vs 嗅觉受体 GPCR），体外即可工作
- 已有大量实验验证：OBP + FET 可实现 sub-ppb 级 VOC 检测（Park TH 组, 2022-2024）
- 天然 OBP 能结合多种 VOC，但选择性差 → 这正是 AI 设计要解决的问题

### 为什么选醛类 VOC（hexanal/nonanal）？
- AmelOBP14 天然就结合 hexanal（Kd ~5-10 μM），有明确的优化基础
- Hexanal 是脂质氧化的"金标准"指标（Shahidi & Pegg 1994）
- 同时是肺癌呼气标志物中重复验证最多的 VOC 之一（Fuchs et al. 2010）
- 双应用场景：食品质量检测 + 无创癌症早筛，商业价值极高
- C5-C9 醛类均可测试，形成系统性阵列

### Phase 0 验证结果
- GNINA redocking 验证：小分子 VOC 对接 RMSD < 3Å 成功率 50%（4/8）
- 醛类靶点 Vina score（avg -4.25）显著优于负对照（avg -3.19），弱于已知结合物（avg -6.23）
- 结论：天然 OBP 弱结合醛类，**有约 2 kcal/mol 的 AI 优化空间**

### 现有工作的不足
- 目前 OBP 改造主要依赖传统方法（Rosetta、定点突变、MD 模拟）
- 尚无人系统地将 RFdiffusion/ProteinMPNN 应用于 OBP 工程
- Baker lab (2024) 已从零设计小分子传感器，但未针对 OBP 体系
- 这是本项目的差异化机会窗口

## 技术路线

### Phase 0: 计算方法验证（Benchmark）
**目标：** 证明我们的计算 pipeline 能回溯预测已知实验结果

1. 收集 Roque 组等已发表的 OBP 突变体结合数据（Kd 值）
2. 用我们的 pipeline 预测这些突变体的结合亲和力
3. 计算与实验值的相关性（Pearson r, Spearman ρ）
4. 如果相关性 < 0.5，调整 pipeline 参数后重试

### Phase 1: 结合口袋设计与序列优化
**目标：** 产出 top 5-10 高可信度候选序列

起点蛋白：AmelOBP14（蜜蜂，PDB 3S0D/3S0E，1.24-1.60Å 分辨率）
靶点分子：hexanal (PubChem CID 6184)、nonanal (CID 31289)、heptanal (CID 8130)

5 层筛选 Pipeline：
```
第 1 层：RFdiffusion 微调口袋几何形状（~1000 个骨架候选）
    ↓  过滤：口袋体积/形状匹配
第 2 层：ProteinMPNN 设计序列（每个骨架 ~10 序列 → ~3000 候选）
    ↓  过滤：序列恢复率 + ESMFold 折叠验证（剩 ~300）
第 3 层：DiffDock / AutoDock Vina 对接打分（剩 ~50）
    ↓  同时做正筛选（尸胺）和负筛选（己胺、丁胺等干扰物）
第 4 层：MD 模拟 50-100 ns + MM-GBSA 自由能计算（剩 ~10-15）
    ↓  评估结合稳定性 + 构象变化幅度
第 5 层：FEP 自由能微扰（剩 ~5-10）
    ↓  精算 ΔΔG，排名最终候选
```

选择性设计策略：
- 正筛选：最大化 OBP-hexanal 结合亲和力（目标 Vina score < -6.0）
- 负筛选：同时评估对 ethanol、acetone 等常见干扰 VOC 的结合
- 优化目标：最大化 ΔΔG = ΔG(hexanal) - ΔG(off-targets)

### Phase 1.5: Baseline 实验（与计算并行）
**目标：** 验证实验流程可行性，获取天然 OBP baseline 数据

- 购买商用 pOBP（猪 OBP）+ 1-NPN 荧光探针 + hexanal/nonanal
- 用 1-NPN 竞争结合法（Campanacci et al. 2001）测天然 pOBP 对醛类的 Kd
- 设备：荧光分光光度计/酶标仪
- 预算：~$300-500，1-2 周出数据
- 产出：天然 OBP baseline Kd，同时验证实验方法

### Phase 2: 外包合成与实验验证
**目标：** 验证 AI 设计是否提升了结合亲和力

- 外包方：GenScript / Twist Bioscience（基因合成 + 大肠杆菌表达 + 纯化）
- 合成 top 5 设计突变体，~$800-1500/蛋白
- 实验：
  - 1-NPN 荧光竞争法测 Kd（与 baseline 同方法直接对比）
  - ITC（等温滴定量热法）测热力学参数（可选）
  - 交叉反应性测试（选择性验证）
- 预期：top 5 中至少 1-2 个候选 Kd 比天然 OBP 提升 5-10 倍

### Phase 3: 传感器原型（条件成熟时）
- 荧光路线：OBP-荧光蛋白融合体，结合 VOC 时荧光变化
- 电子路线：OBP 固定在 GFET 上，结合产生电信号
- 需要与传感器实验室合作

## 核心工具栈

| 工具 | 用途 | 角色 |
|------|------|------|
| RFdiffusion | 微调结合口袋几何形状 | 核心设计 |
| ProteinMPNN | 在新骨架上设计氨基酸序列 | 核心设计 |
| ESMFold / AlphaFold 2 | 验证设计序列能否正确折叠 | 折叠验证 |
| DiffDock / AutoDock Vina | 蛋白质-VOC 对接打分 | 结合预测 |
| OpenMM / GROMACS | 分子动力学模拟 | 稳定性验证 |
| gmx_MMPBSA | MM-GBSA 自由能计算 | 亲和力排名 |
| AlphaFold 2-multimer | 预测 OBP-荧光蛋白融合结构 | Phase 3 辅助 |

## 预期成果

1. **方法论贡献：** 建立 RFdiffusion → ProteinMPNN → DiffDock → MD → FEP 的 OBP 设计流水线
2. **生物学贡献：** 产出经实验验证的高亲和力/高选择性 OBP 突变体
3. **应用价值：** 食品腐败检测传感器的蛋白质识别元件

## 成功概率评估

- top 5 中至少 1 个亲和力提升 ≥5 倍：**65-75%**
- 如合成 top 10：**80-85%**
- 依据：
  - 天然 OBP 已弱结合 hexanal（Kd ~5-10 μM），只需微调而非大改
  - GNINA 对接验证可用（小分子醛类 RMSD < 3Å）
  - 从已有骨架出发 + 多层筛选交叉验证

## 预算总览

| 阶段 | 内容 | 费用 | 时间 |
|------|------|------|------|
| Phase 0 | 计算验证（已完成） | ~$50 (Colab) | 1 周 |
| Phase 1 | 计算设计（5080 GPU） | 电费 | 2-3 周 |
| Phase 1.5 | Baseline 实验 | ~$500 | 1-2 周 |
| Phase 2 | 合成 5 个突变体 | ~$5000-7500 | 3-4 周 |
| **总计** | | **~$6000-8000** | **~8-10 周** |

## 关键参考文献

- Watson JL et al. "De novo protein design with RFdiffusion." Nature, 2023.
- Dauparas J et al. "Robust deep learning-based protein sequence design using ProteinMPNN." Science, 2022.
- Abramson J et al. "Accurate structure prediction of biomolecular interactions with AlphaFold 3." Nature, 2024.
- Barbosa AJM et al. "Fluorescence-based biosensor using mutant OBPs for food spoilage VOCs." ACS Sensors, 2022.
- Son M et al. "Bioelectronic nose using OBP-derived peptide for milk freshness." Analytical Chemistry, 2022.
- Kwon OS et al. "Ultrasensitive detection of explosive vapors using GFET + insect OBPs." Nano Letters, 2022-23.
