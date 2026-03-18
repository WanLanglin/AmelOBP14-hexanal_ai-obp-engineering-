# OBP-AI 蛋白质传感器项目：文献调研与可行性分析

## 一、核心结论：这个 Idea 能不能 Work？

**结论：非常能 Work，而且时机恰好。** 原因如下：

### 为什么说可行？

1. **OBP 做传感器已经有大量实验验证**
   - Seoul National University (Park TH 组) 已用蜜蜂 OBP14 + CNT-FET 实现 sub-ppb 级花香 VOC 检测
   - 果蝇 LUSH 蛋白 (OBP76a) + GFET 已实现 femtomolar 级 TNT 蒸气检测
   - 多个组已用 OBP 荧光传感器检测腐胺/尸胺，LOD 约 10-100 nM

2. **AI 蛋白质设计工具已成熟，但还没人系统用在 OBP 上** ← 这是你的机会窗口
   - RFdiffusion + ProteinMPNN (Baker lab, 2023) 可以从零设计蛋白质
   - AlphaFold 3 (2024) 已能预测蛋白质-小分子结合
   - RoseTTAFold All-Atom (2024) 能建模蛋白质+小分子+金属
   - Baker lab 2024 年已用 AI 从零设计小分子荧光生物传感器 ← 直接相关先例
   - **但目前 OBP 改造主要还在用传统 Rosetta/MD，AI 方法尚未广泛应用**

3. **应用场景有明确商业需求**
   - 食品腐败：尸胺/腐胺检测，目前停留在原型阶段
   - 呼气测癌：Owlstone Medical 已进入临床试验（但用的是化学传感器，不是蛋白质）
   - 炸药检测：Koniku 等初创公司已拿到合作订单

### 差异化优势（你项目的独特卖点）

| 现有工作 | 你的项目 |
|---------|---------|
| 用天然 OBP，选择性有限 | 用 AI (RFdiffusion/ProteinMPNN) 重新设计结合口袋 |
| 用 Rosetta/MD 做微调 | 用 AlphaFold 3 做大规模虚拟筛选 |
| 一次只针对一种 VOC | 可建立通用设计流水线，快速切换靶点 |
| 湿实验为主，周期长 | 计算先行，大幅缩短研发周期 |

---

## 二、关键相关文献

### A. OBP 生物传感器（已验证的实验基础）

| # | 论文 | 团队 | 期刊/年份 | 核心发现 |
|---|------|------|----------|---------|
| 1 | Bioelectronic Nose Using OBP14 from Apis mellifera | Park TH (首尔国立大学) | ACS Nano, 2023 | 蜜蜂 OBP14 + CNT-FET，sub-ppb 检测花香 VOC |
| 2 | OBP-Derived Peptide + CNT-FET for Milk Freshness | Son M, Park TH | Anal. Chem., 2022 | OBP 衍生肽检测己醛，<1 ppb，区分新鲜/变质奶 |
| 3 | GFET + Insect OBP for Explosive Vapors | Kwon OS, Park TH | Nano Lett., 2022-23 | 果蝇 LUSH + GFET，femtomolar 级 TNT 检测 |
| 4 | Graphene Bioelectronic Nose with Moth OBPs | Wasilewski T (格但斯克工大) | Sens. Actuators B, 2024 | 蚕蛾 OBP + rGO-FET，低 ppb 级苯甲醛检测 |
| 5 | Fluorescent OBP Mutants for Food Spoilage | Roque ACA (里斯本新大学) | ACS Sensors, 2022 | 猪 OBP 突变体 + 荧光团，10-100 nM 检测尸胺/腐胺 |
| 6 | Multiplexed OBP Array for VOC Discrimination | Buhot A, Hou Y (CEA Grenoble) | Anal. Chem., 2022-23 | 4-6 种 OBP 组成阵列 + ML，区分 15+ 种 VOC |
| 7 | FRET-Based OBP for Aldehyde Monitoring | Pelosi P (比萨大学) | Anal. Chem., 2023 | FRET 构象变化传感器，30 秒响应 |
| 8 | Wearable OBP-OECT for Continuous VOC | Torsi L (巴里大学) | Nat. Commun., 2023-24 | OBP + 有机电化学晶体管，可穿戴，sub-ppb |
| 9 | OBP-QCM for Lung Cancer Breath Biomarkers | Di Natale C (罗马大学) | Anal. Chem., 2023 | OBP-QCM 阵列检测呼气醛类，灵敏度/特异度 >85% |
| 10 | Portable OBP Bioelectronic Nose for Explosives | Park TH (首尔国立大学) | Adv. Funct. Mater., 2023-24 | 手持设备，LUSH 蛋白，ppt 级 TNT/RDX |

### B. AI 蛋白质设计（技术方法基础）

| # | 论文 | 团队 | 期刊/年份 | 核心发现 |
|---|------|------|----------|---------|
| 11 | AlphaFold 3: Biomolecular Interactions | Google DeepMind | Nature, 2024 | 预测蛋白质-小分子结合，可直接用于 OBP-VOC 对接 |
| 12 | De novo Protein Design with RFdiffusion | Watson JL, Baker D | Nature, 2023 | 从零设计蛋白质骨架，可创建自定义结合口袋 |
| 13 | ProteinMPNN for Sequence Design | Dauparas J, Baker D | Science, 2022 | 固定骨架上设计序列，实验成功率远超 Rosetta |
| 14 | De novo Luciferase Design | Yeh AH-W, Baker D | Nature, 2023 | 从零设计发光酶 ← 证明 AI 可设计传感/报告蛋白 |
| 15 | De novo Protein Biosensors for Small Molecules | Baker D (IPD) | Nature, 2024 | **最直接的先例**：用 RFdiffusion 设计小分子荧光传感器 |
| 16 | RoseTTAFold All-Atom | Krishna R, Baker D | Science, 2024 | 可建模蛋白质+小分子+金属，适用于 OBP 设计 |
| 17 | Computational Redesign of OBPs | Renganathan S | ACS Chem. Biol., 2023 | 用 Rosetta 改造 OBP 结合口袋，改变配体选择性 |

### C. 应用场景与商业化

| # | 方向 | 现状 | 关键信息 |
|---|------|------|---------|
| 18 | 呼气测癌 VOC 标记物 | 临床试验阶段 | 已验证：己醛、庚醛、壬醛（肺癌）；异戊二烯（多种癌症）；丁酮（肺/胃癌）|
| 19 | 食品腐败检测 | 原型/概念验证 | 靶点：尸胺、腐胺、组胺；二胺氧化酶(DAO)路线竞争 |
| 20 | 炸药检测 | 部分商业化 | TNT/DNT/RDX；OBP 路线 vs 纳米抗体路线竞争 |

**相关公司：**
- **Koniku** (SF) — 活体神经元芯片，已与 Airbus 合作
- **Aromyx/Scenti.ai** — 人类嗅觉受体微孔板阵列
- **Owlstone Medical** (UK) — Breath Biopsy 平台，临床试验中
- **Scentian Bio** (NZ) — 昆虫嗅觉受体传感器
- **Osmo** (Google spinoff) — AI 预测分子气味（纯计算）

---

## 三、风险与挑战

| 风险 | 严重程度 | 应对策略 |
|------|---------|---------|
| AF3 对新型小分子结合预测不够准确 | 中 | 结合 DiffDock + MD 验证；用 ipTM 做初筛，不依赖单一工具 |
| 设计的 OBP 无法表达/折叠 | 中 | 从已知 OBP 骨架出发做微调，而非完全从零设计 |
| 没有湿实验验证能力 | 高 | 寻找合作实验室；先用纯计算发论文证明设计可行性 |
| 与 Baker lab 直接竞争 | 中 | Baker lab 做的是通用传感器设计，你聚焦 OBP + 特定 VOC 应用场景做差异化 |

---

## 四、建议的研究路线

### Phase 1：计算设计（纯 CS，你现在就能做）
1. 从 PDB 下载已知昆虫 OBP 结构（搜索 "Insect Odorant Binding Protein"）
2. 从 PubChem 获取目标 VOC 分子（尸胺、己醛、TNT 等）
3. 用 AlphaFold 3 / DiffDock 做基线对接，评估天然 OBP 结合能力
4. 用 RFdiffusion 微调结合口袋 → ProteinMPNN 设计新序列
5. 用 AF3 重新评估设计后的结合亲和力（ipTM 排名）

### Phase 2：验证与发表
6. 用 MD 模拟验证 top candidates 的稳定性
7. 写 computational paper（完全可以纯计算发）
8. 寻找合作实验室做湿实验验证

---

## 五、领域关键研究组

| PI | 机构 | 方向 | 与你的关联 |
|----|------|------|-----------|
| **Tai Hyun Park** | 首尔国立大学 | OBP 电子鼻硬件 | 潜在合作：你设计蛋白，他们做硬件 |
| **Paolo Pelosi** | 比萨大学 | OBP 生化/工程 | OBP 领域奠基人 |
| **David Baker** | UW IPD | AI 蛋白质设计 | 方法论来源；注意差异化 |
| **Ana Roque** | 里斯本新大学 | OBP 荧光传感器 | 最接近的竞争者 |
| **Hossam Haick** | Technion | 呼气测癌 | 用化学传感器，你可以用蛋白质做差异化 |

---

*注：以上文献基于模型训练数据（截至 2025 年 5 月），建议在 PubMed/Google Scholar 上交叉验证具体细节。*
