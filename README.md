# 双 Cole-Cole 生物阻抗谱拟合与 RC 电路等效转换

基于双 Cole-Cole 模型对生物阻抗谱（BIS）数据进行批处理、参数提取与可视化分析，精准分离细胞膜的 β 色散效应与电极极化（EP）产生的界面效应，提取不被电极干扰的真实生物物理参数。

---

## 等效电路模型

双 Cole-Cole 模型中，两个 RC 支路被赋予具体的物理归属：

- **第一支路（低频）**：电极极化 EP
- **第二支路（高频）**：细胞膜 Membrane

```
Z(ω) = R∞ + R_0ep/[1+(jωτ_ep)^α_ep] + R_2/[1+(jωτ)^α]
```

---

## 拟合改进历程

### 1. 参数边界重构
- R_2 上界由 ∞ → 1e5，防止发散
- τ 频段物理分离：EP 必须在低频，膜必须在中高频

### 2. 支路排序强制
- 旧版存在 τ 与 τ_ep 支路互换问题（核心跳变原因）
- 添加 `_enforce_branch_order()` 强制 τ_ep > τ

### 3. Pass 3 定向救援
- 针对 τ_ep 撞墙、α_ep=1.0、α 卡在初值等情况的定向救援策略

### 4. CI 选优（Shi 2019 方法）
- 所有 R² ≥ 0.999 的解中，选择 95% 置信区间最窄（最稳定）的解
- 放弃极化参数 cell-free 紧约束（回退）

### 效果

| 指标 | 结果 |
|------|------|
| R² | **860/860 ≥ 0.999** |
| α 撞边界 | 0 |
| α 卡在初值 | 0 |
| τ 支路互换 | 0 |
| τ_ep 撞上界 | 0 |
| R_2 数量级跳变 | 0 |

---

## Shi 2019 借鉴

根据《Bioimpedance Analysis of Epithelial Monolayers after Exposure to Nanosecond Pulsed Electric Fields》：

- **α 框架升级**：α = 细胞外空间形态指标，α↓ + R_2↓ = TJ 破坏
- **高渗透化警示**：R_2 < 100Ω 状态下 τ 不单纯反映膜面积
- **95% CI 选最优解**：不选 R² 最高，选参数最确定的

---

## ECIS 模型对比

论文中的三通路模型（paracellular / transcellular / transmonolayer）提示 Cole-Cole 的局限性——将 R_tj 和 R_mem 混为一个 R_2。尝试 ECIS 模型（R_tj // CPE_mem）作为替代方案。

**结论**：原始 |Z|@10kHz、Cole-Cole、ECIS 三种独立分析一致——H₂O₂ 氧化损伤效应远大于 PEF 电穿孔效应。PH 组（脉冲+热）是唯一显示 -30% R_tj 步进下降的组。

---

## 项目结构

```text
├── src/
│   ├── fitting.py          # Cole-Cole 拟合引擎
│   ├── fitting_ecis.py     # ECIS 模型拟合引擎
│   ├── models.py           # Cole-Cole 阻抗模型
│   ├── models_ecis.py      # ECIS 阻抗模型
│   └── io.py               # 数据加载
├── _run_full_pipeline.py   # 全流程拟合
├── _run_ecis.py            # ECIS 全流程
├── _qc_check.py            # 基础 QC
├── _qc_advanced.py         # 高级 QC（Shi 2019）
├── docs/
│   └── rc电路转化.md        # RC 转换方法学
├── output/                 # 结果文件
└── CLAUDE.md               # 项目上下文
```

## 技术栈

- **数据解析**: pandas
- **核心拟合**: scipy.optimize.curve_fit
- **复数运算**: numpy
- **可视化**: matplotlib

## 参考文献

- Shi et al., "Bioimpedance Analysis of Epithelial Monolayers After Exposure to Nanosecond PEFs", *IEEE TBME*, 2019
- Cole & Cole, "Dispersion and Absorption in Dielectrics", *J. Chem. Phys.*, 1941
- Brug et al., "The Analysis of Electrode Impedances Complicated by a CPE", *J. Electroanal. Chem.*, 1984
- Giaever & Keese, "Micromotion of Mammalian Cells Measured Electrically", *PNAS*, 1991
