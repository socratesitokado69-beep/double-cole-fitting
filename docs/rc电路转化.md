# RC电路转换思路

## 步骤1：双Cole-Cole模型拟合

对每个 sweep 的扫频数据进行非线性最小二乘拟合，使用 `scipy.optimize.curve_fit`，以 $\log_{10}\tau$ 参数化提高数值稳定性，多初值策略避免局部最优，在实部-虚部联合残差域最小化目标函数。拟合输出 7 个参数。

**拟合方程：**

$$
Z(\omega) = R_\infty + \frac{R_{0,\mathrm{ep}}}{1 + (j\omega\tau_{\mathrm{ep}})^{\alpha_{\mathrm{ep}}}} + \frac{R_{\mathrm{mem}}}{1 + (j\omega\tau_{\mathrm{mem}})^{\alpha_{\mathrm{mem}}}}
$$

其中 $\omega = 2\pi f$ 为角频率，$j = \sqrt{-1}$。

| 符号 | 单位 | 所属支路 | 物理意义 |
|:-----|:-----|:---------|:---------|
| $R_\infty$ | Ω | 公共串联 | 高频极限电阻（细胞质 + 溶液） |
| $R_{0,\mathrm{ep}}$ | Ω | EP 支路 | 电极-溶液界面极化电阻 |
| $\tau_{\mathrm{ep}}$ | s | EP 支路 | EP 特征弛豫时间 |
| $\alpha_{\mathrm{ep}}$ | — | EP 支路 | EP 弥散指数，$\alpha \in (0,1]$ |
| $R_{\mathrm{mem}}$ | Ω | 膜支路 | 细胞膜电阻（离子跨膜输运阻力） |
| $\tau_{\mathrm{mem}}$ | s | 膜支路 | 细胞膜特征弛豫时间 |
| $\alpha_{\mathrm{mem}}$ | — | 膜支路 | 细胞膜弥散指数，$\alpha \in (0,1]$ |

> **说明**：Cole-Cole 方程 $Z = \dfrac{R}{1 + (j\omega\tau)^\alpha}$ 本身就是 $R \,/\!/\, \mathrm{CPE}$ 并联电路的阻抗表达式，参数化关系为 $Q = \tau^\alpha / R$。这是数学恒等式，不是项目额外引入的假设。

---

## 步骤2：RC 等效转换

拟合得到 7 个参数后，直接代数运算转换为 RC 等效电路参数。代码仅需一行赋值语句，不包含迭代或优化步骤。

### 2.1 等效电容

在特征频率 $\omega_c = 1/\tau$ 处，CPE 与理想电容的阻抗模相等，可导出：

$$
C = \frac{\tau}{R}
$$

$\alpha$ 在推导中精确消去，该式对任意 $\alpha \in (0,1]$ 严格成立（理论推导见附录）。代码中的实际计算为：

$$
C_{\mathrm{ep}} = \frac{\tau_{\mathrm{ep}}}{R_{0,\mathrm{ep}}} \times 10^{6} \quad [\mu\mathrm{F}]
\qquad
C_{\mathrm{mem}} = \frac{\tau_{\mathrm{mem}}}{R_{\mathrm{mem}}} \times 10^{9} \quad [\mathrm{nF}]
$$

### 2.2 特征频率

$$
f_{c,\mathrm{ep}} = \frac{1}{2\pi\tau_{\mathrm{ep}}} \quad [\mathrm{Hz}]
\qquad
f_{c,\mathrm{mem}} = \frac{1}{2\pi\tau_{\mathrm{mem}}} \times 10^{-3} \quad [\mathrm{kHz}]
$$

物理含义：电容性→电阻性行为的转折频率。频率高于 $f_c$ 时 CPE 近似短路，支路阻抗由 $R$ 主导。

### 2.3 CPE 系数

$$
Q_{\mathrm{ep}} = \frac{\tau_{\mathrm{ep}}^{\alpha_{\mathrm{ep}}}}{R_{0,\mathrm{ep}}} \quad [\Omega^{-1}\!\cdot\!\mathrm{s}^{\alpha_{\mathrm{ep}}}]
\qquad
Q_{\mathrm{mem}} = \frac{\tau_{\mathrm{mem}}^{\alpha_{\mathrm{mem}}}}{R_{\mathrm{mem}}} \quad [\Omega^{-1}\!\cdot\!\mathrm{s}^{\alpha_{\mathrm{mem}}}]
$$

当 $\alpha = 1$ 时退化为理想电容值，$Q = C$；$\alpha < 1$ 时为非理想电容描述。

### 2.4 串联合并电阻

$$
R_0 = R_\infty + R_{\mathrm{mem}} \quad [\Omega]
\qquad
R_{\mathrm{total}} = R_\infty + R_{0,\mathrm{ep}} + R_{\mathrm{mem}} \quad [\Omega]
$$

- $R_0$：去除 EP 后的纯生物侧 DC 电阻
- $R_{\mathrm{total}}$：全电路直流极限电阻

### 2.5 生物信号占比

$$
\mathrm{EP\_ratio} = \frac{R_0}{R_{\mathrm{total}}} = \frac{R_\infty + R_{\mathrm{mem}}}{R_\infty + R_{0,\mathrm{ep}} + R_{\mathrm{mem}}}
$$

取值 $\in [0, 1]$。接近 0 表示电极极化占绝对主导，接近 1 表示生物信号清晰可辨。

---

## 步骤3：质量门控

当 $R_{\mathrm{mem}}$ 或 $R_{0,\mathrm{ep}}$ 处于物理不合理区间时，对应 RC 转换值置为 NaN，不参与后续分析。

| 门控条件 | 阈值 | 依据 |
|:---------|:-----|:-----|
| 膜参数有效 | $30\ \Omega \leq R_{\mathrm{mem}} \leq 5000\ \Omega$ | $R_{\mathrm{mem}} < 30$：膜信号极弱；$R_{\mathrm{mem}} > 5000$：可能 EP/膜支路未正确分离 |
| EP 参数有效 | $0 < R_{0,\mathrm{ep}} \leq 5 \times 10^6\ \Omega$ | 超过 5 MΩ 超出物理合理范围 |

---

## 附录：$C = \tau/R$ 的理论推导

> 本节为理论解释，项目代码并不执行以下推导，而是直接使用 $C = \tau/R$ 这一结论。

### 推导思路（文字概述）

1. Cole-Cole 支路在物理上等价于一个电阻 R 与一个 CPE 元件并联，CPE 的参数由模型自身锁定：$Q = \tau^\alpha / R$。这意味着无论 $\alpha$ 取何值，该 CPE 曲线在特征频率 $\omega_c = 1/\tau$ 处必定经过 $(R, \tau)$ 这个参考点。
2. 在 $\omega_c$ 处，令 CPE 与一个理想电容 C 的阻抗模大小相等，解出 C。
3. 将 $Q$ 和 $\omega_c$ 代入后，分子出现 $\tau^\alpha$，分母出现 $\tau^{\alpha-1}$，指数相减：$\alpha - (\alpha - 1) = 1$，只剩 $\tau^1 = \tau$。$\alpha$ 精确抵消，最终 $C = \tau/R$。

### 为什么 $\alpha$ 可以消去

Cole-Cole 模型将 CPE 的参数 Q 定义为了 $Q = \tau^\alpha / R$，这个定义已经把 $\alpha$ 对阻抗的影响"吸收"进了 Q。在特征频率处做等效时，Q 中的 $\tau^\alpha$ 与频率项中的 $\tau^{\alpha-1}$ 相乘，指数相加为 1，$\alpha$ 自然消去。本质上是因为 CPE 曲线在 $\omega_c$ 处被 (R, τ) 这个点"钉住"了，无论 $\alpha$ 怎么改变曲线的倾斜程度，它都必须穿过这个点，所以该点的等效电容只取决于 τ 和 R，与倾斜角度（α）无关。

---

### 推导过程

**已知：**

Cole-Cole 支路方程：

$$
Z = \frac{R}{1 + (j\omega\tau)^\alpha}
$$

等价于 R 与 CPE 并联，CPE 阻抗为：

$$
Z_{\mathrm{CPE}} = \frac{1}{Q \cdot (j\omega)^\alpha}
$$

R 与 CPE 并联的阻抗为：

$$
Z_{R//\mathrm{CPE}} = \frac{R}{1 + RQ \cdot (j\omega)^\alpha}
$$

与 Cole-Cole 方程对比系数，得：

$$
RQ = \tau^\alpha \quad \Rightarrow \quad Q = \frac{\tau^\alpha}{R}
$$

$Q$ 是 CPE 系数，单位 $\Omega^{-1}\!\cdot\!\mathrm{s}^\alpha$。$\alpha = 1$ 时 $Q = C$，退化为理想电容。

**等效：**

在特征频率 $\omega_c = 1/\tau$ 处，令 CPE 与理想电容 $C$ 的阻抗模相等：

$$
\frac{1}{Q \cdot \omega_c^\alpha} = \frac{1}{\omega_c \cdot C}
\quad \Rightarrow \quad
C = Q \cdot \omega_c^{\,\alpha - 1}
$$

代入 $Q = \dfrac{\tau^\alpha}{R}$ 和 $\omega_c = \dfrac{1}{\tau}$：

$$
C = \frac{\tau^\alpha}{R} \cdot \left(\frac{1}{\tau}\right)^{\alpha - 1}
  = \frac{\tau^\alpha}{R} \cdot \tau^{1 - \alpha}
  = \frac{\tau^{\,\alpha + 1 - \alpha}}{R}
  = \frac{\tau}{R}
$$

**结果：$\boxed{C = \tau/R}$，对任意 $\alpha \in (0, 1]$ 严格成立，不是近似。**

---

### Brug 公式等价验证

Brug (1984) 的 CPE → 等效电容通用公式：

$$
C_{\mathrm{eff}} = Q^{\,1/\alpha} \cdot R^{\,(1 - \alpha) / \alpha}
$$

代入 Cole-Cole 参数化 $Q = \tau^\alpha / R$：

$$
C_{\mathrm{eff}} = \left(\frac{\tau^\alpha}{R}\right)^{1/\alpha} \cdot R^{(1 - \alpha)/\alpha}
                = \tau \cdot R^{-1/\alpha} \cdot R^{1/\alpha - 1}
                = \frac{\tau}{R}
$$

两条独立路径（阻抗模匹配法 vs Brug 公式）得到相同结果，互相印证。
