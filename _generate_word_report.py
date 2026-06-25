"""Generate Word document: RC circuit conversion methodology for advisor report."""
import sys, os
sys.stdout = __import__('io').TextIOWrapper(sys.stdout.buffer, encoding='utf-8')
from docx import Document
from docx.shared import Pt, Inches, Cm, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.enum.table import WD_TABLE_ALIGNMENT
from docx.oxml.ns import qn

DESKTOP = r'C:\Users\lenovo-pc\Desktop'
OUTPUT = os.path.join(DESKTOP, 'RC电路转换方法_v2.docx')

doc = Document()

style = doc.styles['Normal']
font = style.font
font.name = 'Times New Roman'
font.size = Pt(11)
style.element.rPr.rFonts.set(qn('w:eastAsia'), '宋体')

def add_heading_styled(text, level=1):
    h = doc.add_heading(text, level=level)
    for run in h.runs:
        run.font.name = 'Times New Roman'
        run.element.rPr.rFonts.set(qn('w:eastAsia'), '黑体')
    return h

def add_para(text, bold=False, size=11, alignment=None):
    p = doc.add_paragraph()
    if alignment is not None:
        p.alignment = alignment
    run = p.add_run(text)
    run.bold = bold
    run.font.size = Pt(size)
    run.font.name = 'Times New Roman'
    run.element.rPr.rFonts.set(qn('w:eastAsia'), '宋体')
    return p

def add_equation(text):
    p = doc.add_paragraph()
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    p.paragraph_format.space_before = Pt(6)
    p.paragraph_format.space_after = Pt(6)
    run = p.add_run(text)
    run.italic = True
    run.font.size = Pt(11)
    run.font.name = 'Times New Roman'
    return p

def add_table(headers, rows, col_widths=None):
    table = doc.add_table(rows=1 + len(rows), cols=len(headers))
    table.style = 'Light Grid Accent 1'
    table.alignment = WD_TABLE_ALIGNMENT.CENTER
    for i, h in enumerate(headers):
        cell = table.rows[0].cells[i]
        cell.text = ''
        run = cell.paragraphs[0].add_run(h)
        run.bold = True
        run.font.size = Pt(9)
        run.font.name = 'Times New Roman'
        run.element.rPr.rFonts.set(qn('w:eastAsia'), '黑体')
    for ri, row in enumerate(rows):
        for ci, val in enumerate(row):
            cell = table.rows[ri + 1].cells[ci]
            cell.text = ''
            run = cell.paragraphs[0].add_run(str(val))
            run.font.size = Pt(9)
            run.font.name = 'Times New Roman'
            run.element.rPr.rFonts.set(qn('w:eastAsia'), '宋体')
    if col_widths:
        for i, w in enumerate(col_widths):
            for row in table.rows:
                row.cells[i].width = Cm(w)
    doc.add_paragraph()
    return table


# ════════════════════════════════════════════════════════════
# TITLE
# ════════════════════════════════════════════════════════════
title = doc.add_heading('双Cole-Cole模型RC电路等效转换\n—— 方法学总结', level=0)
for run in title.runs:
    run.font.name = 'Times New Roman'
    run.element.rPr.rFonts.set(qn('w:eastAsia'), '黑体')

add_para('整理用于导师汇报', size=10, alignment=WD_ALIGN_PARAGRAPH.CENTER)
doc.add_paragraph()

# ════════════════════════════════════════════════════════════
# 1. 等效电路模型
# ════════════════════════════════════════════════════════════
add_heading_styled('一、等效电路拓扑', level=1)

add_para('双Cole-Cole模型将生物阻抗测量体系等效为两个RC//CPE支路与一个高频电阻的串联：')

add_equation('Z(ω) = R∞ + R₀ₑₚ / [1 + (jωτₑₚ)^(αₑₚ)] + Rmem / [1 + (jωτmem)^(αmem)]')

add_para('其中 ω = 2πf 为角频率，j = √(-1) 为虚数单位。拟合直接输出7个参数：')

add_table(
    ['符号', '单位', '所属支路', '物理意义'],
    [
        ['R∞', 'Ω', '公共串联', '高频极限电阻（细胞质+溶液欧姆电阻）'],
        ['R₀ₑₚ', 'Ω', 'EP支路（低频段主导）', '电极-溶液界面极化电阻'],
        ['τₑₚ', 's', 'EP支路', 'EP特征弛豫时间'],
        ['αₑₚ', '—', 'EP支路', 'EP弥散指数，α∈(0,1]'],
        ['Rmem', 'Ω', '膜支路（中高频段主导）', '细胞膜电阻（离子跨膜输运阻力）'],
        ['τmem', 's', '膜支路', '细胞膜特征弛豫时间'],
        ['αmem', '—', '膜支路', '细胞膜弥散指数，α∈(0,1]'],
    ],
    col_widths=[2, 2.5, 3.5, 7]
)

add_para('')
add_para('注意：Cole-Cole方程 [(R) / (1 + (jωτ)^α)] 本身就是R//CPE并联电路的阻抗表达式。'
         '将τ参数化转为Q参数化的关系为 Q = τ^α / R，这是Cole-Cole模型自带的数学恒等式，'
         '不是本项目额外引入的假设。', bold=False)

doc.add_page_break()

# ════════════════════════════════════════════════════════════════
# 2. 项目实际做法
# ════════════════════════════════════════════════════════════════
add_heading_styled('二、本项目RC转换的实际做法', level=1)

add_para('拟合得到7个参数后，RC转换通过以下直接公式完成（对应代码 _run_full_pipeline.py 第71-79行）：')

add_heading_styled('2.1 等效电容', level=2)
add_equation('C_ep  = τₑₚ / R₀ₑₚ      (代码实际折算为 μF)')
add_equation('C_mem = τmem / Rmem     (代码实际折算为 nF)')

add_heading_styled('2.2 特征频率', level=2)
add_equation('fc_ep  = 1 / (2π · τₑₚ)       [Hz]')
add_equation('fc_mem = 1 / (2π · τmem)      [Hz]，代码转换为kHz')

add_heading_styled('2.3 CPE系数', level=2)
add_equation('Q_ep  = (τₑₚ)^(αₑₚ) / R₀ₑₚ')
add_equation('Q_mem = (τmem)^(αmem) / Rmem')

add_heading_styled('2.4 复合诊断参数', level=2)
add_equation('R₀      = R∞ + Rmem')
add_equation('R_total = R∞ + R₀ₑₚ + Rmem')
add_equation('EP_ratio = R₀ / R_total = (R∞ + Rmem) / (R∞ + R₀ₑₚ + Rmem)')

add_para('')
add_para('代码实现中，上述9个转换公式均为直接代数运算，不包含迭代、优化或中间求解步骤。', bold=True)

doc.add_page_break()

# ════════════════════════════════════════════════════════════════
# 3. 理论依据：为什么 C = τ/R 成立
# ════════════════════════════════════════════════════════════════
add_heading_styled('三、C = τ/R 的理论依据（为什么可以这样直接算）', level=1)

add_para('CPE不是理想电容（α<1时相位偏离90°），将其等效为电容C需要指定等效条件。'
         '本节说明为什么 C = τ/R 是严格的，不是近似。'
         '注意：本节为理论解释，项目的代码实现并不执行以下推导步骤，而是直接使用 C = τ/R 这一结论。', bold=True)

add_heading_styled('3.1 CPE的阻抗定义', level=2)
add_equation('Z_CPE = 1 / [Q · (jω)^α]')
add_para('其中 Q 为CPE系数，单位 Ω⁻¹·s^α。α=1时退化为理想电容（Q = C）。')

add_heading_styled('3.2 Cole-Cole支路 = R//CPE', level=2)
add_para('R与CPE并联的阻抗为：')
add_equation('Z_R//CPE = R / [1 + RQ · (jω)^α]')
add_para('与Cole-Cole方程 Z = R / [1 + (jωτ)^α] 对比，可得：')
add_equation('RQ = τ^α    ⇒    Q = τ^α / R')
add_para('因此Cole-Cole模型本身就是R//CPE并联电路，τ参数化和Q参数化是同一电路的两种等价写法。')

add_heading_styled('3.3 特征频率处等效', level=2)
add_para('在特征频率 ωc = 1/τ 处，令CPE与理想电容C的阻抗模相等：')
add_equation('1 / (Q · ωc^α) = 1 / (ωc · C)')
add_equation('⇒  C = Q · ωc^(α-1)')
add_para('代入 ωc = 1/τ 和 Q = τ^α / R：')
add_equation('C = (τ^α / R) · (1/τ)^(α-1) = (τ^α / R) · τ^(1-α) = τ / R')
add_para('弥散指数α在推导中精确消去。C = τ/R 对任意 α ∈ (0, 1] 严格成立。', bold=True)

add_heading_styled('3.4 Brug公式等价验证', level=2)
add_para('独立验证：Brug (1984) CPE等效电容公式：')
add_equation('C_eff = Q^(1/α) · R^((1-α)/α)')
add_para('代入 Q = τ^α / R：')
add_equation('C_eff = (τ^α / R)^(1/α) · R^((1-α)/α) = τ/R')
add_para('与阻抗模匹配法结果一致，互相印证。')

doc.add_page_break()

# ════════════════════════════════════════════════════════════════
# 4. 参数汇总
# ════════════════════════════════════════════════════════════════
add_heading_styled('四、RC电路完整参数汇总（16项）', level=1)

add_para('7个拟合参数经直接代数转换后，共产生16个RC相关参数：')

add_table(
    ['类别', '#', '参数', '符号', '单位', '计算公式', '物理意义'],
    [
        ['拟合输出\n(7项)', '1', '高频电阻', 'R∞', 'Ω', 'curve_fit', '细胞质+溶液欧姆电阻'],
        ['', '2', 'EP电阻', 'R₀ₑₚ', 'Ω', 'curve_fit', '电极极化电阻'],
        ['', '3', 'EP弛豫时间', 'τₑₚ', 's', 'curve_fit', '电极界面充放电时间常数'],
        ['', '4', 'EP弥散指数', 'αₑₚ', '—', 'curve_fit', '电极界面非理想程度'],
        ['', '5', '膜电阻', 'Rmem', 'Ω', 'curve_fit', '细胞膜离子通透阻力'],
        ['', '6', '膜弛豫时间', 'τmem', 's', 'curve_fit', '细胞膜充放电时间常数'],
        ['', '7', '膜弥散指数', 'αmem', '—', 'curve_fit', '细胞膜非理想程度'],
        ['转换参数\n(9项)', '8', 'EP特征频率', 'fc_ep', 'Hz', '1/(2πτₑₚ)', 'EP效应衰减拐点频率'],
        ['', '9', '膜特征频率', 'fc_mem', 'kHz', '1/(2πτmem)/10³', '膜弛豫特征频率'],
        ['', '10', 'EP等效电容', 'C_ep', 'μF', 'τₑₚ/R₀ₑₚ×10⁶', '电极双电层等效电容'],
        ['', '11', '膜等效电容', 'C_mem', 'nF', 'τmem/Rmem×10⁹', '细胞膜等效电容，正比于膜面积'],
        ['', '12', 'EP的CPE系数', 'Q_ep', 'Ω⁻¹·s^α', 'τₑₚ^(αₑₚ)/R₀ₑₚ', 'EP非理想电容强度'],
        ['', '13', '膜CPE系数', 'Q_mem', 'Ω⁻¹·s^α', 'τmem^(αmem)/Rmem', '膜非理想电容强度'],
        ['', '14', '生物侧电阻', 'R₀', 'Ω', 'R∞+Rmem', '去除EP后的生物组织总电阻'],
        ['', '15', '总DC电阻', 'R_total', 'Ω', 'R∞+R₀ₑₚ+Rmem', '全电路直流极限电阻'],
        ['', '16', '信号占比', 'EP_ratio', '—', '(R∞+Rmem)/R_total', '生物信号在全电路中的比重'],
    ],
    col_widths=[1.8, 0.7, 2.5, 1.8, 2, 3.5, 4]
)

doc.add_page_break()

# ════════════════════════════════════════════════════════════════
# 5. 质量门控
# ════════════════════════════════════════════════════════════════
add_heading_styled('五、RC参数质量门控', level=1)

add_para('当Rmem或R₀ₑₚ处于物理不合理区间时，对应的RC转换值置为NaN，不参与后续分析：')

add_table(
    ['门控条件', '阈值', '依据'],
    [
        ['膜参数有效', '30 Ω ≤ Rmem ≤ 5000 Ω',
         'Rmem<30 Ω：膜信号极弱，信噪比不足\nRmem>5000 Ω：可能为EP/膜支路未正确分离'],
        ['EP参数有效', '0 < R₀ₑₚ ≤ 5×10⁶ Ω', 'R₀ₑₚ>5 MΩ：超出物理合理范围'],
    ],
    col_widths=[3, 4.5, 7.5]
)

add_para('')
add_para('辅助QC标志：')

add_table(
    ['QC标志', '触发条件', '含义'],
    [
        ['qc_alpha_stuck', 'αmem ∈ [0.798, 0.802] 且 R² < 0.999', 'α卡在初值附近，拟合未收敛'],
        ['qc_low_r2', 'R² < 0.99', '拟合优度不足'],
        ['qc_alpha_boundary', 'αmem ≥ 0.999 或 αmem ≤ 0.101', 'α触及参数边界'],
        ['qc_alpha_ep_ideal', 'αₑₚ ≥ 0.999', 'EP支路退化为理想电容'],
    ],
    col_widths=[4, 6, 5]
)

doc.add_page_break()

# ════════════════════════════════════════════════════════════════
# 6. 物理意义与生物学判读
# ════════════════════════════════════════════════════════════════
add_heading_styled('六、RC参数的物理意义与生物学判读', level=1)

add_heading_styled('6.1 C_mem ↔ 细胞膜面积', level=2)
add_para('细胞膜可视为平行板电容器：')
add_equation('C_mem = ε · A / d')
add_para('ε（脂双层介电常数）和 d（膜厚度）近似恒定，因此：')
add_para('  C_mem ↑ → 膜面积 ↑（细胞铺展）')
add_para('  C_mem ↓ → 膜面积 ↓（细胞收缩、凋亡、脱落）')

add_heading_styled('6.2 Rmem ↔ 膜通透性（反比）', level=2)
add_para('Rmem反映离子跨膜输运的阻力：')
add_para('  Rmem ↓ → 通透性 ↑（通道开放、膜受损）')
add_para('  Rmem ↑ → 通透性 ↓（通道关闭、屏障增强）')

add_heading_styled('6.3 C_mem 与 Rmem 联合判读', level=2)
add_table(
    ['C_mem', 'Rmem', '生物学解释'],
    [
        ['不变', '↓', '通道开放/激活，通透性增加，形态不变'],
        ['不变', '↑', '通道关闭/抑制，屏障功能增强'],
        ['↓', '↓', '凋亡早期：膜面积减小 + 通透性增加'],
        ['↑', '不变', '细胞铺展：膜面积增大，通道密度不变'],
        ['↑', '↓', '增殖活化：面积增大伴随通道开放'],
    ],
    col_widths=[2.5, 2.5, 10]
)

add_heading_styled('6.4 EP_ratio 的意义', level=2)
add_para('EP_ratio ∈ [0, 1]，量化生物信号占全电路的比例。本项目EP_ratio中位数约0.002，'
         '即99.8%的DC电阻来自电极极化。这反映的是电极界面巨大的双电层电容（μF级）'
         '远大于细胞膜电容（nF级），是BIS测量的固有物理特征，不是仪器故障或数据处理问题。')
add_para('EP_ratio低意味着：(1) 生物信号在原始数据中振幅微弱；'
         '(2) 必须用双Cole-Cole模型分离，单Cole-Cole不适用；'
         '(3) 对拟合精度要求高（本项目以R²≥0.999为优秀标准）。')

doc.add_page_break()

# ════════════════════════════════════════════════════════════════
# 7. 完整技术路线
# ════════════════════════════════════════════════════════════════
add_heading_styled('七、完整技术路线', level=1)

add_para('本项目的实际数据处理流程（对应代码执行顺序）：', bold=True)

steps = [
    ('步骤1：复数拟合',
     '使用 scipy.optimize.curve_fit，以 log₁₀(τ) 参数化（提高数值稳定性），'
     '在实部-虚部联合残差域进行非线性最小二乘拟合，多初值策略（3+6变体）避免局部最优，输出7个Cole-Cole参数。'),
    ('步骤2：RC直接转换',
     '用 C = τ/R、fc = 1/(2πτ)、Q = τ^α/R 三个核心公式，直接代数计算两组RC等效参数。'
     '这些公式的数学正确性由第三章的理论分析保证，代码仅需一行赋值语句。'),
    ('步骤3：衍生参数计算',
     '计算 R₀ = R∞+Rmem、R_total = R∞+R₀ₑₚ+Rmem、EP_ratio = R₀/R_total 三项诊断指标。'),
    ('步骤4：质量门控',
     '依据 Rmem ∈ [30, 5000] Ω 和 R₀ₑₚ ≤ 5×10⁶ Ω 两个物理阈值，将不满足条件的RC参数置NaN；'
     '同时生成4个QC标志辅助后续筛选。'),
]

for i, (title, desc) in enumerate(steps):
    add_para(f'{title}', bold=True)
    add_para(f'  {desc}')

add_para('')
add_para('关键技术要点：', bold=True)
add_para('1. C = τ/R 是Cole-Cole参数化下的精确结果（α在推导中消去），不是理想电容近似。')
add_para('2. 双Cole-Cole的串联结构使EP参数与膜参数在数学上解耦，膜参数不受EP数值影响。')
add_para('3. EP_ratio虽低（~0.002），只要R²≥0.999，膜参数就物理可信——这正是双Cole-Cole模型相比单Cole-Cole的优势。')

# ── Save ──
doc.save(OUTPUT)
print(f'Word 文档已保存至: {OUTPUT}')
