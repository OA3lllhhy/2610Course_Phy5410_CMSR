# PHY5110 中文考试复习笔记

这是一份依据对话中指定范围制作的独立复习笔记，强调详细推导、假设和条件，不推断考试分值。原讲义及既有英文笔记未改动。

- 最终 PDF：`output/pdf/PHY5110_Exam_Review_ZH.pdf`
- 可编辑独立源文件：`PHY5110_Exam_Review_ZH.tex`
- 数学核验脚本及结果：`verification/verify_math.py`、`verification/math_checks.txt`

内容包括四矢量与不变量的两种证明、完整/非完整与理想约束、达朗贝尔及作用量两条 E–L 推导、单摆的两种完整解、双摆建模与耦合方程、动量中心系与碰撞完整算例、轨道角动量张量，以及 11 道闭卷练习和核对答案。

第 6.7 节之后新增第 6.8 节“相对论弹性散射的关键做题步骤”（七步流程）及第 6.9 节“W 是怎么来的”（从总四动量、不变量、CM 总能量到静止靶公式的详细解释）。

## English A4 single-sided reference sheet

- LaTeX source: `PHY5110_A4_Reference_Sheet.tex`
- Print-ready PDF: `output/pdf/PHY5110_A4_Reference_Sheet.pdf`
- One portrait A4 page, two columns, 8.2 pt body text, embedded fonts.
- Includes four-vectors and invariant proof, relativistic collision recipe and W, angular-momentum tensor, constraints, both E-L derivations, simple and double pendula, energy and cyclic coordinates.

Compile with XeLaTeX (TeX Live packages `newtx`, `amsmath`, `mathtools`, `bm`, `microtype`):

```sh
xelatex -interaction=nonstopmode -halt-on-error -output-directory=build PHY5110_A4_Reference_Sheet.tex
```

Print at **Actual size / 100%**, A4, **single-sided**. The text remains vector-based and is also suitable for grayscale printing.

## 编译

需要含 ctex、Fandol 字体、TikZ、tcolorbox 的 TeX Live/MacTeX，使用 XeLaTeX。

```sh
mkdir -p build
xelatex -interaction=nonstopmode -halt-on-error -output-directory=build PHY5110_Exam_Review_ZH.tex
xelatex -interaction=nonstopmode -halt-on-error -output-directory=build PHY5110_Exam_Review_ZH.tex
xelatex -interaction=nonstopmode -halt-on-error -output-directory=build PHY5110_Exam_Review_ZH.tex
```

目录和交叉引用须在后续编译中收敛。源文件自包含，无需原课程 PDF 或外部图片。

## 核验

```sh
python verification/verify_math.py
```

脚本需要 SymPy。检查洛伦兹不变量、双摆方程与能量恒等式、显式含时坐标下的惯性项恒等式、移动支点、碰撞不变量与算例、角动量张量的降指标和 boost 变换、作用量驻值反例。符号核验用于辅助代数检查；推导假设与物理适用范围仍须结合正文阅读。
