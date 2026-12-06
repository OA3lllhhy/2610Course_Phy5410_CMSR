# HW-6 参考答案（中文版）

本目录给出 `Question_sheet/HW-6.pdf` 的标准参考答案与独立的代数审计。

| 文件 | 说明 |
|---|---|
| `HW6_Solution_ZH.tex` | 解答源文件（XeLaTeX + ctex/Fandol） |
| `HW6_Solution_ZH.pdf` | 成品，8 页 |
| `verification/verify_hw6.py` | SymPy 审计脚本，22 项检查 |

## 构建

```sh
cd Question_sheet/HW6_Solution
mkdir -p build
xelatex -interaction=nonstopmode -halt-on-error -output-directory=build HW6_Solution_ZH.tex
xelatex -interaction=nonstopmode -halt-on-error -output-directory=build HW6_Solution_ZH.tex
cp build/HW6_Solution_ZH.pdf ./HW6_Solution_ZH.pdf
```

需要 TeX Live/MacTeX 的 `ctex`、Fandol 字体、`tcolorbox`、`mathtools`。

## 代数审计

```sh
# 使用带 SymPy 的解释器（仓库内 Lecture_Notes/.venv 已含 sympy 1.14.0）
../../Lecture_Notes/.venv/bin/python verification/verify_hw6.py   # 期望 22/22 checks passed
```

脚本逐条核验：三个系统的拉格朗日量、Euler–Lagrange 方程、质量矩阵与 Legendre 变换、
Problem 2 的 $\theta(t),\phi(t)$ 解、Problem 3 中 $H_{\rm in}$ 与 $H_{\rm rot}$ 的表达式、
$H_{\rm in}=H_{\rm rot}+\omega p$，以及各守恒量的时间导数。

## 约定

- 题设螺旋常数 `c`（$h=c\theta$）量纲为长度，**与光速无关**。
- 竖直向上为 $+z$；重力加速度 $g$；理想（无摩擦）约束。
- 圆柱为均匀实心圆柱，$I=\tfrac12 Ma^2$。
- 摆角自竖直向下量起，向 $+x$ 为正。
