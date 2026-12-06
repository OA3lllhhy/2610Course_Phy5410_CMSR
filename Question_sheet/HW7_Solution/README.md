# HW-7 参考答案（中文版）

本目录给出 `Question_sheet/HW-7.pdf` 的标准参考答案与独立的代数审计。

| 文件 | 说明 |
|---|---|
| `HW7_Solution_ZH.tex` | 解答源文件（XeLaTeX + ctex/Fandol） |
| `HW7_Solution_ZH.pdf` | 成品，6 页 |
| `verification/verify_hw7.py` | SymPy 审计脚本，25 项检查 |

## 构建

```sh
cd Question_sheet/HW7_Solution
mkdir -p build
xelatex -interaction=nonstopmode -halt-on-error -output-directory=build HW7_Solution_ZH.tex
xelatex -interaction=nonstopmode -halt-on-error -output-directory=build HW7_Solution_ZH.tex
cp build/HW7_Solution_ZH.pdf ./HW7_Solution_ZH.pdf
```

需要 TeX Live/MacTeX 的 `ctex`、Fandol 字体、`tcolorbox`、`mathtools`、`tikz`。

## 代数审计

```sh
../../Lecture_Notes/.venv/bin/python verification/verify_hw7.py   # 期望 25/25 checks passed
```

脚本逐条核验：Legendre 反演 $H\to L$ 与 $L'$ 的性质、$G=L-q_i\dot p_i$ 的构造与共轭关系、
双弹簧系统的 $p,H$ 与哈密顿方程、单摆（悬点匀速圆周运动）的 $L,p_\theta,H$、
哈密顿方程与原 Euler–Lagrange 方程的一致性，以及
$E-H$ 与 $\dd H/\dd t=-\partial L/\partial t$。

## 约定

- 竖直向上为 $+z$；重力加速度 $g$；理想（无摩擦）约束。
- 题 3 两弹簧自然长度为零，虎克定律 $F=-k\times(\text{长度})$。
- 题 4 悬点绕竖直平面内半径 $a$ 的圆周匀速转动，角速度记作 $\Omega$。
- 题 2 的 Legendre 反演需要 $\det(\partial^2L/\partial q_i\partial q_j)\neq0$。
