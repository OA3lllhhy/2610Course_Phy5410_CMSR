# PHY5110 Hamiltonian mechanics 中文补充讲义

37 页独立中文讲义，接续指定仓库的中文复习笔记及 Lecture 15 最后一节。原复习笔记中的约束、两条 E–L 推导、单摆/双摆和相对论章节不再重写。为使新推导自洽，保留动量、Hamiltonian 和 E–L 方程等必要起点。

## 文件

- `Hamiltonian_Supplement_ZH.pdf`：已实际编译、核查的阅读版本。
- `HW10_HJT_Exam_Guide_ZH.pdf`：8 页独立 HJT 考试指南，第一页为流程卡；内容同步来自完整讲义第 9 节（完整 PDF 第 23 页起）。
- `HW10_HJT_Exam_Guide_ZH.tex`：可独立编译的指南源文件，由 `verification/make_hjt_guide.py` 从完整讲义自动提取。
- `Hamiltonian_Supplement_ZH.tex`：自包含中文 LaTeX 源文件，无需原仓库、外部图片或参考文献数据库。
- `verification/verify_math.py`：29 项 SymPy 代数检查。
- `verification/math_checks.txt`：原 29 项符号检查结果。
- `verification/verify_hw10.py`、`verification/hw10_math_checks.txt`：HW10 三题新增 40 项符号检查。
- `verification/make_hjt_guide.py`：从完整讲义的标记区间生成独立指南，避免两个版本分别维护。
- `verification/validate_pdfs.py`：用 PyMuPDF 检查两个编译 PDF 的页数、内容、嵌入字体、边界和编译日志。
- `verification/validation.json`：页数、内容、字体、交叉引用和版面检查结果。
- `verification/compile.log`、`verification/hw10_compile.log`：两个文档的最终编译日志。
- `verification/quality_report.md`：本次来源、数学核验及渲染检查记录。

## 内容

1. Legendre transformation：斜率变量、局部可逆性、固定变量、一般二次型。
2. Hamilton 方程：从 Legendre 微分与相空间作用量两条路线推导。
3. Poisson bracket：演化、守恒、Jacobi 恒等式和经典角动量。
4. Canonical transformation：基本括号与辛矩阵判据、总体积不足的反例。
5. 生成函数：从同一个一形式推导四种类型、符号、非退化条件与时间修正。
6. Hamilton–Jacobi：K=0、完全积分、初始条件、端点作用量。
7. 变量分离和作用量积分：分离常数、W=∫p dq 的来源、能量导数恢复时间、转向点与分支、闭合作用量和角变量。
8. Kepler 综合例题：循环坐标、径向作用量、角度和时间积分、圆锥曲线与偏近点角。
9. HJT 考场流程：一页流程卡、HW10 三题逐步示范、参数选择、转向点、极坐标分离、可选显式原函数与交卷检查。
10. 16 道自测题。
11. 逐题解答、推导核查表与来源说明。

保留 7 个基础完整例题：耦合动能、角动量括号、非线性正则坐标、含时平移、自由粒子 HJ、谐振子 HJ 与作用量、Kepler 势。另新增 HW10 的 3 道题型精讲；HJT 指南为中文，可直接按“判题—写 HJ—选参数与分离—积分—常数求导与初值—回代检查”练习。

## 编译

推荐使用较完整的 TeX Live 或 MacTeX，或在 Overleaf 中选择 XeLaTeX。需要 `ctex`、Fandol 字体、`amsmath`、`amssymb`、`mathtools`、`bm`、`geometry`、`booktabs`、`array`、`longtable`、`enumitem`、`fancyhdr`、`needspace`、TikZ、`tcolorbox` 和 `hyperref`。标准中文 TeX Live 安装通常可提供这些包。不需要 shell escape。

在此文件所在目录运行：

```sh
mkdir -p build
latexmk -xelatex -interaction=nonstopmode -halt-on-error -outdir=build Hamiltonian_Supplement_ZH.tex

# 完整讲义中的 HJT 部分有改动后，先同步独立指南
python verification/make_hjt_guide.py
latexmk -xelatex -interaction=nonstopmode -halt-on-error -outdir=build HW10_HJT_Exam_Guide_ZH.tex

# 更新阅读版本
cp build/Hamiltonian_Supplement_ZH.pdf Hamiltonian_Supplement_ZH.pdf
cp build/HW10_HJT_Exam_Guide_ZH.pdf HW10_HJT_Exam_Guide_ZH.pdf
```

没有 latexmk 时，运行 XeLaTeX 三次，使目录和交叉引用收敛：

```sh
mkdir -p build
xelatex -interaction=nonstopmode -halt-on-error -output-directory=build Hamiltonian_Supplement_ZH.tex
xelatex -interaction=nonstopmode -halt-on-error -output-directory=build Hamiltonian_Supplement_ZH.tex
xelatex -interaction=nonstopmode -halt-on-error -output-directory=build Hamiltonian_Supplement_ZH.tex
```

也可使用 Tectonic；初版 PDF 使用 Tectonic 0.17.0；本次修订实际使用 TeX Live 2024 的 XeLaTeX / latexmk，Fandol 字体采用 fontspec 的回退 script 选择。首次使用需要联网下载 TeX 包，之后通常使用缓存：

```sh
mkdir -p build
tectonic -X compile Hamiltonian_Supplement_ZH.tex --outdir build --keep-logs --keep-intermediates
```

输出为 `build/Hamiltonian_Supplement_ZH.pdf`。A4、100% 比例打印即可。配色在灰度下也能区分框线和层次。

## 数学核验

安装 Python 3 和 SymPy 后可选运行：

```sh
python verification/verify_math.py
python verification/verify_hw10.py

# 编译两份 PDF 后，可安装 PyMuPDF 并检查产物
python verification/validate_pdfs.py
```

共 69 项代数检查：原 29 项加 HW10 的 40 项，全部通过。PDF 产物检查另需 PyMuPDF；编译 PDF 本身不需要 Python 或 SymPy。符号核验检查关键代数恒等式，不能代替对局部可逆性、完全积分、分支和全局单值性的论证，这些条件已在正文单独说明。

## 初版参考范围与版本

参考仓库：https://github.com/OA3lllhhy/2610Course_Phy5410_CMSR

读取日期：2026-12-06。固定版本：`8fe3303a9da8723e00e18b9c48b02b58e074a193`。

| 参考文件 | 文件 blob SHA | 用途 |
| --- | --- | --- |
| `Exam_Review/PHY5110_Exam_Review_ZH.tex` | `831b68371d06bb5b820560d33f72eb72b54569b3` | 已有内容边界、中文写法与版式 |
| `Exam_Review/PHY5110_A4_Reference_Sheet.tex` | `60b09ed3cb4c31b19c1601bd760a2a91a24513f9` | 核对已有能量与循环坐标内容 |
| `Lecture_Notes/chapters/lecture15.tex` | `a837eeea5e92cfe3602006a4cca4329cd2c868bb` | Hamilton 形式的衔接起点 |

上述固定版本记录初版制作时的参考来源；当时仅只读访问参考仓库。本次修订按用户要求直接更新本地 `Hamiltonian_Supplement`，以用户提供的 `Question_sheet/HW-10.pdf`（2 页，三题各 10 分）为 HJT 考试流程的题型依据。原题 PDF 未修改，SHA-256 记录于 `verification/validation.json`。

第 3 题先给适用于一般实常数 `k` 的局部求积解；显式反三角原函数另注明 `k>0`、`Lambda>2mk`、`E>omega sqrt(Lambda)` 等条件。指南没有把这些附加条件误当作原题条件。
