# PHY5110 Hamiltonian mechanics 中文补充讲义

28 页独立中文讲义，接续指定仓库的中文复习笔记及 Lecture 15 最后一节。原复习笔记中的约束、两条 E–L 推导、单摆/双摆和相对论章节不再重写。为使新推导自洽，保留动量、Hamiltonian 和 E–L 方程等必要起点。

## 文件

- `Hamiltonian_Supplement_ZH.pdf`：已实际编译、核查的阅读版本。
- `Hamiltonian_Supplement_ZH.tex`：自包含中文 LaTeX 源文件，无需原仓库、外部图片或参考文献数据库。
- `verification/verify_math.py`：29 项 SymPy 代数检查。
- `verification/math_checks.txt`：符号检查结果。
- `verification/validation.json`：页数、内容、字体、交叉引用和版面检查结果。
- `verification/compile.log`：最终编译日志。

## 内容

1. Legendre transformation：斜率变量、局部可逆性、固定变量、一般二次型。
2. Hamilton 方程：从 Legendre 微分与相空间作用量两条路线推导。
3. Poisson bracket：演化、守恒、Jacobi 恒等式和经典角动量。
4. Canonical transformation：基本括号与辛矩阵判据、总体积不足的反例。
5. 生成函数：从同一个一形式推导四种类型、符号、非退化条件与时间修正。
6. Hamilton–Jacobi：K=0、完全积分、初始条件、端点作用量。
7. 变量分离和作用量积分：分离常数、W=∫p dq 的来源、能量导数恢复时间、转向点与分支、闭合作用量和角变量。
8. Kepler 综合例题：循环坐标、径向作用量、角度和时间积分、圆锥曲线与偏近点角。
9. 16 道自测题。
10. 逐题解答、推导核查表与来源说明。

共 7 个完整例题：耦合动能、角动量括号、非线性正则坐标、含时平移、自由粒子 HJ、谐振子 HJ 与作用量、Kepler 势。

## 编译

推荐使用较完整的 TeX Live 或 MacTeX，或在 Overleaf 中选择 XeLaTeX。需要 `ctex`、Fandol 字体、`amsmath`、`amssymb`、`mathtools`、`bm`、`geometry`、`booktabs`、`array`、`longtable`、`enumitem`、`fancyhdr`、`needspace`、TikZ、`tcolorbox` 和 `hyperref`。标准中文 TeX Live 安装通常可提供这些包。不需要 shell escape。

在此文件所在目录运行：

```sh
mkdir -p build
latexmk -xelatex -interaction=nonstopmode -halt-on-error -outdir=build Hamiltonian_Supplement_ZH.tex
```

没有 latexmk 时，运行 XeLaTeX 三次，使目录和交叉引用收敛：

```sh
mkdir -p build
xelatex -interaction=nonstopmode -halt-on-error -output-directory=build Hamiltonian_Supplement_ZH.tex
xelatex -interaction=nonstopmode -halt-on-error -output-directory=build Hamiltonian_Supplement_ZH.tex
xelatex -interaction=nonstopmode -halt-on-error -output-directory=build Hamiltonian_Supplement_ZH.tex
```

也可使用 Tectonic；本次 PDF 实际使用 Tectonic 0.17.0 编译，内部采用 XeTeX 排版并自动处理多遍编译。首次使用需要联网下载 TeX 包，之后通常使用缓存：

```sh
mkdir -p build
tectonic -X compile Hamiltonian_Supplement_ZH.tex --outdir build --keep-logs --keep-intermediates
```

输出为 `build/Hamiltonian_Supplement_ZH.pdf`。A4、100% 比例打印即可。配色在灰度下也能区分框线和层次。

## 数学核验

安装 Python 3 和 SymPy 后可选运行：

```sh
python verification/verify_math.py
```

编译 PDF 不需要 Python 或 SymPy。符号核验检查关键代数恒等式，不能代替对局部可逆性、完全积分、分支和全局单值性的论证，这些条件已在正文单独说明。

## 参考范围与版本

参考仓库：https://github.com/OA3lllhhy/2610Course_Phy5410_CMSR

读取日期：2026-12-06。固定版本：`8fe3303a9da8723e00e18b9c48b02b58e074a193`。

| 参考文件 | 文件 blob SHA | 用途 |
| --- | --- | --- |
| `Exam_Review/PHY5110_Exam_Review_ZH.tex` | `831b68371d06bb5b820560d33f72eb72b54569b3` | 已有内容边界、中文写法与版式 |
| `Exam_Review/PHY5110_A4_Reference_Sheet.tex` | `60b09ed3cb4c31b19c1601bd760a2a91a24513f9` | 核对已有能量与循环坐标内容 |
| `Lecture_Notes/chapters/lecture15.tex` | `a837eeea5e92cfe3602006a4cca4329cd2c868bb` | Hamilton 形式的衔接起点 |

仓库只被读取，没有写入。未访问或改动用户电脑上的 CMSR 工作区。此文件包不包含参考仓库的原笔记副本。Poisson bracket 之后的展开和练习是新的补充，不能据此推定考试范围。
