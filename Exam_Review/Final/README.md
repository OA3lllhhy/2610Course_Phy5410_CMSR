# PHY5110 期末复习资料

- `output/pdf/PHY5110_Final_A4.pdf` 是英语单面 A4 速查表。打印选纵向、A4、实际大小 100%、单面。正文 8.2 pt，角标与上下标较小。公式、图形均为矢量，已检查灰度渲染。
- `output/pdf/PHY5110_Final_Guide_ZH.pdf` 是 20 页中文复习宝典。第 1 页列重做顺序与手写作业易错处，第 2 页按题号查找，第 3–18 页是推导与变式，第 19–20 页是自编练习和答案。青色索引和页眉页脚可点击。
- A4 的 R1–R4 指 `Origin_Notes/CMSR NOTE review lecture.pdf` 的四页，不是作业号。HW8.2 指 HW-8 第 2 题。HW4 两题按原题 PDF 页序编号。
- 排序依据为复习课与作业的重合度，结合往届反馈选择练习方式。未获得正式试卷或题型配分。PS 文件仅用来辅助对照个人作答。

## 本地课程资料

题面来自 `Question_sheet/HW-1.pdf` 至 `HW-10.pdf`，共 34 道大题。对照材料包括 PS1–10、已有的 HW6/7 中文解、HW10 HJ 补充讲义及英文综合笔记。源文件指纹与页数见 `verification/input_manifest.json`。资料包不包含原作业和个人手写件。

## 复现

两个 LaTeX 源文件可各自独立编译，不依赖外部图片。使用 TeX Live 2024、Fandol、ctex、newtx、TikZ 和 XeLaTeX。在当前目录执行下列命令。检查脚本使用 SymPy 1.14.0、PyMuPDF 1.26.7 和 Pillow。

```sh
mkdir -p build output/pdf
latexmk -xelatex -halt-on-error -interaction=nonstopmode -outdir=build PHY5110_Final_A4.tex
latexmk -xelatex -halt-on-error -interaction=nonstopmode -outdir=build PHY5110_Final_Guide_ZH.tex
python3 verification/check_math.py
python3 verification/check_a4.py
python3 verification/check_guide.py
cp build/PHY5110_Final_A4.pdf build/PHY5110_Final_Guide_ZH.pdf output/pdf/
```

60 项核验覆盖选定的符号恒等式和数值例题。PDF 检查覆盖页数、尺寸、边距、文字、字体嵌入、书签及内部链接。检查脚本将预览图写入 tmp/pdfs。
