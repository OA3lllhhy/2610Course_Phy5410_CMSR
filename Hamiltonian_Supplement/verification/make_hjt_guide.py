"""Extract the self-contained HW10 exam section into its own LaTeX guide."""
from pathlib import Path

root = Path(__file__).resolve().parents[1]
source = (root / 'Hamiltonian_Supplement_ZH.tex').read_text()
begin = '% BEGIN HJT_EXAM_GUIDE'
end = '% END HJT_EXAM_GUIDE'
assert source.count(begin) == source.count(end) == 1
section = source.split(begin, 1)[1].split(end, 1)[0].strip()
preamble = source.split(r'\begin{document}', 1)[0]
extra = r'''
\fancyhead[L]{\small PHY5110\quad HJT 考场解题指南}
\fancyhead[R]{\small HW10 三类题型}
\hypersetup{pdftitle={PHY5110 HJT考场解题流程与HW10三类题型},
pdfsubject={Hamilton-Jacobi theory exam workflow, HW10 Problems 1--3}}
\begin{document}
\pagenumbering{arabic}
'''
output = preamble + extra + section + '\n\\end{document}\n'
target = root / 'HW10_HJT_Exam_Guide_ZH.tex'
target.write_text(output)
print(f'Generated {target.name} from the marked supplement section.')
