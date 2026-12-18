"""Check the two built PDFs with PyMuPDF and record current delivery metadata.

Run after compiling both documents, rendering/reviewing the pages, and running
verify_math.py plus verify_hw10.py. Visual review is recorded separately.
"""
from pathlib import Path
import hashlib
import json
import re
import pymupdf

root = Path(__file__).resolve().parents[1]


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def inspect(name):
    path = root / 'build' / (name + '.pdf')
    doc = pymupdf.open(path)
    texts = [page.get_text() for page in doc]
    assert all(text.strip() for text in texts), 'Blank page'
    assert not any('??' in text or '\ufffd' in text for text in texts)
    fonts = set()
    outside = []
    for page in doc:
        assert abs(page.rect.width-595.276) < .2
        assert abs(page.rect.height-841.89) < .2
        for font in page.get_fonts(full=True):
            fonts.add(font[0])
        for block in page.get_text('dict')['blocks']:
            for line in block.get('lines', []):
                bounds = pymupdf.Rect(line['bbox'])
                if (bounds.x0 < -.5 or bounds.y0 < -.5 or
                        bounds.x1 > page.rect.width+.5 or
                        bounds.y1 > page.rect.height+.5):
                    outside.append([page.number+1, list(bounds)])
    assert not outside, outside
    assert all(doc.extract_font(xref)[3] for xref in fonts)
    log = (root / 'build' / (name + '.log')).read_text()
    assert not re.search(r'Warning|Overfull|Underfull|Missing character|^!', log, re.M)
    all_text = ''.join(''.join(text.split()) for text in texts)
    for phrase in ['一页流程卡', '类型一', '类型二', '类型三', '交卷前的六项排错']:
        assert phrase in all_text, phrase
    return {
        'pages': len(doc),
        'format': 'A4',
        'bookmarks': len(doc.get_toc()),
        'all_fonts_embedded': True,
        'embedded_fonts': len(fonts),
        'blank_pages': 0,
        'out_of_page_text_lines': len(outside),
        'latex_warnings': 0,
        'overfull_boxes': 0,
        'underfull_boxes': 0,
        'missing_character_warnings': 0,
        'unresolved_references': 0,
        'sha256_pdf': sha(path),
        'sha256_tex': sha(root / (name + '.tex')),
        'hjt_section_pdf_page': next((row[2] for row in doc.get_toc()
            if row[0] == 1 and 'HJT' in row[1]), None),
    }


original_checks = int(re.search(r'(\d+) symbolic checks passed',
    (root / 'verification/math_checks.txt').read_text()).group(1))
new_checks = int(re.search(r'(\d+) HW10 symbolic checks passed',
    (root / 'verification/hw10_math_checks.txt').read_text()).group(1))
record = {
    'date': '2026-12-06',
    'compiler': 'XeLaTeX / latexmk, TeX Live 2024',
    'main_document': inspect('Hamiltonian_Supplement_ZH'),
    'hw10_guide': inspect('HW10_HJT_Exam_Guide_ZH'),
    'worked_examples': {'foundation': 7, 'hw10': 3},
    'self_test_questions': 16,
    'self_test_solutions': 16,
    'symbolic_checks': {'original': original_checks, 'hw10': new_checks,
                        'total': original_checks+new_checks},
    'source_hw10': {'file': 'Question_sheet/HW-10.pdf', 'pages': 2,
        'sha256': sha(root.parent / 'Question_sheet/HW-10.pdf'),
        'scope': 'Problems 1 and 2 on PDF page 1; Problem 3 on PDF page 2'},
    'initial_reference_commit': '8fe3303a9da8723e00e18b9c48b02b58e074a193',
    'scope': 'Algebra and stated local branches; optional elementary primitives '
             'assume k>0, Lambda>2mk, E>omega sqrt(Lambda), 0<theta<pi. '
             'The quadrature solution covers arbitrary real k in allowed domains.',
    'visual_review_record': 'See quality_report.md for the final rendered-page review.',
}
(root / 'verification/validation.json').write_text(
    json.dumps(record, ensure_ascii=False, indent=2)+'\n')
print(json.dumps(record, ensure_ascii=False, indent=2))
