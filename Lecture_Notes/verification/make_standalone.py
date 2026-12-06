#!/usr/bin/env python3
"""Expand the modular notes into the self-contained delivery source."""
from pathlib import Path
import re

root = Path(__file__).resolve().parents[1]
source = (root / 'main.tex').read_text()


def expand(match):
    path = root / (match.group(1) + '.tex')
    return path.read_text().rstrip() + '\n'


standalone = re.sub(r'\\input\{(chapters/[^}]+)\}', expand, source)
assert r'\input{' not in standalone, 'Unexpanded input remains'
(root / 'PHY5110_Notes.tex').write_text(standalone)
print('Expanded main.tex and all chapters into PHY5110_Notes.tex')
