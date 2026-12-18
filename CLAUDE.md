# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## What this repository is

A LaTeX course-notes project for PHY5110 (Classical Mechanics and Special Relativity), not a software application. Three independent deliverables are built from source, and their algebra is audited with SymPy:

| Deliverable | Source | Toolchain | Output | Pages |
|---|---|---|---|---|
| English lecture notes (Lectures 1–25) | `Lecture_Notes/main.tex` + `chapters/` | pdfLaTeX / latexmk | `Lecture_Notes/output/pdf/PHY5110_Notes.pdf` | 145 |
| Chinese exam review | `Exam_Review/PHY5110_Exam_Review_ZH.tex` | XeLaTeX (ctex, Fandol) | `Exam_Review/output/pdf/PHY5110_Exam_Review_ZH.pdf` | 36 |
| English A4 reference sheet | `Exam_Review/PHY5110_A4_Reference_Sheet.tex` | XeLaTeX | `Exam_Review/output/pdf/PHY5110_A4_Reference_Sheet.pdf` | 1 (hard contract) |

`Origin_Notes/` holds the original lecture PDFs (Lectures 1–25, with `Lecture13-14.pdf` combined) and is read-only source material. `PS/` and `Question_sheet/` hold problem-set and homework PDFs and are static.

## Architecture and provenance chain

The lecture notes are a reconstruction, and their value depends on traceability:

1. Each chapter is one file, `chapters/lectureNN.tex`, beginning with `\chapter{...}\label{ch:NN}`.
2. Every section carries `\source{LectureN, pp. x--y}` pointing at the original pages.
3. `chapters/appendices.tex` Appendix A is a page-by-page coverage table; `verification/coverage.json` is its machine-readable form: 338 records for Lectures 1–25 (the combined file is indexed as lecture 13, pages 1–6, leaving lecture 14 empty).
4. `verification/verify.py` asserts that exactly those 338 distinct page records exist.
5. `verification/quality_report.md` records final page count, check counts, and PDF hashes.

Adding or re-scoping a lecture therefore requires updating all of: the chapter file, `main.tex`, `PHY5110_Notes.tex`, `coverage.json`, the Appendix A table, the expected page counts in `verify.py`, and the quality report.

**Standalone source.** `Lecture_Notes/PHY5110_Notes.tex` is a flattened copy of `main.tex` with every `\input{chapters/...}` expanded. Regenerate it after chapter edits with `.venv/bin/python verification/make_standalone.py`; the modular and standalone outputs must match.

**Exam_Review is independent.** It does not `\input` the lecture chapters, so results and conventions must be kept consistent manually. The A4 sheet is under a hard one-page contract enforced by `verification/verify_reference_sheet.py`: exactly one A4 page, 8.2 pt body, English-only source, embedded fonts, printable margins, and zero LaTeX warnings. Any edit must still fit one page and rerun that check.

**Stale/legacy files — do not treat as current:**
- `Lecture_Notes/build/make_appendices.py` asserts 160 records and only Lectures 1–12; running it would rewrite `coverage.json` and Appendix A with the old scope.
- `Lecture_Notes/verification/source_manifest.json` now covers Lectures 1–25 (338 pages).
- `Lecture_Notes/verification/verify_09_12.py` and `chapters/appendices_old.tex` are superseded audits/content.
- `Lecture_Notes/build/PHY5110_Notes.pdf` is refreshed by the standalone build; recompile before copying anything from `build/`.

**Current scope gap:** `Question_sheet/HW-6.pdf` is not incorporated into the notes. Lectures 16–25 are covered by Chapters 16–25.

**Build outputs.** Keep the tracked intermediates in the lecture, midterm and HW6–7 build directories. Rebuilding modifies tracked files. The final review and Hamiltonian supplement use local build directories. Commit their published PDFs, sources and verification records. See the root README for paths.

## Commands

### English lecture notes

```sh
cd Lecture_Notes

# Refresh standalone source after edits
.venv/bin/python verification/make_standalone.py

# Development build -> build/main.pdf
latexmk -pdf -interaction=nonstopmode -halt-on-error -outdir=build main.tex

# Standalone/deliverable build -> build/PHY5110_Notes.pdf
latexmk -pdf -interaction=nonstopmode -halt-on-error -outdir=build PHY5110_Notes.tex

# Publish the deliverable (expect 145 pages)
cp build/PHY5110_Notes.pdf output/pdf/PHY5110_Notes.pdf
```

`pdflatex` run three times is the equivalent fallback. TeX Live 2024/MacTeX with `newtx`, `tcolorbox`, `tikz`, and `pgfplots` is required. Figures are inline TikZ/PGFPlots: no external images, bibliography, or shell escape.

### Lecture-note audits

```sh
cd Lecture_Notes
.venv/bin/python verification/verify.py          # expect 151 checks passed
.venv/bin/python verification/verify_13_15.py    # expect 30 checks passed
.venv/bin/python verification/verify_16.py       # expect 20 checks passed
.venv/bin/python verification/verify_17.py       # expect 22 checks passed
.venv/bin/python verification/verify_18.py       # expect 23 checks passed
.venv/bin/python verification/verify_19.py       # expect 13 checks passed
.venv/bin/python verification/verify_20.py       # expect 26 checks passed
.venv/bin/python verification/verify_21_24.py    # expect 63 checks passed
.venv/bin/python -B verification/verify_25.py    # expect 40 checks passed
```

The committed `.venv` has SymPy 1.14.0 (`verification/requirements.txt`). Recreate with `python3 -m venv .venv && .venv/bin/python -m pip install -r verification/requirements.txt`. Scripts resolve `coverage.json` relative to their own directory, so the working directory does not matter.

### Chinese exam review and A4 sheet

```sh
cd Exam_Review
mkdir -p build
xelatex -interaction=nonstopmode -halt-on-error -output-directory=build PHY5110_Exam_Review_ZH.tex    # run 3x for TOC/refs
xelatex -interaction=nonstopmode -halt-on-error -output-directory=build PHY5110_A4_Reference_Sheet.tex
cp build/PHY5110_Exam_Review_ZH.pdf build/PHY5110_A4_Reference_Sheet.pdf output/pdf/
```

Requires `ctex`, Fandol fonts, `newtx`, `tikz`, `tcolorbox`, `mathtools`. The A4 sheet is printed at 100%, A4, single-sided.

### Exam-review audits

```sh
cd Exam_Review
python3 verification/verify_math.py              # expect 34 checks, needs SymPy
python3 verification/render_verify.py            # renders every page, needs PyMuPDF + Pillow
python3 verification/verify_reference_sheet.py   # page/font/margin contract, needs PyMuPDF
```

`render_verify.py` and `verify_reference_sheet.py` read `build/*.pdf`, so build first. The system `python3` currently lacks SymPy, PyMuPDF, and Pillow; install them in a venv before running these.

## Editing conventions

- Never modify `Origin_Notes/`; it is the immutable provenance record.
- Use the document's editorial macros instead of ad-hoc formatting: `\source`, `\supplement`, `keyresult`, `clarification`, `example`, `connection`, `\checked` (defined in `Lecture_Notes/main.tex`). Clarification boxes must be mirrored in Appendix B; supplementary material must be labelled as such, and approximations distinguished from exact equalities.
- Notation is global and enforced by the table in `chapters/preface.tex`: `m` is invariant mass; `c` is light speed (the damping coefficient is `b`); boost and particle Lorentz factors are distinguished; metric signature is `(1,-1,-1,-1)`; `s = c²P·P = W²`. Add any new symbol to that table.
- Keep languages separate: English in `Lecture_Notes/` and the A4 sheet, Chinese in the exam review. The A4 sheet's English-only status is machine-checked.
- Subdirectory `README.md` files are authoritative for build and audit details; update them when commands or scope change.
