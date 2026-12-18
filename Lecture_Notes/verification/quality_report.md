# Lecture notes validation, 15 December 2026

## Scope and sources

The continuous English edition covers Lectures 1–25. The 24 numbered source files contain 338 pages. All source page counts and SHA-256 values matched the manifest. Lecture13-14.pdf is indexed under 13 and Lecture17.pdf follows PDF order. The separate review lecture is outside this series. None of the source PDFs changed.

The new chapter reconstructs all 18 rendered pages of Lecture25.pdf. The original coverage entries were preserved and 18 entries added to Appendix A and coverage.json. Appendix B records the qualifications. Appendix C adds references for Liouville–Arnold, analytic KAM and the Levinson–Smith theorem.

## Mathematical checks

All 388 checks passed. The per-suite counts in verification_results.txt are 151, 30, 20, 22, 23, 13, 26, 63 and 40. The last suite checks the saddle, torus flow, oscillator rescaling, resonance, linear damping, van der Pol energy and divergence, the weak-damping envelope and the slow and fast equations. The theorem statements depend on their stated hypotheses and references. These algebraic and numerical tests do not prove the theorems.

For Figure 25.4, vdp_profiles.py integrates the scaled equation with fourth-order Runge–Kutta from (2, 0). It discards the first 100 units of dimensionless time and estimates consecutive maxima by interpolating positive-to-negative velocity crossings. For strengths 0.2 and 6 the periods are approximately 6.298877 and 13.061876. Halving the step from 0.002 to 0.001 changed each period and peak by less than 0.000002. The absolute integrated work over each cycle was below 0.000001. The audit also compared the plotted coordinates against regenerated ones.

## Build and layout

- Both modular and standalone builds completed with pdfLaTeX and latexmk (TeX Live 2024). Neither final log contained warnings, missing characters, overfull boxes or underfull boxes.
- The final PDF has 145 A4 pages, including the cover, nine Roman-numbered pages and 135 Arabic-numbered pages. Lecture 25 spans PDF pages 121–127 (printed pages 111–117). Appendix A begins on PDF page 128.
- All 192 bookmarks matched across builds. All 20 font resources were embedded. Every page contained text and no unresolved-reference or replacement-character markers were found.
- PyMuPDF 1.26.7 produced identical text and pixel arrays at 110 dpi for corresponding pages of the two builds. All 110 body pages of Lectures 1–24 also matched the previous published PDF in text and pixels.
- The overview sheets and detailed views of the new material, notation, contents, source table, corrections and references were reviewed. The chapter now occupies seven pages with the two earlier short spill pages eliminated.

## Deliverable fingerprints

- PDF SHA-256 `059baf622f2fa51c15289f68df35f3353bae360bc3d90f9e69f1eeb0c2eb4a0b`
- Standalone LaTeX SHA-256 `3fd8b89fd6ebacdd5f0d4147b33b978c354169cea9b3acf48aeb7382963bcca6`
