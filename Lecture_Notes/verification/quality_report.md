# Final validation record

Date: 4 November 2026

- Scope: one English document covering Lectures 1-15.
- Sources: 12 single-lecture PDFs plus the combined `Lecture13-14.pdf` and `Lecture15.pdf`, 175 pages in total, including title and blank pages. Every source page was inspected as an image and has exactly one coverage record. The combined six-page file is indexed as lecture 13, pages 1--6; its pages 1--4 are reconstructed in Chapter 13 and pages 5--6 in Chapter 14.
- Output: 78 A4 pages; 133 navigable PDF bookmarks.
- Cover: "Lecture Notes"; subtitle gives the revised content range and "A detailed, checked reconstruction of 175 source pages".
- Mathematical audit: 151 checks in `verify.py` plus 30 checks in `verify_13_15.py`, 181 successful exact, numerical and coverage assertions; zero failures. The audit includes the earlier collision, constraint and variational checks, plus the Galilean/Lorentz, electromagnetic, rigidity, system-mass and relativistic-action checks, and the new total-derivative, Jacobi-integral, cyclic-coordinate, central-force, phase-space and Hamiltonian checks.
- Assumptions and regimes: constant particle mass, positive-energy branches, ideal constraints, coordinate regularity and Newtonian limits are stated where required. Supplementary material is identified. A cited theorem is not represented as an elementary proof. The damping coefficient is written $b$ because $c$ denotes the speed of light throughout.
- Notation: boost and particle velocities/Lorentz factors are distinguished; invariant mass, metric signature, four-vector components, SI electromagnetic normalization, COM energy, work, potential functions, scattering ratios and variation directions are harmonized across the document. The Jacobi integral $h$, the Hamiltonian $H$ and the planar angular momentum $p_\theta$ are defined once in the notation table and used consistently.
- Physical continuity: explanatory connections accompany the sequence from frames and light to spacetime geometry, four-vectors, force, conserved system quantities, scattering, constrained mechanics, stationary action, invariance and conservation, cyclic coordinates, the effective potential, velocity phase space and Hamilton's equations.
- Compilation: standalone source compiled with pdfLaTeX/latexmk from TeX Live 2024; no warnings, unresolved references, overfull boxes or underfull boxes in the final log.
- Visual inspection: all pages were reviewed as rendered images, including the three new chapters and both appendices. Changed pages were re-rendered and reviewed after pagination corrections. Tables, plots, equations, page numbering and section starts were inspected. No remaining visible clipping or overlap was found.
- Standalone equivalence: the standalone source is generated from `main.tex` and `chapters/`; text and rendered pixels on all 78 pages match the modular build at the QA rendering resolution.
- PDF checks: no blank pages, unresolved-reference markers or replacement characters; cover and navigation verified.
- Source integrity: original PDFs were read only. SHA-256 fingerprints and page counts are recorded in source_manifest.json.

## Deliverable fingerprints

- PDF SHA-256: `30f68d5d95ccecd89599a751fad0074a4aeb39e18e4421cdd8f9e0a828f6ef93`
- Standalone LaTeX SHA-256: `c66ae8f9dc97d7081212384fd1219ac2ee0f30dfeed0dab8c3fe8497bbc31e0b`

The complete mathematical audit output accompanies this record. The document's Appendix B records corrections and qualifications by source location; Appendix C identifies the two primary references consulted for conventions and theorem scope.
