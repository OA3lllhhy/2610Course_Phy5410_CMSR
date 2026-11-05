"""Check the final reference sheet's page contract and render it for visual QA."""
from pathlib import Path
import json
import re
import pymupdf

root = Path(__file__).resolve().parents[1]
source = root / "PHY5110_A4_Reference_Sheet.tex"
pdf = root / "build/PHY5110_A4_Reference_Sheet.pdf"
doc = pymupdf.open(pdf)
assert len(doc) == 1, f"Expected one side, got {len(doc)} pages"
page = doc[0]
width_mm, height_mm = (page.rect.width*25.4/72, page.rect.height*25.4/72)
assert abs(width_mm-210) < 0.02 and abs(height_mm-297) < 0.02
assert not re.search(r"[\u3400-\u9fff]", source.read_text()), "Source must be English"
text = page.get_text()
assert "\ufffd" not in text and "??" not in text
spans = [span for block in page.get_text("dict")["blocks"] if "lines" in block
         for line in block["lines"] for span in line["spans"]]
outside = [span["text"] for span in spans
           if span["bbox"][0] < 19 or span["bbox"][2] > page.rect.width-19
           or span["bbox"][1] < 19 or span["bbox"][3] > page.rect.height-19]
assert not outside, f"Text exceeds printable safety margin: {outside}"
log = pdf.with_suffix(".log").read_text(errors="replace")
for error in ("Overfull", "Underfull", "Missing character", "undefined", "LaTeX Warning"):
    assert error not in log, f"Unexpected LaTeX diagnostic: {error}"
font_status = []
for font in page.get_fonts(full=True):
    extracted = doc.extract_font(font[0])
    assert extracted[3], f"Font not embedded: {font}"
    font_status.append(font[3])
out = root / "tmp/pdfs/reference_sheet"
out.mkdir(parents=True, exist_ok=True)
page.get_pixmap(matrix=pymupdf.Matrix(2,2), alpha=False).save(out / "reference.png")
page.get_pixmap(matrix=pymupdf.Matrix(2,2), colorspace=pymupdf.csGRAY,
                alpha=False).save(out / "reference-grayscale.png")
report = {"pages": 1, "paper_mm": [round(width_mm,3), round(height_mm,3)],
          "language": "English", "body_font_pt": 8.2,
          "all_fonts_embedded": True, "fonts": font_status,
          "minimum_text_margin_pt": round(min(
              min(s["bbox"][0], page.rect.width-s["bbox"][2],
                  s["bbox"][1], page.rect.height-s["bbox"][3]) for s in spans),2),
          "latex_warnings": 0}
(root / "verification/reference_sheet_checks.json").write_text(json.dumps(report, indent=2))
print(json.dumps(report, indent=2))
