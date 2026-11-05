"""Render every page and report geometry; requires PyMuPDF and Pillow."""
from pathlib import Path
import json
import pymupdf
from PIL import Image, ImageOps, ImageDraw

root = Path(__file__).resolve().parents[1]
pdf_path = root / "build/PHY5110_Exam_Review_ZH.pdf"
out = root / "tmp/pdfs"
out.mkdir(parents=True, exist_ok=True)
doc = pymupdf.open(pdf_path)
records, thumbnails = [], []
for index, page in enumerate(doc):
    pix = page.get_pixmap(matrix=pymupdf.Matrix(1.15, 1.15), alpha=False)
    target = out / f"page-{index+1:02}.png"
    pix.save(target)
    thumb = Image.open(target).convert("RGB")
    thumb.thumbnail((350, 495))
    canvas = Image.new("RGB", (370, 530), "#dddddd")
    canvas.paste(thumb, ((370-thumb.width)//2, 22))
    ImageDraw.Draw(canvas).text((10, 7), f"PDF page {index+1}", fill="black")
    thumbnails.append(canvas)
    text = page.get_text()
    assert "??" not in text, (index+1, "unresolved reference")
    assert "\ufffd" not in text, (index+1, "replacement character")
    spans = [span for block in page.get_text("dict")["blocks"]
             if "lines" in block for line in block["lines"] for span in line["spans"]]
    bad = [span["text"] for span in spans
           if span["bbox"][0] < 20 or span["bbox"][2] > page.rect.width-20
           or span["bbox"][1] < 10 or span["bbox"][3] > page.rect.height-10]
    records.append({"physical_page": index+1, "characters": len(text),
                    "safety_margin_violations": bad})
    assert not bad, (index+1, bad)
for start in range(0, len(thumbnails), 9):
    sheet = Image.new("RGB", (3*370, 3*530), "white")
    for offset, thumb in enumerate(thumbnails[start:start+9]):
        sheet.paste(thumb, ((offset%3)*370, (offset//3)*530))
    sheet.save(out / f"contact-{start//9+1:02}.png")
report = {"pages": len(doc), "toc_entries": len(doc.get_toc()),
          "records": records}
(root / "verification/pdf_geometry.json").write_text(
    json.dumps(report, ensure_ascii=False, indent=2))
print(json.dumps({"pages": len(doc), "toc_entries": len(doc.get_toc()),
                  "all_pages_rendered": True, "geometry_passed": True}))
