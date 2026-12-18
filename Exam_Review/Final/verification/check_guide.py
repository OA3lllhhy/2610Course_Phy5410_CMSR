import fitz, json, re
from pathlib import Path
from PIL import Image
base=Path(__file__).resolve().parents[1]
name='PHY5110_Final_Guide_ZH'
log=(base/f"build/{name}.log").read_text()
assert not re.search('Warning|Overfull|Underfull|Missing character|undefined',log)
d=fitz.open(base/f'build/{name}.pdf')
assert len(d)==20 and [e[2] for e in d.get_toc()]==list(range(1,21))
count=0
fonts=set()
out=base/'tmp/pdfs'
out.mkdir(exist_ok=True,parents=True)
for i,p in enumerate(d):
 assert abs(p.rect.width-595.28)<.1 and abs(p.rect.height-841.89)<.1
 assert len(p.get_text())>600 and "??" not in p.get_text() and "\ufffd" not in p.get_text()
 for r in p.get_fonts():
  assert d.extract_font(r[0])[3]
  fonts.add(r[0])
 for link in p.get_links():
  assert 0<=link['page']<20
  assert link['nameddest']=='pg'+str(link['page']+1)
  count+=1
 for w in p.get_text("words"):
  assert w[0]>35 and w[2]<p.rect.width-35 and w[1]>15 and w[3]<p.rect.height-14, (i,w)
 if i%4==0: sheet=Image.new('RGB',(1120,1584),'white')
 pix=p.get_pixmap(matrix=fitz.Matrix(.935,.935))
 sheet.paste(Image.frombytes('RGB',(pix.width,pix.height),pix.samples),(i%2*560,(i%4)//2*792))
 if i%4==3:sheet.save(out/f'final{i//4}.png')
assert 'HW8.2' in d[0].get_text()
report=dict(pages=len(d),bookmarks=len(d.get_toc()),internal_links=count,embedded_fonts=len(fonts),paper='A4',latex_warnings=0)
print(report)
(base/'verification/guide_checks.json').write_text(json.dumps(report,indent=2)+'\n')
