from pathlib import Path
from pypdf import PdfReader,PdfWriter
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor
import io,sys
src=Path(sys.argv[1]);dst=Path(sys.argv[2]);r=PdfReader(src);assert len(r.pages)==88
b=io.BytesIO();c=canvas.Canvas(b,pagesize=(842,595));c.setFillColor(HexColor('#102b46'));c.rect(0,0,842,595,fill=1,stroke=0);c.setFillColor(HexColor('#4dd0c2'));c.rect(58,430,72,6,fill=1,stroke=0)
c.setFont('Helvetica',13);c.drawString(58,470,'Xee ANALYSIS  /  DEDICATED SCENARIO')
c.setFillColor(HexColor('#ffffff'));c.setFont('Helvetica-Bold',38);c.drawString(58,365,'90% signal-window scenario')
c.setFont('Helvetica',17);c.drawString(58,325,'SR-only fits: no CR data and no explicit SM resonance tails')
c.setFont('Helvetica',14)
for y,t in [(255,'86   Window comparison: nominal 90% versus 95%'),(223,'87   Retained signal acceptance and mass-selection tables'),(191,'88   Validation status and toy-launcher provenance correction'),(159,'89   Expected and observed limits: all 69 mass hypotheses')]:c.drawString(58,y,t)
c.setFillColor(HexColor('#b9d5e7'));c.setFont('Helvetica',11);c.drawString(58,83,'The comparison with 95% is included here as context for the 90% scenario.');c.drawString(58,63,'Limit results are available. Correctly configured 90% toy validation remains pending.');c.drawRightString(785,30,'1 December 2026  |  85');c.save();b.seek(0)
w=PdfWriter();w.append(r,pages=list(range(66)),import_outline=False);w.append(r,pages=list(range(68,86)),import_outline=False);w.append(PdfReader(b),import_outline=False)
for idx in [66,67,86,87]:
 page=w.add_page(r.pages[idx])
 if idx in [66,67]:
  x=float(page.mediabox.width);y=float(page.mediabox.height);o=io.BytesIO();cc=canvas.Canvas(o,pagesize=(x,y));cc.setFillColorRGB(1,1,1);cc.rect(x-65,0,65,45,fill=1,stroke=0);cc.setFillColorRGB(.25,.25,.25);cc.setFont('Helvetica',9);cc.drawRightString(x-24,10,str(len(w.pages)));cc.save();o.seek(0);page.merge_page(PdfReader(o).pages[0])
w.add_outline_item('Analysis and historical studies',0);w.add_outline_item('Updated 95% diagnostics',66)
parent=w.add_outline_item('90% signal-window scenario',84)
for title,p in [('Window comparison',85),('Acceptance and mass selection',86),('Provenance correction and pending validation',87),('Expected and observed limits',88)]:w.add_outline_item(title,p,parent=parent)
w.write(dst);assert len(PdfReader(dst).pages)==89
print('89 pages; 90% section starts on page 85')
