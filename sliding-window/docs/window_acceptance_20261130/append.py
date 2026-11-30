from pathlib import Path
from io import BytesIO
import sys,json
from pypdf import PdfReader,PdfWriter
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.utils import simpleSplit
from reportlab.platypus import Table,TableStyle
from reportlab.lib import colors
p=Path(__file__).resolve().parent;source=Path(sys.argv[1]);reader=PdfReader(source);assert len(reader.pages)==66
buf=BytesIO();c=Canvas(buf,pagesize=(842,650))
def header(title):
 c.setFillColorRGB(.1,.32,.39);c.setFont('Helvetica-Bold',10);c.drawString(38,620,'WINDOW ACCEPTANCE / 30 NOVEMBER 2026')
 c.setFillColorRGB(.07,.12,.16);c.setFont('Helvetica-Bold',20);c.drawString(38,583,title)
def para(text,y):
 c.setFont('Helvetica',11)
 for l in simpleSplit(text,'Helvetica',11,760):c.drawString(38,y,l);y-=16
 return y

def footer(n):
 c.setFont('Helvetica',9);c.drawString(38,22,'Nominal DCB parameters; full-signal integral; common window for all four eras.');c.drawRightString(802,22,str(n));c.showPage()
header('Fit windows: nominal 90% versus 95%')
c.drawImage(str(p/'fit_windows_90_vs_95.png'),24,205,794,300,preserveAspectRatio=True,anchor='c')
para('Light blue: nominal 95% window. Dark blue: nominal 90% window. Hatched regions: excluded CR bins. The dotted line is the tested signal mass. The coloured bands show the actual bin-aligned fitted range, not confidence or uncertainty bands.',158)
para('For each target fraction, the common window envelopes the shortest full-DCB intervals of the four eras, then rounds outwards to original bin edges and removes CR bins. Therefore its retained signal fraction may be below the nominal target near a CR.',96)
footer(67)
header('Mass selection using retained signal acceptance')
para('Selection criterion: integrate the nominal signal DCB over the actual SR segments, divide by its full integral, and require the target fraction in every era. The tables use the minimum of the four era-specific fractions. CR definitions remain unchanged.',547)
for y,target,rows in [(480,90,[['Low','0.4-0.6','None'],['Middle','1.4-2.6','1.2, 1.3, 2.7'],['High','4.6-8.6','4.1-4.5; 8.7-9.0']]),(300,95,[['Low','0.4-0.5','0.6'],['Middle','1.5-2.5','1.2-1.4; 2.6-2.7'],['High','5.0-8.4','4.1-4.9; 8.5-9.0']])]:
 a=json.load(open(p/f'acceptance{target}.json'));n=sum(x[f'pass{target}'] for x in a);assert n==(57 if target==90 else 48)
 c.setFont('Helvetica-Bold',13);c.drawString(38,y,f'{target}% nominal window and at least {target}% retained: {n}/69 mass points')
 t=Table([['Region','Retained masses [GeV]','Excluded masses [GeV]']]+rows,colWidths=[100,270,390],rowHeights=[27]*4)
 t.setStyle(TableStyle([('BACKGROUND',(0,0),(-1,0),colors.HexColor('#e2eef3')),('FONTNAME',(0,0),(-1,0),'Helvetica-Bold'),('FONTNAME',(0,1),(-1,-1),'Helvetica'),('FONTSIZE',(0,0),(-1,-1),12),('BOTTOMPADDING',(0,0),(-1,-1),7),('LINEBELOW',(0,0),(-1,0),.7,colors.grey),('LINEBELOW',(0,-1),(-1,-1),.5,colors.grey)]));t.wrapOn(c,760,120);t.drawOn(c,38,y-123)
para('Ranges are inclusive and refer to the existing 0.1 GeV grid. The threshold is strict: at 0.6 GeV the 95% window retains only 94.905% in the least-contained era; at 4.5 and 8.7 GeV the 90% windows retain 89.02% and 89.07%.',143)
para('These are acceptance-based candidate selections, not a new validation result or an instruction to cancel jobs. Passing this cut does not replace bias, coverage, GoF and stability checks. The current 90% scan still includes all 69 masses.',77)
footer(68);c.save();w=PdfWriter();w.append(reader);w.append(PdfReader(buf));w.add_outline_item('Window comparison: 90% versus 95%',66);w.add_outline_item('Mass selections from actual signal acceptance',67)
out=p/'Xee_analysis_note.pdf';w.write(out);assert len(PdfReader(out).pages)==68
print(out)
