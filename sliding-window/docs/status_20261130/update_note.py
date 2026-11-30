from pathlib import Path
from io import BytesIO
import json,collections,hashlib,sys
from pypdf import PdfReader,PdfWriter
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.utils import simpleSplit,ImageReader
ROOT=Path(__file__).resolve().parent
rows=json.loads((ROOT/'summary.json').read_text())
base=Path(sys.argv[1])
reader=PdfReader(base);assert len(reader.pages)>=46
buf=BytesIO();c=Canvas(buf,pagesize=(842,650));titles=[]
def header(title):
 titles.append(title);c.setFillColorRGB(.1,.32,.39);c.setFont('Helvetica-Bold',10);c.drawString(38,620,'SR-ONLY STRATEGY / RESULT SNAPSHOT / 30 NOVEMBER 2026')
 c.setFillColorRGB(.07,.12,.16);c.setFont('Helvetica-Bold',19);c.drawString(38,586,title)
def footer():
 c.setFont('Helvetica',9);c.drawString(38,22,'Partial results; configurations and validity criteria must be read with the figures.');c.drawRightString(804,22,str(46+len(titles)));c.showPage()
def textpage(title,paras):
 header(title);y=546
 for label,body in paras:
  c.setFont('Helvetica-Bold',12);c.drawString(38,y,label);y-=19;c.setFont('Helvetica',11)
  for line in simpleSplit(body,'Helvetica',11,760):c.drawString(38,y,line);y-=15
  y-=15
 assert y>40,(title,y)
 footer()
def figpage(title,file,caption):
 header(title);im=ImageReader(str(ROOT/'assets'/file));w,h=im.getSize();scale=min(760/w,435/h);ww,hh=w*scale,h*scale
 c.drawImage(im,38+(760-ww)/2,115+(435-hh)/2,ww,hh)
 c.setFont('Helvetica',10);y=91
 for line in simpleSplit(caption,'Helvetica',10,760):c.drawString(38,y,line);y-=13
 assert y>34
 footer()
textpage('Scope, selection criterion and signal acceptance',[
('New candidate, not a replacement validated by earlier studies','The 27 November campaign fits only the signal-region bins, with no CR data and no explicit SM-resonance components. Low masses use C3+L3; middle and high masses use C4+L4. Four eras, the original DCB signal and ten Gaussian auxiliary constraints are retained; the measured trigger uncertainty remains profiled. There is no SR-CR continuity constraint in this SR-only likelihood.'),
('Figure of merit','Compare the median expected 95% CL upper limit among models with acceptable bias, coverage, fit stability and data description. The observed limit is not an optimisation target. The nominal 95% window is an initial choice, not a demonstrated optimum; alternatives require a systematic comparison under the same validation criteria.'),
('Truncated windows','The nominal window encloses 95% of the full signal before excluding CR bins. Near a CR the retained fraction can be smaller. The regional signal yield must use the retained integral relative to the original signal reference range; normalising the truncated PDF must not restore the excluded yield. Reduced acceptance and background degeneracy are separate effects.'),
('Two complementary ensembles','Self-closure generates and fits without explicit SM tails. The stress test generates with fixed nominal SM tails from CR fits and fits without them. Both test r=0 and the mass-dependent median expected injection, with 200 toys per generator and injection. The stress test does not vary the uncertain SM-tail parameters and is not a complete robustness validation.')])
textpage('Definitions, validity and remaining computation',[
('Bias','For each mass, generator and injection, bias = mean(rhat-rinj)/sample SD(rhat-rinj), using ddof=1. Both envelope branches must pass the fit criteria before selecting the lower score. The reference |bias|=0.2 is a working diagnostic threshold; bootstrap 95% intervals quantify finite-toy precision. Failed toys remain counted separately.'),
('Coverage and goodness of fit','Coverage is the fraction of valid singlePoint CLs values at the injected strength that are at least 0.05, with Wilson 95% binomial intervals. This tests non-exclusion at the chosen injection, not coverage at all signal strengths. Finite CLs extraction is a structural check; detailed fit/log validation remains required. GoF uses native saturated Combine toys with free r and --toysFreq in the SR-only likelihood.'),
('Recovery status verified on 30 November','The first rescue reached 88,504 completed DAG nodes, with 17 failed L4 generator prefits and 28,917 dependent nodes not run. Closure reached 82,935/82,938 nodes; three coverage seeds at 8.6 GeV timed out after six hours. The earlier status message incorrectly identified these as 6.4 GeV.'),
('Bounded new recovery','Clusters 14094167 and 14094168 were submitted with maximum job priority. Generator prefits receive an additional strategy-2 attempt, still requiring status 0 and covariance quality 3. The three timed-out coverage seeds receive one strategy-1 retry. Models, injections, seeds and statistical acceptance criteria are preserved. Results below are a snapshot, not a completion claim.'),
('New window comparison','A separate 69-mass SR-only limit scan with a nominal 90% signal window was authorised on 30 November. It retains the same C3+L3 / C4+L4 envelopes, signal systematics and CR-bin exclusion; only the nominal window fraction changes. Expected and observed limits run separately. These new results are not included in the 95% figures below.'),
('Inclusive plots','Histograms of per-configuration metrics give equal weight to each available mass/generator configuration. Pooled toy residuals use each configuration\'s sample SD; they are not fitted-error pulls. Overlapping mass windows are correlated and toy counts differ, so these histograms are descriptive, not global tests.')])
for name,low,high,expected in [('Low',.4,.6,3),('Middle',1.2,2.7,16),('High',4.1,9.,50)]:
 paras=[]
 for camp,label in [('sr_only_no_resonances_20261127','Self-closure (no SM tails in generation or fit)'),('sr_only_sm_tail_closure_20261127','Nominal SM-tail generation, fit without tails')]:
  rr=[r for r in rows if r['campaign']==camp and low-1e-6<=r['mass']<=high+1e-6]
  parts=[]
  for kind,tag in [('bias','r0'),('bias','expected'),('coverage','expected'),('gof','toy')]:
   a=[r for r in rr if r['kind']==kind and r['tag']==tag and r.get('value') is not None]
   if not a:continue
   valid=sum(r['valid'] for r in a);ret=sum(r['returned'] for r in a)
   extra=(f"{sum(abs(r['value'])>.2 for r in a)}/{len(a)} central estimates exceed |0.2|" if kind=='bias' else f"{sum(r['hi']<.95 for r in a)}/{len(a)} intervals lie wholly below 95%" if kind=='coverage' else f"{sum(r['value']<.05 for r in a)}/{len(a)} local p-values below 0.05")
   parts.append(f"{kind} ({tag}): {len(a)} estimates, {valid}/{ret} returned toys accepted; {extra}.")
  paras.append((label,' '.join(parts)))
 paras.append(('Interpretation','Positive-injection normalized bias remains important and cannot be dismissed from acceptable coverage alone. The nominal-tail stress test directly probes contamination omitted from the fitted model. Neither inclusive histograms nor central bias values alone establish validation; consider intervals, failures and the missing configurations.'))
 textpage(f'{name} SR | latest validation inventory',paras)
figpage('SR-only limits across all three regions','limits.png','All 69 expected/observed results are available. Saved quantiles are not by themselves a proof of convergence or reliable asymptotic calibration. The observed curve is not used to select the background model.')
figpage('4-5 GeV strategy comparison','comparison.png','G denotes SR-only without SM tails; F retains fixed SM tails. Missing configurations remain gaps. This comparison is partial and must not be read as evidence that the configuration with the lowest observed limit is preferred.')
for i,label in [(0,'Self-closure'),(1,'SM-tail stress test')]:
 for key,title in [('bias_r0','Bias at zero injection'),('bias_expected','Bias at expected injection'),('coverage_expected','Non-exclusion at expected injection'),('gof_toy','Saturated GoF'),('completeness','Result completeness'),('inclusive_summary','Inclusive metric distributions'),('inclusive_toy_residuals','Pooled normalized toy residuals')]:
  f=ROOT/'assets'/f'{i}_{key}.png'
  if not f.exists():continue
  caption='Only available results are shown; missing and invalid toys are retained in the accompanying counts. See the regional inventory and statistical definitions for interpretation.'
  if 'inclusive' in key:caption='Descriptive distribution only: mass windows overlap and are correlated. Per-configuration histograms and pooled toy residuals have different weighting. Normalized residuals are not fitted-error pulls.'
  figpage(f'{label} | {title}',f.name,caption)
c.save();w=PdfWriter();w.append(reader,pages=(0,46));w.append(PdfReader(buf))
for i,t in enumerate(titles):w.add_outline_item('30 Nov: '+t,46+i)
out=ROOT/'Xee_analysis_note.pdf';w.write(out)
(ROOT/'build_metadata.json').write_text(json.dumps({'base_pages':46,'pages':len(w.pages),'titles':titles,'summary_sha256':hashlib.sha256((ROOT/'summary.json').read_bytes()).hexdigest()},indent=2))
print(out,len(w.pages))
