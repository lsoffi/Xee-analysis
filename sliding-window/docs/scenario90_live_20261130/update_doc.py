import sys,json,datetime,io,os
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent/'lib'))
from pypdf import PdfReader,PdfWriter
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
here=Path(__file__).resolve().parent;base=here.parent
web=Path('/eos/user/s/soffi/www/Xee/261106');dash=web/'scan_SR_CR/scenario90_dashboard_20261130'
rows=json.load(open(dash/'summary.json'));stamp=datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%d %H:%M UTC')
run=base/'sr_only_no_resonances_window90_20261130';masses=json.load(open(run/'manifest.json'))['masses'];nlim=0;nfit=0
for m in masses:
 p=run/f'm{m:.1f}'
 nlim+=all((p/k/'result.json').exists() for k in ['expected','observed'])
 try:nfit+=json.load(open(p/'fit/receipt.json'))['exit_code']==0
 except (OSError,ValueError):pass
entries=[]
for camp,label in [('sr_only_no_resonances_window90_20261130','No SM tails: generation and fit'),('sr_only_sm_tail_closure_window90_20261130','Generate SM tails; fit without tails')]:
 for kind,tag in [('bias','r0'),('bias','expected'),('coverage','expected'),('gof','toy')]:
  if 'closure' in camp and kind=='gof':continue
  r=[x for x in rows if x['campaign']==camp and x['kind']==kind and x['tag']==tag]
  entries.append([label,kind+' / '+tag,*[str(sum(x[k] for x in r)) for k in ['returned','valid','planned']]])
fig=plt.figure(figsize=(11.7,8.3));fig.text(.06,.93,'90% window scenario',fontsize=22,weight='bold');fig.text(.06,.88,'Automatic snapshot: '+stamp,fontsize=11)
text=('SR-only likelihood, no CR data and no explicit SM tails. C3+L3 in the low SR; C4+L4 in middle/high.\n'
      'The nominal window target is 90%; CR-bin removal can reduce actual containment. All 69 masses are tested;\n'
      '57 satisfy at least 90% retained signal in every era (selection table on p. 68). Signal systematics are profiled.\n\n'
      f'Available expected/observed limit pairs: {nlim}/69. FitDiagnostics exit-zero receipts: {nfit}/69; fit validity is separate.\n'
      'The positive injection is the 90%-window median expected limit at each mass. One Condor job per toy.')
fig.text(.06,.69,text,fontsize=10,linespacing=1.5)
ax=fig.add_axes([.06,.27,.88,.35]);ax.axis('off');t=ax.table(cellText=entries,colLabels=['Ensemble','Test / injection','Returned','Accepted','Planned'],colWidths=[.39,.23,.13,.13,.12],loc='center',cellLoc='left');t.auto_set_font_size(False);t.set_fontsize(9);t.scale(1,1.65)
fig.text(.06,.12,'Incomplete and invalid results remain explicit. Bias uses both valid branches; finite CLs extraction alone\nis not a complete convergence check. Nominal SM-tail tests do not include tail-parameter uncertainty variations.\nPlots below are regenerated from available results; this section replaces its previous snapshot, never appends duplicates.',fontsize=10,linespacing=1.4)
buf=io.BytesIO();fig.savefig(buf,format='pdf');plt.close(fig);buf.seek(0)
w=PdfWriter();r=PdfReader(here/'base68.pdf');assert len(r.pages)==68;w.append(r);w.append(PdfReader(buf));w.append(PdfReader(dash/'all_partial_plots.pdf'));w.add_outline_item('90% window scenario - '+stamp,68)
target=web/'Xee_analysis_note.pdf';tmp=web/'Xee_analysis_note.scenario90.tmp.pdf';w.write(tmp);assert len(PdfReader(tmp).pages)>69;os.replace(tmp,target)
(dash/'document_update.json').write_text(json.dumps(dict(updated=stamp,pages=len(w.pages),limit_pairs=nlim,fit_exit0=nfit),indent=2))
(here/'last_doc_success.txt').write_text(stamp+'\n');print('UPDATED DOCUMENT',stamp,len(w.pages),flush=True)
