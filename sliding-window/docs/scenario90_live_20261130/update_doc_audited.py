import sys,io,datetime,json,os
from pathlib import Path
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here/'lib'))
from pypdf import PdfReader,PdfWriter
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
web=Path('/eos/user/s/soffi/www/Xee/261106');scan=web/'scan_SR_CR'
stamp=datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%d %H:%M UTC')
w=PdfWriter();w.append(PdfReader(here/'base68.pdf'))
def note(title,body):
 fig=plt.figure(figsize=(11.7,8.3));fig.text(.07,.90,title,fontsize=21,weight='bold');fig.text(.07,.84,stamp,fontsize=10);fig.text(.07,.74,body,fontsize=12,linespacing=1.8,va='top');b=io.BytesIO();fig.savefig(b,format='pdf');plt.close(fig);b.seek(0);w.append(PdfReader(b))
note('Updated 95% scenario: statistical diagnostics',
'Updated plots follow for all three SRs: limits, bias at zero and positive injection,\nGoF, CLs non-exclusion fractions, completeness and inclusive distributions.\n\nOnly original campaign seeds below 280000000 are included. Additional seeds\nsubmitted by the misconfigured 90% launchers are excluded from these summaries.\nThe earlier pages are historical snapshots; the plots in this appendix supersede them.\n\nAccepted-fit subsets and invalid/missing results remain explicit. A completed job\ndoes not by itself establish convergence or statistical validation. CLs non-exclusion\nat one injected strength is not a demonstration of coverage at every signal strength.')
w.append(PdfReader(scan/'partial_dashboard_20261127/all_partial_plots.pdf'))
p90=len(w.pages)
note('90% window scenario: provenance correction',
'The 69 expected/observed limit pairs are available from the 90% workspaces.\nThe updated limit plot is included on the next page. Numerical warnings require\nseparate assessment; availability is not a claim of validated CLs crossings.\n\nThe toy launchers retained absolute paths to the 95% campaigns. Consequently,\nthe jobs labelled as 90% bias, GoF, coverage and SM-tail closure ran the 95%\nworkers and workspaces. They do NOT validate the 90% scenario.\n\nThis was verified on 1 December by inspecting both launcher scripts and saved\nresults under the 95% directories with the new seed ranges. Launchers have been\ncorrected; no replacement toy campaign is claimed complete.\n\nThe 12 failed coverage jobs belong to that misdirected campaign. No 90% bias,\nGoF, coverage or closure result is presented until correctly generated and audited.')
w.append(PdfReader(scan/'sr_only_no_resonances_window90_20261130/limits.pdf'))
w.add_outline_item('Updated 95% diagnostics - '+stamp,68);w.add_outline_item('90% scenario: provenance correction and limits',p90)
p=web/'Xee_analysis_note.pdf';tmp=p.with_suffix('.tmp.pdf');w.write(tmp);os.replace(tmp,p)
print('PUBLISHED',len(w.pages),'pages; 90% section page',p90+1,flush=True)
