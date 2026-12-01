import json,math,csv,datetime,os,concurrent.futures,shutil,html
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
BASE=Path(__file__).resolve().parent
WEB=Path('/eos/user/s/soffi/www/Xee/261106/scan_SR_CR')
OUT=WEB/'partial_dashboard_20261127';OUT.mkdir(exist_ok=True)
CAMPS=['sr_only_no_resonances_20261127','sr_only_sm_tail_closure_20261127']
TITLES=['SR-only: generation and fit without explicit SM tails','Closure: generation with nominal SM tails; fit without tails']
M=json.load(open(BASE/CAMPS[0]/'manifest.json'))['masses']
regions=[('Low SR',.4,.6),('Middle SR',1.2,2.7),('High SR',4.1,9.0)]
def load(path):
 try:return json.loads(path.read_text())
 except (OSError,ValueError):return None
def collect(task):
 ci,m=task;root=BASE/CAMPS[ci]/f'm{m:.1f}'/'tests';out=[]
 for kind in ['bias','coverage','gof']:
  d=root/kind
  if not d.exists():continue
  for entry in os.scandir(d):
   if not entry.is_dir():continue
   p=Path(entry.path);r=load(p/'result.json');rec=load(p/'receipt.json') if r is None else None
   if r is not None and int(r.get('seed',0)) < 280000000:out.append((kind,r,None))
   elif rec is not None:out.append((kind,None,rec))
 return ci,m,out
allrows={};done=0
with concurrent.futures.ThreadPoolExecutor(max_workers=12) as ex:
 for ci,m,rows in ex.map(collect,[(ci,m) for ci in range(2) for m in M]):
  allrows[ci,m]=rows;done+=1
  if done%10==0:print('collected',done,'/138',flush=True)
print('aggregation',flush=True)
def wilson(k,n):
 if not n:return (None,None)
 z=1.95996398454;p=k/n;d=1+z*z/n;c=(p+z*z/(2*n))/d;h=z*math.sqrt(p*(1-p)/n+z*z/(4*n*n))/d;return c-h,c+h
stats=[];rng=np.random.default_rng(271127)
for ci in range(2):
 for m in M:
  rows=allrows[ci,m]
  for kind in ['bias','coverage','gof']:
   for gen in (['env'] if kind=='gof' else ['C4','L4']):
    for tag in (['r0','expected'] if kind=='bias' else ['expected'] if kind=='coverage' else ['toy']):
     rr=[r for k,r,e in rows if k==kind and r and r.get('generator')==gen and r.get('tag')==tag]
     vv=[r for r in rr if r.get('valid')]
     expected=500 if kind=='gof' else 200
     s=dict(campaign=CAMPS[ci],mass=m,kind=kind,generator=gen,tag=tag,planned=expected,returned=len(rr),valid=len(vv),invalid=len(rr)-len(vv),missing=expected-len(rr),value=None,lo=None,hi=None,boundary=0)
     if kind=='bias':
      vv=[r for r in vv if r.get('rhat') is not None and math.isfinite(r['rhat'])]
      x=np.array([r['rhat']-r['injection'] for r in vv]);s['valid']=len(vv);s['boundary']=sum(any(b.get('boundary',False) for b in r['branches'].values()) for r in vv)
      if len(x)>=10 and np.std(x,ddof=1)>0:
       s['value']=float(np.mean(x)/np.std(x,ddof=1));samples=rng.choice(x,size=(1000,len(x)));sd=np.std(samples,axis=1,ddof=1);b=np.mean(samples,axis=1)[sd>0]/sd[sd>0];s['lo'],s['hi']=map(float,np.quantile(b,[.025,.975]));s['mean_residual']=float(np.mean(x));s['sd']=float(np.std(x,ddof=1))
     elif kind=='coverage' and vv:
      k=sum(not r['excluded'] for r in vv);s['value']=k/len(vv);s['lo'],s['hi']=wilson(k,len(vv));s['non_excluded']=k
     elif kind=='gof':
      obs=[r for k,r,e in rows if k=='gof' and r and r.get('tag')=='observed' and r.get('valid')]
      if vv and obs:
       k=sum(r['statistic']>=obs[0]['statistic'] for r in vv);s['value']=k/len(vv);s['lo'],s['hi']=wilson(k,len(vv));s['observed_statistic']=obs[0]['statistic'];s['tail_count']=k
     stats.append(s)
(OUT/'summary.json').write_text(json.dumps(stats,indent=2))
fields=sorted(set().union(*(r.keys() for r in stats)))
with (OUT/'summary.csv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(stats)
figures=[]
def save(fig,name):
 fig.savefig(OUT/(name+'.png'),dpi=160);fig.savefig(OUT/(name+'.pdf'));figures.append((name,fig))
for ci in range(2):
 for kind,tag in [('bias','r0'),('bias','expected'),('coverage','expected')]+([('gof','toy')] if ci==0 else []):
  fig,axs=plt.subplots(3,1,figsize=(12,12));total=0
  for ax,(label,lo,hi) in zip(axs,regions):
   for gi,gen in enumerate(['env'] if kind=='gof' else ['C4','L4']):
    data=[s for s in stats if s['campaign']==CAMPS[ci] and s['kind']==kind and s['tag']==tag and s['generator']==gen and lo-1e-8<=s['mass']<=hi+1e-8]
    good=[s for s in data if s['value'] is not None];total+=sum(s['valid'] for s in data)
    if good:
     x=np.array([s['mass'] for s in good])+(gi-.5)*.012 if kind!='gof' else np.array([s['mass'] for s in good]);v=np.array([s['value'] for s in good]);err=np.array([[max(0,s['value']-s['lo']) for s in good],[max(0,s['hi']-s['value']) for s in good]])
     ax.errorbar(x,v,yerr=err,fmt='o',ms=4,capsize=2,color=['#1664a5','#d46a1f'][gi],label=('Envelope' if gen=='env' else ('Chebyshev' if gen=='C4' else 'LogPol')))
    missing=[s['mass'] for s in data if s['value'] is None]
    if missing:ax.plot(missing,[.04]*len(missing),'x',color=['#1664a5','#d46a1f'][gi],transform=ax.get_xaxis_transform(),alpha=.5)
   if kind=='bias':ax.axhspan(-.2,.2,color='#75ae8b',alpha=.15);ax.axhline(0,color='k',lw=.7);ax.axhline(.2,ls='--',color='gray');ax.axhline(-.2,ls='--',color='gray');ax.set_ylabel('Mean(rhat − rinj) / sample SD')
   else:ax.set_ylim(-.04,1.04);ax.axhline(.95 if kind=='coverage' else .05,ls='--',color='gray');ax.set_ylabel('Fraction not excluding rinj' if kind=='coverage' else 'GoF tail probability')
   ax.set_title(label,loc='left');ax.set_xlim(lo-.08,hi+.08);ax.grid(alpha=.2);ax.legend(loc='best');ax.set_xlabel('Signal mass [GeV]')
  title={'bias':f'Bias, injection {"r = 0" if tag=="r0" else "r = median expected"}','coverage':'CLs non-exclusion at injected median expected','gof':'Saturated GoF, r free'}[kind]
  fig.suptitle(TITLES[ci]+'\n'+title,fontsize=13)
  fig.text(.5,.012,'PARTIAL • 95% bootstrap intervals (bias); Wilson intervals (fractions). Crosses: unavailable.\nCounts and exclusions in summary.csv. Conditional on valid returned toys; not a completed validation.',ha='center',fontsize=9)
  fig.tight_layout(rect=[0,.055,1,.94]);save(fig,f'{ci}_{kind}_{tag}')
 # completeness panel
 fig,ax=plt.subplots(figsize=(12,5))
 for kind,tag,col in [('bias','r0','#1664a5'),('bias','expected','#d46a1f'),('coverage','expected','#24985c')]+([('gof','toy','#8050a0')] if ci==0 else []):
  rr=[s for s in stats if s['campaign']==CAMPS[ci] and s['kind']==kind and s['tag']==tag];x=sorted(set(s['mass'] for s in rr));y=[sum(s['valid'] for s in rr if s['mass']==m)/sum(s['planned'] for s in rr if s['mass']==m) for m in x]
  ax.plot(x,y,'o',ms=3,color=col,label=kind+' '+tag)
 ax.set(xlabel='Signal mass [GeV]',ylabel='Valid returned / planned',ylim=(-.02,1.05),title=TITLES[ci]+' — completeness');ax.legend();ax.grid(alpha=.2);fig.tight_layout();save(fig,f'{ci}_completeness')
# Inclusive summaries: equal weight per available mass/generator configuration.
for ci in range(2):
 fig,axs=plt.subplots(2,2,figsize=(13,9))
 for ax,(kind,tag,title) in zip(axs.flat,[('bias','r0','Normalized mean bias: r = 0'),('bias','expected','Normalized mean bias: injected signal'),('gof','toy','GoF p-values across masses'),('coverage','expected','CLs non-exclusion fractions across configurations')]):
  rr=[r for r in stats if r['campaign']==CAMPS[ci] and r['kind']==kind and r['tag']==tag and r['value'] is not None]
  if ci==1 and kind=='gof':
   ax.text(.5,.5,'GoF not part of SM-tail closure campaign',ha='center',va='center',transform=ax.transAxes);ax.set_axis_off();continue
  allv=[r['value'] for r in rr]
  bins=np.linspace(0,1,16) if kind!='bias' else np.linspace(min(-.4,min(allv,default=-.4)-.05),max(.4,max(allv,default=.4)+.05),21)
  for gi,gen in enumerate(['env'] if kind=='gof' else ['C4','L4']):
   selected=[r for r in rr if r['generator']==gen]
   if selected:ax.hist([r['value'] for r in selected],bins=bins,histtype='step',lw=2,color=['#1664a5','#d46a1f'][gi],label=('Envelope' if gen=='env' else 'Chebyshev' if gen=='C4' else 'LogPol')+f' (N={len(selected)})')
  if kind=='bias':
   for v in [-.2,.2]:ax.axvline(v,ls='--',color='gray')
   ax.set_xlabel('Mean(rhat - rinj) / sample SD')
  else:
   ax.axvline(.05 if kind=='gof' else .95,ls='--',color='gray');ax.set_xlabel('p-value' if kind=='gof' else 'Fraction not excluding injected signal')
  ax.set_title(title);ax.set_ylabel('Number of available configurations');ax.grid(alpha=.2)
  if rr:ax.legend(fontsize=9)
  ax.text(.02,.97,'Valid toys/config: '+(str(min(r['valid'] for r in rr))+'–'+str(max(r['valid'] for r in rr)) if rr else 'none'),transform=ax.transAxes,va='top',fontsize=8)
 fig.suptitle(TITLES[ci]+' — inclusive summaries',fontsize=13)
 fig.text(.5,.012,'PARTIAL • Equal weight per configuration; overlapping mass windows are correlated.\nDifferent toy counts and missing results affect these distributions; they are descriptive, not global tests.',ha='center',fontsize=9)
 fig.tight_layout(rect=[0,.06,1,.94]);save(fig,f'{ci}_inclusive_summary')
 fig,axs=plt.subplots(1,2,figsize=(13,5))
 for ax,tag in zip(axs,['r0','expected']):
  for gi,gen in enumerate(['C4','L4']):
   vals=[];nconfig=0
   for row in stats:
    if row['campaign']!=CAMPS[ci] or row['kind']!='bias' or row['tag']!=tag or row['generator']!=gen or not row.get('sd'):continue
    rr=[r for k,r,e in allrows[ci,row['mass']] if k=='bias' and r and r.get('valid') and r['generator']==gen and r['tag']==tag]
    vals.extend((r['rhat']-r['injection'])/row['sd'] for r in rr);nconfig+=1
   if vals:ax.hist(vals,bins=60,histtype='step',density=True,lw=1.8,color=['#1664a5','#d46a1f'][gi],label=('Chebyshev' if gen=='C4' else 'LogPol')+f': {len(vals)} toys / {nconfig} configs')
  ax.axvline(0,color='gray',ls='--');ax.set_title('Injection '+tag);ax.set_xlabel('(rhat - rinj) / SD of its configuration');ax.set_ylabel('Probability density');ax.grid(alpha=.2)
  if ax.get_legend_handles_labels()[0]:ax.legend(fontsize=8)
 fig.suptitle(TITLES[ci]+' — pooled toy residuals',fontsize=12)
 fig.text(.5,.01,'Valid toy fits only; each toy has equal weight. This is not a fitted-error pull. Missing/invalid counts remain in CSV.',ha='center',fontsize=8)
 fig.tight_layout(rect=[0,.05,1,.92]);save(fig,f'{ci}_inclusive_toy_residuals')

with PdfPages(OUT/'all_partial_plots.pdf') as pdf:
 for img in [WEB/'sr_only_no_resonances_20261127/limits.png']+[WEB/'strategy_4to5_20261125'/n for n in ['comparison.png','median_comparison.png','observed_comparison.png']]:
  image=plt.imread(img);h,w=image.shape[:2];f=plt.figure(figsize=(12,12*h/w));a=f.add_axes([0,0,1,1]);a.imshow(image);a.axis('off');pdf.savefig(f);plt.close(f)
 for name,fig in figures:pdf.savefig(fig)
for _,fig in figures:plt.close(fig)
now=datetime.datetime.now(datetime.timezone.utc).isoformat()
items=[('Limits: SR only, no SM tails','../sr_only_no_resonances_20261127/limits.png'),('Fit strategy comparison (G = SR only, no tails)','../strategy_4to5_20261125/comparison.png'),('Expected comparison','../strategy_4to5_20261125/median_comparison.png'),('Observed comparison','../strategy_4to5_20261125/observed_comparison.png')]+[(name.replace('_',' '),name+'.png') for name,_ in figures]
body=''.join(f'<section><h2>{html.escape(title)}</h2><a href="{url}"><img loading="lazy" src="{url}"></a><p><a href="{url}">PNG</a></p></section>' for title,url in items)
counts=[]
for ci in range(2):
 for kind in ['bias','coverage','gof']:
  rr=[s for s in stats if s['campaign']==CAMPS[ci] and s['kind']==kind]
  if ci==1 and kind=='gof':continue
  counts.append(f'<tr><td>{TITLES[ci]}</td><td>{kind}</td><td>{sum(s["returned"] for s in rr)}</td><td>{sum(s["valid"] for s in rr)}</td><td>{sum(s["invalid"] for s in rr)}</td><td>{sum(s["planned"] for s in rr)}</td></tr>')
(OUT/'index.html').write_text(f'''<!doctype html><meta charset="utf-8"><meta http-equiv="refresh" content="600"><meta name="viewport" content="width=device-width,initial-scale=1"><title>Xee — partial results</title><style>body{{font:16px system-ui;max-width:1200px;margin:30px auto;padding:0 20px;color:#203040}}img{{width:100%;height:auto}}section{{border-top:1px solid #ccc;margin-top:35px}}table{{border-collapse:collapse}}td,th{{padding:8px;border:1px solid #ddd}}.note{{background:#fff3cc;padding:18px}}</style><h1>Xee: all partial results</h1><p>Snapshot: {now}</p><p class="note">Preliminary results. Missing/invalid toys are counted, never silently replaced. Bias curves use only toys with both fit branches valid. Coverage uses returned finite CLs values and still requires numerical-log validation. SM-tail closure uses nominal CR shapes only; uncertainty variations are pending. Some points contain very few toys; 0% or 100% alone does not establish coverage. These plots do not establish final validation.</p><p><a href="all_partial_plots.pdf">All statistical plots — PDF</a> · <a href="summary.csv">Counts and results — CSV</a></p><table><tr><th>Campaign</th><th>Test</th><th>Returned</th><th>Valid</th><th>Invalid</th><th>Planned</th></tr>{''.join(counts)}</table>{body}''')
print('PUBLISHED',OUT,flush=True)
