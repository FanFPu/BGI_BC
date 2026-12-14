from pathlib import Path
import json,hashlib,datetime,sys
import numpy as np,pandas as pd
from scipy import sparse
from scipy.stats import rankdata,t as tdist
from statsmodels.stats.multitest import multipletests
import os
R=Path(os.environ.get("BLCA_DATA_ROOT", "./data"))
O=R/'Phase8_Epi05_Regulatory_Crosstalk_Spatial_Validation'
P6=R/'Phase6_Positive_Mechanism_Discovery';P7=R/'Phase7_Multicellular_Mechanism_Network'
SEED=20261105
DIRS=['00_Audit','01_Literature','02_Regulatory_Network','03_Epi05_Components','04_Discovery','05_Virtual_Perturbation','06_TME_Upstream','07_Spatial_Source1','08_Spatial_Source2','09_Spatial_Integration','10_Mechanism_Integration','11_Figures','12_SourceData','13_Reports','scripts']
for p in DIRS:(O/p).mkdir(parents=True,exist_ok=True)
def read(p,**kw):return pd.read_csv(p,sep='\t',low_memory=False,**kw)
def save(x,p):
 p=Path(p);p.parent.mkdir(parents=True,exist_ok=True);pd.DataFrame(x).to_csv(p,sep='\t',index=False)
def sha(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
 return h.hexdigest()
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def done(task,**kw):
 p=O/'00_Audit/run_manifest.json';m=json.loads(p.read_text()) if p.exists() else dict(status='RUNNING',started_utc=now(),tasks={})
 m['tasks'][task]=dict(status='complete',time=now(),**kw);m['updated_utc']=now();p.write_text(json.dumps(m,indent=2,ensure_ascii=False)+'\n')
def residual(x,c):
 x=np.asarray(x,float);c=np.asarray(c,float);return x-c@np.linalg.lstsq(c,x,rcond=None)[0]
def design(d,cols,source=False,rank=True):
 a=np.column_stack([d[c].to_numpy(float) for c in cols]) if cols else np.empty((len(d),0))
 if rank and a.shape[1]:a=rankdata(a,axis=0)
 b=pd.get_dummies(d.dataset,drop_first=True,dtype=float).to_numpy() if source else np.empty((len(d),0))
 return np.column_stack([np.ones(len(d)),a,b])
def assoc(d,x,y,cov=[],source=False):
 cols=list(dict.fromkeys([x,y]+cov));q=d.dropna(subset=cols);n=len(q)
 if n<4:return dict(n=n,rho=np.nan,p=np.nan,df=np.nan,reason='fewer than four scoreable units')
 c=design(q,cov,source);df=n-np.linalg.matrix_rank(c)-1
 a=residual(rankdata(q[x]),c);b=residual(rankdata(q[y]),c);den=np.linalg.norm(a)*np.linalg.norm(b)
 if df<2 or den<1e-10:return dict(n=n,rho=np.nan,p=np.nan,df=df,reason='nonvariable residual or insufficient degrees of freedom')
 rho=np.clip(a@b/den,-1,1);p=2*tdist.sf(abs(rho)*np.sqrt(df/max(1-rho*rho,1e-15)),df)
 return dict(n=n,rho=float(rho),p=float(p),df=int(df),reason='')
def fdr(d,p='p',q='q'):
 d=d.copy();d[q]=np.nan;ok=np.isfinite(d[p]);
 if ok.any():d.loc[ok,q]=multipletests(d.loc[ok,p],method='fdr_bh')[1]
 return d
