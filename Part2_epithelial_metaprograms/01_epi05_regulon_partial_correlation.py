from common_utils import *
from scipy.stats import norm, spearmanr
import statsmodels.api as sm
from itertools import combinations

d=read(O/'03_Epi05_Components/Cell_Level_Component_TF_Scores.tsv.gz')
u=read(O/'03_Epi05_Components/Unit_Component_TF_Scores.tsv')
genes=pd.Index(read(O/'00_Audit/full_genes.tsv').gene)
z=sparse.load_npz(O/'00_Audit/malignant_full_logCP10k.npz')
units=pd.Index(u.unit);ii=units.get_indexer(d.unit);assert (ii>=0).all()
A=sparse.csr_matrix((np.ones(len(d)),(ii,np.arange(len(d)))),shape=(len(u),len(d)))
G=(sparse.diags(1/np.asarray(A.sum(1)).ravel())@A@z).toarray()
np.savez_compressed(O/'00_Audit/Unit_Mean_LogExpression.npz',expression=G,units=units.to_numpy(str),genes=genes.to_numpy(str))
net=read(O/'02_Regulatory_Network/MP_independent_TF_network.tsv')
bg=read(O/'00_Audit/Gene_Background.tsv').set_index('gene').reindex(genes)
mp=read(R/'config/frozen_programs.tsv');assign=read(O/'03_Epi05_Components/Frozen_Component_Definition.tsv')
func=[c for c in u if c.startswith('function:')]
print('FUNCTIONS',func,flush=True)
hyp='function:Prior:Hypoxia';cyc='function:Prior:Cell_cycle'
assert hyp in u and cyc in u
models={'A':['UMI','n_genes'],'B':['UMI','n_genes',hyp,cyc]}
# The inherited unit is one deduplicated patient where known, otherwise a sample.
identity=u[['unit','dataset','audit_patient_id','audit_identity_confidence','cell_n']].copy()
save(identity,O/'00_Audit/Primary_Unit_Identity.tsv')

def analyses(frame,x,y,cov):
 rows=[dict(scope='source_adjusted',source='ALL',**assoc(frame,x,y,cov,True))]
 sr=[]
 for ds,q in frame.groupby('dataset'):
  v=assoc(q,x,y,cov);rows.append(dict(scope='within_source',source=ds,**v));sr.append(v)
 v=[a for a in sr if np.isfinite(a['rho']) and a['df']>2]
 if v:
  w=np.array([a['df']-2 for a in v]);zz=np.arctanh(np.clip([a['rho'] for a in v],-.999999,.999999));zm=np.average(zz,weights=w);se=1/np.sqrt(w.sum());p=2*norm.sf(abs(zm)/se)
  rows.append(dict(scope='source_meta',source='ALL',n=sum(a['n'] for a in v),rho=np.tanh(zm),p=p,df=np.nan,reason='',lo=np.tanh(zm-1.96*se),hi=np.tanh(zm+1.96*se),sources=len(v),positive_sources=sum(a['rho']>0 for a in v)))
 for ds in frame.dataset.unique():rows.append(dict(scope='leave_one_source_out',source=ds,**assoc(frame[frame.dataset.ne(ds)],x,y,cov,True)))
 return rows

rows=[]
for outcome in ['Epi05','C1','C2','Epi03']:
 for method in ['weighted','UCell']:
  y=outcome if method=='weighted' else outcome+'_UCell'
  for predictor in [c for c in u if c.startswith(('ind:','raw:'))]:
   for model,cov in models.items():
    for v in analyses(u,predictor,y,cov):rows.append(dict(outcome=outcome,method=method,predictor=predictor,model=model,**v))
reg=fdr(pd.DataFrame(rows));save(reg,O/'02_Regulatory_Network/TF_Component_Associations.tsv')
print('REGULATORY_ASSOCIATIONS',len(reg),flush=True)
rows=[]
for y in ['Epi05','C1','C2','Epi03']:
 for x in func:
  for model,cov in models.items():
   cov=[v for v in cov if v!=x]
   for v in analyses(u,x,y,cov):rows.append(dict(outcome=y,predictor=x,model=model,**v))
save(fdr(pd.DataFrame(rows)),O/'03_Epi05_Components/Independent_Function_Associations.tsv')
# Cell distributions and within-unit effects are descriptive; no pooled-cell P-values.
rows=[]
for unit,q in d.groupby('unit'):
 for y in ['C1','C2','Epi05','Epi03']:
  for x in ['ind:SMAD3','ind:STAT3',hyp,cyc]:
   for model,cov in models.items():
    v=assoc(q,x,y,[c for c in cov if c!=x]);v.pop('p',None)
    rows.append(dict(unit=unit,source=q.dataset.iloc[0],outcome=y,predictor=x,model=model,inference='descriptive within-unit cell association',**v))
save(rows,O/'03_Epi05_Components/Within_Unit_Cell_Associations.tsv')

# Test gene targets are removed from the TF readout before bridge association.
bridge=[]
for tf,gene in [('SMAD3','CDKN1A'),('SMAD3','MYC'),('STAT3','MYC')]:
 nw=net[net.TF.eq(tf)&net.gene.ne(gene)]
 if len(nw)<5:continue
 x='leave_target_out:'+tf;u[x]=G[:,genes.get_indexer(nw.gene)]@nw.weight.to_numpy()/nw.weight.abs().sum()
 for kind,xv in [('independent_response',x),('TF_RNA','gene:'+tf)]:
  for model,cov in models.items():
   for v in analyses(u,xv,'gene:'+gene,cov):bridge.append(dict(bridge=tf+'--'+gene,readout=kind,model=model,targets=len(nw),**v))
s=set(net[net.TF.eq('SMAD3')].gene)&set(net[net.TF.eq('STAT3')].gene)
for tf in ['SMAD3','STAT3']:
 nw=net[net.TF.eq(tf)&~net.gene.isin(s)]
 u['nonshared:'+tf]=G[:,genes.get_indexer(nw.gene)]@nw.weight.to_numpy()/nw.weight.abs().sum() if len(nw)>=5 else np.nan
for kind,a,b in [('independent_response','ind:SMAD3','ind:STAT3'),('shared_targets_removed','nonshared:SMAD3','nonshared:STAT3'),('TF_RNA','gene:SMAD3','gene:STAT3')]:
 for model,cov in models.items():
  for v in analyses(u,a,b,cov):bridge.append(dict(bridge='SMAD3--STAT3',readout=kind,model=model,targets=np.nan,**v))
save(fdr(pd.DataFrame(bridge)),O/'02_Regulatory_Network/Four_Bridge_Associations.tsv')

# Model C: standardized response and predictors; interaction has an explicit CI.
joint=[]
for outcome in ['C1','C2','Epi05','Epi03']:
 for method in ['weighted','UCell']:
  y=outcome if method=='weighted' else outcome+'_UCell'
  for scope,frame in [('all',u)]+[('without_'+ds,u[u.dataset.ne(ds)]) for ds in u.dataset.unique()]:
   q=frame.dropna(subset=[y,'ind:SMAD3','ind:STAT3']+models['B']).copy()
   def standard(v):return (v-v.mean())/v.std(ddof=0)
   a=standard(q['ind:SMAD3']);b=standard(q['ind:STAT3']);base=design(q,models['B'],True)
   X=np.column_stack([base,a,b,a*b]);fit=sm.OLS(standard(q[y]),X).fit(cov_type='HC3');ci=fit.conf_int();sv=np.linalg.svd(X,compute_uv=False)
   for i,term in enumerate(['SMAD3','STAT3','SMAD3_x_STAT3']):
    k=X.shape[1]-3+i;joint.append(dict(outcome=outcome,method=method,scope=scope,term=term,n=len(q),df_resid=fit.df_resid,beta=fit.params.iloc[k],lo=ci.iloc[k,0],hi=ci.iloc[k,1],p=fit.pvalues.iloc[k],r2=fit.rsquared,condition_number=sv.max()/max(sv.min(),1e-15),interpretation='conditional transcriptional association; interaction is not causal synergy'))
save(fdr(pd.DataFrame(joint)),O/'02_Regulatory_Network/Joint_Interaction_Models.tsv')
print('BRIDGES_AND_JOINT_COMPLETE',flush=True)

# Matched TF response null: signs and confidence weights retained.
rng=np.random.default_rng(SEED);expr=rankdata(bg.mean_logCP10k)/len(bg);det=rankdata(bg.detection)/len(bg);features=np.column_stack([expr,det]);allowed=(~genes.isin(mp.gene))&(bg.detection.to_numpy()>0)
nullrows=[];nullstats=[]
for tf in ['SMAD3','STAT3','MYC','HIF1A','JUN','TEAD1']:
 nw=net[net.TF.eq(tf)].copy();target=genes.get_indexer(nw.gene);w=nw.weight.to_numpy()
 if len(target)<5:continue
 eligible=allowed&~genes.isin(nw.gene);pools=[]
 for ix in target:
  dd=np.abs(features-features[ix]);cand=np.where(eligible&(dd<=.1).all(1))[0];cand=cand[np.argsort((dd[cand]**2).sum(1))[:20]];pools.append(cand)
 order=np.argsort([len(p) for p in pools]);null=[];smds=[];attempt=0
 while len(null)<1000 and attempt<10000 and all(len(p)>0 for p in pools):
  attempt+=1;chosen=np.empty(len(target),int);used=set();ok=True
  for j in order:
   p=[v for v in pools[j] if v not in used]
   if not p:ok=False;break
   chosen[j]=rng.choice(p);used.add(chosen[j])
  if not ok:continue
  null.append(G[:,chosen]@w/np.abs(w).sum());smds.append(np.abs(features[target].mean(0)-features[chosen].mean(0))/np.maximum(np.sqrt((features[target].var(0)+features[chosen].var(0))/2),1e-8))
 null=np.array(null).T if null else np.empty((len(u),0));smd=np.median(smds,axis=0) if smds else [np.nan,np.nan];match=bool(null.shape[1]==1000 and max(smd)<=.1)
 for outcome in ['Epi05','C1','C2','Epi03']:
  q=u.copy();q=q.dropna(subset=[outcome]+models['B']);idx=u.index.get_indexer(q.index);C=design(q,models['B'],True);y=residual(rankdata(q[outcome]),C);y=y/np.linalg.norm(y)
  obs=assoc(q,'ind:'+tf,outcome,models['B'],True)['rho']
  v=residual(rankdata(null[idx],axis=0),C);v=v/np.maximum(np.linalg.norm(v,axis=0),1e-15);stats=y@v
  p=(1+np.sum(np.abs(stats)>=abs(obs)))/(len(stats)+1) if len(stats) else np.nan
  nullrows.append(dict(TF=tf,outcome=outcome,targets=len(target),random_sets=len(stats),attempts=attempt,expression_SMD=smd[0],detection_SMD=smd[1],matching_pass=match,rho=obs,null_median=np.median(stats) if len(stats) else np.nan,p=p,reason='' if match else 'Incomplete sets or absolute SMD exceeds 0.1; null comparison not validated'))
  nullstats.extend(dict(TF=tf,outcome=outcome,iteration=i,rho=v) for i,v in enumerate(stats))
 print('MATCHED_TF',tf,len(null.T),smd,flush=True)
save(fdr(pd.DataFrame(nullrows)),O/'02_Regulatory_Network/TF_Matched_Background.tsv');save(nullstats,O/'02_Regulatory_Network/TF_Matched_Background_Full.tsv.gz')

# Size sensitivity: 1000 equal-size frozen C1 subsets, never choose the best subset.
q1=assign[assign.module.eq('Epi_MP05_C1')];q2=assign[assign.module.eq('Epi_MP05_C2')];size=[]
for it in range(1000):
 q=q1.iloc[rng.choice(len(q1),len(q2),replace=False)];u['C1_size11']=G[:,genes.get_indexer(q.gene)]@q.loading.to_numpy()/q.loading.sum()
 for tf in ['SMAD3','STAT3']:
  for v in [assoc(u,'ind:'+tf,'C1_size11',models['B'],True)]:size.append(dict(iteration=it,TF=tf,component='C1_size11',**v))
save(size,O/'03_Epi05_Components/C1_Size_Matched_Sensitivity.tsv')

# Co-target enrichment, null matched on expression, detection and regulatory degree.
degree=net.groupby('gene').TF.nunique().reindex(genes).fillna(0).to_numpy();ff=np.column_stack([features,rankdata(degree)/len(degree)])
pan=read(O/'03_Epi05_Components/Independent_Function_Panel.tsv');sets={n:set(q.gene) for n,q in pan.groupby('panel')};sets.update({n:set(q.gene) for n,q in mp.groupby('program')});sets.update({n:set(q.gene) for n,q in assign[assign.program.eq('Epi_MP05')].groupby('module')})
inter=[];enr=[]
for ts in [('SMAD3','STAT3'),('SMAD3','MYC'),('STAT3','MYC'),('SMAD3','STAT3','MYC')]:
 q=set.intersection(*[set(net[net.TF.eq(t)].gene) for t in ts]);idx=genes.get_indexer(sorted(q));label='&'.join(ts)
 for g in sorted(q):inter.append(dict(intersection=label,gene=g,**{t:float(net[net.TF.eq(t)&net.gene.eq(g)].weight.iloc[0]) for t in ts}))
 pools=[]
 for ix in idx:
  diff=np.abs(ff-ff[ix]);cand=np.where((diff<=.1).all(1)&(bg.detection.to_numpy()>0)&~genes.isin(q))[0];pools.append(cand[np.argsort((diff[cand]**2).sum(1))[:20]])
 random=[];diag=[];attempt=0
 while len(random)<1000 and attempt<10000 and len(idx)>0 and all(len(p)>0 for p in pools):
  attempt+=1;used=set();chosen=[]
  for j in np.argsort([len(p) for p in pools]):
   cand=[v for v in pools[j] if v not in used]
   if not cand:break
   v=rng.choice(cand);chosen.append(v);used.add(v)
  if len(chosen)==len(idx):
   random.append(set(genes[chosen]));diag.append(np.abs(ff[idx].mean(0)-ff[chosen].mean(0))/np.maximum(np.sqrt((ff[idx].var(0)+ff[chosen].var(0))/2),1e-8))
 smd=np.median(diag,axis=0) if diag else [np.nan]*3
 for name,gs in sets.items():
  obs=len(q&gs);rv=np.array([len(gs&r) for r in random]);enr.append(dict(intersection=label,panel=name,shared_targets=len(q),measured_panel=len(gs&set(genes)),observed=obs,random_sets=len(rv),null_mean=rv.mean() if len(rv) else np.nan,p=(1+sum(rv>=obs))/(len(rv)+1) if len(rv) else np.nan,max_SMD=max(smd),matching_pass=len(rv)==1000 and max(smd)<=.1))
save(inter,O/'02_Regulatory_Network/Shared_Target_Genes.tsv');save(fdr(pd.DataFrame(enr)),O/'02_Regulatory_Network/Shared_Target_Enrichment.tsv')
done('stage2_intracellular',association_rows=len(reg),units=len(u),primary='source-adjusted deduplicated patient or sample units; cells descriptive')
print('INTRACELLULAR_COMPLETE',flush=True)
