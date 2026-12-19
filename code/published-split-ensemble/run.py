import os
import json, collections, pathlib
import numpy as np, scipy.sparse as sp
from scipy.sparse.linalg import svds
ROOT=pathlib.Path(os.environ.get('PRIMEKG_DIR','downloads/primekg'))
AREAS=['adrenal_gland','anemia','cardiovascular','cell_proliferation','mental_health']
SEEDS=[42,2011,14,88,314]
def load(p):
 out=[]
 for line in open(p):
  a=line.rstrip('\n').split('\t')
  if len(a)>=3: out.append((int(a[0]),a[1],int(a[2])))
 return out
def pct(x):
 from scipy.stats import rankdata
 return (rankdata(x,method='average')-1)/max(1,len(x)-1)
def ap(truth,scores):
 pos=truth.sum()
 if pos==0: return 0.0
 order=np.lexsort((truth,-scores)); t=truth[order]
 prec=np.cumsum(t)/np.arange(1,len(t)+1)
 return float((prec[t==1]).sum()/pos)
results={}
for area in AREAS:
 results[area]={}
 for seed in SEEDS:
  d=ROOT/f'{area}_{seed}'
  types={}
  for line in open(d/'entity_types.txt'):
   a=line.rstrip('\n').split('\t')
   if len(a)>=2: types[int(a[0])]=int(a[1])
  train1=load(d/'train1.txt'); train2=load(d/'train2.txt'); valid=load(d/'valid.txt'); test=[x for x in load(d/'test.txt') if x[1]=='indication']
  nodes=sorted(set(types)|{x[0] for x in train1+train2+valid+test}|{x[2] for x in train1+train2+valid+test})
  idx={n:i for i,n in enumerate(nodes)}; N=len(nodes)
  typ=np.array([types.get(n,-1) for n in nodes])
  drugs=np.where(typ==4)[0]; diseases=np.where(typ==3)[0]; genes=np.where(typ==7)[0]
  # adjacency train1+train2 binary undirected
  rows=[];cols=[]
  degree=np.zeros(N)
  for h,r,t in train1+train2:
   hi,ti=idx[h],idx[t]; degree[hi]+=1; degree[ti]+=1
   if hi!=ti: rows+=[hi,ti]; cols+=[ti,hi]
  A=sp.csr_matrix((np.ones(len(rows)),(rows,cols)),shape=(N,N)); A.sum_duplicates(); A.data[:]=1
  # counting indication train2 per drug
  counting=np.zeros(N)
  for h,r,t in train2:
   if r=='indication': counting[idx[h]]+=1
  # similarity: disease gene overlap top10 weighted, donor diseases train2 indication
  donor=sorted({idx[t] for h,r,t in train2 if r=='indication'})
  donor_pos={x:i for i,x in enumerate(donor)}
  tr_rows=[];tr_cols=[]
  for h,r,t in train2:
   if r=='indication': tr_rows.append(idx[h]); tr_cols.append(donor_pos[idx[t]])
  Treat=sp.csr_matrix((np.ones(len(tr_rows)),(tr_rows,tr_cols)),shape=(N,len(donor))); Treat.sum_duplicates(); Treat.data[:]=1
  gene_mask=np.zeros(N); gene_mask[genes]=1
  B=(A@sp.diags(gene_mask)).tocsr()  # node -> gene neighbors
  donorB=B[donor]
  test_diseases=sorted({idx[t] for h,r,t in test})
  # PPR alpha .15 batch test diseases
  deg=np.asarray(A.sum(1)).ravel(); dinv=np.where(deg>0,1/np.maximum(deg,1),0)
  Trans=(sp.diags(dinv)@A).T.tocsr()  # column stochastic? A symmetric, row-normalized transpose
  # Actually transition @ p where Trans[i,j]=A[i,j]/deg[j]
  ppr={}
  batch=test_diseases
  tele=np.zeros((N,len(batch)),dtype=np.float32)
  for j,s in enumerate(batch): tele[s,j]=1
  P=tele.copy()
  for it in range(100):
   U=0.85*(Trans@P)+0.15*tele
   if np.max(np.abs(U-P))<1e-6: P=U; break
   P=U
  for j,s in enumerate(batch): ppr[s]=P[:,j].astype(float)
  # MF: indication matrix donor diseases x drugs, SVD rank64, map gene profile -> factors kernel ridge
  # matrix M donor x drug
  mrows=[];mcols=[]
  drug_pos={x:i for i,x in enumerate(drugs)}
  for h,r,t in train2:
   if r=='indication' and idx[h] in drug_pos:
    mrows.append(donor_pos[idx[t]]); mcols.append(drug_pos[idx[h]])
  M=sp.csr_matrix((np.ones(len(mrows)),(mrows,mcols)),shape=(len(donor),len(drugs)),dtype=float); M.sum_duplicates(); M.data[:]=1
  # tfidf-ish row normalize
  rs=np.asarray(M.sum(1)).ravel(); Mn=sp.diags(1/np.sqrt(np.maximum(rs,1)))@M
  try:
   U,s,Vt=svds(Mn.astype(float),k=64,random_state=0)
   order=np.argsort(-s); U=U[:,order]; s=s[order]; Vt=Vt[order]
   F=U*s  # donor factors
   # gene profiles donor/test, tfidf
   prof_d=B[donor][:,genes].astype(float); prof_t=B[test_diseases][:,genes].astype(float)
   df=np.asarray((prof_d>0).sum(0)).ravel(); idf=np.log((len(donor)+1)/(df+1))+1
   prof_d=prof_d@sp.diags(idf); prof_t=prof_t@sp.diags(idf)
   # kernel ridge linear: W=(X'X+lam I)^-1 X'F ; use dual
   lam=1.0
   K=(prof_d@prof_d.T).toarray(); Kt=(prof_t@prof_d.T).toarray()
   alpha=np.linalg.solve(K+lam*np.eye(len(donor)),F)
   Ft=Kt@alpha
   mf_scores=Ft@Vt  # test_disease x drugs
  except Exception as e:
   mf_scores=np.zeros((len(test_diseases),len(drugs))); print('MF fail',area,seed,e)
  mf={s:mf_scores[j] for j,s in enumerate(test_diseases)}
  # similarity scores per test disease
  sim={}
  overlap=(B[test_diseases]@donorB.T).toarray()
  for j,s in enumerate(test_diseases):
   ov=overlap[j].copy()
   if s in donor_pos: ov[donor_pos[s]]=0
   pos=np.where(ov>0)[0]
   if len(pos)>10: pos=pos[np.argsort(-ov[pos])[:10]]
   w=np.zeros(len(donor)); w[pos]=ov[pos]
   sim[s]=np.asarray(Treat@w).ravel()
  # known positives filter: train2+valid+test indication per disease
  known=collections.defaultdict(set)
  for h,r,t in train2+valid+test:
   if r=='indication': known[idx[t]].add(idx[h])
  by_disease=collections.defaultdict(list)
  for h,r,t in test: by_disease[idx[t]].append(idx[h])
  methods=['counting','degree','ppr','consensus','similarity_top10','ensemble_sim_ppr_count','ensemble_sim_ppr_count_mf']
  agg={m:[] for m in methods}; agg_h={m:[] for m in methods}; agg_ap={m:[] for m in methods}
  for dis, positives in by_disease.items():
   cand=np.array([x for x in drugs if x not in (known[dis]-set(positives))])
   # score vectors over cand
   sc={}
   sc['counting']=counting[cand]; sc['degree']=degree[cand]; sc['ppr']=ppr[dis][cand]
   sc['consensus']=(pct(sc['degree'])+pct(sc['ppr']))/2
   sc['similarity_top10']=sim[dis][cand]
   sc['ensemble_sim_ppr_count']=(pct(sc['similarity_top10'])+pct(sc['ppr'])+pct(sc['counting']))/3
   mf_full=np.zeros(N); mf_full[drugs]=mf[dis]
   sc['ensemble_sim_ppr_count_mf']=(pct(sc['similarity_top10'])+pct(sc['ppr'])+pct(sc['counting'])+pct(mf_full[cand]))/4
   pos_set=set(positives)
   truth=np.array([1 if x in pos_set else 0 for x in cand])
   cand_pos={x:i for i,x in enumerate(cand)}
   for m in methods:
    s=sc[m]
    sorted_s=np.sort(s)
    pos_scores=np.array([s[cand_pos[p]] for p in positives if p in cand_pos])
    for ps in pos_scores:
     rank=int(len(s)-np.searchsorted(sorted_s,ps,side='left')-np.sum(pos_scores>=ps)+1)
     agg[m].append(1/rank); agg_h[m].append(1 if rank<=10 else 0)
    agg_ap[m].append(ap(truth,s))
  results[area][seed]={m:{'mrr':float(np.mean(agg[m])),'hits10':float(np.mean(agg_h[m])),'auprc_disease_mean':float(np.mean(agg_ap[m])),'n_test':len(agg[m]),'n_diseases':len(by_disease)} for m in methods}
  print(area,seed,{m:round(results[area][seed][m]['mrr'],4) for m in methods},flush=True)
# average seeds
summary={}
for area in AREAS:
 summary[area]={}
 for m in results[area][42]:
  summary[area][m]={k:float(np.mean([results[area][s][m][k] for s in SEEDS])) for k in ['mrr','hits10','auprc_disease_mean']}
print(json.dumps({'summary':summary,'by_seed':results},indent=2))
