import os,sys,json
os.environ.setdefault('BENCH_WORK','work')
sys.path.insert(0,os.environ.get('REV71_CODE','code/ensemble'))
import robust_method as rm
import numpy as np
primary=rm.UNITS
secondary=["efo:0005422","mondo:0000828","mondo:0007088","mondo:0011150","mondo:0012480","mondo:0013523","mondo:0014527","mondo:0015140","mondo:0017279","mondo:0018203","mondo:0018911","mondo:0019321","mondo:0020525","mondo:0030089","mondo:0100087","orphanet:75496"]
bg=rm.Background(rm.EXPORTS/"mondo__0010196_keep_disphe"/"train1.txt")
rows=[]
for tier,units in [('primary',primary),('secondary',secondary)]:
 for unit in units:
  ud=rm.UnitData(bg,unit)
  allowed=np.ones(len(ud.diseases),dtype=bool)
  feats,vote,vote_j=ud.donor_features(allowed)
  v=vote[-1].astype(float); deg=ud.degree_saved; ppr=ud.ppr_saved
  # top10 phenotype-similarity vote
  sim=ud.sim_cosine_raw[-1].copy(); top=np.argsort(-sim)[:10]; sim10=np.zeros_like(sim); sim10[top]=sim[top]
  Ynorm=ud.Y.multiply((1/np.sqrt(np.maximum(ud.disease_size,1)))[:,None]).tocsr()
  v10=np.asarray(sim10@Ynorm).ravel().astype(float)
  p=lambda x: rm.percentile_ranks(x)
  scores={'vote':v,'vote_top10':v10,'consensus_deg_ppr':(p(deg)+p(ppr))/2,'vote_deg_ppr':(p(v)+p(deg)+p(ppr))/3,'vote_top10_deg_ppr':(p(v10)+p(deg)+p(ppr))/3,'vote_plus_consensus':(p(v)+(p(deg)+p(ppr))/2)/2}
  r={'tier':tier,'unit':unit,'name':ud.name,'n_test':len(ud.test),'target_phenotypes':int(ud.phe_count[-1])}
  for k,s in scores.items(): r[k]=rm.grade(s,ud.gene_index,ud.known,ud.test)
  rows.append(r); print(tier,unit,r['vote']['mrr'],r['vote_deg_ppr']['mrr'],flush=True)
json.dump(rows,open('results/similarity-consensus/results.json','w'),indent=1)
for tier in ['primary','secondary']:
 rr=[r for r in rows if r['tier']==tier]
 print(tier)
 for k in ['vote','vote_top10','consensus_deg_ppr','vote_deg_ppr','vote_top10_deg_ppr','vote_plus_consensus']:
  print(k, {m:round(float(np.mean([r[k][m] for r in rr])),6) for m in ['mrr','hits10','hits100']})
