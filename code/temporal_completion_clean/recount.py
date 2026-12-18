import csv,json,collections
rows=list(csv.DictReader(open('ranks_primary.csv')))
res=json.load(open('results_primary.json')); maxdiff=0
for (unit,analysis),grp in collections.defaultdict(list,{}).items(): pass
groups=collections.defaultdict(list)
for r in rows: groups[(r['unit'],r['analysis'])].append(r)
for (unit,analysis),grp in groups.items():
 for m in ['biopathnet','degree','ppr','consensus','counting','ensemble_mean_score']:
  ranks=[int(r[m+'_rank']) for r in grp]; mrr=sum(1/x for x in ranks)/len(ranks)
  ref=res['units'][unit]['analyses'][analysis]['metrics'][m]['mrr']; maxdiff=max(maxdiff,abs(mrr-ref))
  assert sum(x<=10 for x in ranks)==res['units'][unit]['analyses'][analysis]['metrics'][m]['hits10_count']
print('recount groups',len(groups),'max_mrr_diff',maxdiff)
