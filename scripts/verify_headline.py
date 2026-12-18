#!/usr/bin/env python3
"""Recompute headline numbers from released result files. No downloads."""
import csv, json, sys
from collections import defaultdict
from pathlib import Path
ROOT = Path(__file__).resolve().parent.parent
fails = []
def check(name, got, want, tol=5e-7):
    ok = abs(got - want) <= tol
    print(f"{'PASS' if ok else 'FAIL'} {name}: got {got:.6f} want {want:.6f}")
    if not ok: fails.append(name)
# per-unit model/consensus
rows = list(csv.DictReader(open(ROOT/'results/ceiling/final_per_unit.csv')))
check('BioPathNet macro13 MRR', sum(float(r['model_mrr']) for r in rows)/len(rows), 0.012229)
check('Consensus macro13 MRR', sum(float(r['consensus_mrr']) for r in rows)/len(rows), 0.012066)
# ensemble five-seed from per-seed-per-unit
ps = list(csv.DictReader(open(ROOT/'results/ensemble/per_seed_per_unit.csv')))
ens = [r for r in ps if r['method']=='ensemble']
seeds = sorted({r['seed'] for r in ens})
macro = [sum(float(r['mrr']) for r in ens if r['seed']==s)/13 for s in seeds]
check('Ensemble macro13 MRR (5-seed mean)', sum(macro)/len(macro), 0.022720)
micro = [sum(float(r['mrr'])*int(r['n_test']) for r in ens if r['seed']==s)/sum(int(r['n_test']) for r in ens if r['seed']==s) for s in seeds]
check('Ensemble micro MRR', sum(micro)/len(micro), 0.014626)
unit_mean = {u: sum(float(r['mrr']) for r in ens if r['unit']==u)/len(seeds) for u in {r['unit'] for r in ens}}
model = {r['unit']: float(r['model_mrr']) for r in rows}
wins = sum(unit_mean[u] > model[u] for u in model)
print(f"{'PASS' if wins==9 else 'FAIL'} Ensemble unit wins: got {wins} want 9")
if wins != 9: fails.append('wins')
groups = defaultdict(list)
for r in rows: groups[r['cluster']].append(r['unit'])
gwins = sum(sum(unit_mean[u] for u in us)/len(us) > sum(model[u] for u in us)/len(us) for us in groups.values())
print(f"{'PASS' if gwins==4 else 'FAIL'} Ensemble group wins: got {gwins} want 4")
if gwins != 4: fails.append('group wins')
# consensus aggregate file
cons = json.load(open(ROOT/'results/consensus/consensus_results.json'))
check('Consensus file MRR', cons['groups']['primary']['aggregate']['consensus']['mrr'], 0.012066)
check('Model file MRR', cons['groups']['primary']['aggregate']['model']['mrr'], 0.012229)
# published-split margins (similarity rule vs published BioPathNet)
margins = {'cardiovascular': (0.3849,0.2300), 'adrenal': (0.8288,0.8300),
           'anemia': (0.2192,0.4580), 'cell_proliferation': (0.4618,0.6100),
           'mental_health': (0.1344,0.3610)}
for area,(sim,pub) in margins.items():
    print(f"INFO published-split {area}: similarity {sim:.4f} vs BioPathNet {pub:.4f} diff {sim-pub:+.4f}")
# score vectors and baselines integrity
try:
    import numpy as np
    sv = sorted((ROOT/'artifacts/score_vectors').glob('*.npz'))
    bl = sorted((ROOT/'artifacts/baselines').glob('*.npz'))
    bad = 0
    for p in sv:
        d = np.load(p)
        if not np.all(np.isfinite(d['logits'])): bad += 1
    for p in bl:
        d = np.load(p)
        if not (np.all(np.isfinite(d['degree_export'])) and np.all(np.isfinite(d['ppr_export']))): bad += 1
    ok = len(sv)==61 and len(bl)==35 and bad==0
    print(f"{'PASS' if ok else 'FAIL'} artifacts: {len(sv)} score vectors, {len(bl)} baselines, {bad} non-finite")
    if not ok: fails.append('artifacts')
except ImportError:
    print('SKIP artifact check: numpy not installed')
print('ALL CHECKS PASSED' if not fails else f'FAILURES: {fails}')
sys.exit(1 if fails else 0)
