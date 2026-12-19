import json, sys
from pathlib import Path
import numpy as np
BASE=Path.home()/"workspace/disease-held-out-benchmark/temporal-completion-clean-2026-12-18"
sys.path.insert(0,str(BASE))
from ensemble_core import Background, UnitData, EXPORTS
from run_clean import counting_scores
from regrade_primary import grade, metrics
units={"mondo:0005180":"Parkinson disease","mondo:0004975":"Alzheimer disease"}
bg=Background(EXPORTS/"mondo:0005180"/"train1.txt")
out={}
for unit,name in units.items():
    ud=UnitData(bg,unit)
    z=np.load(BASE/f"scores_{unit.replace(':','__')}.npz")
    # full phenotype vote cached; verify donor pool excludes target in run_clean
    vote=z["donor_vote"].astype(float)
    sim=ud.sim_cosine_raw[-1].astype(float).copy()
    sim[ud.disease_index[unit]]=0.0
    top=np.argsort(-sim)[:10]
    sim10=np.zeros_like(sim); sim10[top]=sim[top]
    Ynorm=ud.Y.multiply((1/np.sqrt(np.maximum(ud.disease_size,1)))[:,None]).tocsr()
    vote10=np.asarray(sim10@Ynorm).ravel().astype(float)
    methods={
      "biopathnet":z["biopathnet"],
      "counting":counting_scores(ud),
      "ensemble_mean_score":z["ensemble_mean_score"],
      "phenotype_vote":vote,
      "top10_phenotype_vote":vote10,
    }
    # ensemble seed metrics for exact mean reporting
    for i in range(5): methods[f"ensemble_seed{i+1}"]=z[f"ensemble_seed{i+1}"]
    test=sorted(set(ud.test)); known=set(ud.train_known)|set(ud.valid)
    # Primary completion protocol: retained+valid filtered, other test positives remain competitors, pessimistic ties.
    met={m:metrics(grade(s,ud.genes,known,test,False)) for m,s in methods.items()}
    seed={k:float(np.mean([met[f"ensemble_seed{i+1}"][k] for i in range(5)])) for k in ["mrr","hits10","hits100","hits10_count","hits100_count"]}
    out[unit]={"name":name,"n_test":len(test),"top10_diseases":[ud.diseases[i] for i in top],"top10_similarities":[float(sim[i]) for i in top],"metrics":met,"ensemble_seed_mean":seed}
    print(name, {m:(round(met[m]['mrr'],6),met[m]['hits10_count'],met[m]['hits100_count']) for m in ["biopathnet","counting","phenotype_vote","top10_phenotype_vote"]}, "ensemble_seed_mean",seed)
Path(__file__).with_name("results.json").write_text(json.dumps(out,indent=2))
