#!/usr/bin/env python3
"""Primary regrade of temporal completion scores (see run_clean.py).

Reads scores_<unit>.npz from --out (default
<work>/outputs/temporal_completion_clean), completion exports from
<work>/temporal/completion_exports (mondo:0005180 or mondo__0005180 dirs),
GWAS loci from <work>/temporal/gwas. Writes results_primary.json and
ranks_primary.csv into --out."""
import argparse, csv, hashlib, json, os, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
from ensemble_core import resolve_unit_dir

REPO_ROOT = Path(__file__).resolve().parents[2]
UNITS={"mondo:0005180":"Parkinson disease","mondo:0004975":"Alzheimer disease"}
MAIN=["biopathnet","degree","ppr","consensus","counting","ensemble_mean_score"]
ALL=MAIN+["gbm_mean","matrix_factorization","donor_vote"]+[f"ensemble_seed{i}" for i in range(1,6)]
EXPORTS = GWAS = OUT = None

def target_genes(unit,fn):
    return {l.rstrip("\n").split("\t")[2] for l in open(resolve_unit_dir(EXPORTS,unit)/fn) if l.startswith(unit+"\t")}
def gwas_file_for(unit):
    safe=unit.replace(":","__")
    for name in (f"gwas_loci_{safe}.json", f"gwas_loci_{unit}.json"):
        cand=GWAS/name
        if cand.is_file(): return cand
    raise FileNotFoundError(f"GWAS loci for {unit} not found in {GWAS}; run run_all.py first")

def grade(scores,genes,retained,test,remove_other_test=False):
    idx={g:i for i,g in enumerate(genes)}; testset=set(test); ranks={}
    base=[g for g in genes if g not in retained and not (remove_other_test and g in testset)]
    base_scores=np.sort(np.array([scores[idx[g]] for g in base],float))
    for g in test:
        s=float(scores[idx[g]])
        count_ge=len(base_scores)-np.searchsorted(base_scores,s,side="left")
        if not remove_other_test:
            count_ge-=1  # remove target itself; other test positives remain competitors
        ranks[g]=int(1+count_ge)
    return ranks
def metrics(rd):
    r=np.array(list(rd.values()),float)
    return {"n":int(len(r)),"mrr":float(np.mean(1/r)),"hits10_count":int(np.sum(r<=10)),"hits10":float(np.mean(r<=10)),"hits100_count":int(np.sum(r<=100)),"hits100":float(np.mean(r<=100)),"median_rank":float(np.median(r)),"mean_rank":float(np.mean(r))}
def old_grade(scores,genes,retained,test):
    idx={g:i for i,g in enumerate(genes)}; cand=np.sort(np.array([scores[idx[g]] for g in genes if g not in retained],float)); ranks={}
    for g in test:
        s=float(scores[idx[g]]); ranks[g]=int(1+len(cand)-np.searchsorted(cand,s,side="right"))
    return ranks
def boot(rank_by,test,n=5000,seed=1337):
    rng=np.random.default_rng(seed); idx=rng.integers(0,len(test),size=(n,len(test))); out={}
    vals={m:np.array([1/rank_by[m][g] for g in test]) for m in MAIN}
    hits={m:np.array([rank_by[m][g]<=10 for g in test],float) for m in MAIN}
    for m in MAIN:
        bm=vals[m][idx].mean(1); bh=hits[m][idx].mean(1)
        out[m]={"mrr_ci95":[float(np.percentile(bm,2.5)),float(np.percentile(bm,97.5))],"hits10_ci95":[float(np.percentile(bh,2.5)),float(np.percentile(bh,97.5))]}
    for i,a in enumerate(MAIN):
        for b in MAIN[i+1:]:
            d=(vals[a]-vals[b])[idx].mean(1)
            out[f"{a}_minus_{b}"]={"mrr_diff":float(vals[a].mean()-vals[b].mean()),"ci95":[float(np.percentile(d,2.5)),float(np.percentile(d,97.5))],"prob_gt0":float(np.mean(d>0))}
    return out


def main(argv=None):
    global EXPORTS, GWAS, OUT
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--work", type=Path,
                    default=Path(os.environ.get("BENCH_WORK", REPO_ROOT/"work")))
    ap.add_argument("--downloads", type=Path, default=None,
                    help="accepted for the run_all/reproduce contract; not read here")
    ap.add_argument("--exports", type=Path, default=None)
    ap.add_argument("--gwas-dir", type=Path, default=None)
    ap.add_argument("--out", type=Path, default=None,
                    help="scores in, results_primary.json/ranks_primary.csv out; "
                         "default <work>/outputs/temporal_completion_clean")
    args=ap.parse_args(argv)
    EXPORTS=args.exports or args.work/"temporal"/"completion_exports"
    GWAS=args.gwas_dir or args.work/"temporal"/"gwas"
    OUT=args.out or args.work/"outputs"/"temporal_completion_clean"
    OUT.mkdir(parents=True, exist_ok=True)
    for unit in UNITS:
        if not (OUT/f"scores_{unit.replace(':','__')}.npz").is_file():
            raise FileNotFoundError(
                f"{OUT}/scores_{unit.replace(':','__')}.npz missing; run "
                "run_clean.py (or run_all.py) first")
    results={"primary_protocol":"17,448 pinned candidates; retained train2+valid target positives filtered identically; other test positives remain competitors; pessimistic ties; disease-to-gene","sensitivity_protocol":"remove other test positives too (locked disease-held-out style); inflated in completion because known positives are 37.7% PD and 71.2% AD of universe","units":{}}
    rows=[]
    for unit,name in UNITS.items():
        z=np.load(OUT/f"scores_{unit.replace(':','__')}.npz"); genes=list(z["genes"]); methods={m:z[m] for m in ALL}
        retained=target_genes(unit,"train2.txt")|target_genes(unit,"valid.txt"); test=sorted(target_genes(unit,"test.txt"))
        gwas=json.loads(gwas_file_for(unit).read_text()); years=gwas["gene_first_year_all"]; yd=gwas["gene_first_year_direct"]
        analyses={
          "completion":test,
          "temporal_clean_ge2020":sorted(g for g,y in years.items() if y>=2020 and g in set(genes) and g not in retained),
          "temporal_clean_gt2020":sorted(g for g,y in years.items() if y>2020 and g in set(genes) and g not in retained),
          "temporal_direct_ge2020_clean":sorted(g for g,y in yd.items() if y>=2020 and g in set(genes) and g not in retained),
        }
        u={"name":name,"candidates":len(genes),"retained_filtered":len(retained),"candidate_after_retained_filter":len(genes)-len(retained),"old_protocol_sanity":{},"analyses":{},"locked_filter_sensitivity":{}}
        for m in ["biopathnet","degree","ppr","counting"]:
            u["old_protocol_sanity"][m]=metrics(old_grade(methods[m],genes,retained,test))
        for aname,tt in analyses.items():
            rank_by={m:grade(methods[m],genes,retained,tt,False) for m in ALL}
            met={m:metrics(rank_by[m]) for m in ALL}
            met["ensemble_seed_summary"]={k:float(v) for k,v in {
              "mrr_mean":np.mean([met[f"ensemble_seed{i}"]["mrr"] for i in range(1,6)]),
              "mrr_sd":np.std([met[f"ensemble_seed{i}"]["mrr"] for i in range(1,6)],ddof=1),
              "hits10_mean":np.mean([met[f"ensemble_seed{i}"]["hits10"] for i in range(1,6)]),
              "hits100_mean":np.mean([met[f"ensemble_seed{i}"]["hits100"] for i in range(1,6)])}.items()}
            u["analyses"][aname]={"n_test":len(tt),"test_genes":tt,"metrics":met,"bootstrap":boot(rank_by,tt)}
            rank_locked={m:grade(methods[m],genes,retained,tt,True) for m in MAIN}
            u["locked_filter_sensitivity"][aname]={m:metrics(rank_locked[m]) for m in MAIN}
            for g in tt:
                row={"unit":unit,"disease":name,"analysis":aname,"gene":g,"first_year_all":years.get(g),"first_year_direct":yd.get(g)}
                for m in MAIN+["gbm_mean","matrix_factorization","donor_vote"]: row[m+"_rank"]=rank_by[m][g]
                rows.append(row)
            print(unit,aname,len(tt),{m:round(met[m]["mrr"],6) for m in MAIN},{m:met[m]["hits10_count"] for m in MAIN})
        results["units"][unit]=u
    results["aggregate"]={}
    for aname in ["completion","temporal_clean_ge2020","temporal_clean_gt2020","temporal_direct_ge2020_clean"]:
        results["aggregate"][aname]={}
        for m in MAIN:
            ms=[results["units"][u]["analyses"][aname]["metrics"][m] for u in UNITS]; n=sum(x["n"] for x in ms)
            results["aggregate"][aname][m]={"macro_mrr":float(np.mean([x["mrr"] for x in ms])),"pooled_mrr":float(sum(x["mrr"]*x["n"] for x in ms)/n),"macro_hits10":float(np.mean([x["hits10"] for x in ms])),"pooled_hits10_count":int(sum(x["hits10_count"] for x in ms)),"pooled_n":int(n),"macro_hits100":float(np.mean([x["hits100"] for x in ms])),"pooled_hits100_count":int(sum(x["hits100_count"] for x in ms))}
    (OUT/"results_primary.json").write_text(json.dumps(results,indent=2))
    with open(OUT/"ranks_primary.csv","w",newline="") as fh:
        w=csv.DictWriter(fh,fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    print(json.dumps(results["aggregate"],indent=2))
    for u in UNITS: print(u,"old sanity",results["units"][u]["old_protocol_sanity"])

if __name__=="__main__": main()
