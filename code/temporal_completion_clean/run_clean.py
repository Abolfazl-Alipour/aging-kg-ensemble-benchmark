#!/usr/bin/env python3
"""Temporal completion clean run (Parkinson + Alzheimer).

Inputs (contract layout, all overridable):
  completion exports  <work>/temporal/completion_exports/<unit>/
                      (unit dir may be mondo:0005180 or mondo__0005180)
  BioPathNet scores   <work>/temporal/score_vectors/<unit>__epoch_001.scores.json
  GWAS loci           <work>/temporal/gwas/gwas_loci_<unit>.json
Outputs: <work>/outputs/temporal_completion_clean/{results.json,ranks.csv,scores_*.npz}
Use run_all.py in this directory to build any missing input first.
"""
import argparse, collections, hashlib, json, math, os, sys, time
from pathlib import Path
import numpy as np
import scipy.sparse as sp
sys.path.insert(0, str(Path(__file__).resolve().parent))
from ensemble_core import (Background, UnitData, read_pairs, percentile_ranks,
                           fit_gbm, predict_gbm, mf_scores, resolve_unit_dir,
                           train1_path)

REPO_ROOT = Path(__file__).resolve().parents[2]
UNITS={"mondo:0005180":"Parkinson disease","mondo:0004975":"Alzheimer disease"}
SEEDS=[20261218,20261219,20261220,20261221,20261222]
# Set by main() from CLI args.
EXPORTS = SCORE_DIR = GWAS_DIR = OUT = PINNED = None

def parse_args(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--work", type=Path,
                    default=Path(os.environ.get("BENCH_WORK", REPO_ROOT / "work")))
    ap.add_argument("--downloads", type=Path,
                    default=Path(os.environ.get("BENCH_DOWNLOADS", REPO_ROOT / "downloads")),
                    help="accepted for the run_all/reproduce contract; not read here")
    ap.add_argument("--exports", type=Path, default=None,
                    help="default <work>/temporal/completion_exports")
    ap.add_argument("--score-dir", type=Path, default=None,
                    help="default <work>/temporal/score_vectors")
    ap.add_argument("--gwas-dir", type=Path, default=None,
                    help="default <work>/temporal/gwas")
    ap.add_argument("--out", type=Path, default=None,
                    help="default <work>/outputs/temporal_completion_clean")
    ap.add_argument("--pinned", type=Path,
                    default=REPO_ROOT / "artifacts" / "pinned_genes_17448.txt")
    return ap.parse_args(argv)

def score_file_for(unit):
    safe = unit.replace(":", "__")
    for name in (f"{safe}__epoch_001.scores.json", f"{unit}__epoch_001.scores.json"):
        cand = SCORE_DIR / name
        if cand.is_file():
            return cand
    raise FileNotFoundError(
        f"BioPathNet completion scores for {unit} not found in {SCORE_DIR} "
        f"(looked for {safe}__epoch_001.scores.json). The completion "
        "checkpoints ship in release v1.0; run the checkpoints stage, or place "
        f"epoch_001.pth at <work>/checkpoints/completion_noana/{safe}/ and "
        "rerun run_all.py to generate scores, or let run_all.py adapt the "
        "shipped results/temporal_completion_clean/scores_*.npz vectors.")

def gwas_file_for(unit):
    safe = unit.replace(":", "__")
    for name in (f"gwas_loci_{safe}.json", f"gwas_loci_{unit}.json"):
        cand = GWAS_DIR / name
        if cand.is_file():
            return cand
    raise FileNotFoundError(
        f"GWAS loci for {unit} not found in {GWAS_DIR} "
        f"(looked for gwas_loci_{safe}.json). Build with "
        "code/temporal_completion/gwas_loci_build.py --download, or let "
        "run_all.py copy the shipped artifacts/gwas/ files.")

def sha(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def ranks(scores, genes, known_filter, test):
    idx={g:i for i,g in enumerate(genes)}
    nonknown=np.sort(np.array([scores[i] for g,i in idx.items() if g not in known_filter],dtype=float))
    out={}
    for g in test:
        s=float(scores[idx[g]])
        out[g]=int(1+len(nonknown)-np.searchsorted(nonknown,s,side='left'))
    return out
def metrics(rankdict):
    r=np.array(list(rankdict.values()),dtype=float)
    return {"n":int(len(r)),"mrr":float(np.mean(1/r)),"hits10_count":int(np.sum(r<=10)),"hits10":float(np.mean(r<=10)),"hits100_count":int(np.sum(r<=100)),"hits100":float(np.mean(r<=100)),"median_rank":float(np.median(r)),"mean_rank":float(np.mean(r))}
def old_metrics(scores,genes,known_filter,test):
    idx={g:i for i,g in enumerate(genes)}; cand=np.sort(np.array([scores[i] for g,i in idx.items() if g not in known_filter]))
    r=[]
    for g in test:
        s=scores[idx[g]]; r.append(1+len(cand)-np.searchsorted(cand,s,side='right'))
    r=np.array(r,float); return {"n":len(r),"mrr":float(np.mean(1/r)),"hits10_count":int(np.sum(r<=10)),"hits10":float(np.mean(r<=10)),"median_rank":float(np.median(r))}
def bootstrap(rank_by_method, test, n=2000, seed=1337):
    rng=np.random.default_rng(seed); methods=list(rank_by_method)
    vals={m:np.array([1/rank_by_method[m][g] for g in test]) for m in methods}
    hits={m:np.array([rank_by_method[m][g]<=10 for g in test],float) for m in methods}
    out={}
    idx=rng.integers(0,len(test),size=(n,len(test)))
    for m in methods:
        bm=vals[m][idx].mean(axis=1); bh=hits[m][idx].mean(axis=1)
        out[m]={"mrr_ci95":[float(np.percentile(bm,2.5)),float(np.percentile(bm,97.5))],"hits10_ci95":[float(np.percentile(bh,2.5)),float(np.percentile(bh,97.5))]}
    for a in methods:
        for b in methods:
            if a<b:
                d=(vals[a]-vals[b])[idx].mean(axis=1)
                out[f"{a}_minus_{b}"]={"mrr_diff":float(vals[a].mean()-vals[b].mean()),"ci95":[float(np.percentile(d,2.5)),float(np.percentile(d,97.5))],"prob_gt0":float(np.mean(d>0))}
    return out

def graph_scores(unit, genes):
    d=resolve_unit_dir(EXPORTS, unit); gene_idx={g:i for i,g in enumerate(genes)}
    nodes={}; rows=[]; cols=[]; degree=np.zeros(len(genes))
    def nid(x):
        if x not in nodes: nodes[x]=len(nodes)
        return nodes[x]
    edges=[]
    # train1 is the same background graph for both units; Alzheimer may
    # reuse the Parkinson copy when its own dir has none.
    for fn_path in [train1_path(EXPORTS, unit), d/"train2.txt"]:
        for a,r,b in read_pairs(fn_path):
            ia,ib=nid(a),nid(b); edges.append((ia,ib))
            if a in gene_idx: degree[gene_idx[a]]+=1
            if b in gene_idx: degree[gene_idx[b]]+=1
    n=len(nodes); r=np.array([e[0] for e in edges]+[e[1] for e in edges]); c=np.array([e[1] for e in edges]+[e[0] for e in edges])
    A=sp.csr_matrix((np.ones(len(r)),(r,c)),shape=(n,n)); A.sum_duplicates()
    deg=np.asarray(A.sum(axis=1)).ravel(); dinv=1/np.sqrt(np.maximum(deg,1))
    S=sp.diags(dinv)@A@sp.diags(dinv)
    restart=np.zeros(n); restart[nodes[unit]]=1.0; x=restart.copy(); alpha=0.5
    for it in range(100):
        xn=alpha*restart+(1-alpha)*(S@x)
        if np.max(np.abs(xn-x))<1e-10: x=xn; break
        x=xn
    ppr=np.array([x[nodes[g]] if g in nodes else 0 for g in genes])
    return degree,ppr,{"nodes":n,"edges_with_multiplicity":len(edges),"ppr_iterations":it+1}

def counting_scores(ud):
    target=ud.train_known; score=np.zeros(ud.n_genes)
    for dis,genes in zip(ud.diseases,ud.pos_sets):
        if dis==ud.unit: continue
        overlap=len(target & genes)
        if overlap:
            for g in genes:
                i=ud.gene_index.get(g)
                if i is not None: score[i]+=overlap
    return score

def main(argv=None):
    global EXPORTS, SCORE_DIR, GWAS_DIR, OUT, PINNED
    args=parse_args(argv)
    EXPORTS=args.exports or args.work/"temporal"/"completion_exports"
    SCORE_DIR=args.score_dir or args.work/"temporal"/"score_vectors"
    GWAS_DIR=args.gwas_dir or args.work/"temporal"/"gwas"
    OUT=args.out or args.work/"outputs"/"temporal_completion_clean"
    PINNED=args.pinned
    OUT.mkdir(parents=True, exist_ok=True)
    t0=time.time(); bg=Background(train1_path(EXPORTS, "mondo:0005180"))
    assert bg.disease_gene_assoc_in_train1==0
    results={"protocol":"common candidate/test/filter, pessimistic ties","units":{},"inputs":{}}
    all_rank_rows=[]
    for unit,name in UNITS.items():
        print(unit,name,flush=True)
        ud=UnitData(bg,unit,exports=EXPORTS,pinned=PINNED); genes=ud.genes
        score_file=score_file_for(unit)
        sd=json.loads(score_file.read_text()); biopath=np.array(sd["scores"],float)
        assert len(biopath)==17448
        degree,ppr,ginfo=graph_scores(unit,genes)
        consensus=(percentile_ranks(degree)+percentile_ranks(ppr))/2
        counting=counting_scores(ud)
        # Ensemble: train GBM/MF on other diseases; donor vote other diseases; target phenotype query.
        static=ud.static_features(); donor_allowed=np.ones(len(ud.diseases),bool); donor_allowed[ud.disease_index[unit]]=False
        donor_feats,vote,_=ud.donor_features(donor_allowed); stack=ud.feature_stack(static,donor_feats)
        target_qi=len(ud.diseases); train_rows=[i for i,d in enumerate(ud.diseases) if d!=unit]
        mf=mf_scores(ud,train_rows,[target_qi])[target_qi]
        donor_vote=vote[target_qi]
        cache=OUT/f"scores_{unit.replace(':','__')}.npz"
        if cache.exists():
            z=np.load(cache); ens_scores=[z[f"ensemble_seed{i+1}"] for i in range(5)]; gbm_scores=[z["gbm_mean"]]; mf=z["matrix_factorization"]; donor_vote=z["donor_vote"]
            print(unit,"loaded cached ensemble scores",flush=True)
        else:
          ens_scores=[]; gbm_scores=[]
          for seed in SEEDS:
              rng=np.random.default_rng(seed)
              # fit_gbm uses global GBM random_state; sampling varies by seed
              clf,ntrain,npos=fit_gbm(stack,ud,train_rows,rng)
              gbm=predict_gbm(clf,stack,target_qi); gbm_scores.append(gbm)
              ens=(percentile_ranks(gbm)+percentile_ranks(mf)+percentile_ranks(donor_vote))/3
              ens_scores.append(ens)
              print(unit,"seed",seed,"train",ntrain,npos,flush=True)
        methods={"biopathnet":biopath,"degree":degree,"ppr":ppr,"consensus":consensus,"counting":counting,
                 "gbm_mean":np.mean(gbm_scores,axis=0),"matrix_factorization":mf,"donor_vote":donor_vote,
                 "ensemble_mean_score":np.mean(ens_scores,axis=0)}
        for i,s in enumerate(ens_scores): methods[f"ensemble_seed{i+1}"]=s
        np.savez_compressed(OUT/f"scores_{unit.replace(':','__')}.npz",genes=np.array(genes),**methods)
        known_filter=set(ud.train_known)|set(ud.valid)
        gwas=json.loads(gwas_file_for(unit).read_text())
        years=gwas["gene_first_year_all"]; years_direct=gwas["gene_first_year_direct"]
        analyses={
          "completion":{"test":sorted(set(ud.test)),"known_filter":known_filter|set(sorted(set(ud.test)))},
          "temporal_clean_ge2020":{"test":sorted(g for g,y in years.items() if y>=2020 and g in ud.gene_index and g not in known_filter),"known_filter":known_filter},
          "temporal_clean_gt2020":{"test":sorted(g for g,y in years.items() if y>2020 and g in ud.gene_index and g not in known_filter),"known_filter":known_filter},
          "temporal_direct_ge2020_clean":{"test":sorted(g for g,y in years_direct.items() if y>=2020 and g in ud.gene_index and g not in known_filter),"known_filter":known_filter},
          "temporal_all_ge2020":{"test":sorted(g for g,y in years.items() if y>=2020 and g in ud.gene_index),"known_filter":known_filter},
        }
        for _a in analyses.values(): _a["known_filter"]=known_filter|set(_a["test"])
        unit_out={"name":name,"candidates":len(genes),"known_filter_n":len(known_filter),"train_known_n":len(ud.train_known),"valid_n":len(ud.valid),"graph":ginfo,"checkpoint":sd.get("checkpoint"),"checkpoint_sha256":sd.get("ckpt_sha256"),"score_file":str(score_file),"analyses":{}}
        unit_out["old_protocol_sanity"]={m:old_metrics(s,genes,known_filter,sorted(set(ud.test))) for m,s in methods.items() if m in ["biopathnet","degree","ppr","counting"]}
        for aname,aset in analyses.items():
            test=aset["test"]; rank_by={m:ranks(s,genes,aset["known_filter"],test) for m,s in methods.items()}
            met={m:metrics(r) for m,r in rank_by.items()}
            # ensemble seed summary
            seed_mrr=[met[f"ensemble_seed{i+1}"]["mrr"] for i in range(5)]; seed_h10=[met[f"ensemble_seed{i+1}"]["hits10"] for i in range(5)]; seed_h100=[met[f"ensemble_seed{i+1}"]["hits100"] for i in range(5)]
            met["ensemble_seed_summary"]={"mrr_mean":float(np.mean(seed_mrr)),"mrr_sd":float(np.std(seed_mrr,ddof=1)),"hits10_mean":float(np.mean(seed_h10)),"hits10_sd":float(np.std(seed_h10,ddof=1)),"hits100_mean":float(np.mean(seed_h100)),"hits100_sd":float(np.std(seed_h100,ddof=1))}
            main_methods=["biopathnet","degree","ppr","consensus","counting","ensemble_mean_score"]
            boot=bootstrap({m:rank_by[m] for m in main_methods},test)
            unit_out["analyses"][aname]={"n_test":len(test),"test_genes":test,"metrics":met,"bootstrap":boot}
            for g in test:
                row={"unit":unit,"analysis":aname,"gene":g,"first_year_all":years.get(g),"first_year_direct":years_direct.get(g)}
                for m in main_methods+["gbm_mean","matrix_factorization","donor_vote"]: row[m+"_rank"]=rank_by[m][g]
                all_rank_rows.append(row)
            print(unit,aname,len(test),{m:round(met[m]["mrr"],6) for m in main_methods},flush=True)
        results["units"][unit]=unit_out
        results["inputs"][unit]={fn:sha(resolve_unit_dir(EXPORTS,unit)/fn) if fn!="train1.txt" else sha(train1_path(EXPORTS,unit)) for fn in ["train1.txt","train2.txt","valid.txt","test.txt"]}
    # pooled/macro main analyses
    results["aggregate"]={}
    for aname in ["completion","temporal_clean_ge2020","temporal_clean_gt2020","temporal_direct_ge2020_clean"]:
        results["aggregate"][aname]={}
        for m in ["biopathnet","degree","ppr","consensus","counting","ensemble_mean_score"]:
            ms=[results["units"][u]["analyses"][aname]["metrics"][m] for u in UNITS]
            n=sum(x["n"] for x in ms)
            results["aggregate"][aname][m]={"macro_mrr":float(np.mean([x["mrr"] for x in ms])),"pooled_mrr":float(sum(x["mrr"]*x["n"] for x in ms)/n),"macro_hits10":float(np.mean([x["hits10"] for x in ms])),"pooled_hits10_count":int(sum(x["hits10_count"] for x in ms)),"pooled_n":n,"macro_hits100":float(np.mean([x["hits100"] for x in ms])),"pooled_hits100_count":int(sum(x["hits100_count"] for x in ms))}
    results["wall_seconds"]=time.time()-t0
    (OUT/"results.json").write_text(json.dumps(results,indent=2))
    import csv
    with open(OUT/"ranks.csv","w",newline="") as fh:
        w=csv.DictWriter(fh,fieldnames=list(all_rank_rows[0])); w.writeheader(); w.writerows(all_rank_rows)
    print(json.dumps(results["aggregate"],indent=2))
if __name__=="__main__": main()
