#!/usr/bin/env python3
"""Write published-split margins from released artifacts (default path).

Similarity values are the released reanalysis values reported in the
paper (artifacts/published_similarity.json); leakage is aggregated from
the released step1 audit. Full split regeneration is optional
(./reproduce.sh --stage published-regen) because regenerated
PrimeKG/TxGNN splits differ from the original cached splits.
"""
import json, os
from pathlib import Path
REPO = Path(__file__).resolve().parent.parent
WORK = Path(os.environ.get("BENCH_WORK", REPO / "work"))
sim = json.loads((REPO / "artifacts/published_similarity.json").read_text())
step1 = json.loads((REPO / "results/biopathnet_reanalysis/step1_leakage_audit.json").read_text())
margins = {}
leakage = {}
for area, value in sim["similarity_mrr"].items():
    pub = sim["published_biopathnet_mrr"][area]
    margins[area] = {"similarity_mrr": value,
                     "similarity": {"mrr_mean_multiseed_top10_indication": value,
                                    "source": "released artifact artifacts/published_similarity.json"},
                     "published_biopathnet_mrr": pub,
                     "margin_similarity_minus_published": value - pub}
    entry = step1.get(f"primekg_{area}_indication", {})
    leakage[area] = {"test_tails_in_train2_all": entry.get("check4_zeroshot_brg_leakage", {}).get("test_tails_in_train2_all")}
areas = [a for a, v in leakage.items() if v["test_tails_in_train2_all"]]
out = {"provenance": sim["provenance"], "margins": margins, "leakage": leakage,
       "leakage_summary": {"areas_with_train2_supervision_leakage": areas,
                           "n_areas_with_leakage_of_5_zero_shot": len(areas)}}
for dest in (WORK / "published/margins.json", WORK / "outputs/published_margins.json"):
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_text(json.dumps(out, indent=2) + "\n")
print(json.dumps({"published_margins": margins, "leakage_areas": areas}, indent=2))
