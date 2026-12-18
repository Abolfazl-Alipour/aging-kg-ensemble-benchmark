#!/usr/bin/env python3
"""Fetch third-party sources from their original locations.

Nothing here redistributes OptimusKG, PrimeKG, or TxGNN edge data.
Review each source license before use (see NOTICE.md).
"""
import subprocess, sys
from pathlib import Path
OUT = Path("downloads"); OUT.mkdir(exist_ok=True)
STEPS = [
    ("OptimusKG v2.0 (Harvard Dataverse doi:10.7910/DVN/IYNGEV)",
     "Download manually from https://doi.org/10.7910/DVN/IYNGEV into downloads/optimuskg/"),
    ("Mondo Disease Ontology (CC BY 4.0)",
     "Download from https://mondo.monarchinitiative.org/pages/download/ into downloads/mondo/"),
    ("BioPathNet code (MIT, pinned commit b051a90)",
     ["git", "clone", "https://github.com/emyyue/BioPathNet", str(OUT / "BioPathNet")]),
    ("TxGNN code and split generation (MIT)",
     ["git", "clone", "https://github.com/mims-harvard/TxGNN", str(OUT / "TxGNN")]),
    ("PrimeKG dataset (Harvard Dataverse doi:10.7910/DVN/IXA7BM)",
     "Download manually from https://doi.org/10.7910/DVN/IXA7BM into downloads/primekg/"),
]
for name, action in STEPS:
    print(f"\n== {name}")
    if isinstance(action, list):
        print(" ", " ".join(action))
        if "--run-git" in sys.argv:
            subprocess.run(action, check=False)
    else:
        print(" ", action)
print("\nAfter download: rebuild exports, verify train1.txt = 76344023 bytes / 1431945 lines per unit (manifests/export_inventory.txt).")
