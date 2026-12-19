# Disease similarity in seen-disease completion

Protocol: Parkinson disease n=339 and Alzheimer disease n=621 hidden associations, 17,448 candidates, retained training and validation positives filtered, other test positives remained competitors, pessimistic ties. Phenotype vote used other training diseases only and target phenotype profile. Top-10 vote used ten most phenotype-similar other diseases. Hidden labels used only for grading. Counting used retained target profile overlap with other diseases. Ensemble values are the paper values from mean score across five seeds. BioPathNet values reproduce paper exactly.

| Disease | Method | MRR | Hits@10 | Hits@100 |
|---|---|---:|---:|---:|
| Parkinson | BioPathNet | 0.018870 | 10/339 | 100/339 |
| Parkinson | Counting | 0.014838 | 10/339 | 69/339 |
| Parkinson | Ensemble | 0.012072 | 10/339 | 31/339 |
| Parkinson | Phenotype vote | 0.009298 | 4/339 | 24/339 |
| Parkinson | Top-10 phenotype vote | 0.010692 | 10/339 | 25/339 |
| Alzheimer | BioPathNet | 0.010610 | 10/621 | 100/621 |
| Alzheimer | Counting | 0.009744 | 10/621 | 89/621 |
| Alzheimer | Ensemble | 0.006759 | 5/621 | 48/621 |
| Alzheimer | Phenotype vote | 0.006102 | 5/621 | 36/621 |
| Alzheimer | Top-10 phenotype vote | 0.006232 | 8/621 | 46/621 |

Verdict: similarity did not beat BioPathNet or counting in completion. Top-10 vote improved full vote and tied BioPathNet and counting on Parkinson Hits@10, but trailed both on MRR and Hits@100 in both diseases.
