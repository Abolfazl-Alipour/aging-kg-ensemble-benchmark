# Disease-similarity variants on 13 primary + 16 secondary units

Phenotype-similarity voting already existed as ensemble component: primary MRR 0.015552, Hits@10 0.026208, Hits@100 0.083547, reproduced exactly. Shared-gene similarity used on published splits cannot run here because target gene labels are withheld; phenotype similarity is the honest analog. New variants used retained training labels only, target phenotype profile, degree, PageRank. No target labels except grading.

| Cohort | Vote | Top-10 vote | Degree+PageRank consensus | Vote+degree+PageRank | Top-10 vote+degree+PageRank |
|---|---:|---:|---:|---:|---:|
| Primary MRR | 0.015552 | 0.023151 | 0.012066 | 0.016646 | 0.019102 |
| Primary Hits@10 | 0.026208 | 0.037709 | 0.025059 | 0.028185 | 0.032285 |
| Primary Hits@100 | 0.083547 | 0.126567 | 0.102006 | 0.108555 | 0.112770 |
| Secondary MRR | 0.004443 | 0.022291 | 0.012872 | 0.021107 | 0.022670 |
| Secondary Hits@10 | 0.004195 | 0.054040 | 0.027815 | 0.047429 | 0.045184 |
| Secondary Hits@100 | 0.051067 | 0.131236 | 0.114993 | 0.138259 | 0.139093 |

Top-10 vote primary MRR exceeds ensemble 0.022720 and BioPathNet 0.012229. Secondary top-10 vote 0.022291, below frozen ensemble 0.022665, above BioPathNet 0.015980. Caveat: top-10 cutoff was suggested by published-split rule after primary results known, so this is suggested after primary results were known and requires confirmation on new diseases. Nine secondary units have zero target phenotype profile, vote is constant there.
