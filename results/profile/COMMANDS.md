# Commands used, child 3 indistinguishability

Date: 2026-12-16. Beast route verified first. Beast is not deeprig.

1. Verify Beast route and HEAD: `~/workspace/tools/home-ssh.sh beast 'git -C /path/to/home/projects/agescape-revision rev-parse --short HEAD'` returned `04bb3da`.
2. Extract the local consensus reference for the 13 primary units from `~/workspace/disease-held-out-benchmark/consensus-regrade/consensus_results.json` into `reference_consensus_primary.json` in this directory.
3. Run toy unit tests locally: `python3 run_indistinguishability.py --self-test-only --output-dir /tmp/indist_selftest`. Output is in `self_test.log`.
4. Copy code and reference to Beast scratch only: `~/workspace/tools/home-ssh.sh beast 'mkdir -p /tmp/indist_child3 && cat > /tmp/indist_child3/run_indistinguishability.py' < run_indistinguishability.py` and the same form for `reference_consensus_primary.json`.
5. One-unit smoke run on Beast: `cd /tmp/indist_child3 && timeout 600 python3 run_indistinguishability.py --output-dir /tmp/indist_child3/out1 --reference reference_consensus_primary.json --units mondo:0010196`.
6. Full 13-unit run on Beast: `cd /tmp/indist_child3 && timeout 1800 python3 run_indistinguishability.py --output-dir /tmp/indist_child3/out_full --reference reference_consensus_primary.json`. Standard output is in `run_full_stdout.log`. Total wall time inside the run was 91.1 seconds.
7. Retrieve outputs into this directory only: `~/workspace/tools/home-ssh.sh beast 'tar -czf - -C /tmp/indist_child3/out_full .' > out_full.tgz`, then `tar -xzf out_full.tgz`. Tar printed ownership warnings on extraction. All files extracted and were verified by row counts and JSON checks.
8. No paper edit, submission, push, upload, posting, email, or external contact was made. Writes outside this directory were Beast scratch under `/tmp/indist_child3` and the local self-test output directory under `/tmp`.
