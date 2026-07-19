# AF-ClaSeq pure-ensemble audit

This release audit checks the state-specific denominators, source-ensemble completeness, finite RMSDs, persistent Rama-Z coverage, filename sampling grids, and exact-file duplicates. The path-bearing provenance ledger and detailed manuscript-source review are preserved with the private run record and are intentionally excluded from the public repository.

**Summary:** PASS=26, WARN=2, FAIL=0 across 28 state-specific ensembles.

| Case | State | Rows/source | Recovery | Rama coverage | Grid | Duplicates | Status |
|---|---:|---:|---:|---:|---|---:|---|
| KAD_ECOLI | 1 | 40/40 | 40/40 (100.00%) | 40/40 | 5 models × 8 seeds | 0 | PASS |
| KAD_ECOLI | 2 | 40/40 | 40/40 (100.00%) | 40/40 | 5 models × 8 seeds | 0 | PASS |
| ABL1 | 1 | 40/40 | 40/40 (100.00%) | 40/40 | 5 models × 8 seeds | 0 | PASS |
| ABL1 | 2 | 40/40 | 40/40 (100.00%) | 40/40 | 5 models × 8 seeds | 0 | PASS |
| GLP1R | 1 | 40/40 | 34/40 (85.00%) | 34/34 | 5 models × 8 seeds | 0 | PASS |
| GLP1R | 2 | 40/40 | 40/40 (100.00%) | 40/40 | 5 models × 8 seeds | 0 | PASS |
| KaiB | 1 | 40/40 | 40/40 (100.00%) | 40/40 | 5 models × 8 seeds | 0 | PASS |
| KaiB | 2 | 40/40 | 40/40 (100.00%) | 40/40 | 5 models × 8 seeds | 0 | PASS |
| GB98 | 1 | 85/85 | 85/85 (100.00%) | 85/85 | 5 models × 16 seeds | 5 | WARN: exact duplicate PDB files; non-simple model/seed grid |
| GB98 | 2 | 85/85 | 85/85 (100.00%) | 85/85 | 5 models × 16 seeds | 5 | WARN: exact duplicate PDB files; non-simple model/seed grid |
| AtaR | 1 | 40/40 | 1/40 (2.50%) | 1/1 | 5 models × 8 seeds | 0 | PASS |
| AtaR | 2 | 40/40 | 38/40 (95.00%) | 38/38 | 5 models × 8 seeds | 0 | PASS |
| HRAS | 1 | 40/40 | 39/40 (97.50%) | 39/39 | 5 models × 8 seeds | 0 | PASS |
| HRAS | 2 | 40/40 | 19/40 (47.50%) | 19/19 | 5 models × 8 seeds | 0 | PASS |
| PPAC | 1 | 40/40 | 40/40 (100.00%) | 40/40 | 5 models × 8 seeds | 0 | PASS |
| PPAC | 2 | 40/40 | 36/40 (90.00%) | 36/36 | 5 models × 8 seeds | 0 | PASS |
| CALM_BOVIN | 1 | 40/40 | 40/40 (100.00%) | 40/40 | 5 models × 8 seeds | 0 | PASS |
| CALM_BOVIN | 2 | 40/40 | 40/40 (100.00%) | 40/40 | 5 models × 8 seeds | 0 | PASS |
| RfaH | 1 | 40/40 | 40/40 (100.00%) | 40/40 | 5 models × 8 seeds | 0 | PASS |
| RfaH | 2 | 40/40 | 40/40 (100.00%) | 40/40 | 5 models × 8 seeds | 0 | PASS |
| XCL1 | 1 | 40/40 | 39/40 (97.50%) | 39/39 | 5 models × 8 seeds | 0 | PASS |
| XCL1 | 2 | 40/40 | 40/40 (100.00%) | 40/40 | 5 models × 8 seeds | 0 | PASS |
| T1214 | 1 | 40/40 | 40/40 (100.00%) | 40/40 | 5 models × 8 seeds | 0 | PASS |
| T1214 | 2 | 40/40 | 40/40 (100.00%) | 40/40 | 5 models × 8 seeds | 0 | PASS |
| MurJ | 1 | 40/40 | 3/40 (7.50%) | 3/3 | 5 models × 8 seeds | 0 | PASS |
| MurJ | 2 | 40/40 | 38/40 (95.00%) | 38/38 | 5 models × 8 seeds | 0 | PASS |
| pfMATE | 1 | 40/40 | 32/40 (80.00%) | 32/32 | 5 models × 8 seeds | 0 | PASS |
| pfMATE | 2 | 40/40 | 40/40 (100.00%) | 40/40 | 5 models × 8 seeds | 0 | PASS |
