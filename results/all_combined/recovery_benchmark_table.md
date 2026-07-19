# Quantitative conformational-state recovery benchmark

Each row represents one method–system combination. Recovery was defined as Cα RMSD ≤ `tau = min(5.0 Å, D12/2)`. Rama values are the mean whole-structure `|Rama-Z|` among structures recovered for the indicated state. Recovery is reported as `n/N (%)`; AF-ClaSeq State 1 and State 2 use their separate Pure State 1 and Pure State 2 ensemble denominators. A Rama value of `0.00` means no structure passed. `NA*` indicates that passing structures were identified but their original coordinate files were unavailable.

| System | Method | State 1 | State 2 | Cutoff (Å) | State 1 recovered, n/N (%) | Best RMSD to state 1 (Å) | State 1 mean \|Rama-Z\| | State 2 recovered, n/N (%) | Best RMSD to state 2 (Å) | State 2 mean \|Rama-Z\| | Both states recovered |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| KAD_ECOLI | BioEmu | Ligand bound state | Apo open state | 3.565 | 6767/9557 (70.81) | 0.93 | 4.90 | 240/9557 (2.51) | 1.92 | 4.98 | Yes |
| KAD_ECOLI | AlphaFlow | Ligand bound state | Apo open state | 3.565 | 250/250 (100.00) | 0.77 | 1.50 | 0/250 (0.00) | 5.10 | 0.00 | No |
| KAD_ECOLI | Cfold | Ligand bound state | Apo open state | 3.565 | 0/104 (0.00) | 5.23 | 0.00 | 104/104 (100.00) | 1.04 | 1.35 | No |
| KAD_ECOLI | SPEACH_AF | Ligand bound state | Apo open state | 3.565 | 195/315 (61.90) | 0.75 | 0.59 | 35/315 (11.11) | 2.26 | 0.48 | Yes |
| KAD_ECOLI | AlphaFold3 | Ligand bound state | Apo open state | 3.565 | 50/50 (100.00) | 0.79 | 0.31 | 0/50 (0.00) | 6.72 | 0.00 | No |
| KAD_ECOLI | AF_Cluster | Ligand bound state | Apo open state | 3.565 | 20/458 (4.37) | 1.94 | 0.50 | 253/458 (55.24) | 1.50 | 0.73 | Yes |
| KAD_ECOLI | AF-ClaSeq | Ligand bound state | Apo open state | 3.565 | 40/40 (100.00) | 1.65 | 0.75 | 40/40 (100.00) | 1.88 | 1.40 | Yes |
| ABL1 | BioEmu | Inactive state | Active state | 5.000 | 0/9151 (0.00) | 5.26 | 0.00 | 8291/9151 (90.60) | 1.78 | 4.60 | No |
| ABL1 | AlphaFlow | Inactive state | Active state | 5.000 | 0/250 (0.00) | 6.17 | 0.00 | 247/250 (98.80) | 1.96 | 0.84 | No |
| ABL1 | Cfold | Inactive state | Active state | 5.000 | 0/104 (0.00) | 10.86 | 0.00 | 92/104 (88.46) | 2.65 | 2.25 | No |
| ABL1 | SPEACH_AF | Inactive state | Active state | 5.000 | 0/375 (0.00) | 6.63 | 0.00 | 273/375 (72.80) | 2.29 | 0.57 | No |
| ABL1 | AlphaFold3 | Inactive state | Active state | 5.000 | 0/50 (0.00) | 17.23 | 0.00 | 50/50 (100.00) | 2.30 | 0.74 | No |
| ABL1 | AF_Cluster | Inactive state | Active state | 5.000 | 0/291 (0.00) | 5.08 | 0.00 | 23/291 (7.90) | 2.59 | 0.96 | No |
| ABL1 | AF-ClaSeq | Inactive state | Active state | 5.000 | 40/40 (100.00) | 3.66 | 0.38 | 40/40 (100.00) | 2.42 | 0.38 | Yes |
| GLP1R | BioEmu | Inactive state | Active state | 4.024 | 50/9389 (0.53) | 2.77 | 3.58 | 6664/9389 (70.98) | 1.30 | 3.51 | Yes |
| GLP1R | AlphaFlow | Inactive state | Active state | 4.024 | 40/250 (16.00) | 3.32 | 2.21 | 38/250 (15.20) | 2.01 | 1.93 | Yes |
| GLP1R | Cfold | Inactive state | Active state | 4.024 | 0/104 (0.00) | 4.36 | 0.00 | 32/104 (30.77) | 1.78 | 3.65 | No |
| GLP1R | SPEACH_AF | Inactive state | Active state | 4.024 | 13/540 (2.41) | 3.15 | 0.27 | 384/540 (71.11) | 1.29 | 0.72 | Yes |
| GLP1R | AlphaFold3 | Inactive state | Active state | 4.024 | 6/50 (12.00) | 3.49 | 2.05 | 40/50 (80.00) | 1.44 | 2.48 | Yes |
| GLP1R | AF_Cluster | Inactive state | Active state | 4.024 | 1/219 (0.46) | 3.79 | 3.60 | 0/219 (0.00) | 4.65 | 0.00 | No |
| GLP1R | AF-ClaSeq | Inactive state | Active state | 4.024 | 34/40 (85.00) | 3.62 | 0.19 | 40/40 (100.00) | 1.76 | 0.50 | Yes |
| KaiB | BioEmu | Ground state | Fold-switch state | 4.126 | 0/9837 (0.00) | 7.11 | 0.00 | 9637/9837 (97.97) | 1.88 | 4.68 | No |
| KaiB | AlphaFlow | Ground state | Fold-switch state | 4.126 | 0/250 (0.00) | 7.50 | 0.00 | 249/250 (99.60) | 2.01 | 2.85 | No |
| KaiB | Cfold | Ground state | Fold-switch state | 4.126 | 0/104 (0.00) | 7.84 | 0.00 | 104/104 (100.00) | 1.77 | 2.54 | No |
| KaiB | SPEACH_AF | Ground state | Fold-switch state | 4.126 | 0/135 (0.00) | 7.30 | 0.00 | 84/135 (62.22) | 2.21 | 1.40 | No |
| KaiB | AlphaFold3 | Ground state | Fold-switch state | 4.126 | 0/50 (0.00) | 8.07 | 0.00 | 50/50 (100.00) | 2.24 | 0.40 | No |
| KaiB | AF_Cluster | Ground state | Fold-switch state | 4.126 | 41/255 (16.08) | 1.52 | 3.21 | 105/255 (41.18) | 1.70 | 2.14 | Yes |
| KaiB | AF-ClaSeq | Ground state | Fold-switch state | 4.126 | 40/40 (100.00) | 1.52 | 0.73 | 40/40 (100.00) | 2.11 | 0.54 | Yes |
| GB98 | BioEmu | 3α conformation | 4β1α conformation | 4.547 | 0/7977 (0.00) | 4.75 | 0.00 | 11/7977 (0.14) | 2.97 | 4.80 | No |
| GB98 | AlphaFlow | 3α conformation | 4β1α conformation | 4.547 | 48/250 (19.20) | 1.40 | 3.76 | 29/250 (11.60) | 1.45 | 2.98 | Yes |
| GB98 | Cfold | 3α conformation | 4β1α conformation | 4.547 | 5/104 (4.81) | 1.70 | 5.51 | 30/104 (28.85) | 2.71 | 4.84 | Yes |
| GB98 | SPEACH_AF | 3α conformation | 4β1α conformation | 4.547 | 29/90 (32.22) | 1.31 | 1.33 | 8/90 (8.89) | 1.57 | 0.85 | Yes |
| GB98 | AlphaFold3 | 3α conformation | 4β1α conformation | 4.547 | 0/50 (0.00) | 8.93 | 0.00 | 50/50 (100.00) | 1.51 | 1.77 | No |
| GB98 | AF_Cluster | 3α conformation | 4β1α conformation | 4.547 | 3/7 (42.86) | 1.49 | 2.04 | 2/7 (28.57) | 2.90 | 2.86 | Yes |
| GB98 | AF-ClaSeq | 3α conformation | 4β1α conformation | 4.547 | 85/85 (100.00) | 1.55 | 0.97 | 85/85 (100.00) | 1.56 | 0.54 | Yes |
| AtaR | BioEmu | Neutralizing | Non-neutralizing state | 2.183 | 98/9469 (1.03) | 1.43 | 3.79 | 25/9469 (0.26) | 0.81 | 3.95 | Yes |
| AtaR | AlphaFlow | Neutralizing | Non-neutralizing state | 2.183 | 32/250 (12.80) | 1.31 | 0.48 | 0/250 (0.00) | 3.59 | 0.00 | No |
| AtaR | Cfold | Neutralizing | Non-neutralizing state | 2.183 | 0/104 (0.00) | 10.81 | 0.00 | 0/104 (0.00) | 9.51 | 0.00 | No |
| AtaR | SPEACH_AF | Neutralizing | Non-neutralizing state | 2.183 | 1/120 (0.83) | 2.17 | 1.30 | 9/120 (7.50) | 1.11 | 2.08 | Yes |
| AtaR | AlphaFold3 | Neutralizing | Non-neutralizing state | 2.183 | 3/50 (6.00) | 2.10 | 0.85 | 3/50 (6.00) | 1.13 | 1.93 | Yes |
| AtaR | AF_Cluster | Neutralizing | Non-neutralizing state | 2.183 | 0/296 (0.00) | 2.62 | 0.00 | 41/296 (13.85) | 0.83 | 0.95 | No |
| AtaR | AF-ClaSeq | Neutralizing | Non-neutralizing state | 2.183 | 1/40 (2.50) | 2.16 | 0.16 | 38/40 (95.00) | 0.67 | 2.50 | Yes |
| HRAS | BioEmu | Active state | Inactive state | 1.981 | 813/9784 (8.31) | 0.84 | 4.59 | 2/9784 (0.02) | 1.28 | 4.21 | Yes |
| HRAS | AlphaFlow | Active state | Inactive state | 1.981 | 238/250 (95.20) | 0.92 | 0.37 | 0/250 (0.00) | 2.63 | 0.00 | No |
| HRAS | Cfold | Active state | Inactive state | 1.981 | 55/104 (52.88) | 1.66 | 1.66 | 0/104 (0.00) | 2.13 | 0.00 | No |
| HRAS | SPEACH_AF | Active state | Inactive state | 1.981 | 99/240 (41.25) | 1.01 | 0.88 | 0/240 (0.00) | 2.19 | 0.00 | No |
| HRAS | AlphaFold3 | Active state | Inactive state | 1.981 | 2/50 (4.00) | 1.95 | 0.97 | 0/50 (0.00) | 3.33 | 0.00 | No |
| HRAS | AF_Cluster | Active state | Inactive state | 1.981 | 25/1000 (2.50) | 1.17 | 0.43 | 1/1000 (0.10) | 1.71 | 0.42 | Yes |
| HRAS | AF-ClaSeq | Active state | Inactive state | 1.981 | 39/40 (97.50) | 1.27 | 0.89 | 19/40 (47.50) | 1.72 | 0.18 | Yes |
| PPAC | BioEmu | Closed state | Open state | 5.000 | 7909/9808 (80.64) | 0.51 | 3.13 | 544/9808 (5.55) | 1.54 | 3.52 | Yes |
| PPAC | AlphaFlow | Closed state | Open state | 5.000 | 250/250 (100.00) | 0.51 | 1.02 | 0/250 (0.00) | 7.85 | 0.00 | No |
| PPAC | Cfold | Closed state | Open state | 5.000 | 104/104 (100.00) | 1.46 | 2.03 | 0/104 (0.00) | 7.53 | 0.00 | No |
| PPAC | SPEACH_AF | Closed state | Open state | 5.000 | 331/420 (78.81) | 0.52 | 0.30 | 27/420 (6.43) | 2.76 | 0.24 | Yes |
| PPAC | AlphaFold3 | Closed state | Open state | 5.000 | 2/50 (4.00) | 0.70 | 0.24 | 48/50 (96.00) | 1.40 | 0.24 | Yes |
| PPAC | AF_Cluster | Closed state | Open state | 5.000 | 99/331 (29.91) | 2.17 | 1.18 | 1/331 (0.30) | 2.24 | 0.17 | Yes |
| PPAC | AF-ClaSeq | Closed state | Open state | 5.000 | 40/40 (100.00) | 1.10 | 0.13 | 36/40 (90.00) | 1.22 | 0.17 | Yes |
| CALM_BOVIN | BioEmu | Bound State | Apo State | 5.000 | 221/9770 (2.26) | 3.93 | 3.69 | 322/9770 (3.30) | 3.97 | 3.45 | Yes |
| CALM_BOVIN | AlphaFlow | Bound State | Apo State | 5.000 | 7/250 (2.80) | 4.41 | 3.14 | 1/250 (0.40) | 5.00 | 2.32 | Yes |
| CALM_BOVIN | Cfold | Bound State | Apo State | 5.000 | 0/104 (0.00) | 6.59 | 0.00 | 0/104 (0.00) | 13.87 | 0.00 | No |
| CALM_BOVIN | SPEACH_AF | Bound State | Apo State | 5.000 | 1/210 (0.48) | 4.93 | 0.49 | 28/210 (13.33) | 4.42 | 1.41 | Yes |
| CALM_BOVIN | AlphaFold3 | Bound State | Apo State | 5.000 | 7/50 (14.00) | 3.87 | 0.89 | 35/50 (70.00) | 3.98 | 0.20 | Yes |
| CALM_BOVIN | AF_Cluster | Bound State | Apo State | 5.000 | 22/1000 (2.20) | 4.16 | 1.62 | 26/1000 (2.60) | 4.09 | 0.74 | Yes |
| CALM_BOVIN | AF-ClaSeq | Bound State | Apo State | 5.000 | 40/40 (100.00) | 3.88 | 0.94 | 40/40 (100.00) | 4.11 | 1.67 | Yes |
| RfaH | BioEmu | α-helical hairpin state | β-barrel state | 4.973 | 828/6130 (13.51) | 2.86 | 3.46 | 803/6130 (13.10) | 1.09 | 3.36 | Yes |
| RfaH | AlphaFlow | α-helical hairpin state | β-barrel state | 4.973 | 30/250 (12.00) | 2.68 | 4.31 | 59/250 (23.60) | 1.08 | 4.03 | Yes |
| RfaH | Cfold | α-helical hairpin state | β-barrel state | 4.973 | 0/104 (0.00) | 5.90 | 0.00 | 104/104 (100.00) | 1.13 | 3.60 | No |
| RfaH | SPEACH_AF | α-helical hairpin state | β-barrel state | 4.973 | 71/225 (31.56) | 1.76 | 2.18 | 108/225 (48.00) | 1.11 | 3.02 | Yes |
| RfaH | AlphaFold3 | α-helical hairpin state | β-barrel state | 4.973 | 24/50 (48.00) | 2.09 | 0.54 | 24/50 (48.00) | 1.29 | 0.13 | Yes |
| RfaH | AF_Cluster | α-helical hairpin state | β-barrel state | 4.973 | 36/185 (19.46) | 1.72 | 2.51 | 21/185 (11.35) | 1.43 | 2.80 | Yes |
| RfaH | AF-ClaSeq | α-helical hairpin state | β-barrel state | 4.973 | 40/40 (100.00) | 1.81 | 1.28 | 40/40 (100.00) | 1.41 | 1.25 | Yes |
| XCL1 | BioEmu | Dimeric state | Monomeric state | 4.100 | 0/9141 (0.00) | 4.74 | 0.00 | 8454/9141 (92.48) | 0.91 | 4.38 | No |
| XCL1 | AlphaFlow | Dimeric state | Monomeric state | 4.100 | 0/250 (0.00) | 7.18 | 0.00 | 250/250 (100.00) | 0.74 | 1.42 | No |
| XCL1 | Cfold | Dimeric state | Monomeric state | 4.100 | 0/104 (0.00) | 7.31 | 0.00 | 104/104 (100.00) | 1.04 | 3.04 | No |
| XCL1 | SPEACH_AF | Dimeric state | Monomeric state | 4.100 | 0/90 (0.00) | 6.08 | 0.00 | 48/90 (53.33) | 1.17 | 2.90 | No |
| XCL1 | AlphaFold3 | Dimeric state | Monomeric state | 4.100 | 0/50 (0.00) | 7.82 | 0.00 | 50/50 (100.00) | 1.11 | 0.71 | No |
| XCL1 | AF_Cluster | Dimeric state | Monomeric state | 4.100 | 198/993 (19.94) | 2.32 | 3.22 | 628/993 (63.24) | 1.00 | 0.92 | Yes |
| XCL1 | AF-ClaSeq | Dimeric state | Monomeric state | 4.100 | 39/40 (97.50) | 1.19 | 0.59 | 40/40 (100.00) | 1.07 | 0.49 | Yes |
| T1214 | BioEmu | PQQ-bound state | Apo state | 3.220 | 2627/7335 (35.81) | 2.26 | 1.08 | 1891/7335 (25.78) | 1.20 | 1.41 | Yes |
| T1214 | AlphaFlow | PQQ-bound state | Apo state | 3.220 | 177/250 (70.80) | 0.90 | 0.22 | 36/250 (14.40) | 2.50 | 0.26 | Yes |
| T1214 | Cfold | PQQ-bound state | Apo state | 3.220 | 76/92 (82.61) | 2.06 | 1.70 | 2/92 (2.17) | 2.66 | 3.33 | Yes |
| T1214 | SPEACH_AF | PQQ-bound state | Apo state | 3.220 | 479/682 (70.23) | 1.55 | 1.36 | 56/682 (8.21) | 2.17 | 1.40 | Yes |
| T1214 | AlphaFold3 | PQQ-bound state | Apo state | 3.220 | 32/50 (64.00) | 2.21 | 1.77 | 4/50 (8.00) | 2.65 | 1.84 | Yes |
| T1214 | AF_Cluster | PQQ-bound state | Apo state | 3.220 | 11/215 (5.12) | 2.33 | 1.14 | 1/215 (0.47) | 3.10 | 0.39 | Yes |
| T1214 | AF-ClaSeq | PQQ-bound state | Apo state | 3.220 | 40/40 (100.00) | 1.03 | 1.22 | 40/40 (100.00) | 0.80 | 0.75 | Yes |
| MurJ | BioEmu | Inward-open (6NC7) | Outward-facing (6NC9) | 3.408 | 1313/9744 (13.47) | 2.46 | 4.05 | 2164/9744 (22.21) | 1.48 | 4.10 | Yes |
| MurJ | AlphaFlow | Inward-open (6NC7) | Outward-facing (6NC9) | 3.408 | 33/250 (13.20) | 2.89 | 0.58 | 0/250 (0.00) | 3.99 | 0.00 | No |
| MurJ | Cfold | Inward-open (6NC7) | Outward-facing (6NC9) | 3.408 | 0/104 (0.00) | 5.54 | 0.00 | 30/104 (28.85) | 3.23 | 2.97 | No |
| MurJ | SPEACH_AF | Inward-open (6NC7) | Outward-facing (6NC9) | 3.408 | 232/615 (37.72) | 2.89 | 1.32 | 83/615 (13.50) | 1.74 | 1.27 | Yes |
| MurJ | AlphaFold3 | Inward-open (6NC7) | Outward-facing (6NC9) | 3.408 | 45/50 (90.00) | 2.53 | 1.11 | 5/50 (10.00) | 1.27 | 1.30 | Yes |
| MurJ | AF_Cluster | Inward-open (6NC7) | Outward-facing (6NC9) | 3.408 | 0/567 (0.00) | 4.00 | 0.00 | 21/567 (3.70) | 2.22 | 0.97 | No |
| MurJ | AF-ClaSeq | Inward-open (6NC7) | Outward-facing (6NC9) | 3.408 | 3/40 (7.50) | 3.30 | 0.94 | 38/40 (95.00) | 2.21 | 1.25 | Yes |
| pfMATE | BioEmu | Inward-facing (6FHZ) | Outward-facing (6HFB) | 2.759 | 97/9812 (0.99) | 1.81 | 3.68 | 9158/9812 (93.33) | 0.88 | 3.57 | Yes |
| pfMATE | AlphaFlow | Inward-facing (6FHZ) | Outward-facing (6HFB) | 2.759 | 0/250 (0.00) | 5.00 | 0.00 | 250/250 (100.00) | 1.01 | 0.65 | No |
| pfMATE | Cfold | Inward-facing (6FHZ) | Outward-facing (6HFB) | 2.759 | 0/104 (0.00) | 4.25 | 0.00 | 0/104 (0.00) | 2.94 | 0.00 | No |
| pfMATE | SPEACH_AF | Inward-facing (6FHZ) | Outward-facing (6HFB) | 2.759 | 13/630 (2.06) | 2.23 | 1.66 | 602/630 (95.56) | 0.95 | 2.18 | Yes |
| pfMATE | AlphaFold3 | Inward-facing (6FHZ) | Outward-facing (6HFB) | 2.759 | 0/50 (0.00) | 5.73 | 0.00 | 50/50 (100.00) | 1.08 | 2.02 | No |
| pfMATE | AF_Cluster | Inward-facing (6FHZ) | Outward-facing (6HFB) | 2.759 | 1/1000 (0.10) | 2.68 | 1.32 | 276/1000 (27.60) | 1.01 | 0.51 | Yes |
| pfMATE | AF-ClaSeq | Inward-facing (6FHZ) | Outward-facing (6HFB) | 2.759 | 32/40 (80.00) | 1.86 | 1.33 | 40/40 (100.00) | 1.06 | 1.48 | Yes |
