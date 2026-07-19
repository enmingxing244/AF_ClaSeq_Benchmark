# Quantitative conformational-state recovery benchmark

Recovery uses the case-specific cutoff `tau = min(5.0 Å, D12/2)`. Success rate is the percentage of all structures in the indicated evaluation ensemble with Cα RMSD at or below that state's cutoff. AF-ClaSeq uses the Pure State 1 ensemble for State 1 and the Pure State 2 ensemble for State 2; these targeted denominators are not pooled. Rama values are the mean whole-structure `|Rama-Z|` among the structures passing that state's cutoff. A Rama value of `0.00` means that no structure passed; an em dash means that a passing structure exists but its original PDB is unavailable.

## KAD_ECOLI

State 1: Ligand bound state; State 2: Apo open state.

| Method | Best S1 (Å) | S1 recovery n/N (%) | S1 mean \|Rama-Z\| | Best S2 (Å) | S2 recovery n/N (%) | S2 mean \|Rama-Z\| | Both recovered |
| --- | --- | --- | --- | --- | --- | --- | --- |
| BioEmu | 0.93 | 6767/9557 (70.81) | 4.90 | 1.92 | 240/9557 (2.51) | 4.98 | Yes |
| AlphaFlow | 0.77 | 250/250 (100.00) | 1.50 | 5.10 | 0/250 (0.00) | 0.00 | No |
| Cfold | 5.23 | 0/104 (0.00) | 0.00 | 1.04 | 104/104 (100.00) | 1.35 | No |
| SPEACH_AF | 0.75 | 195/315 (61.90) | 0.59 | 2.26 | 35/315 (11.11) | 0.48 | Yes |
| AlphaFold3 | 0.79 | 50/50 (100.00) | 0.31 | 6.72 | 0/50 (0.00) | 0.00 | No |
| AF_Cluster | 1.94 | 20/458 (4.37) | 0.50 | 1.50 | 253/458 (55.24) | 0.73 | Yes |
| AF-ClaSeq | 1.65 | 40/40 (100.00) | 0.75 | 1.88 | 40/40 (100.00) | 1.40 | Yes |


## ABL1

State 1: Inactive state; State 2: Active state.

| Method | Best S1 (Å) | S1 recovery n/N (%) | S1 mean \|Rama-Z\| | Best S2 (Å) | S2 recovery n/N (%) | S2 mean \|Rama-Z\| | Both recovered |
| --- | --- | --- | --- | --- | --- | --- | --- |
| BioEmu | 5.26 | 0/9151 (0.00) | 0.00 | 1.78 | 8291/9151 (90.60) | 4.60 | No |
| AlphaFlow | 6.17 | 0/250 (0.00) | 0.00 | 1.96 | 247/250 (98.80) | 0.84 | No |
| Cfold | 10.86 | 0/104 (0.00) | 0.00 | 2.65 | 92/104 (88.46) | 2.25 | No |
| SPEACH_AF | 6.63 | 0/375 (0.00) | 0.00 | 2.29 | 273/375 (72.80) | 0.57 | No |
| AlphaFold3 | 17.23 | 0/50 (0.00) | 0.00 | 2.30 | 50/50 (100.00) | 0.74 | No |
| AF_Cluster | 5.08 | 0/291 (0.00) | 0.00 | 2.59 | 23/291 (7.90) | 0.96 | No |
| AF-ClaSeq | 3.66 | 40/40 (100.00) | 0.38 | 2.42 | 40/40 (100.00) | 0.38 | Yes |


## GLP1R

State 1: Inactive state; State 2: Active state.

| Method | Best S1 (Å) | S1 recovery n/N (%) | S1 mean \|Rama-Z\| | Best S2 (Å) | S2 recovery n/N (%) | S2 mean \|Rama-Z\| | Both recovered |
| --- | --- | --- | --- | --- | --- | --- | --- |
| BioEmu | 2.77 | 50/9389 (0.53) | 3.58 | 1.30 | 6664/9389 (70.98) | 3.51 | Yes |
| AlphaFlow | 3.32 | 40/250 (16.00) | 2.21 | 2.01 | 38/250 (15.20) | 1.93 | Yes |
| Cfold | 4.36 | 0/104 (0.00) | 0.00 | 1.78 | 32/104 (30.77) | 3.65 | No |
| SPEACH_AF | 3.15 | 13/540 (2.41) | 0.27 | 1.29 | 384/540 (71.11) | 0.72 | Yes |
| AlphaFold3 | 3.49 | 6/50 (12.00) | 2.05 | 1.44 | 40/50 (80.00) | 2.48 | Yes |
| AF_Cluster | 3.79 | 1/219 (0.46) | 3.60 | 4.65 | 0/219 (0.00) | 0.00 | No |
| AF-ClaSeq | 3.62 | 34/40 (85.00) | 0.19 | 1.76 | 40/40 (100.00) | 0.50 | Yes |


## KaiB

State 1: Ground state; State 2: Fold-switch state.

| Method | Best S1 (Å) | S1 recovery n/N (%) | S1 mean \|Rama-Z\| | Best S2 (Å) | S2 recovery n/N (%) | S2 mean \|Rama-Z\| | Both recovered |
| --- | --- | --- | --- | --- | --- | --- | --- |
| BioEmu | 7.11 | 0/9837 (0.00) | 0.00 | 1.88 | 9637/9837 (97.97) | 4.68 | No |
| AlphaFlow | 7.50 | 0/250 (0.00) | 0.00 | 2.01 | 249/250 (99.60) | 2.85 | No |
| Cfold | 7.84 | 0/104 (0.00) | 0.00 | 1.77 | 104/104 (100.00) | 2.54 | No |
| SPEACH_AF | 7.30 | 0/135 (0.00) | 0.00 | 2.21 | 84/135 (62.22) | 1.40 | No |
| AlphaFold3 | 8.07 | 0/50 (0.00) | 0.00 | 2.24 | 50/50 (100.00) | 0.40 | No |
| AF_Cluster | 1.52 | 41/255 (16.08) | 3.21 | 1.70 | 105/255 (41.18) | 2.14 | Yes |
| AF-ClaSeq | 1.52 | 40/40 (100.00) | 0.73 | 2.11 | 40/40 (100.00) | 0.54 | Yes |


## GB98

State 1: 3α conformation; State 2: 4β1α conformation.

| Method | Best S1 (Å) | S1 recovery n/N (%) | S1 mean \|Rama-Z\| | Best S2 (Å) | S2 recovery n/N (%) | S2 mean \|Rama-Z\| | Both recovered |
| --- | --- | --- | --- | --- | --- | --- | --- |
| BioEmu | 4.75 | 0/7977 (0.00) | 0.00 | 2.97 | 11/7977 (0.14) | 4.80 | No |
| AlphaFlow | 1.40 | 48/250 (19.20) | 3.76 | 1.45 | 29/250 (11.60) | 2.98 | Yes |
| Cfold | 1.70 | 5/104 (4.81) | 5.51 | 2.71 | 30/104 (28.85) | 4.84 | Yes |
| SPEACH_AF | 1.31 | 29/90 (32.22) | 1.33 | 1.57 | 8/90 (8.89) | 0.85 | Yes |
| AlphaFold3 | 8.93 | 0/50 (0.00) | 0.00 | 1.51 | 50/50 (100.00) | 1.77 | No |
| AF_Cluster | 1.49 | 3/7 (42.86) | 2.04 | 2.90 | 2/7 (28.57) | 2.86 | Yes |
| AF-ClaSeq | 1.55 | 85/85 (100.00) | 0.97 | 1.56 | 85/85 (100.00) | 0.54 | Yes |


## AtaR

State 1: Neutralizing; State 2: Non-neutralizing state.

| Method | Best S1 (Å) | S1 recovery n/N (%) | S1 mean \|Rama-Z\| | Best S2 (Å) | S2 recovery n/N (%) | S2 mean \|Rama-Z\| | Both recovered |
| --- | --- | --- | --- | --- | --- | --- | --- |
| BioEmu | 1.43 | 98/9469 (1.03) | 3.79 | 0.81 | 25/9469 (0.26) | 3.95 | Yes |
| AlphaFlow | 1.31 | 32/250 (12.80) | 0.48 | 3.59 | 0/250 (0.00) | 0.00 | No |
| Cfold | 10.81 | 0/104 (0.00) | 0.00 | 9.51 | 0/104 (0.00) | 0.00 | No |
| SPEACH_AF | 2.17 | 1/120 (0.83) | 1.30 | 1.11 | 9/120 (7.50) | 2.08 | Yes |
| AlphaFold3 | 2.10 | 3/50 (6.00) | 0.85 | 1.13 | 3/50 (6.00) | 1.93 | Yes |
| AF_Cluster | 2.62 | 0/296 (0.00) | 0.00 | 0.83 | 41/296 (13.85) | 0.95 | No |
| AF-ClaSeq | 2.16 | 1/40 (2.50) | 0.16 | 0.67 | 38/40 (95.00) | 2.50 | Yes |


## HRAS

State 1: Active state; State 2: Inactive state.

| Method | Best S1 (Å) | S1 recovery n/N (%) | S1 mean \|Rama-Z\| | Best S2 (Å) | S2 recovery n/N (%) | S2 mean \|Rama-Z\| | Both recovered |
| --- | --- | --- | --- | --- | --- | --- | --- |
| BioEmu | 0.84 | 813/9784 (8.31) | 4.59 | 1.28 | 2/9784 (0.02) | 4.21 | Yes |
| AlphaFlow | 0.92 | 238/250 (95.20) | 0.37 | 2.63 | 0/250 (0.00) | 0.00 | No |
| Cfold | 1.66 | 55/104 (52.88) | 1.66 | 2.13 | 0/104 (0.00) | 0.00 | No |
| SPEACH_AF | 1.01 | 99/240 (41.25) | 0.88 | 2.19 | 0/240 (0.00) | 0.00 | No |
| AlphaFold3 | 1.95 | 2/50 (4.00) | 0.97 | 3.33 | 0/50 (0.00) | 0.00 | No |
| AF_Cluster | 1.17 | 25/1000 (2.50) | 0.43 | 1.71 | 1/1000 (0.10) | 0.42 | Yes |
| AF-ClaSeq | 1.27 | 39/40 (97.50) | 0.89 | 1.72 | 19/40 (47.50) | 0.18 | Yes |


## PPAC

State 1: Closed state; State 2: Open state.

| Method | Best S1 (Å) | S1 recovery n/N (%) | S1 mean \|Rama-Z\| | Best S2 (Å) | S2 recovery n/N (%) | S2 mean \|Rama-Z\| | Both recovered |
| --- | --- | --- | --- | --- | --- | --- | --- |
| BioEmu | 0.51 | 7909/9808 (80.64) | 3.13 | 1.54 | 544/9808 (5.55) | 3.52 | Yes |
| AlphaFlow | 0.51 | 250/250 (100.00) | 1.02 | 7.85 | 0/250 (0.00) | 0.00 | No |
| Cfold | 1.46 | 104/104 (100.00) | 2.03 | 7.53 | 0/104 (0.00) | 0.00 | No |
| SPEACH_AF | 0.52 | 331/420 (78.81) | 0.30 | 2.76 | 27/420 (6.43) | 0.24 | Yes |
| AlphaFold3 | 0.70 | 2/50 (4.00) | 0.24 | 1.40 | 48/50 (96.00) | 0.24 | Yes |
| AF_Cluster | 2.17 | 99/331 (29.91) | 1.18 | 2.24 | 1/331 (0.30) | 0.17 | Yes |
| AF-ClaSeq | 1.10 | 40/40 (100.00) | 0.13 | 1.22 | 36/40 (90.00) | 0.17 | Yes |


## CALM_BOVIN

State 1: Bound State; State 2: Apo State.

| Method | Best S1 (Å) | S1 recovery n/N (%) | S1 mean \|Rama-Z\| | Best S2 (Å) | S2 recovery n/N (%) | S2 mean \|Rama-Z\| | Both recovered |
| --- | --- | --- | --- | --- | --- | --- | --- |
| BioEmu | 3.93 | 221/9770 (2.26) | 3.69 | 3.97 | 322/9770 (3.30) | 3.45 | Yes |
| AlphaFlow | 4.41 | 7/250 (2.80) | 3.14 | 5.00 | 1/250 (0.40) | 2.32 | Yes |
| Cfold | 6.59 | 0/104 (0.00) | 0.00 | 13.87 | 0/104 (0.00) | 0.00 | No |
| SPEACH_AF | 4.93 | 1/210 (0.48) | 0.49 | 4.42 | 28/210 (13.33) | 1.41 | Yes |
| AlphaFold3 | 3.87 | 7/50 (14.00) | 0.89 | 3.98 | 35/50 (70.00) | 0.20 | Yes |
| AF_Cluster | 4.16 | 22/1000 (2.20) | 1.62 | 4.09 | 26/1000 (2.60) | 0.74 | Yes |
| AF-ClaSeq | 3.88 | 40/40 (100.00) | 0.94 | 4.11 | 40/40 (100.00) | 1.67 | Yes |


## RfaH

State 1: α-helical hairpin state; State 2: β-barrel state.

| Method | Best S1 (Å) | S1 recovery n/N (%) | S1 mean \|Rama-Z\| | Best S2 (Å) | S2 recovery n/N (%) | S2 mean \|Rama-Z\| | Both recovered |
| --- | --- | --- | --- | --- | --- | --- | --- |
| BioEmu | 2.86 | 828/6130 (13.51) | 3.46 | 1.09 | 803/6130 (13.10) | 3.36 | Yes |
| AlphaFlow | 2.68 | 30/250 (12.00) | 4.31 | 1.08 | 59/250 (23.60) | 4.03 | Yes |
| Cfold | 5.90 | 0/104 (0.00) | 0.00 | 1.13 | 104/104 (100.00) | 3.60 | No |
| SPEACH_AF | 1.76 | 71/225 (31.56) | 2.18 | 1.11 | 108/225 (48.00) | 3.02 | Yes |
| AlphaFold3 | 2.09 | 24/50 (48.00) | 0.54 | 1.29 | 24/50 (48.00) | 0.13 | Yes |
| AF_Cluster | 1.72 | 36/185 (19.46) | 2.51 | 1.43 | 21/185 (11.35) | 2.80 | Yes |
| AF-ClaSeq | 1.81 | 40/40 (100.00) | 1.28 | 1.41 | 40/40 (100.00) | 1.25 | Yes |


## XCL1

State 1: Dimeric state; State 2: Monomeric state.

| Method | Best S1 (Å) | S1 recovery n/N (%) | S1 mean \|Rama-Z\| | Best S2 (Å) | S2 recovery n/N (%) | S2 mean \|Rama-Z\| | Both recovered |
| --- | --- | --- | --- | --- | --- | --- | --- |
| BioEmu | 4.74 | 0/9141 (0.00) | 0.00 | 0.91 | 8454/9141 (92.48) | 4.38 | No |
| AlphaFlow | 7.18 | 0/250 (0.00) | 0.00 | 0.74 | 250/250 (100.00) | 1.42 | No |
| Cfold | 7.31 | 0/104 (0.00) | 0.00 | 1.04 | 104/104 (100.00) | 3.04 | No |
| SPEACH_AF | 6.08 | 0/90 (0.00) | 0.00 | 1.17 | 48/90 (53.33) | 2.90 | No |
| AlphaFold3 | 7.82 | 0/50 (0.00) | 0.00 | 1.11 | 50/50 (100.00) | 0.71 | No |
| AF_Cluster | 2.32 | 198/993 (19.94) | 3.22 | 1.00 | 628/993 (63.24) | 0.92 | Yes |
| AF-ClaSeq | 1.19 | 39/40 (97.50) | 0.59 | 1.07 | 40/40 (100.00) | 0.49 | Yes |


## T1214

State 1: PQQ-bound state; State 2: Apo state.

| Method | Best S1 (Å) | S1 recovery n/N (%) | S1 mean \|Rama-Z\| | Best S2 (Å) | S2 recovery n/N (%) | S2 mean \|Rama-Z\| | Both recovered |
| --- | --- | --- | --- | --- | --- | --- | --- |
| BioEmu | 2.26 | 2627/7335 (35.81) | 1.08 | 1.20 | 1891/7335 (25.78) | 1.41 | Yes |
| AlphaFlow | 0.90 | 177/250 (70.80) | 0.22 | 2.50 | 36/250 (14.40) | 0.26 | Yes |
| Cfold | 2.06 | 76/92 (82.61) | 1.70 | 2.66 | 2/92 (2.17) | 3.33 | Yes |
| SPEACH_AF | 1.55 | 479/682 (70.23) | 1.36 | 2.17 | 56/682 (8.21) | 1.40 | Yes |
| AlphaFold3 | 2.21 | 32/50 (64.00) | 1.77 | 2.65 | 4/50 (8.00) | 1.84 | Yes |
| AF_Cluster | 2.33 | 11/215 (5.12) | 1.14 | 3.10 | 1/215 (0.47) | 0.39 | Yes |
| AF-ClaSeq | 1.03 | 40/40 (100.00) | 1.22 | 0.80 | 40/40 (100.00) | 0.75 | Yes |


## MurJ

State 1: Inward-open (6NC7); State 2: Outward-facing (6NC9).

| Method | Best S1 (Å) | S1 recovery n/N (%) | S1 mean \|Rama-Z\| | Best S2 (Å) | S2 recovery n/N (%) | S2 mean \|Rama-Z\| | Both recovered |
| --- | --- | --- | --- | --- | --- | --- | --- |
| BioEmu | 2.46 | 1313/9744 (13.47) | 4.05 | 1.48 | 2164/9744 (22.21) | 4.10 | Yes |
| AlphaFlow | 2.89 | 33/250 (13.20) | 0.58 | 3.99 | 0/250 (0.00) | 0.00 | No |
| Cfold | 5.54 | 0/104 (0.00) | 0.00 | 3.23 | 30/104 (28.85) | 2.97 | No |
| SPEACH_AF | 2.89 | 232/615 (37.72) | 1.32 | 1.74 | 83/615 (13.50) | 1.27 | Yes |
| AlphaFold3 | 2.53 | 45/50 (90.00) | 1.11 | 1.27 | 5/50 (10.00) | 1.30 | Yes |
| AF_Cluster | 4.00 | 0/567 (0.00) | 0.00 | 2.22 | 21/567 (3.70) | 0.97 | No |
| AF-ClaSeq | 3.30 | 3/40 (7.50) | 0.94 | 2.21 | 38/40 (95.00) | 1.25 | Yes |


## pfMATE

State 1: Inward-facing (6FHZ); State 2: Outward-facing (6HFB).

| Method | Best S1 (Å) | S1 recovery n/N (%) | S1 mean \|Rama-Z\| | Best S2 (Å) | S2 recovery n/N (%) | S2 mean \|Rama-Z\| | Both recovered |
| --- | --- | --- | --- | --- | --- | --- | --- |
| BioEmu | 1.81 | 97/9812 (0.99) | 3.68 | 0.88 | 9158/9812 (93.33) | 3.57 | Yes |
| AlphaFlow | 5.00 | 0/250 (0.00) | 0.00 | 1.01 | 250/250 (100.00) | 0.65 | No |
| Cfold | 4.25 | 0/104 (0.00) | 0.00 | 2.94 | 0/104 (0.00) | 0.00 | No |
| SPEACH_AF | 2.23 | 13/630 (2.06) | 1.66 | 0.95 | 602/630 (95.56) | 2.18 | Yes |
| AlphaFold3 | 5.73 | 0/50 (0.00) | 0.00 | 1.08 | 50/50 (100.00) | 2.02 | No |
| AF_Cluster | 2.68 | 1/1000 (0.10) | 1.32 | 1.01 | 276/1000 (27.60) | 0.51 | Yes |
| AF-ClaSeq | 1.86 | 32/40 (80.00) | 1.33 | 1.06 | 40/40 (100.00) | 1.48 | Yes |
