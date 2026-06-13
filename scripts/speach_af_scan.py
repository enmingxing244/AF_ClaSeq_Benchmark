#!/usr/bin/env python3
# Adapted from SPEACH_AF Jupyter notebook by Richard Stein (MIT License)
# Original: https://github.com/RSvan/SPEACH_AF
import sys
import os
import copy
import numpy as np
from Bio import SeqIO
from Bio.Seq import MutableSeq, Seq
import Bio.PDB as BP

a3m_filename = sys.argv[1]
pdb_filename = sys.argv[2]
output_dir = sys.argv[3]
output_base = sys.argv[4]
window = int(sys.argv[5]) if len(sys.argv) > 5 else 10
proximity = float(sys.argv[6]) if len(sys.argv) > 6 else 4

if not output_dir.endswith('/'):
    output_dir += '/'
os.makedirs(output_dir, exist_ok=True)

parser = BP.PDBParser()
data = parser.get_structure('mod', pdb_filename)
model = data.get_models()
models = list(model)
chains = list(models[0].get_chains())
residue = list(chains[0].get_residues())

positions = []
residue_list = []
nor = len(residue)
for m in range(nor):
    atoms = list(residue[m].get_atoms())
    noa = len(atoms)
    for n in range(noa):
        residue_list = np.append(residue_list, residue[m].get_full_id()[3][1])
        positions.append(atoms[n].get_vector().get_array())

nop = len(positions)
pdist = np.zeros([nop, nop])
for m in range(nop):
    temp = positions[m] - positions
    pdist[m, :] = np.sqrt(temp[:, 0]**2 + temp[:, 1]**2 + temp[:, 2]**2)

b_factor = []
for m in range(0, nor):
    if residue[m].has_id("CA"):
        CA = residue[m]["CA"]
        b_factor.append(CA.get_bfactor())
b_factor = np.array(b_factor)
mb = np.mean(b_factor)
test = np.where(b_factor > mb)[0]
nor = test[-1] - test[0]
start = test[0]
res_no, res_rem = divmod(nor, window)
res_use = []
max_res = start
f = open(output_dir + output_base + '.txt', 'w')
f.write('{} - {}\n'.format(test[0], test[-1]))
for p in range(0, res_no):
    res_to_use = []
    min_res = p * window + start
    max_res = p * window + start + window
    min_res_pos = np.where(residue_list[:] == min_res)[0][0]
    max_res_pos = np.where(residue_list[:] == max_res)[0][-1]
    for m in range(min_res_pos, max_res_pos):
        temp_dist = np.where(pdist[m, :] < proximity)[0]
        for n in range(len(temp_dist)):
            temp_res = int(residue_list[temp_dist[n]])
            if not (min_res - 4 <= temp_res <= max_res + 4):
                res_to_use.append(int(residue_list[m]))
                res_to_use.append(temp_res)
    res_to_use = np.unique(res_to_use).tolist()
    res_use.append(res_to_use)
    f.write('{:02} -- {}-{}: {}\n'.format(p + 1, min_res, max_res, res_to_use))
if res_rem > 0:
    res_to_use = []
    min_res = max_res + 1
    max_res = min_res + res_rem - 1
    min_res_pos = np.where(residue_list[:] == min_res)[0][0]
    max_res_pos = np.where(residue_list[:] == max_res)[0][-1]
    for m in range(min_res_pos, max_res_pos):
        temp_dist = np.where(pdist[m, :] < proximity)[0]
        for n in range(len(temp_dist)):
            temp_res = int(residue_list[temp_dist[n]])
            if not (min_res - 4 <= temp_res <= max_res + 4):
                res_to_use.append(int(residue_list[m]))
                res_to_use.append(temp_res)
    res_to_use = np.unique(res_to_use).tolist()
    res_use.append(res_to_use)
    f.write('{:02} -- {}-{}: {}\n'.format(res_no + 1, min_res, max_res, res_to_use))
f.close()

f = open(a3m_filename, 'r')
first = f.readline()
f.close()
hash_there = first[0] == '#'
records = list(SeqIO.parse(a3m_filename, "fasta"))

alidatac = copy.deepcopy(records)
lines = []
if hash_there:
    lines.append(first)
nos = len(alidatac)
los = len(alidatac[0].seq)
for m in range(nos):
    lines.append('>' + alidatac[m].description + '\n')
    lines.append(alidatac[m].seq.__str__() + '\n')
out = "".join(lines)
output_file = output_dir + output_base + '_{:02}.a3m'.format(0)
with open(output_file, "w") as tmp_upload:
    tmp_upload.writelines(out)

for p in range(0, len(res_use)):
    res_c = np.array(res_use[p])
    no_res = len(res_c)
    change_to = 'A' * no_res
    alidatac = copy.deepcopy(records)
    nos = len(alidatac)
    los = len(alidatac[0].seq)
    lines = []
    if hash_there:
        lines.append(first)

    for m in range(0, nos):
        temp = alidatac[m].seq.__str__()
        ltemp = len(temp)
        words = zip(temp[0:].upper(), temp[0:])
        isup = [int(i == j) for i, j in words]
        count = 0
        for n in range(0, ltemp):
            count = count + isup[n]
            if np.isin(count, res_c):
                inds = np.where(res_c == count)[0][0]
                if temp[n] != '-' and isup[n] == 1:
                    temp = temp[:n] + change_to[inds] + temp[n + 1:]
        alidatac[m].seq = Seq(temp)

        lines.append('>' + alidatac[m].description + '\n')
        lines.append(alidatac[m].seq.__str__() + '\n')

    out = "".join(lines)
    output_file = output_dir + output_base + '_{:02}.a3m'.format(p + 1)
    with open(output_file, "w") as tmp_upload:
        tmp_upload.writelines(out)

n_mutated = len(res_use)
print(f"Generated {n_mutated + 1} MSA files (1 unmodified + {n_mutated} mutated)")
