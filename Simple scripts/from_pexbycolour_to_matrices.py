import numpy as np
import pandas as pd
import sys

kmers_per_color = {}
filename = sys.argv[1]
d_out = sys.argv[2]
s_out = sys.argv[3]

with open(filename, 'r') as f:
     for line in f:
        line = line.strip()
        if line.startswith(">"):
            color = line[1:].split("#")[0]
            kmers_per_color.setdefault(color, set())
        elif color and line:
            kmers = line.split(",")
            kmers_per_color[color].update(kmers)

kmers_per_color.pop("GRCh38", None)  # missing in the vcf

samples = list(kmers_per_color.keys())
n = len(samples)

sim_matrix = np.zeros((n, n), dtype=float)
dist_matrix = np.zeros((n, n), dtype=float)

for i, c1 in enumerate(samples):
    for j, c2 in enumerate(samples):

        K1 = kmers_per_color[c1]
        K2 = kmers_per_color[c2]

        intersection = len(K1 & K2)
        union = len(K1 | K2)

        perc_sim = intersection / union if union != 0 else 1.0

        sim_matrix[i, j] = perc_sim
        dist_matrix[i, j] = 1 - perc_sim   # equivalente a dist_matrix[i, j] = len(K1 ^ K2) / len(K1 | K2)

dist_df = pd.DataFrame(dist_matrix, index=samples, columns=samples)
sim_df = pd.DataFrame(sim_matrix, index=samples, columns=samples)

dist_df.to_csv(d_out, sep="\t", index=True, index_label="sample")
sim_df.to_csv(s_out, sep="\t", index=True, index_label="sample")