### Written by Valeria Anorve-Garibay
# Null distribution of U20 and archaic-tract frequency under neutrality (SI 8.2)
# One msprime replicate of a 20 Mb region under the extended Medina-Munoz et al. model for Mexicans with archaic introgression
# (MX_demographic_model_with_archaic_intro.yaml: 2% Neanderthal pulse into OOA, 2% Denisovan pulse into CHB)
# Samples: 100 diploid MXL, 100 diploid YRI and 1 diploid Neanderthal (sampled at the time of the Neanderthal pulse)
# Per non-overlapping 40 kb window:
# tract frequency: number of MXL haplotypes with a true Neanderthal tract overlapping the window over all MXL haplotypes
# U20: number of derived alleles at < 1% in YRI, > 20% in MXL and homozygous in the Neanderthal, U_AFR,MX,NEA(1%, 20%, 100%)
# usage: python 01.SimulateNull.py <replicate index> <output dir>
# output: rep{index}.csv

import sys
import math
from collections import defaultdict
import numpy as np
import pandas as pd
import demes
import msprime

# paths
DEMOGRAPHIC_MODEL = "MX_demographic_model_with_archaic_intro.yaml"

WINDOW_SIZE = 40_000
SEQUENCE_LENGTH = 20_000_000
RECOMBINATION_RATE = 1e-8
MUTATION_RATE = 1.2e-8
N_MXL = 100
N_AFR = 100
NEA_PULSE_TIME = 2069


# true introgressed tracts from the migration table and the tree sequence
# function by Mayra Banuelos, David Peede and Jazeps Medina Tretmanis
def IntrogressedTracts(ts, target_populations, intro_populations, introgression_times):
    ret = []
    migration_table = ts.dump_tables().migrations
    migration_nodes = migration_table.node
    migration_destinations = migration_table.dest
    migration_times = migration_table.time
    migration_left = migration_table.left
    migration_right = migration_table.right

    tar_haplotype = []
    for pop in target_populations:
        tar_haplotype.extend(ts.get_samples(pop))
    tar_haplotype = sorted(tar_haplotype)

    # migrations into the introgressing population at the introgression time
    introgression_mask = np.isin(migration_destinations, intro_populations)
    within_time_mask = np.isin(migration_times[introgression_mask], introgression_times)
    intro_nodes = migration_nodes[introgression_mask][within_time_mask]
    intro_left = migration_left[introgression_mask][within_time_mask]
    intro_right = migration_right[introgression_mask][within_time_mask]

    for tree in ts.trees(tracked_samples=tar_haplotype):
        # target haplotypes below a migrating node whose interval overlaps this tree
        tree_intro = set()
        tar_set = set(tar_haplotype)
        for idx, node in enumerate(intro_nodes):
            if tree.interval[0] <= intro_right[idx] and intro_left[idx] <= tree.interval[1]:
                leaves = set(tree.get_leaves(node))
                if tree.num_tracked_samples(node) > 0:
                    to_remove = []
                    for target in tar_set:
                        if target in leaves:
                            tree_intro.add(target)
                            to_remove.append(target)
                    for x in to_remove:
                        tar_set.remove(x)
        sample_intro_dict = {sample: int(sample in tree_intro) for sample in tar_haplotype}
        ret.append((tree.interval.left, tree.interval.right, sample_intro_dict))
    return ret


# one row per haplotype tract, contiguous introgressed trees merged
def get_archaic_tracts_da(intro_tracts):
    intro_tracts_by_haplotype = defaultdict(list)
    for left, right, sample_dict in intro_tracts:
        for node, val in sample_dict.items():
            if val == 1:
                intro_tracts_by_haplotype[int(node)].append((left, right))

    def merge_intervals(intervals):
        merged = []
        cur_start, cur_end = intervals[0]
        for left, right in intervals[1:]:
            if left == cur_end:
                cur_end = right
            else:
                merged.append((cur_start, cur_end))
                cur_start, cur_end = left, right
        merged.append((cur_start, cur_end))
        return merged

    rows = [
        {"node": node, "start": start, "end": end, "length": end - start}
        for node, intervals in intro_tracts_by_haplotype.items()
        for start, end in merge_intervals(intervals)
    ]
    return pd.DataFrame(rows, columns=["node", "start", "end", "length"])


# windows are [0, 40000], [40001, 80000], ...
def window_bounds(sequence_length, window_size):
    n_windows = math.ceil(sequence_length / window_size)
    starts = [0 if i == 0 else i * window_size + 1 for i in range(n_windows)]
    ends = [min((i + 1) * window_size, sequence_length) for i in range(n_windows)]
    return starts, ends


# haplotypes with a tract overlapping each window by at least 1 bp
def get_tract_freq_by_window(tracts_da, sequence_length, window_size, n_haplotypes):
    starts = tracts_da["start"].to_numpy()
    ends = tracts_da["end"].to_numpy()
    nodes = tracts_da["node"].to_numpy()
    rows = []
    for window_start, window_end in zip(*window_bounds(sequence_length, window_size)):
        mask = (ends > window_start) & (starts <= window_end)
        carriers = np.unique(nodes[mask]).size
        rows.append({"window_start": window_start, "window_end": window_end,
                     "n_carriers": carriers, "freq": carriers / n_haplotypes})
    return pd.DataFrame(rows)


# U20 per window
def compute_U20(ts, target_samples, afr_samples, nea_samples, afr_cutoff, target_cutoff, window_size):
    n_windows = math.ceil(ts.sequence_length / window_size)
    U20 = np.zeros(n_windows, dtype=int)
    all_sample_ids = ts.samples()
    target_mask = np.isin(all_sample_ids, target_samples)
    afr_mask = np.isin(all_sample_ids, afr_samples)
    nea_mask = np.isin(all_sample_ids, nea_samples)

    for var in ts.variants():
        gt = var.genotypes
        w = gt[afr_mask].sum() / afr_mask.sum()
        x = gt[target_mask].sum() / target_mask.sum()
        z = gt[nea_mask].sum() / nea_mask.sum()
        if w < afr_cutoff and x > target_cutoff and z == 1:
            position = var.site.position
            window = 0 if position <= window_size else int((position - 1) // window_size)
            if window < n_windows:
                U20[window] += 1

    starts, ends = window_bounds(ts.sequence_length, window_size)
    return pd.DataFrame({"window_start": starts, "window_end": ends, "U20": U20})


def main():
    rep_idx = int(sys.argv[1])
    output_dir = sys.argv[2]
    seed = rep_idx + 1

    demography = msprime.Demography.from_demes(demes.load(DEMOGRAPHIC_MODEL))
    samples = [
        msprime.SampleSet(N_MXL, population="MXL", ploidy=2),
        msprime.SampleSet(N_AFR, population="YRI", ploidy=2),
        msprime.SampleSet(1, population="NEA", time=NEA_PULSE_TIME, ploidy=2),
    ]

    ts = msprime.sim_ancestry(samples=samples, demography=demography, ploidy=2, sequence_length=SEQUENCE_LENGTH,
                              recombination_rate=RECOMBINATION_RATE, record_migrations=True,
                              record_provenance=False, random_seed=seed)
    ts = msprime.sim_mutations(ts, rate=MUTATION_RATE, random_seed=seed)

    pop_id = {pop.metadata["name"]: pop.id for pop in ts.populations()}

    # Neanderthal tracts in MXL
    intro_tracts = IntrogressedTracts(ts, [pop_id["MXL"]], [pop_id["NEA"]], [NEA_PULSE_TIME])
    tracts_da = get_archaic_tracts_da(intro_tracts)
    window_freq = get_tract_freq_by_window(tracts_da, SEQUENCE_LENGTH, WINDOW_SIZE, N_MXL * 2)

    window_U20 = compute_U20(ts,
                             target_samples=ts.samples(population=pop_id["MXL"]),
                             afr_samples=ts.samples(population=pop_id["YRI"]),
                             nea_samples=ts.samples(population=pop_id["NEA"]),
                             afr_cutoff=0.01, target_cutoff=0.20, window_size=WINDOW_SIZE)

    combined = window_freq.merge(window_U20, on=["window_start", "window_end"], how="inner")
    combined["replicate"] = rep_idx
    combined.to_csv(f"{output_dir}/rep{rep_idx}.csv", index=False)
    print(f"replicate {rep_idx}: mean tract freq = {combined['freq'].mean():.4f}, mean U20 = {combined['U20'].mean():.4f}")


if __name__ == "__main__":
    main()
