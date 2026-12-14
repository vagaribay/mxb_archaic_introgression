"""Standalone reference for MXB ancestry-pair statistics on merged MSPs."""

from collections import Counter, defaultdict
from itertools import combinations_with_replacement
from pathlib import Path
from random import Random
from statistics import mean, pstdev


ANCESTRIES = ("AFR", "EUR", "AMR")  # LAI codes 0, 1, 2
PAIRS = tuple(combinations_with_replacement(range(len(ANCESTRIES)), 2))


def ancestry_heterozygosity(
    msp_dir, sample_map, *, chromosomes=range(1, 23), n_reps=100, n_pairs=10_000,
    seed=None, plot_path=None,
):
    """Return aggregate ancestry-pair statistics, keyed by population label.

    Each merged MSP has three coordinate columns, followed by SAMPLE_1 and
    SAMPLE_2 columns with LAI:ARC calls. The headerless map supplies two columns
    (sample, population); samples not in it are ignored. Each diploid window
    counts once regardless of length. A pair is heterozygous when its two LAI
    codes differ, and introgressed when either haplotype has ARC > 0.

    The null samples two independent haplotypes from the pooled ancestry
    frequencies of each population and simulates introgression conditional on
    ancestry. A pair absent from a replicate contributes zero to that
    replicate's within-pair introgression proportion, as in TRACTINATOR.
    """
    if n_reps < 1 or n_pairs < 1:
        raise ValueError("n_reps and n_pairs must be positive")

    with Path(sample_map).open() as handle:
        mapping = dict(line.split() for line in handle if line.strip())

    observed = defaultdict(Counter)
    introgressed = defaultdict(Counter)
    ancestry_counts = defaultdict(Counter)
    ancestry_intro = defaultdict(Counter)
    for chrom in chromosomes:
        path = Path(msp_dir) / f"chr{chrom}_merged.msp"
        with path.open() as handle:
            header = handle.readline().split()
            if header[:3] != ["#chrom", "spos", "epos"]:
                raise ValueError(f"{path}: expected a merged MSP header")
            samples = defaultdict(dict)
            for index, label in enumerate(header[3:], start=3):
                sample, _, hap = label.rpartition("_")
                if sample in mapping:
                    if hap not in {"1", "2"} or hap in samples[sample]:
                        raise ValueError(f"{path}: invalid or duplicate haplotype {label}")
                    samples[sample][hap] = index
            if any(len(columns) != 2 for columns in samples.values()):
                raise ValueError(f"{path}: each mapped sample needs both haplotypes")
            columns = [(mapping[s], h["1"], h["2"]) for s, h in samples.items()]

            for lineno, line in enumerate(handle, start=2):
                fields = line.split()
                if not fields:
                    continue
                if len(fields) != len(header):
                    raise ValueError(f"{path}:{lineno}: wrong number of columns")
                for pop, i, j in columns:
                    a, arc_a = map(int, fields[i].split(":"))
                    b, arc_b = map(int, fields[j].split(":"))
                    pair = (a, b) if a <= b else (b, a)
                    if pair not in PAIRS:
                        raise ValueError(f"{path}:{lineno}: expected LAI codes 0, 1, or 2")
                    observed[pop][pair] += 1
                    introgressed[pop][pair] += int(arc_a > 0 or arc_b > 0)
                    ancestry_counts[pop].update((a, b))
                    ancestry_intro[pop][a] += int(arc_a > 0)
                    ancestry_intro[pop][b] += int(arc_b > 0)

    if not observed:
        raise ValueError("No windows found for samples in the population map")

    rng = Random(seed)
    results = {}
    codes = range(len(ANCESTRIES))
    for pop, counts in observed.items():
        total = sum(counts.values())
        frequencies = [ancestry_counts[pop][a] / (2 * total) for a in codes]
        rates = [
            ancestry_intro[pop][a] / ancestry_counts[pop][a] if ancestry_counts[pop][a] else 0.0
            for a in codes
        ]
        sim_pairs = {pair: [] for pair in PAIRS}
        sim_intro = {pair: [] for pair in PAIRS}
        sim_het = []
        for _ in range(n_reps):
            pair_counts, intro_counts = Counter(), Counter()
            for _ in range(n_pairs):
                a = rng.choices(codes, weights=frequencies)[0]
                b = rng.choices(codes, weights=frequencies)[0]
                pair = (a, b) if a <= b else (b, a)
                pair_counts[pair] += 1
                intro_a = rng.random() < rates[a]
                intro_b = rng.random() < rates[b]
                intro_counts[pair] += int(intro_a or intro_b)
            for pair in PAIRS:
                sim_pairs[pair].append(pair_counts[pair] / n_pairs)
                sim_intro[pair].append(
                    intro_counts[pair] / pair_counts[pair] if pair_counts[pair] else 0.0
                )
            sim_het.append(sum(pair_counts[a, b] for a, b in PAIRS if a != b) / n_pairs)

        results[pop] = {
            "ancestry_frequencies": dict(zip(ANCESTRIES, frequencies)),
            "introgression_by_ancestry": dict(zip(ANCESTRIES, rates)),
            "observed_pairs": {pair: counts[pair] for pair in PAIRS},
            "pair_intro_counts": {pair: introgressed[pop][pair] for pair in PAIRS},
            "observed_pair_proportions": {pair: counts[pair] / total for pair in PAIRS},
            "observed_intro_proportions": {
                pair: introgressed[pop][pair] / counts[pair] if counts[pair] else 0.0
                for pair in PAIRS
            },
            "random_pair_prop_mean": {pair: mean(sim_pairs[pair]) for pair in PAIRS},
            "random_pair_prop_std": {pair: pstdev(sim_pairs[pair]) for pair in PAIRS},
            "random_intro_prop_mean": {pair: mean(sim_intro[pair]) for pair in PAIRS},
            "random_intro_prop_std": {pair: pstdev(sim_intro[pair]) for pair in PAIRS},
            "observed_heterozygosity": sum(counts[a, b] for a, b in PAIRS if a != b) / total,
            "random_heterozygosity_mean": mean(sim_het),
            "random_heterozygosity_std": pstdev(sim_het),
        }

    if plot_path is not None:
        _plot_pair_comparison(results, plot_path)
    return results


def _plot_pair_comparison(results, plot_path):
    """Compare observed and simulated pairs; annotate observed % introgressed."""
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(len(results), 1, figsize=(9, 4 * len(results)), squeeze=False)
    x = range(len(PAIRS))
    for ax, (pop, data) in zip(axes[:, 0], results.items()):
        observed = [data["observed_pair_proportions"][pair] for pair in PAIRS]
        expected = [data["random_pair_prop_mean"][pair] for pair in PAIRS]
        errors = [data["random_pair_prop_std"][pair] for pair in PAIRS]
        bars = ax.bar([i - 0.2 for i in x], observed, width=0.4, label="Observed")
        ax.bar([i + 0.2 for i in x], expected, width=0.4, yerr=errors, capsize=3,
               label="Simulated")
        ax.bar_label(bars, [f"{data['observed_intro_proportions'][p]:.1%}" for p in PAIRS],
                     padding=3)
        ax.set_xticks(list(x), [f"{ANCESTRIES[a]}/{ANCESTRIES[b]}" for a, b in PAIRS])
        ax.set(title=pop, ylabel="Pair proportion", ylim=(0, 1.12))
        ax.legend(title="Labels: % introgressed")
    fig.tight_layout()
    fig.savefig(plot_path, dpi=300)
    plt.close(fig)
