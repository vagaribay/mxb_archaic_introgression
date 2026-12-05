### Written by Valeria Anorve-Garibay
# Diploid continental ancestry backgrounds and archaic ancestry within them, from the JA-Net joint calls (main text, Fig. 2b-c, SI 7.3, Supp. Fig. 14, Supp. Table 1)
# Reads the summary pickles: plot_data.pkl (all MXB) and ns_plot_data.pkl (northern and southern Mexico)
# Each pickle holds, per group of individuals:
# observed_pairs: number of windows per diploid ancestry background
# pair_intro_counts: number of those windows with at least one introgressed haplotype
# anc_counts and intro_counts_by_anc: haploid windows per ancestry and how many are introgressed
# random_pair_prop_mean/std and random_intro_prop_mean/std: null model from 100 simulation replicates
# Z-scores are (observed - simulated mean) / simulated sd, with two-tailed p-values from the standard normal

import pickle
from math import erfc, sqrt
import pandas as pd

# paths
JANET = "/Users/valeriaanorve-garibay/desktop/projects/mxb-archaic-introgression/output/janet_output"
OUT = "/Users/valeriaanorve-garibay/desktop/projects/mxb-archaic-introgression/output/ancestry_heterozygosity"

ANC = ["AFR", "EUR", "AMR"]
pd.set_option("display.width", 250)
pd.set_option("display.max_columns", 20)


def two_tailed_p(z):
    return erfc(abs(z) / sqrt(2))


def ancestry_pairs(group, m):
    total = sum(m["observed_pairs"].values())
    rows = []
    for (a, b), n in m["observed_pairs"].items():
        prop_cont = n / total
        mean_cont = m["random_pair_prop_mean"][(a, b)]
        sd_cont = m["random_pair_prop_std"][(a, b)]
        z_cont = (prop_cont - mean_cont) / sd_cont
        n_intro = m["pair_intro_counts"][(a, b)]
        obs_intro = n_intro / n
        mean_arc = m["random_intro_prop_mean"][(a, b)]
        sd_arc = m["random_intro_prop_std"][(a, b)]
        z_arc = (obs_intro - mean_arc) / sd_arc
        rows.append({
            "group": group, "anc1_label": ANC[a], "anc2_label": ANC[b],
            "n_windows": n, "prop_cont": prop_cont, "mean_cont": mean_cont, "sd_cont": sd_cont,
            "z_cont": z_cont, "p_cont": two_tailed_p(z_cont),
            "n_intro": n_intro, "obs_intro_by_pair": obs_intro, "mean_arc": mean_arc, "sd_arc": sd_arc,
            "z_arc": z_arc, "p_arc": two_tailed_p(z_arc)
        })
    return rows


def introgression_by_ancestry(group, m):
    ac = m["anc_counts"]
    ic = m["intro_counts_by_anc"]
    n = sum(ac)
    n_intro = sum(ic)
    rows = []
    for i, anc in enumerate(ANC):
        p_a_given_i = ic[i] / n_intro
        p_a_given_not_i = (ac[i] - ic[i]) / (n - n_intro)
        rows.append({
            "group": group, "anc": anc, "anc_counts": ac[i], "intro_counts": ic[i],
            "P_A": ac[i] / n, "P_I_given_A": ic[i] / ac[i], "P_A_given_I": p_a_given_i,
            "P_A_given_notI": p_a_given_not_i, "enrichment": p_a_given_i / p_a_given_not_i,
            "mean_global_prop": sum(m["global_props"][i]) / len(m["global_props"][i])
        })
    return rows


def summarize(pkl):
    with open(pkl, "rb") as f:
        d = pickle.load(f)
    pairs = pd.DataFrame([r for group, m in d.items() for r in ancestry_pairs(group, m)])
    by_anc = pd.DataFrame([r for group, m in d.items() for r in introgression_by_ancestry(group, m)])
    return pairs, by_anc


# all MXB (Fig. 2b-c)
pairs, by_anc = summarize(f"{JANET}/plot_data.pkl")
pairs.to_csv(f"{OUT}/ancestry_pairs_MXB.txt", sep="\t", index=False)
by_anc.to_csv(f"{OUT}/introgression_by_ancestry_MXB.txt", sep="\t", index=False)
print(by_anc[["anc", "mean_global_prop", "P_A_given_I"]].round(4))
print(pairs[["anc1_label", "anc2_label", "prop_cont", "mean_cont", "p_cont", "obs_intro_by_pair", "mean_arc", "p_arc"]].round(4))

# northern and southern Mexico (Supp. Fig. 14, Supp. Table 1)
pairs_ns, by_anc_ns = summarize(f"{JANET}/ns_plot_data.pkl")
pairs_ns.to_csv(f"{OUT}/ancestry_pairs_north_south.txt", sep="\t", index=False)
by_anc_ns.to_csv(f"{OUT}/introgression_by_ancestry_north_south.txt", sep="\t", index=False)
print(pairs_ns[["group", "anc1_label", "anc2_label", "prop_cont", "mean_cont", "p_cont", "obs_intro_by_pair", "mean_arc", "p_arc"]].round(4))
