### Written by Valeria Anorve-Garibay
# False positive rate of the adaptive introgression criteria under neutrality (main text, SI 8.2)
# Uses U20 and archaic-tract frequency of the 40 kb windows pooled across the 1,000 msprime replicates (01.SimulateNull.py)
# FPR is the proportion of simulated windows with U20 above the empirical threshold and archaic-tract frequency > 20%
# Uncertainty from bootstrap resampling of replicates, with the empirical thresholds fixed

library(data.table)

# paths
BASE = "/Users/valeriaanorve-garibay/desktop/projects/mxb-archaic-introgression"
SIM_RESULTS = file.path(BASE, "output/selection/simulations/results")
NULL_WINDOWS = file.path(BASE, "output/selection/simulations/pooled_null_U20_tractfreq.csv")

# empirical thresholds (analyses/selection/candidates/02.CandidateWindows.R)
U20_THRESHOLD = 6
FREQ_THRESHOLD = 0.2
N_BOOT = 1000

# pool the per-replicate windows once
if (!file.exists(NULL_WINDOWS)) {
  rep_files = list.files(SIM_RESULTS, pattern = "^rep[0-9]+\\.csv$", full.names = TRUE)
  fwrite(rbindlist(lapply(rep_files, fread)), NULL_WINDOWS)
}
null = fread(NULL_WINDOWS)
length(unique(null$replicate)) # replicates
nrow(null) # windows

# point estimate
FPR = mean(null$U20 > U20_THRESHOLD & null$freq > FREQ_THRESHOLD)

# bootstrap over replicates
setkey(null, replicate)
replicate_ids = unique(null$replicate)
set.seed(1)
FPR_boot = numeric(N_BOOT)
for (b in seq_len(N_BOOT)) {
  boot_reps = sample(replicate_ids, length(replicate_ids), replace = TRUE)
  boot_da = null[.(boot_reps), allow.cartesian = TRUE]
  FPR_boot[b] = mean(boot_da$U20 > U20_THRESHOLD & boot_da$freq > FREQ_THRESHOLD)
}

cat(sprintf("Point FPR: %.3f%%\nBootstrap mean: %.3f%%  SE: %.3f%%  95%% CI: [%.3f%%, %.3f%%]\n",
            FPR * 100, mean(FPR_boot) * 100, sd(FPR_boot) * 100,
            quantile(FPR_boot, 0.025) * 100, quantile(FPR_boot, 0.975) * 100))

# null quantiles for reference
quantile(null$U20, c(0.95, 0.99))
quantile(null$freq, 0.95)
