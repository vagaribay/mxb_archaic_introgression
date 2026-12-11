### Written by Valeria Anorve-Garibay
# Supp. Fig. 19: frequency trajectories of a beneficial allele from standing variation in MXB after colonization (SI 8.5)
# Trajectories from 01.ColonizationSweep.slim, 1,000 runs for each selection coefficient
# Keeps the runs in which the selected mutation is not lost during the 100 generations after colonization

library(tidyverse)
library(cowplot)

# paths
BASE = "/Users/valeriaanorve-garibay/desktop/projects/mxb-archaic-introgression"
SIMS = file.path(BASE, "sims/output")
FIG_SUPP = "/Users/valeriaanorve-garibay/desktop/comp_bio_phd/thesis_work/aim1/figures/supp"

COLONIZATION_GEN = 156010
PRESENT_DAY = 156026 - COLONIZATION_GEN # 16 generations after colonization
LAST_GEN = 100
s_values = c("001" = "s = 0.01", "005" = "s = 0.05", "01" = "s = 0.1")
pop_colors = c("EAS" = "#56B4E9", "EUR" = "#F0E442", "MXB" = "#009E73", "MXL" = "#E69F00")

read_trajectories = function(s) {
  files = list.files(file.path(SIMS, s), pattern = "^trajectory_", full.names = TRUE)
  traj = map_dfr(files, function(f) {
    read_tsv(f, show_col_types = FALSE, col_types = cols(.default = "d")) %>%
      mutate(simID = str_extract(basename(f), "(?<=trajectory_)[0-9]+"))
  })
  traj %>% mutate(s = s, gens_post_colonization = generation - COLONIZATION_GEN)
}

traj = map_dfr(names(s_values), read_trajectories)

# runs per selection coefficient: no candidate mutation (header only), lost, or kept (still segregating at the last generation)
runs = map_dfr(names(s_values), function(s) {
  ids = str_extract(list.files(file.path(SIMS, s), pattern = "^trajectory_"), "(?<=trajectory_)[0-9]+")
  tibble(s = s, simID = ids)
}) %>%
  left_join(traj %>% group_by(s, simID) %>% summarize(last = max(gens_post_colonization), .groups = "drop"), by = c("s", "simID")) %>%
  mutate(status = case_when(is.na(last) ~ "no candidate", last < LAST_GEN ~ "lost", TRUE ~ "kept"))
runs %>% count(s, status) %>% pivot_wider(names_from = status, values_from = n)

# 1,000 kept runs for each selection coefficient (lowest seeds, more than 1,000 runs were done)
N_REPLICATES = 1000
kept = runs %>%
  filter(status == "kept") %>%
  group_by(s) %>%
  arrange(as.integer(simID), .by_group = TRUE) %>%
  slice_head(n = N_REPLICATES) %>%
  ungroup() %>%
  select(s, simID)
kept %>% count(s) # 1,000 each

# mean frequency across kept runs at each generation
traj_summary = traj %>%
  semi_join(kept, by = c("s", "simID")) %>%
  select(s, simID, gens_post_colonization, freq_MXB, freq_EUR, freq_EAS, freq_MXL) %>%
  pivot_longer(starts_with("freq_"), names_to = "population", names_prefix = "freq_", values_to = "freq") %>%
  filter(!is.na(freq)) %>%
  group_by(s, population, gens_post_colonization) %>%
  summarize(mean_freq = mean(freq), lower = quantile(freq, 0.25), upper = quantile(freq, 0.75), n = n(), .groups = "drop")

# values for the SI text (%): mean and IQR at colonization, present day and 20 generations after colonization
traj_summary %>%
  filter(gens_post_colonization %in% c(0, PRESENT_DAY, 20), population %in% c("MXB", "MXL")) %>%
  mutate(across(c(mean_freq, lower, upper), ~ round(.x * 100, 2))) %>%
  arrange(s, population, gens_post_colonization) %>%
  as.data.frame()

# mean starting frequency (%) across all kept runs and selection coefficients
traj %>%
  semi_join(kept, by = c("s", "simID")) %>%
  filter(gens_post_colonization == 0) %>%
  summarize(MXB = round(mean(freq_MXB) * 100, 2), MXL = round(mean(freq_MXL) * 100, 2))

# MXL dilution: lowest mean frequency (%) and when, compared with the starting frequency
traj_summary %>%
  filter(population == "MXL") %>%
  group_by(s) %>%
  summarize(start = round(mean_freq[gens_post_colonization == 0] * 100, 2),
            min_mean = round(min(mean_freq) * 100, 2),
            gen_min = gens_post_colonization[which.min(mean_freq)],
            back_above_start = min(gens_post_colonization[gens_post_colonization > gen_min & mean_freq >= mean_freq[gens_post_colonization == 0]]),
            .groups = "drop")

plot_traj = function(df, s_label) {
  ggplot(df, aes(x = gens_post_colonization, y = mean_freq, color = population)) +
    geom_line(linewidth = 1) +
    geom_vline(xintercept = PRESENT_DAY, linetype = "dashed") +
    scale_x_continuous(breaks = seq(0, LAST_GEN, 20)) +
    scale_color_manual(values = pop_colors) +
    labs(x = "Generations post colonization", y = "Average allele frequency", title = s_label, color = "") +
    theme_cowplot()
}

plots = map(names(s_values), ~ plot_traj(filter(traj_summary, s == .x), s_values[[.x]]))
p = ggpubr::ggarrange(plotlist = plots, ncol = 3, common.legend = TRUE, labels = c("a", "b", "c"))
ggsave(file.path(FIG_SUPP, "S19.png"), p, width = 10, height = 4, units = "in", dpi = 600, bg = "transparent")
