### Written by Valeria Anorve-Garibay
# Percentage of the callable genome inferred as archaic per individual, municipality and geographic region (main text, Fig. 2a, SI 7.1)
# Municipalities with fewer than 10 individuals are not plotted

library(dplyr)

# paths
BASE = "/Users/valeriaanorve-garibay/desktop/projects/mxb-archaic-introgression"
DATA = file.path(BASE, "data")
HMMIX = file.path(BASE, "output/hmmix/1KGP_HGDP_MXB_MCPS_hmmix")
OUT = file.path(BASE, "output/recent_admixture")
FINAL_TRACTS = file.path(HMMIX, "MXB_all_kept_fragments_xhap_stringent_further_len_filtered_archaic_count.txt")
META = file.path(DATA, "MX_PopData_RegionsMapData.txt")

# callable autosomal genome size (bp)
GENOME_SIZE = 2550757832
MIN_N = 10

dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

# per individual, summed over both haplotypes
final = read.table(FINAL_TRACTS, header = TRUE, sep = "\t")
archaic_props = final %>%
  group_by(name) %>%
  summarise(
    n_frag = n(),
    total_length = sum(length),
    pct = 100 * total_length / (2 * GENOME_SIZE),
    pct_nean = 100 * sum(length[ND == "Neanderthal"]) / (2 * GENOME_SIZE),
    pct_den = 100 * sum(length[ND == "Denisovan"]) / (2 * GENOME_SIZE),
    .groups = "drop"
  )

meta = read.delim(META, stringsAsFactors = FALSE, colClasses = c(region = "character"))
meta = inner_join(meta, archaic_props, by = "name")
nrow(meta) # individuals with metadata and archaic tracts

region_order = c("Norte de Mexico", "Norte de Mesoamerica", "Occidente de Mexico", "Golfo de Mexico",
                 "Centro de Mexico", "Oaxaca", "Mayan region")
meta$arch_region = factor(meta$macro_region, levels = region_order,
  labels = c("North of Mexico", "North of Mesoamerica", "Western Mexico", "Gulf of Mexico",
             "Central Mexico", "Oaxaca", "Mayan region"))
write.table(meta, file.path(OUT, "per_individual_geography.txt"), quote = FALSE, sep = "\t", row.names = FALSE)

# per geographic region (Supp. Fig. 12)
region_stats = meta %>%
  group_by(arch_region) %>%
  summarise(
    n = n(),
    mean_len = mean(total_length) / 1e6,
    mean_pct = mean(pct),
    sd_pct = sd(pct),
    .groups = "drop"
  )
region_stats

# per municipality (Fig. 2a)
mun_summ = meta %>%
  group_by(region, municipio_name, state_name, macro_region) %>%
  summarise(
    n = n(),
    mean_pct = mean(pct),
    se_pct = sd(pct) / sqrt(n()),
    .groups = "drop"
  ) %>%
  mutate(value = ifelse(n >= MIN_N, mean_pct, NA_real_)) %>%
  arrange(desc(value))

nrow(mun_summ) # municipalities represented in MXB
sum(is.na(mun_summ$region)) # individuals without a municipality, should be 0
sum(mun_summ$n >= MIN_N) # municipalities with at least 10 individuals
summary(mun_summ$value)

write.table(mun_summ, file.path(OUT, "municipality_summary.txt"), quote = FALSE, sep = "\t", row.names = FALSE)
