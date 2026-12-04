### Written by Valeria Anorve-Garibay

# Similarity and distance of Archaic Shared, Archaic New and Non-archaic segments to the archaic genomes (SI 4.2)
# similarity: computed on the WGS genotypes of the 50 individuals (06.ArchaicSimilarity.py, genotype_type = original)
# distance (Capodiferro et al.): (1 - similarity in MXB) / (1 - mean similarity in Biaka individuals)
# (06.ArchaicSimilarity.py, genotype_type = outgroup)
# output: ImputedFragments_Raw_data_with_sim_and_dist.txt (input for 14.SuppFigs3-5_EDFig1.R)

library(dplyr)

# paths
comp_dir = "/Users/valeriaanorve-garibay/desktop/projects/mxb-archaic-introgression/output/hmmix/1KGP_HGDP_MXB_MCPS_hmmix/WGS-Imputed-Comparison"

# Length: Shared vs New
raw_fragments = read.table(file.path(comp_dir, "ImputedFragments-Raw.txt"), header = TRUE, sep = "\t")
raw_fragments$length = raw_fragments$end - raw_fragments$start

# mean length (kb) of New and Shared segments (14.3 kb vs 72.5 kb)
mean(raw_fragments[which(raw_fragments$label == "New"), "length"]) / 1000
mean(raw_fragments[which(raw_fragments$label == "Shared"), "length"]) / 1000

# % of segments that are Shared vs New
prop.table(table(raw_fragments$label)) * 100

# Similarity to the archaic genomes
# MXB (WGS) similarity records
sim_files = list.files(file.path(comp_dir, "Similarity_Records/original"), full.names = TRUE, pattern = "_Similarity.txt")
da_sim = data.frame()
for (file in sim_files) {
  da = read.table(file, header = TRUE, sep = "\t")
  da_sim = rbind(da_sim, da)
}
raw_fragments.new = raw_fragments %>%
  left_join(da_sim[which(da_sim$mode == "Raw"),], by = c("ind", "chrom", "start", "end", "SEGMENT_ID"))

# Non-archaic (Human) regions
human_fragments = read.table(file.path(comp_dir, "bed_files/FragmentsInImputed-Human.bed"), header = TRUE)
colnames(human_fragments) = c("chrom", "start", "end", "label")
human_fragments.new = human_fragments %>%
  left_join(da_sim[which(da_sim$mode == "Human"),], by = c("chrom", "start", "end"))

fragments_all = bind_rows(raw_fragments.new, human_fragments.new)
fragments_all$label = factor(fragments_all$label, levels = c("Human", "Shared", "New"))
fragments_all$len = fragments_all$end - fragments_all$start

# mean highest similarity per class (93.24%, 87.61%, 82.55%; Extended Fig. 1b)
mean(fragments_all[which(fragments_all$label == "Shared"), "nearest_similarity"], na.rm = TRUE)
mean(fragments_all[which(fragments_all$label == "New"), "nearest_similarity"], na.rm = TRUE)
mean(fragments_all[which(fragments_all$label == "Human"), "nearest_similarity"], na.rm = TRUE)

# Pearson correlation between log10 length and similarity, per class (Supplementary Fig. 4)
df.cor = fragments_all %>%
  filter(label %in% c("Shared", "New"), !is.na(nearest_similarity), !is.na(len), len > 0)
cor.test(log10(df.cor$len[which(df.cor$label == "New")]),
         df.cor$nearest_similarity[which(df.cor$label == "New")])
cor.test(log10(df.cor$len[which(df.cor$label == "Shared")]),
         df.cor$nearest_similarity[which(df.cor$label == "Shared")])

# Distance
# Biaka similarity records for archaic segments
dist_files = list.files(file.path(comp_dir, "Similarity_Records/outgroup"), full.names = TRUE, pattern = "Raw_Similarity.txt")
dist_outgroup = data.frame()
for (file in dist_files) {
  da = read.table(file, header = TRUE, sep = "\t")
  dist_outgroup = rbind(dist_outgroup, da)
}
# mean similarity among Biaka individuals, per segment and MXB individual
avg_similarity = data.frame(dist_outgroup %>%
                              group_by(SEGMENT_ID, MXB_IND) %>%
                              summarise(
                                mean_Altai = mean(similarity_AltaiNeandertal, na.rm = TRUE),
                                mean_Vindija = mean(similarity_Vindija33.19, na.rm = TRUE),
                                mean_Denisova = mean(similarity_Denisova, na.rm = TRUE),
                                .groups = "drop"))
avg_similarity$ind = avg_similarity$MXB_IND
raw_fragments_data = raw_fragments.new %>%
  left_join(avg_similarity, by = c("SEGMENT_ID", "ind"))

# Biaka similarity records for Non-archaic regions
dist_files_human = list.files(file.path(comp_dir, "Similarity_Records/outgroup"), full.names = TRUE, pattern = "Human_Similarity.txt")
dist_outgroup_human = data.frame()
for (file in dist_files_human) {
  da = read.table(file, header = TRUE, sep = "\t")
  dist_outgroup_human = rbind(dist_outgroup_human, da)
}
# mean similarity among Biaka individuals, per region
avg_similarity_human = data.frame(dist_outgroup_human %>%
                                    group_by(SEGMENT_ID) %>%
                                    summarise(
                                      mean_Altai = mean(similarity_AltaiNeandertal, na.rm = TRUE),
                                      mean_Vindija = mean(similarity_Vindija33.19, na.rm = TRUE),
                                      mean_Denisova = mean(similarity_Denisova, na.rm = TRUE),
                                      .groups = "drop"))
human_fragments_data = human_fragments.new %>%
  left_join(avg_similarity_human, by = c("SEGMENT_ID"))

dat = bind_rows(raw_fragments_data, human_fragments_data)
dat$len = dat$end - dat$start

# distance per archaic = (1 - MXB similarity) / (1 - mean Biaka similarity)
dat$distance_Altai_wgs = (1 - dat$similarity_AltaiNeandertal) / (1 - dat$mean_Altai)
dat$distance_Denisova_wgs = (1 - dat$similarity_Denisova) / (1 - dat$mean_Denisova)
dat$distance_Vindija_wgs = (1 - dat$similarity_Vindija33.19) / (1 - dat$mean_Vindija)

# lowest distance across the three archaics; rows with all NA become NA
dat$closest_distance_wgs = apply(
  dat[, c("distance_Altai_wgs", "distance_Denisova_wgs", "distance_Vindija_wgs")],
  1,
  min,
  na.rm = TRUE
)
dat[is.infinite(dat$closest_distance_wgs), "closest_distance_wgs"] = NA

# two-class label (Archaic = Shared + New)
dat$new_label = "Non-Archaic"
dat[which(dat$label != "Human"), "new_label"] = "Archaic (Before Filtering)"

write.table(dat, file.path(comp_dir, "ImputedFragments_Raw_data_with_sim_and_dist.txt"), sep = "\t", col.names = TRUE, row.names = FALSE, quote = FALSE)

# % of segments in the high-similarity, low-distance region (similarity >= 0.95 and distance <= 0.2)
# 49% of archaic vs 4.6% of non-archaic segments (Extended Fig. 1c)
sim_thresh = 0.95
dist_thresh = 0.2
dat %>%
  filter(!is.na(nearest_similarity), !is.na(closest_distance_wgs)) %>%
  mutate(in_quadrant = nearest_similarity >= sim_thresh & closest_distance_wgs <= dist_thresh) %>%
  group_by(new_label) %>%
  summarise(
    n_total = n(),
    n_in = sum(in_quadrant),
    prop_in = (n_in / n_total) * 100,
    .groups = "drop"
  )
