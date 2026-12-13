### Written by Valeria Anorve-Garibay
# Input for the TPCN2 and total cholesterol models within AMR/AMR local ancestry (SI 9.4)
# AMR/AMR local ancestry and carrier status at the selected JA-Net subwindow (04.DefineArchaicDosage.R)
# Covariates: age, sex and BMI (baseline), altitude, state and locality (geography), Indigenous language and rural/urban residence (sociocultural)
# Rural/urban residence and Indigenous language from the MXB metadata (Sohail et al. 2023)
# Only individuals with complete data for all three models, so all models use the same individuals

library(data.table)

# paths
BASE = "/Users/valeriaanorve-garibay/desktop/projects/mxb-archaic-introgression"
OUT = file.path(BASE, "output/association")
META = file.path(BASE, "data/MX_PopData_RegionsMapData.txt")
META_2023 = file.path(BASE, "data/metadata_all_MXB_clean.txt")

dat = fread(file.path(OUT, "MXB_pheno_archaic_dosage_data_assoc.txt"))[metabolic_gene == "TPCN2"]
unique(dat$selected_subwindow) # chr11:69045430-69056355

# locality (INEGI) and sample ID
meta = fread(META)[name %in% dat$name, .(name, IID = as.character(SAMPLE_ID), inegi_loc)]

# estrato1: 0 = rural, 1 = urban
# index2: 0 = Spanish only, 1 = speaks an Indigenous language (alone or with Spanish)
meta_2023 = fread(META_2023, colClasses = "character")[, .(IID, estrato1, index2)]
meta = merge(meta, meta_2023, by = "IID", all.x = TRUE)
dat = merge(dat, meta, by = "name", all.x = TRUE)

# the GRM uses the MXB names (06.AssocInput.R)
dat[, ID := name]

dat[, carrier := factor(as.integer(ag > 0), levels = 0:1)] # 0 = non-carrier, 1 = carrier
dat[, living := factor(estrato1, levels = c("0", "1"), labels = c("Rural", "Urban"))]
dat[, lang := factor(index2, levels = c("0", "1"), labels = c("Spanish", "Indigenous"))]
dat[, locality_id := factor(inegi_loc)]
dat[, altitude_km := altitud / 1000]

# AMR/AMR local ancestry at the selected subwindow
tp_amr = dat[n_AMR_local == 2]
nrow(tp_amr)

model_vars = c("Cholesterol_INT", "carrier",
               "age", "sex", "BMI_INT",
               "altitude_km", "state_name", "locality_id",
               "lang", "living")

# missing data per variable before the complete-case filter
tp_amr[, lapply(.SD, function(x) sum(is.na(x))), .SDcols = model_vars]

tp_amr = tp_amr[complete.cases(tp_amr[, ..model_vars])]
tp_amr[, `:=`(locality_id = droplevels(locality_id), state_name = factor(state_name))]
stopifnot(!anyDuplicated(tp_amr$ID))

# SI 9.4: 2,365 individuals (1,564 carriers and 801 non-carriers) from 736 localities, state with 31 df
nrow(tp_amr)
tp_amr[, .N, by = carrier]
uniqueN(tp_amr$locality_id)
uniqueN(tp_amr$state_name) # df for state = number of states - 1
tp_amr[, .N, by = .(living)]
tp_amr[, .N, by = .(lang)]

saveRDS(tp_amr[, c("ID", model_vars), with = FALSE], file.path(OUT, "tpcn2_amr_ladder_input.rds"))
