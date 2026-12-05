### Written by Valeria Anorve-Garibay
# Assigns each Mexican municipality to one of the seven geographic regions defined in ref. 2 (Sohail et al. 2023) (SI 7.1)
# Assigns each MXB individual to a municipality from its INEGI locality code
# Region assignment modified from Majo's (María J. Palma-Martínez, from Sohail et al. 2023) script


library(mxmaps)
library(dplyr)

# paths
BASE = "/Users/valeriaanorve-garibay/desktop/projects/mxb-archaic-introgression"
DATA = file.path(BASE, "data")
METADATA = file.path(DATA, "METADATA_MX_BIOBANK_120818.txt")

# municipality table, region is the 5-digit INEGI key (state + municipality)
data(df_mxmunicipio_2020)
mxmun = as.data.frame(df_mxmunicipio_2020) %>%
  mutate(region = sprintf("%05d", as.numeric(region)))

# regions assigned by state
state_rules = list(
  "Norte de Mexico" = c("Baja California", "Baja California Sur", "Coahuila", "Sonora", "Chihuahua", "Nuevo León"),
  "Norte de Mesoamerica" = c("Guanajuato", "Zacatecas", "Aguascalientes", "Tamaulipas", "San Luis Potosí", "Durango", "Querétaro"),
  "Occidente de Mexico" = c("Colima", "Michoacán", "Sinaloa", "Nayarit", "Jalisco", "Guerrero"),
  "Centro de Mexico" = c("Morelos", "Ciudad de México", "México", "Tlaxcala", "Hidalgo", "Puebla"),
  "Golfo de Mexico" = c("Veracruz"),
  "Oaxaca" = c("Oaxaca"),
  "Mayan region" = c("Yucatán", "Campeche", "Quintana Roo", "Tabasco", "Chiapas")
)

# municipalities assigned to a region other than that of their state
mun_rules = list(
  "Norte de Mexico" = c(
    "28014","28027","28024","28025","28007","28015","28032","28033","28040","28022",
    "28023","28035","28005","28020","28042","28036","28010","28018","28001","28037",
    "28016","28030","28006","28026","25001","25010","25017","25007","32027","32007",
    "32041","32026","32014","32051","32022","32029","32039","32006","32042","32040",
    "32010","32013","32005","32032","32056","32037","32050","32017","32057","32036",
    "32012","32008","32025","32016","32053","32035","32054","32020","01004","24044",
    "24007","24006","24048","24033","24049","24015","24020","24047","24001","24022",
    "24056","24051","24017","24045","24025","28034","10036","10007","10012","10006",
    "10031","10004","10015","10029","10030","10013","10010","10017","10011","10018",
    "10024","10003","10028","10020","10022","10038","10027","10025","10021","10008"),
  "Oaxaca" = c(
    "12023","12046","12071","12062","12013","12080","12045","12002","12028","12010",
    "12079","12076","12012","12052","12063","12072","12024","12066","12033","12070",
    "12005","12065","12004","12043","12036","12025","12018","12078","12041","12081",
    "12020","12077","12069","12009",
    "21160","21087","21073","21032","21047","21081","21198","21011","21056","21024",
    "21147","21157","21003","21009","21059","21113","21155","21191","21066","21139",
    "21141","21055","21112","21127","21196","21169","21190","21037","21082","21092",
    "21018","21209","21027","21161","21156","21124","21129","21013","21046","21103",
    "21120","21035","21036","21010","21195","21061","21145","21217","21051","21085",
    "21135","21021","21214","21149"),
  "Norte de Mesoamerica" = c(
    "14042","14061","14019","14115","14104","14025","14081","14064","14053","14035",
    "14073","14109","14072","14074","14008","14048","14033","14016","14018","14013",
    "14093","14046","14060","14117","14118","14029","14001","14105","14063","14047",
    "14045","14124","14123","14066","14030","14116","14091","14078","14111","14125",
    "14041","14076","14031"),
  "Golfo de Mexico" = c(
    "21064","21111","21194","21086","21187","21178","21213","21197","21109","21057",
    "21100","21091","21183","21184","21068","21107","21072","21029","21192","21158",
    "21123","21014","21028","21030","21077","21080","21084","21088","21043","21002",
    "21076","21174","21199","21054","21071","21008","21053","21016","21083","21212",
    "21200","21207","21202","21101","21216","21215","21167","21078","21208","21172",
    "21044","21105","21094","21170","21108","21067","21093","21058","21116","21050",
    "21186","21045","21137","21179","21089","21025","21049","21006","21210","21204",
    "21075","21162","21039","21211","21017","21023","21063","21099","21128","21142",
    "21130","21012",
    "13027","13053","13060","13004","13035","13077","13002","13016","13001","13056",
    "13024","13049","13040","13018","13062","13034","13073","13046","13032","13028",
    "13026","13011","13025","13080","13078","13014","13068","13007",
    "22003","22009","22010","22002",
    "24016","24034","24041","24042","24029","24037","24038","24057","24054","24053",
    "24018","24003","24012","24014","24026","24039","24031","24019","24036","24040",
    "24013"),
  "Centro de Mexico" = c(
    "16081","16046","16047","16112","16098","16061","16005","16007","16041","16080",
    "16093","16050","16017","16031","22015","22004","22007","22017","22016","22001")
)

mxmun$macro_region = NA_character_
for (lab in names(state_rules)) {
  mxmun$macro_region[mxmun$state_name %in% state_rules[[lab]]] = lab
}
for (lab in names(mun_rules)) {
  mxmun$macro_region[mxmun$region %in% mun_rules[[lab]]] = lab
}
write.table(mxmun, file.path(DATA, "MX_RegionsMapData.txt"), quote = FALSE, sep = "\t", row.names = FALSE)

# degrees-minutes-seconds (DDDMMSS) to decimal degrees, parsed from the right so 6 and 7 digit values both work
dms = function(x) {
  x = suppressWarnings(as.numeric(x))
  x %/% 10000 + ((x %/% 100) %% 100) / 60 + (x %% 100) / 3600
}

# inegi is a 9-digit locality code (2 state, 3 municipality, 4 locality), padded since leading zeros are lost when read as numeric
# the first 5 digits are the municipality key that joins to mxmaps
meta = read.delim(METADATA, stringsAsFactors = FALSE) %>%
  mutate(
    inegi_loc = sprintf("%09d", as.numeric(inegi)),
    cve_ent = substr(inegi_loc, 1, 2),
    cve_mun = substr(inegi_loc, 3, 5),
    cve_loc = substr(inegi_loc, 6, 9),
    region = substr(inegi_loc, 1, 5),
    lon_dd = -dms(longitud),
    lat_dd = dms(latitud)
  ) %>%
  left_join(mxmun %>% dplyr::select(region, state_name, municipio_name, macro_region, mun_long = long, mun_lat = lat), by = "region")

meta$name = paste0("MXB_", meta$SAMPLE_ID)
meta$name[grep("40321", meta$SAMPLE_ID)] = "MXB_40321_40331"

write.table(meta, file.path(DATA, "MX_PopData_RegionsMapData.txt"), quote = FALSE, sep = "\t", row.names = FALSE)
