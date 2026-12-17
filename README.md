Code associated with Añorve-Garibay et al. (202X).

## Directory Overview

```
├── data_processing
│   ├── archaic_genomes
│   └── modern_genomes
│       ├── mxb_imputed
│       └── mxb_wgs
├── archaic_tracts
│   ├── hmmix
│   │   ├── filtering
│   │   └── validation
│   └── janet
├── analyses
│   ├── summary_stats
│   ├── archaic_affinity
│   ├── recent_admixture
│   ├── ancestry_heterozygosity
│   ├── selection
│   │   ├── candidates
│   │   │   └── allele_frequencies
│   │   └── simulations
│   │       ├── null
│   │       └── sweeps
│   ├── associations
│   └── tpcn2
│       ├── archaic_allele_frequencies
│       └── associations
├── figures
└── tables
```

## Notes
Scripts are numbered in the order in which they were run within each directory. The comments at the top of each script describe what it does, its inputs and its outputs, and point to the section of the Supplementary Information where the analysis is described.

Individual-level genotypes from the Mexican Biobank are under controlled access and cannot be redistributed. The genotype and phenotype datasets for the 5,833 Mexican Biobank individuals are available at the European Genome-phenome Archive (EGA) through a Data Access Agreement with the Data Access Committee (EGA accession number for study: EGAS00001005797; datasets: EGAD00010002361 (Mexican_Biobank_Genotypes) and EGAD00001008354 (Mexican Biobank 50 Genomes)). The high-coverage archaic genomes lifted over to GRCh38 are from https://zenodo.org/records/13368126, their FilterBed files from http://ftp.eva.mpg.de/neandertal/, and the hmmix helpfiles for GRCh38 from https://zenodo.org/records/11212339.
