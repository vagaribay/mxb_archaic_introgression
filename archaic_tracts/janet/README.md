# JANET / TRACTINATOR: MXB SLURM scripts

These are the MXB imputed-data commands adapted from the original local SLURM scripts. They run the joint CNN for continental local ancestry and archaic introgression. The inference launcher and tract-filter array cover autosomes **1–22**; the heterozygosity job combines all 22.

The scripts call Python modules from [TRACTINATOR](https://github.com/Jazpy/TRACTINATOR). Use the checkout/revision that contains `src.analysis.mxb` and the matching model, VCF and plotting code from the MXB run. The original local wrappers and some of that code were not in the public revision; publish and cite the matching source revision alongside these scripts, rather than citing an older commit as sufficient to reproduce the run.

## Setup

Run from a submission directory on shared storage and create its `logs/` before calling `sbatch`. Use absolute paths for inputs and outputs. If copying the wrappers into another repo, point `MXB_PUB_DIR` to the copied directory and `TRACTINATOR_REPO` to the code checkout. The commands below assume both paths have already been set.

```bash
export TRACTINATOR_REPO=/path/to/TRACTINATOR
export MXB_PUB_DIR="$TRACTINATOR_REPO/scripts/mxb_pub"
export TRACTINATOR_ENV=/path/to/venvs/TRACTINATOR
mkdir -p logs
```

The Python environment must have the project's dependencies, including CUDA-compatible PyTorch for GPU jobs, and the packages imported by the plotting and analysis modules (`intervaltree`, `mygene`, `matplotlib-venn`, `gprofiler-official`), which may not all be in `requirements.txt`. The scripts accept a preactivated environment if `TRACTINATOR_ENV` is unset. The original cluster used `batch` and `gpu` partitions and modules `cuda/11.8.0`, `bcftools`, `gsl` and `openblas`. Adjust `#SBATCH` directives to your site, or override the CPU partition in the launcher with `MXB_CPU_PARTITION`. Set `MXB_USE_MODULES=0` if your environment already provides everything (`bcftools` must be on `PATH` for submission). `MXB_CUDA_MODULE` and `MXB_BCFTOOLS_MODULE` can override those module names.

## 1. Train the MXB model

```bash
sbatch "$MXB_PUB_DIR/train_mxb_imputed.sh" "$TRAIN_DATA" "$MODEL_DIR" "$TRAIN_VCF"
```

This preserves the baseline `cnn`, `--daf`, `-o adamw`, learning rate `5e-5`, batch size 32, and 20 epochs. The checkpoint is `cnn_joint_5e-05_adamw_model.pt`. Use a dedicated model directory so it doesn't overwrite another checkpoint with that name.

`TRAIN_DATA` contains `win_N_train.csv`, `win_N_valid.csv`, and `aug_daf_N.csv` for window indices 0–4999. `TRAIN_VCF` supplies SNP genotypes; its SNP and sample order must be the same as used to make those windows. For chromosome-specific SNP sources, pass `.` instead of `TRAIN_VCF` and append a source manifest as the fourth argument. This is the `src.model.train --source-manifest` JSON: entries have `start` (inclusive), `end` (exclusive), `type: "vcf"`, and `path` (the chromosome VCF). Use the same three-class order throughout training; class IDs follow the first occurrence of each population in the training sample map. The MXB inference DAF channels are in YRI, IBS, AMR order.

If starting from VCFs, the feature-preprocessing wrapper expects a phased training-panel VCF, a site-aligned YRI reference VCF, the training and YRI sample files, and the `hmmix_hg38.csv` introgression annotation. To write shards into the same `TRAIN_DATA` directory, run them sequentially and give each a nonoverlapping `START_WINDOW`.

```bash
sbatch "$MXB_PUB_DIR/preprocess_mxb_imputed_train.sh" \
  "$CHR" "$CHR_TRAIN_VCF" "$CHR_YRI_VCF" "$TRAIN_MAP" "$YRI_SAMPLES" \
  "$INTRO_MAP" "$TRAIN_DATA" "$NUM_WINDOWS" "$START_WINDOW"
```

After all `win_N.csv` files are present, prepare the train/validation splits and training DAFs with the same environment. With a manifest, use `--vcf . --source-manifest "$SOURCE_MANIFEST"` here too.

```bash
PYTHONPATH="$TRACTINATOR_REPO" "$TRACTINATOR_ENV/bin/python" -m src.model.train \
  -r "$TRAIN_DATA" -m cnn -o adamw --daf -i 0 -w 10000 --vcf "$TRAIN_VCF" --preprocess
```

## 2. Infer MXB ancestry on chromosomes 1–22

The original `isec.sh` was external to this repo. Supply its equivalent outputs: for each chromosome, the three phased, biallelic SNP VCFs below should have the same GRCh38 sites, same REF/ALT encoding and record order, and matching chromosome names. `train.vcf` provides the inference DAF reference (all three groups must be present). The sample maps are headerless whitespace-delimited `sample population` files. `mxb_pop_samples.txt` must list every MXB sample in VCF order, as the exporter labels haplotypes by index; `train_pop_samples.txt` must map the source samples to `YRI`, `IBS`, or `AMR`. Keep `yri_samples.txt` as supplied for YRI preprocessing.

```text
ALIGNED_INPUT_DIR/
  mxb_pop_samples.txt
  train_pop_samples.txt
  yri_samples.txt
  chr1/{mxb.vcf,yri.vcf,train.vcf}
  ...
  chr22/{mxb.vcf,yri.vcf,train.vcf}
```

```bash
MERGE_JOB=$(bash "$MXB_PUB_DIR/submit_chromosome_mxb.sh" \
  "$ALIGNED_INPUT_DIR" "$WORK_DIR" "$MODEL_DIR" "$INTRO_MAP")
```

Use a new `WORK_DIR`. Each chromosome runs feature generation → DAF calculation → GPU inference → split MSP export, with SLURM `afterok` dependencies. The launcher prints the final merge job ID on stdout. Chromosome jobs have separate directories and write `win_N.csv`, `pos.csv`, `aug_daf_N.csv`, `results.txt` and `results_fb.txt` there. The split MSPs are in `$WORK_DIR/split_msp`; `merge_mxb.sh` uses the original `write_haplotype_msps(..., 3)` call to create the 22 `chrN_merged.msp` files in `$WORK_DIR/merged_tol3`.

Inference uses 1,024-SNP input windows, a 100-SNP stride and export resolution. DAF calculation uses one worker by default. For a smaller pilot or a resume, submit stage scripts individually. Inference **appends** its output; do not resubmit a previously written range into the same output files.

## 3. Filter archaic tracts on chromosomes 1–22

`run_mxb_pub.sh` submits one task per autosome, each applying the original requirement of at least 10 qualifying archaic SNPs across a tract. It takes separate directories of original MXB, high-coverage archaic, and outgroup (1KG) **indexed** GRCh38 VCFs, named `chrN.vcf.gz` in each directory, plus a list of outgroup sample IDs (one per line, e.g. YRI). The original full VCFs for this step need not be the site-intersected inference VCFs. The output files are named `chrN_merged.msp` for direct use by the ancestry-pair analysis.

```bash
FILTER_JOB=$(sbatch --parsable --dependency="afterok:${MERGE_JOB%%;*}" \
  "$MXB_PUB_DIR/run_mxb_pub.sh" "$WORK_DIR/merged_tol3" "$FILTERED_MSP_DIR" \
  "$MXB_VCF_DIR" "$ARCHAIC_VCF_DIR" "$OUTGROUP_VCF_DIR" "$OUTGROUP_SAMPLES")
```

Drop the dependency flag if the merged MSPs already exist. To limit simultaneous jobs, override the array with, e.g., `--array=1-22%2`.

## 4. Plot ancestry heterozygosity

```bash
sbatch --dependency="afterok:${FILTER_JOB%%;*}" "$MXB_PUB_DIR/analyze_mxb.sh" \
  "$FILTERED_MSP_DIR" "$PLOT_DIR" "$ANALYSIS_POP_MAP"
```

Use an existing set of 22 merged MSPs with no dependency, or pass the unfiltered `merged_tol3` MSPs if those are what you intend to analyze. `ANALYSIS_POP_MAP` is a headerless `sample population` map; samples absent from the map are excluded. To switch from pooled MXB to North/South (or another grouping), pass a different map and a separate `PLOT_DIR`.

The entry point is `python -m src.analysis.mxb MSP_DIR PLOT_DIR ANALYSIS_POP_MAP`; `ancestry_pair_statistics()` in `src/analysis/__init__.py` counts the unordered continental-ancestry pair per diploid window. The observed and simulated pair distributions are plotted in `ancestry_pair_distribution.png`. Windows count equally and the simulations are not seeded by the original command. The job also writes `plot_data.pkl` inside `PLOT_DIR`; the pickle and SLURM stdout contain individual-level ancestry proportions, so keep those, maps, and intermediate data out of the publication repo.

For reference, [`het_analysis.py`](het_analysis.py) provides a standalone `ancestry_heterozygosity()` function. It reads the same merged MSPs and sample map and returns aggregate counts and observed and simulated proportions per population. The calculation uses only the Python standard library; pass `plot_path` to make an optional comparison figure with Matplotlib. The SLURM analysis above still uses the original TRACTINATOR entry point.

```python
from scripts.mxb_pub.het_analysis import ancestry_heterozygosity

summary = ancestry_heterozygosity("/path/to/merged_msps", "/path/to/sample_map.txt", seed=42)
```
