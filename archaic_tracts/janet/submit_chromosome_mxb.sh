#!/bin/bash
# From the submission node: launch inference on all 22 autosomes.

set -euo pipefail
source "${MXB_PUB_DIR:-${TRACTINATOR_REPO:-$PWD}/scripts/mxb_pub}/common.sh"
[[ $# == 4 ]] || die "Usage: bash $0 ALIGNED_INPUT_DIR NEW_WORK_DIR MODEL_DIR INTRO_MAP"
inputs=$(realpath -e "$1")
work_dir=$(realpath -m "$2")
save_dir=$(realpath -e "$3")
intro_map=$(realpath -e "$4")
[[ ! -e "$work_dir" && ! -L "$work_dir" ]] || die "Use a new work directory: $work_dir"
[[ -s "$save_dir/cnn_joint_5e-05_adamw_model.pt" ]] || die "MXB CNN checkpoint not found in $save_dir"
[[ -s "$intro_map" ]] || die "Introgression map is empty: $intro_map"

mxb_modules "${MXB_BCFTOOLS_MODULE:-bcftools}"
mxb_map="$inputs/mxb_pop_samples.txt"
for map in "$mxb_map" "$inputs/yri_samples.txt" "$inputs/train_pop_samples.txt"; do
    [[ -s "$map" ]] || die "Missing or empty sample file: $map"
done

# The historical launcher ran the external isec.sh here. Start with its aligned
# inputs instead. Check all 22 sets before submitting any jobs.
declare -a windows
for chr in {1..22}; do
    for vcf in mxb.vcf yri.vcf train.vcf; do
        [[ -s "$inputs/chr$chr/$vcf" ]] || die "Missing or empty VCF: $inputs/chr$chr/$vcf"
    done
    samples=$(bcftools query -l "$inputs/chr$chr/mxb.vcf")
    [[ "$samples" == "$(awk '{print $1}' "$mxb_map")" ]] \
        || die "Sample map must match the chr$chr MXB VCF sample order."
    num_snps=$(bcftools stats "$inputs/chr$chr/mxb.vcf" | awk -F '\t' '$3 == "number of SNPs:" {print $4}')
    [[ "$num_snps" =~ ^[0-9]+$ ]] || die "Could not count SNPs for chr$chr."
    num_wins=$((num_snps / 100 - 15))
    (( num_wins > 0 )) || die "chr$chr has too few SNPs for the historical window count."
    windows[chr]=$num_wins
done

mkdir -p "$work_dir/logs" "$work_dir/split_msp"
cpu_partition=${MXB_CPU_PARTITION:-batch}
submit() {
    local job_id
    job_id=$(sbatch --parsable --chdir="$work_dir" "$@")
    # --parsable may print job_id;cluster.
    printf '%s\n' "${job_id%%;*}"
}

exports=()
for chr in {1..22}; do
    data_dir="$work_dir/chr$chr"
    mkdir "$data_dir"
    for vcf in mxb.vcf yri.vcf train.vcf; do
        ln -s "$inputs/chr$chr/$vcf" "$data_dir/$vcf"
    done
    num_wins=${windows[chr]}

    jid0=$(submit -p "$cpu_partition" "$MXB_PUB_DIR/preprocess_mxb_maps.sh" \
        "$num_wins" "$chr" "$data_dir" "$mxb_map" "$inputs/yri_samples.txt" "$intro_map")
    jid1=$(submit -p "$cpu_partition" -d "afterok:$jid0" "$MXB_PUB_DIR/infer_mxb_calc.sh" \
        "$num_wins" "$data_dir" "$save_dir" "$inputs/train_pop_samples.txt")

    if (( num_wins > 6990 )); then
        jid2a=$(submit -d "afterok:$jid1" "$MXB_PUB_DIR/infer_mxb_maps.sh" 0 6990 "$data_dir" "$save_dir")
        jid2=$(submit -d "afterok:$jid2a" "$MXB_PUB_DIR/infer_mxb_maps.sh" 6990 "$num_wins" "$data_dir" "$save_dir")
    else
        jid2=$(submit -d "afterok:$jid1" "$MXB_PUB_DIR/infer_mxb_maps.sh" 0 "$num_wins" "$data_dir" "$save_dir")
    fi

    jid3=$(submit -p "$cpu_partition" -d "afterok:$jid2" "$MXB_PUB_DIR/plot_mxb.sh" \
        "$chr" "$data_dir" "$mxb_map" "$work_dir/split_msp")
    exports+=("$jid3")
    printf 'chr%s: %s windows, MSP export job %s\n' "$chr" "$num_wins" "$jid3" >&2
done

dependencies=$(IFS=:; printf '%s' "${exports[*]}")
submit -p "$cpu_partition" -d "afterok:$dependencies" "$MXB_PUB_DIR/merge_mxb.sh" \
    "$work_dir/split_msp" "$work_dir/merged_tol3" "$mxb_map"
