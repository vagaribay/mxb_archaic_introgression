# Shared environment setup. Source this from the SLURM scripts.
die() { printf '%s\n' "$*" >&2; exit 2; }

TRACTINATOR_REPO=$(realpath -e "${TRACTINATOR_REPO:-$PWD}")
MXB_PUB_DIR=$(realpath -e "${MXB_PUB_DIR:-$TRACTINATOR_REPO/scripts/mxb_pub}")
export TRACTINATOR_REPO MXB_PUB_DIR
[[ -d "$TRACTINATOR_REPO/src" ]] || die "Set TRACTINATOR_REPO to the TRACTINATOR checkout."

mxb_modules() {
    if [[ ${MXB_USE_MODULES:-1} == 1 ]] && type module >/dev/null 2>&1; then
        module purge
        if (( $# > 0 )); then module load "$@"; fi
    fi
}

mxb_activate() {
    unset PYTHONHOME
    export PYTHONPATH="$TRACTINATOR_REPO" PYTHONNOUSERSITE=1 MPLBACKEND=Agg
    if [[ -n ${TRACTINATOR_ENV:-} ]]; then
        source "$TRACTINATOR_ENV/bin/activate"
    fi
}
