#!/bin/bash
# ============================================================================
# build_variable_mask.sh
#
# Build a "variable-fraction" k-mer mask from a set of KMC databases: keep only
# k-mers that occur in FEWER than a chosen fraction of accessions, discarding the
# conserved "core" (present in ~all of them). Conserved k-mers carry no
# discriminating signal and dominate whole-set overlap at low coverage; scoring
# against the variable set instead recovers better between-sample signal.
#
# This is the mask-build stage of the kRID redundancy pipeline, extracted to
# run standalone on ANY set of KMC databases. It needs only bash + kmc_tools;
# no SLURM, no fastp, no organism-specific assumptions.
#
# INPUT
#   A directory of per-accession KMC databases (<sid>.kmc_pre / <sid>.kmc_suf).
#
# OUTPUT (in --out-dir)
#   panel_variable.kmc_pre / .kmc_suf   the mask, itself a KMC database
#   accession_sizes_var.tsv             |accession n variable| per accession
#   mask_list.txt                       accessions used to DEFINE the mask (provenance)
#
# APPLYING THE MASK — intersect any KMC db with it:
#   kmc_tools simple <your_db> <out-dir>/panel_variable intersect <out_db>
#   n_variable=$(kmc_tools transform <out_db> dump /dev/stdout | wc -l)
#
# Usage:
#   build_variable_mask.sh --db-dir DIR --out-dir DIR [options]
#
#   --db-dir DIR          directory of *.kmc_pre / *.kmc_suf databases   (required)
#   --out-dir DIR         output directory, created if absent            (required)
#   --core-freq-frac F    k-mers in >= F of the pool are "core" and excluded (default 0.95)
#   --mask-pool MODE      accessions that DEFINE the mask: all|small|large (default all)
#   --mask-pool-cutoff N  k-mer-count cutoff splitting small/large (default: median)
#   --sizes FILE          "sample<TAB>n_kmers" TSV; only needed for small/large
#                         (computed automatically if omitted)
#   --list FILE           explicit accession list, one sid per line
#                         (default: every *.kmc_pre in --db-dir)
#   --par N               parallel kmc_tools workers (default 12)
#   --no-var-sizes        skip per-accession variable sizes (accession_sizes_var.tsv)
#   -h | --help
#
# NOTES (carry these into any reuse):
#   * CORE_FREQ_FRAC is DEPTH-DEPENDENT. Over a low/mixed-depth pool a conserved
#     k-mer is recovered in only ~(1 - e^-d - d*e^-d) of samples (~91% at 4x), so
#     0.95 leaks core into the variable set — use ~0.85-0.90 for low-depth pools.
#   * The -cs / -cx counter guards below exist because kmc_tools' internal counter
#     is uint16 in most builds; behaviour is KMC-build-dependent.
# ============================================================================
set -euo pipefail

log()  { echo "[$(date '+%H:%M:%S')] $*" >&2; }
warn() { echo "[$(date '+%H:%M:%S')] WARN: $*" >&2; }
die()  { echo "[$(date '+%H:%M:%S')] ERROR: $*" >&2; exit 1; }

# ---- args ------------------------------------------------------------------
DB_DIR=""; OUT_DIR=""
CORE_FREQ_FRAC="0.95"
MASK_POOL="all"
MASK_POOL_CUTOFF=""
SIZES_FILE=""
LIST_FILE=""
PAR="12"
VAR_SIZES=1

while [[ $# -gt 0 ]]; do
    case "$1" in
        --db-dir)           DB_DIR="$2"; shift 2 ;;
        --out-dir)          OUT_DIR="$2"; shift 2 ;;
        --core-freq-frac)   CORE_FREQ_FRAC="$2"; shift 2 ;;
        --mask-pool)        MASK_POOL="$2"; shift 2 ;;
        --mask-pool-cutoff) MASK_POOL_CUTOFF="$2"; shift 2 ;;
        --sizes)            SIZES_FILE="$2"; shift 2 ;;
        --list)             LIST_FILE="$2"; shift 2 ;;
        --par)              PAR="$2"; shift 2 ;;
        --no-var-sizes)     VAR_SIZES=0; shift ;;
        -h|--help)          grep '^#' "$0" | sed 's/^# \{0,1\}//'; exit 0 ;;
        -*)                 die "Unknown option: $1" ;;
        *)                  die "Unexpected argument: $1" ;;
    esac
done

command -v kmc_tools >/dev/null 2>&1 || die "kmc_tools not found on PATH."
[[ -n "$DB_DIR"  ]] || die "--db-dir is required."
[[ -n "$OUT_DIR" ]] || die "--out-dir is required."
[[ -d "$DB_DIR"  ]] || die "--db-dir does not exist: $DB_DIR"
case "$MASK_POOL" in all|small|large) ;; *) die "--mask-pool must be all|small|large";; esac
mkdir -p "$OUT_DIR" || die "cannot create --out-dir: $OUT_DIR"

DB_DIR=$(cd "$DB_DIR" && pwd)
OUT_DIR=$(cd "$OUT_DIR" && pwd)

VAR_DB="${OUT_DIR}/panel_variable"
EXISTING_SIZES_VAR="${OUT_DIR}/accession_sizes_var.tsv"
MASK_HEADER_FILE="${OUT_DIR}/mask_list.txt"
FULL_LIST="${OUT_DIR}/.accession_list.txt"

count_kmers() { kmc_tools transform "$1" dump /dev/stdout 2>/dev/null | wc -l; }
export -f count_kmers

# ---- 0. full accession list (default: glob db-dir) -------------------------
if [[ -n "$LIST_FILE" ]]; then
    [[ -e "$LIST_FILE" ]] || die "--list not found: $LIST_FILE"
    grep -v '^[[:space:]]*$' "$LIST_FILE" > "$FULL_LIST"
else
    shopt -s nullglob
    : > "$FULL_LIST"
    for pre in "$DB_DIR"/*.kmc_pre; do
        basename "${pre%.kmc_pre}" >> "$FULL_LIST"
    done
    shopt -u nullglob
fi

# every listed accession must have a database on disk
while read -r sid; do
    [[ -z "$sid" ]] && continue
    [[ -e "${DB_DIR}/${sid}.kmc_pre" ]] || die "no KMC db for accession '${sid}' in ${DB_DIR}"
done < "$FULL_LIST"

n_all=$(grep -vc '^[[:space:]]*$' "$FULL_LIST" || true)
(( n_all >= 2 )) || die "need at least 2 accessions (found ${n_all})."
log "accessions: ${n_all}"

# ---- 1. mask pool (which accessions DEFINE core/variable) ------------------
if [[ "$MASK_POOL" == "all" ]]; then
    cp "$FULL_LIST" "$MASK_HEADER_FILE"
else
    # sizes needed to split small/large; compute if not supplied
    if [[ -z "$SIZES_FILE" ]]; then
        SIZES_FILE="${OUT_DIR}/accession_sizes.tsv"
        log "computing per-accession k-mer counts for pool selection (parallel=${PAR})..."
        echo -e "sample\tn_kmers" > "$SIZES_FILE"
        export DB_DIR
        count_size() { printf '%s\t%s\n' "$1" "$(count_kmers "${DB_DIR}/$1")"; }
        export -f count_size
        grep -v '^[[:space:]]*$' "$FULL_LIST" \
            | xargs -P "$PAR" -I{} bash -c 'count_size "$@"' _ {} >> "$SIZES_FILE"
    fi
    [[ -e "$SIZES_FILE" ]] || die "--sizes required/uncomputable for mask-pool=${MASK_POOL}"

    if [[ -n "$MASK_POOL_CUTOFF" ]]; then
        mask_cutoff="$MASK_POOL_CUTOFF"
    else
        mask_cutoff=$(awk -F'\t' 'NR>1{print $2}' "$SIZES_FILE" | sort -n \
            | awk '{a[NR]=$1} END{ if(NR==0){print 0} else if(NR%2){print a[(NR+1)/2]} else {print int((a[NR/2]+a[NR/2+1])/2)} }')
    fi
    awk -F'\t' -v c="$mask_cutoff" -v pool="$MASK_POOL" \
        'NR>1 { keep=(pool=="small")?($2<=c):($2>=c); if(keep) print $1 }' \
        "$SIZES_FILE" > "${MASK_HEADER_FILE}.sel"
    # keep original list order
    grep -Fxf "${MASK_HEADER_FILE}.sel" "$FULL_LIST" > "$MASK_HEADER_FILE" || true
    rm -f "${MASK_HEADER_FILE}.sel"
    log "mask-pool=${MASK_POOL}: cutoff=${mask_cutoff} k-mers"
fi

n_mask=$(grep -vc '^[[:space:]]*$' "$MASK_HEADER_FILE" || true)
if (( n_mask < 2 )); then
    warn "mask-pool='${MASK_POOL}' selected ${n_mask} accession(s); falling back to all ${n_all}."
    cp "$FULL_LIST" "$MASK_HEADER_FILE"
    n_mask="$n_all"
fi

# core threshold: k-mer in >= core_min of the pool is "core" (excluded)
core_min=$(awk -v n="$n_mask" -v f="$CORE_FREQ_FRAC" 'BEGIN{v=int(n*f); if(v<1)v=1; print v}')
log "mask defined over ${n_mask}/${n_all} accession(s) (pool=${MASK_POOL})"
log "core threshold: present in >= ${core_min} of ${n_mask} accession(s) is excluded"

bin_dir="${OUT_DIR}/bin_presence"
freq_cfg="${OUT_DIR}/kmc_freq.config"
freq_db="${OUT_DIR}/panel_freq"
mkdir -p "$bin_dir"

# ---- 2a. binarise each pool accession (count -> presence=1), in parallel ---
binarise_one() {
    local sid="$1"
    kmc_tools transform "${DB_DIR}/${sid}" set_counts 1 "${bin_dir}/${sid}" >/dev/null 2>&1
}
export -f binarise_one
export DB_DIR bin_dir
log "binarising ${n_mask} accessions (set_counts 1, parallel=${PAR})..."
grep -v '^[[:space:]]*$' "$MASK_HEADER_FILE" \
    | xargs -P "$PAR" -I{} bash -c 'binarise_one "$@"' _ {} \
    || die "a set_counts worker failed"

while read -r sid; do
    [[ -z "$sid" ]] && continue
    [[ -e "${bin_dir}/${sid}.kmc_pre" ]] || die "binarised db missing for ${sid}"
done < "$MASK_HEADER_FILE"

# ---- 2b. sum presence across accessions -> per-k-mer occurrence count -------
echo "INPUT:" > "$freq_cfg"
i=1
declare -a bsets
while read -r sid; do
    [[ -z "$sid" ]] && continue
    echo "  s${i} = ${bin_dir}/${sid}" >> "$freq_cfg"
    bsets+=("s${i}")
    i=$((i+1))
done < "$MASK_HEADER_FILE"
echo "OUTPUT:" >> "$freq_cfg"
sumexpr=$(IFS=+; echo "${bsets[*]}")
echo "  ${freq_db} = ${sumexpr}" >> "$freq_cfg"
echo "OUTPUT_PARAMS:" >> "$freq_cfg"
# Cap -cs at 65535 (uint16 max): -cs above that fails; n_mask+1 preserves full
# dynamic range below the cap and also covers uint8 overflow (n_mask > 255).
cs_cap=$(( (n_mask + 1) < 65535 ? (n_mask + 1) : 65535 ))
echo "  -ci1 -cs${cs_cap}" >> "$freq_cfg"

log "summing occurrence counts across accessions (kmc_tools complex)..."
kmc_tools complex "$freq_cfg" || die "kmc_tools complex failed"

# ---- 2c. reduce to the variable set = occurrence in [1, core_min-1] ---------
# Guard cx against 0: on a tiny pool core_min can be 1, and -cx0 is invalid for
# kmc (cx must be >= 1 and >= ci), which would fail the whole build.
cx_cap=$(( core_min - 1 )); (( cx_cap < 1 )) && cx_cap=1
kmc_tools transform "$freq_db" -ci1 -cx${cx_cap} reduce "$VAR_DB" \
    || die "kmc_tools reduce failed"
[[ -e "${VAR_DB}.kmc_pre" ]] || die "variable mask not produced"

nvar=$(count_kmers "$VAR_DB")
log "|variable set| = ${nvar} k-mers -> ${VAR_DB}"

# ---- 3. per-accession variable k-mer counts (na_var), in parallel ----------
# Computed over the FULL list (not just the pool): downstream scoring needs a
# na_var for every accession, whether or not it helped define the mask.
if (( VAR_SIZES )); then
    navar_dir="${OUT_DIR}/tmp_navar"
    mkdir -p "$navar_dir"
    navar_one() {
        local sid="$1"
        local tmpv="${OUT_DIR}/tmp_var_${sid}"
        local cvar=0
        if kmc_tools simple "${DB_DIR}/${sid}" "$VAR_DB" intersect "$tmpv" >/dev/null 2>&1; then
            cvar=$(count_kmers "$tmpv")
            rm -f "${tmpv}.kmc_pre" "${tmpv}.kmc_suf"
        fi
        printf '%s\t%s\n' "$sid" "$cvar" > "${navar_dir}/${sid}.cnt"
    }
    export -f navar_one
    export DB_DIR VAR_DB OUT_DIR navar_dir
    log "counting per-accession variable k-mers (na_var, parallel=${PAR})..."
    grep -v '^[[:space:]]*$' "$FULL_LIST" \
        | xargs -P "$PAR" -I{} bash -c 'navar_one "$@"' _ {}

    echo -e "sample\tn_kmers_var" > "$EXISTING_SIZES_VAR"
    while read -r sid; do
        [[ -z "$sid" ]] && continue
        if [[ -e "${navar_dir}/${sid}.cnt" ]]; then
            cat "${navar_dir}/${sid}.cnt"
        else
            printf '%s\t0\n' "$sid"
        fi
    done < "$FULL_LIST" >> "$EXISTING_SIZES_VAR"
    rm -rf "$navar_dir"
    log "na_var -> ${EXISTING_SIZES_VAR}"
fi

# ---- cleanup intermediates -------------------------------------------------
rm -rf "$bin_dir"
rm -f "$freq_cfg" "${freq_db}.kmc_pre" "${freq_db}.kmc_suf"
[[ -n "$LIST_FILE" ]] || rm -f "$FULL_LIST"

log "done. mask: ${VAR_DB}.{kmc_pre,kmc_suf}"
