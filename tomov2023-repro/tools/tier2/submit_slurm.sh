#!/bin/bash
# Submit the whole tier-2 pipeline (BIDS BOLD + shipped model outputs -> figure-source files -> figures)
# as a Slurm dependency graph. Each job calls tools/tier2/run_stage.sh (see there for the environment).
#
#   export TOMOV2023_DATASET=/path/ds004323 TOMOV2023_WORK_DIR=/scratch/tomov2023_t2
#   tools/get_spm12.sh                                         # backend matlab (default)
#   # or: export TOMOV2023_BACKEND=apptainer TOMOV2023_IMAGE=/path/tomov2023-repro.sif
#   tools/tier2/submit_slurm.sh -p <partition> [-s 1-32] [-m 10] [--stages "preproc glm ..."] [--dry-run]
#
#   -s  subject array spec (default 1-32). Group stages (con, agg, rois, bic, ...) always use the
#       subjects present; run them only once every subject has finished (that is what the
#       dependencies enforce when all stages are submitted together).
#   -m  max concurrent array tasks per stage (default 10)
#   --stages  subset, in any order; dependencies are added only between stages submitted together
#   -A <account>, -x "<extra sbatch args>"
#
# Stages (approximate cost per subject-task on one core; total ~450 core-hours, peak ~1 TB scratch
# only if every subject's preprocessed data and GLMs coexist, which they do by design: ~25 GB/subject):
#   preproc    array  repro_t2_preproc(s)                                ~1.5 h, 12 GB RAM
#   glm        array  12 first-level GLMs                                 ~3-5 h,  8 GB
#   gpfit      array  8 whole-brain GP fits (fast=1)                     ~4 h,   24 GB
#   gpbygame   array  3 models x 6 games GP fits                          ~2 h,   24 GB
#   yhat       array  5 saveYhat GP fits, each -> per-subject PETHs -> fit deleted   ~4 h, 32 GB
#   con        2 jobs (GLM 102, 196 group contrasts)                     ~40 min, 12 GB
#   peths      BOLD PETHs (32 subjects) + merge of the per-subject GP PETHs          ~2 h, 16 GB
#   agg        group GP t-maps                                           ~1 h,   24 GB
#   rois       GP ROI fractions                                          ~2 h,   16 GB
#   group      BIC/BMS, S6 betas, Fig 7 tables, S8A/B, S5, Fig 2C/S1A      ~5 h,   16 GB
#   figures    make_figures('all') against the regenerated files         ~1 h,    8 GB
set -euo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
RUN="$HERE/run_stage.sh"
PART=""; SUBJ="1-32"; MAXPAR=10; ACCT=""; EXTRA=""; DRY=0
STAGES="preproc glm gpfit gpbygame yhat con peths agg rois group figures"
while [ $# -gt 0 ]; do
  case $1 in
    -p) PART=$2; shift 2;; -s) SUBJ=$2; shift 2;; -m) MAXPAR=$2; shift 2;; -A) ACCT=$2; shift 2;;
    -x) EXTRA=$2; shift 2;; --stages) STAGES=$2; shift 2;; --dry-run) DRY=1; shift;;
    -h|--help) sed -n '2,32p' "$0"; exit 0;;
    *) echo "unknown option $1" >&2; exit 2;;
  esac
done
: "${TOMOV2023_DATASET:?}"; : "${TOMOV2023_WORK_DIR:?}"
LOG=$TOMOV2023_WORK_DIR/logs; mkdir -p "$LOG"
COMMON=(--export=ALL -c 1 ${PART:+-p $PART} ${ACCT:+-A $ACCT} $EXTRA)
declare -A JID
has() { [[ " $STAGES " == *" $1 "* ]]; }
dep() {  # dep <type> <stage>... -> --dependency string for the stages that were submitted
  local t=$1; shift; local d=""
  for s in "$@"; do [ -n "${JID[$s]:-}" ] && d="$d:${JID[$s]}"; done
  [ -n "$d" ] && echo "--dependency=$t$d" || true
}
sub() {  # sub <stage> <mem> <time> <array|-> <dependency|""> <matlab statement; S = subject id>
  local name=$1 mem=$2 time=$3 arr=$4 dp=$5 cmd=$6 a=()
  [ "$arr" != "-" ] && a=(--array="$arr%$MAXPAR")
  local wrap="'$RUN' \"$cmd\""
  if [ $DRY = 1 ]; then echo "[dry-run] $name mem=$mem t=$time ${a[*]:-} $dp :: $cmd" >&2; echo "DRY_$name"; return; fi
  sbatch --parsable "${COMMON[@]}" -J "t2_$name" --mem "$mem" -t "$time" "${a[@]}" $dp \
         -o "$LOG/${name}_%A_%a.out" --wrap "$wrap"
  sleep 1   # pace submissions
}
GLMS="[1 9 102 103 104 105 106 109 120 121 122 196]"
FITS="{'EMPA_theory','EMPA_sprite','EMPA_interaction','EMPA_termination','EMPA_theory_noproject','game_noproject','PCA','VAE_e1k'}"
YHAT="{'EMPA_theory_Yhat','GP'; 'EMPA_sprite_Yhat','GP_sprite'; 'EMPA_interaction_Yhat','GP_interaction'; 'EMPA_termination_Yhat','GP_termination'; 'EMPA_theory_Yhat_2022',{'GP_Brodmann','GP_AAL3v1_neuron'}}"
PSETS="{'GP','GP_sprite','GP_interaction','GP_termination','GP_Brodmann','GP_AAL3v1_neuron'}"
SUBJ_M="[$(echo $SUBJ | sed 's/-/:/')]"

has preproc  && JID[preproc]=$(sub preproc 12G 0-04:00 "$SUBJ" "" "repro_t2_preproc(S)")
has glm      && JID[glm]=$(sub glm 8G 0-10:00 "$SUBJ" "$(dep aftercorr preproc)" "repro_t2_glm($GLMS, S)")
has gpfit    && JID[gpfit]=$(sub gpfit 24G 0-08:00 "$SUBJ" "$(dep aftercorr glm)" \
  "p=$FITS; for i=1:numel(p), repro_t2_gp_fit(S, p{i}); end")
has gpbygame && JID[gpbygame]=$(sub gpbygame 24G 0-06:00 "$SUBJ" "$(dep aftercorr glm)" \
  "repro_t2_env(); g=get_game_names_ordered(S); p={'EMPA_theory_bygame','PCA_bygame','VAE_bygame'}; for i=1:numel(g), for j=1:numel(p), repro_t2_gp_fit(S, p{j}, g{i}); end, end")
has yhat     && JID[yhat]=$(sub yhat 32G 0-08:00 "$SUBJ" "$(dep aftercorr glm)" \
  "Y=$YHAT; for i=1:size(Y,1), f=repro_t2_gp_fit(S, Y{i,1}); q=cellstr(Y{i,2}); for k=1:numel(q), repro_t2_peths(q{k}, S); end, delete(f); end")
has con      && JID[con]=$(sub con 12G 0-02:00 - "$(dep afterok glm)" "repro_t2_con(102); repro_t2_con(196)")
has peths    && JID[peths]=$(sub peths 16G 0-04:00 - "$(dep afterok glm yhat)" \
  "repro_t2_peths('BOLD'); q=$PSETS; for k=1:numel(q), repro_t2_merge_peths(q{k}, $SUBJ_M, true); end")
has agg      && JID[agg]=$(sub agg 24G 0-02:00 - "$(dep afterok gpfit)" \
  "p={'EMPA_theory','EMPA_theory_noproject','game_noproject','PCA','VAE_e1k'}; for i=1:numel(p), repro_t2_agg_gp(p{i}); end")
has rois     && JID[rois]=$(sub rois 16G 0-03:00 - "$(dep afterok gpfit gpbygame)" \
  "repro_t2_gp_rois('neuron','AAL2_GP_EMPA2'); repro_t2_gp_rois('neuron','AAL2_GP_EMPA2_grouped'); repro_t2_gp_rois('by_game','AAL2_GP_EMPA2_grouped'); repro_t2_gp_rois('approachavoid','AAL2_GP_EMPA2_grouped'); repro_t2_gp_rois('s4c','AAL2_GP_EMPA2_grouped')")
has group    && JID[group]=$(sub group 16G 0-08:00 - "$(dep afterok glm)" \
  "repro_t2_glm_bic_bms(); repro_t2_confirmatory_betas(); repro_t2_tetrad_betas(); repro_t2_corr_hrr(); repro_t2_learning(); repro_t2_behavior()")
has figures  && JID[figures]=$(sub figures 8G 0-02:00 - "$(dep afterok con peths agg rois group)" \
  "repro_t2_link_tier1(); make_figures()")

for s in $STAGES; do echo "$s ${JID[$s]:-not submitted}"; done | tee "$LOG/submitted_$(date +%Y%m%d_%H%M%S).txt"
