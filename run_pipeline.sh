#!/bin/bash
set -e

if [ -f .env ]; then
  export $(cat .env | xargs)
fi

# Defaults (env / .env can set these; CLI flags below override)
export PIPELINE_VERSION="${PIPELINE_VERSION:-current}"
# default_block_list.csv keeps side-release studies (e.g. skin-consortium-*) out of main runs
export BLOCK_LIST="${BLOCK_LIST:-/home/pipeline/pipeline_steps/data/default_block_list.csv}"
export ALLOW_LIST="${ALLOW_LIST:-}"
SKIP_IDENTIFY=false

# Parse CLI: --version / -v, --block-list / --block_list, --allow-list / --allow_list, --skip-identify - removed from
# args passed to snakemake
# --allow-list cuts a side release in compile_results.R only. latest/ is only updated for the current version
# --skip-identify keeps an existing studies_to_process.tsv (e.g. from scripts/requeue_studies_for_full_extraction.R)
SNAKEMAKE_ARGS=()
while [ $# -gt 0 ]; do
  case "$1" in
    --version|-v)
      if [ -z "${2:-}" ]; then
        echo "ERROR: $1 requires a value" >&2
        exit 1
      fi
      export PIPELINE_VERSION="$2"
      shift 2
      ;;
    --block-list|--block_list)
      if [ -z "${2:-}" ]; then
        echo "ERROR: $1 requires a value" >&2
        exit 1
      fi
      export BLOCK_LIST="$2"
      shift 2
      ;;
    --allow-list|--allow_list)
      if [ -z "${2:-}" ]; then
        echo "ERROR: $1 requires a value" >&2
        exit 1
      fi
      export ALLOW_LIST="$2"
      shift 2
      ;;
    --skip-identify)
      SKIP_IDENTIFY=true
      shift
      ;;
    *)
      SNAKEMAKE_ARGS+=("$1")
      shift
      ;;
  esac
done

snakemake_log=$DATA_DIR/pipeline_metadata/logs/snakemake.log
mkdir -p $(dirname $snakemake_log)

export IMAGE=docker://mrcieu/genotype-phenotype-map:1.1.0
# The R steps are single threaded (MKL threads made no difference to imputation or susie). Unset, MKL (LD_PRELOADed in
# the image) uses up to 64 threads per BLAS call, data.table 128 and RcppParallel 256, too many with ~200 jobs running
export APPTAINER_VARS="--nv -B /local-scratch -B /projects -B /local-scratch/tmp:/tmp -B /home/$(whoami) -B $(pwd):/home/pipeline --env PIPELINE_VERSION=$PIPELINE_VERSION --env BLOCK_LIST=$BLOCK_LIST --env ALLOW_LIST=$ALLOW_LIST --env VROOM_THREADS=1 --env MKL_NUM_THREADS=1 --env OPENBLAS_NUM_THREADS=1 --env R_DATATABLE_NUM_THREADS=4 --env RCPP_PARALLEL_NUM_THREADS=1 --pwd /home/pipeline "

echo "Start time $(date)"
echo "PIPELINE_VERSION=$PIPELINE_VERSION BLOCK_LIST=${BLOCK_LIST:-<empty>} ALLOW_LIST=${ALLOW_LIST:-<empty>}"
if [[ "$SKIP_IDENTIFY" == true ]]; then
  echo "Skipping identify_studies_to_process.R, using the existing studies_to_process.tsv" &> $snakemake_log
else
  apptainer run $APPTAINER_VARS $IMAGE Rscript pipeline_steps/identify_studies_to_process.R &> $snakemake_log
fi
echo "-----" &>> $snakemake_log

NUM_STUDIES=$(wc -l < ${DATA_DIR}/pipeline_metadata/studies_to_process.tsv)
if [[ $NUM_STUDIES == 0 ]]; then
  echo 'Nothing to process, exiting.'
  exit 0
#elif [[ $NUM_STUDIES -gt 250000 ]]; then
#  echo 'ERROR: too many studies to ingest at one time.  This will drastically slow down snakemake, consider splitting studies into smaller chunks'
#  exit 0
fi

# Detect "clean" in any remaining snakemake arg (same idea as before when first arg was clean)
CLEAN_RUN=false
for a in "${SNAKEMAKE_ARGS[@]}"; do
  if [[ "$a" =~ clean ]]; then
    CLEAN_RUN=true
    break
  fi
done

if [[ "$CLEAN_RUN" == true ]]; then
  echo "Cleaning up leftover intermediate files from previous run"
  set +e
  rm $DATA_DIR/ld_blocks/*/*/*/*_complete
  set -e
  # Drop args that mention clean from snakemake invocation
  FILTERED=()
  for a in "${SNAKEMAKE_ARGS[@]}"; do
    if [[ ! "$a" =~ clean ]]; then
      FILTERED+=("$a")
    fi
  done
  SNAKEMAKE_ARGS=("${FILTERED[@]}")
fi

apptainer run $APPTAINER_VARS $IMAGE snakemake --profile ./ "${SNAKEMAKE_ARGS[@]}" &>> $snakemake_log

apptainer run $APPTAINER_VARS $IMAGE bash -c "cd scripts && Rscript cleanup_empty_study_directories.R" &>> $snakemake_log

# rm $DATA_DIR/pipeline_metadata/studies_to_process.tsv
echo "End time $(date)"
