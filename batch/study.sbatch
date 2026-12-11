#!/bin/bash
#SBATCH --no-requeue
#SBATCH -J crvdesign_study
# One study job: `python -m MODULE ARGS...` (crvdesign.scan, crvdesign.studies.history.scan,
# crvdesign.studies.offset.plane_scan, crvdesign.studies.offset_patterns.ends, ...) inside the mu2e-fastsim container,
# CPU only, with the kit job's environment: the Run 2 lookup tables (crvdesign.kit.task.TABLES) fetched from the
# public CVMFS repository into node-local scratch, deleted on exit; the muon sample checked against its sha256 first.
#
# Site settings come from the environment (batch/site.env.example), the account and the request from the command line:
#   source site.env
#   sbatch -A "$CRVDESIGN_ACCOUNT" -p standard -c 2 --mem=10G -t 1:00:00 batch/study.sbatch crvdesign.scan \
#       --out "$CRVDESIGN_WORK/offset_patterns/k3" --muons "$CRVDESIGN_SAMPLE" --lookup-dir @LOOKUP@ ...
# An argument @LOOKUP@ is replaced by the tables' directory. Size the request from the study README's measured cost.
set -u
: "${CRVDESIGN_SIF:?path of the mu2e-fastsim apptainer image}"
: "${FASTSIM_SRC:?path of a mu2e-fastsim checkout at the commit in docs/README.md}"
: "${CRVDESIGN_SRC:?path of this repository}"
[ $# -ge 1 ] || { echo "usage: study.sbatch MODULE [ARGS...]"; exit 2; }
MODULE=$1; shift
BINDS=()
IFS=, read -ra _B <<< "${CRVDESIGN_BIND:-}"
for b in ${_B[@]+"${_B[@]}"}; do BINDS+=(-B "$b"); done
command -v apptainer >/dev/null 2>&1 || module load apptainer
if [ -n "${CRVDESIGN_SAMPLE:-}" ] && [ -n "${CRVDESIGN_SAMPLE_SHA256:-}" ]; then
  echo "$CRVDESIGN_SAMPLE_SHA256  $CRVDESIGN_SAMPLE" | sha256sum -c - > /dev/null \
    || { echo "sample $CRVDESIGN_SAMPLE does not match CRVDESIGN_SAMPLE_SHA256"; exit 3; }
fi
L=$(mktemp -d "${TMPDIR:-/tmp}/crvdesign_tables.XXXXXX") || exit 3
chmod 700 "$L"
trap 'rm -rf "$L"' EXIT
PP="$CRVDESIGN_SRC:$FASTSIM_SRC/core:$FASTSIM_SRC/crv${EXTRA_PYTHONPATH:+:$EXTRA_PYTHONPATH}"
T() { apptainer exec --cleanenv ${BINDS[@]+"${BINDS[@]}"} -B "$L" --pwd "$CRVDESIGN_SRC" \
        --env "PYTHONPATH=$PP,JAX_PLATFORMS=cpu,OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1},CRVFS_LOOKUP_DIR=$L,PYTHONDONTWRITEBYTECODE=1,MPLBACKEND=Agg" \
        "$CRVDESIGN_SIF" "$@"; }
TABLES=$(T python -c "from crvdesign.kit.task import TABLES; print(' '.join(TABLES))") || exit 3
for f in $TABLES; do
  T python -m mu2efastsim.cvmfsget mu2e.opensciencegrid.org "/DataFiles/CRVConditions/v6_0/$f" "$L/$f" > /dev/null \
    || { echo "fetch $f failed"; exit 3; }
done
ARGS=()
for a in "$@"; do [ "$a" = @LOOKUP@ ] && ARGS+=("$L") || ARGS+=("$a"); done
echo "module $MODULE crvdesign $(git -C "$CRVDESIGN_SRC" rev-parse --short HEAD 2>/dev/null) fastsim $(git -C "$FASTSIM_SRC" rev-parse --short HEAD 2>/dev/null) cpus ${SLURM_CPUS_PER_TASK:-1}"
T python -m "$MODULE" ${ARGS[@]+"${ARGS[@]}"}
rc=$?
echo "exit $rc elapsed ${SECONDS}s"
exit $rc
