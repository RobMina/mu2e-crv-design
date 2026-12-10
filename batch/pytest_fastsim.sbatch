#!/bin/bash
#SBATCH --no-requeue
#SBATCH -J crvdesign_pytest
# Run the crvdesign tests, including the ones marked `fastsim`, inside the mu2e-fastsim container, once per float
# precision of the simulation (MU2EFS_DEVICE_FLOAT=float64 and float32).
#
# Site settings come from the environment (batch/site.env.example), the account and the request from the command line:
#   source site.env
#   sbatch -A "$CRVDESIGN_ACCOUNT" -p standard -c 1 --mem=2G -t 0:05:00 batch/pytest_fastsim.sbatch [pytest args]
# Measured 2026-12-10 (all six studies, both precisions, 129 tests each): elapsed 58 s, MaxRSS 1.0 GB on 1 core.
# CPU only (JAX_PLATFORMS=cpu); with a GPU request (--gres=gpu:1) set PLATFORM=cuda.
set -u
: "${CRVDESIGN_SIF:?path of the mu2e-fastsim apptainer image}"
: "${FASTSIM_SRC:?path of a mu2e-fastsim checkout at the commit in docs/README.md}"
: "${CRVDESIGN_SRC:?path of this repository}"
BINDS=()
IFS=, read -ra _B <<< "${CRVDESIGN_BIND:-}"
for b in ${_B[@]+"${_B[@]}"}; do BINDS+=(-B "$b"); done
command -v apptainer >/dev/null 2>&1 || module load apptainer
NV=""; [ "${PLATFORM:-cpu}" = cuda ] && NV=--nv
PP="$CRVDESIGN_SRC:$FASTSIM_SRC/core:$FASTSIM_SRC/crv${EXTRA_PYTHONPATH:+:$EXTRA_PYTHONPATH}"
rc=0
for FL in float64 float32; do
  echo "== MU2EFS_DEVICE_FLOAT=$FL"
  apptainer exec $NV --cleanenv ${BINDS[@]+"${BINDS[@]}"} --pwd "$CRVDESIGN_SRC" \
    --env "PYTHONPATH=$PP,JAX_PLATFORMS=${PLATFORM:-cpu},XLA_PYTHON_CLIENT_PREALLOCATE=false,OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1},MU2EFS_DEVICE_FLOAT=$FL,PYTHONDONTWRITEBYTECODE=1,MPLBACKEND=Agg" \
    "$CRVDESIGN_SIF" python -m pytest -ra -q -p no:cacheprovider "$@" || rc=1
done
echo "exit $rc elapsed ${SECONDS}s"
exit $rc
