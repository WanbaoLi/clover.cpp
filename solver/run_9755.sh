#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")/.."

export PATH="/public2/software/mpi/openmpi/4.1.4/gnu/bin:$PATH"
solver=build/epyc9755/clover-solve
if [[ ! -x $solver ]]; then solver=build/clover-solve; fi
solver=${CLOVER_SOLVER:-$solver}
if [[ ! -x $solver ]]; then
  echo "Cannot run $solver. Build with ./build.sh first." >&2
  exit 2
fi
if [[ ${1:-} == --help ]]; then exec "$solver" --help; fi
if [[ $(nproc) != 256 || $(lscpu -p=NODE | grep -v '^#' | sort -u | wc -l) != 8 ]]; then
  echo "The 9755 launcher needs all 256 physical cores across eight NUMA domains." >&2
  exit 2
fi

args=("$@")
declare -A given=()
for ((i=0; i<$#; ++i)); do
  case ${args[i]} in
    --lattice|--method|--precision|--threads|--grid|--sap-block|--nvec|--setup-steps|--gcr-restart|--tol|--accept)
      given["${args[i]}"]=${args[i+1]:-}
      ;;
  esac
done

shape=${given[--lattice]:-}
method=${given[--method]:-auto}
threads=${given[--threads]:-16}
case $threads in
  1|2|4|8|16|32) ;;
  *) echo "Use --threads 1, 2, 4, 8, 16 or 32." >&2; exit 2 ;;
esac
ranks=$((256 / threads))
ppr=$((ranks / 8))
defaults=()
if [[ ! ${given[--threads]+set} ]]; then defaults+=(--threads "$threads"); fi
if [[ $shape == 24,24,24,64 && ( $method == mg || $method == auto ) ]]; then
  if (( ranks <= 32 )) && [[ ! ${given[--grid]+set} && ! ${given[--sap-block]+set} ]]; then
    defaults+=(--grid "1,1,2,$((ranks / 2))" --sap-block 4,4,4,4)
  fi
  if [[ ! ${given[--nvec]+set} ]]; then defaults+=(--nvec 24); fi
  if [[ ! ${given[--setup-steps]+set} ]]; then defaults+=(--setup-steps 2); fi
  if [[ ! ${given[--gcr-restart]+set} ]]; then defaults+=(--gcr-restart 32); fi
fi
if [[ ! ${given[--tol]+set} && ! ${given[--accept]+set} ]]; then
  tol=1e-9
  if [[ ${given[--precision]:-double} == single ]]; then tol=1e-6; fi
  defaults+=(--tol "$tol" --accept "$tol")
fi

export OMP_WAIT_POLICY=${OMP_WAIT_POLICY:-ACTIVE}
export OMP_NUM_THREADS="$threads" OMP_PLACES=cores OMP_PROC_BIND=close OMP_DYNAMIC=false
exec mpirun -np "$ranks" --map-by "ppr:${ppr}:numa:PE=$threads" --bind-to core \
  --mca pml ob1 --mca btl self,vader "$solver" "${defaults[@]}" "$@"
