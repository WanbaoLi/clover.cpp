#!/bin/bash
set -euo pipefail
export LC_ALL=C
cd "$(dirname "$0")/.."

repeats=${1:-1}
if (( $# > 1 )) || [[ ! $repeats =~ ^[1-9][0-9]*$ ]]; then
  echo "Usage: $0 [repeats]" >&2
  exit 2
fi

cfg24=${CLOVER_CFG24:-$HOME/Configure_clover/beta6.20_mu-0.2770_ms-0.2310_L24x64/beta6.20_mu-0.2770_ms-0.2310_L24x64_cfg_20000.lime}
cfg32=${CLOVER_CFG32:-$HOME/Configure_clover/beta6.20_mu-0.2790_ms-0.2400_L32x64/beta6.20_mu-0.2790_ms-0.2400_L32x64_cfg_10000.lime}
for cfg in "$cfg24" "$cfg32"; do
  if [[ ! -r $cfg ]]; then
    echo "Missing gauge file: $cfg" >&2
    exit 1
  fi
done

solver=${CLOVER_SOLVER:-build/epyc9755/clover-solve}
if [[ ! -x $solver && ! ${CLOVER_SOLVER+x} ]]; then solver=build/clover-solve; fi
if [[ ! -x $solver ]]; then
  echo "Cannot run $solver. Build with ./build.sh first." >&2
  exit 2
fi
export CLOVER_SOLVER="$(realpath "$solver")"
export OMP_WAIT_POLICY=${OMP_WAIT_POLICY:-ACTIVE}

mkdir -p build
out=$(mktemp -d build/mg-fp64-12rhs.XXXXXX)
{
  printf 'host\t%s\n' "$(hostname)"
  printf 'revision\t%s\n' "$(git rev-parse --short HEAD)"
  printf 'solver\t%s\n' "$CLOVER_SOLVER"
  printf 'solver_sha256\t%s\n' "$(sha256sum "$CLOVER_SOLVER" | cut -d ' ' -f1)"
  printf 'cfg24\t%s\ncfg32\t%s\n' "$cfg24" "$cfg32"
  printf 'omp_wait_policy\t%s\n' "$OMP_WAIT_POLICY"
} > "$out/provenance.tsv"
printf 'Results: %s/%s\n' "$PWD" "$out"
printf 'lattice\trepeat\tmpi\tomp\tgrid\touter_iters\tmax_true_residual\tmg_setup_s\tsolve_s\twall_s\n' | tee "$out/timing.tsv"
layouts=(8 16 32)

for ((rep=1; rep<=repeats; ++rep)); do
  for size in 24 32; do
    case $size in
      24) cfg=$cfg24; mass=-0.2770; csw=1.16092022578464 ;;
      32) cfg=$cfg32; mass=-0.2790; csw=1.1606789224 ;;
    esac
    # Rotate launch order to limit the effect of cache warmth and node drift.
    for ((i=0; i<3; ++i)); do
      ranks=${layouts[(i + rep - 1) % 3]}
      threads=$((256 / ranks))
      grid="1,1,2,$((ranks / 2))"
      result="$out/L${size}-r${rep}-${ranks}x$threads"
      if ! /usr/bin/time -o "$result.wall" -f '%e' solver/run_9755.sh \
        --method mg --lattice "$size,$size,$size,64" --gauge "$cfg" \
        --source wall --position 0,0,0,0 --rhs all --fields none \
        --mass "$mass" --csw "$csw" --rho 0.125 \
        --threads "$threads" --grid "$grid" --sap-block 4,4,4,4 \
        --nvec 24 --setup-steps 2 --smooth-iters 4 --gcr-restart 32 --mg-max-iters 1000 \
        --precision double --tol 1e-9 --accept 1e-9 \
        --output "$result" > "$result.log" 2>&1 || [[ ! -f $result/COMPLETE ]]; then
        echo "Solve failed. See $result.log" >&2
        exit 1
      fi

      if ! awk -F '\t' -v size="$size" -v rep="$rep" -v ranks="$ranks" \
        -v threads="$threads" -v grid="$grid" -v wall="$(cat "$result.wall")" '
          NR == FNR { if ($1 == "setup_seconds") { setup = $2; have_setup = 1 }; next }
          FNR == 1 { next }
          {
            if ($1 != count || $10 != 1 || $8 !~ /^[0-9.]+([eE][-+]?[0-9]+)?$/ || $8 + 0 > 1e-9)
              failed = 1
            if ($8 + 0 > residual) residual = $8 + 0
            iterations += $6
            solve += $9
            count++
          }
          END {
            if (failed || !have_setup || count != 12) exit 1
            printf "%dx64\t%d\t%d\t%d\t%s\t%d\t%.6e\t%.3f\t%.3f\t%.3f\n",
              size, rep, ranks, threads, grid, iterations, residual, setup, solve, wall
          }
        ' "$result/run.tsv" "$result/columns.tsv" | tee -a "$out/timing.tsv"; then
        echo "Validation failed. See $result/columns.tsv" >&2
        exit 1
      fi
    done
  done
done
