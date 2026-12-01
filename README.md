# clover.cpp

CPU package based on Bridge++ 2.1.3 for Wilson–Clover propagator solves and HMC
configuration generation. Build on ITP node5001 with Open MPI 4.1.4, GCC,
CMake and Ninja.

中文阅读指南见 [docs/阅读指南.md](docs/阅读指南.md)。它给出文件地图、调用链、术语表和推荐阅读顺序；
`references/` 是第三方参考实现，已在 VS Code 中隐藏。

```bash
./build.sh
```

On a 9755 node, the build script selects AVX-512. With ITP's Conda GCC and
Open MPI it builds the Zen 5-tuned binaries into
`build/epyc9755/`. The solver launcher picks that build automatically.

## cfg3000 point-source propagator

From the repository root on node5001, run this command for source column 0
(spin 0, color 0). Use a new output directory for each run.

```bash
cfg="$HOME/Configure_clover/beta6.20_mu-0.2790_ms-0.2400_L24x64/beta6.20_mu-0.2790_ms-0.2400_L24x64_cfg_3000.lime"

solver/run_9755.sh --method mg --lattice 24,24,24,64 --gauge "$cfg" --source point --position 0,0,0,0 --rhs 0 \
  --mass -0.279 --csw 1.160678675188 --rho 0.125 \
  --precision double --tol 1e-9 --accept 1e-9 --fields full --output build/prop-cfg3000
```

The 9755 launcher defaults to 16 MPI ranks and 16 OpenMP threads per rank,
with two ranks per NUMA domain. For MG on 24³×64 it uses grid 1×1×2×8,
4×4×4×4 SAP blocks, 24 setup vectors, two setup refinement steps, and a
GCR restart length of 32. Pass `--threads 32` to the launcher for one
MPI rank per NUMA domain (8 ranks total, grid 1×1×2×4).

Use `--rhs all` to compute all 12 columns. Check `columns.tsv` for
`independent_relative` and `accepted`. A successful output includes
`COMPLETE` and the per-rank FP64 field files.

## MG timing

### C24P34 cfg20000 wall-source benchmark

Run `tests/benchmark_mg_c24p34.sh` on node5001. The gauge is stored in
`$HOME/Configure_clover/beta6.20_mu-0.2770_ms-0.2310_L24x64/` and was copied
from the Kunshan ensemble. SHA-256 is
`47969c7fe9b4a4716d5eab40e5a1dbdaef09abdb055934000e034a99d20d2d30`.

The light-quark run follows the C24P34 entry in the supplied PyQUDA input:
24³×64, mass -0.277, Clover coefficient 1/0.951479³, one stout step at
rho 0.125, antiperiodic time, t=0 wall source, at most 1000 outer iterations. The script uses SAP blocks 4×4×4×4,
24 Bridge++ setup vectors, two refinement steps and four smoothing sweeps. The default outer solver is GCR. All twelve columns share one MG
hierarchy. Results are under `build/mg-c24p34-gcr.*/`.

The benchmark reports MG setup, solve, and end-to-end wall time for one and
twelve columns at both precisions. Pass single
or double to run one precision. The FP32 and FP64 true residual limits are 1e-6
and 1e-9. The independent check uses FP64 in both cases. For FP32 the recursive
stop threshold is 2.5e-7 to allow for rounding error.

## Wilson–Clover 2+1 ensemble generation

Use `build/bin/clover-hmc`, or `build/epyc9755/bin/clover-hmc` with the
Zen 5 build. It needs Python 3.9+
with NumPy and uses the MPI launcher available on PATH. Set CLOVER_HMC_PYTHON
to select an interpreter. To run one small test trajectory:

    build/bin/clover-hmc run --dims 2 2 2 2 --seed 1703 --tau 0.12 \
      --outer-steps 1 --inner-steps 1 --output build/hmc-smoke

The resume and export commands share the same checkpoint format. Use

    build/bin/clover-hmc run --chroma-restart /path/to/archive.lime \
      --light-solver mg-shared --strange-solver shared-joint --output build/hmc-replay

for the supported 24³×64 cfg3000 and 32³×64 cfg10000 Chroma archives.
The restart reads the embedded QDP++ seed, trajectory length, step counts,
Clover coefficient and gauge-action tadpole factor.

## CPU kernels and source layout

Use the same CMake targets for all three CPU modes.

- `general` (default) uses portable kernels.
- `avx512` compiles the portable kernels with AVX-512F and prefers 512-bit
  auto-vectorization. Run this build on an AVX-512F CPU.
- `sve512` uses ARM ACLE intrinsics. It requires an SVE2 toolchain and
  512-bit SVE vector length at runtime. It shares the 16-lane even-odd SAP
  smoother for 4⁴ blocks with the AVX-512 build.

Select a mode with `cmake -S . -B build -DCLOVER_QXS=avx512` or use the
corresponding value above. The selected ISA flags also apply to code that includes the packed kernel headers.

| Directory | Code |
| --- | --- |
| `src/field/` | Scalar and packed lattice fields, indexing and sources |
| `src/operator/` | Wilson–Clover operators and coarse/blocked variants |
| `src/solver/` | MG setup, SAP, GCR and scalar fallback |
| `src/force/`, `src/gauge/` | Fermion and gauge forces, action and stout smearing |
| `src/kernels/` | SIMD kernels, precision instantiations and selected backend headers |
| `src/io/`, `src/runtime/`, `src/math/` | ILDG I/O, MPI/OpenMP setup and shared numerical tools |

## Solver choices

The MG outer solver is restarted flexible GCR. The 9755 launcher uses restart length 32 for 24³×64.
The independent full-field residual is the acceptance criterion.
Auto layout uses scalar BiCGStab when the MPI grid cannot pack the MG levels.
Scalar and even-odd BiCGStab also support checkpoint and resume.

The HMC light-quark worker defaults to CG on the normal equation, with
optional MG correction via `clover-hmc run --light-solver mg`. Use
`--light-solver mg-reuse` to retain one hierarchy per light worker for a given
mass and tolerance. Pseudofermion refresh clears the cache. When the gauge
changes, the worker updates the fine operators and projects the new coarse
operator onto the retained basis. Use `--light-solver mg-shared` to keep that basis
when switching to an equal or heavier Hasenbusch mass. The destination mass
gets its own fine and coarse operators. Set `CLOVER_HMC_AFFINE_COARSE=1`
with `mg-shared` to test scaling the existing projected matrices when both
the gauge and basis are shared. This experimental option retains the
fine-grid true-residual check and defaults to off. A lighter encountered mass builds
a new basis. The strange-quark rational approximation uses multishift CG.
Use `--strange-solver shared-joint` to solve both sets of poles with one Krylov
sequence when a request needs both action and force. At 24^3 x 64 this uses
about 1.9 GiB more spinor storage across all ranks than `shared`. Each pole
still receives a true-residual check. Force-only requests and heatbath use
their usual single set of poles with either option.

For HMC with `mg-shared`, `CLOVER_HMC_BASIS_UPDATE_INTERVAL=4` refreshes
the retained low-mode basis after every fourth gauge change. This option
defaults to zero. Experiments can enable `CLOVER_HMC_AFFINE_COARSE=1`
at the same time. Use the same solver settings when resuming a timed run.

For the terminal two-flavor force with `mg-shared`,
`CLOVER_HMC_TERMINAL_PROJECTION_INTERVAL=4` allows the coarse preconditioner
to span up to four gauge changes between projections. The fine operators
and true-residual check use the current links. A low-mode basis update
forces a projection. The default is one gauge change per projection.

Set `CLOVER_HMC_MG_TERMINAL_GCR_RESTART=8` to try a shorter GCR restart
window for the terminal two-flavor solve. The default is 16, which is also
the window used for the Hasenbusch mass-ratio solves.

Set `CLOVER_HMC_TERMINAL_DIRAC_HISTORY=1` to reuse the two latest Dirac
solutions for the terminal two-flavor force, one per inverse. GCR checks
the initial residual using the current operator and falls back to a zero
initial guess if its norm is at least half the zero-start norm. The
solver keeps the original right-hand side for relative convergence
checks. The history is cleared during the heatbath.

`CLOVER_HMC_ARRAY_THREADS` sets the CPU threads used for the controller's
independent site ranges during momentum updates. The default is one thread.

## Editing in VS Code

The workspace uses four spaces for C, C++ and Python. In VS Code, the C/C++
extension reads the repository's ClangFormat settings.

## Reading the propagator code

1. `solver/solver_cli.hpp` parses the global lattice, MPI grid, quark mass,
   Clover coefficient, source and requested spin-color columns. In
   `solver/clover_solve.cpp`, `select_solver_and_grid` chooses a compatible
   grid and checks the local extents before allocating fields.
2. `src/io/ildg_io.cpp` finds the FP64 gauge payload and reads each rank's
   subarray. The ILDG data are big-endian, with four SU(3) link matrices
   per site. The reader unpacks them into a rank-local `Field_G`.
   `read_and_smear_gauge` applies one stout step using the requested rho.
3. The Wilson–Clover operator uses the smeared links, with a hopping term
   connecting nearest neighbors and a local Clover term built from gauge
   field strength. The spatial boundaries are periodic and the temporal
   fermion boundary is antiperiodic.
4. `solver/multigrid_solver.cpp` is the bridge to packed fields. It chooses
   FP32 or FP64 for the fine operator and outer GCR, checks that the packed
   operator agrees with the scalar FP64 operator, and builds the hierarchy
   once. Setup relaxes trial fields to find slowly converging components,
   orthonormalizes them in blocks and builds the coarse operator.
5. Each source column contains a point or wall source for one spin and
   color. GCR solves `D x = b`. Each MG correction restricts the residual
   to the coarse grid, solves there, prolongs the correction and applies
   the SAP smoother to the remaining fine-grid residual. Read
   `src/solver/asolver_GCR.h` for the outer iteration and
   `src/solver/aprecond_MG.cpp` for a correction step.
6. The driver calculates `||D x - b|| / ||b||` independently in FP64.
   Before writing output it multiplies the solution by `2*kappa`. The
   output includes per-column diagnostics and time-slice densities, with
   rank-local propagator fields if requested.
