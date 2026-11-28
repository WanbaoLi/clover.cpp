#pragma once

#include "operator/fopr.h"
#include <memory>
#include <vector>

class Field_F;
class Field_G;
class Parameters;
struct SolveOptions;

struct MultigridResult {
    int applications = 0;
    int iterations = 0;
    double relative_residual = 0;
    double seconds = 0;
};

// The public interface uses ordinary fields. Only the implementation knows
// how the selected precision is packed or how the MG hierarchy is stored.
class MultigridSolver {
  public:
    virtual ~MultigridSolver() = default;
    virtual MultigridResult solve(Field_F &solution, const Field_F &source, bool profile,
                                  int rhs) = 0;
    std::vector<int> block;
    double operator_error = 0;
    double setup_seconds = 0;
};

std::vector<int> multigrid_packing(const SolveOptions &options);
std::unique_ptr<MultigridSolver> make_multigrid_solver(const SolveOptions &options,
                                                       const Parameters &parameters, Field_G &gauge,
                                                       Fopr &reference, Field_F &source,
                                                       Field_F &solution, Field_F &scratch);
