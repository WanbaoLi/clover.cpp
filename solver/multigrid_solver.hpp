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

// 对外接口只用普通场；精度打包方式和 MG 层级如何存储都藏在实现里。
class MultigridSolver {
public:
    virtual ~MultigridSolver() = default;
    virtual MultigridResult solve(Field_F &solution, const Field_F &source, bool profile,
                                  int rhs) = 0;
    virtual std::vector<MultigridResult> solve_batch(std::vector<Field_F *> &solutions,
                                                     const std::vector<const Field_F *> &sources) = 0;
    std::vector<int> block;
    double operator_error = 0;
    double setup_seconds = 0;
};

std::vector<int> multigrid_packing(const SolveOptions &options);
std::unique_ptr<MultigridSolver> make_multigrid_solver(const SolveOptions &options,
                                                       const Parameters &parameters, Field_G &gauge,
                                                       Fopr &reference, Field_F &source,
                                                       Field_F &solution, Field_F &scratch);
