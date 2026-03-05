#pragma once

#include "types.hpp"
#include <functional>

namespace mac {

// Problem interface: returns [objective, gradient]
using ProblemFn = std::function<std::pair<double, Vector>(const Vector&)>;

// Linear program solver: given gradient, return vertex of feasible set
using LPSolverFn = std::function<Vector(const Vector&)>;

// Step size function: given (x, grad, direction, iteration) -> step_size
using StepSizeFn = std::function<double(const Vector&, const Vector&, 
                                        const Vector&, int)>;

// Frank-Wolfe optimizer
class FrankWolfe {
public:
    FrankWolfe(const FrankWolfeOptions& options = FrankWolfeOptions());
    
    // Solve optimization problem
    OptimizationResult solve(
        const Vector& x_init,
        ProblemFn problem,
        LPSolverFn lp_solver,
        StepSizeFn step_size = nullptr
    );
    
    // Get/set options
    const FrankWolfeOptions& options() const { return opts_; }
    void setOptions(const FrankWolfeOptions& opts) { opts_ = opts; }
    
private:
    FrankWolfeOptions opts_;
    
    // Default step size strategies
    double naiveStepSize(int iteration) const;
    double lineSearchStepSize(ProblemFn& problem, const Vector& x, 
                              const Vector& gradient, const Vector& direction);
    double adaptiveStepSize(const Vector& x, const Vector& gradient, 
                           const Vector& direction, double& lipschitz_est, int iter);
};

} // namespace mac
