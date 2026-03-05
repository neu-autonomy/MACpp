#include "mac/frank_wolfe.hpp"
#include <chrono>
#include <iostream>
#include <iomanip>
#include <cmath>

namespace mac {

FrankWolfe::FrankWolfe(const FrankWolfeOptions& options) : opts_(options) {}

double FrankWolfe::naiveStepSize(int iteration) const {
    return 2.0 / (iteration + 2.0);
}

double FrankWolfe::lineSearchStepSize(ProblemFn& problem, const Vector& x,
                                      const Vector& gradient, const Vector& direction) {
    // Backtracking line search with Armijo condition
    double alpha = 1.0;
    double beta = 0.5;
    double sigma = 1e-4;
    double f_x = problem(x).first;
    double descent = gradient.dot(direction);
    
    for (int i = 0; i < opts_.max_line_search_iters; ++i) {
        Vector x_new = x + alpha * direction;
        double f_new = problem(x_new).first;
        
        if (f_new <= f_x + sigma * alpha * descent) {
            return alpha;
        }
        alpha *= beta;
    }
    
    return alpha;  // Return last alpha if no sufficient decrease
}

double FrankWolfe::adaptiveStepSize(const Vector& x, const Vector& gradient,
                                    const Vector& direction, double& L_est, int iter) {
    // Adaptive step size based on local Lipschitz estimate
    if (iter == 1) {
        return 1.0 / L_est;
    }
    
    double grad_norm = gradient.norm();
    double dir_norm = direction.norm();
    
    if (dir_norm > 1e-12) {
        double step = std::min(1.0, grad_norm / (L_est * dir_norm));
        return std::max(1e-8, std::min(1.0, step));
    }
    
    return naiveStepSize(iter);
}

OptimizationResult FrankWolfe::solve(const Vector& x_init, ProblemFn problem,
                                     LPSolverFn lp_solver, StepSizeFn step_size) {
    auto start_time = std::chrono::high_resolution_clock::now();
    
    OptimizationResult result;
    result.x = x_init;
    result.iterations = 0;
    result.converged = false;
    
    Vector x = x_init;
    double u = -std::numeric_limits<double>::infinity();  // Dual bound
    double f_old = std::numeric_limits<double>::infinity();
    double L_est = 1.0;  // Lipschitz constant estimate
    
    if (opts_.verbose) {
        std::cout << std::string(80, '=') << "\n";
        std::cout << "Frank-Wolfe Optimization\n";
        std::cout << std::string(80, '=') << "\n";
        std::cout << std::setw(6) << "Iter" 
                  << std::setw(14) << "Objective"
                  << std::setw(14) << "||Gradient||"
                  << std::setw(14) << "Rel. Gap"
                  << std::setw(12) << "Step Size" << "\n";
        std::cout << std::string(80, '-') << "\n";
    }
    
    for (int k = 1; k <= opts_.max_iterations; ++k) {
        // Evaluate problem
        auto [f, grad] = problem(x);
        
        result.cost_history.push_back(f);
        
        // Solve LP subproblem
        Vector s = lp_solver(grad);
        Vector d = s - x;  // Descent direction
        
        // Update dual bound
        double linear_val = f + grad.dot(d);
        u = std::max(u, linear_val);
        result.dual_history.push_back(u);
        
        // Compute duality gap
        // double gap = std::abs(f - u);
        double gap = std::abs(u-f);
        double rel_gap = gap / (std::abs(f) + 1e-12);
        result.gap_history.push_back(rel_gap);
        
        // Check convergence
        double grad_norm = grad.norm();
        
        if (grad_norm < opts_.grad_norm_tol) {
            if (opts_.verbose) {
                std::cout << "Converged: gradient norm below tolerance\n";
            }
            result.converged = true;
            break;
        }
        
        if (rel_gap < opts_.relative_gap_tol) {
            if (opts_.verbose) {
                std::cout << "Converged: relative duality gap below tolerance\n";
            }
            result.converged = true;
            break;
        }
        
        // Compute step size
        double gamma;
        if (step_size) {
            gamma = step_size(x, grad, d, k);
        } else {
            switch (opts_.step_size_rule) {
                case FrankWolfeOptions::LINE_SEARCH:
                    gamma = lineSearchStepSize(problem, x, grad, d);
                    break;
                case FrankWolfeOptions::ADAPTIVE:
                    gamma = adaptiveStepSize(x, grad, d, L_est, k);
                    break;
                default:
                    gamma = naiveStepSize(k);
            }
        }
        
        // Update solution
        x = x + gamma * d;
        
        if (opts_.verbose) {
            std::cout << std::setw(6) << k
                      << std::setw(14) << std::scientific << std::setprecision(5) << f
                      << std::setw(14) << grad_norm
                      << std::setw(14) << rel_gap
                      << std::setw(12) << std::fixed << std::setprecision(4) << gamma << "\n";
        }
        
        f_old = f;
        result.iterations = k;
    }
    
    // Final evaluation
    auto [f_final, grad_final] = problem(x);
    result.x = x;
    result.objective = f_final;
    result.dual_bound = u;
    
    auto end_time = std::chrono::high_resolution_clock::now();
    std::chrono::duration<double> elapsed = end_time - start_time;
    result.elapsed_time = elapsed.count();
    
    if (opts_.verbose) {
        std::cout << std::string(80, '=') << "\n";
        std::cout << "Optimization complete\n";
        std::cout << "Final objective: " << result.objective << "\n";
        std::cout << "Iterations: " << result.iterations << "\n";
        std::cout << "Time: " << result.elapsed_time << " s\n";
        std::cout << "Converged: " << (result.converged ? "Yes" : "No") << "\n";
        std::cout << std::string(80, '=') << "\n";
    }
    
    return result;
}

} // namespace mac
