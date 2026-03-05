#include "mac/fiedler.hpp"
#include <Spectra/SymEigsSolver.h>
#include <Spectra/MatOp/SparseSymMatProd.h>
#include <stdexcept>
#include <cmath>
#include <iostream>

namespace mac {

Vector projectOrthogonal(const Vector& v) {
    int n = v.size();
    double mean = v.sum() / n;
    return v.array() - mean;
}

std::vector<int> computeAMDPermutation(const SpMat& A) {
    Eigen::AMDOrdering<int> amd;
    Eigen::PermutationMatrix<Eigen::Dynamic> perm;
    amd(A, perm);
    
    std::vector<int> perm_vec(A.rows());
    for (int i = 0; i < A.rows(); ++i) {
        perm_vec[i] = perm.indices()[i];
    }
    return perm_vec;
}

// ShiftInvertOp implementation
ShiftInvertOp::ShiftInvertOp(const SpMat& L, double sigma, 
                             const std::vector<int>& perm)
    : n_(L.rows()), sigma_(sigma), perm_(perm), has_perm_(!perm.empty()) {
    
    // Form A = L - sigma * I, remove last row/col (for zero eigenvalue)
    SpMat I(n_, n_);
    I.setIdentity();
    SpMat A = L - sigma_ * I;
    SpMat A_reduced = A.topLeftCorner(n_ - 1, n_ - 1);
    
    // Apply permutation if provided
    if (has_perm_) {
        std::vector<int> perm_reduced(perm_.begin(), perm_.begin() + n_ - 1);
        SpMat A_perm(n_ - 1, n_ - 1);
        std::vector<Triplet> triplets;
        triplets.reserve(A_reduced.nonZeros());
        
        for (int k = 0; k < A_reduced.outerSize(); ++k) {
            for (SpMat::InnerIterator it(A_reduced, k); it; ++it) {
                int i_new = perm_reduced[it.row()];
                int j_new = perm_reduced[it.col()];
                triplets.emplace_back(i_new, j_new, it.value());
            }
        }
        A_perm.setFromTriplets(triplets.begin(), triplets.end());
        A_reduced = A_perm;
    }
    
    // Compute Cholesky factorization
    solver_.compute(A_reduced);
    if (solver_.info() != Eigen::Success) {
        // Try with small regularization
        SpMat reg(n_ - 1, n_ - 1);
        reg.setIdentity();
        reg *= 1e-6;
        solver_.compute(A_reduced + reg);
        if (solver_.info() != Eigen::Success) {
            throw std::runtime_error("Cholesky factorization failed in ShiftInvertOp");
        }
    }
}

void ShiftInvertOp::perform_op(const Scalar* x_in, Scalar* y_out) const {
    // Project input to orthogonal complement of all-ones
    Eigen::Map<const Vector> x(x_in, n_);
    Vector x_proj = projectOrthogonal(x);
    
    // Solve for reduced system (without last row/col)
    Vector x_reduced = x_proj.head(n_ - 1);
    
    if (has_perm_) {
        // Apply permutation
        Vector x_perm(n_ - 1);
        for (Index i = 0; i < n_ - 1; ++i) {
            x_perm(perm_[i]) = x_reduced(i);
        }
        x_reduced = x_perm;
    }
    
    // Solve (L - sigma*I) y = x
    Vector y_reduced = solver_.solve(x_reduced);
    
    if (has_perm_) {
        // Inverse permutation
        Vector y_perm(n_ - 1);
        for (Index i = 0; i < n_ - 1; ++i) {
            y_perm(i) = y_reduced(perm_[i]);
        }
        y_reduced = y_perm;
    }
    
    // Pad to full size and project output
    Vector y_full(n_);
    y_full.head(n_ - 1) = y_reduced;
    y_full(n_ - 1) = 0.0;
    y_full = projectOrthogonal(y_full);
    
    Eigen::Map<Vector>(y_out, n_) = y_full;
}

FiedlerPair computeFiedlerShiftInvert(const SpMat& L, const FiedlerOptions& opts,
                                      const Vector& v0, const std::vector<int>& amd_perm) {
    int n = L.rows();
    FiedlerPair result;
    result.success = false;
    result.amd_perm = amd_perm;  // Store input permutation
    
    try {
        // Compute AMD permutation if not provided and using Cholesky
        if (result.amd_perm.empty() && opts.use_cholesky) {
            SpMat I(n, n);
            I.setIdentity();
            SpMat A = L - opts.sigma * I;
            SpMat A_reduced = A.topLeftCorner(n - 1, n - 1);
            result.amd_perm = computeAMDPermutation(A_reduced);
        }
        
        // Create custom shift-invert operator with Cholesky
        ShiftInvertOp op(L, opts.sigma, result.amd_perm);
        
        // Setup Spectra solver for largest magnitude eigenvalues of (L - sigma*I)^{-1}
        Spectra::SymEigsSolver<ShiftInvertOp> eigs(
            op, opts.k + 1, std::min(opts.subspace_dim, n - 1));
        
        // Initialize with warm start if provided
        if (v0.size() == n) {
            Vector v_init = projectOrthogonal(v0);
            v_init.normalize();
            eigs.init(v_init.data());
        } else {
            eigs.init();
        }
        
        // Compute eigenvalues
        int nconv = eigs.compute(Spectra::SortRule::LargestMagn, 
                                 opts.max_iterations, opts.tol);
        
        if (eigs.info() == Spectra::CompInfo::Successful && nconv > 0) {
            Vector eigenvalues_inv = eigs.eigenvalues();
            Matrix eigenvectors = eigs.eigenvectors();
            
            // Convert back: lambda = 1/mu + sigma
            Vector eigenvalues = 1.0 / eigenvalues_inv.array() + opts.sigma;
            
            // Find second smallest eigenvalue (Fiedler value, skip zero eigenvalue)
            int fiedler_idx = -1;
            double min_positive = std::numeric_limits<double>::infinity();
            
            for (int i = 0; i < nconv; ++i) {
                if (eigenvalues(i) > 1e-10 && eigenvalues(i) < min_positive) {
                    min_positive = eigenvalues(i);
                    fiedler_idx = i;
                }
            }
            
            if (fiedler_idx >= 0) {
                result.value = eigenvalues(fiedler_idx);
                result.vector = eigenvectors.col(fiedler_idx);
                result.vector = projectOrthogonal(result.vector);
                result.vector.normalize();
                result.success = true;
                result.iterations = eigs.num_iterations();
            }
        }
        
        // Fallback to direct method if shift-invert fails
        if (!result.success) {
            return computeFiedlerDirect(L, opts);
        }
        
    } catch (const std::exception& e) {
        // Fallback to direct method on any error
        return computeFiedlerDirect(L, opts);
    }
    
    return result;
}

FiedlerPair computeFiedlerDirect(const SpMat& L, const FiedlerOptions& opts) {
    int n = L.rows();
    FiedlerPair result;
    result.success = false;
    
    try {
        // Standard sparse symmetric eigenvalue solver
        Spectra::SparseSymMatProd<double> op(L);
        
        int nev = std::min(opts.k + 1, n - 2);
        int ncv = std::min(opts.subspace_dim, n);
        
        Spectra::SymEigsSolver<Spectra::SparseSymMatProd<double>> 
            eigs(op, nev, ncv);
        
        eigs.init();
        int nconv = eigs.compute(Spectra::SortRule::SmallestAlge, 
                                 opts.max_iterations, opts.tol);
        
        if (eigs.info() == Spectra::CompInfo::Successful && nconv >= 2) {
            Vector eigenvalues = eigs.eigenvalues();
            Matrix eigenvectors = eigs.eigenvectors();
            
            // Find second smallest (skip the zero eigenvalue)
            int fiedler_idx = 1;
            for (int i = 0; i < nconv; ++i) {
                if (eigenvalues(i) > 1e-10) {
                    fiedler_idx = i;
                    break;
                }
            }
            
            result.value = eigenvalues(fiedler_idx);
            result.vector = eigenvectors.col(fiedler_idx);
            result.vector.normalize();
            result.success = true;
            result.iterations = eigs.num_iterations();
        }
        else {
            std::cout << "nconv: " << nconv << std::endl;
            throw std::runtime_error("Direct Fiedler computation did not converge");
        }
    } catch (const std::exception& e) {
        result.success = false;
    }
    
    return result;
}

} // namespace mac