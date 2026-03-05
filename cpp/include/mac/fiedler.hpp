#pragma once

#include "types.hpp"
#include <Eigen/SparseCholesky>

namespace mac {

// Fiedler pair computation result
struct FiedlerPair {
    double value;        // Fiedler eigenvalue (algebraic connectivity)
    Vector vector;       // Fiedler eigenvector
    bool success;
    int iterations;
    std::vector<int> amd_perm;  // AMD permutation (empty if not computed)
};

// Compute Fiedler pair using shift-invert with custom Cholesky operator
FiedlerPair computeFiedlerShiftInvert(const SpMat& L, 
                                      const FiedlerOptions& opts = FiedlerOptions(),
                                      const Vector& v0 = Vector(),
                                      const std::vector<int>& amd_perm = {});

// Compute Fiedler pair using standard sparse eigensolver (slower but simpler)
FiedlerPair computeFiedlerDirect(const SpMat& L, 
                                 const FiedlerOptions& opts = FiedlerOptions());

// Helper: Project vector to orthogonal complement of all-ones vector
Vector projectOrthogonal(const Vector& v);

// Helper: Approximate Minimum Degree permutation for sparse Cholesky
std::vector<int> computeAMDPermutation(const SpMat& A);

// Custom shift-invert operator class for Spectra with explicit Cholesky factorization
class ShiftInvertOp {
public:
    using Scalar = double;       // Required by Spectra
    using Index = Eigen::Index;  // Required by Spectra
    
    ShiftInvertOp(const SpMat& L, double sigma, const std::vector<int>& perm = {});
    
    Index rows() const { return n_; }
    Index cols() const { return n_; }
    
    // Matrix-vector product: y = (L - sigma*I)^{-1} * x, projected to orthogonal complement
    void perform_op(const Scalar* x_in, Scalar* y_out) const;
    
private:
    Index n_;
    Scalar sigma_;
    Eigen::SimplicialLDLT<SpMat> solver_;
    std::vector<int> perm_;
    bool has_perm_;
};

} // namespace mac