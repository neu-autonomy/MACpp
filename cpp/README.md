# MAC Solver - Maximum Algebraic Connectivity

High-performance C++ library for solving Maximum Algebraic Connectivity (MAC) problems using Frank-Wolfe optimization.

## Features

- **Fast Fiedler Vector Computation**: Shift-invert Cholesky factorization with Spectra eigenvalue solver
- **Frank-Wolfe Optimization**: Efficient first-order method with multiple step size strategies
- **Sparse Matrix Operations**: Built on Eigen for maximum performance
- **Warm Starting**: Intelligent caching for iterative problem solving
- **Flexible API**: Easy-to-use interface for graph optimization problems

## Mathematical Problem

Maximize the algebraic connectivity (second smallest eigenvalue) of a graph Laplacian:

```
maximize    λ₂(L(x))
subject to  Σxᵢ = k
            0 ≤ xᵢ ≤ 1
```

where `L(x) = L_fixed + Σ xᵢwᵢLᵢ` is a weighted combination of candidate edge Laplacians.

## Dependencies

### Required
- **CMake** ≥ 3.15
- **Eigen3** ≥ 3.3 (sparse matrix library)
- **C++17** compatible compiler (GCC 7+, Clang 5+, MSVC 2017+)

### Included (Header-Only)
- **Spectra** (for eigenvalue problems) - place in `external/spectra/include`

### Optional
- **OpenMP** (for parallelization)

## Installation

### 1. Install Eigen3

**Ubuntu/Debian:**
```bash
sudo apt-get install libeigen3-dev
```

**macOS (Homebrew):**
```bash
brew install eigen
```

**From source:**
```bash
git clone https://gitlab.com/libeigen/eigen.git
cd eigen && mkdir build && cd build
cmake .. && sudo make install
```

### 2. Get Spectra

```bash
mkdir -p external
cd external
git clone https://github.com/yixuan/spectra.git
```

### 3. Build the Library

```bash
mkdir build && cd build
cmake .. -DCMAKE_BUILD_TYPE=Release
make -j$(nproc)
```

### 4. Run Example

```bash
./example_usage
```

## Quick Start

```cpp
#include "mac/mac_solver.hpp"

using namespace mac;

int main() {
    int n_nodes = 10;
    int cardinality = 5;  // Select 5 edges
    
    // Define fixed and candidate edges
    EdgeList fixed_edges = {{0, 1, 1.0}, {1, 2, 1.0}};
    EdgeList candidate_edges;
    for (int i = 0; i < n_nodes; ++i) {
        for (int j = i + 1; j < n_nodes; ++j) {
            candidate_edges.emplace_back(i, j, 1.0);
        }
    }
    
    // Create solver
    MACSolver solver(fixed_edges, candidate_edges, n_nodes);
    
    // Configure and solve
    FrankWolfeOptions options;
    options.verbose = true;
    options.max_iterations = 50;
    
    auto result = solver.solve(cardinality, Vector(), options);
    
    std::cout << "Optimal connectivity: " << result.objective << "\n";
    return 0;
}
```

## API Overview

### Core Classes

#### `MACSolver`
Main solver class for MAC problems.

```cpp
MACSolver(const EdgeList& fixed_edges,
          const EdgeList& candidate_edges,
          int n_nodes,
          const FiedlerOptions& opts = FiedlerOptions());

OptimizationResult solve(int cardinality,
                         const Vector& x_init = Vector(),
                         const FrankWolfeOptions& fw_opts = FrankWolfeOptions());
```

#### `FrankWolfe`
Generic Frank-Wolfe optimizer.

```cpp
OptimizationResult solve(const Vector& x_init,
                         ProblemFn problem,
                         LPSolverFn lp_solver,
                         StepSizeFn step_size = nullptr);
```

### Key Functions

- **`buildLaplacian`**: Construct graph Laplacian from edge list
- **`computeFiedlerShiftInvert`**: Fast Fiedler vector via shift-invert
- **`roundNearest`**: Round fractional solution to k-cardinality
- **`solveSubsetBoxLP`**: Solve Frank-Wolfe LP subproblem

## Performance Tips

1. **Use shift-invert method**: Set `FiedlerOptions::use_cholesky = true` (default)
2. **Enable OpenMP**: Add `-fopenmp` flag during compilation
3. **Optimize compiler flags**: Use `-O3 -march=native`
4. **Warm starting**: Reuse `MACSolver` instance for similar problems
5. **AMD permutation**: Automatically computed and cached for sparse Cholesky

## Configuration Options

### FrankWolfeOptions
- `max_iterations`: Maximum FW iterations (default: 50)
- `relative_gap_tol`: Convergence tolerance (default: 1e-5)
- `verbose`: Print iteration info (default: false)
- `step_size_rule`: NAIVE, LINE_SEARCH, or ADAPTIVE

### FiedlerOptions
- `sigma`: Shift parameter (default: 1e-8)
- `tol`: Eigenvalue tolerance (default: 1e-8)
- `max_iterations`: Max Lanczos iterations (default: 300)
- `use_cholesky`: Use shift-invert (default: true)

## Benchmarks

On a typical 100-node, 500-candidate-edge problem:
- Fiedler computation: ~5-20ms per iteration
- FW iteration: ~10-30ms total
- Typical convergence: 20-50 iterations

The shift-invert method is **10-50x faster** than direct sparse eigensolvers for large graphs.

## Citation

If you use this library in academic work, please cite:

```bibtex
@software{mac_solver_cpp,
  title = {MAC Solver: High-Performance C++ Library for Maximum Algebraic Connectivity},
  year = {2025},
  author = {Leonard Jung}
}
```

## License

MIT License - see LICENSE file for details

## Contributing

Contributions welcome! Please:
1. Fork the repository
2. Create a feature branch
3. Add tests for new functionality
4. Submit a pull request

## Troubleshooting

**Issue**: Cholesky factorization fails
- **Solution**: Graph may be disconnected or nearly singular. Check connectivity.

**Issue**: Slow convergence
- **Solution**: Try different step size rules or increase `subspace_dim` in `FiedlerOptions`.

**Issue**: Eigen not found
- **Solution**: Specify path: `cmake -DEIGEN3_INCLUDE_DIR=/path/to/eigen ..`

## Contact

For questions or issues, please open a GitHub issue or contact the maintainers.
