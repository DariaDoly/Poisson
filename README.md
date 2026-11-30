# Finite-Difference Poisson Solver in C++

Second-order finite-difference solvers for the Poisson equation −Δu = f with homogeneous
Dirichlet boundary conditions in 1D and 2D, built with C++20 and Eigen.
The project compares dense and sparse matrix storage and direct and iterative linear solvers,
and verifies the discretisation by convergence tests against exact solutions.

Built as a learning project in modern C++ (Eigen sparse matrices, CMake, timing, exceptions).

## Features

- Three-point (1D) and five-point (2D) finite-difference discretisation of −Δu = f
- Sparse matrix assembly from triplets (`Eigen::SparseMatrix`, `setFromTriplets`)
- Direct solvers: dense LU (`PartialPivLU`) and sparse Cholesky (`SimplicialLDLT`)
- Iterative solver: conjugate gradient (`ConjugateGradient`)
- Convergence tests with exact solutions and run-time comparison of all solvers
- Error handling: a failed decomposition throws `std::runtime_error`

## Requirements

- C++20 compiler (tested with g++ 13)
- CMake ≥ 3.20
- [Eigen 3](https://eigen.tuxfamily.org) (on Ubuntu: `sudo apt install libeigen3-dev`)

## Build and run

```
cmake -S . -B build
cmake --build build
./build/poisson      # 1D: dense vs. sparse
./build/poisson2d    # 2D: convergence and LDLT vs. CG
```

## Problems

**1D:** −u″ = π² sin(πx) on [0, 1], u(0) = u(1) = 0, exact solution u = sin(πx).

**2D:** −Δu = 2π² sin(πx) sin(πy) on the unit square, u = 0 on the boundary,
exact solution u = sin(πx) sin(πy).

N is the number of grid intervals per axis (h = 1/N). In 2D the interior node (i, j) is
mapped to the unknown k = i + j·m with m = N − 1, which gives (N − 1)² unknowns and at most
five non-zeros per matrix row.

## Results

Timings were measured on a desktop Intel CPU (WSL2, Release build) and only include the
solve, not the matrix assembly. Absolute values depend on the machine; the growth rates
are the point.

### 1D: dense vs. sparse matrix

| N    | dense LU, s | ratio | sparse LDLT, s | ratio | max \|u_dense − u_sparse\| |
|------|-------------|-------|----------------|-------|----------------------------|
| 500  | 6.0e-03     | –     | 5.6e-05        | –     | 1.9e-14                    |
| 1000 | 4.0e-02     | 6.7   | 1.4e-04        | 2.6   | 1.0e-13                    |
| 2000 | 2.8e-01     | 7.0   | 1.9e-04        | 1.3   | 3.5e-13                    |

Dense LU approaches the expected O(N³) growth (×8 per doubling of N), while the sparse
tridiagonal solve is O(N) and already ~1500 times faster at N = 2000. Both solutions
agree to round-off; the slow growth of the difference reflects the condition number of
the matrix, which grows as N².

### 2D: convergence

| N   | unknowns | max error | ratio |
|-----|----------|-----------|-------|
| 16  | 225      | 3.22e-03  | –     |
| 32  | 961      | 8.04e-04  | 4.01  |
| 64  | 3 969    | 2.01e-04  | 4.00  |
| 128 | 16 129   | 5.02e-05  | 4.00  |
| 256 | 65 025   | 1.25e-05  | 4.00  |

The error ratio of 4 under step halving confirms second-order accuracy. The errors coincide
with the 1D case because sin(πx) sin(πy) is an eigenvector of the discrete Laplacian.

### 2D: direct vs. iterative solver

Right-hand side f = 1, CG tolerance 1e-10:

| N   | unknowns | LDLT, s | CG, s | CG iterations | max \|u_LDLT − u_CG\| |
|-----|----------|---------|-------|---------------|-----------------------|
| 128 | 16 129   | 0.012   | 0.014 | 263           | 8.9e-14               |
| 256 | 65 025   | 0.086   | 0.138 | 531           | 9.6e-14               |
| 512 | 261 121  | 0.677   | 1.319 | 1073          | 2.2e-13               |

The number of CG iterations grows linearly with N (the square root of the condition
number), so both solvers scale roughly as N³ in 2D, with the sparse direct solver having
the smaller constant. In 3D the fill-in of direct solvers grows much faster, and
preconditioned iterative methods become the method of choice.

## Project structure

```
CMakeLists.txt     build configuration
grid.h / grid.cpp  grids (linspace) and evaluation of functions on 1D and 2D grids
poisson.cpp        1D problem: dense vs. sparse solver
poisson2d.cpp      2D problem: matrix assembly, convergence table, LDLT vs. CG
```
