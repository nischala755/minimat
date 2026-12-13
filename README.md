# MiniMAT

MiniMAT is a C++17 interpreter for a growing MATLAB-like subset. The project includes a lexer, recursive-descent expression parser, script runner, dense N-dimensional array core, linear algebra routines, a ten-workload benchmark runner, GoogleTest checks, and GitHub Actions CI.

## Quick start

```sh
cmake -S . -B build
cmake --build build --config Release
./build/minimat examples/demo.m
./build/minimat_bench
```

On Windows with a multi-configuration generator, use `build\\Release\\minimat.exe` and `build\\Release\\minimat_bench.exe`. Without CMake, `g++ -std=c++17 -O2 src/main.cpp -o minimat` builds the interpreter with the built-in linear algebra path.

## Implemented language

Each line contains one statement. A trailing semicolon suppresses output. `%` begins a full-line comment.

- Scalars, matrix literals such as `[1,2;3,4]`, variables, arithmetic, matrix multiplication, elementwise `.*`, left division `\\`, comparison operators, and ranges `start:step:stop`.
- One-based, column-major linear indexing and assignment with scalar, vector, or logical indices, such as `A(A > 3) = 0`.
- One-dimensional cell literals such as `C = {1,[2,3]}` and content access such as `C{2}`.
- `if` / `else` / `end`, `for`, `while`, and single-output user functions with local variables.
- Built-ins: `zeros`, `ones`, `eye`, `size`, `numel`, `reshape`, `transpose`, `sum`, `diag`, `abs`, `sqrt`, `inv`, `eig`, and `svd`.

The array core stores numeric data column-major in shared storage. Mutations detach shared data, and elementwise operations broadcast singleton dimensions across N-dimensional shapes.

Matrix multiplication and linear algebra use BLAS/LAPACK when CMake finds them. Otherwise, the project uses built-in matrix multiplication, pivoted Gaussian elimination, symmetric Jacobi eigenvalues, and singular values computed from the Gram matrix. The `eig` operation currently accepts real symmetric matrices and returns eigenvalues; `svd` returns singular values.

## Tests and benchmarks

```sh
cmake -S . -B build -DMINIMAT_TESTS=ON
cmake --build build
ctest --test-dir build --output-on-failure
```

The test option fetches GoogleTest. CI builds and runs the suite on pushes and pull requests. `minimat_bench` prints CSV timings for ten dense algebra and indexing workloads. These timings are **not** a MATLAB comparison; no 1.5× claim is made.

## Current limits

This implementation is still a subset. Expressions are evaluated during recursive descent rather than stored in an AST. Cell arrays support one-dimensional literals and content reads, but not nested cell assignment. Full MATLAB syntax, general nonsymmetric eigensystems, and full SVD factors are not implemented. The suite is smaller than 150 tests. The project description should be updated only after these features and performance claims are verified.

