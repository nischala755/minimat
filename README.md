# MiniMAT MVP

A small C++17 interpreter for a MATLAB-like subset. It supports scalar and matrix literals, variables, `+`, `-`, `*`, scalar `/`, ranges, linear indexing, and column-major storage. Matrix multiplication uses a simple built-in loop.

## Build and run

```sh
cmake -S . -B build
cmake --build build
./build/minimat examples/demo.m
```

On Windows, run `build\\Debug\\minimat.exe examples\\demo.m` with a multi-configuration generator.

Expected output:

```
17
39
1 3 5 7 9
2
```

Each input line is a statement. A trailing semicolon suppresses output. Matrix entries are comma-separated; rows are semicolon-separated. Indexing is one-based and linear in column-major order.

## Scope

This is a demoable core, not the full interpreter described in the project brief. It does not yet have an AST, N-dimensional arrays, copy-on-write, general broadcasting, logical indexing, functions, control flow, cell arrays, BLAS/LAPACK operations, benchmarks, or GoogleTest CI. Those claims should only be used after the features are implemented and measured.

