# MiniMAT

MiniMAT is a C++17 interpreter for a defined, executable MATLAB-like subset. It has a lexer, an AST-building recursive-descent parser, a tree-walking evaluator, N-dimensional column-major numeric arrays, cell arrays, control flow, functions, linear algebra, tests, and a reproducible benchmark harness.

## Build and demo

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DMINIMAT_TESTS=ON
cmake --build build --config Release
ctest --test-dir build --output-on-failure
./build/minimat examples/demo.m
./build/minimat examples/analysis.m
```

On Windows with a multi-configuration generator, the executable is usually `build\\Release\\minimat.exe`. A minimal build without CMake is `g++ -std=c++17 -O2 src/main.cpp -o minimat`.

Run `minimat --help` for CLI usage. With no filename, MiniMAT reads a script from standard input. A semicolon suppresses statement output; `%` starts a comment.

## Language supported by this MVP

| Area | Supported behavior |
| --- | --- |
| Values | Real double scalars, dense N-dimensional numeric arrays, and cell arrays |
| Expressions | Arithmetic, comparisons, `&&`, `||`, elementwise `.*`, `./`, `.^`, matrix `*`, matrix power `^`, left division `\\`, and transpose `'` or `.'` |
| Construction | Numeric literals such as `[1,2;3,4]`, concatenation of numeric blocks, cell literals such as `{1,[2,3]}`, and ranges such as `1:2:9` |
| Indexing | One-based linear and multidimensional indices, `:`, `end`, logical masks, indexed assignment, cell content reads and writes with `{}` |
| Scripts | Variables, `if` / `elseif` / `else`, `for`, `while`, `break`, `continue`, `return`, and single-output functions with local variables and recursion limits |
| Built-ins | `zeros`, `ones`, `eye`, `reshape`, `size`, `numel`, `length`, `sum`, `mean`, `prod`, `min`, `max`, `diag`, `trace`, `transpose`, `abs`, `sqrt`, `linspace`, `disp`, `inv`, `eig`, `svd` |

For example:

```matlab
A = [4,7;2,6];
b = [1;0];
x = A \ b;
A(:,end) = [9;8];
selected = A(A > 3);
bundle = {x, selected};
disp(bundle{2});
```

Matrix entries and blocks use commas between columns and semicolons between rows. Multi-statement scripts can use newlines or semicolons. `sum` and `mean` reduce along the first non-singleton dimension by default, or along an explicit one-based dimension.

## Implementation

- `src/lexer.hpp` tokenizes a complete script and records source lines.
- `src/ast.hpp` builds expression and statement nodes before execution.
- `src/interpreter.hpp` walks the AST, manages scopes and function calls, and handles indexing and assignment.
- `src/value.hpp` holds numeric and cell values.
- `src/array.hpp` stores column-major data, shares it until mutation, broadcasts singleton dimensions, and implements dense linear algebra.
- `src/main.cpp` is the CLI entry point.

CMake uses BLAS for matrix multiplication and LAPACK for solves, symmetric eigenvalues, and singular values when the libraries are found. A built-in implementation keeps the MVP runnable without those dependencies. The array tests exercise copy-on-write, broadcasting, multiplication, solves, reshaping, and column-major indexing; language tests exercise parsing and script behavior. GitHub Actions builds and runs these tests on pushes and pull requests.

## Benchmarking

`minimat_bench` prints median milliseconds for ten deterministic dense algebra and indexing workloads after a warmup. `benchmarks/matlab_reference.m` runs corresponding workloads in MATLAB. Capture both CSV outputs on the same machine, then compare them:

```sh
./build/minimat_bench > minimat.csv
# In MATLAB: matlab_reference > matlab.csv
python benchmarks/compare.py minimat.csv matlab.csv
```

No MATLAB timing or 1.5× performance claim is included in this repository. Hardware, BLAS provider, thread settings, and build mode must be recorded for a fair comparison.

## MVP boundaries

This is a MATLAB-like subset, not a MATLAB replacement. Numeric values are real doubles; strings, complex numbers, packages, plots, and object-oriented features are outside this MVP. `eig` accepts real symmetric matrices and returns eigenvalues. `svd` returns singular values. Left division currently requires a square matrix. Cell arrays support construction, content indexing, and indexed content assignment. See [architecture notes](docs/architecture.md) for the implementation model and extension points.

