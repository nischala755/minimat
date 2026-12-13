# Architecture

## Execution path

`main.cpp` reads a full script, `lexer.hpp` produces line-numbered tokens, `ast.hpp` parses them into nodes, and `interpreter.hpp` evaluates the tree. Parsing finishes before execution begins, so a syntax error does not partially execute the script. Each statement retains its source line for errors.

The expression grammar is precedence-based. It handles unary operators, right-associative power, multiplication and division, addition, ranges, comparisons, and logical operators. Function calls and indexed reads share call syntax; the evaluator resolves a name to a variable first, then to a built-in or user function. Brace syntax explicitly reads cell contents.

## Runtime values and arrays

`Value` is either a numeric `Array` or a cell container. Numeric arrays store dimensions and a shared column-major `std::vector<double>`. A write detaches shared storage, so `B = A; B(1) = 9` does not mutate `A`. Elementwise operators align dimensions by position and expand singleton dimensions. Multidimensional indexing calculates column-major linear offsets, and the same selector runs for reads and writes.

User functions have local variable maps. Inputs are passed as `Value` copies; array storage remains shared until mutation. A function returns its named output variable. The interpreter caps recursive calls and while iterations to stop runaway scripts.

## Numerical backends

When CMake locates BLAS and LAPACK, matrix multiply calls `dgemm`, square left division calls `dgesv`, symmetric eigenvalues call `dsyev`, and singular values call `dgesvd`. Otherwise the header-only fallback uses conventional multiplication, pivoted Gaussian elimination, Jacobi symmetric eigenvalues, and the eigenvalues of `A' * A` for singular values. The fallback is for portability and small demos; BLAS/LAPACK should be used for performance work.

## Deliberate MVP limits

The lexer does not parse strings or complex literals. Matrix literals use explicit commas between entries. Array storage is dense. Cell arrays do not support nested cell assignment. Left division is square-only. Eigenvalue and singular-value APIs return values, not full decomposition factors. These are explicit extension points rather than hidden claims of MATLAB compatibility.

