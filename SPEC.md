# OzakiScheme.jl specification

## Purpose

OzakiScheme.jl replaces dense matrix products in Julia with the Ozaki scheme, without any change to user code.

- Where the standard product is slow (`MultiFloat` elements), it makes the product faster.
- Where the standard product is fast (`Float32`, `Float64`), it returns a reference value on request.
- The replacement uses multiple dispatch, so it also reaches products inside pure-Julia packages.

## Behavior

`using OzakiScheme` replaces the products of `MultiFloat` matrices. `OzakiScheme.pirate!()` replaces all the others.

| Unit | Matrix type            | `using OzakiScheme` | `OzakiScheme.pirate!()` |
| :--- | :--------------------- | :------------------ | :---------------------- |
| CPU  | `Matrix{Float32}`      | BLAS                | OS                      |
| CPU  | `Matrix{Float64}`      | BLAS                | OS                      |
| CPU  | `Matrix{Float32xN}`    | OS                  | OS                      |
| CPU  | `Matrix{Float64xN}`    | OS                  | OS                      |
| GPU  | `CuMatrix{Float32}`    | cuBLAS              | OS                      |
| GPU  | `CuMatrix{Float64}`    | cuBLAS              | OS                      |
| GPU  | `CuMatrix{Float32xN}`  | OS                  | OS                      |
| GPU  | `CuMatrix{Float64xN}`  | OS                  | OS                      |
| GPU  | `MtlMatrix{Float32}`   | Metal               | OS                      |
| GPU  | `MtlMatrix{Float64}`   | -                   | -                       |
| GPU  | `MtlMatrix{Float32xN}` | OS                  | OS                      |
| GPU  | `MtlMatrix{Float64xN}` | -                   | -                       |

- OS means OzakiScheme.jl computes the product. `-` means the matrix type cannot exist (Metal has no `Float64`).
- In the `using` column, OS applies from `min_size` up; smaller products use the standard implementation. After `pirate!()`, OS applies at every size.
- The GPU rows apply when CUDA.jl or Metal.jl is loaded.

| Name                      | Effect                                     |
| :------------------------ | :----------------------------------------- |
| `OzakiScheme.pirate!()`   | Switch to the right column                 |
| `OzakiScheme.unpirate!()` | Return to the state before `pirate!()`     |
| `OzakiScheme.standard(f)` | Run `f()` with the standard implementation |
| `OzakiScheme.settings()`  | Return the current settings                |

- Nothing is exported; `pirate!`, `unpirate!`, `standard`, and `settings` are `public`. Types come from MultiFloats.jl.
- No macro, wrapper type, or new product function is offered.
- `using OzakiScheme` and `import OzakiScheme` behave the same.
- On load and on `pirate!()`, one `@info` line names the replaced types and the mode.
- If the replacement cannot be set up, or the exactness check of GEMM fails, a `@warn` is shown and the standard implementation stays.
- With `JULIA_DEBUG=OzakiScheme`, each product from `min_size` up logs one `@debug` line that names the implementation and, for the standard one, the reason.
- Nothing is printed during precompilation.

## Scope

| Kind          | Covered                                                                       |
| :------------ | :---------------------------------------------------------------------------- |
| Operations    | `A * B`, 3- and 5-argument `mul!`, products with transpose or adjoint, `A' * A` |
| Element types | `Float32`, `Float64`, `MultiFloat{Float32,N}`, `MultiFloat{Float64,N}` (N = 2, 3, 4) |
| Array types   | `Matrix` and its strided views, `CuMatrix`, `MtlMatrix`                       |

Not covered: products inside LAPACK; matrix-vector products and dot products; complex, sparse, and structured matrices such as `Symmetric`; eigenvalue solvers.

A matrix that contains NaN or Inf uses the standard implementation.

## Modes

| Mode         | Result                                                                               | Default for          |
| :----------- | :----------------------------------------------------------------------------------- | :------------------- |
| `:fast`      | `err ≤ max(1, err of the standard product)` on every accuracy test matrix, with the fewest GEMMs | `MultiFloat`         |
| `:reference` | Within 1 unit in the last place of the exact product rounded to the output type      | `Float32`, `Float64` |

- `err = max over i, j of |Ĉᵢⱼ − Cᵢⱼ| / (eps(T) · (|A||B|)ᵢⱼ)`, where `C` is the exact product and `T` the output element type.
- `:fast` uses a fixed number of moduli per element type: the smallest that meets its row.
- `:reference` raises the number of moduli until its row holds.
- In both modes the result is bitwise identical for every number of Julia and BLAS threads.

## Settings

Settings come from Preferences and from environment variables; the environment variable wins.

| Setting    | Environment variable   | Meaning                                                    | Default            |
| :--------- | :--------------------- | :--------------------------------------------------------- | :----------------- |
| `pirate`   | `OZAKISCHEME_PIRATE`   | `true` runs `pirate!()` on load                            | `false`            |
| `mode`     | `OZAKISCHEME_MODE`     | `fast` or `reference`, for all element types               | Per element type   |
| `device`   | `OZAKISCHEME_DEVICE`   | Where GEMM runs for CPU matrices: `cpu`, `metal`, `cuda`   | `cpu`              |
| `min_size` | `OZAKISCHEME_MIN_SIZE` | Smallest size replaced under `using` alone                 | From the benchmark |
| `quiet`    | `OZAKISCHEME_QUIET`    | `true` suppresses `@info`                                  | `false`            |

- `min_size` is compared with the smallest of the three dimensions of the product.
- If the package for `device` is not loaded, a `@warn` is shown and the CPU is used.

## Algorithm

1. Decompose: scale each row of `A` and each column of `B` by a power of 2, truncate to integers, and form one residue matrix per modulus.
2. Multiply: run one GEMM per modulus. The moduli and the block length of the inner dimension are chosen so that every product and partial sum fits the mantissa of the kernel.
3. Reconstruct: recover the integer product by the Chinese remainder theorem, undo the scaling, and normalize to the output type.

This is Ozaki scheme II (Algorithm 1 of [2]) and the default. Ozaki scheme I (error-free splitting, [1]) is also implemented; the benchmark decides which one each mode and element type uses.

| Matrix                                                          | Kernel               | Bits per product |
| :-------------------------------------------------------------- | :------------------- | ---------------: |
| `Matrix`, all element types                                     | BLAS, `Float64`      |               53 |
| `MtlMatrix`, and `device = metal`                               | Metal GEMM, `Float32` |              24 |
| `CuMatrix{Float64}`, `CuMatrix{Float64xN}`, and `device = cuda` | cuBLAS, `Float64`    |               53 |
| `CuMatrix{Float32}`, `CuMatrix{Float32xN}`                      | cuBLAS, `Float32`    |               24 |

On the CPU, `Float32` limbs are converted to `Float64`.

GPU matrices with `Float32` limbs are processed with `Float32` and integer operations only.

- Residues are taken limb by limb with integer operations (residue of the mantissa times residue of the power of 2).
- Reconstruction uses the mixed-radix form (Garner), without `Float64` or big integers.
- Decompose and reconstruct first run on the CPU (on Metal through shared memory, without copying) and later as GPU kernels, with the same interface.
- No `Float64` value reaches a Metal kernel, and `mtl()` is never called: it converts to `Float32` silently.

Normalization and parallelism:

- The output satisfies `MultiFloats.isnormalized`.
- Error-free transformations and normalization use the public functions of MultiFloats.jl (`two_sum`, `fast_two_sum`, `two_prod`, `renormalize`).
- Decompose and reconstruct run on Julia threads; GEMM runs on BLAS threads.
- Global settings such as the number of BLAS threads are never changed.

## Replacement

The replacement only adds methods to a LinearAlgebra function.

| Julia          | Function that receives the methods                               |
| :------------- | :--------------------------------------------------------------- |
| 1.12           | `LinearAlgebra.generic_matmatmul!(C, tA, tB, A, B, alpha, beta)` |
| 1.13 and later | `LinearAlgebra.mul!(C, tA, tB, A, B, alpha, beta)`               |

The table is taken from Metal.jl (`src/linalg.jl`). Confirm it with `@which` on each Julia version: every operation in Scope must reach OzakiScheme.jl.

- Methods for `MultiFloat` matrices are defined when the package loads. For GPU arrays they are defined in the extensions, on the array type restricted to `MultiFloat` elements, because CUDA.jl and Metal.jl define methods on the same functions.
- Methods for `Float32` and `Float64` matrices are defined inside `pirate!()` and not before.
- After `unpirate!()`, results equal those of the standard implementation.
- No method repeats a signature that already exists; that fails during precompilation.
- Methods on functions the package does not own are defined only in `src/dispatch.jl` and `ext/`.
- GEMM inside the scheme calls BLAS or the GPU library directly, never `*` or `mul!`; after `pirate!()` those would call back into the package.
- Limb access depends on the internal field `_limbs` of MultiFloats.jl and is confined to one function.

## Dependencies

| Kind      | Package                               | Use                                                    |
| :-------- | :------------------------------------ | :----------------------------------------------------- |
| Required  | MultiFloats.jl (version 3)            | Types and error-free transformations                   |
| Required  | LinearAlgebra                         | The replaced function and BLAS                         |
| Required  | GPUArraysCore.jl                      | Abstract types common to GPU arrays                    |
| Required  | Preferences.jl                        | Settings                                               |
| Extension | CUDA.jl                               | The `CuMatrix` rows                                    |
| Extension | Metal.jl                              | The `MtlMatrix` rows                                   |
| Extension | JACC.jl                               | Decompose and reconstruct on the GPU                   |
| Test      | Aqua.jl, JET.jl                       | Quality checks                                         |
| Test      | StableRNGs.jl                         | Fixed random numbers                                   |
| Test      | JLArrays.jl                           | The code shared by the GPU extensions, on CI           |
| Test      | GenericLinearAlgebra.jl               | Replacement inside another package                     |
| Benchmark | BenchmarkTools.jl, AppleAccelerate.jl | Comparison with the standard implementation            |

Julia 1.12 or later. Metal needs Apple silicon; CUDA needs an NVIDIA GPU.

## Layout

One package, added to the files of the `agentic` template of PkgFactory.

```text
src/
├── OzakiScheme.jl     includes only
├── config.jl          settings
├── dispatch.jl        methods on the LinearAlgebra function; pirate!, unpirate!
├── pipeline.jl        decompose → GEMM → reconstruct; the hooks the extensions implement
├── decompose.jl       scaling, residues
├── reconstruct.jl     Chinese remainder theorem, normalization
├── moduli.jl          moduli, bit budget, block length
├── splitting.jl       Ozaki scheme I
└── kernels.jl         GEMM kernel on the CPU; exact integer kernel for tests
ext/
├── OzakiSchemeCUDAExt.jl
├── OzakiSchemeMetalExt.jl
└── OzakiSchemeJACCExt.jl
test/
├── src/               one test file per file in src/
├── matrices.jl        test matrices, shared with the benchmark
├── reference.jl       exact products (BigFloat, Rational{BigInt})
├── metal/             GPU tests, own environment
└── cuda/              GPU tests, own environment
benchmark/
├── Project.toml
└── matmul.jl
```

## Tests

Reference values are exact computations in `BigFloat` and `Rational{BigInt}`.

| Aspect          | What is checked                                                                                   |
| :-------------- | :------------------------------------------------------------------------------------------------ |
| Exactness       | The decomposed values sum to the input. Residue products and reconstructed integers equal the exact computation |
| Accuracy        | Each mode meets its row in Modes. Inputs: the φ-series `(rand − 0.5)·exp(φ·randn)` with φ = 0.5, 1, 2, 3, 4; products with a prescribed condition number; products with cancellation of the form XᵀX − I |
| Edge cases      | Empty, 1×1, rectangular, inner dimension crossing a block boundary, zero matrix, NaN and Inf, scaling by powers of 2 |
| Replacement     | The implementation chosen matches the Behavior table after `using`, after `pirate!()`, and after `unpirate!()`. Products inside GenericLinearAlgebra.jl are replaced too. No method is ambiguous |
| Reproducibility | Results are bitwise identical for different numbers of Julia and BLAS threads                     |
| Normalization   | The output satisfies `MultiFloats.isnormalized`                                                   |
| Kernel          | GEMM of integer matrices at the limit of the bit budget equals the exact computation. On Metal this is checked for each `Metal.matmul_alg`; one that fails is not used |
| GPU path        | With the same moduli and reconstruction code, results are bitwise identical to the CPU path       |
| Settings        | Environment variables and Preferences switch the mode, the device, and the messages; checked in a separate process |
| Quality         | Aqua.jl (type piracy is a declared exception), JET.jl, doctests                                   |

- CI runs the CPU path and, through JLArrays.jl, the code shared by the GPU extensions.
- GPU tests run by hand in their own environments; every report says whether they ran.

## Benchmark and README

The benchmark decides the default `min_size` and the choice between Ozaki scheme I and II.

- Baseline: the standard implementation (generic product on the CPU, BLAS, generic kernel on the GPU).
- Conditions: 2, 3, and 4 limbs; N = 64 to 4096; CPU (OpenBLAS and AppleAccelerate.jl) and each GPU.
- Output: time, `err` on 256 sampled elements, and the split of time into decompose, GEMM, and reconstruct.
- Only measured values are reported, with the environment (CPU or GPU, Julia, BLAS, thread counts).

The README opens with the Behavior table and states that loading replaces the products of `MultiFloat` matrices and that `pirate!()` commits type piracy. Its usage section shows how to load the package without changing code (`julia -L`, `startup.jl`), and it holds the benchmark table.

## Stages

| Stage | Content                                                                                         |
| ----: | :---------------------------------------------------------------------------------------------- |
|     1 | CPU; `MultiFloat` matrices under `using`; `:fast`; Ozaki scheme II; `min_size`, `quiet`; `standard`, `settings`; benchmark and README |
|     2 | `pirate!`, `unpirate!`; `:reference`; Ozaki scheme I; `pirate`, `mode`                          |
|     3 | Metal extension; `device`                                                                       |
|     4 | CUDA extension                                                                                  |
|     5 | Decompose and reconstruct on the GPU                                                            |

## Open

- Whether 2-limb types are replaced under `using` alone (decided from the Stage 1 benchmark)
- Whether matrix-vector products and dot products are added
- Which package holds the eigenvalue solver

## References

1. K. Ozaki, T. Ogita, S. Oishi, S. M. Rump, "Error-free transformations of matrix multiplication by using fast routines of matrix multiplication and its applications", Numerical Algorithms 59 (2012) 95–118.
2. K. Ozaki, Y. Uchino, T. Imamura, "Ozaki Scheme II: A GEMM-oriented emulation of floating-point matrix multiplication using an integer modular technique", [arXiv:2504.08009](https://arxiv.org/abs/2504.08009).
3. H. Ootomo, K. Ozaki, R. Yokota, "DGEMM on Integer Matrix Multiplication Unit", [arXiv:2306.11975](https://arxiv.org/abs/2306.11975).
4. Y. Uchino, K. Ozaki, T. Imamura, "Performance enhancement of the Ozaki scheme on integer matrix multiplication unit", [arXiv:2409.13313](https://arxiv.org/abs/2409.13313).
5. D. K. Zhang, "Fast Algorithms for High-Precision Floating-Point Arithmetic", PhD thesis, Stanford University ([PDF](https://theory.stanford.edu/~aiken/publications/theses/zhang.pdf)).
6. [MultiFloats.jl](https://github.com/dzhang314/MultiFloats.jl) v3.3.2 (addition in `src/mfadd.jl`, multiplication in `src/mfmul.jl`).
