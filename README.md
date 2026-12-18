# OzakiScheme.jl

[![Julia 1.12+](https://badgen.net/static/Julia/1.12%2B/007ec6?icon=https%3A%2F%2Fraw.githubusercontent.com%2FJuliaLang%2Fjulia-logo-graphics%2Fmaster%2Fimages%2Fjulia-dots.svg)](https://julialang.org/downloads/)
[![Citation](https://img.shields.io/badge/citation-CFF-7A8288)](CITATION.cff)
[![license](https://img.shields.io/github/license/ohno/OzakiScheme.jl?label=license)](LICENSE)
[![code style: runic](https://img.shields.io/badge/code_style-%E1%9A%B1%E1%9A%A2%E1%9A%BE%E1%9B%81%E1%9A%B2-black)](https://github.com/fredrikekre/Runic.jl)
[![contributer's guide: ColPrac](https://img.shields.io/badge/contributer%27s%20guide-ColPrac-blueviolet)](https://github.com/SciML/ColPrac)
[![CI](https://github.com/ohno/OzakiScheme.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/ohno/OzakiScheme.jl/actions/workflows/CI.yml?query=branch%3Amain)
[![Aqua](https://img.shields.io/github/actions/workflow/status/ohno/OzakiScheme.jl/Aqua.yml?branch=main&event=push&label=Aqua&logo=data%3Aimage%2Fsvg%2Bxml%3Bbase64%2CPHN2ZyB4bWxucz0iaHR0cDovL3d3dy53My5vcmcvMjAwMC9zdmciIHZpZXdCb3g9IjAgMCA3OS4zNzUgNTguNjc0Ij48ZyBzdHJva2U9IiNmNWY1ZjUiIHN0cm9rZS13aWR0aD0iNC44ODciPjxjaXJjbGUgZmlsbD0iIzM4OTgyNiIgY3g9IjM5LjY4OCIgY3k9IjIzLjk5MiIgcj0iMjEuNTQ5Ii8%2BPGNpcmNsZSBmaWxsPSIjY2IzYzMzIiBjeD0iMTcuNDQzIiBjeT0iNDEuMjMxIiByPSIxNSIvPjxjaXJjbGUgZmlsbD0iIzk1NThiMiIgY3g9IjYxLjkzMiIgY3k9IjQxLjIzMSIgcj0iMTUiLz48L2c%2BPC9zdmc%2B)](https://github.com/ohno/OzakiScheme.jl/actions/workflows/Aqua.yml?query=branch%3Amain)
[![JET](https://img.shields.io/github/actions/workflow/status/ohno/OzakiScheme.jl/JET.yml?branch=main&event=push&label=%F0%9F%9B%A9%EF%B8%8F%20JET)](https://github.com/ohno/OzakiScheme.jl/actions/workflows/JET.yml?query=branch%3Amain)

OzakiScheme.jl replaces dense matrix products in Julia with the Ozaki scheme, a high-precision product built from exact `Float64` GEMM calls, without any change to user code. Loading the package is all it takes.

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

- OS means OzakiScheme.jl computes the product. `-` means the matrix type cannot exist (Metal has no `Float64`). `Float32xN` and `Float64xN` are the `MultiFloat` types of [MultiFloats.jl](https://github.com/dzhang314/MultiFloats.jl) with N = 2, 3, 4.
- In the `using` column, OS applies from `min_size` up; smaller products use the standard implementation.
- **Loading the package replaces the products of `MultiFloat` matrices** in the whole session, also inside other packages: it adds methods to LinearAlgebra functions for matrices of a type that MultiFloats.jl owns.
- **`OzakiScheme.pirate!()` commits type piracy**: it replaces the products of `Float32` and `Float64` matrices, which belong to Julia itself.
- This version (Stage 1 of [SPEC.md](SPEC.md)) implements the two CPU rows of `MultiFloat` matrices in the `using` column. `pirate!()` and the GPU rows are specified in SPEC.md and not implemented yet.

## Usage

Requires [Julia](https://julialang.org/install/) 1.12 or later.

```julia
import Pkg; Pkg.add(url="https://github.com/ohno/OzakiScheme.jl.git")
```

```julia
using MultiFloats, OzakiScheme
A = rand(Float64x4, 1024, 1024)
B = rand(Float64x4, 1024, 1024)
C = A * B;  # computed by the Ozaki scheme
```

`mul!` and the other functions of LinearAlgebra come from LinearAlgebra, as always:

```julia
using LinearAlgebra
mul!(C, A, B);         # C = A B, in place
mul!(C, A', B, 2, 1);  # C = 2 A' B + C
```

Nothing is exported, and no code has to change. To use the package in a program without editing it, load it before the program:

```sh
echo 'using OzakiScheme' > ozaki.jl
julia -L ozaki.jl program.jl
```

or add `using OzakiScheme` to `~/.julia/config/startup.jl`. On load, one line names what is replaced:

```text
[ Info: OzakiScheme: products of Matrix{MultiFloat{T,N}} (T = Float32, Float64; N = 2, 3, 4) use the Ozaki scheme (mode fast, min_size 288).
```

To see which implementation computes a product, turn on the debug messages of the package, with `JULIA_DEBUG=OzakiScheme` in the environment or in the session. Every product of at least `min_size` then logs one line: the Ozaki scheme, or the standard implementation and why (for example, the first matrix has a NaN). A smaller product logs none and uses the standard implementation.

```julia
ENV["JULIA_DEBUG"] = "OzakiScheme"
C = A * B;
```

```text
┌ Debug: OzakiScheme: 1024 × 1024 × 1024 product of MultiFloat{Float64, 4} by the Ozaki scheme.
└ @ OzakiScheme ~/.julia/packages/OzakiScheme/…/src/dispatch.jl:81
```

To compare with the standard implementation in the same session, compute inside `OzakiScheme.standard`:

```julia
C0 = OzakiScheme.standard(() -> A * B)  # the standard product
maximum(abs, C - C0)
@time OzakiScheme.standard(() -> A * B);
```

`OzakiScheme.standard(f)` calls `f()` with the standard implementation for every product and returns its value; `OzakiScheme.standard(main)` runs a whole program this way. It holds for the task that calls it and the tasks started inside `f`, not for other tasks, and it ends when `f` returns or throws.

| Kind          | Covered                                                                         |
| :------------ | :------------------------------------------------------------------------------ |
| Operations    | `A * B`, 3- and 5-argument `mul!`, products with transpose or adjoint, `A' * A` |
| Element types | `MultiFloat{Float32,N}`, `MultiFloat{Float64,N}` (N = 2, 3, 4)                  |
| Array types   | `Matrix` and its strided views                                                  |

- A product is replaced when the smallest of its three dimensions is at least `min_size`. A matrix that contains NaN or Inf uses the standard implementation: `A` and `B`, and for `mul!(C, A, B, α, β)` with β ≠ 0 also `C`. So does an α or β that is NaN or Inf, and α = 0, where the result is `C β` whatever `A` and `B` hold. So does a matrix with a number that is not normalized (`MultiFloats.isnormalized`), such as one built from its limbs.
- The result satisfies `err ≤ max(1, err of the standard product)` on every accuracy test matrix, where `err = max |Ĉᵢⱼ − Cᵢⱼ| / (eps(T) · (|A||B|)ᵢⱼ)` and `C` is the exact product (mode `fast` of SPEC.md). The test matrices are the φ-series `(rand − 0.5)·exp(φ·randn)` with φ = 0.5 to 4 at N = 64 and 256 and with φ = 4 at N = 352, 1024, and 2048, an 8 × 4100 × 8 product, and matrices with condition numbers up to 2^precision at N = 64. From N = 256 up, `err` is compared with the exact product on the 256 elements with the smallest `(|A||B|)ᵢⱼ / (‖A(i,:)‖₂ ‖B(:,j)‖₂)`, where the truncation weighs most, and a bound on the truncation error covers every other element.
- The result is bitwise identical for every number of Julia and BLAS threads, and it satisfies `MultiFloats.isnormalized`.
- Not covered, and left to the standard implementation: matrix-vector products and dot products; `mul!` with a complex α or β; complex, sparse, and structured matrices such as `Symmetric`; other strided arrays such as a reshaped view; element types that are not concrete.

The algorithm is Ozaki scheme II (Algorithm 1 of [arXiv:2504.08009](https://arxiv.org/abs/2504.08009)): scale and truncate both matrices to integers, multiply their residues for s moduli below 2²² with `Float64` GEMM, one call per modulus and per 2048 of the inner dimension, and recover the product by the Chinese remainder theorem.

| Element type          | `Float32x2` | `Float32x3` | `Float32x4` | `Float64x2` | `Float64x3` | `Float64x4` |
| :-------------------- | ----------: | ----------: | ----------: | ----------: | ----------: | ----------: |
| Moduli s              |           8 |          10 |          12 |          13 |          18 |          23 |
| Bits k kept per norm  |          87 |         109 |         131 |         142 |         197 |         252 |

Two limits follow from the algorithm:

- **Accuracy is relative to the norms of the rows of `A` and the columns of `B`.** Each row of `A` and each column of `B` is truncated k bits below its 2-norm, so the error of `Ĉᵢⱼ` is bounded relative to `‖A(i,:)‖₂ ‖B(:,j)‖₂`, not to `(|A||B|)ᵢⱼ`. An element far smaller than the norm of its row or column keeps fewer digits than in the standard product, and one more than k bits below it is dropped. For example, for the 400 × 400 `Float64x2` matrix `A` with `1 + x` on the diagonal and `x` elsewhere, the off-diagonal elements of the product of `A` with the identity matrix `Matrix{Float64x2}(I, 400, 400)` are correct to about 13 digits for `x = 1e-30` and are zero for `x = 1e-80`; the standard product returns `A`. Random matrices reach this limit beyond the tested range of the φ-series: at N = 512, in 12 draws per element type (`A`, then `B`, from `StableRNG(1)` to `StableRNG(12)`), on the 256 elements described above, `err` stays within `max(1, err of the standard product on these elements)` for φ = 5; for φ = 6 it is above that in 1 to 10 of the draws, depending on the element type, and reaches 269 (the standard product on these elements: at most 3.9); and for φ = 8 `err` is above 400 in every draw.
- **Memory**: a p × q by q × r product allocates about `8·s·(pq + qr + pr)` bytes of work space, which is 9.3 GB for `Float64x4` at N = 4096. `A * B` allocates its result as well, 0.5 GB there; `mul!` does not.

## Settings

Settings are read when the package loads, from environment variables and from [Preferences.jl](https://github.com/JuliaPackaging/Preferences.jl); the environment variable wins.

| Setting    | Environment variable   | Meaning                                    | Default |
| :--------- | :--------------------- | :----------------------------------------- | :------ |
| `min_size` | `OZAKISCHEME_MIN_SIZE` | Smallest size replaced under `using` alone | `288`   |
| `quiet`    | `OZAKISCHEME_QUIET`    | `true` suppresses `@info`                  | `false` |

```sh
OZAKISCHEME_MIN_SIZE=128 OZAKISCHEME_QUIET=true julia program.jl
```

```toml
# LocalPreferences.toml, next to the Project.toml that lists OzakiScheme
[OzakiScheme]
min_size = 128
quiet = true
```

In a session or a notebook, set the variables before the package loads. `OzakiScheme.settings()` returns the settings in effect:

```julia
ENV["OZAKISCHEME_MIN_SIZE"] = "128"
ENV["OZAKISCHEME_QUIET"] = "true"
using MultiFloats, OzakiScheme
OzakiScheme.settings()  # (min_size = 128, quiet = true)
```

The line on load is a log message. Jupyter shows log messages on a colored background, as it shows everything written to the standard error; `quiet` removes the line.

## Benchmark

The product of two N × N matrices of the φ-series `(rand − 0.5)·exp(φ·randn)` with φ = 1: the median time in milliseconds, the ratio of the standard time to the time of OzakiScheme.jl, the time of each step of OzakiScheme.jl, and `err` on 256 sampled elements. The faster time is in bold.

- The standard implementation is the generic product of LinearAlgebra, measured in a process that has not loaded OzakiScheme. It runs on one thread; in OzakiScheme.jl the GEMM calls use the threads of the BLAS, and the other steps the Julia threads, one here.
- OzakiScheme.jl is measured with `min_size = 1`, so that it computes the product at every size.
- A time is the median of up to 100 runs within 3 seconds; a product that takes longer is timed once. The steps are timed one after another, apart from the product: memory allocation and garbage collection fall differently, so their times do not add up to the time of the product.
- With OpenBLAS, the BLAS that Julia ships, OzakiScheme.jl is faster than the standard product for every element type from N = 288 up. `Float32x2` is the last type to gain: it is slower at N = 256 and faster at N = 288, in the second run as well (last table). This is why the default `min_size` is 288. The other types gain from smaller sizes on, `Float64x2` from 256, `Float32x3` from 128, and the rest from 64; lower `min_size` for them.
- With AppleAccelerate.jl the time of GEMM at N = 1,024 is not stable on this machine: in three runs it was 67, 89, and 125 ms for `Float64x3`. The tables are from one run.

- Machine: Apple M6, 12 CPU threads, macOS 27.2, load average 1.28, 1.95, 2.09 before the run
- Standard: Julia 1.13.4 with 1 thread(s); BLAS libopenblas64_.0.3.30.dylib with 6 thread(s); OzakiScheme not loaded; MultiFloats 3.3.2, BenchmarkTools 1.8.0, StableRNGs 1.1.0
- OzakiScheme.jl with OpenBLAS: Julia 1.13.4 with 1 thread(s); BLAS libopenblas64_.0.3.30.dylib with 6 thread(s); OzakiScheme loaded; MultiFloats 3.3.2, BenchmarkTools 1.8.0, StableRNGs 1.1.0, OzakiScheme 0.0.1
- OzakiScheme.jl with AppleAccelerate.jl: Julia 1.13.4 with 1 thread(s); BLAS libopenblas64_.0.3.30.dylib, Accelerate with 12 thread(s); OzakiScheme loaded; MultiFloats 3.3.2, BenchmarkTools 1.8.0, StableRNGs 1.1.0, OzakiScheme 0.0.1, AppleAccelerate 0.8.2

### OpenBLAS

`Matrix{Float32x2}`

| N | Standard (ms) | OzakiScheme.jl (ms) | Ratio | Decompose (ms) | GEMM (ms) | Reconstruct (ms) | err, standard | err, OzakiScheme.jl |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 64 | **0.129** | 0.459 | 0.281 | 0.186 | 0.0735 | 0.187 | 0.83 | 0.064 |
| 128 | **1.03** | 2.15 | 0.478 | 0.894 | 0.182 | 1.04 | 0.79 | 0.044 |
| 256 | **8.24** | 9.18 | 0.897 | 2.59 | 1.13 | 4.34 | 0.65 | 0.026 |
| 288 | 11.8 | **11.3** | 1.04 | 3.27 | 1.41 | 5.06 | 0.6 | 0.033 |
| 512 | 66.6 | **39.9** | 1.67 | 10.1 | 8.35 | 13.4 | 0.81 | 0.03 |
| 1,024 | 534.0 | **194.0** | 2.76 | 40.7 | 61.0 | 57.5 | 1.3 | 0.018 |
| 2,048 | 4290.0 | **937.0** | 4.58 | 170.0 | 465.0 | 241.0 | 0.71 | 0.014 |
| 4,096 | 34600.0 | **5440.0** | 6.35 | 679.0 | 3650.0 | 1000.0 | 1.4 | 0.01 |

`Matrix{Float32x3}`

| N | Standard (ms) | OzakiScheme.jl (ms) | Ratio | Decompose (ms) | GEMM (ms) | Reconstruct (ms) | err, standard | err, OzakiScheme.jl |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 64 | **0.553** | 0.662 | 0.834 | 0.256 | 0.104 | 0.267 | 0.17 | 0.013 |
| 128 | 4.33 | **2.97** | 1.46 | 1.2 | 0.238 | 1.42 | 0.15 | 0.012 |
| 256 | 34.6 | **12.2** | 2.83 | 3.87 | 1.43 | 4.01 | 0.14 | 0.0052 |
| 288 | 49.2 | **15.0** | 3.27 | 4.89 | 1.77 | 4.88 | 0.13 | 0.008 |
| 512 | 276.0 | **50.5** | 5.46 | 15.0 | 10.5 | 15.8 | 0.21 | 0.012 |
| 1,024 | 2210.0 | **242.0** | 9.15 | 62.0 | 77.9 | 64.7 | 0.18 | 0.005 |
| 2,048 | 17700.0 | **1210.0** | 14.7 | 261.0 | 598.0 | 255.0 | 0.18 | 0.0027 |
| 4,096 | 142000.0 | **6910.0** | 20.5 | 1040.0 | 4750.0 | 1020.0 | 0.14 | 0.0026 |

`Matrix{Float32x4}`

| N | Standard (ms) | OzakiScheme.jl (ms) | Ratio | Decompose (ms) | GEMM (ms) | Reconstruct (ms) | err, standard | err, OzakiScheme.jl |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 64 | 1.31 | **0.842** | 1.55 | 0.339 | 0.112 | 0.331 | 0.021 | 0.0019 |
| 128 | 10.5 | **3.83** | 2.74 | 1.58 | 0.287 | 1.82 | 0.024 | 0.0028 |
| 256 | 84.1 | **16.0** | 5.26 | 5.5 | 1.72 | 5.16 | 0.026 | 0.001 |
| 288 | 120.0 | **19.7** | 6.07 | 6.92 | 2.12 | 6.29 | 0.02 | 0.0014 |
| 512 | 675.0 | **65.7** | 10.3 | 21.2 | 12.7 | 20.6 | 0.02 | 0.0013 |
| 1,024 | 5390.0 | **312.0** | 17.3 | 84.0 | 94.8 | 85.8 | 0.026 | 0.00081 |
| 2,048 | 43100.0 | **1510.0** | 28.6 | 332.0 | 732.0 | 341.0 | 0.03 | 0.00068 |
| 4,096 | 344000.0 | **8530.0** | 40.3 | 1330.0 | 5660.0 | 1360.0 | 0.018 | 0.00023 |

`Matrix{Float64x2}`

| N | Standard (ms) | OzakiScheme.jl (ms) | Ratio | Decompose (ms) | GEMM (ms) | Reconstruct (ms) | err, standard | err, OzakiScheme.jl |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 64 | **0.265** | 0.736 | 0.361 | 0.31 | 0.136 | 0.28 | 0.52 | 0.051 |
| 128 | **2.12** | 3.21 | 0.663 | 1.33 | 0.309 | 1.51 | 0.66 | 0.041 |
| 256 | 16.9 | **13.5** | 1.25 | 4.38 | 1.86 | 4.39 | 0.98 | 0.036 |
| 288 | 24.1 | **16.6** | 1.45 | 5.48 | 2.32 | 5.29 | 0.8 | 0.035 |
| 512 | 135.0 | **57.6** | 2.35 | 17.1 | 13.9 | 17.6 | 0.74 | 0.032 |
| 1,024 | 1080.0 | **287.0** | 3.77 | 66.2 | 104.0 | 73.1 | 0.89 | 0.021 |
| 2,048 | 8660.0 | **1460.0** | 5.92 | 268.0 | 812.0 | 295.0 | 0.92 | 0.016 |
| 4,096 | 69500.0 | **8650.0** | 8.04 | 1120.0 | 6240.0 | 1180.0 | 1.8 | 0.011 |

`Matrix{Float64x3}`

| N | Standard (ms) | OzakiScheme.jl (ms) | Ratio | Decompose (ms) | GEMM (ms) | Reconstruct (ms) | err, standard | err, OzakiScheme.jl |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 64 | 3.27 | **1.04** | 3.13 | 0.35 | 0.186 | 0.485 | 0.13 | 0.008 |
| 128 | 26.6 | **5.09** | 5.22 | 1.71 | 0.426 | 2.53 | 0.16 | 0.009 |
| 256 | 214.0 | **20.3** | 10.5 | 5.19 | 2.6 | 8.03 | 0.16 | 0.0076 |
| 288 | 305.0 | **25.0** | 12.2 | 6.56 | 3.31 | 9.65 | 0.16 | 0.0055 |
| 512 | 1720.0 | **87.7** | 19.6 | 20.1 | 19.5 | 32.1 | 0.19 | 0.013 |
| 1,024 | 13800.0 | **420.0** | 32.9 | 80.2 | 146.0 | 134.0 | 0.17 | 0.0051 |
| 2,048 | 111000.0 | **2130.0** | 52.1 | 343.0 | 1120.0 | 570.0 | 0.2 | 0.0038 |
| 4,096 | 888000.0 | **12500.0** | 71.3 | 1380.0 | 8560.0 | 2300.0 | 0.15 | 0.0025 |

`Matrix{Float64x4}`

| N | Standard (ms) | OzakiScheme.jl (ms) | Ratio | Decompose (ms) | GEMM (ms) | Reconstruct (ms) | err, standard | err, OzakiScheme.jl |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 64 | 5.08 | **1.46** | 3.48 | 0.552 | 0.245 | 0.665 | 0.022 | 0.0022 |
| 128 | 40.7 | **6.9** | 5.91 | 2.05 | 0.565 | 3.43 | 0.021 | 0.0024 |
| 256 | 322.0 | **27.6** | 11.7 | 7.66 | 3.37 | 10.3 | 0.034 | 0.0031 |
| 288 | 461.0 | **33.3** | 13.8 | 9.67 | 4.22 | 13.1 | 0.028 | 0.0014 |
| 512 | 2610.0 | **116.0** | 22.4 | 29.4 | 24.9 | 43.0 | 0.054 | 0.002 |
| 1,024 | 20900.0 | **549.0** | 38.1 | 120.0 | 188.0 | 172.0 | 0.037 | 0.00092 |
| 2,048 | 167000.0 | **2750.0** | 60.7 | 494.0 | 1430.0 | 687.0 | 0.02 | 0.00081 |
| 4,096 | 1.35e6 | **16100.0** | 84.0 | 1980.0 | 11600.0 | 2810.0 | 0.02 | 0.00042 |

### AppleAccelerate.jl

`Matrix{Float32x2}`

| N | Standard (ms) | OzakiScheme.jl (ms) | Ratio | Decompose (ms) | GEMM (ms) | Reconstruct (ms) | err, standard | err, OzakiScheme.jl |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 64 | **0.129** | 0.411 | 0.314 | 0.189 | 0.0122 | 0.195 | 0.83 | 0.064 |
| 128 | **1.03** | 1.53 | 0.67 | 0.679 | 0.0792 | 0.749 | 0.79 | 0.044 |
| 256 | 8.24 | **6.47** | 1.27 | 2.77 | 0.56 | 3.14 | 0.65 | 0.026 |
| 288 | 11.8 | **7.96** | 1.48 | 3.51 | 0.738 | 3.79 | 0.6 | 0.033 |
| 512 | 66.6 | **29.0** | 2.29 | 10.7 | 4.71 | 13.6 | 0.81 | 0.03 |
| 1,024 | 534.0 | **140.0** | 3.82 | 41.3 | 40.1 | 58.0 | 1.3 | 0.018 |
| 2,048 | 4290.0 | **674.0** | 6.36 | 175.0 | 251.0 | 237.0 | 0.71 | 0.014 |
| 4,096 | 34600.0 | **3860.0** | 8.95 | 695.0 | 2060.0 | 993.0 | 1.4 | 0.01 |

`Matrix{Float32x3}`

| N | Standard (ms) | OzakiScheme.jl (ms) | Ratio | Decompose (ms) | GEMM (ms) | Reconstruct (ms) | err, standard | err, OzakiScheme.jl |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 64 | **0.553** | 0.589 | 0.939 | 0.268 | 0.0255 | 0.268 | 0.17 | 0.013 |
| 128 | 4.33 | **2.09** | 2.07 | 0.926 | 0.0895 | 1.01 | 0.15 | 0.012 |
| 256 | 34.6 | **8.62** | 4.01 | 3.77 | 0.72 | 4.0 | 0.14 | 0.0052 |
| 288 | 49.2 | **10.7** | 4.61 | 4.71 | 0.923 | 4.88 | 0.13 | 0.008 |
| 512 | 276.0 | **37.1** | 7.44 | 14.9 | 6.19 | 15.8 | 0.21 | 0.012 |
| 1,024 | 2210.0 | **176.0** | 12.6 | 58.6 | 37.3 | 64.7 | 0.18 | 0.005 |
| 2,048 | 17700.0 | **843.0** | 21.0 | 254.0 | 316.0 | 255.0 | 0.18 | 0.0027 |
| 4,096 | 142000.0 | **4790.0** | 29.6 | 1050.0 | 2600.0 | 1020.0 | 0.14 | 0.0026 |

`Matrix{Float32x4}`

| N | Standard (ms) | OzakiScheme.jl (ms) | Ratio | Decompose (ms) | GEMM (ms) | Reconstruct (ms) | err, standard | err, OzakiScheme.jl |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 64 | 1.31 | **0.751** | 1.74 | 0.354 | 0.0176 | 0.332 | 0.021 | 0.0019 |
| 128 | 10.5 | **2.8** | 3.75 | 1.29 | 0.107 | 1.29 | 0.024 | 0.0028 |
| 256 | 84.1 | **11.7** | 7.21 | 5.19 | 1.02 | 5.16 | 0.026 | 0.001 |
| 288 | 120.0 | **14.4** | 8.31 | 6.55 | 1.23 | 6.3 | 0.02 | 0.0014 |
| 512 | 675.0 | **49.9** | 13.5 | 20.9 | 7.08 | 20.6 | 0.02 | 0.0013 |
| 1,024 | 5390.0 | **229.0** | 23.6 | 83.1 | 45.1 | 85.8 | 0.026 | 0.00081 |
| 2,048 | 43100.0 | **1080.0** | 39.8 | 326.0 | 380.0 | 340.0 | 0.03 | 0.00068 |
| 4,096 | 344000.0 | **5930.0** | 57.9 | 1300.0 | 3030.0 | 1360.0 | 0.018 | 0.00023 |

`Matrix{Float64x2}`

| N | Standard (ms) | OzakiScheme.jl (ms) | Ratio | Decompose (ms) | GEMM (ms) | Reconstruct (ms) | err, standard | err, OzakiScheme.jl |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 64 | **0.265** | 0.635 | 0.418 | 0.309 | 0.0348 | 0.28 | 0.52 | 0.051 |
| 128 | **2.12** | 2.29 | 0.926 | 1.05 | 0.116 | 1.07 | 0.66 | 0.041 |
| 256 | 16.9 | **9.77** | 1.73 | 4.06 | 0.965 | 4.37 | 0.98 | 0.036 |
| 288 | 24.1 | **11.9** | 2.03 | 5.12 | 1.39 | 5.28 | 0.8 | 0.035 |
| 512 | 135.0 | **42.4** | 3.19 | 16.1 | 7.92 | 17.6 | 0.74 | 0.032 |
| 1,024 | 1080.0 | **191.0** | 5.67 | 64.4 | 49.9 | 73.7 | 0.89 | 0.021 |
| 2,048 | 8660.0 | **994.0** | 8.72 | 265.0 | 410.0 | 295.0 | 0.92 | 0.016 |
| 4,096 | 69500.0 | **5790.0** | 12.0 | 1100.0 | 3440.0 | 1180.0 | 1.8 | 0.011 |

`Matrix{Float64x3}`

| N | Standard (ms) | OzakiScheme.jl (ms) | Ratio | Decompose (ms) | GEMM (ms) | Reconstruct (ms) | err, standard | err, OzakiScheme.jl |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 64 | 3.27 | **0.914** | 3.58 | 0.349 | 0.0462 | 0.49 | 0.13 | 0.008 |
| 128 | 26.6 | **3.64** | 7.3 | 1.21 | 0.162 | 1.98 | 0.16 | 0.009 |
| 256 | 214.0 | **14.3** | 15.0 | 4.8 | 1.57 | 7.8 | 0.16 | 0.0076 |
| 288 | 305.0 | **17.6** | 17.3 | 6.02 | 1.95 | 9.62 | 0.16 | 0.0055 |
| 512 | 1720.0 | **62.9** | 27.4 | 19.0 | 10.9 | 32.4 | 0.19 | 0.013 |
| 1,024 | 13800.0 | **340.0** | 40.7 | 74.2 | 125.0 | 135.0 | 0.17 | 0.0051 |
| 2,048 | 111000.0 | **1510.0** | 73.3 | 310.0 | 569.0 | 567.0 | 0.2 | 0.0038 |
| 4,096 | 888000.0 | **8510.0** | 104.0 | 1280.0 | 4620.0 | 2270.0 | 0.15 | 0.0025 |

`Matrix{Float64x4}`

| N | Standard (ms) | OzakiScheme.jl (ms) | Ratio | Decompose (ms) | GEMM (ms) | Reconstruct (ms) | err, standard | err, OzakiScheme.jl |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 64 | 5.08 | **1.26** | 4.02 | 0.505 | 0.0585 | 0.659 | 0.022 | 0.0022 |
| 128 | 40.7 | **4.98** | 8.18 | 1.77 | 0.232 | 2.57 | 0.021 | 0.0024 |
| 256 | 322.0 | **19.8** | 16.3 | 7.09 | 2.1 | 10.3 | 0.034 | 0.0031 |
| 288 | 461.0 | **24.6** | 18.7 | 8.94 | 2.44 | 12.9 | 0.028 | 0.0014 |
| 512 | 2610.0 | **85.3** | 30.5 | 27.4 | 13.6 | 42.5 | 0.054 | 0.002 |
| 1,024 | 20900.0 | **375.0** | 55.8 | 109.0 | 109.0 | 172.0 | 0.037 | 0.00092 |
| 2,048 | 167000.0 | **1950.0** | 85.7 | 478.0 | 728.0 | 687.0 | 0.02 | 0.00081 |
| 4,096 | 1.35e6 | **10900.0** | 123.0 | 1880.0 | 7110.0 | 2750.0 | 0.02 | 0.00042 |

### Around `min_size`

A second run of the same benchmark for `Matrix{Float32x2}`, the last type to gain, between N = 224 and 384.

- Machine: Apple M6, 12 CPU threads, macOS 27.2, load average 1.54, 1.98, 2.04 before the run

| N | Standard (ms) | OzakiScheme.jl, OpenBLAS (ms) | Ratio | OzakiScheme.jl, AppleAccelerate.jl (ms) | Ratio |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 224 | 5.7 | 6.88 | 0.828 | **4.78** | 1.19 |
| 256 | 8.5 | 9.19 | 0.925 | **6.49** | 1.31 |
| 288 | 12.1 | 11.3 | 1.07 | **7.97** | 1.52 |
| 320 | 16.6 | 14.4 | 1.15 | **10.0** | 1.66 |
| 352 | 22.1 | 17.6 | 1.25 | **12.1** | 1.82 |
| 384 | 28.7 | 21.0 | 1.37 | **15.0** | 1.91 |

Reproduce the tables with:

```sh
julia --project=benchmark --startup-file=no -e 'using Pkg; Pkg.instantiate()'
julia --project=benchmark --startup-file=no benchmark/matmul.jl 64 128 256 288 512 1024 2048 4096
julia --project=benchmark --startup-file=no benchmark/matmul.jl 224 256 288 320 352 384
```

## Development

Please open an [issue](https://github.com/ohno/OzakiScheme.jl/issues) to discuss significant changes before you start on them. For collaboration, we follow the [ColPrac](https://github.com/SciML/ColPrac) guidelines. Both human developers and AI coding agents must follow [AGENTS.md](AGENTS.md).

## Citation

If you use this package in your work, please cite it using [CITATION.cff](CITATION.cff).

## Acknowledgments

This package is built on an initial project template generated using [Julia Package Factory](https://github.com/JuliaPackageFactory).
