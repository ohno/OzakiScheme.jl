# OzakiScheme.jl

[![Julia 1.12+](https://badgen.net/static/Julia/1.12%2B/007ec6?icon=https%3A%2F%2Fraw.githubusercontent.com%2FJuliaLang%2Fjulia-logo-graphics%2Fmaster%2Fimages%2Fjulia-dots.svg)](https://julialang.org/downloads/)
[![Citation](https://img.shields.io/badge/citation-CFF-7A8288)](CITATION.cff)
[![license](https://img.shields.io/github/license/ohno/OzakiScheme.jl?label=license)](LICENSE)
[![code style: runic](https://img.shields.io/badge/code_style-%E1%9A%B1%E1%9A%A2%E1%9A%BE%E1%9B%81%E1%9A%B2-black)](https://github.com/fredrikekre/Runic.jl)
[![contributer's guide: ColPrac](https://img.shields.io/badge/contributer%27s%20guide-ColPrac-blueviolet)](https://github.com/SciML/ColPrac)
[![CI](https://github.com/ohno/OzakiScheme.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/ohno/OzakiScheme.jl/actions/workflows/CI.yml?query=branch%3Amain)
[![Aqua](https://img.shields.io/github/actions/workflow/status/ohno/OzakiScheme.jl/Aqua.yml?branch=main&event=push&label=Aqua&logo=data%3Aimage%2Fsvg%2Bxml%3Bbase64%2CPHN2ZyB4bWxucz0iaHR0cDovL3d3dy53My5vcmcvMjAwMC9zdmciIHZpZXdCb3g9IjAgMCA3OS4zNzUgNTguNjc0Ij48ZyBzdHJva2U9IiNmNWY1ZjUiIHN0cm9rZS13aWR0aD0iNC44ODciPjxjaXJjbGUgZmlsbD0iIzM4OTgyNiIgY3g9IjM5LjY4OCIgY3k9IjIzLjk5MiIgcj0iMjEuNTQ5Ii8%2BPGNpcmNsZSBmaWxsPSIjY2IzYzMzIiBjeD0iMTcuNDQzIiBjeT0iNDEuMjMxIiByPSIxNSIvPjxjaXJjbGUgZmlsbD0iIzk1NThiMiIgY3g9IjYxLjkzMiIgY3k9IjQxLjIzMSIgcj0iMTUiLz48L2c%2BPC9zdmc%2B)](https://github.com/ohno/OzakiScheme.jl/actions/workflows/Aqua.yml?query=branch%3Amain)
[![JET](https://img.shields.io/github/actions/workflow/status/ohno/OzakiScheme.jl/JET.yml?branch=main&event=push&label=%F0%9F%9B%A9%EF%B8%8F%20JET)](https://github.com/ohno/OzakiScheme.jl/actions/workflows/JET.yml?query=branch%3Amain)

OzakiScheme.jl replaces dense matrix products in Julia with the Ozaki scheme, a high-precision product built from exact `Float64` GEMM calls, without any change to user code. Loading the package is the whole interface.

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
A = Float64x4.(rand(1024, 1024))
B = Float64x4.(rand(1024, 1024))
C = A * B  # computed by the Ozaki scheme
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

| Kind          | Covered                                                                         |
| :------------ | :------------------------------------------------------------------------------ |
| Operations    | `A * B`, 3- and 5-argument `mul!`, products with transpose or adjoint, `A' * A` |
| Element types | `MultiFloat{Float32,N}`, `MultiFloat{Float64,N}` (N = 2, 3, 4)                  |
| Array types   | `Matrix` and its strided views                                                  |

- A product is replaced when the smallest of its three dimensions is at least `min_size`. A matrix that contains NaN or Inf uses the standard implementation: `A` and `B`, and for `mul!(C, A, B, α, β)` with β ≠ 0 also `C`. So does an α or β that is NaN or Inf. So does a matrix with a number that is not normalized (`MultiFloats.isnormalized`), such as one built from its limbs.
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
- **Memory**: a p × q by q × r product allocates about `8·s·(pq + qr + pr)` bytes, which is 9.3 GB for `Float64x4` at N = 4096.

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

## Benchmark

The product of two N × N matrices of the φ-series `(rand − 0.5)·exp(φ·randn)` with φ = 1: the median time in milliseconds, the ratio of the standard time to the time of OzakiScheme.jl, the time of each step of OzakiScheme.jl, and `err` on 256 sampled elements. The faster time is in bold.

- The standard implementation is the generic product of LinearAlgebra, measured in a process that has not loaded OzakiScheme. It runs on one thread; in OzakiScheme.jl the GEMM calls use the threads of the BLAS, and the other steps the Julia threads, one here.
- OzakiScheme.jl is measured with `min_size = 1`, so that it computes the product at every size.
- A time is the median of up to 100 runs within 3 seconds; a product that takes longer is timed once. The steps are timed one after another, apart from the product: memory allocation and garbage collection fall differently, so their times do not add up to the time of the product.
- With OpenBLAS, the BLAS that Julia ships, OzakiScheme.jl is faster than the standard product for every element type from N = 288 up. `Float32x2` is the last type to gain: it is slower at N = 256 and faster at N = 288, in the second run as well (last table). This is why the default `min_size` is 288. The other types gain from smaller sizes on, `Float64x2` from 256, `Float32x3` from 128, and the rest from 64; lower `min_size` for them.

- Machine: Apple M6, 12 CPU threads, macOS 27.2, load average 1.53, 2.06, 2.55 before the run
- Standard: Julia 1.13.4 with 1 thread(s); BLAS libopenblas64_.0.3.30.dylib with 6 thread(s); OzakiScheme not loaded; MultiFloats 3.3.2, BenchmarkTools 1.8.0, StableRNGs 1.1.0
- OzakiScheme.jl with OpenBLAS: Julia 1.13.4 with 1 thread(s); BLAS libopenblas64_.0.3.30.dylib with 6 thread(s); OzakiScheme loaded; MultiFloats 3.3.2, BenchmarkTools 1.8.0, StableRNGs 1.1.0, OzakiScheme 0.0.1
- OzakiScheme.jl with AppleAccelerate.jl: Julia 1.13.4 with 1 thread(s); BLAS libopenblas64_.0.3.30.dylib, Accelerate with 12 thread(s); OzakiScheme loaded; MultiFloats 3.3.2, BenchmarkTools 1.8.0, StableRNGs 1.1.0, OzakiScheme 0.0.1, AppleAccelerate 0.8.2

### OpenBLAS

`Matrix{Float32x2}`

| N | Standard (ms) | OzakiScheme.jl (ms) | Ratio | Decompose (ms) | GEMM (ms) | Reconstruct (ms) | err, standard | err, OzakiScheme.jl |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 64 | **0.134** | 0.466 | 0.287 | 0.187 | 0.0766 | 0.186 | 0.83 | 0.064 |
| 128 | **1.07** | 2.14 | 0.499 | 0.887 | 0.182 | 1.02 | 0.79 | 0.044 |
| 256 | **8.42** | 9.11 | 0.925 | 2.59 | 1.15 | 4.33 | 0.65 | 0.026 |
| 288 | 12.0 | **11.2** | 1.07 | 3.26 | 1.41 | 5.22 | 0.6 | 0.033 |
| 512 | 67.5 | **39.8** | 1.69 | 10.1 | 8.34 | 13.3 | 0.81 | 0.03 |
| 1,024 | 543.0 | **197.0** | 2.75 | 40.3 | 60.9 | 57.7 | 1.3 | 0.018 |
| 2,048 | 4360.0 | **937.0** | 4.65 | 169.0 | 467.0 | 237.0 | 0.71 | 0.014 |
| 4,096 | 34800.0 | **5440.0** | 6.4 | 690.0 | 3660.0 | 993.0 | 1.4 | 0.01 |

`Matrix{Float32x3}`

| N | Standard (ms) | OzakiScheme.jl (ms) | Ratio | Decompose (ms) | GEMM (ms) | Reconstruct (ms) | err, standard | err, OzakiScheme.jl |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 64 | **0.553** | 0.654 | 0.846 | 0.271 | 0.0937 | 0.268 | 0.17 | 0.013 |
| 128 | 4.4 | **2.91** | 1.51 | 1.19 | 0.236 | 1.42 | 0.15 | 0.012 |
| 256 | 34.7 | **12.2** | 2.85 | 3.81 | 1.43 | 4.0 | 0.14 | 0.0052 |
| 288 | 49.1 | **15.1** | 3.26 | 4.8 | 1.77 | 4.89 | 0.13 | 0.008 |
| 512 | 277.0 | **50.4** | 5.5 | 15.0 | 10.4 | 15.7 | 0.21 | 0.012 |
| 1,024 | 2220.0 | **244.0** | 9.1 | 61.4 | 78.3 | 64.7 | 0.18 | 0.005 |
| 2,048 | 17700.0 | **1200.0** | 14.8 | 253.0 | 601.0 | 254.0 | 0.18 | 0.0027 |
| 4,096 | 141000.0 | **6870.0** | 20.5 | 1020.0 | 4700.0 | 1020.0 | 0.14 | 0.0026 |

`Matrix{Float32x4}`

| N | Standard (ms) | OzakiScheme.jl (ms) | Ratio | Decompose (ms) | GEMM (ms) | Reconstruct (ms) | err, standard | err, OzakiScheme.jl |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 64 | 1.31 | **0.833** | 1.57 | 0.354 | 0.112 | 0.331 | 0.021 | 0.0019 |
| 128 | 10.5 | **3.76** | 2.79 | 1.56 | 0.286 | 1.82 | 0.024 | 0.0028 |
| 256 | 83.9 | **15.9** | 5.27 | 5.34 | 1.72 | 5.15 | 0.026 | 0.001 |
| 288 | 119.0 | **19.6** | 6.09 | 6.73 | 2.12 | 6.29 | 0.02 | 0.0014 |
| 512 | 672.0 | **65.7** | 10.2 | 20.7 | 12.8 | 20.6 | 0.02 | 0.0013 |
| 1,024 | 5370.0 | **311.0** | 17.3 | 82.8 | 95.0 | 85.2 | 0.026 | 0.00081 |
| 2,048 | 43000.0 | **1490.0** | 28.9 | 329.0 | 739.0 | 339.0 | 0.03 | 0.00068 |
| 4,096 | 344000.0 | **8520.0** | 40.4 | 1290.0 | 5630.0 | 1360.0 | 0.018 | 0.00023 |

`Matrix{Float64x2}`

| N | Standard (ms) | OzakiScheme.jl (ms) | Ratio | Decompose (ms) | GEMM (ms) | Reconstruct (ms) | err, standard | err, OzakiScheme.jl |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 64 | **0.266** | 0.731 | 0.364 | 0.305 | 0.135 | 0.28 | 0.52 | 0.051 |
| 128 | **2.13** | 3.2 | 0.664 | 1.32 | 0.309 | 1.53 | 0.66 | 0.041 |
| 256 | 16.9 | **13.5** | 1.25 | 4.33 | 1.86 | 4.38 | 0.98 | 0.036 |
| 288 | 24.1 | **16.6** | 1.45 | 5.46 | 2.31 | 5.29 | 0.8 | 0.035 |
| 512 | 135.0 | **57.7** | 2.34 | 17.1 | 13.9 | 17.7 | 0.74 | 0.032 |
| 1,024 | 1080.0 | **286.0** | 3.79 | 66.3 | 105.0 | 73.5 | 0.89 | 0.021 |
| 2,048 | 8670.0 | **1470.0** | 5.88 | 270.0 | 808.0 | 295.0 | 0.92 | 0.016 |
| 4,096 | 69400.0 | **8720.0** | 7.96 | 1110.0 | 6180.0 | 1180.0 | 1.8 | 0.011 |

`Matrix{Float64x3}`

| N | Standard (ms) | OzakiScheme.jl (ms) | Ratio | Decompose (ms) | GEMM (ms) | Reconstruct (ms) | err, standard | err, OzakiScheme.jl |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 64 | 3.27 | **1.05** | 3.13 | 0.351 | 0.187 | 0.491 | 0.13 | 0.008 |
| 128 | 26.6 | **4.77** | 5.57 | 1.71 | 0.425 | 2.53 | 0.16 | 0.009 |
| 256 | 214.0 | **20.2** | 10.6 | 5.23 | 2.63 | 7.93 | 0.16 | 0.0076 |
| 288 | 305.0 | **24.8** | 12.3 | 6.58 | 3.28 | 9.79 | 0.16 | 0.0055 |
| 512 | 1750.0 | **87.0** | 20.1 | 20.1 | 19.5 | 32.9 | 0.19 | 0.013 |
| 1,024 | 13800.0 | **423.0** | 32.7 | 80.0 | 146.0 | 135.0 | 0.17 | 0.0051 |
| 2,048 | 111000.0 | **2140.0** | 51.7 | 334.0 | 1120.0 | 576.0 | 0.2 | 0.0038 |
| 4,096 | 900000.0 | **12500.0** | 72.2 | 1430.0 | 8560.0 | 2330.0 | 0.15 | 0.0025 |

`Matrix{Float64x4}`

| N | Standard (ms) | OzakiScheme.jl (ms) | Ratio | Decompose (ms) | GEMM (ms) | Reconstruct (ms) | err, standard | err, OzakiScheme.jl |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 64 | 5.08 | **1.43** | 3.55 | 0.516 | 0.243 | 0.653 | 0.022 | 0.0022 |
| 128 | 40.7 | **6.59** | 6.18 | 2.04 | 0.548 | 3.43 | 0.021 | 0.0024 |
| 256 | 322.0 | **27.4** | 11.8 | 7.59 | 3.39 | 10.3 | 0.034 | 0.0031 |
| 288 | 459.0 | **33.0** | 13.9 | 9.61 | 4.24 | 13.0 | 0.028 | 0.0014 |
| 512 | 2610.0 | **117.0** | 22.4 | 29.3 | 25.0 | 41.8 | 0.054 | 0.002 |
| 1,024 | 20900.0 | **550.0** | 37.9 | 118.0 | 189.0 | 170.0 | 0.037 | 0.00092 |
| 2,048 | 167000.0 | **2750.0** | 60.7 | 501.0 | 1440.0 | 679.0 | 0.02 | 0.00081 |
| 4,096 | 1.44e6 | **16000.0** | 89.8 | 1980.0 | 11600.0 | 2790.0 | 0.02 | 0.00042 |

### AppleAccelerate.jl

`Matrix{Float32x2}`

| N | Standard (ms) | OzakiScheme.jl (ms) | Ratio | Decompose (ms) | GEMM (ms) | Reconstruct (ms) | err, standard | err, OzakiScheme.jl |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 64 | **0.134** | 0.409 | 0.328 | 0.189 | 0.0122 | 0.195 | 0.83 | 0.064 |
| 128 | **1.07** | 1.54 | 0.695 | 0.701 | 0.0718 | 0.753 | 0.79 | 0.044 |
| 256 | 8.42 | **6.49** | 1.3 | 2.73 | 0.564 | 3.15 | 0.65 | 0.026 |
| 288 | 12.0 | **7.96** | 1.51 | 3.46 | 0.711 | 3.81 | 0.6 | 0.033 |
| 512 | 67.5 | **29.1** | 2.32 | 10.8 | 4.86 | 13.5 | 0.81 | 0.03 |
| 1,024 | 543.0 | **139.0** | 3.9 | 42.3 | 33.3 | 58.1 | 1.3 | 0.018 |
| 2,048 | 4360.0 | **676.0** | 6.44 | 174.0 | 253.0 | 235.0 | 0.71 | 0.014 |
| 4,096 | 34800.0 | **3870.0** | 8.99 | 700.0 | 2080.0 | 984.0 | 1.4 | 0.01 |

`Matrix{Float32x3}`

| N | Standard (ms) | OzakiScheme.jl (ms) | Ratio | Decompose (ms) | GEMM (ms) | Reconstruct (ms) | err, standard | err, OzakiScheme.jl |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 64 | **0.553** | 0.585 | 0.946 | 0.253 | 0.0248 | 0.267 | 0.17 | 0.013 |
| 128 | 4.4 | **2.08** | 2.12 | 0.921 | 0.0895 | 1.01 | 0.15 | 0.012 |
| 256 | 34.7 | **8.58** | 4.04 | 3.72 | 0.718 | 3.99 | 0.14 | 0.0052 |
| 288 | 49.1 | **10.6** | 4.62 | 4.76 | 0.886 | 4.88 | 0.13 | 0.008 |
| 512 | 277.0 | **37.1** | 7.47 | 14.7 | 6.39 | 15.7 | 0.21 | 0.012 |
| 1,024 | 2220.0 | **172.0** | 12.9 | 58.0 | 43.3 | 64.8 | 0.18 | 0.005 |
| 2,048 | 17700.0 | **839.0** | 21.1 | 247.0 | 314.0 | 254.0 | 0.18 | 0.0027 |
| 4,096 | 141000.0 | **4720.0** | 29.8 | 1010.0 | 2610.0 | 1020.0 | 0.14 | 0.0026 |

`Matrix{Float32x4}`

| N | Standard (ms) | OzakiScheme.jl (ms) | Ratio | Decompose (ms) | GEMM (ms) | Reconstruct (ms) | err, standard | err, OzakiScheme.jl |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 64 | 1.31 | **0.741** | 1.77 | 0.336 | 0.0176 | 0.332 | 0.021 | 0.0019 |
| 128 | 10.5 | **2.75** | 3.81 | 1.26 | 0.107 | 1.27 | 0.024 | 0.0028 |
| 256 | 83.9 | **11.5** | 7.3 | 5.08 | 0.864 | 5.15 | 0.026 | 0.001 |
| 288 | 119.0 | **14.3** | 8.37 | 6.41 | 1.12 | 6.29 | 0.02 | 0.0014 |
| 512 | 672.0 | **49.5** | 13.6 | 20.4 | 7.12 | 20.6 | 0.02 | 0.0013 |
| 1,024 | 5370.0 | **221.0** | 24.3 | 81.2 | 51.2 | 90.7 | 0.026 | 0.00081 |
| 2,048 | 43000.0 | **1090.0** | 39.4 | 322.0 | 378.0 | 359.0 | 0.03 | 0.00068 |
| 4,096 | 344000.0 | **5940.0** | 57.9 | 1280.0 | 3210.0 | 1400.0 | 0.018 | 0.00023 |

`Matrix{Float64x2}`

| N | Standard (ms) | OzakiScheme.jl (ms) | Ratio | Decompose (ms) | GEMM (ms) | Reconstruct (ms) | err, standard | err, OzakiScheme.jl |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 64 | **0.266** | 0.634 | 0.419 | 0.307 | 0.0341 | 0.28 | 0.52 | 0.051 |
| 128 | **2.13** | 2.29 | 0.93 | 1.05 | 0.116 | 1.07 | 0.66 | 0.041 |
| 256 | 16.9 | **9.78** | 1.73 | 4.08 | 0.931 | 4.37 | 0.98 | 0.036 |
| 288 | 24.1 | **11.9** | 2.02 | 5.14 | 1.21 | 5.28 | 0.8 | 0.035 |
| 512 | 135.0 | **42.6** | 3.18 | 16.2 | 7.85 | 17.7 | 0.74 | 0.032 |
| 1,024 | 1080.0 | **198.0** | 5.47 | 64.7 | 53.3 | 73.7 | 0.89 | 0.021 |
| 2,048 | 8670.0 | **998.0** | 8.69 | 267.0 | 410.0 | 295.0 | 0.92 | 0.016 |
| 4,096 | 69400.0 | **5770.0** | 12.0 | 1100.0 | 3340.0 | 1180.0 | 1.8 | 0.011 |

`Matrix{Float64x3}`

| N | Standard (ms) | OzakiScheme.jl (ms) | Ratio | Decompose (ms) | GEMM (ms) | Reconstruct (ms) | err, standard | err, OzakiScheme.jl |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 64 | 3.27 | **0.91** | 3.6 | 0.349 | 0.0462 | 0.499 | 0.13 | 0.008 |
| 128 | 26.6 | **3.48** | 7.64 | 1.21 | 0.161 | 1.91 | 0.16 | 0.009 |
| 256 | 214.0 | **15.2** | 14.1 | 4.88 | 1.42 | 7.78 | 0.16 | 0.0076 |
| 288 | 305.0 | **17.7** | 17.3 | 6.04 | 1.93 | 9.71 | 0.16 | 0.0055 |
| 512 | 1750.0 | **63.0** | 27.7 | 19.1 | 10.6 | 32.4 | 0.19 | 0.013 |
| 1,024 | 13800.0 | **285.0** | 48.5 | 74.5 | 71.0 | 134.0 | 0.17 | 0.0051 |
| 2,048 | 111000.0 | **1500.0** | 73.9 | 311.0 | 571.0 | 571.0 | 0.2 | 0.0038 |
| 4,096 | 900000.0 | **8490.0** | 106.0 | 1280.0 | 4580.0 | 2270.0 | 0.15 | 0.0025 |

`Matrix{Float64x4}`

| N | Standard (ms) | OzakiScheme.jl (ms) | Ratio | Decompose (ms) | GEMM (ms) | Reconstruct (ms) | err, standard | err, OzakiScheme.jl |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 64 | 5.08 | **1.25** | 4.06 | 0.507 | 0.0597 | 0.649 | 0.022 | 0.0022 |
| 128 | 40.7 | **4.72** | 8.64 | 1.77 | 0.207 | 2.59 | 0.021 | 0.0024 |
| 256 | 322.0 | **19.7** | 16.4 | 7.08 | 2.02 | 10.3 | 0.034 | 0.0031 |
| 288 | 459.0 | **24.5** | 18.7 | 8.95 | 2.41 | 13.0 | 0.028 | 0.0014 |
| 512 | 2610.0 | **84.5** | 30.9 | 27.4 | 13.6 | 42.1 | 0.054 | 0.002 |
| 1,024 | 20900.0 | **373.0** | 56.0 | 109.0 | 106.0 | 169.0 | 0.037 | 0.00092 |
| 2,048 | 167000.0 | **1940.0** | 86.2 | 473.0 | 733.0 | 676.0 | 0.02 | 0.00081 |
| 4,096 | 1.44e6 | **11000.0** | 131.0 | 1860.0 | 7280.0 | 2760.0 | 0.02 | 0.00042 |

### Around `min_size`

A second run of the same benchmark for `Matrix{Float32x2}`, the last type to gain, between N = 224 and 384.

- Machine: Apple M6, 12 CPU threads, macOS 27.2, load average 1.51, 2.1, 2.17 before the run

| N | Standard (ms) | OzakiScheme.jl, OpenBLAS (ms) | Ratio | OzakiScheme.jl, AppleAccelerate.jl (ms) | Ratio |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 224 | 5.66 | 6.84 | 0.827 | **4.78** | 1.18 |
| 256 | 8.42 | 9.12 | 0.923 | **6.5** | 1.29 |
| 288 | 12.0 | 11.3 | 1.06 | **7.99** | 1.5 |
| 320 | 16.5 | 14.4 | 1.15 | **10.0** | 1.64 |
| 352 | 21.9 | 17.5 | 1.25 | **12.1** | 1.81 |
| 384 | 28.5 | 20.8 | 1.37 | **14.9** | 1.92 |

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
