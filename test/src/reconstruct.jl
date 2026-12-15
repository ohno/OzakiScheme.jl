using OzakiScheme
using Test

using MultiFloats: MultiFloats, Float64x2, MultiFloat
using OzakiScheme: MODULI, Moduli, axpby, crt!, limbs, multifloat, radix
using OzakiScheme: reconstruct!, separate
using StableRNGs: StableRNG

@isdefined(phi_matrix) || include(joinpath(@__DIR__, "..", "matrices.jl"))
@isdefined(exact) || include(joinpath(@__DIR__, "..", "reference.jl"))

@testset "crt!, s = $s" for s in (1, 2, 7, 9, 11, 12, 17, 22, 32)
    rng = StableRNG(s)
    moduli = MODULI[s]
    m = BigInt.(moduli.m)
    M = prod(m)
    Z, r = fill(NaN, length(moduli.mu)), fill(NaN, s)
    # |X| <= 2^(2k) <= M / 3 by the choice of k; the limits and random X.
    limit = big(2)^(2 * moduli.k)
    X = [0, 1, -1, limit, -limit, limit - 1, 1 - limit]
    append!(X, rand(rng, -limit:limit, 500))
    for x in X
        # Residues as GEMM returns them: any representative of x mod m_t
        # up to the limit of symmod, 2^53 - 2 m_t.
        for t in 1:s
            j = rand(rng, (0, 0, 1, -1, (2^53 - 3 * m[t]) ÷ m[t]))
            r[t] = rem(x, m[t], RoundNearest) + j * m[t]
        end
        @test crt!(Z, r, moduli) === Z
        # Exactness: the reconstructed integer equals x.
        @test integer(Z) == x
        @test all(abs.(Z[1:(end - 1)]) .<= radix / 2)
    end
end

# The digits of some integers below radix^l, random and with the patterns
# that strain normalization: digits at the limits, gaps, one digit.
function digit_patterns(rng, l)
    Z = Vector{Float64}[]
    for n in 1:l, _ in 1:20
        z = Float64.(rand(rng, (-2^23):(2^23), n))
        push!(Z, z, [z[1:(n - 1)]; 1.0], [fill(-2.0^23, n - 1); 1.0])
        push!(Z, [zeros(n - 1); z[n]], [z[1]; zeros(n - 1)])
        n > 1 && push!(Z, [z[1]; zeros(n - 2); 3.0])
    end
    return [[z; zeros(l - length(z))] for z in Z]
end

@testset "multifloat, $T" for T in TYPES
    rng = StableRNG(5)
    l = length(Moduli(T).mu)
    worst = 0.0
    for Z in digit_patterns(rng, l), g in (0, 1, -7, 30)
        # Scaled to about 2^g, within the range of Float32.
        g -= 24 * something(findlast(!iszero, Z), 0)
        x = multifloat(T, Z, g)
        @test x isa T && MultiFloats.isnormalized(x)
        X = shifted(integer(Z), g)
        worst = max(worst, err([x], [X], [abs(X)]))
    end
    # In units of eps(T) |x|. The N + 2 leading terms are normalized and
    # the limbs below the N-th are dropped: at most half a unit in the
    # last place of the N-th limb, 2^-N. Measured (Julia 1.13.4): 0.113,
    # 0.030, and 0.0067 for N = 2, 3, and 4.
    @test worst <= 2.0^-length(limbs(zero(T)))
    @test multifloat(T, zeros(l), 5) === zero(T)
    # Integers that fit T are reconstructed exactly.
    for x in (1, -1, 12345, 2^24, 2^24 + 1, -2^40 - 1)
        Z = Float64[digits(abs(x); base = 2^24, pad = l)...] .* sign(x)
        @test multifloat(T, Z, -3) == T(Float64(x)) / 8
    end
end

# 2^g X for an integer X, as MultiFloats.jl rounds the exact value to T:
# limb by limb, each to nearest. 1024 bits hold every X here exactly.
rounded(::Type{T}, X, g) where {T} =
    T(ldexp(BigFloat(X; precision = 1024), g))

# x is y, or both are 0 where y is -0.0.
same(x, y) = x === y || iszero(x) && iszero(y) && signbit(y)

# The ends of the exponent range, where a limb overflows or falls below
# floatmin although the result is representable: the result is that of
# MultiFloats.jl.
@testset "multifloat, largest and smallest values, $T" for T in TYPES
    F = typeof(first(limbs(zero(T))))
    N = length(limbs(zero(T)))
    p, top = precision(F), exponent(floatmax(F)) + 1
    bottom = exponent(floatmin(F)) - p + 1
    moduli = Moduli(T)
    l = length(moduli.mu)
    digits(Z...) = [Z...; zeros(l - length(Z))]
    residues(X) = Float64[rem(X, m, RoundNearest) for m in BigInt.(moduli.m)]
    digits_of(X) = crt!(zeros(l), residues(X), moduli)
    # The largest number of T: each limb is the largest one below the tie
    # with the limb above it, and the integer has N + 1 limbs, each
    # exactly at its tie.
    Xmax = sum(i -> (big(2)^p - 1) << ((N - i) * (p + 1)), 1:N)
    gmax = top - (N - 1) * (p + 1) - p
    # (digits, g, whether the result is finite).
    cases = [
        # floatmax(F) = (2^p - 1) 2^(top - p), with digits as crt! leaves
        # them: the leading term alone is 2^top. One more bit does not
        # fit.
        (F === Float32 ? digits(-1, 1) : digits(-1, 0, 32), top - p, true),
        (F === Float32 ? digits(1, -1) : digits(1, 0, -32), top - p, true),
        (digits(0, 0, 0, 1), top - 3 * 24, false),
        # Subnormal numbers are exact, and below them the result is 0.
        (digits(3), bottom, true),
        (digits(0, 5), bottom - 24, true),
        (digits(1), bottom - 2, true),
        # (2^60 + 1) 2^g with the 1 far below the smallest subnormal
        # number.
        (digits(1, 0, 2^12), bottom + p - 80, true),
    ]
    # Between two subnormal numbers the result is rounded once: the limbs
    # below the leading one decide what would be a tie for it alone. In
    # units of the smallest subnormal number: +-1/2 and +-3/2, which are
    # ties, and 2^-61 above and below them.
    for low in (-1, 0, 1), half in (-3, -1, 1, 3)
        push!(cases, (digits(low, 0, half * 2^12), bottom - 61, true))
    end
    for sign in (1, -1)
        X = sign .* [
            # Half a unit in the last place above floatmax(F) is a tie,
            # which rounds to 2^top: the result is infinite.
            big(2)^(p + 1) - 1,
            # Just below the tie it is finite, with the limbs (floatmax,
            # prevfloat(ulp / 2), ...), although the leading limb of the
            # integer is rounded up to a power of 2.
            big(2)^(2p + 1) - big(2)^p - 1,
            big(2)^(2p + 3) - big(2)^(p + 2) - 3,
            # The largest number of T, and half a unit in its last place
            # more, a tie again.
            Xmax, 2 * Xmax + 1,
        ]
        g = [top - p - 1, top - 2p - 1, top - 2p - 3, gmax, gmax - 1]
        finite = [false, true, true, true, false]
        Z = digits_of.(X)
        @test integer.(Z) == X
        append!(cases, zip(Z, g, finite))
    end
    for (Z, g, finite) in cases
        x = multifloat(T, Z, g)
        @test same(x, rounded(T, integer(Z), g))
        @test isfinite(x) == finite
        finite && @test MultiFloats.isnormalized(x)
    end
end

# 2^top minus the ties of K limbs and a few bits below them: within one
# unit in the last place of a limb of the largest numbers of T.
function next_to_overflow(rng, L, p)
    K = rand(rng, 0:(L ÷ (p + 1)))
    low = L - K * (p + 1)
    ties = sum(k -> big(2)^(L - k * (p + 1)), 1:K; init = big(0))
    bits = big(rand(rng, 0:(2^52))) << rand(rng, 0:max(low - 52, 0))
    below = rand(rng, (0, 1, big(2)^rand(rng, 0:low), bits % big(2)^low))
    return big(2)^L - ties - rand(rng, (-1, 1)) * below
end

# Next to the overflow the result is that of MultiFloats.jl as well,
# finite or infinite.
@testset "multifloat, next to the overflow, $T" for T in TYPES
    F = typeof(first(limbs(zero(T))))
    N = length(limbs(zero(T)))
    p, top = precision(F), exponent(floatmax(F)) + 1
    moduli = Moduli(T)
    Z = zeros(length(moduli.mu))
    residues(X) = Float64[rem(X, m, RoundNearest) for m in BigInt.(moduli.m)]
    # The integers have the bits of N + 1 terms, and one more.
    L = (N + 1) * (F === Float32 ? 24 : 48)
    rng = StableRNG(6)
    finite = 0
    for _ in 1:1500, sign in (1, -1)
        X = sign * next_to_overflow(rng, L, p)
        x = multifloat(T, crt!(Z, residues(X), moduli), top - L)
        @test same(x, rounded(T, X, top - L))
        finite += isfinite(x)
    end
    # Measured: 487 to 692 finite results of 3000.
    @test 400 < finite < 2600
end

# alpha = a * 2^p: a float is separated, with 1 <= |a| < 2, and other
# numbers are not.
@testset "separate" begin
    @test separate(0.75) === (1.5, -1)
    @test separate(-6.0f0) === (-1.5f0, 2)
    @test separate(nextfloat(0.0)) === (1.0, -1074)
    @test separate(floatmax(Float64)) === (prevfloat(2.0), 1023)
    @test separate(Float64x2(-6)) === (Float64x2(-1.5), 2)
    @test separate(big(0.375)) == (1.5, -2)
    @test separate(true) === (true, 0) && separate(3) === (3, 0)
    @test separate(1 // 3) === (1 // 3, 0)
    @test separate(0.0) === (0.0, 0) && separate(-Inf) === (-Inf, 0)
    @test isequal(separate(NaN), (NaN, 0))
end

@testset "axpby" begin
    T = Float64x2
    x, c = T(3) / 7, T(5) / 9
    @test axpby(T, limbs(x), 0, true, c, false) === x
    @test axpby(T, limbs(x), 0, 2, c, false) === x * 2
    @test axpby(T, limbs(x), 0, 2, c, -3) === x * 2 + c * -3
    @test axpby(T, limbs(x), -3, 1.5, c, -3) === x * 1.5 / 8 + c * -3
    # As in LinearAlgebra.mul!, beta = 0 ignores C, even a NaN.
    @test axpby(T, limbs(x), 0, true, T(NaN), false) === x
    @test isnan(axpby(T, limbs(x), 0, true, T(NaN), 1))
    # alpha = true keeps limbs below the N-th for the scaling; another a
    # multiplies the N leading ones.
    y = (limbs(x)..., 0x1p-120, 0.0)
    @test axpby(T, y, 0, true, c, false) === x
    @test axpby(T, y, 0, 3, c, false) === x * 3
    # x * a is scaled after the product, with one rounding, also at the
    # ends of the exponent range.
    for g in (1023, -1060)
        @test axpby(T, limbs(x), g, 1.5, c, false) ===
            T(ldexp(big(x * 1.5), g))
    end
    @test isfinite(axpby(T, limbs(x), 1023, 1.5, c, false))
    @test issubnormal(axpby(T, limbs(x), -1060, 1.5, c, false))
end
