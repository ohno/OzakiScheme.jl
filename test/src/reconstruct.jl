using OzakiScheme
using Test

using MultiFloats: MultiFloats, Float64x2, MultiFloat
using OzakiScheme: MODULI, Moduli, axpby, crt!, limbs, multifloat, radix
using OzakiScheme: reconstruct!, scaled, separate, symmod
using StableRNGs: StableRNG

include(joinpath(@__DIR__, "..", "matrices.jl"))
include(joinpath(@__DIR__, "..", "reference.jl"))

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
            r[t] = symmod(x, m[t]) + j * m[t]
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
        X = big(integer(Z)) * big(2.0)^g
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

# The ends of the exponent range: a limb that overflows or falls below
# floatmin although the result is representable.
@testset "multifloat, largest and smallest values, $T" for T in TYPES
    F = typeof(first(limbs(zero(T))))
    p, top = precision(F), exponent(floatmax(F)) + 1
    l = length(Moduli(T).mu)
    digits(Z...) = [Z...; zeros(l - length(Z))]
    # floatmax(F) = (2^p - 1) 2^(top - p), with digits as crt! leaves
    # them: the leading term alone is 2^top.
    Z = F === Float32 ? digits(-1, 1) : digits(-1, 0, 32)
    @test integer(Z) == big(2)^p - 1
    @test multifloat(T, Z, top - p) === T(floatmax(F))
    @test multifloat(T, -Z, top - p) === T(-floatmax(F))
    # One more bit does not fit: the limbs are all infinite, as
    # MultiFloats.renormalize leaves them.
    x = multifloat(T, digits(0, 0, 0, 1), top - 3 * 24)
    @test all(==(F(Inf)), limbs(x))
    # Half a unit in the last place above floatmax(F) is a tie, which
    # rounds to 2^top: the result is infinite. Just below the tie it is
    # finite, with the limbs (floatmax, prevfloat(ulp / 2), ...), although
    # the leading limb of the integer is rounded up to a power of 2.
    moduli = Moduli(T)
    residues(X) = Float64[symmod(X, BigInt(m)) for m in moduli.m]
    digits_of(X) = crt!(zeros(l), residues(X), moduli)
    N = length(limbs(zero(T)))
    low = prevfloat(F(2)^(top - p - 1))
    want(third) = ntuple(i -> (floatmax(F), low, third, zero(F))[i], N)
    # The largest number of T: each limb is the largest one below the tie
    # with the limb above it, and the integer has N + 1 limbs, each
    # exactly at its tie.
    largest = ntuple(i -> prevfloat(F(2)^(top - (i - 1) * (p + 1))), N)
    Xmax = sum(i -> (big(2)^p - 1) << ((N - i) * (p + 1)), 1:N)
    gmax = top - (N - 1) * (p + 1) - p
    @test first(largest) == floatmax(F)
    for sign in (1, -1)
        x = multifloat(T, digits_of(sign * (big(2)^(p + 1) - 1)), top - p - 1)
        @test all(==(F(sign * Inf)), limbs(x))
        X = sign * (big(2)^(2p + 1) - big(2)^p - 1)
        x = multifloat(T, digits_of(X), top - 2p - 1)
        @test limbs(x) == sign .* want(zero(F))
        @test isfinite(x) && MultiFloats.isnormalized(x)
        X = sign * (big(2)^(2p + 3) - big(2)^(p + 2) - 3)
        x = multifloat(T, digits_of(X), top - 2p - 3)
        @test limbs(x) == sign .* want(F(2)^(top - 2p - 3))
        @test isfinite(x) && MultiFloats.isnormalized(x)
        x = multifloat(T, digits_of(sign * Xmax), gmax)
        @test limbs(x) == sign .* largest
        @test isfinite(x) && MultiFloats.isnormalized(x)
        # Half a unit in its last place more is a tie again.
        x = multifloat(T, digits_of(sign * (2 * Xmax + 1)), gmax - 1)
        @test all(==(F(sign * Inf)), limbs(x))
    end
    # Subnormal numbers are exact, and below them the result is 0.
    bottom = exponent(floatmin(F)) - p + 1
    @test multifloat(T, digits(3), bottom) === T(3 * nextfloat(zero(F)))
    @test multifloat(T, digits(0, 5), bottom - 24) === T(5 * nextfloat(zero(F)))
    @test multifloat(T, digits(1), bottom - 2) === zero(T)
    # (2^60 + 1) 2^g with the 1 far below the smallest subnormal number.
    x = multifloat(T, digits(1, 0, 2^12), bottom + p - 80)
    @test x == T(floatmin(F)) / 2^19 && MultiFloats.isnormalized(x)
    # Between two subnormal numbers the result is rounded once: the limbs
    # below the leading one decide what would be a tie for it alone. In
    # units of the smallest subnormal number u: 1/2 + 2^-61 and 3/2 + 2^-61
    # round up, 1/2 - 2^-61 and 3/2 - 2^-61 down, and ties to even.
    u = T(nextfloat(zero(F)))
    @test multifloat(T, digits(1, 0, 2^12), bottom - 61) === u
    @test multifloat(T, digits(-1, 0, 2^12), bottom - 61) === zero(T)
    @test multifloat(T, digits(1, 0, 3 * 2^12), bottom - 61) === 2 * u
    @test multifloat(T, digits(-1, 0, 3 * 2^12), bottom - 61) === u
    @test multifloat(T, digits(-1, 0, -2^12), bottom - 61) == -u
    @test iszero(multifloat(T, digits(1, 0, -2^12), bottom - 61))
    @test multifloat(T, digits(0, 0, 2^12), bottom - 61) === zero(T)
    @test multifloat(T, digits(0, 0, 3 * 2^12), bottom - 61) === 2 * u
end

# Whether V is the sum of n finite limbs that MultiFloats.renormalize
# keeps. Such a limb is one of the two numbers next to what the limbs
# above it leave, so all of them are tried.
function representable(::Type{F}, V, n, above = ()) where {F}
    n == 0 && return iszero(V) && MultiFloats.renormalize(above) == above
    return any(unique((F(V, RoundDown), F(V, RoundUp)))) do limb
        return isfinite(limb) &&
            representable(F, V - limb, n - 1, (above..., limb))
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

# A result next to the overflow is finite where a normalized number of
# N + 2 limbs is equal to it, and infinite otherwise.
@testset "multifloat, next to the overflow, $T" for T in TYPES
    F = typeof(first(limbs(zero(T))))
    N = length(limbs(zero(T)))
    p, top = precision(F), exponent(floatmax(F)) + 1
    moduli = Moduli(T)
    Z = zeros(length(moduli.mu))
    residues(X) = Float64[symmod(X, BigInt(m)) for m in moduli.m]
    # The integers have the bits of N + 1 terms, and one more.
    L = (N + 1) * (F === Float32 ? 24 : 48)
    rng = StableRNG(6)
    finite, infinite = 0, 0
    setprecision(BigFloat, 2L) do
        for _ in 1:1500, sign in (1, -1)
            X = sign * next_to_overflow(rng, L, p)
            V = big(X) * big(2.0)^(top - L)
            x = multifloat(T, crt!(Z, residues(X), moduli), top - L)
            if representable(F, V, N + 2)
                finite += 1
                # The limbs below the N-th are dropped.
                @test isfinite(x) && MultiFloats.isnormalized(x)
                @test abs(sum(big, limbs(x)) - V) <= eps(abs(last(limbs(x))))
            else
                infinite += 1
                @test all(==(F(sign * Inf)), limbs(x))
            end
        end
    end
    # Measured: 487 to 692 finite results of 3000.
    @test finite > 400 && infinite > 400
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
            scaled(T, limbs(x * 1.5), g)
    end
    @test isfinite(axpby(T, limbs(x), 1023, 1.5, c, false))
    @test issubnormal(axpby(T, limbs(x), -1060, 1.5, c, false))
end
