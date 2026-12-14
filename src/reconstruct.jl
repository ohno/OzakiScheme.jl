using MultiFloats: MultiFloat, renormalize

# Lines 7-10 of Algorithm 1: the digits Z of X = A'B' from its residues
# r[t] = C_t, by the Chinese remainder theorem (9). With |r_t| < 2^21,
# |kappa| <= 16, and digits below 2^24, every sum is below
# (32 * 2^21 + 16) * 2^24 + 2^26 < 2^51, so the digits are exact integers.
function crt!(Z, r, moduli::Moduli)
    (; m, minv, y, omega, mu) = moduli
    kappa = 0.0
    @inbounds for t in eachindex(r)
        # Line 7 and the y_t of (9): r_t = C_t y_t mod m_t, |r_t| < m_t / 2.
        r[t] = symmod(symmod(r[t], m[t], minv[t]) * y[t], m[t], minv[t])
        kappa += r[t] * minv[t]
    end
    # Line 10: X = Y mod M = Y - kappa M for Y = sum(r_t M / m_t). The
    # choice of k keeps |X| / M below 0.34, and the sum of r_t / m_t errs
    # by less than 2^-45, so rounding it finds kappa.
    kappa = round(kappa)
    @inbounds for c in eachindex(Z)
        Z[c] = -kappa * mu[c]
    end
    # Line 9: Y = sum(r_t M / m_t), digit by digit.
    @inbounds for t in eachindex(r)
        @simd for c in eachindex(Z)
            Z[c] = muladd(r[t], omega[c, t], Z[c])
        end
    end
    # Carry, so that |Z[c]| <= radix / 2 below the last digit.
    @inbounds for c in 1:(length(Z) - 1)
        carry = round(Z[c] / radix)
        Z[c] -= carry * radix
        Z[c + 1] += carry
    end
    return Z
end

# Term j of X = sum(term(T, Z, j) * 2^(width(T) * (j - 1))) fits a limb
# of type T: two digits for Float64, one for Float32.
width(::Type{Float64}) = 2w
width(::Type{Float32}) = w
term(::Type{Float64}, Z, j) = @inbounds Z[2j] * radix + Z[2j - 1]
term(::Type{Float32}, Z, j) = @inbounds Z[j]

function leading(::Type{T}, Z) where {T}
    j = length(Z) * w ÷ width(T)
    while j > 1 && iszero(term(T, Z, j))
        j -= 1
    end
    return j
end

# Scaling x by a power of 2 gave y exactly: y is a normal number.
normal(x::T, y::T) where {T} =
    iszero(x) || floatmin(T) <= abs(y) <= floatmax(T)

# X = x * 2^s with x in N limbs, and s. The N + 2 leading terms hold
# width(T) * (N + 1) bits below the leading one, more than the N limbs,
# and they are normalized as integers times powers of the radix, which is
# exact: x stays far from the ends of the exponent range of T.
function leadinglimbs(::Type{MultiFloat{T, N}}, Z) where {T, N}
    j = leading(T, Z)
    x = renormalize(
        ntuple(Val(N + 2)) do i
            return i > j ? zero(T) :
                T(scale(term(T, Z, j - i + 1), -width(T) * (i - 1)))
        end
    )
    return MultiFloat{T, N}(ntuple(i -> x[i], Val(N))), width(T) * (j - 1)
end

# The limbs t of a normalized number, in units of the spacing of the
# subnormal numbers, rounded to an integer once, to nearest: the limbs
# below the first limb with a fraction are smaller than its last place, so
# they decide a tie only, by their sign.
function nearest(t::NTuple{N, Float64}) where {N}
    k = something(findfirst(!isinteger, t), N)
    below = sum(ntuple(i -> i > k ? t[i] : 0.0, Val(N)))
    tie = abs(t[k] - trunc(t[k])) == 0.5 && !iszero(below)
    r = tie ? t[k] + copysign(0.5, below) : round(t[k])
    return ntuple(i -> i < k ? t[i] : i == k ? r : 0.0, Val(N))
end

# x * 2^g. Where a limb overflows, the limbs are normalized again; where
# one falls below floatmin(T), x is rounded to a multiple of 2^u, the
# smallest subnormal number, and that multiple is scaled exactly.
function scaled(x::MultiFloat{T, N}, g) where {T, N}
    a = limbs(x)
    y = ntuple(i -> T(scale(Float64(a[i]), g)), Val(N))
    all(ntuple(i -> normal(a[i], y[i]), Val(N))) && return MultiFloat{T, N}(y)
    any(isinf, y) && return MultiFloat{T, N}(renormalize(y))
    u = exponent(nextfloat(zero(T)))
    t = nearest(ntuple(i -> scale(Float64(a[i]), g - u), Val(N)))
    z = ntuple(i -> T(scale(t[i], u)), Val(N))
    return MultiFloat{T, N}(renormalize(z))
end

# Line 11: 2^g X in N limbs.
function multifloat(::Type{T}, Z, g) where {T}
    x, s = leadinglimbs(T, Z)
    return scaled(x, g + s)
end

# alpha = a * 2^p, with 1 <= |a| < 2 for a float: 2^p joins the scaling
# of line 11, so that x * a neither overflows nor falls below floatmin
# where op(A) op(B) alpha is in the range of T.
separate(alpha::Real) = alpha, 0
function separate(alpha::AbstractFloat)
    isfinite(alpha) && !iszero(alpha) || return alpha, 0
    p = exponent(alpha)
    return ldexp(alpha, -p), p
end

# C = 2^g x a + C beta: A B alpha + C beta as LinearAlgebra.mul! defines
# it, for A B = 2^g x and alpha = a * 2^p with p added to g.
axpby(x::T, g, a, c, beta) where {T} =
    iszero(beta) ? scaled(T(x * a), g) : scaled(T(x * a), g) + c * beta

# Lines 7-11: C = D^-1 X E^-1, with the 5-argument form of mul!.
function reconstruct!(
        C::AbstractMatrix{T}, C_t, d, e, alpha, beta, moduli::Moduli,
    ) where {T}
    a, p = separate(alpha)
    Threads.@threads for j in axes(C, 2)
        r = Vector{Float64}(undef, length(moduli.m))
        Z = Vector{Float64}(undef, length(moduli.mu))
        @inbounds for i in axes(C, 1)
            for t in eachindex(r)
                r[t] = C_t[i, j, t]
            end
            x, s = leadinglimbs(T, crt!(Z, r, moduli))
            C[i, j] = axpby(x, s + p - d[i] - e[j], a, C[i, j], beta)
        end
    end
    return C
end
