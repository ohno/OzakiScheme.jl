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

# Line 11: x = 2^g X in N limbs. The N + 2 leading terms hold
# width(T) * (N + 1) bits below the leading one, more than the N limbs.
# They are normalized as integers times powers of the radix, which is
# exact, and the N leading limbs are scaled afterwards: where a limb
# overflows or falls below floatmin(T), the sum is normalized again.
function multifloat(::Type{MultiFloat{T, N}}, Z, g) where {T, N}
    j = leading(T, Z)
    x = renormalize(
        ntuple(Val(N + 2)) do i
            return i > j ? zero(T) :
                T(scale(term(T, Z, j - i + 1), -width(T) * (i - 1)))
        end
    )
    g += width(T) * (j - 1)
    y = ntuple(i -> T(scale(Float64(x[i]), g)), Val(N))
    exact = all(ntuple(i -> normal(x[i], y[i]), Val(N)))
    return MultiFloat{T, N}(exact ? y : renormalize(y))
end

# C = A B alpha + C beta, as LinearAlgebra.mul! defines it.
axpby(x, alpha, c, beta) = iszero(beta) ? x * alpha : x * alpha + c * beta

# Lines 7-11: C = D^-1 X E^-1, with the 5-argument form of mul!.
function reconstruct!(
        C::AbstractMatrix{T}, C_t, d, e, alpha, beta, moduli::Moduli,
    ) where {T}
    Threads.@threads for j in axes(C, 2)
        r = Vector{Float64}(undef, length(moduli.m))
        Z = Vector{Float64}(undef, length(moduli.mu))
        @inbounds for i in axes(C, 1)
            for t in eachindex(r)
                r[t] = C_t[i, j, t]
            end
            x = multifloat(T, crt!(Z, r, moduli), -d[i] - e[j])
            C[i, j] = axpby(x, alpha, C[i, j], beta)
        end
    end
    return C
end
