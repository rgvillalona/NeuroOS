# SPDX-License-Identifier: AGPL-3.0-or-later
# Multi-shell spherical head model (concentric isotropic shells) and its EEG lead field.

"""
    SphereModel(radii, sigmas)

Concentric spherical shells, innermost first: `radii` in metres (positive, strictly increasing)
and `sigmas` in S/m (positive). The outermost sphere is the scalp surface that carries the
electrodes; sources must lie inside the innermost sphere.
"""
struct SphereModel
    radii::Vector{Float64}
    sigmas::Vector{Float64}
    function SphereModel(radii::AbstractVector{<:Real}, sigmas::AbstractVector{<:Real})
        length(radii) == length(sigmas) >= 1 ||
            throw(ArgumentError("radii and sigmas must be non-empty and of equal length"))
        all(r -> isfinite(r) && r > 0, radii) && all(>(0), diff(radii)) ||
            throw(ArgumentError("radii must be positive, finite and strictly increasing"))
        all(s -> isfinite(s) && s > 0, sigmas) ||
            throw(ArgumentError("conductivities must be positive and finite"))
        return new(Float64.(radii), Float64.(sigmas))
    end
end

"""
    sphere_coeffs(m::SphereModel, nterms) -> Vector{Float64}

Shell coefficients f_1 ... f_nterms: the n-th term of the scalp potential relative to a
homogeneous sphere with the outer conductivity (all ones for one shell or equal conductivities).
This is the transfer-matrix form of MNE's `_fwd_eeg_get_multi_sphere_model_coeffs`:

    f_n = n (2n+1)^(L-1) / (n M22 + (n+1) M21),    M = A_1 A_2 ... A_(L-1),
    A_k = [ n + (n+1) c_k          (n+1) (c_k - 1) / ρ_k
            n (c_k - 1) ρ_k        (n+1) + n c_k         ],

with c_k = σ_k / σ_(k+1) and ρ_k = (r_k / R)^(2n+1). Only the second row of M is needed. It is
carried from the left as e_2' A_1 A_2 ..., with its first entry divided by ρ_k, so that only the
ratios ρ_(k-1) / ρ_k ≤ 1 appear: small inner shells at high n then underflow to zero instead of
producing Inf * 0.
"""
function sphere_coeffs(m::SphereModel, nterms::Integer)
    nterms >= 0 || throw(ArgumentError("nterms must be non-negative"))
    L = length(m.radii)
    f = ones(nterms)
    L == 1 && return f
    c = [m.sigmas[k] / m.sigmas[k+1] for k in 1:L-1]
    rel = m.radii[1:L-1] ./ m.radii[end]
    for n in 1:nterms
        n1 = n + 1.0
        e = 2n + 1
        w, v = 0.0, 1.0                  # second row of the partial product: [w * ρ_k, v]
        for k in 1:L-1
            t = k == 1 ? 0.0 : (rel[k-1] / rel[k])^e
            c2 = c[k] - 1
            w, v = w * t * (n + n1 * c[k]) + v * n * c2,
                   w * t * n1 * c2 + v * (n1 + n * c[k])
        end
        f[n] = n * (2n + 1.0)^(L - 1) / (n * v + n1 * w * rel[L-1]^e)
    end
    return f
end

const NTERMS_MAX = 400       # cap on the series length
const TERM_TOL = 1e-17       # the series stops once b^(n-1) falls below this

function _nterms_auto(b::Float64)
    nt, bn = 1, b
    while nt < NTERMS_MAX && bn >= TERM_TOL
        nt += 1
        bn *= b
    end
    return nt
end

"""
    leadfield_sphere(m::SphereModel, E, S, N; nterms=nothing) -> Matrix{Float64}

EEG lead field of a multi-shell sphere, `size(E, 1)` × `size(S, 1)`. Rows of `E` are electrode
positions and rows of `S` source positions, in metres from the sphere centre; rows of `N` are the
dipole moments, so unit normals give V per A·m. Each electrode is taken on the outer sphere along
its own direction. Every source must lie inside the innermost sphere.

    V = 1/(4π σ_L R²) Σ_n (2n+1)/n b^(n-1) f_n [n q_r P_n(x) + (q·r̂ - x q_r) P_n'(x)]

with R and σ_L the outer radius and conductivity, b = |s|/R, x = r̂·ŝ, q_r = q·ŝ and f_n from
[`sphere_coeffs`](@ref). P_n comes from the three-term recursion and P_n' from
P'_(n+1) = P'_(n-1) + (2n+1) P_n, both finite at x = ±1. With `nterms = nothing` each source
sums while b^(n-1) ≥ 1e-17, at most 400 terms; an integer `nterms` fixes the count. Sources are
split across threads and each column is written by one thread, so the result does not depend on
the thread count.
"""
function leadfield_sphere(m::SphereModel, E::AbstractMatrix{<:Real}, S::AbstractMatrix{<:Real},
                          N::AbstractMatrix{<:Real}; nterms::Union{Nothing,Integer}=nothing)
    size(E, 2) == 3 && size(S, 2) == 3 || throw(ArgumentError("E and S must have 3 columns"))
    size(N) == size(S) || throw(ArgumentError("N must have the same size as S"))
    all(isfinite, E) && all(isfinite, S) && all(isfinite, N) ||
        throw(ArgumentError("positions and moments must be finite"))
    nterms === nothing || nterms >= 1 || throw(ArgumentError("nterms must be positive"))
    R, r1 = m.radii[end], m.radii[1]
    ne, ns = size(E, 1), size(S, 1)
    rhat = Matrix{Float64}(undef, 3, ne)
    for i in 1:ne
        len = sqrt(E[i, 1]^2 + E[i, 2]^2 + E[i, 3]^2)
        len > 0 || throw(ArgumentError("electrode $i is at the sphere centre"))
        for d in 1:3
            rhat[d, i] = E[i, d] / len
        end
    end
    for j in 1:ns
        sqrt(S[j, 1]^2 + S[j, 2]^2 + S[j, 3]^2) < r1 ||
            throw(ArgumentError("source $j lies outside the innermost sphere (radius $r1 m)"))
    end
    auto = nterms === nothing
    nmax = auto ? NTERMS_MAX : Int(nterms)
    f = sphere_coeffs(m, nmax)
    a = [(2n + 1) / n * f[n] for n in 1:nmax]      # series weight of term n
    α = [(2n + 1) / (n + 1) for n in 1:nmax]       # P_(n+1) = α_n x P_n - β_n P_(n-1)
    β = [n / (n + 1) for n in 1:nmax]
    scale = 1 / (4pi * m.sigmas[end] * R^2)
    G = Matrix{Float64}(undef, ne, ns)
    Threads.@threads for j in 1:ns
        sx, sy, sz = Float64(S[j, 1]), Float64(S[j, 2]), Float64(S[j, 3])
        qx, qy, qz = Float64(N[j, 1]), Float64(N[j, 2]), Float64(N[j, 3])
        sn = sqrt(sx^2 + sy^2 + sz^2)
        b = sn / R
        ux, uy, uz = sn > 0 ? (sx / sn, sy / sn, sz / sn) : (0.0, 0.0, 0.0)
        qr = qx * ux + qy * uy + qz * uz
        nt = auto ? _nterms_auto(b) : nmax
        for i in 1:ne
            ex, ey, ez = rhat[1, i], rhat[2, i], rhat[3, i]
            x = clamp(ex * ux + ey * uy + ez * uz, -1.0, 1.0)
            t = qx * ex + qy * ey + qz * ez - x * qr
            Pm, P, dPm, dP = 1.0, x, 0.0, 1.0       # P_(n-1), P_n, P'_(n-1), P'_n at n = 1
            bn, acc = 1.0, 0.0
            @inbounds for n in 1:nt
                acc += a[n] * bn * (n * qr * P + t * dP)
                Pm, P, dPm, dP = P, α[n] * x * P - β[n] * Pm, dP, dPm + (2n + 1) * P
                bn *= b
            end
            G[i, j] = scale * acc
        end
    end
    return G
end
