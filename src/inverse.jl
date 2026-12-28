# SPDX-License-Identifier: AGPL-3.0-or-later
# Minimum-norm-type inverse kernels (MNE, dSPM, sLORETA, eLORETA, dipole scan) and
# localization metrics.

"Inverse methods accepted by [`inverse_kernel`](@ref)."
const INVERSE_METHODS = (:MNE, :dSPM, :sLORETA, :eLORETA, :dipole_scan)

"""
    whitener(C; rtol=1e-10) -> Matrix{Float64}

Whitening matrix W (r × n) for the noise covariance `C` (n × n): W = Λ^(-1/2) U' over the
eigenvalues above `rtol` times the largest, so that W C W' = I(r). Eigenvalues at or below that
level (the null space of an average reference or a bipolar montage) are dropped, not inverted.
"""
function whitener(C::AbstractMatrix{<:Real}; rtol::Real=1e-10)
    n = size(C, 1)
    size(C, 2) == n || throw(ArgumentError("the noise covariance must be square"))
    all(isfinite, C) || throw(ArgumentError("the noise covariance must be finite"))
    norm(C - C') <= sqrt(eps()) * norm(C) || throw(ArgumentError("the noise covariance must be symmetric"))
    F = eigen(Symmetric(Matrix{Float64}(C)))
    λmax = maximum(F.values)
    λmax > 0 || throw(ArgumentError("the noise covariance has no positive eigenvalue"))
    keep = F.values .> rtol * λmax
    return permutedims(F.vectors[:, keep] ./ sqrt.(F.values[keep])')
end

"""
    depth_prior(G; exponent=0.8, limit=10.0) -> Vector{Float64}

Depth-weighting source variances w_k = min(d_max / (limit² d_k), 1)^exponent, with d_k the squared
norm of column k of `G`. Deep sources (small d_k) are capped at 1; the largest ratio between two
weights is limit^(2·exponent).
"""
function depth_prior(G::AbstractMatrix{<:Real}; exponent::Real=0.8, limit::Real=10.0)
    0 <= exponent <= 1 || throw(ArgumentError("exponent must lie in [0, 1]"))
    isfinite(limit) && limit >= 1 || throw(ArgumentError("limit must be finite and at least 1"))
    all(isfinite, G) || throw(ArgumentError("the lead field must be finite"))
    d = vec(sum(abs2, G; dims=1))
    dmax = maximum(d)
    dmax > 0 || throw(ArgumentError("the lead field is zero"))
    return [min(dmax / (limit^2 * dk), 1.0)^exponent for dk in d]
end

"""
    eloreta_weights(Gw, lambda2; maxiter=1000, tol=1e-10) -> Vector{Float64}

eLORETA weights for the whitened lead field `Gw` (r × ns), by fixed-point iteration from
w = fill(Σ g² / r): with M = Gw diag(1/w) Gw' + λ² I and s_j = sqrt(g_j' M⁻¹ g_j), the update is
w ← s · (Σ_j g_j² / s_j) / r, which keeps trace(Gw diag(1/w) Gw') = r. Stops when the largest
relative change is below `tol`; throws an error after `maxiter` iterations.
"""
function eloreta_weights(Gw::AbstractMatrix{<:Real}, lambda2::Real; maxiter::Integer=1000, tol::Real=1e-10)
    isfinite(lambda2) && lambda2 >= 0 || throw(ArgumentError("lambda2 must be finite and non-negative"))
    r, ns = size(Gw)
    g2 = vec(sum(abs2, Gw; dims=1))
    all(>(0), g2) || throw(ArgumentError("every source needs a non-zero lead field"))
    w = fill(sum(g2) / r, ns)
    for _ in 1:maxiter
        M = Symmetric((Gw ./ w') * Gw' + lambda2 * I)
        s = sqrt.(vec(sum(Gw .* (cholesky(M) \ Gw); dims=1)))
        wnew = s .* (sum(g2 ./ s) / r)
        maximum(abs.(wnew .- w) ./ wnew) < tol && return wnew
        w = wnew
    end
    error("eLORETA weights did not converge in $maxiter iterations")
end

"""
    inverse_kernel(G, C; method=:dSPM, lambda2=1/9, depth=0.8, limit=10.0, maxiter=1000, tol=1e-10)

Inverse operator K (ns × n) for the lead field `G` (n × ns) and noise covariance `C` (n × n), so
that source estimates are K * y. With W = `whitener(C)` and Gw = W G (r rows):

- `:MNE`: K = R Gw' (Gw R Gw' + λ² I)⁻¹ W, with R the depth prior (`depth = 0` turns it off) and R
  scaled so that trace(Gw R Gw') = r;
- `:dSPM`: MNE rows divided by their noise standard deviation;
- `:sLORETA`: MNE without depth prior, rows divided by sqrt(diag(K (Gw Gw' + λ² I) K'));
- `:eLORETA`: R = 1 ./ [`eloreta_weights`](@ref);
- `:dipole_scan`: K = (Gw ./ ‖g_k‖)' W, the normalized fit of one dipole at each source.
"""
function inverse_kernel(G::AbstractMatrix{<:Real}, C::AbstractMatrix{<:Real}; method::Symbol=:dSPM,
                        lambda2::Real=1 / 9, depth::Real=0.8, limit::Real=10.0,
                        maxiter::Integer=1000, tol::Real=1e-10)
    method in INVERSE_METHODS ||
        throw(ArgumentError("unknown inverse method $method; expected one of $(join(INVERSE_METHODS, ", "))"))
    n = size(G, 1)
    size(C) == (n, n) || throw(ArgumentError("the noise covariance must be $n × $n"))
    all(isfinite, G) || throw(ArgumentError("the lead field must be finite"))
    isfinite(lambda2) && lambda2 >= 0 || throw(ArgumentError("lambda2 must be finite and non-negative"))
    W = whitener(C)
    Gw = W * G
    r = size(Gw, 1)
    g2 = vec(sum(abs2, Gw; dims=1))
    all(>(0), g2) || throw(ArgumentError("every source needs a non-zero whitened lead field"))
    method == :dipole_scan && return permutedims(Gw ./ sqrt.(g2)') * W
    R = method == :eLORETA ? 1 ./ eloreta_weights(Gw, lambda2; maxiter, tol) :
        (method == :sLORETA || depth == 0) ? ones(size(Gw, 2)) : depth_prior(Gw; exponent=depth, limit)
    R .*= r / sum(abs2.(Gw) * R)
    GR = Gw .* R'
    M = Symmetric(GR * Gw' + lambda2 * I)
    Kw = permutedims(cholesky(M) \ GR)
    if method == :dSPM
        Kw ./= sqrt.(vec(sum(abs2, Kw; dims=2)))
    elseif method == :sLORETA
        Kw ./= sqrt.(vec(sum((Kw * M) .* Kw; dims=2)))
    end
    return Kw * W
end

"""
    distance_to(pos, truth::AbstractVector) -> Vector{Float64}
    distance_to(pos, truth::AbstractMatrix) -> Vector{Float64}

Distance from each row of `pos` to the point `truth`, or to the nearest row of `truth` (threaded
over the rows of `pos`).
"""
function distance_to(pos::AbstractMatrix{<:Real}, truth::AbstractVector{<:Real})
    size(pos, 2) == 3 && length(truth) == 3 || throw(ArgumentError("positions must have 3 coordinates"))
    tx, ty, tz = truth
    return [sqrt((pos[i, 1] - tx)^2 + (pos[i, 2] - ty)^2 + (pos[i, 3] - tz)^2) for i in axes(pos, 1)]
end

function distance_to(pos::AbstractMatrix{<:Real}, truth::AbstractMatrix{<:Real})
    size(pos, 2) == 3 && size(truth, 2) == 3 || throw(ArgumentError("positions must have 3 coordinates"))
    size(truth, 1) >= 1 || throw(ArgumentError("the target set is empty"))
    T = Matrix{Float64}(permutedims(truth))
    d = Vector{Float64}(undef, size(pos, 1))
    Threads.@threads for i in 1:size(pos, 1)
        px, py, pz = Float64(pos[i, 1]), Float64(pos[i, 2]), Float64(pos[i, 3])
        best = Inf
        @inbounds for k in axes(T, 2)
            dd = (T[1, k] - px)^2 + (T[2, k] - py)^2 + (T[3, k] - pz)^2
            dd < best && (best = dd)
        end
        d[i] = sqrt(best)
    end
    return d
end

function _check_values(values, n)
    length(values) == n || throw(ArgumentError("values and distances differ in length"))
    all(isfinite, values) || throw(ArgumentError("values must be finite"))
    any(!iszero, values) || throw(ArgumentError("all values are zero"))
    return nothing
end

"""
    localization_error(pos, values, truth)
    localization_error(values, d)

Distance from the peak of `values` (largest magnitude) to `truth`, a point or a set of points;
or `d[peak]` for precomputed distances `d`.
"""
function localization_error(values::AbstractVector{<:Real}, d::AbstractVector{<:Real})
    _check_values(values, length(d))
    return d[argmax(abs.(values))]
end

function localization_error(pos::AbstractMatrix{<:Real}, values::AbstractVector{<:Real}, truth::AbstractVecOrMat{<:Real})
    _check_values(values, size(pos, 1))
    k = argmax(abs.(values))
    return distance_to(pos[k:k, :], truth)[1]
end

"""
    spatial_dispersion(pos, values, truth)
    spatial_dispersion(values, d)

Spread of `values` around `truth`: sqrt(Σ d² v² / Σ v²), with d the distance of each source to
the truth. Throws an `ArgumentError` if all values are zero.
"""
function spatial_dispersion(values::AbstractVector{<:Real}, d::AbstractVector{<:Real})
    _check_values(values, length(d))
    return sqrt(sum(d .^ 2 .* values .^ 2) / sum(values .^ 2))
end

spatial_dispersion(pos::AbstractMatrix{<:Real}, values::AbstractVector{<:Real}, truth::AbstractVecOrMat{<:Real}) =
    spatial_dispersion(values, distance_to(pos, truth))
