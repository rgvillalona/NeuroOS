# SPDX-License-Identifier: AGPL-3.0-or-later
# Triangle-mesh geometry: areas, normals, sphere fit, ray casting and geodesic
# (Dijkstra) distances along mesh edges.

@inline _row(V, i) = (Float64(V[i, 1]), Float64(V[i, 2]), Float64(V[i, 3]))
@inline _sub(a, b) = (a[1] - b[1], a[2] - b[2], a[3] - b[3])
@inline _dot(a, b) = a[1] * b[1] + a[2] * b[2] + a[3] * b[3]
@inline _cross(a, b) = (a[2] * b[3] - a[3] * b[2], a[3] * b[1] - a[1] * b[3], a[1] * b[2] - a[2] * b[1])
@inline _norm(a) = sqrt(_dot(a, a))

"""
    face_areas(V, F) -> Vector{Float64}

Area of every triangle (units of `V` squared).
"""
function face_areas(V::AbstractMatrix{<:Real}, F::AbstractMatrix{<:Integer})
    A = Vector{Float64}(undef, size(F, 1))
    for f in axes(F, 1)
        a, b, c = _row(V, F[f, 1]), _row(V, F[f, 2]), _row(V, F[f, 3])
        A[f] = _norm(_cross(_sub(b, a), _sub(c, a))) / 2
    end
    return A
end

"""
    vertex_areas(V, F) -> Vector{Float64}

One third of the area of the triangles around each vertex (sums to the mesh area).
"""
function vertex_areas(V::AbstractMatrix{<:Real}, F::AbstractMatrix{<:Integer})
    A = face_areas(V, F)
    va = zeros(size(V, 1))
    for f in axes(F, 1), j in 1:3
        va[F[f, j]] += A[f] / 3
    end
    return va
end

"""
    vertex_normals(V, F) -> Matrix{Float64}

Unit vertex normals: normalized sum of the area-weighted normals
(b - a) x (c - a) of the surrounding triangles.  Outward for FreeSurfer
surfaces and for counter-clockwise (seen from outside) winding.
"""
function vertex_normals(V::AbstractMatrix{<:Real}, F::AbstractMatrix{<:Integer})
    N = zeros(size(V, 1), 3)
    for f in axes(F, 1)
        a, b, c = _row(V, F[f, 1]), _row(V, F[f, 2]), _row(V, F[f, 3])
        n = _cross(_sub(b, a), _sub(c, a))
        for j in 1:3, k in 1:3
            N[F[f, j], k] += n[k]
        end
    end
    for i in axes(N, 1)
        s = sqrt(N[i, 1]^2 + N[i, 2]^2 + N[i, 3]^2)
        s > 0 && (N[i, :] ./= s)
    end
    return N
end

"""
    fit_sphere(P) -> (c, R)

Algebraic least-squares sphere through the rows of `P` (n x 3): solves
[2p 1] [c; d] = |p|^2 and returns the centre `c` and radius R = sqrt(d + |c|^2).
"""
function fit_sphere(P::AbstractMatrix{<:Real})
    size(P, 2) == 3 || throw(DimensionMismatch("P must be n x 3"))
    size(P, 1) >= 4 || throw(ArgumentError("need at least 4 points"))
    A = hcat(2 .* Float64.(P), ones(size(P, 1)))
    b = vec(sum(abs2, Float64.(P); dims=2))
    x = A \ b
    c = x[1:3]
    return c, sqrt(x[4] + sum(abs2, c))
end

"""
    ray_distances(V, F, o, U) -> Vector{Float64}

Distance from the point `o` along each unit direction (rows of `U`) to the
first triangle of the mesh hit (Moller-Trumbore); `NaN` where the ray misses.
Threaded over rays; the result does not depend on the number of threads.
"""
function ray_distances(V::AbstractMatrix{<:Real}, F::AbstractMatrix{<:Integer},
                       o::AbstractVector{<:Real}, U::AbstractMatrix{<:Real})
    nf = size(F, 1)
    oo = (Float64(o[1]), Float64(o[2]), Float64(o[3]))
    # cone around each triangle as seen from o: a ray can only hit triangle f if
    # its angle to the centroid direction is at most the largest vertex angle
    cdir = Vector{NTuple{3,Float64}}(undef, nf)
    cosr = Vector{Float64}(undef, nf)
    for f in 1:nf
        a, b, c = _sub(_row(V, F[f, 1]), oo), _sub(_row(V, F[f, 2]), oo), _sub(_row(V, F[f, 3]), oo)
        m = ((a[1] + b[1] + c[1]) / 3, (a[2] + b[2] + c[2]) / 3, (a[3] + b[3] + c[3]) / 3)
        nm = _norm(m)
        if nm == 0
            cdir[f] = (0.0, 0.0, 1.0); cosr[f] = -2.0
            continue
        end
        m = (m[1] / nm, m[2] / nm, m[3] / nm)
        cm = minimum(_dot(m, v) / max(_norm(v), eps()) for v in (a, b, c))
        cdir[f] = m
        cosr[f] = cm > 0 ? cm - 1e-9 : -2.0          # cone of 90 degrees or more: always test
    end
    out = fill(NaN, size(U, 1))
    Threads.@threads for r in axes(U, 1)
        u = (Float64(U[r, 1]), Float64(U[r, 2]), Float64(U[r, 3]))
        best = Inf
        for f in 1:nf
            _dot(u, cdir[f]) < cosr[f] && continue
            a = _row(V, F[f, 1])
            e1 = _sub(_row(V, F[f, 2]), a)
            e2 = _sub(_row(V, F[f, 3]), a)
            p = _cross(u, e2)
            det = _dot(e1, p)
            abs(det) < 1e-14 && continue
            s = _sub(oo, a)
            uu = _dot(s, p) / det
            (0 <= uu <= 1) || continue
            q = _cross(s, e1)
            vv = _dot(u, q) / det
            (vv >= 0 && uu + vv <= 1) || continue
            t = _dot(e2, q) / det
            t > 0 && t < best && (best = t)
        end
        isfinite(best) && (out[r] = best)
    end
    return out
end

"""
    mesh_adjacency(V, F) -> Vector{Vector{Tuple{Int,Float64}}}

For every vertex, its neighbours along triangle edges with the edge lengths.
"""
function mesh_adjacency(V::AbstractMatrix{<:Real}, F::AbstractMatrix{<:Integer})
    nb = [Set{Int}() for _ in 1:size(V, 1)]
    for f in axes(F, 1)
        a, b, c = F[f, 1], F[f, 2], F[f, 3]
        push!(nb[a], b, c); push!(nb[b], a, c); push!(nb[c], a, b)
    end
    adj = Vector{Vector{Tuple{Int,Float64}}}(undef, size(V, 1))
    for i in eachindex(nb)
        js = sort!(collect(nb[i]))
        adj[i] = [(j, _norm(_sub(_row(V, i), _row(V, j)))) for j in js]
    end
    return adj
end

# binary min-heap of (distance, vertex)
function _heap_push!(h::Vector{Tuple{Float64,Int}}, x)
    push!(h, x)
    i = length(h)
    while i > 1
        p = i >> 1
        h[p] <= h[i] && break
        h[p], h[i] = h[i], h[p]
        i = p
    end
    return h
end

function _heap_pop!(h::Vector{Tuple{Float64,Int}})
    top = h[1]
    last = pop!(h)
    if !isempty(h)
        h[1] = last
        i, n = 1, length(h)
        while true
            l, r, m = 2i, 2i + 1, i
            l <= n && h[l] < h[m] && (m = l)
            r <= n && h[r] < h[m] && (m = r)
            m == i && break
            h[m], h[i] = h[i], h[m]
            i = m
        end
    end
    return top
end

"""
    geodesic_distances(adj, src; maxdist=Inf) -> Dict{Int,Float64}

Shortest path lengths along mesh edges (Dijkstra) from vertex `src` to every
vertex reached within `maxdist`.
"""
function geodesic_distances(adj::AbstractVector, src::Integer; maxdist::Real=Inf)
    dist = Dict{Int,Float64}(Int(src) => 0.0)
    done = Set{Int}()
    h = Tuple{Float64,Int}[(0.0, Int(src))]
    while !isempty(h)
        d, v = _heap_pop!(h)
        v in done && continue
        push!(done, v)
        for (w, len) in adj[v]
            nd = d + len
            nd > maxdist && continue
            if nd < get(dist, w, Inf)
                dist[w] = nd
                _heap_push!(h, (nd, w))
            end
        end
    end
    return dist
end
