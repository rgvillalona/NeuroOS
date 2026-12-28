# SPDX-License-Identifier: AGPL-3.0-or-later
using NeuroOS
using LinearAlgebra
using Random
using Statistics
using Test

include(joinpath(@__DIR__, "..", "scripts", "svgplot.jl"))    # the figure scripts' SVG module
using .SVGPlot

# ----------------------------------------------------------------------------- test helpers

# FreeSurfer annotation, colour table version 2. `labels[v]` indexes `names` (0 = no label).
function write_test_annot(path, labels::Vector{Int}, names::Vector{String}, rgb::Matrix{Int})
    code(l) = l == 0 ? 0 : rgb[l, 1] + rgb[l, 2] * 256 + rgb[l, 3] * 65536
    open(path, "w") do io
        write(io, hton(Int32(length(labels))))
        for (v, l) in enumerate(labels)
            write(io, hton(Int32(v - 1)), hton(Int32(code(l))))
        end
        write(io, hton(Int32(1)), hton(Int32(-2)), hton(Int32(length(names))))
        orig = "test_ctab.txt"
        write(io, hton(Int32(length(orig) + 1)), orig, UInt8(0))
        write(io, hton(Int32(length(names))))
        for (i, nm) in enumerate(names)
            write(io, hton(Int32(i - 1)), hton(Int32(length(nm) + 1)), nm, UInt8(0))
            write(io, hton(Int32(rgb[i, 1])), hton(Int32(rgb[i, 2])), hton(Int32(rgb[i, 3])), hton(Int32(0)))
        end
    end
    return path
end

# Minimal FIF file: file id, an isotrak block with digitizer points, end tag.
function write_test_fif(path, points)          # points: (kind, ident, r::NTuple{3})
    tag(io, kind, typ, data::Vector{UInt8}; next=0) =
        write(io, hton(Int32(kind)), hton(Int32(typ)), hton(Int32(length(data))), hton(Int32(next)), data)
    int(x) = collect(reinterpret(UInt8, [hton(Int32(x))]))
    open(path, "w") do io
        tag(io, 100, 31, zeros(UInt8, 20))                 # FIFF_FILE_ID
        tag(io, 101, 3, int(-1))                           # FIFF_DIR_POINTER
        tag(io, 104, 3, int(107))                          # block start: isotrak
        tag(io, 3506, 3, int(5))                           # coordinate frame: MRI
        for (k, id, r) in points
            d = vcat(int(k), int(id), collect(reinterpret(UInt8, [hton(Float32(x)) for x in r])))
            tag(io, 213, 33, d)                            # FIFF_DIG_POINT
        end
        tag(io, 105, 3, int(107))                          # block end
        tag(io, 108, 0, UInt8[]; next=-1)                  # last tag
    end
    return path
end

octahedron() = ([1.0 0 0; -1 0 0; 0 1 0; 0 -1 0; 0 0 1; 0 0 -1],
                [1 3 5; 3 2 5; 2 4 5; 4 1 5; 3 1 6; 2 3 6; 4 2 6; 1 4 6])

# Unit icosphere by repeated midpoint subdivision of an icosahedron (outward winding).
function icosphere(level::Int)
    g = (1 + sqrt(5)) / 2
    V = [-1 g 0; 1 g 0; -1 -g 0; 1 -g 0; 0 -1 g; 0 1 g; 0 -1 -g; 0 1 -g; g 0 -1; g 0 1; -g 0 -1; -g 0 1.0]
    F = [1 12 6; 1 6 2; 1 2 8; 1 8 11; 1 11 12; 2 6 10; 6 12 5; 12 11 3; 11 8 7; 8 2 9;
         4 10 5; 4 5 3; 4 3 7; 4 7 9; 4 9 10; 5 10 6; 3 5 12; 7 3 11; 9 7 8; 10 9 2]
    V = V ./ sqrt.(sum(abs2, V; dims=2))
    for _ in 1:level
        verts = [V[i, :] for i in 1:size(V, 1)]
        mid = Dict{Tuple{Int,Int},Int}()
        function m(a, b)
            k = minmax(a, b)
            get!(mid, k) do
                p = (verts[a] .+ verts[b]) ./ 2
                push!(verts, p ./ norm(p))
                length(verts)
            end
        end
        newF = Vector{Vector{Int}}()
        for f in eachrow(F)
            a, b, c = f
            ab, bc, ca = m(a, b), m(b, c), m(c, a)
            append!(newF, [[a, ab, ca], [b, bc, ab], [c, ca, bc], [ab, bc, ca]])
        end
        V = permutedims(reduce(hcat, verts))
        F = permutedims(reduce(hcat, newF))
    end
    return V, F
end

# 3 x 3 grid in the plane z = 0, triangles split along the (i,j)-(i+1,j+1) diagonal.
function grid_mesh()
    idx(i, j) = 3j + i + 1
    V = [Float64(i) for j in 0:2 for i in 0:2]
    V = hcat(V, [Float64(j) for j in 0:2 for i in 0:2], zeros(9))
    F = Int[]
    for j in 0:1, i in 0:1
        append!(F, [idx(i, j), idx(i + 1, j), idx(i + 1, j + 1), idx(i, j), idx(i + 1, j + 1), idx(i, j + 1)])
    end
    return V, permutedims(reshape(F, 3, :))
end

# Brute-force reference for ray casting (first hit along each ray, NaN if none).
function ray_reference(V, F, o, U)
    out = fill(NaN, size(U, 1))
    for r in 1:size(U, 1), f in eachrow(F)
        u = U[r, :]
        a, b, c = V[f[1], :], V[f[2], :], V[f[3], :]
        e1, e2 = b - a, c - a
        p = cross(u, e2); det = dot(e1, p)
        abs(det) < 1e-14 && continue
        s = o - a; uu = dot(s, p) / det
        (0 <= uu <= 1) || continue
        q = cross(s, e1); vv = dot(u, q) / det
        (vv >= 0 && uu + vv <= 1) || continue
        t = dot(e2, q) / det
        t > 0 && (isnan(out[r]) || t < out[r]) && (out[r] = t)
    end
    return out
end

# Multi-shell coefficient f_n from a direct boundary-value solve in BigFloat, independent of the
# transfer-matrix recursion. Radii are scaled so the outer radius is 1. Layer 1 holds the dipole:
# u_1 = r^-(n+1)/sigma_1 + A_1 r^n; layer k > 1: u_k = A_k r^n + B_k r^-(n+1). u and sigma du/dr
# are continuous at every interface and sigma_N du/dr = 0 at r = 1. f_n is u_N(1) divided by the
# homogeneous-sphere value (2n+1)/(n sigma_N).
function shell_coeff_bvp(radii, sigmas, n; bits=1024)
    setprecision(BigFloat, bits) do
        nl = length(radii)
        r = big.(radii) ./ big(radii[end])
        s = big.(sigmas)
        ca(k) = k == 1 ? 1 : 2k - 2                    # column of A_k
        cb(k) = 2k - 1                                 # column of B_k, k >= 2
        A = zeros(BigFloat, 2nl - 1, 2nl - 1)
        y = zeros(BigFloat, 2nl - 1)
        row = 0
        for k in 1:nl-1
            p, dp = r[k]^n, n * r[k]^(n - 1)                    # r^n and its derivative
            m, dm = r[k]^-(n + 1), -(n + 1) * r[k]^-(n + 2)     # r^-(n+1) and its derivative
            row += 1                                           # u continuous
            A[row, ca(k)] += p
            k == 1 ? (y[row] -= m / s[1]) : (A[row, cb(k)] += m)
            A[row, ca(k + 1)] -= p
            A[row, cb(k + 1)] -= m
            row += 1                                           # sigma du/dr continuous
            A[row, ca(k)] += s[k] * dp
            k == 1 ? (y[row] -= dm) : (A[row, cb(k)] += s[k] * dm)
            A[row, ca(k + 1)] -= s[k + 1] * dp
            A[row, cb(k + 1)] -= s[k + 1] * dm
        end
        row += 1                                               # no current leaves the head
        if nl == 1
            A[row, 1] = n
            y[row] = (n + 1) / s[1]
            uR = 1 / s[1] + (A \ y)[1]
        else
            A[row, ca(nl)] = n
            A[row, cb(nl)] = -(n + 1)
            x = A \ y
            uR = x[ca(nl)] + x[cb(nl)]
        end
        return Float64(uR * n * s[end] / (2n + 1))
    end
end

# Homogeneous sphere in closed form (Mosher, Leahy and Lewis 1999, as in MNE's fwd_eeg_spherepot):
# V = (m1 q.rq + m2 q.r) / (4 pi sigma |rq|^2) for r on the surface.
function spherepot_closed(r, rq, q, sigma)
    av = r - rq
    a2 = dot(av, av); a = sqrt(a2); a3 = 2 / (a2 * a)
    r2 = dot(r, r); rn = sqrt(r2)
    rrd = dot(r, rq); rd2 = dot(rq, rq)
    ra = r2 - rrd; rda = rrd - rd2
    F = a * (rn * a + ra)
    c1 = a3 * rda + 1 / a - 1 / rn
    c2 = a3 + (a + rn) / (rn * F)
    m1 = c1 - c2 * rrd; m2 = c2 * rd2
    return (m1 * dot(q, rq) + m2 * dot(q, r)) / (4pi * sigma * rd2)
end

# Toy inverse problem: 3-shell head, electrodes on a 110-degree cap, random sources inside the brain
# sphere, average reference.
function toy_problem(; ne=32, ns=300, seed=3)
    rng = Xoshiro(seed)
    m = SphereModel([0.081, 0.085, 0.09], [0.33, 0.33 / 80, 0.33])
    E = fibonacci_cap(ne, 110) .* 0.09
    pos = reduce(vcat, (0.075 * rand(rng)^(1 / 3) .* normalize(randn(rng, 3))' for _ in 1:ns))
    nrm = reduce(vcat, (normalize(randn(rng, 3))' for _ in 1:ns))
    H = avgref(ne)
    return (G=H * leadfield_sphere(m, E, pos, nrm), C=H * H', pos=pos)
end

# Regular icosahedron, faces wound counter-clockwise seen from outside.
function icosahedron()
    p = (1 + sqrt(5)) / 2
    V = [0 -1 -p; 0 -1 p; 0 1 -p; 0 1 p; -1 -p 0; -1 p 0; 1 -p 0; 1 p 0; -p 0 -1; -p 0 1; p 0 -1; p 0 1]
    F = Matrix{Int}(undef, 0, 3)
    for a in 1:12, b in a+1:12, c in b+1:12
        all(norm(V[i, :] - V[j, :]) ≈ 2 for (i, j) in ((a, b), (b, c), (a, c))) || continue
        f = dot(cross(V[b, :] - V[a, :], V[c, :] - V[a, :]), V[a, :]) > 0 ? [a b c] : [a c b]
        F = [F; f]
    end
    return Float64.(V), F
end

# One subdivision step as in FreeSurfer's icosahedral meshes: edge midpoints are numbered after the
# existing vertices, and each face (a, b, c) becomes (a, ab, ca), (b, bc, ab), (c, ca, bc), (ab, bc, ca).
function subdivide(V, F)
    mid = Dict{Tuple{Int,Int},Int}()
    W = [V[i, :] for i in axes(V, 1)]
    m(i, j) = get!(mid, minmax(i, j)) do
        push!(W, (V[i, :] + V[j, :]) / 2)
        length(W)
    end
    G = Matrix{Int}(undef, 0, 3)
    for f in axes(F, 1)
        a, b, c = F[f, :]
        ab, bc, ca = m(a, b), m(b, c), m(c, a)
        G = [G; a ab ca; b bc ab; c ca bc; ab bc ca]
    end
    return reduce(vcat, (w' for w in W)), G
end

# Minimal SVG reading for the figure tests: elements by tag name, attributes, and text contents.
svg_tags(out, tag) = [String(m.match) for m in eachmatch(Regex("<$tag\\b[^>]*>"), out)]
svg_attr(el, name) = (m = match(Regex("\\s$name=\"([^\"]*)\""), el); m === nothing ? nothing : String(m[1]))
svg_num(el, name) = parse(Float64, svg_attr(el, name))
svg_texts(out) = [String(m[1]) for m in eachmatch(r"<text\b[^>]*>([^<]*)</text>", out)]
svg_text_elements(out) = [(String(m[1]), String(m[2])) for m in eachmatch(r"<text\b([^>]*)>([^<]*)</text>", out)]
# The message of the ArgumentError that f() throws, or what happened instead
argmsg(f) = try f(); "no error" catch e; e isa ArgumentError ? e.msg : string(typeof(e)) end

# ----------------------------------------------------------------------------- tests

@testset "NeuroOS" begin

@testset "FreeSurfer and FIF readers" begin
    mktempdir() do dir
        V, F = octahedron()
        V = V .* 37.25
        p = write_surf(joinpath(dir, "oct.surf"), V, F)
        V2, F2 = read_surf(p)
        @test V2 == Float64.(Float32.(V))
        @test F2 == F
        @test eltype(F2) == Int

        bad = joinpath(dir, "bad.surf")
        write(bad, UInt8[0xff, 0xff, 0xfd, 0x00])
        @test_throws ErrorException read_surf(bad)

        names = ["unknown", "fusiform", "insula"]
        rgb = [25 5 25; 180 220 140; 255 192 32]
        a = write_test_annot(joinpath(dir, "t.annot"), [1, 2, 3, 0, 2], names, rgb)
        lab = read_annot(a)
        @test lab.labels == ["unknown", "fusiform", "insula", "", "fusiform"]
        @test lab.names == names
        @test lab.rgb == rgb

        pts = [(1, 1, (-0.08, -0.03, -0.04)), (1, 2, (0.001, 0.085, -0.035)),
               (1, 3, (0.084, -0.028, -0.041)), (3, 1, (0.0, 0.0, 0.1))]
        f = write_test_fif(joinpath(dir, "fid.fif"), pts)
        dig = read_fif_dig(f)
        @test length(dig) == 4
        @test [d.kind for d in dig] == [1, 1, 1, 3]
        @test dig[4].r ≈ [0.0, 0.0, 0.1] atol = 1e-7
        fid = fiducials(f)
        @test fid.lpa ≈ 1000 .* [-0.08, -0.03, -0.04] rtol = 1e-6
        @test fid.nasion ≈ 1000 .* [0.001, 0.085, -0.035] rtol = 1e-6
        @test fid.rpa ≈ 1000 .* [0.084, -0.028, -0.041] rtol = 1e-6
    end
end

@testset "geometry" begin
    V, F = octahedron()
    A = face_areas(V, F)
    @test A ≈ fill(sqrt(3) / 2, 8)
    va = vertex_areas(V, F)
    @test sum(va) ≈ 4sqrt(3)
    @test va ≈ fill(2sqrt(3) / 3, 6)
    N = vertex_normals(V, F)
    @test N ≈ V                                  # outward unit normals at the vertices
    Vs, Fs = icosphere(3)
    @test size(Vs, 1) == 642 && size(Fs, 1) == 1280
    Ns = vertex_normals(Vs, Fs)
    @test all(sum(Ns .* Vs; dims=2) .> 0.999)
    @test sum(face_areas(Vs, Fs)) ≈ 4π rtol = 0.01

    rng = Xoshiro(1)
    c0, R0 = [1.0, -2.0, 3.0], 5.0
    U = randn(rng, 500, 3); U ./= sqrt.(sum(abs2, U; dims=2))
    Pts = c0' .+ (R0 .+ 1e-3 .* randn(rng, 500)) .* U
    c, R = fit_sphere(Pts)
    @test c ≈ c0 atol = 1e-3
    @test R ≈ R0 atol = 1e-3

    Ur = randn(rng, 50, 3); Ur ./= sqrt.(sum(abs2, Ur; dims=2))
    d = ray_distances(Vs, Fs, zeros(3), Ur)
    @test all(0.99 .<= d .<= 1.0)
    @test d ≈ ray_reference(Vs, Fs, zeros(3), Ur)
    o = [0.2, -0.1, 0.3]
    @test ray_distances(Vs .* 80, Fs, o, Ur) ≈ ray_reference(Vs .* 80, Fs, o, Ur)
    @test ray_distances(Vs, Fs, zeros(3), Ur) == d                     # deterministic under threads
    @test isnan(ray_distances(Vs, Fs, [5.0, 0, 0], [1.0 0 0])[1])      # ray pointing away

    Vg, Fg = grid_mesh()
    adj = mesh_adjacency(Vg, Fg)
    @test sort(first.(adj[1])) == [2, 4, 5]
    g = geodesic_distances(adj, 1)
    @test g[9] ≈ 2sqrt(2)
    @test g[6] ≈ sqrt(2) + 1
    @test g[3] ≈ 2
    g15 = geodesic_distances(adj, 1; maxdist=1.5)
    @test sort(collect(keys(g15))) == [1, 2, 4, 5]
    @test g15[1] == 0
end

@testset "electrodes" begin
    dirl(th, ph) = [-sind(th) * sind(ph), sind(th) * cosd(ph), cosd(th)]   # ideal left side
    δ = 26.4
    θs = 90 + δ
    P = tenten_unit(δ)
    @test all(norm(u) ≈ 1 for u in values(P))
    @test P["Cz"] ≈ [0, 0, 1]
    @test P["Nz"] ≈ [0, sind(θs), cosd(θs)]
    @test P["Iz"] ≈ [0, -sind(θs), cosd(θs)]
    @test P["T9"] ≈ [-sind(θs), 0, cosd(θs)]
    @test P["T10"] ≈ [sind(θs), 0, cosd(θs)]
    @test P["Fz"] ≈ [0, sind(36θs / 90), cosd(36θs / 90)]
    @test P["C3"] ≈ [-sind(36θs / 90), 0, cosd(36θs / 90)]
    @test P["F9"] ≈ dirl(θs, 54)
    for (l, r) in (("Fp1", "Fp2"), ("F3", "F4"), ("F9", "F10"), ("P9", "P10"), ("PO3", "PO4"), ("CP5", "CP6"), ("AF3", "AF4"))
        @test P[r] ≈ [-P[l][1], P[l][2], P[l][3]]
    end
    P0 = tenten_unit(0.0)                         # ideal sphere: F3 halfway along the F7-Fz-F8 circle
    @test P0["F7"] ≈ dirl(72, 54)
    nrm = normalize(cross(P0["Fz"] - P0["F7"], P0["F8"] - P0["F7"]))
    @test dot(nrm, P0["F3"]) ≈ dot(nrm, P0["F7"])
    cc = dot(nrm, P0["F7"]) .* nrm
    @test norm(P0["F3"] - P0["F7"]) ≈ norm(P0["Fz"] - P0["F3"])
    @test norm(P0["F5"] - P0["F7"]) ≈ norm(P0["F3"] - P0["F5"])
    @test norm(P0["F3"] - cc) ≈ norm(P0["F7"] - cc)

    @test length(LAYOUTS["10-20"]) == 19
    @test length(LAYOUTS["IFCN-25"]) == 25
    @test length(unique(LAYOUTS["10-10-64"])) == 64
    @test LAYOUTS["IFCN-25"][1:19] == LAYOUTS["10-20"]
    @test all(l -> haskey(P, l), union(values(LAYOUTS)...))
    @test !any(in(LAYOUTS["10-10-64"]), ("F9", "T9", "F10", "T10")) && all(in(LAYOUTS["10-10-64"]), ("P9", "P10"))

    U = fibonacci_cap(256, 116.4)
    @test size(U) == (256, 3)
    @test all(sum(abs2, U; dims=2) .≈ 1)
    @test maximum(acosd.(clamp.(U[:, 3], -1, 1))) <= 116.4
    @test U[1, 3] ≈ 1 - (1 - cosd(116.4)) * 0.5 / 256
    @test U[2, 1:2] ./ norm(U[2, 1:2]) ≈ [cos(π * (3 - sqrt(5))), sin(π * (3 - sqrt(5)))]
    @test size(fibonacci_cap(32, 110)) == (32, 3)

    H = avgref(5)
    @test H * ones(5) ≈ zeros(5) atol = 1e-12
    @test H * H ≈ H
    B = bipolar_matrix(LAYOUTS["10-20"], DOUBLE_BANANA)
    @test size(B) == (18, 19)
    @test rank(B) == 16
    @test all(sum(B; dims=2) .== 0) && all(count(!iszero, B; dims=2) .== 2)
    @test B[1, findfirst(==("Fp1"), LAYOUTS["10-20"])] == 1 && B[1, findfirst(==("F7"), LAYOUTS["10-20"])] == -1
    @test_throws ArgumentError bipolar_matrix(["Fp1", "F7"], [("Fp1", "Xx")])

    fid = (lpa=[-80.0, -20.0, -40.0], nasion=[0.0, 85.0, -35.0], rpa=[80.0, -20.0, -40.0])
    c = [0.0, -15.0, 5.0]
    frame, d = head_frame(fid, c, 100.0)
    @test frame' * frame ≈ I(3)
    @test det(frame) ≈ 1
    @test dot(frame[:, 2], fid.nasion - c) > 0 && frame[3, 3] > 0
    nz = normalize(cross(fid.nasion - fid.lpa, fid.rpa - fid.lpa))
    @test d ≈ asind(abs(dot(c - fid.lpa, nz)) / 100)
    E = place_on_sphere(U, frame, 0.1)
    @test all(sqrt.(sum(abs2, E; dims=2)) .≈ 0.1)
    @test E ≈ 0.1 .* (U * frame')
end

@testset "spherical forward model" begin
    @test_throws ArgumentError SphereModel([0.09, 0.08], [0.33, 0.33])
    @test_throws ArgumentError SphereModel([0.08, 0.09], [0.33])
    @test_throws ArgumentError SphereModel([0.08, 0.09], [0.33, 0.0])

    # equal conductivities: every shell is the same medium
    @test sphere_coeffs(SphereModel([0.09], [0.33]), 40) == ones(40)
    @test sphere_coeffs(SphereModel([0.081, 0.085, 0.09], [0.33, 0.33, 0.33]), 400) ≈ ones(400) rtol = 1e-14

    # 2-, 3- and 4-layer coefficients against the direct boundary-value solve
    for (radii, sigmas) in (([0.080, 0.090], [0.33, 0.1]),
                            ([0.0824, 0.0945, 0.0979], [0.33, 0.33 / 80, 0.33]),
                            ([0.070, 0.080, 0.085, 0.090], [0.33, 1.0, 0.0042, 0.33]))
        f = sphere_coeffs(SphereModel(radii, sigmas), 100)
        fref = [shell_coeff_bvp(radii, sigmas, n) for n in 1:100]
        @test maximum(abs.(f ./ fref .- 1)) < 1e-12
    end
    # small inner shells: (r_k/R)^(2n+1) underflows at high n and the coefficients stay finite
    ms = SphereModel([0.01, 0.02, 0.085, 0.09], [0.33, 1.0, 0.33 / 80, 0.33])
    fs = sphere_coeffs(ms, 400)
    @test all(isfinite, fs)
    @test all(isapprox(fs[n], shell_coeff_bvp(ms.radii, ms.sigmas, n; bits=4096); rtol=1e-12) for n in (1, 10, 100, 400))

    # homogeneous sphere: the series against the closed form, 20 dipoles at b <= 0.9
    R, sigma = 0.09, 0.33
    m1 = SphereModel([R], [sigma])
    E = fibonacci_cap(64, 180) .* R
    rng = Xoshiro(11)
    S = zeros(20, 3); Q = zeros(20, 3)
    for j in 1:20
        S[j, :] = 0.9 * R * rand(rng)^(1 / 3) .* normalize(randn(rng, 3))
        Q[j, :] = normalize(randn(rng, 3))
    end
    S[1, :] = 0.9 * R .* normalize(E[5, :])       # straight under electrode 5: x = +1
    S[2, :] = -0.9 * R .* normalize(E[5, :])      # opposite electrode 5: x = -1
    S[3, :] = 0.5 * R .* normalize(E[40, :])
    G = leadfield_sphere(m1, E, S, Q)
    Gref = [spherepot_closed(E[i, :], S[j, :], Q[j, :], sigma) for i in axes(E, 1), j in axes(S, 1)]
    @test size(G) == (64, 20)
    @test all(isfinite, G)
    @test all(norm(G[:, j] - Gref[:, j]) <= 1e-10 * norm(Gref[:, j]) for j in 1:20)
    @test isapprox(G[5, 1], Gref[5, 1]; rtol=1e-10) && isapprox(G[5, 2], Gref[5, 2]; rtol=1e-10)

    # dipole at and near the centre: only the n = 1 term, 3 f_1 q.rhat / (4 pi sigma_N R^2)
    m3 = SphereModel([0.081, 0.085, 0.09], [0.33, 0.33 / 80, 0.33])
    q = normalize([0.3, -0.5, 0.8])
    for (m, f1) in ((m1, 1.0), (m3, sphere_coeffs(m3, 1)[1]))
        Rm, sN = m.radii[end], m.sigmas[end]
        Em = fibonacci_cap(16, 180) .* Rm
        expected = [3 * f1 * dot(q, Em[i, :] ./ Rm) / (4pi * sN * Rm^2) for i in 1:16]
        @test vec(leadfield_sphere(m, Em, zeros(1, 3), permutedims(q))) ≈ expected rtol = 1e-12
        @test vec(leadfield_sphere(m, Em, [1e-9 0.0 0.0], permutedims(q))) ≈ expected rtol = 1e-6
    end

    # automatic stopping (b^(n-1) < 1e-17, at most 400 terms) against a fixed 400 terms
    rng = Xoshiro(12)
    S3 = reduce(vcat, (0.0805 * rand(rng)^(1 / 3) .* normalize(randn(rng, 3))' for _ in 1:30))
    N3 = reduce(vcat, (normalize(randn(rng, 3))' for _ in 1:30))
    E3 = fibonacci_cap(32, 110) .* 0.09
    Gauto = leadfield_sphere(m3, E3, S3, N3)
    @test leadfield_sphere(m3, E3, S3, N3; nterms=400) ≈ Gauto rtol = 1e-13
    @test leadfield_sphere(SphereModel([0.081, 0.085, 0.09], [0.33, 0.33, 0.33]), E3, S3, N3) ≈
          leadfield_sphere(SphereModel([0.09], [0.33]), E3, S3, N3) rtol = 1e-13

    # threads write disjoint columns: the threaded call equals a serial loop bit for bit
    Gser = reduce(hcat, [leadfield_sphere(m3, E3, S3[j:j, :], N3[j:j, :]) for j in axes(S3, 1)])
    @test Gauto == Gser

    @test_throws ArgumentError leadfield_sphere(m3, E3, [0.0 0.0 0.081], [0.0 0.0 1.0])   # outside the brain sphere
    @test_throws ArgumentError leadfield_sphere(m3, E3, S3, N3[1:5, :])
end

@testset "whitening and depth weighting" begin
    P = toy_problem()
    ne = size(P.G, 1)
    W = whitener(P.C)                                 # average reference: rank ne - 1
    @test size(W) == (ne - 1, ne)
    @test isapprox(W * P.C * W', I(ne - 1); atol=1e-10)
    @test norm(W * ones(ne)) < 1e-10
    A = randn(Xoshiro(4), 6, 6)
    Cf = A * A' + I                                   # full rank
    Wf = whitener(Cf)
    @test size(Wf) == (6, 6) && isapprox(Wf * Cf * Wf', I(6); atol=1e-10)
    B = bipolar_matrix(LAYOUTS["10-20"], DOUBLE_BANANA)
    A19 = randn(Xoshiro(5), 19, 19)
    Cb = B * (A19 * A19' + I) * B'                    # double banana: 18 channels, rank 16
    Wb = whitener(Cb)
    @test size(Wb, 1) == 16 && isapprox(Wb * Cb * Wb', I(16); atol=1e-8)
    @test_throws ArgumentError whitener(zeros(3, 3))

    w = depth_prior(Matrix(Diagonal([1.0, 2, 4, 8])))
    @test w[1:3] ./ w[2:4] ≈ fill(4^0.8, 3)
    wl = depth_prior(Matrix(Diagonal([1.0, 2, 4, 100])); limit=10.0)
    @test wl[1] == wl[2] == wl[3]
    @test wl[1] / wl[4] ≈ 100^0.8
    @test depth_prior(P.G; exponent=0) == ones(size(P.G, 2))
    @test_throws ArgumentError depth_prior(zeros(4, 3))
    @test_throws ArgumentError depth_prior(P.G; exponent=1.5)
    @test_throws ArgumentError depth_prior(P.G; limit=0.5)
    @test_throws ArgumentError depth_prior(P.G; limit=Inf)
end

@testset "inverse kernels" begin
    P = toy_problem()
    G, C = P.G, P.C
    W = whitener(C); Gw = W * G; r = size(Gw, 1)
    l2 = 1 / 9
    a = r / sum(abs2, Gw)
    @test inverse_kernel(G, C; method=:MNE, depth=0, lambda2=l2) ≈ a * Gw' * inv(a * Gw * Gw' + l2 * I) * W
    Kd = inverse_kernel(G, C; method=:dSPM, lambda2=l2)
    @test diag(Kd * C * Kd') ≈ ones(size(G, 2))
    Ks = inverse_kernel(G, C; method=:sLORETA, lambda2=l2)
    @test diag(Ks * (a * G * G' + l2 * C) * Ks') ≈ ones(size(G, 2))
    for method in (:sLORETA, :eLORETA, :dipole_scan)  # noiseless single sources peak where they are
        X = inverse_kernel(G, C; method, lambda2=l2) * G
        @test all(argmax(abs.(X[:, k])) == k for k in axes(G, 2))
    end
    w = eloreta_weights(Gw, l2)                       # fixed point: s ./ w constant, trace r
    M = Symmetric((Gw ./ w') * Gw' + l2 * I)
    s = sqrt.(vec(sum(Gw .* (M \ Gw); dims=1)))
    @test s ./ w ≈ fill(s[1] / w[1], length(w)) rtol = 1e-5
    @test sum(abs2.(Gw) ./ w') ≈ r
    deep = argmin(vec(sqrt.(sum(abs2, P.pos; dims=2))))
    x = inverse_kernel(G, C; method=:MNE, depth=0, lambda2=l2) * G[:, deep]
    @test norm(P.pos[argmax(abs.(x)), :]) > norm(P.pos[deep, :])   # plain MNE pulls superficial
    @test_throws ArgumentError inverse_kernel(G, C; method=:LORETA)
    @test_throws ArgumentError inverse_kernel(G, C[1:5, 1:5])
end

@testset "localization metrics" begin
    pos = [0.0 0 0; 1 0 0; 0 2 0; 0 0 3]
    @test distance_to(pos, [1.0, 0, 0]) ≈ [1, 0, sqrt(5), sqrt(10)]
    truth = [1.0 0 0; 0 2 0]
    d = distance_to(pos, truth)
    @test d ≈ [1, 0, 0, sqrt(10)]
    v = [0.1, -0.2, 0.9, 0.3]
    @test localization_error(pos, v, [1.0, 0, 0]) ≈ sqrt(5)       # peak at row 3, point truth
    @test localization_error(pos, v, truth) == 0                  # peak inside the patch
    @test localization_error(v, d) == localization_error(pos, v, truth)
    @test localization_error([0.1, -0.95, 0.9, 0.3], d) == 0      # the peak is the largest magnitude
    @test spatial_dispersion(v, d) ≈ sqrt(sum(d .^ 2 .* v .^ 2) / sum(v .^ 2))
    @test spatial_dispersion(pos, v, truth) == spatial_dispersion(v, d)
    @test spatial_dispersion([0.0, 0, 5, 0], d) == 0
    @test_throws ArgumentError spatial_dispersion(zeros(4), d)
    @test_throws ArgumentError localization_error(zeros(4), d)
    @test_throws ArgumentError spatial_dispersion(v, d[1:3])
end


@testset "figures (scripts/svgplot.jl)" begin
    # canvas, text and escaping
    s = SVG(200, 100)
    text!(s, 10, 20, "a < b & c"; size = 12, weight = :bold, anchor = :middle)
    out = svg_string(s)
    @test startswith(out, "<svg ") && endswith(rstrip(out), "</svg>")
    @test occursin("width=\"200\" height=\"100\" viewBox=\"0 0 200 100\"", out)
    @test svg_texts(out) == ["a &lt; b &amp; c"]
    t = only(svg_tags(out, "text"))
    @test svg_attr(t, "text-anchor") == "middle" && svg_attr(t, "font-weight") == "bold"
    @test (svg_num(t, "x"), svg_num(t, "y"), svg_num(t, "font-size")) == (10.0, 20.0, 12.0)
    mktempdir() do dir
        f = joinpath(dir, "new folder", "a.svg")
        save(s, f)
        @test read(f, String) == out
    end
    @testset "text placement and escaping" begin
        # text placed by its middle or its top, as the original plotting code did: the baseline goes 0.35
        # or 0.765 font sizes below y (measured on the submitted figures)
        s = SVG(100, 100)
        text!(s, 0, 10, "m"; size = 20, valign = :middle)
        text!(s, 0, 10, "t"; size = 20, valign = :top)
        text!(s, 0, 10, "b"; size = 20)
        el = Dict(c => a for (a, c) in svg_text_elements(svg_string(s)))
        @test (svg_num(el["m"], "y"), svg_num(el["t"], "y"), svg_num(el["b"], "y")) == (17.0, 25.3, 10.0)
        @test_throws ArgumentError text!(s, 0, 0, "x"; valign = :bottom)
        # characters XML does not allow (control characters other than tab and line breaks, invalid
        # UTF-8) become U+FFFD, so the document stays well-formed
        s = SVG(100, 100)
        text!(s, 0, 10, "a\x01b\x7fc\td\xffe")
        @test svg_texts(svg_string(s)) == ["a\ufffdb\x7fc\td\ufffde"]
    end

    # colours: the hot map is piecewise linear with knots at 0, 3/8, 3/4 and 1
    @test hot(0.0) == (0.0, 0.0, 0.0)
    @test hot(0.375) == (1.0, 0.0, 0.0)
    @test hot(0.75) == (1.0, 1.0, 0.0)
    @test hot(1.0) == (1.0, 1.0, 1.0)
    @test all(hot(0.6) .≈ (1.0, 0.6, 0.0))
    @test hot(-0.5) == hot(0.0) && hot(1.5) == hot(1.0)
    @test hexcolor(hot(0.6)) == "#ff9900"
    @test hexcolor((0.5, 0.5, 0.5)) == "#808080"
    @test OKABE_ITO[1:5] == ["#0072b2", "#e69f00", "#009e73", "#d55e00", "#56b4e9"]

    # axis ticks
    @test nice_ticks(0, 100) == 0:20:100
    @test nice_ticks(0.5, 1.0) ≈ 0.5:0.1:1.0
    @test tick_labels(0:20:100) == ["0", "20", "40", "60", "80", "100"]
    @test tick_labels(nice_ticks(0.5, 1.0)) == ["0.5", "0.6", "0.7", "0.8", "0.9", "1.0"]
    @testset "tick labels with as many decimals as needed" begin
        @test tick_labels(0:0.25:1) == ["0.00", "0.25", "0.50", "0.75", "1.00"]   # as many decimals as every tick needs
        @test tick_labels(0:2.5:10) == ["0.0", "2.5", "5.0", "7.5", "10.0"]
    end

    # bar chart: heights from one baseline, colour per series, bars filling 72 % of each group with
    # 2-unit gaps, value labels rounded half up, ticks on the y axis with their labels 7 units left of
    # it, legend at the top right (text counted as 0.56 em per character, 15 units from swatch to
    # text, 14 between items), group labels split into lines; the plot ends at x0 + w - 12 and starts
    # after 22 units, 18 more for a y label, and the widest tick label (0.56 em per character)
    s = SVG(300, 200)
    v = [10.0 20.0; 61.5 100.0]                       # groups x series
    bar_chart!(s; x0 = 0, y0 = 0, w = 300, h = 200, groups = ["g1", "two\nlines"], series = ["S1", "S2"],
               values = v, ylim = (0, 100), ylabel = "% within 10 mm", title = "T", value_labels = true)
    out = svg_string(s)
    swatch(r) = svg_num(r, "width") == 10 && svg_num(r, "height") == 10      # legend keys
    bars = filter(r -> svg_attr(r, "fill") in OKABE_ITO && !swatch(r), svg_tags(out, "rect"))
    @test length(bars) == 4
    @test [svg_attr(b, "fill") for b in bars] == OKABE_ITO[[1, 2, 1, 2]]
    @test issorted([svg_num(b, "x") for b in bars])
    base = [svg_num(b, "y") + svg_num(b, "height") for b in bars]
    @test all(base .≈ base[1])
    @test [svg_num(b, "height") for b in bars] ≈ svg_num(bars[4], "height") .* [0.1, 0.2, 0.615, 1.0] rtol = 1e-3
    left = 22 + 18 + 0.56 * 12 * 3                    # y label, "100"
    gw = (288 - left) / 2                             # two groups
    block = 0.72 * gw
    @test svg_num(bars[1], "width") ≈ (block - 2) / 2 atol = 0.01
    @test svg_num(bars[2], "x") - svg_num(bars[1], "x") ≈ (block + 2) / 2 atol = 0.01
    @test svg_num(bars[1], "x") ≈ left + gw / 2 - block / 2 atol = 0.01
    @test svg_num(bars[3], "x") - svg_num(bars[1], "x") ≈ gw atol = 0.01
    ticks = filter(l -> svg_num(l, "y1") == svg_num(l, "y2") && svg_num(l, "x2") - svg_num(l, "x1") ≈ 4, svg_tags(out, "line"))
    @test length(ticks) == 6 && all(svg_num(l, "x2") ≈ left for l in ticks)
    tl = [a for (a, c) in svg_text_elements(out) if c == "100" && svg_attr(a, "text-anchor") == "end"]
    @test length(tl) == 1 && svg_num(tl[1], "x") ≈ left - 7 && svg_num(tl[1], "font-size") == 12
    txt = svg_texts(out)
    @test ["10", "20", "62", "100"] ⊆ txt
    @test ["S1", "S2", "g1", "two", "lines", "T", "% within 10 mm"] ⊆ txt
    sw = filter(swatch, svg_tags(out, "rect"))
    @test length(sw) == 2 &&
          isapprox(sort([svg_num(r, "x") for r in sw]), [288 - 13.44 - 15 - 14 - 13.44 - 15, 288 - 13.44 - 15]; atol = 0.01)
    s2 = SVG(300, 200)
    bar_chart!(s2; x0 = 0, y0 = 0, w = 300, h = 200, groups = ["g1", "g2"], series = ["S1", "S2"], values = v,
               legend = false)
    txt2 = svg_texts(svg_string(s2))
    @test !("S1" in txt2) && !("62" in txt2)
    s3 = SVG(300, 200)                                # no y label, ticks 0 to 50: two characters
    bar_chart!(s3; x0 = 0, y0 = 0, w = 300, h = 200, groups = ["g1", "g2"], series = ["S1", "S2"], values = v,
               ylim = (0, 50), legend = false)
    yaxis = filter(l -> svg_num(l, "x1") == svg_num(l, "x2"), svg_tags(svg_string(s3), "line"))
    @test length(yaxis) == 1 && svg_num(yaxis[1], "x1") ≈ 22 + 0.56 * 12 * 2
    @test_throws ArgumentError bar_chart!(s2; x0 = 0, y0 = 0, w = 300, h = 200, groups = ["g1"],
                                          series = ["S1", "S2"], values = v)
    @test_throws ArgumentError bar_chart!(s2; x0 = 0, y0 = 0, w = 300, h = 200, groups = ["g1", "g2"],
                                          series = ["S1", "S2"], values = [NaN 1; 2 3])
    @testset "bar chart refusals" begin
        # inputs the layout cannot show are refused with a message: no groups or no series, a legend wider
        # than the plot, a group label wider than its group (text counted as 0.56 em per character)
            chart(groups, series, values) = () -> bar_chart!(SVG(300, 200); x0 = 0, y0 = 0, w = 300, h = 200, groups, series, values)
        @test occursin("at least one group", argmsg(chart(String[], ["S1"], zeros(0, 1))))
        @test occursin("at least one series", argmsg(chart(["g1"], String[], zeros(1, 0))))
        @test occursin("legend", argmsg(chart(["g1", "g2"], ["a long series name", "another long one"], v)))
        @test occursin("wider than its group", argmsg(chart(["a group label far too long", "g2"], ["S1", "S2"], v)))
        @test argmsg(chart(["10-20\nbipolar\n18 ch", "g2"], ["S1", "S2"], v)) == "no error"
    end
    @testset "value labels from other values than the bars'" begin
        s = SVG(300, 200)                             # e.g. exact values behind bars drawn from rounded ones
        bar_chart!(s; x0 = 0, y0 = 0, w = 300, h = 200, groups = ["g1", "g2"], series = ["S1", "S2"], values = v,
                   value_labels = true, label_values = [10.4 20.6; 61.46 99.5], legend = false)
        out = svg_string(s)
        @test filter(t -> svg_attr(t[1], "font-size") == "10", svg_text_elements(out)) |> x -> last.(x) == ["10", "21", "61", "100"]
        bars = filter(r -> svg_attr(r, "fill") in OKABE_ITO, svg_tags(out, "rect"))
        @test [svg_num(b, "height") for b in bars] ≈ svg_num(bars[4], "height") .* [0.1, 0.2, 0.615, 1.0] rtol = 1e-3
        @test occursin("label_values", argmsg(() -> bar_chart!(SVG(300, 200); x0 = 0, y0 = 0, w = 300, h = 200,
                       groups = ["g1", "g2"], series = ["S1", "S2"], values = v, value_labels = true, label_values = [1.0 2.0])))
    end

    @testset "bar chart vertical layout" begin
        # vertical layout, measured on the submitted figures (the original formulas were not recovered):
        # the plot ends 12 + 14.5 units per group-label line above the box's lower edge; tick labels are
        # centred on their tick; group labels start 8 units below the axis, lines 1.2 x 12 apart; the
        # title is size 14, group labels 12 and value labels 10 whatever the font size, as in the original
        for (y0, h, groups, bottom) in ((0, 296, ["a\nb\nc", "d"], 240.5), (300, 306, ["a", "d"], 579.5))
            s = SVG(620, 620)
            bar_chart!(s; x0 = 0, y0, w = 620, h, groups, series = ["S1", "S2"], values = [55.0 35; 65 45],
                       title = "T", value_labels = true, fontsize = 10)
            out = svg_string(s)
            el = Dict(c => a for (a, c) in svg_text_elements(out))
            xaxis = filter(l -> svg_num(l, "y1") == svg_num(l, "y2") && svg_num(l, "x2") - svg_num(l, "x1") > 100 &&
                                svg_attr(l, "stroke") == "#4d4d4d", svg_tags(out, "line"))
            @test svg_num(only(xaxis), "y1") ≈ bottom
            yaxis = only(filter(l -> svg_num(l, "x1") == svg_num(l, "x2"), svg_tags(out, "line")))
            @test (svg_num(yaxis, "y1"), svg_num(yaxis, "y2")) == (y0 + 60, bottom)   # from 2 units above the top tick
            @test svg_num(el["0"], "y") ≈ bottom + 0.35 * 10
            @test svg_num(el["a"], "y") ≈ bottom + 8 + 0.765 * 12
            occursin('\n', groups[1]) && @test svg_num(el["c"], "y") - svg_num(el["a"], "y") ≈ 2 * 1.2 * 12
            @test [svg_num(el[k], "font-size") for k in ("T", "a", "55", "0", "S1")] == [14, 12, 10, 10, 10]
            sw = filter(r -> (svg_num(r, "width"), svg_num(r, "height")) == (10, 10), svg_tags(out, "rect"))
            @test length(sw) == 2 && all(r -> svg_num(r, "y") ≈ y0 + 43.5 - 0.725 * 10, sw)  # legend swatches
        end
    end
    @testset "axis grey and a gridline at every tick" begin
        # measured on the submitted figures: axis lines, tick marks and the colour bar outline are #4d4d4d
        # (labels stay #444444), every tick has a gridline with the x axis drawn over the lowest one, and
        # the colour bar's tick marks are 3.5 units long
        s = SVG(300, 200)
        bar_chart!(s; x0 = 0, y0 = 0, w = 300, h = 200, groups = ["g1", "g2"], series = ["S1", "S2"],
                   values = [10.0 20; 61.5 100])
        out = svg_string(s)
        ls = svg_tags(out, "line")
        grid = filter(l -> svg_attr(l, "stroke") == "#e6e6e6", ls)
        ticks = filter(l -> svg_num(l, "x2") - svg_num(l, "x1") ≈ 4, ls)
        @test length(grid) == length(ticks) == 6
        @test all(l -> svg_attr(l, "stroke") == "#4d4d4d", filter(l -> !(l in grid), ls))
        xaxis = filter(l -> svg_num(l, "y1") == svg_num(l, "y2") && svg_num(l, "x2") - svg_num(l, "x1") > 100 &&
                            svg_attr(l, "stroke") != "#e6e6e6", ls)
        under = filter(l -> svg_num(l, "y1") == svg_num(xaxis[1], "y1"), grid)
        @test length(xaxis) == 1 && length(under) == 1 && findfirst(==(under[1]), ls) < findfirst(==(xaxis[1]), ls)
        tl = [a for (a, c) in svg_text_elements(out) if svg_attr(a, "text-anchor") == "end"]
        @test length(tl) == 6 && all(a -> svg_attr(a, "fill") == "#444444", tl)
        s = SVG(300, 80)
        colorbar!(s; x0 = 40, y0 = 10, w = 220, h = 10, clim = (0.5, 1.0))
        out = svg_string(s)
        cb = only(filter(r -> startswith(something(svg_attr(r, "fill"), ""), "url(#"), svg_tags(out, "rect")))
        @test svg_attr(cb, "stroke") == "#4d4d4d"
        @test all(l -> svg_attr(l, "stroke") == "#4d4d4d" && (svg_num(l, "y1"), svg_num(l, "y2")) == (20.0, 23.5),
                  svg_tags(out, "line"))
    end

    # colour bar: the hot map as a gradient with its four knots, tick labels, title; one id per bar
    s = SVG(300, 80)
    colorbar!(s; x0 = 40, y0 = 10, w = 220, h = 10, clim = (0.5, 1.0), label = "estimate / maximum")
    out = svg_string(s)
    stops = [(svg_num(t, "offset"), svg_attr(t, "stop-color")) for t in svg_tags(out, "stop")]
    @test stops == [(0.0, "#000000"), (0.375, "#ff0000"), (0.75, "#ffff00"), (1.0, "#ffffff")]
    @test ["0.5", "0.6", "0.7", "0.8", "0.9", "1.0", "estimate / maximum"] ⊆ svg_texts(out)
    cb = only(filter(r -> startswith(something(svg_attr(r, "fill"), ""), "url(#"), svg_tags(out, "rect")))
    @test (svg_num(cb, "x"), svg_num(cb, "y"), svg_num(cb, "width"), svg_num(cb, "height")) == (40.0, 10.0, 220.0, 10.0)
    @test svg_attr(cb, "stroke") == "#4d4d4d"   # outline in the axis grey, as on the submitted bar
    cbticks = svg_tags(out, "line")             # six tick marks, attached to the bar's lower edge (y 20)
    @test length(cbticks) == 6 && all(l -> (svg_num(l, "y1"), svg_num(l, "y2")) == (20.0, 23.5), cbticks)
    colorbar!(s; x0 = 40, y0 = 40, w = 220, h = 10, clim = (0.5, 1.0))
    ids = [svg_attr(g, "id") for g in svg_tags(svg_string(s), "linearGradient")]
    @test length(ids) == 2 && allunique(ids)

    # coarsening a subdivided icosahedron gives back the coarser faces, wound the same way
    V0, F0 = icosahedron()
    V1, F1 = subdivide(V0, F0)
    V2, F2 = subdivide(V1, F1)
    @test (size(V1, 1), size(F1, 1), size(V2, 1), size(F2, 1)) == (42, 80, 162, 320)
    canon(f) = (k = argmin(f); (f[k], f[mod1(k + 1, 3)], f[mod1(k + 2, 3)]))
    faceset(F) = Set(canon(F[i, :]) for i in axes(F, 1))
    @test faceset(coarsen_faces(F1, 12)) == faceset(F0)
    @test faceset(coarsen_faces(F2, 42)) == faceset(F1)
    @test faceset(coarsen_faces(coarsen_faces(F2, 42), 12)) == faceset(F0)
    @test_throws ArgumentError coarsen_faces(F0, 12)  # nothing to coarsen
    @test_throws ArgumentError coarsen_faces(F1, 6)   # wrong number of coarse vertices

    # two hemispheres side by side, `gap` apart at their medial-most points
    Vl = [0.0 0 0; -10 1 1; -5 2 2]; Vr = [0.0 0 0; 10 1 1; 5 2 2]
    V, F, vals = join_hemis(Vl, [1 2 3], [1.0, 2, 3], Vr, [1 2 3], [4.0, 5, 6]; gap = 4)
    @test maximum(V[1:3, 1]) ≈ -2 && minimum(V[4:6, 1]) ≈ 2
    @test V[:, 2:3] == [Vl[:, 2:3]; Vr[:, 2:3]]
    @test F == [1 2 3; 4 5 6] && vals == [1.0, 2, 3, 4, 5, 6]
    @testset "join_hemis default gap" begin
        V, _, _ = join_hemis(Vl, [1 2 3], [1.0, 2, 3], Vr, [1 2 3], [4.0, 5, 6])   # default: 6 mm, the original's
        @test maximum(V[1:3, 1]) ≈ -3 && minimum(V[4:6, 1]) ≈ 3
    end

    # brain seen from below: faces turned away are culled, colours come from the hot map (or grey
    # where a corner has no value) with Lambert shading, front is up, the right hemisphere is on the
    # left, nearer faces are drawn later, and the drawing fills the panel within its padding
    L = [-0.35, 0.45, 1.0] / norm([-0.35, 0.45, 1.0])
    shade = 0.4 + 0.6 * L[3]                           # a face turned straight at the viewer
    down = [0.0 0 0; 0 1 0; 1 0 0]                     # (b - a) x (c - a) = -z: faces down
    up = down[[1, 3, 2], :]
    brain(V, F, vals; kw...) = (s = SVG(200, 200);
                                brain_svg!(s, V, F, vals; x0 = 0, y0 = 0, w = 200, h = 200, clim = (0.5, 1.0), kw...);
                                svg_tags(svg_string(s), "path"))
    p = only(brain([down; up .+ [0 0 1]], [1 2 3; 4 5 6], fill(0.8, 6)))
    @test svg_attr(p, "fill") == hexcolor(hot(0.6) .* shade)
    p = only(brain(down, [1 2 3], [0.8, NaN, 0.8]))
    @test svg_attr(p, "fill") == hexcolor((210 / 255 * shade) .* (1, 1, 1))
    @testset "colour range" begin
        for clim in ((0.5, 0.5), (1.0, 0.5), (0.5, NaN))  # a colour range must run from low to high
            @test occursin("clim", argmsg(() -> brain_svg!(SVG(200, 200), down, [1 2 3], fill(0.8, 3);
                                                             x0 = 0, y0 = 0, w = 200, h = 200, clim)))
        end
        s = SVG(300, 80)                                  # the colour bar too, before drawing anything
        @test occursin("clim", argmsg(() -> colorbar!(s; x0 = 40, y0 = 10, w = 220, h = 10, clim = (1.0, 0.5))))
        @test svg_string(s) == svg_string(SVG(300, 80))
    end
    corners(p) = [parse.(Float64, split(xy)) for xy in split(svg_attr(p, "d")[2:end-1], 'L')]
    centre(p) = (c = corners(p); (sum(first, c) / 3, sum(last, c) / 3))
    ps = brain([down .+ [20 0 0]; down .+ [-21 0 0]; down .+ [0 30 0]], [1 2 3; 4 5 6; 7 8 9],
               [fill(0.8, 3); fill(NaN, 3); fill(1.0, 3)])
    at = Dict(svg_attr(p, "fill") => centre(p) for p in ps)
    right, left = at[hexcolor(hot(0.6) .* shade)], at[hexcolor((210 / 255 * shade) .* (1, 1, 1))]
    front = at[hexcolor(hot(1.0) .* shade)]
    @test right[1] < 100 < left[1]
    @test front[2] < right[2]
    ps = brain([down .+ [0 0 -5]; down], [1 2 3; 4 5 6], [fill(1.0, 3); fill(0.6, 3)])
    @test [svg_attr(p, "fill") for p in ps] == [hexcolor(hot(0.2) .* shade), hexcolor(hot(1.0) .* shade)]
    Vs = [-10.0 -20 0; 10 -20 0; 0 20 0]
    @test brain_fit_scale(Vs, 100, 60) ≈ min(92 / 20, 52 / 40)
    xy = reduce(vcat, corners.(brain([Vs; Vs .+ [0 0 1]], [1 3 2; 4 5 6], fill(NaN, 6); seam = 0)))
    @test isapprox(collect(extrema(first.(xy))), [100 - 48, 100 + 48]; atol = 0.06)
    @test isapprox(collect(extrema(last.(xy))), [4, 196]; atol = 0.06)

    # each face is grown by seam/2 on every edge (scaled about its incentre), so neighbours overlap
    # and no hairline of background shows between them; a corner moves at most 2 seam, which keeps
    # thin slivers at the outline from spiking
    inr(c) = abs((c[2][1] - c[1][1]) * (c[3][2] - c[1][2]) - (c[2][2] - c[1][2]) * (c[3][1] - c[1][1])) /
             (norm(c[2] - c[3]) + norm(c[3] - c[1]) + norm(c[1] - c[2]))       # 2 area / perimeter
    one(V; kw...) = (s = SVG(200, 200);
                     brain_svg!(s, V, [1 2 3], fill(NaN, 3); x0 = 0, y0 = 0, w = 200, h = 200, clim = (0.5, 1.0),
                                scale = 1, kw...);
                     corners(only(svg_tags(svg_string(s), "path"))))
    tri = [0.0 0 0; 0 60 0; 52 30 0]                   # faces down
    r0 = 3120 / (60 + 2 * hypot(52, 30))
    @test inr(one(tri; seam = 4)) ≈ r0 + 2 atol = 0.06
    @test inr(one(tri; seam = 0)) ≈ r0 atol = 0.06
    @test inr(one(tri)) ≈ r0 + 0.2 atol = 0.06       # default seam 0.4
    sliver = [0.0 0 0; 0 2 0; 100 1 0]                 # 1.1 degrees at (100, 1), drawn at x = 150 - 100
    @test minimum(first, one(sliver; seam = 4)) ≈ 50 - 8 atol = 0.06
end

end # NeuroOS testset
