# SPDX-License-Identifier: AGPL-3.0-or-later
# Simulated EEG source localization on the fsaverage template: how the electrode layout, the
# inverse method, the noise level and the skull conductivity affect where the source estimate peaks.
#
#   julia -t 4 --project=. scripts/simulate.jl <fsaverage folder> <output folder>
#
# 1000 cortical patches of 10 cm2 are simulated in a three-shell spherical head (the real anatomy
# warped radially onto the spheres). The noise is background activity of the
# whole cortex plus 10% sensor noise, the same physical noise for every electrode layout.
# Each patch is localized with five inverse methods from six electrode layouts, with the correct
# head model and with a mismatched skull conductivity.
#
# Environment variables:
#   NEUROOS_NPATCH       number of patches (default 1000)
#   NEUROOS_LAMBDA       nominal (lambda^2 = 1/SNR^2, the default) or whitened (lambda^2 per layout
#                        from the SNR of its whitened data)
#   NEUROOS_XCHECK_DIR   write a 64-electrode, 1500-source problem for a cross-check with
#                        MNE-Python into this folder, then stop
#   NEUROOS_EXAMPLE      patch number: write sLORETA maps of that patch from three layouts (SNR 3,
#                        lambda^2 as NEUROOS_LAMBDA says), then stop
#
# Output in the output folder: run.log (everything the simulation prints; its first line names the
# lambda^2 mode and the numbers of patches and threads), patches.tsv (one row per patch) and
# results.tsv (one row per head model, layout, SNR, method and patch). The files an earlier run left
# there are removed first. scripts/summarize.jl tabulates results.tsv. The example writes
# example_patch_<n>.tsv and example_patch_<n>.log (what it prints) instead.

using NeuroOS, LinearAlgebra, Statistics, Printf, Random

const SKULL_RATIO = 80.0                         # brain-to-skull conductivity ratio of the data
const MISMATCH_RATIO = 25.0                      # the other skull, for the head-model test
const SNRS = [Inf, 10.0, 3.0, 1.0]              # amplitude SNR on the 10-20 average reference
# regularization lambda^2 = 1/SNR^2 (MNE-Python convention); 1/9 (its default) without noise
const LAMBDA2 = Dict(Inf => 1 / 9, 10.0 => 1 / 100, 3.0 => 1 / 9, 1.0 => 1.0)
# NEUROOS_LAMBDA=whitened: per layout, lambda2 = 1/SNRw^2 with SNRw the median (over patches) per-channel
# amplitude SNR of the whitened data of that layout, ||W y_s|| / sqrt(rank).  Default: nominal 1/SNR^2.
const LAMBDA_MODE = get(ENV, "NEUROOS_LAMBDA", "nominal")
LAMBDA_MODE in ("nominal", "whitened") || error("NEUROOS_LAMBDA must be nominal or whitened")
# lambda^2 for each SNR, for one layout with noise covariance Cm and patch signals TYs (one column per
# patch, in the layout's reference) that noise_tr and sig scale to each SNR
function layout_lambda2(Cm, TYs, noise_tr, sig)
    lam = Dict{Float64,Float64}(snr => LAMBDA2[snr] for snr in SNRS)
    LAMBDA_MODE == "whitened" || return lam
    Wm = whitener(Cm)
    wy = [norm(c) for c in eachcol(Wm * TYs)] ./ sqrt(size(Wm, 1))
    for snr in SNRS
        isinf(snr) && continue
        lam[snr] = 1 / median(wy .* (snr * sqrt(noise_tr) ./ sig))^2
    end
    return lam
end
const METHODS = (:MNE, :dSPM, :sLORETA, :eLORETA, :dipole_scan)
const ELORETA_TOL = 1e-6                         # eLORETA's convergence tolerance (the other kernels do not iterate)
const NPATCH = parse(Int, get(ENV, "NEUROOS_NPATCH", "1000"))
NPATCH >= 1 || error("NEUROOS_NPATCH must be a positive integer")
# the simulation, or one of the two optional modes that stop early (sections 4b and 6b)
const MODE = haskey(ENV, "NEUROOS_XCHECK_DIR") ? :xcheck : haskey(ENV, "NEUROOS_EXAMPLE") ? :example : :simulation
const EXAMPLE = MODE == :example ? something(tryparse(Int, ENV["NEUROOS_EXAMPLE"]), 0) : 0
MODE != :example || 1 <= EXAMPLE <= NPATCH || error("NEUROOS_EXAMPLE must be a patch number from 1 to $NPATCH")
const PATCH_AREA = 1000.0                        # mm^2 of cortex per patch (10 cm^2)
const PATCH_MAXDIST = 40.0                       # mm, longest geodesic path searched when growing a patch
const N5, N6 = 10242, 40962                      # vertices per hemisphere at ico-5 and ico-6
const HEMIS = ("lh", "rh")
const LOBE = Dict(
    "superiorfrontal" => "frontal", "rostralmiddlefrontal" => "frontal", "caudalmiddlefrontal" => "frontal",
    "parsopercularis" => "frontal", "parstriangularis" => "frontal", "parsorbitalis" => "frontal",
    "lateralorbitofrontal" => "frontal", "medialorbitofrontal" => "frontal", "precentral" => "frontal",
    "paracentral" => "frontal", "frontalpole" => "frontal",
    "superiorparietal" => "parietal", "inferiorparietal" => "parietal", "supramarginal" => "parietal",
    "postcentral" => "parietal", "precuneus" => "parietal",
    "superiortemporal" => "temporal", "middletemporal" => "temporal", "inferiortemporal" => "temporal",
    "bankssts" => "temporal", "fusiform" => "temporal", "transversetemporal" => "temporal",
    "entorhinal" => "temporal", "temporalpole" => "temporal", "parahippocampal" => "temporal",
    "lateraloccipital" => "occipital", "lingual" => "occipital", "cuneus" => "occipital",
    "pericalcarine" => "occipital",
    "rostralanteriorcingulate" => "cingulate", "caudalanteriorcingulate" => "cingulate",
    "posteriorcingulate" => "cingulate", "isthmuscingulate" => "cingulate",
    "insula" => "insula")
const BASAL_TEMPORAL = Set(["inferiortemporal", "fusiform", "parahippocampal", "entorhinal", "temporalpole"])

length(ARGS) == 2 || error("usage: julia -t 4 --project=. scripts/simulate.jl <fsaverage folder> <output folder>")
const FS, OUT = ARGS
mkpath(OUT)
const T0 = time()
elapsed() = @sprintf("[%5d s]", round(Int, time() - T0))
say(msg) = (println(msg); flush(stdout); println(LOG, msg); flush(LOG))   # LOG: see section 1

# ------------------------------------------------------------------ 1. template
const TEMPLATE = [joinpath("surf", "$h.$s") for h in HEMIS for s in ("white", "pial")]
append!(TEMPLATE, [joinpath("label", "$h.aparc.annot") for h in HEMIS])
append!(TEMPLATE, [joinpath("bem", f) for f in ("inner_skull.surf", "outer_skull.surf", "outer_skin.surf",
                                                "fsaverage-fiducials.fif")])
missing_files = filter(f -> !isfile(joinpath(FS, f)), TEMPLATE)
isempty(missing_files) || error("missing template files in $FS: $(join(missing_files, ", ")); " *
                                "run scripts/fetch_fsaverage.jl first")
# The simulation writes everything it prints to run.log as well, and first removes the files an
# earlier run left in the output folder, so that the folder always holds one run. The example writes
# what it prints to example_patch_<n>.log and first removes its own earlier table, so that an
# interrupted example leaves no table older than its log; the two optional modes leave a run in the
# same folder alone (only a simulation writes patches.tsv).
MODE == :example && rm(joinpath(OUT, "example_patch_$EXAMPLE.tsv"); force = true)
const LOG = MODE == :simulation ? open(joinpath(OUT, "run.log"), "w") :
            MODE == :example ? open(joinpath(OUT, "example_patch_$EXAMPLE.log"), "w") : devnull
say(@sprintf("NeuroOS %s, %s, %d patches, %d threads, Julia %s", pkgversion(NeuroOS),
             MODE == :simulation ? "simulation, lambda $LAMBDA_MODE" :
             MODE == :example ? "example patch $EXAMPLE (sLORETA, lambda $LAMBDA_MODE)" : "cross-check export",
             NPATCH, Threads.nthreads(), VERSION))
if MODE == :simulation
    stale = filter(f -> isfile(joinpath(OUT, f)), ["results.tsv", "patches.tsv", "summary.tsv", "summary.md"])
    foreach(f -> rm(joinpath(OUT, f)), stale)
    isempty(stale) || say("removed $(join(stale, ", ")) left by an earlier run")
end
tpl(f...) = joinpath(FS, f...)
W7, F7 = Matrix{Float64}[], Matrix{Int}[]
for h in HEMIS
    V, F = read_surf(tpl("surf", "$h.white"))
    push!(W7, V); push!(F7, F)
end
P7 = [read_surf(tpl("surf", "$h.pial"))[1] for h in HEMIS]
labels7 = [read_annot(tpl("label", "$h.aparc.annot"))[1] for h in HEMIS]
inner, innerF = read_surf(tpl("bem", "inner_skull.surf"))
outer, outerF = read_surf(tpl("bem", "outer_skull.surf"))
skin, skinF = read_surf(tpl("bem", "outer_skin.surf"))
fid = fiducials(tpl("bem", "fsaverage-fiducials.fif"))
for h in 1:2
    size(W7[h], 1) == size(P7[h], 1) == length(labels7[h]) || error("$(HEMIS[h]) white, pial and aparc differ in size")
    size(W7[h], 1) > N6 || error("$(HEMIS[h]).white is not an ico-7 fsaverage surface")
end

# ------------------------------------------------------------------ 2. spheres
# Scalp sphere: least-squares fit to the scalp above the landmark plane (nasion, LPA, RPA). Brain
# and skull spheres: mean distance from that centre of the inner and outer skull above the plane.
nplane = normalize(cross(fid.nasion - fid.lpa, fid.rpa - fid.lpa))
nplane[3] < 0 && (nplane = -nplane)
above(V) = [dot(V[i, :] - fid.lpa, nplane) > 0 for i in axes(V, 1)]
c, R3 = fit_sphere(skin[above(skin), :])
meanradius(V) = mean(norm(V[i, :] - c) for i in findall(above(V)))
R1, R2 = meanradius(inner), meanradius(outer)
say(@sprintf("%s sphere centre (%.1f, %.1f, %.1f) mm; radii brain %.1f, skull %.1f, scalp %.1f mm",
             elapsed(), c..., R1, R2, R3))

# ------------------------------------------------------------------ 3. electrodes
# 68 ten-ten positions (the 64 of the 10-10 cap plus F9 T9 F10 T10) in alphabetical order, then the
# 128- and 256-electrode caps; every layout is a set of rows of E. The caps reach the landmark plane
# (90 + delta degrees). The row order decides which sensor-noise sample each electrode receives in
# section 7. The original order was not recovered: alphabetical order is inferred from the match,
# as the only one of six orders tried that reproduces the original tables (see MATCH_REPORT.md).
frame, delta = head_frame(fid, c, R3)
P1010 = tenten_unit(delta)
const TENTEN = sort(vcat(LAYOUTS["10-10-64"], ["F9", "T9", "F10", "T10"]))
U = vcat(reduce(vcat, (P1010[l]' for l in TENTEN)), fibonacci_cap(128, 90 + delta), fibonacci_cap(256, 90 + delta))
E = place_on_sphere(U, frame, R3 / 1000)          # metres from the sphere centre
rowsof(labels) = [findfirst(==(l), TENTEN) for l in labels]
r1020 = rowsof(LAYOUTS["10-20"])
const MONTAGES = [("10-20 bipolar", r1020, bipolar_matrix(LAYOUTS["10-20"], DOUBLE_BANANA)),
                  ("10-20", r1020, avgref(19)),
                  ("IFCN-25", rowsof(LAYOUTS["IFCN-25"]), avgref(25)),
                  ("10-10-64", rowsof(LAYOUTS["10-10-64"]), avgref(64)),
                  ("HD-128", collect(69:196), avgref(128)),
                  ("HD-256", collect(197:452), avgref(256))]
say(@sprintf("%s %d electrode positions; landmark plane %.1f degrees below the equator", elapsed(), size(E, 1), delta))

# ------------------------------------------------------------------ 4. sources
# Inverse grid: ico-5 vertices of the white surface. Data grid: ico-6 vertices of the mid-gray surface
# (white + pial)/2. Both keep only cortex (aparc label other than unknown and corpus callosum), with
# orientations normal to the ico-7 white surface. area6 gives every ico-6 vertex its own ico-7 mid-gray
# area plus half the area of each ico-7 vertex between it and an ico-6 neighbour.
iscortex(l) = !(l in ("", "unknown", "corpuscallosum"))
M7 = [(W7[h] .+ P7[h]) ./ 2 for h in 1:2]
nrm7 = [vertex_normals(W7[h], F7[h]) for h in 1:2]
a7 = [vertex_areas(M7[h], F7[h]) for h in 1:2]
adj7 = [mesh_adjacency(M7[h], F7[h]) for h in 1:2]
area6 = zeros(2N6)
for h in 1:2
    area6[(h - 1) * N6 .+ (1:N6)] .= a7[h][1:N6]
    for v in N6+1:size(W7[h], 1)
        parents = [w for (w, _) in adj7[h][v] if w <= N6]
        length(parents) == 2 || error("ico-7 vertex $v of $(HEMIS[h]) has $(length(parents)) ico-6 neighbours")
        for w in parents
            area6[(h - 1) * N6 + w] += a7[h][v] / 2
        end
    end
end
pick(Vs, hs, vs) = [Vs[h][v, d] for (h, v) in zip(hs, vs), d in 1:3]
cortex5 = [(h - 1) * N5 + v for h in 1:2 for v in 1:N5 if iscortex(labels7[h][v])]
hemi5 = [(g - 1) ÷ N5 + 1 for g in cortex5]
vert5 = [(g - 1) % N5 + 1 for g in cortex5]
pos5 = pick(W7, hemi5, vert5)                    # true anatomy, mm
nrm5 = pick(nrm7, hemi5, vert5)
reg5 = [labels7[h][v] for (h, v) in zip(hemi5, vert5)]
lobe5 = [get(LOBE, r, "none") for r in reg5]
hemi6 = vcat(fill(1, N6), fill(2, N6))           # data grid: all ico-6 vertices, global index (h-1)*N6 + v
vert6 = vcat(1:N6, 1:N6)
pos6 = pick(M7, hemi6, vert6)
pos6w = pick(W7, hemi6, vert6)
nrm6 = pick(nrm7, hemi6, vert6)
reg6 = [labels7[h][v] for (h, v) in zip(hemi6, vert6)]
cortex6 = [k for k in 1:2N6 if iscortex(reg6[k])]

# Radial warp onto the brain sphere: each source keeps its direction from the sphere centre and its
# fraction of the distance to the inner skull along that direction. Positions are kept at least 2 mm
# inside the brain sphere.
function to_sphere(P)
    D = P .- c'
    r = vec(sqrt.(sum(abs2, D; dims=2)))
    Ud = D ./ r
    Dsk = ray_distances(inner, innerF, c, Ud)
    any(isnan, Dsk) && error("a source direction misses the inner skull")
    rw = r .* R1 ./ Dsk
    nclamp, nout = count(>(R1 - 2), rw), count(r .> Dsk)
    return (min.(rw, R1 - 2) .* Ud) ./ 1000, nclamp, nout, R1 ./ Dsk
end
S5, clamp5, out5, scale5 = to_sphere(pos5)       # metres from the sphere centre
S6, clamp6, out6, scale6 = to_sphere(pos6)
say(@sprintf("%s sources: %d inverse (ico-5 white), %d data (ico-6 mid-gray, %.0f cm^2 of cortex); clamped %d/%d; outside inner skull %d/%d",
             elapsed(), length(cortex5), length(cortex6), sum(area6[cortex6]) / 100, clamp5, clamp6, out5, out6))

model(ratio) = SphereModel([R1, R2, R3] ./ 1000, [0.33, 0.33 / ratio, 0.33])

# ------------------------------------------------------------------ 4b. optional: cross-check export
# A 64-electrode (10-10 cap), 1500-source problem from this pipeline with the correct head model, as
# plain text for an independent recomputation (MNE-Python): electrodes.tsv and sources.tsv (metres
# from the sphere centre, source orientations), leadfield.tsv (V per A·m), data.tsv (10 single
# dipoles of 50 nA·m plus sensor noise, average reference), estimates.tsv (NeuroOS's source estimates
# for them, lambda^2 = 1/9) and params.txt. scripts/crosscheck_mne.py makes the comparison.
if haskey(ENV, "NEUROOS_XCHECK_DIR")
    XD = ENV["NEUROOS_XCHECK_DIR"]
    mkpath(XD)
    xr = Xoshiro(99)
    xs = sort(randperm(xr, length(cortex5))[1:1500])
    xrows = rowsof(LAYOUTS["10-10-64"]); nex = length(xrows)
    Gfix = leadfield_sphere(model(SKULL_RATIO), E[xrows, :], S5[xs, :], nrm5[xs, :])
    Hx = avgref(nex)
    picks = rand(xr, 1:length(xs), 10)
    σn = 0.1 * 50e-9 * median(norm.(eachcol(Hx * Gfix))) / sqrt(nex)   # 10% of a typical channel amplitude
    Xd = Hx * (Gfix[:, picks] .* 50e-9 .+ σn .* randn(xr, nex, 10))
    fmt(v) = join((@sprintf("%.17g", x) for x in v), '\t')
    open(io -> (println(io, "label\tx\ty\tz");
                foreach(i -> println(io, LAYOUTS["10-10-64"][i], '\t', fmt(E[xrows[i], :])), 1:nex)),
         joinpath(XD, "electrodes.tsv"), "w")
    open(io -> (println(io, "source\tx\ty\tz\tnx\tny\tnz");
                foreach(i -> println(io, xs[i], '\t', fmt(vcat(S5[xs[i], :], nrm5[xs[i], :]))), eachindex(xs))),
         joinpath(XD, "sources.tsv"), "w")
    open(io -> (println(io, join(xs, '\t')); foreach(i -> println(io, fmt(Gfix[i, :])), 1:nex)),
         joinpath(XD, "leadfield.tsv"), "w")
    open(io -> (println(io, join(xs[picks], '\t')); foreach(i -> println(io, fmt(Xd[i, :])), 1:nex)),
         joinpath(XD, "data.tsv"), "w")
    open(joinpath(XD, "estimates.tsv"), "w") do io
        println(io, "method\tsource\t", join(("dipole$j" for j in 1:10), '\t'))
        for method in (:MNE, :dSPM, :sLORETA, :eLORETA)
            X = inverse_kernel(Hx * Gfix, σn^2 .* (Hx * Hx'); method, lambda2 = 1 / 9) * Xd
            foreach(i -> println(io, method, '\t', xs[i], '\t', fmt(X[i, :])), eachindex(xs))
        end
    end
    open(joinpath(XD, "params.txt"), "w") do io
        println(io, "radii_m = ", repr([R1, R2, R3] ./ 1000))
        println(io, "sigmas = ", repr(model(SKULL_RATIO).sigmas))
        println(io, "dipole_moment_Am = ", repr(50e-9))
        println(io, "noise_sigma = ", repr(σn))
        println(io, "reference = average")
        println(io, "picks = ", repr(xs[picks]))
    end
    say("$(elapsed()) cross-check problem ($nex electrodes, $(length(xs)) sources) written to $XD")
    exit(0)
end

# ------------------------------------------------------------------ 5. lead fields
G5 = Dict(ratio => leadfield_sphere(model(ratio), E, S5, nrm5) for ratio in (SKULL_RATIO, MISMATCH_RATIO))
say("$(elapsed()) inverse lead fields $(size(G5[SKULL_RATIO]))")
G6 = Dict{Float64,Matrix{Float64}}()
for ratio in (SKULL_RATIO, MISMATCH_RATIO)
    G6[ratio] = leadfield_sphere(model(ratio), E, S6, nrm6)
    say("$(elapsed()) data lead field (skull ratio $ratio)")
end

# ------------------------------------------------------------------ 6. patches
# Centres: cortical ico-6 vertices that are not ico-5 vertices (so never an inverse source), drawn with
# probability proportional to area6, without replacement (a centre drawn twice is drawn again). Each
# patch grows from its centre along the ico-7 mid-gray surface (Dijkstra) until it holds 10 cm2; its
# sources are the cortical ico-6 vertices it reached.
rng = Xoshiro(20261215)
cand = [k for k in cortex6 if vert6[k] > N5]
NPATCH <= length(cand) || error("NEUROOS_NPATCH must be at most $(length(cand))")
wcand = area6[cand]
cw, wsum = cumsum(wcand), sum(wcand)
centres = Int[]
while length(centres) < NPATCH
    k = cand[min(searchsortedfirst(cw, rand(rng) * wsum), length(cand))]
    k in centres || push!(centres, k)
end
function grow(k)
    h, v = hemi6[k], vert6[k]
    reached = sort!(collect(geodesic_distances(adj7[h], v; maxdist=PATCH_MAXDIST)); by=x -> (x[2], x[1]))
    members, acc = Int[], 0.0
    for (u, _) in reached
        u <= N6 && iscortex(labels7[h][u]) && push!(members, (h - 1) * N6 + u)
        acc += a7[h][u]
        acc >= PATCH_AREA && break
    end
    return members
end
patches = Vector{Vector{Int}}(undef, NPATCH)
Threads.@threads for p in 1:NPATCH
    patches[p] = grow(centres[p])
end
depths = [distance_to(pos6w[k:k, :], skin)[1] for k in centres]     # mm from the white surface to the scalp
depth5 = distance_to(pos5, skin)
say(@sprintf("%s %d patches, %d to %d data sources each", elapsed(), NPATCH,
             minimum(length.(patches)), maximum(length.(patches))))

# distances (mm, true anatomy) from every inverse source to every patch
Dist = Matrix{Float32}(undef, size(pos5, 1), NPATCH)
for p in 1:NPATCH
    Dist[:, p] = distance_to(pos5, pos6w[patches[p], :])
end
say("$(elapsed()) patch distances")

MODE == :simulation && open(joinpath(OUT, "patches.tsv"), "w") do pio
    println(pio, "patch\tcentre_ico6\themi\tregion\tlobe\tdepth_mm\tn_sources")
    for p in 1:NPATCH
        k = centres[p]
        @printf(pio, "%d\t%d\t%s\t%s\t%s\t%.2f\t%d\n", p, k, HEMIS[hemi6[k]], reg6[k],
                get(LOBE, reg6[k], "none"), depths[p], length(patches[p]))
    end
end

# ------------------------------------------------------------------ 6b. optional: one example patch
# (correct head model, SNR 3, the same noise draw as the main run), sLORETA from three layouts with
# the lambda^2 the main run of the same NEUROOS_LAMBDA uses, written per inverse source for brain maps.
if MODE == :example
    p = EXAMPLE
    G = G6[SKULL_RATIO]; Gc = G[:, cortex6]
    Craw = Gc * (area6[cortex6] .* permutedims(Gc))
    sw = (1 / 9) * tr(avgref(19) * Craw[r1020, r1020] * avgref(19)) / 18
    Craw += sw * I
    noise_tr = tr(avgref(19) * Craw[r1020, r1020] * avgref(19))
    nrng = Xoshiro(7)
    Nz = Gc * (sqrt.(area6[cortex6]) .* randn(nrng, length(cortex6), NPATCH)) .+ sqrt(sw) .* randn(nrng, size(G, 1), NPATCH)
    Ys = reduce(hcat, (G[:, patches[q]] * area6[patches[q]] for q in 1:NPATCH))   # all patches, for lambda^2
    sig = [norm(avgref(19) * Ys[r1020, q]) for q in 1:NPATCH]
    y = 3.0 * sqrt(noise_tr) / sig[p] .* Ys[:, p] .+ Nz[:, p]
    cols = Dict{String,Vector{Float64}}()
    for (mname, rows, T) in MONTAGES
        mname in ("10-20", "IFCN-25", "HD-256") || continue
        Cm = T * Craw[rows, rows] * T'
        l2 = layout_lambda2(Cm, T * Ys[rows, :], noise_tr, sig)[3.0]
        K = inverse_kernel(T * G5[SKULL_RATIO][rows, :], Cm; method = :sLORETA, lambda2 = l2, tol = ELORETA_TOL)
        cols[mname] = K * (T * y[rows])
        say(@sprintf("example patch %d (%s %s): %s lambda2 %s, peak %.1f mm from the patch", p, HEMIS[hemi6[centres[p]]],
                     reg6[centres[p]], mname, round(l2; sigdigits = 4), Dist[argmax(abs.(cols[mname])), p]))
    end
    inpatch = Set(patches[p])
    out = joinpath(OUT, "example_patch_$(p).tsv")
    open(out, "w") do io
        println(io, "hemi\tvertex\tin_patch\tsLORETA_10-20\tsLORETA_IFCN-25\tsLORETA_HD-256")
        for (j, k) in enumerate(cortex5)
            hi = (k - 1) ÷ N5 + 1; v = k - (hi - 1) * N5
            @printf(io, "%s\t%d\t%d\t%.6g\t%.6g\t%.6g\n", HEMIS[hi], v, ((hi - 1) * N6 + v) in inpatch,
                    cols["10-20"][j], cols["IFCN-25"][j], cols["HD-256"][j])
        end
    end
    say("$(elapsed()) wrote $out")
    close(LOG)
    exit(0)
end

# ------------------------------------------------------------------ 7. simulate and invert
# For each head model the data are the patch signals plus one fixed noise draw: every cortical source
# of the data grid active independently with variance proportional to its area, plus sensor noise of
# one ninth of that power on the 10-20 average reference. The noise covariance is known exactly. Each
# patch signal is scaled to the given amplitude SNR on the 10-20 average reference, so all layouts see
# the same physical source and noise.
io = open(joinpath(OUT, "results.tsv"), "w")
println(io, "head_model\tmontage\tsnr\tmethod\tpatch\themi\tlobe\tregion\tbasal_temporal\tdepth_mm\tdmin_mm\tsd_mm\t",
        "in_patch\themi_ok\tlobe_ok\tpeak\tpeak_region\tpeak_depth_mm")
# head models: (name, skull ratio of the data, skull ratio of the inverse)
const CONDITIONS = [("matched", SKULL_RATIO, SKULL_RATIO), ("mismatched", MISMATCH_RATIO, SKULL_RATIO),
                    ("matched25", MISMATCH_RATIO, MISMATCH_RATIO)]
for (cond, ratio_data, ratio_inv) in CONDITIONS
    G = G6[ratio_data]
    Gc = G[:, cortex6]
    Cb = Gc * (area6[cortex6] .* permutedims(Gc))      # background activity of the whole cortex
    tr1020 = tr(avgref(19) * Cb[r1020, r1020] * avgref(19))
    sw = (1 / 9) * tr1020 / 18                         # sensor noise: 10% of the 10-20 total
    Craw = Cb + sw * I
    noise_tr = tr(avgref(19) * Craw[r1020, r1020] * avgref(19))
    Ys = reduce(hcat, (G[:, patches[p]] * area6[patches[p]] for p in 1:NPATCH))
    nrng = Xoshiro(7)                                  # same background activity in both head models
    Nz = Gc * (sqrt.(area6[cortex6]) .* randn(nrng, length(cortex6), NPATCH)) .+ sqrt(sw) .* randn(nrng, size(G, 1), NPATCH)
    Gc = nothing
    sig = [norm(avgref(19) * Ys[r1020, p]) for p in 1:NPATCH]
    say("$(elapsed()) [$cond] signals and noise ready")
    for (mname, rows, T) in MONTAGES
        Gm = T * G5[ratio_inv][rows, :]
        Cm = T * Craw[rows, rows] * T'
        lam = layout_lambda2(Cm, T * Ys[rows, :], noise_tr, sig)
        LAMBDA_MODE == "whitened" &&
            say("$(elapsed()) [$cond] $mname lambda2 " * join(("SNR $(s): $(round(lam[s]; sigdigits = 4))" for s in SNRS), ", "))
        for method in METHODS
            Ks = Dict(l2 => inverse_kernel(Gm, Cm; method, lambda2 = l2, tol = ELORETA_TOL)
                      for l2 in unique(values(lam)))
            for snr in SNRS
                K = Ks[lam[snr]]
                scale = isinf(snr) ? ones(NPATCH) : snr * sqrt(noise_tr) ./ sig
                Y = T * (Ys[rows, :] .* scale' .+ (isinf(snr) ? 0.0 : 1.0) .* Nz[rows, :])
                X = K * Y
                for p in 1:NPATCH
                    x = view(X, :, p); d = view(Dist, :, p)
                    kmax = argmax(abs.(x))
                    dmin = d[kmax]
                    sd = spatial_dispersion(x, d)
                    k = centres[p]
                    @printf(io, "%s\t%s\t%s\t%s\t%d\t%s\t%s\t%s\t%d\t%.2f\t%.4f\t%.2f\t%d\t%d\t%d\t%d\t%s\t%.2f\n",
                            cond, mname, isinf(snr) ? "inf" : string(Int(snr)), method, p,
                            HEMIS[hemi6[k]], get(LOBE, reg6[k], "none"), reg6[k],
                            reg6[k] in BASAL_TEMPORAL, depths[p], dmin, sd, dmin == 0,
                            hemi5[kmax] == hemi6[k], lobe5[kmax] == get(LOBE, reg6[k], "none"),
                            kmax, reg5[kmax], depth5[kmax])
                end
            end
        end
        say("$(elapsed()) [$cond] $mname done")
    end
end
close(io)
say("$(elapsed()) finished: $(joinpath(OUT, "results.tsv"))")
close(LOG)
