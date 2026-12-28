# SPDX-License-Identifier: AGPL-3.0-or-later
# The two figures of the OHBM 2027 abstract, as SVG, without captions.
#
#   julia --project=. scripts/ohbm_figures.jl <fsaverage folder> <whitened run> <nominal run> <example tsv> <output folder>
#
# <whitened run>, <nominal run>: simulate.jl output folders, run with NEUROOS_LAMBDA=whitened and
#   with the default lambda, with the same number of patches, each summarized by summarize.jl.
# <example tsv>: the example_patch_<n>.tsv that simulate.jl writes, with its example_patch_<n>.log,
#   when run with NEUROOS_LAMBDA=whitened and NEUROOS_EXAMPLE=<n> (37 in the abstract; another patch
#   is drawn with a note). Its log must show a finished run with the whitened run's number of
#   patches and lambda2, the table one row per inverse source, and its sLORETA peaks the ones
#   results.tsv of the whitened run gives for patch n: both use the same lambda2 and the same noise.
# All inputs are read and checked before anything is written; inputs that do not belong together
# are refused.
# Writes ohbm_fig1.svg (620 x 600 units) and ohbm_fig2.svg (620 x 610) in <output folder>, both or
# neither. Rendered at 1.6x, 992 pixels wide, they are the submitted images apart from one corrected
# label (MATCH_REPORT.md).
#
# Figure 1: % of the sources whose estimate peaks within 10 mm, SNR 3, correct head model, for five
#   methods and six layouts. A: lambda2 matched to each layout (whitened run). B: fixed at 1/9
#   (nominal run).
# Figure 2: A, the example source and its sLORETA maps from three layouts on the inflated template
#   seen from below, each map shown where it reaches half its maximum. B, as Figure 1A for the
#   basal temporal sources only (whitened run).
using NeuroOS
using Printf
include(joinpath(@__DIR__, "svgplot.jl"))
using .SVGPlot

const USAGE = "usage: julia --project=. scripts/ohbm_figures.jl <fsaverage folder> <whitened run> <nominal run> <example tsv> <output folder>"
fail(msg) = (println(stderr, msg); exit(1))
length(ARGS) == 5 || fail(USAGE)
const FS, WHI, NOM, EXAMPLE, OUT = ARGS

const W = 620
const MONT = ["10-20 bipolar", "10-20", "IFCN-25", "10-10-64", "HD-128", "HD-256"]
const GROUPS = ["10-20\nbipolar\n18 ch", "10-20\n19 ch", "IFCN\n25 ch", "10-10\n64 ch", "HD\n128 ch", "HD\n256 ch"]
const METH = ["MNE", "dSPM", "sLORETA", "eLORETA", "dipole_scan"]
const SLAB = ["MNE", "dSPM", "sLORETA", "eLORETA", "dipole scan"]
const EXLAY = [("10-20", "10-20 (19)"), ("IFCN-25", "IFCN (25)"), ("HD-256", "HD (256)")]   # Figure 2A maps
const BTLAY = [("10-20", "10-20 (19)"), ("IFCN-25", "IFCN (25)"), ("10-10-64", "10-10 (64)"), ("HD-256", "HD (256)")]
const N5 = 10242            # ico-5 vertices per hemisphere: the inverse sources
const GAP = 6.0             # mm between the inflated hemispheres (the figure toolkit's default)

# ------------------------------------------------------------------ 1. check and read the inputs
for (dir, mode) in ((WHI, "whitened"), (NOM, "nominal"))
    isdir(dir) || fail("$dir is not a folder: give the simulate.jl output folders")
    log = joinpath(dir, "run.log")
    isfile(log) || fail("run.log not found in $dir: give a folder that simulate.jl wrote")
    l1 = readline(log)
    occursin("simulation, lambda $mode,", l1) ||
        fail("$dir is not the lambda $mode run (its run.log starts \"$l1\"): give the NEUROOS_LAMBDA=whitened run first, then the nominal run")
    isfile(joinpath(dir, "summary.tsv")) || fail("summary.tsv not found in $dir: run julia --project=. scripts/summarize.jl $dir first")
end
isfile(joinpath(WHI, "results.tsv")) || fail("results.tsv not found in $WHI")
isfile(OUT) && fail("$OUT is a file: give a folder for the figures")
for f in (joinpath(OUT, "ohbm_fig1.svg"), joinpath(OUT, "ohbm_fig2.svg"))
    isdir(f) && fail("$f is a folder: move it away or give another output folder")
end
# The number of patches a run or an example was made with, from the first line of its log
function npatches(log)
    m = match(r", (\d+) patches,", readline(log))
    m === nothing && fail("$log: its first line does not give the number of patches; give a log that simulate.jl wrote")
    return parse(Int, m[1])
end
const NPATCH = npatches(joinpath(WHI, "run.log"))
let n = npatches(joinpath(NOM, "run.log"))
    n == NPATCH || fail("the whitened run in $WHI has $NPATCH patches and the nominal run in $NOM has $n: give two runs with the same number of patches (1000 in the abstract)")
end

# summary.tsv gives percentages to one decimal. Of n sources, the exact value is 100 k / n for the
# count k that prints as that value (one k for n up to 1000). Figure 2B's bars are drawn from the
# printed values, as in the submitted figure, and labelled with the exact ones, so that a label is
# rounded once (59 of 96 = 61.46 % prints as 61.5, which would round again to 62).
function exact_pct(p, n)
    k = round(Int, p * n / 100)
    return @sprintf("%.1f", 100k / n) == @sprintf("%.1f", p) ? 100k / n : p
end
# summary.tsv: (montage, method, subset) -> (% within 10 mm, number of sources), SNR 3, correct head model
function load_summary(dir)
    f = joinpath(dir, "summary.tsv")
    again = "run julia --project=. scripts/summarize.jl $dir again"
    lines = readlines(f)
    hdr = isempty(lines) ? SubString{String}[] : split(lines[1], '\t')
    need = ["head_model", "montage", "snr", "method", "subset", "n", "pct_within_10mm"]
    all(in(hdr), need) || fail("$f is empty or does not start with its header line ($(join(need, ", ")), ...): $again")
    col = Dict(h => i for (i, h) in enumerate(hdr))
    D = Dict{NTuple{3,String},Tuple{Float64,Int}}()
    for (j, l) in enumerate(lines[2:end])
        x = split(l, '\t')
        length(x) == length(hdr) || fail("$f, line $(j + 1): $(length(x)) columns instead of $(length(hdr)): $again")
        x[col["head_model"]] == "matched" && x[col["snr"]] == "3" || continue
        p, n = tryparse(Float64, x[col["pct_within_10mm"]]), tryparse(Int, x[col["n"]])
        p !== nothing && n !== nothing && n > 0 || fail("$f, line $(j + 1): pct_within_10mm or n is not a number: $again")
        D[(x[col["montage"]], x[col["method"]], x[col["subset"]])] = (p, n)
    end
    return D
end
const SW, SN = load_summary(WHI), load_summary(NOM)
function row(D, dir, m, me, sub)
    haskey(D, (m, me, sub)) || fail("$(joinpath(dir, "summary.tsv")) has no row for $m, $me, $sub (SNR 3, correct head model)")
    return D[(m, me, sub)]
end
pct(D, dir, m, me, sub) = row(D, dir, m, me, sub)[1]
# Every value both figures draw, looked up before anything is written
const V1 = [[pct(D, dir, m, me, "all") for m in MONT, me in METH] for (D, dir) in ((SW, WHI), (SN, NOM))]
const V2 = [pct(SW, WHI, m, me, "basal_temporal") for me in METH, (m, _) in BTLAY]
const X2 = [exact_pct(row(SW, WHI, m, me, "basal_temporal")...) for me in METH, (m, _) in BTLAY]   # what the labels print
const NBT = row(SW, WHI, "10-20", "MNE", "basal_temporal")[2]

# The example: patch number from the file name, made with the whitened lambda2 (its log says so),
# and the whitened run's sLORETA rows of that patch
mm = match(r"^example_patch_(\d+)\.tsv$", basename(EXAMPLE))
mm === nothing && fail("$EXAMPLE: name the example file example_patch_<n>.tsv, as simulate.jl writes it with NEUROOS_EXAMPLE=<n>")
const PATCH = mm[1]
const HOWTO = "make it with simulate.jl, NEUROOS_LAMBDA=whitened and NEUROOS_EXAMPLE=$PATCH (see README)"
isfile(EXAMPLE) || fail("$EXAMPLE not found: $HOWTO")
const EXLOG = EXAMPLE[1:end-4] * ".log"
isfile(EXLOG) || fail("$EXLOG not found: simulate.jl writes it next to the example; $HOWTO")
let l1 = readline(EXLOG)
    occursin("(sLORETA, lambda whitened)", l1) ||
        fail("$EXAMPLE was not made with the whitened lambda2 of Figure 2B (its log starts \"$l1\"): $HOWTO")
end
# ... with as many patches as the runs, by a run that finished (its log ends by naming the table,
# which simulate.jl removes when it starts), and with the whitened run's lambda2 for each layout
let n = npatches(EXLOG)
    n == NPATCH || fail("$EXAMPLE was made with $n patches and the whitened run in $WHI with $NPATCH: $HOWTO, and the run's NEUROOS_NPATCH")
end
const EXL = readlines(EXLOG)
let w = match(r"\] wrote (.+)$", last(EXL))
    w === nothing && fail("$EXLOG does not end with the line that names the table it wrote: that example run did not finish, so $EXAMPLE may be incomplete or older than its log; $HOWTO")
    last(split(w[1], r"[/\\]")) == basename(EXAMPLE) ||
        fail("$EXAMPLE does not match its log, which says the run wrote $(w[1]): $HOWTO")
end
let lw = Dict{String,Float64}(), le = Dict{String,Float64}()
    for l in eachline(joinpath(WHI, "run.log"))
        m = match(r"\[matched\] (.+) lambda2 SNR .*SNR 3\.0: ([^,]+),", l)
        m === nothing || (lw[m[1]] = parse(Float64, m[2]))
    end
    for l in EXL
        m = match(r"^example patch \d+ \(.*\): (.+) lambda2 ([^,]+), peak", l)
        m === nothing || (le[m[1]] = parse(Float64, m[2]))
    end
    for (m, _) in EXLAY
        haskey(lw, m) || fail("$(joinpath(WHI, "run.log")) has no lambda2 line for $m with the correct head model: give the complete whitened run")
        haskey(le, m) || fail("$EXLOG has no lambda2 line for $m: $HOWTO")
        isapprox(le[m], lw[m]; rtol = 1e-3) ||
            fail("$EXAMPLE was made with lambda2 $(le[m]) for $m, the whitened run in $WHI with $(lw[m]): $HOWTO, with the run's settings")
    end
end
const NSRC = let m = match(r"sources: (\d+) inverse", join(EXL, "\n"))
    m === nothing && fail("$EXLOG does not give the number of inverse sources: $HOWTO")
    parse(Int, m[1])
end
res = Dict{String,Dict{String,String}}()
let hdr = nothing, ix = Dict{String,Int}()
    for l in eachline(joinpath(WHI, "results.tsv"))
        if hdr === nothing
            hdr = split(l, '\t')
            ix = Dict(String(h) => i for (i, h) in enumerate(hdr))
            continue
        end
        startswith(l, "matched\t") || continue
        f = split(l, '\t')
        f[ix["snr"]] == "3" && f[ix["method"]] == "sLORETA" && f[ix["patch"]] == PATCH || continue
        res[f[ix["montage"]]] = Dict(String(h) => String(x) for (h, x) in zip(hdr, f))
    end
end
for (m, _) in EXLAY
    haskey(res, m) || fail("$(joinpath(WHI, "results.tsv")) has no sLORETA row for patch $PATCH with $m (SNR 3, correct head model)")
end

lines = readlines(EXAMPLE)
cols = split(lines[1], '\t')
need = ["hemi", "vertex", "in_patch", ("sLORETA_$m" for (m, _) in EXLAY)...]
all(in(cols), need) || fail("$EXAMPLE: expected the columns $(join(need, ", "))")
length(lines) - 1 == NSRC || fail("$EXAMPLE has $(length(lines) - 1) rows, but the example run had $NSRC inverse sources: the file is incomplete or damaged; $HOWTO")
ci = Dict(c => i for (i, c) in enumerate(cols))
truth = (fill(NaN, N5), fill(NaN, N5))           # 0.8 in the source (orange), NaN elsewhere
est = Dict(m => (fill(NaN, N5), fill(NaN, N5)) for (m, _) in EXLAY)
peak = Dict(m => (0, 0.0) for (m, _) in EXLAY)   # (row, |value|) of the largest |value|
for (j, l) in enumerate(lines[2:end])
    f = split(l, '\t')
    length(f) == length(cols) || fail("$EXAMPLE, row $(j + 1): $(length(f)) columns instead of $(length(cols)): the file is incomplete or damaged; $HOWTO")
    h = f[ci["hemi"]] == "lh" ? 1 : f[ci["hemi"]] == "rh" ? 2 : fail("$EXAMPLE, row $(j + 1): hemi must be lh or rh")
    v = something(tryparse(Int, f[ci["vertex"]]), 0)
    1 <= v <= N5 || fail("$EXAMPLE, row $(j + 1): vertex must be 1 to $N5")
    f[ci["in_patch"]] == "1" && (truth[h][v] = 0.8)
    for (m, _) in EXLAY
        x = tryparse(Float64, f[ci["sLORETA_$m"]])
        x === nothing && fail("$EXAMPLE, row $(j + 1): sLORETA_$m is not a number: the file is incomplete or damaged; $HOWTO")
        est[m][h][v] = x
        abs(x) > peak[m][2] && (peak[m] = (j, abs(x)))
    end
end
for (m, _) in EXLAY
    k = parse(Int, res[m]["peak"])
    peak[m][1] == k || fail("$EXAMPLE does not match patch $PATCH of the whitened run in $WHI: its sLORETA peak with $m is source $(peak[m][1]), results.tsv has source $k")
end

# A map is shown where |estimate| reaches half its maximum, as |estimate| / maximum
shown(m) = Tuple([isfinite(x) && abs(x) / peak[m][2] >= 0.5 ? abs(x) / peak[m][2] : NaN for x in hv] for hv in est[m])
# Each map's label: how far its peak lies from the source (results.tsv's dmin_mm)
const PEAKLAB = Dict(map(EXLAY) do (m, _)
    x = get(res[m], "dmin_mm", "")
    d = tryparse(Float64, x)
    d !== nothing && isfinite(d) && d >= 0 ||
        fail("$(joinpath(WHI, "results.tsv")): dmin_mm of patch $PATCH with $m (sLORETA, SNR 3) is \"$x\", not a distance: the file is damaged; make the whitened run again")
    return m => (d == 0 ? "peak in source" : @sprintf("peak %d mm away", max(1, round(Int, d))))
end)
hemi = Dict("lh" => "left", "rh" => "right")[res["10-20"]["hemi"]]
region = res["10-20"]["region"]
PATCH == "37" || println("note: the abstract's Figure 2A shows patch 37; this one shows patch $PATCH ($hemi $region)")

for h in ("lh", "rh")
    f = joinpath(FS, "surf", "$h.inflated")
    isfile(f) || fail("$f not found: get the template with scripts/fetch_fsaverage.jl")
end
Vl, Fl = read_surf(joinpath(FS, "surf", "lh.inflated"))
Vr, Fr = read_surf(joinpath(FS, "surf", "rh.inflated"))
size(Vl, 1) == size(Vr, 1) == 163842 || fail("$FS: the inflated surfaces are not ico-7 fsaverage surfaces")
ico5(F) = coarsen_faces(coarsen_faces(F, 40962), N5)   # ico-7 -> ico-6 -> ico-5 faces
VB, FB, _ = join_hemis(Vl[1:N5, :], ico5(Fl), zeros(N5), Vr[1:N5, :], ico5(Fr), zeros(N5); gap = GAP)

# ------------------------------------------------------------------ 2. Figure 1
const FIG1 = let s = SVG(W, 600)
    for (k, title) in enumerate(("A λ² matched to each layout", "B λ² fixed at 1/9"))
        bar_chart!(s; x0 = 0, y0 = (k - 1) * 300, w = W, h = 296, groups = GROUPS, series = SLAB, values = V1[k],
                   ylim = (0, 100), ylabel = "% within 10 mm", legend = k == 1, title = title, fontsize = 12)
    end
    s
end

# ------------------------------------------------------------------ 3. Figure 2
const FIG2 = let s = SVG(W, 610)
    text!(s, 12, 20, "A Example: one $hemi $region source, sLORETA"; size = 14, weight = :bold)
    panels = [("True source", "", truth); [(lab, PEAKLAB[m], shown(m)) for (m, lab) in EXLAY]]
    pw, ph, top = (W - 24) / 4, 170.0, 58.0
    sc = brain_fit_scale(VB, pw, ph)
    for (k, (lab, sub, (l, r))) in enumerate(panels)
        x = 12 + (k - 1) * pw
        text!(s, x + pw / 2, top - 18, lab; size = 13, anchor = :middle, weight = :bold)
        isempty(sub) || text!(s, x + pw / 2, top - 3, sub; size = 12, anchor = :middle)
        brain_svg!(s, VB, FB, [l; r]; x0 = x, y0 = top, w = pw, h = ph, clim = (0.5, 1.0), scale = sc)
        text!(s, x + 8, top + ph - 4, "R"; size = 11)
        text!(s, x + pw - 8, top + ph - 4, "L"; size = 11, anchor = :end)
    end
    colorbar!(s; x0 = (W - 220) / 2, y0 = top + ph + 6, w = 220, h = 10, clim = (0.5, 1.0),
              label = "estimate / maximum (shown above 0.5)", fontsize = 11, labelsize = 12)
    bar_chart!(s; x0 = 0, y0 = 300, w = W, h = 306, groups = SLAB, series = last.(BTLAY), values = V2,
               ylim = (0, 100), value_labels = true, label_values = X2, ylabel = "% within 10 mm",
               title = "B All $NBT basal temporal sources", fontsize = 12)
    s
end

# ------------------------------------------------------------------ 4. write both
# Both drawings are complete before either file is written. Each goes to a temporary file first and
# then takes its place, so that a write that fails leaves the folder's earlier figures as they were.
let names = ("ohbm_fig1.svg", "ohbm_fig2.svg"), parts = [joinpath(OUT, ".$n.part") for n in names], done = 0
    try
        mkpath(OUT)
        write(parts[1], svg_string(FIG1))
        write(parts[2], svg_string(FIG2))
        for (part, n) in zip(parts, names)
            mv(part, joinpath(OUT, n); force = true)
            done += 1
        end
    catch e
        foreach(part -> isfile(part) && rm(part), parts)
        e isa InterruptException && rethrow()
        fail("could not write $(names[done + 1]) in $OUT ($(sprint(showerror, e)))" *
             (done == 1 ? ": ohbm_fig1.svg there is new, ohbm_fig2.svg is not" : "; nothing was replaced") *
             ". Close any program that has the figures open, then run the script again.")
    end
end
println("wrote ohbm_fig1.svg and ohbm_fig2.svg in ", OUT)
