# SPDX-License-Identifier: AGPL-3.0-or-later
# Compare a nominal and a whitened run of simulate.jl with the numbers recovered from the original
# 0.1.0 runs and with every number in the submitted OHBM 2027 abstract.
#
#   julia --project=. scripts/compare_ohbm.jl <nominal run> <whitened run> <targets folder> <output folder>
#
# <targets folder> is scripts/targets: the original runs' per-cell printouts (nominal and whitened)
# and the whitened run's logged lambda^2 lines. Writes match_cells.tsv (every compared table cell) to
# <output folder> and prints the comparison. The last line is the verdict:
#   PASS (exact)        every check equals the original (table cells within 0.1)
#   PASS (statistical)  geometry, patch sample and lambda^2 equal, every table cell within two
#                       binomial SE, but some checks not exact (listed above the verdict)
#   FAIL                anything else (the exit code is then 1)
#
# The original nominal printout was made when dmin was still written with 2 decimals, so nominal
# cells count a source as within 10 mm when dmin rounded to 2 decimals is <= 10; the whitened run
# already wrote 4 decimals, like this version.
using Printf, Statistics

length(ARGS) == 4 ||
    error("usage: julia --project=. scripts/compare_ohbm.jl <nominal run> <whitened run> <targets folder> <output folder>")
const NOM, WHI, TGT, OUTDIR = ARGS
const METHODS = ["MNE", "dSPM", "sLORETA", "eLORETA", "dipole_scan"]
const DIGITS = Dict("nominal" => 2, "whitened" => 4)

# Every check is counted. A "hard" difference fails the comparison: the run's mode, geometry, patch
# sample, a lambda^2 value, or a table cell beyond two binomial SE. A "soft" one (a cell beyond 0.1
# but within two SE, a median, a peak depth, a noiseless result, patch 37, an abstract number) only
# makes the match statistical instead of exact.
const TALLY = Dict("checks" => 0, "hard" => 0, "soft" => 0)
tally!(ok::Bool, kind::String) = (TALLY["checks"] += 1; ok || (TALLY[kind] += 1); ok)

# run.log of a run folder; its first line must name a 1000-patch simulation in the expected mode
function runlog(dir, mode)
    f = joinpath(dir, "run.log")
    isfile(f) || error("$f not found: simulate.jl writes it; run simulate.jl into $dir again")
    log = readlines(f)
    line1 = isempty(log) ? "(empty log)" : log[1]
    ok = tally!(occursin("simulation, lambda $mode, 1000 patches", line1), "hard")
    println("  ", ok ? "same " : "DIFFERS ", dir, ": ", line1)
    ok || println("    expected a 1000-patch simulation with lambda $mode (was NEUROOS_LAMBDA or NEUROOS_NPATCH left set?)")
    return log
end

struct Row
    patch::Int
    basal::Bool
    dmin::Float64
    inpatch::Bool
    depth::Float64
    peak_depth::Float64
    peak_region::String
end

function load_results(dir)
    f = joinpath(dir, "results.tsv")
    isfile(f) || error("$f not found: run simulate.jl first")
    R = Dict{NTuple{4,String},Vector{Row}}()
    open(f) do io
        hdr = split(readline(io), '\t')
        col = Dict(h => i for (i, h) in enumerate(hdr))
        for l in eachline(io)
            x = split(l, '\t')
            key = (String(x[col["head_model"]]), String(x[col["snr"]]), String(x[col["montage"]]), String(x[col["method"]]))
            push!(get!(R, key, Row[]),
                  Row(parse(Int, x[col["patch"]]), x[col["basal_temporal"]] == "1", parse(Float64, x[col["dmin_mm"]]),
                      x[col["in_patch"]] == "1", parse(Float64, x[col["depth_mm"]]),
                      parse(Float64, x[col["peak_depth_mm"]]), String(x[col["peak_region"]])))
        end
    end
    isempty(R) && error("$f has no result rows")
    return R
end

# per-cell targets: (head model, snr, montage, method) => (% within 10 mm all, % basal, n basal, median dmin)
function load_cells(file)
    T = Dict{NTuple{4,String},NTuple{4,Float64}}()
    hm = snr = ""
    cell = r"([0-9.]+)/\s*([0-9.]+)\(n(\d+)\)/\s*([0-9.]+)"
    for l in eachline(file)
        m = match(r"^== (\S+) snr=(\S+):", l)
        if m !== nothing
            hm, snr = m.captures
            continue
        end
        ms = collect(eachmatch(cell, l))
        (isempty(hm) || length(ms) != 5) && continue
        mont = strip(l[1:ms[1].offset-1])
        for (j, c) in enumerate(ms)
            T[(hm, snr, mont, METHODS[j])] = Tuple(parse.(Float64, (c[1], c[2], c[3], c[4])))
        end
    end
    isempty(T) && error("no table cells found in $file")
    return T
end

# one decimal as printed by the original ("%.1f" of the exact binary value: 7.65 prints as 7.7)
one_decimal(x) = parse(Float64, @sprintf("%.1f", x))
pct(v) = one_decimal(100 * count(v) / length(v))
within(r::Row, digits) = round(r.dmin; digits) <= 10

function compare_cells!(out, run, R, T, digits)
    counts = Dict(k => 0 for k in ("exact", "0.1", "2SE", "OUTSIDE", "median exact", "median 0.1", "median differs"))
    notexact = String[]
    for key in sort(collect(keys(T)))
        hm, snr, mont, meth = key
        haskey(R, key) || error("$run run has no rows for $key")
        rows = R[key]; bas = filter(r -> r.basal, rows)
        all_t, bas_t, nb, med_t = T[key]
        length(bas) == nb || error("$run $key: $(length(bas)) basal patches, the original had $(Int(nb))")
        got = (pct(within.(rows, digits)), pct(within.(bas, digits)))
        for (q, t, g, n) in (("pct_within_10mm_all", all_t, got[1], length(rows)), ("pct_within_10mm_basal", bas_t, got[2], nb))
            band = max(2 * sqrt(t * (100 - t) / n), 100 / n)        # two binomial SE, at least one patch
            d = g - t
            v = abs(d) < 0.05 ? "exact" : abs(d) <= 0.15 ? "0.1" : abs(d) <= band ? "2SE" : "OUTSIDE"
            counts[v] += 1
            v == "OUTSIDE" ? tally!(false, "hard") : tally!(v != "2SE", "soft")
            @printf(out, "%s\t%s\t%s\t%s\t%s\t%s\t%.1f\t%.1f\t%+.1f\t%.1f\t%s\n", run, hm, snr, mont, meth, q, t, g, d, band, v)
            v == "exact" || push!(notexact, @sprintf("  %-9s %-10s snr %-3s %-13s %-11s %-6s original %5.1f  rebuilt %5.1f  (%+.1f; 2SE %.1f) %s",
                                                      run, hm, snr, mont, meth, q == "pct_within_10mm_all" ? "all" : "basal", t, g, d, band, v))
        end
        med = one_decimal(median(round(r.dmin; digits) for r in rows))
        d = med - med_t
        v = abs(d) < 0.05 ? "median exact" : abs(d) <= 0.15 ? "median 0.1" : "median differs"
        counts[v] += 1
        tally!(v != "median differs", "soft")
        @printf(out, "%s\t%s\t%s\t%s\t%s\t%s\t%.1f\t%.1f\t%+.1f\t\t%s\n", run, hm, snr, mont, meth, "median_dmin", med_t, med, d, v)
        v == "median exact" || push!(notexact, @sprintf("  %-9s %-10s snr %-3s %-13s %-11s median original %5.1f  rebuilt %5.1f  (%+.1f)",
                                                         run, hm, snr, mont, meth, med_t, med, d))
    end
    return counts, notexact
end

function extras(run, R, file, digits)
    lines = readlines(file)
    n = 0; same = 0
    println("  peak depth (matched, SNR 3), original vs rebuilt mean peak depth and bias:")
    for l in lines
        m = match(r"^(.+?) (MNE|dSPM|sLORETA) peak depth mean ([0-9.]+) patch depth mean ([0-9.]+) diff (-?[0-9.]+)", l)
        m === nothing && continue
        rows = R[("matched", "3", m[1], m[2])]
        pd, dd = round(mean(r.peak_depth for r in rows); digits = 1), round(mean(r.depth for r in rows); digits = 1)
        bias = round(mean(r.peak_depth for r in rows) - mean(r.depth for r in rows); digits = 1)
        ok = tally!(pd == parse(Float64, m[3]) && bias == parse(Float64, m[5]), "soft")
        n += 1; same += ok
        ok || @printf("    %-13s %-8s original %s (bias %s), rebuilt %.1f (bias %.1f)\n", m[1], m[2], m[3], m[5], pd, bias)
    end
    println("    $same of $n equal to the printed digits")
    println("  noiseless (matched, SNR inf) % of peaks inside the patch:")
    n = 0; same = 0
    for l in lines
        m = match(r"^(.+?) \[('MNE.*)\]$", l)
        m === nothing && continue
        for c in eachmatch(r"'(\w+):([0-9.]+)'", m[2])
            g = pct([r.inpatch for r in R[("matched", "inf", m[1], c[1])]])
            n += 1; same += tally!(g == parse(Float64, c[2]), "soft")
            g == parse(Float64, c[2]) || @printf("    %-13s %-11s original %s, rebuilt %.1f\n", m[1], c[1], c[2], g)
        end
    end
    println("    $same of $n equal")
    println("  patch 37 (lh fusiform), sLORETA, matched, SNR 3:")
    for l in lines
        m = match(r"^(.+?) fusiform lh dmin ([0-9.]+) in_patch (\d) peak_region (\S+)", l)
        m === nothing && continue
        r = only(filter(x -> x.patch == 37, R[("matched", "3", m[1], "sLORETA")]))
        ok = tally!(@sprintf("%.*f", length(split(m[2], '.')[2]), r.dmin) == m[2] && r.peak_region == m[4], "soft")
        @printf("    %-13s original %7s mm (%s), rebuilt %7.*f mm (%s)%s\n", m[1], m[2], m[4], length(split(m[2], '.')[2]),
                r.dmin, r.peak_region, ok ? "" : "   DIFFERS")
    end
end

function fingerprints(dir, log)
    strip_t(l) = replace(l, r"^\[\s*\d+ s\] " => "")
    want = ["sphere centre (0.7, -18.9, 2.9) mm; radii brain 82.4, skull 94.5, scalp 97.9 mm",
            "452 electrode positions; landmark plane 26.4 degrees below the equator",
            "sources: 18742 inverse (ico-5 white), 74969 data (ico-6 mid-gray, 1287 cm^2 of cortex); clamped 0/0; outside inner skull 0/0",
            "inverse lead fields (452, 18742)",
            "1000 patches, 209 to 1131 data sources each"]
    for w in want
        println("  ", tally!(any(l -> strip_t(l) == w, log), "hard") ? "same " : "DIFFERS ", w)
    end
    P = readlines(joinpath(dir, "patches.tsv"))
    hdr = split(P[1], '\t'); col = Dict(h => i for (i, h) in enumerate(hdr))
    rows = split.(P[2:end], '\t')
    ns = [parse(Int, r[col["n_sources"]]) for r in rows]; dep = [parse(Float64, r[col["depth_mm"]]) for r in rows]
    got = @sprintf("patches %d median n_sources %.1f median depth %.2f min/max depth %.2f %.2f", length(rows), median(ns),
                   median(dep), extrema(dep)...)
    println("  ", tally!(got == "patches 1000 median n_sources 566.0 median depth 33.55 min/max depth 19.47 74.85", "hard") ?
                  "same " : "DIFFERS ", got)
    lobes = [r[col["lobe"]] for r in rows]; hemis = [r[col["hemi"]] for r in rows]
    lc = [count(==(l), lobes) for l in ("frontal", "parietal", "temporal", "occipital", "cingulate", "insula")]
    println("  ", tally!(lc == [369, 254, 192, 125, 39, 21], "hard") ? "same " : "DIFFERS ", "lobes ", join(lc, "/"),
            " (original 369/254/192/125/39/21)")
    hc = [count(==("lh"), hemis), count(==("rh"), hemis)]
    println("  ", tally!(hc == [516, 484], "hard") ? "same " : "DIFFERS ", "hemispheres ", join(hc, "/"), " (original 516/484)")
end

# a logged line that is missing from the rebuilt log counts as that many differing values
function lambdas(log, file)
    rx = r"\[(\w+)\] (.+?) lambda2 (.*)$"
    got = Dict((m[1], m[2]) => m[3] for m in (match(rx, l) for l in log) if m !== nothing)
    n = 0; same = 0
    for l in readlines(file)
        m = match(rx, l)
        m === nothing && continue
        g = get(got, (m[1], m[2]), "missing")
        have = split(g, ", ")
        for (i, a) in enumerate(split(m[3], ", "))
            n += 1; same += tally!(g != "missing" && i <= length(have) && have[i] == a, "hard")
        end
        g == m[3] || println("  DIFFERS [$(m[1])] $(m[2]): original $(m[3]); rebuilt $g")
    end
    println("  $same of $n logged values equal to the printed digits ($(length(got)) lines in the rebuilt log)")
end

# Every number of the submitted abstract that comes from the simulation: (claim, run, head model, snr,
# montage, method, subset, value as printed in the abstract)
const CLAIMS = [
    ("10-20 avg ref, sLORETA", "whitened", "matched", "3", "10-20", "sLORETA", :all, 78),
    ("10-20 avg ref, eLORETA", "whitened", "matched", "3", "10-20", "eLORETA", :all, 76),
    ("10-20 avg ref, dipole scan", "whitened", "matched", "3", "10-20", "dipole_scan", :all, 79),
    ("10-20 avg ref, MNE", "whitened", "matched", "3", "10-20", "MNE", :all, 34),
    ("10-20 avg ref, dSPM", "whitened", "matched", "3", "10-20", "dSPM", :all, 42),
    ("bipolar, sLORETA", "whitened", "matched", "3", "10-20 bipolar", "sLORETA", :all, 74),
    ("basal, 10-20, sLORETA", "whitened", "matched", "3", "10-20", "sLORETA", :basal, 79),
    ("basal, bipolar, sLORETA", "whitened", "matched", "3", "10-20 bipolar", "sLORETA", :basal, 73),
    ("IFCN, sLORETA", "whitened", "matched", "3", "IFCN-25", "sLORETA", :all, 85),
    ("64, sLORETA", "whitened", "matched", "3", "10-10-64", "sLORETA", :all, 92),
    ("256, sLORETA", "whitened", "matched", "3", "HD-256", "sLORETA", :all, 95),
    ("256, dipole scan", "whitened", "matched", "3", "HD-256", "dipole_scan", :all, 99),
    ("fixed lambda2: 64, sLORETA", "nominal", "matched", "3", "10-10-64", "sLORETA", :all, 82),
    ("fixed lambda2: 256, sLORETA", "nominal", "matched", "3", "HD-256", "sLORETA", :all, 75),
    ("basal, IFCN, sLORETA", "whitened", "matched", "3", "IFCN-25", "sLORETA", :basal, 97),
    ("basal, 64, sLORETA", "whitened", "matched", "3", "10-10-64", "sLORETA", :basal, 96),
    ("basal, 256, sLORETA", "whitened", "matched", "3", "HD-256", "sLORETA", :basal, 98),
    ("basal, 10-20, eLORETA", "whitened", "matched", "3", "10-20", "eLORETA", :basal, 80),
    ("basal, IFCN, eLORETA", "whitened", "matched", "3", "IFCN-25", "eLORETA", :basal, 95),
    ("basal, 64, eLORETA", "whitened", "matched", "3", "10-10-64", "eLORETA", :basal, 92),
    ("basal, 256, eLORETA", "whitened", "matched", "3", "HD-256", "eLORETA", :basal, 97),
    ("basal, IFCN, dipole scan", "whitened", "matched", "3", "IFCN-25", "dipole_scan", :basal, 96),
    ("basal, 64, dipole scan (98-99)", "whitened", "matched", "3", "10-10-64", "dipole_scan", :basal, 98),
    ("basal, 256, dipole scan (98-99)", "whitened", "matched", "3", "HD-256", "dipole_scan", :basal, 99),
    ("skull, correct model, 10-20, sLORETA", "whitened", "matched25", "3", "10-20", "sLORETA", :all, 81),
    ("skull, 80:1 model, 10-20, sLORETA", "whitened", "mismatched", "3", "10-20", "sLORETA", :all, 76),
    ("skull, correct model, 64, sLORETA", "whitened", "matched25", "3", "10-10-64", "sLORETA", :all, 95),
    ("skull, 80:1 model, 64, sLORETA", "whitened", "mismatched", "3", "10-10-64", "sLORETA", :all, 91)]

function claims(RS)
    n = 0
    for (txt, run, hm, snr, mont, meth, sub, v) in CLAIMS
        rows = RS[run][(hm, snr, mont, meth)]
        sub == :basal && (rows = filter(r -> r.basal, rows))
        g = pct(within.(rows, DIGITS[run]))
        ok = tally!(round(Int, g) == v, "soft")
        n += ok
        @printf("  %-4s %-38s abstract %3d%%  rebuilt %5.1f%%\n", ok ? "same" : "DIFF", txt, v, g)
    end
    println("  $n of $(length(CLAIMS)) abstract percentages reproduced")
    # Figure 2A's maps come from the example block (NEUROOS_EXAMPLE=37, NEUROOS_LAMBDA=whitened):
    # each layout's lambda^2 from the whitened run at SNR 3, with the same noise draw
    p37 = Dict(m => only(filter(r -> r.patch == 37, RS["whitened"][("matched", "3", m, "sLORETA")])).dmin
               for m in ("10-20", "IFCN-25", "HD-256"))
    ok = tally!(round(Int, p37["10-20"]) == 23 && p37["IFCN-25"] == 0 && p37["HD-256"] == 0, "soft")
    @printf("  %-4s Figure 2A (patch 37, whitened lambda2): 10-20 peak %.1f mm from the source (abstract: 23 mm); IFCN %.1f, HD-256 %.1f (abstract: inside)\n",
            ok ? "same" : "DIFF", p37["10-20"], p37["IFCN-25"], p37["HD-256"])
    b = Dict(m => mean(r.peak_depth - r.depth for r in RS["whitened"][("matched", "3", m, "dSPM")])
             for m in ("10-20 bipolar", "10-20", "IFCN-25"))
    @printf("  dSPM peaks too deep (abstract: 13-14 mm on average): bipolar %.1f, 10-20 %.1f, IFCN %.1f mm\n",
            b["10-20 bipolar"], b["10-20"], b["IFCN-25"])
end

println("== Runs (first line of each run.log)")
runlog(NOM, "nominal")
WLOG = runlog(WHI, "whitened")
mkpath(OUTDIR)
RS = Dict("nominal" => load_results(NOM), "whitened" => load_results(WHI))
println("\n== Geometry and patch fingerprints (whitened run log; the nominal run uses the same sections)")
fingerprints(WHI, WLOG)
println("\n== Whitened lambda^2, logged per head model and layout")
lambdas(WLOG, joinpath(TGT, "whitened_lambda2_log.txt"))
out = open(joinpath(OUTDIR, "match_cells.tsv"), "w")
println(out, "run\thead_model\tsnr\tmontage\tmethod\tquantity\toriginal\trebuilt\tdiff\tband_2se\tverdict")
for (run, file) in (("nominal", "nominal_sim_full2_recheck.txt"), ("whitened", "whitened_sim_full3_recheck.txt"))
    T = load_cells(joinpath(TGT, file))
    counts, notexact = compare_cells!(out, run, RS[run], T, DIGITS[run])
    println("\n== $run run: $(length(T)) layout x method cells, against the original run")
    @printf("  %% within 10 mm (all patches and basal temporal): %d exact, %d within 0.1, %d within two SE, %d outside\n",
            counts["exact"], counts["0.1"], counts["2SE"], counts["OUTSIDE"])
    @printf("  median Dmin: %d exact, %d within 0.1, %d differ\n", counts["median exact"], counts["median 0.1"], counts["median differs"])
    isempty(notexact) || println("  cells that are not exact:\n", join(notexact, "\n"))
    println("  extras ($run):")
    extras(run, RS[run], joinpath(TGT, file), DIGITS[run])
end
close(out)
println("\n== Numbers in the submitted abstract")
claims(RS)
println("\nwrote ", joinpath(OUTDIR, "match_cells.tsv"))
h, s, n = TALLY["hard"], TALLY["soft"], TALLY["checks"]
if h > 0
    println("FAIL: $h of $n checks differ beyond tolerance (the lines marked DIFFERS or OUTSIDE above)")
    exit(1)
elseif s > 0
    println("PASS (statistical): geometry, patch sample and lambda^2 equal and every table cell within two binomial SE; ",
            "$s of $n checks are not exact (listed above)")
else
    println("PASS (exact): all $n checks equal the original runs and the abstract")
end
