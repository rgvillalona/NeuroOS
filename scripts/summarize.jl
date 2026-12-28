# SPDX-License-Identifier: AGPL-3.0-or-later
# Tabulate the results.tsv written by simulate.jl.
#
#   julia --project=. scripts/summarize.jl <output folder of simulate.jl>
#
# Writes summary.tsv (one row per head model, layout, SNR, method and subset of patches) and
# summary.md (the main tables). Subsets: all patches, the basal temporal patches and each lobe.
# Dmin is the distance from the peak of the estimate to the nearest source of the true patch (0 when
# the peak lies inside it); a source counts as localized when Dmin <= 10 mm, using Dmin as printed in
# results.tsv.

using Printf, Statistics

length(ARGS) == 1 || error("usage: julia --project=. scripts/summarize.jl <output folder of simulate.jl>")
const OUT = ARGS[1]
const RES = joinpath(OUT, "results.tsv")
isfile(RES) || error("$RES not found; run scripts/simulate.jl first")
lines = filter(!isempty, readlines(RES))
length(lines) >= 2 || error("$RES has no result rows (did simulate.jl finish?)")
hdr = split(lines[1], '\t')
const COLS = ["head_model", "montage", "snr", "method", "patch", "basal_temporal", "lobe", "dmin_mm", "sd_mm",
              "in_patch", "hemi_ok", "lobe_ok"]
col = Dict(String(h) => i for (i, h) in enumerate(hdr))
for c in COLS
    haskey(col, c) || error("$RES has no column $c")
end
rows = [split(l, '\t') for l in lines[2:end]]
all(r -> length(r) == length(hdr), rows) || error("$RES has rows with the wrong number of fields")

firstseen(v) = unique(v)
const LOBES = ["frontal", "parietal", "temporal", "occipital", "cingulate", "insula"]
const SNR_ORDER = ["inf", "10", "3", "1"]
models = firstseen(r[col["head_model"]] for r in rows)
montages = firstseen(r[col["montage"]] for r in rows)
methods = firstseen(r[col["method"]] for r in rows)
snrs = filter(s -> any(r -> r[col["snr"]] == s, rows), vcat(SNR_ORDER, firstseen(r[col["snr"]] for r in rows)) |> unique)

insubset(r, s) = s == "all" || (s == "basal_temporal" ? r[col["basal_temporal"]] == "1" : r[col["lobe"]] == s)
num(r, c) = parse(Float64, r[col[c]])
flag(r, c) = r[col[c]] == "1"

groups = Dict{NTuple{4,String},Vector{Int}}()
for (i, r) in enumerate(rows)
    push!(get!(groups, (String(r[col["head_model"]]), String(r[col["montage"]]), String(r[col["snr"]]),
                        String(r[col["method"]])), Int[]), i)
end

stats = Dict{NTuple{5,String},NamedTuple}()
open(joinpath(OUT, "summary.tsv"), "w") do io
    println(io, "head_model\tmontage\tsnr\tmethod\tsubset\tn\tdmin_median\tdmin_q1\tdmin_q3\tdmin_mean\tsd_median\t",
            "pct_in_patch\tpct_within_10mm\tpct_hemisphere\tpct_lobe")
    for hm in models, mt in montages, s in snrs, me in methods
        idx = get(groups, (hm, mt, s, me), Int[])
        isempty(idx) && continue
        for sub in vcat(["all", "basal_temporal"], LOBES)
            rs = [rows[i] for i in idx if insubset(rows[i], sub)]
            isempty(rs) && continue
            d = [num(r, "dmin_mm") for r in rs]
            st = (n=length(rs), dmin_median=median(d), dmin_q1=quantile(d, 0.25), dmin_q3=quantile(d, 0.75),
                  dmin_mean=mean(d), sd_median=median(num(r, "sd_mm") for r in rs),
                  pct_in_patch=100 * mean(flag(r, "in_patch") for r in rs), pct_within_10mm=100 * mean(d .<= 10),
                  pct_hemisphere=100 * mean(flag(r, "hemi_ok") for r in rs), pct_lobe=100 * mean(flag(r, "lobe_ok") for r in rs))
            stats[(hm, mt, s, me, sub)] = st
            @printf(io, "%s\t%s\t%s\t%s\t%s\t%d\t%.2f\t%.2f\t%.2f\t%.2f\t%.2f\t%.1f\t%.1f\t%.1f\t%.1f\n", hm, mt, s, me, sub,
                    st.n, st.dmin_median, st.dmin_q1, st.dmin_q3, st.dmin_mean, st.sd_median, st.pct_in_patch,
                    st.pct_within_10mm, st.pct_hemisphere, st.pct_lobe)
        end
    end
end

const MODEL_TEXT = Dict("matched" => "correct head model (skull conductivity ratio 80 in data and inverse)",
                        "mismatched" => "data with skull ratio 25 inverted with ratio 80",
                        "matched25" => "data with skull ratio 25 inverted with ratio 25")
snrtext(s) = s == "inf" ? "no noise" : "SNR $s"
function table(io, hm, s, sub, title)
    any(haskey(stats, (hm, mt, s, me, sub)) for mt in montages, me in methods) || return
    n = maximum(stats[(hm, mt, s, me, sub)].n for mt in montages, me in methods if haskey(stats, (hm, mt, s, me, sub)))
    println(io, "\n### $title, $(get(MODEL_TEXT, hm, hm)), $(snrtext(s)) (n = $n)\n")
    println(io, "% of sources localized within 10 mm (median Dmin in mm)\n")
    println(io, "| Layout | ", join(methods, " | "), " |")
    println(io, "|---|", repeat("---|", length(methods)))
    for mt in montages
        cells = [haskey(stats, (hm, mt, s, me, sub)) ?
                 @sprintf("%.1f (%.1f)", stats[(hm, mt, s, me, sub)].pct_within_10mm, stats[(hm, mt, s, me, sub)].dmin_median) : "–"
                 for me in methods]
        println(io, "| ", mt, " | ", join(cells, " | "), " |")
    end
end

open(joinpath(OUT, "summary.md"), "w") do io
    println(io, "# Simulation summary\n")
    println(io, "Each patch is a 10 cm² cortical source. Noise: background activity of the whole cortex plus sensor noise, ",
            "the same for every layout. Regularization λ² as logged by simulate.jl: 1/SNR² (1/9 without noise) by default, ",
            "or per layout from the SNR of its whitened data with NEUROOS_LAMBDA=whitened. ",
            "Head models: matched = correct skull (ratio 80); mismatched = ratio-25 data inverted with ratio 80; ",
            "matched25 = the same ratio-25 data inverted with ratio 25.")
    for (hm, s) in (("matched", "3"), ("matched", "inf"), ("matched", "10"), ("matched", "1"), ("mismatched", "3"),
                    ("matched25", "3"), ("mismatched", "1"), ("matched25", "1"))
        table(io, hm, s, "all", "All patches")
    end
    for sub in vcat(["basal_temporal"], LOBES)
        table(io, "matched", "3", sub, sub == "basal_temporal" ? "Basal temporal patches" : "Patches in the $sub lobe")
    end
end
println("wrote $(joinpath(OUT, "summary.tsv")) ($(length(stats)) rows) and $(joinpath(OUT, "summary.md"))")
