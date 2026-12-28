# SPDX-License-Identifier: AGPL-3.0-or-later
# Minimal SVG drawing for the NeuroOS figure scripts: text, grouped bar charts, a colour bar and
# brain surfaces seen from below. Lengths are SVG user units; a 620-unit-wide figure rendered at
# 1.6x is 992 pixels wide. Text is set in Arial (Liberation Sans where Arial is missing).
module SVGPlot

using LinearAlgebra
using Printf
using NeuroOS: vertex_normals

export SVG, svg_string, save, text!, rect!, line!, hot, hexcolor, OKABE_ITO, nice_ticks,
       tick_labels, bar_chart!, colorbar!, coarsen_faces, join_hemis, brain_fit_scale, brain_svg!

const FONT = "Arial, Helvetica, 'Liberation Sans', sans-serif"
const INK = "#222222"      # titles and labels
const GREY = "#444444"     # tick and value labels
const AXIS = "#4d4d4d"     # axis lines, tick marks and the colour bar outline (measured on the submitted figures)
const GRID = "#e6e6e6"
# Okabe and Ito's colour-blind-safe palette (blue, orange, green, vermillion, sky blue, ...)
const OKABE_ITO = ["#0072b2", "#e69f00", "#009e73", "#d55e00", "#56b4e9", "#cc79a7", "#f0e442", "#000000"]

"""
    SVG(w, h)

An empty drawing `w` x `h` units on a white background. Draw with `text!`, `rect!`, `line!`,
`bar_chart!`, `colorbar!` and `brain_svg!`; get the document with `svg_string` or write it with `save`.
"""
mutable struct SVG
    w::Float64
    h::Float64
    body::IOBuffer
    ids::Int                 # gradients drawn so far, for unique ids
end
SVG(w::Real, h::Real) = SVG(w, h, IOBuffer(), 0)

# Shortest decimal form with at most two (num) or one (num1) decimals: 12.50 -> 12.5, 3.00 -> 3.
_trim(s) = (s = occursin('.', s) ? rstrip(rstrip(s, '0'), '.') : s; s == "-0" ? "0" : String(s))
num(x::Real) = _trim(@sprintf("%.2f", x))
num1(x::Real) = _trim(@sprintf("%.1f", x))
num3(x::Real) = _trim(@sprintf("%.3f", x))
# Text for XML: escaped, and characters XML 1.0 does not allow (control characters other than tab
# and line breaks, U+FFFE, U+FFFF, invalid UTF-8) replaced by U+FFFD.
_xmlchar(c::Char) = isvalid(c) && (c >= ' ' || c in ('\t', '\n', '\r')) && !(c in ('\ufffe', '\uffff')) ? c : '\ufffd'
xmlesc(s) = replace(map(_xmlchar, string(s)), "&" => "&amp;", "<" => "&lt;", ">" => "&gt;", "\"" => "&quot;")

"""
    svg_string(s::SVG) -> String

The SVG document.
"""
function svg_string(s::SVG)
    io = IOBuffer()
    w, h = num(s.w), num(s.h)
    print(io, "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"", w, "\" height=\"", h, "\" viewBox=\"0 0 ",
          w, " ", h, "\" font-family=\"", FONT, "\">\n")
    print(io, "<rect x=\"0\" y=\"0\" width=\"", w, "\" height=\"", h, "\" fill=\"#ffffff\"/>\n")
    write(io, take!(copy(s.body)))
    print(io, "</svg>\n")
    return String(take!(io))
end

"""
    save(s::SVG, path)

Write the document to `path`, creating its folder if needed.
"""
function save(s::SVG, path::AbstractString)
    mkpath(dirname(abspath(path)))
    write(path, svg_string(s))
    return path
end

# Text placed by its middle or its top has its baseline this many font sizes lower, as in the
# original figure code (the fractions are measured on the submitted figures; that code was not
# recovered).
const _MIDDLE, _TOP = 0.35, 0.765

"""
    text!(s, x, y, str; size=12, anchor=:start, valign=:baseline, weight=:normal, color="#222222", rotate=0)

Text at (x, y): `anchor` :start, :middle or :end; `valign` :baseline (y is the baseline), :middle
or :top (the text's middle or top is at y, its baseline 0.35 or 0.765 font sizes lower); `rotate`
in degrees about the baseline point.
"""
function text!(s::SVG, x::Real, y::Real, str; size::Real = 12, anchor::Symbol = :start, valign::Symbol = :baseline,
               weight::Symbol = :normal, color::AbstractString = INK, rotate::Real = 0)
    anchor in (:start, :middle, :end) || throw(ArgumentError("anchor must be :start, :middle or :end"))
    valign in (:baseline, :middle, :top) || throw(ArgumentError("valign must be :baseline, :middle or :top"))
    y += size * (valign == :middle ? _MIDDLE : valign == :top ? _TOP : 0.0)
    io = s.body
    print(io, "<text x=\"", num(x), "\" y=\"", num(y), "\" font-size=\"", num(size), "\"")
    weight == :normal || print(io, " font-weight=\"", weight, "\"")
    anchor == :start || print(io, " text-anchor=\"", anchor, "\"")
    rotate == 0 || print(io, " transform=\"rotate(", num(rotate), " ", num(x), " ", num(y), ")\"")
    print(io, " fill=\"", color, "\">", xmlesc(str), "</text>\n")
    return s
end

"""
    rect!(s, x, y, w, h; fill, stroke=nothing, stroke_width=0.8)
"""
function rect!(s::SVG, x::Real, y::Real, w::Real, h::Real; fill::AbstractString,
               stroke::Union{Nothing,AbstractString} = nothing, stroke_width::Real = 0.8)
    print(s.body, "<rect x=\"", num(x), "\" y=\"", num(y), "\" width=\"", num(w), "\" height=\"", num(h),
          "\" fill=\"", fill, "\"")
    stroke === nothing || print(s.body, " stroke=\"", stroke, "\" stroke-width=\"", num(stroke_width), "\"")
    print(s.body, "/>\n")
    return s
end

"""
    line!(s, x1, y1, x2, y2; stroke="#4d4d4d", width=0.8)
"""
function line!(s::SVG, x1::Real, y1::Real, x2::Real, y2::Real; stroke::AbstractString = AXIS, width::Real = 0.8)
    print(s.body, "<line x1=\"", num(x1), "\" y1=\"", num(y1), "\" x2=\"", num(x2), "\" y2=\"", num(y2),
          "\" stroke=\"", stroke, "\" stroke-width=\"", num(width), "\"/>\n")
    return s
end

# Text width estimated as 0.56 em per character, as the figure toolkit did for legends and axes.
_textw(str, size) = 0.56 * size * length(string(str))

"""
    hot(t) -> (r, g, b)

The hot colour map at `t` in [0, 1] (clamped): black, red at 3/8, yellow at 3/4, white at 1,
linear in between. Components in [0, 1].
"""
function hot(t::Real)
    t = clamp(float(t), 0.0, 1.0)
    return (min(1.0, t / 0.375), clamp((t - 0.375) / 0.375, 0.0, 1.0), clamp((t - 0.75) / 0.25, 0.0, 1.0))
end
const _HOT_KNOTS = ((0.0, "#000000"), (0.375, "#ff0000"), (0.75, "#ffff00"), (1.0, "#ffffff"))

"""
    hexcolor((r, g, b)) -> "#rrggbb"

Components in [0, 1] (clamped), rounded to 8 bits.
"""
hexcolor(rgb) = "#" * join(string(round(Int, 255 * clamp(c, 0, 1)); base = 16, pad = 2) for c in rgb)
_rgb(hex::AbstractString) = Tuple(parse(Int, hex[i:i+1]; base = 16) / 255 for i in (2, 4, 6))

"""
    nice_ticks(lo, hi; n=5) -> range

About `n` evenly spaced ticks from `lo` to `hi` with a step of 1, 2 or 5 times a power of ten.
"""
function nice_ticks(lo::Real, hi::Real; n::Integer = 5)
    hi > lo || throw(ArgumentError("nice_ticks needs lo < hi, got $lo and $hi"))
    raw = (hi - lo) / n
    p = 10.0^floor(log10(raw) + 1e-9)
    r = raw / p
    step = p * (r <= 1 + 1e-9 ? 1 : r <= 2 + 1e-9 ? 2 : r <= 5 + 1e-9 ? 5 : 10)
    return range(ceil(lo / step - 1e-9) * step, floor(hi / step + 1e-9) * step; step = step)
end

"""
    tick_labels(ticks) -> Vector{String}

The ticks printed with the same number of decimals, the fewest (up to 10) that give every tick
exactly: 0:20:100 as "0" to "100", 0:0.25:1 as "0.00" to "1.00".
"""
function tick_labels(ticks)
    t = [x == 0 ? 0.0 : float(x) for x in ticks]          # no "-0"
    tol = 1e-9 * max(1.0, maximum(abs, t; init = 0.0))
    d = something(findfirst(d -> all(x -> abs(round(x; digits = d) - x) <= tol, t), 0:10), 11) - 1
    fmt = Printf.Format("%.$(d)f")
    return [Printf.format(fmt, x) for x in t]
end

"""
    bar_chart!(s; x0, y0, w, h, groups, series, values, ylim=(0, 100), ylabel="", title="",
               legend=true, fontsize=12, value_labels=false, label_values=values)

Grouped bars in the box (x0, y0, w, h): `values[i, j]` is the bar of series `j` in group `i`,
coloured `OKABE_ITO[j]`. Group labels may hold line breaks ("\\n"). With `legend`, the series
names go in a row at the top right; with `value_labels`, each bar carries `label_values[i, j]`
(by default its own value) rounded to a whole number, halves up: pass the exact values when the
bars are drawn from rounded ones, so that a label is not rounded twice. The title goes at the top
left in bold.

The layout is the one of the submitted OHBM figures. Across: the plot ends at `x0 + w - 12` and
starts after 22 units, 18 more if there is a y label, and the widest tick label; tick labels end 7
units left of the axis. The bars of a group fill 72 % of the group's width with 2-unit gaps
between them. The legend is right-aligned to the plot, 15 units from swatch to name and 14
between entries. Down: title baseline 22 units below the top, legend baseline 43.5 with the 10-unit
swatches from 0.725 font sizes above it, the plot from 62 (42 without a legend) to 12 + 14.5 units
per group-label line above the bottom, the y axis from 2 units above it; a gridline at every tick,
the x axis drawn over the lowest; tick labels centred on their ticks; group labels from 8 units
below the axis, lines 1.2 x 12 apart. Axes and tick marks are in the axis grey (#4d4d4d), tick and
value labels in #444444.
`fontsize` sets the tick labels, the y label and the legend; the title is size 14, group labels
12 and value labels 10, as in the original figure code. Text widths are estimated as 0.56 em per
character; a legend wider than the plot or a group label wider than its group is refused.
"""
function bar_chart!(s::SVG; x0::Real, y0::Real, w::Real, h::Real, groups::AbstractVector,
                    series::AbstractVector, values::AbstractMatrix{<:Real}, ylim = (0, 100),
                    ylabel::AbstractString = "", title::AbstractString = "", legend::Bool = true,
                    fontsize::Real = 12, value_labels::Bool = false, label_values::AbstractMatrix{<:Real} = values)
    ng, ns = length(groups), length(series)
    ng > 0 || throw(ArgumentError("bar_chart! needs at least one group"))
    ns > 0 || throw(ArgumentError("bar_chart! needs at least one series"))
    size(values) == (ng, ns) ||
        throw(ArgumentError("values must be $ng x $ns (groups x series), got $(size(values, 1)) x $(size(values, 2))"))
    all(isfinite, values) || throw(ArgumentError("bar values must be finite"))
    size(label_values) == size(values) && all(isfinite, label_values) ||
        throw(ArgumentError("label_values must be finite and $ng x $ns like the values, got $(size(label_values, 1)) x $(size(label_values, 2))"))
    ns <= length(OKABE_ITO) || throw(ArgumentError("at most $(length(OKABE_ITO)) series"))
    fs = fontsize
    lines = [split(string(g), '\n') for g in groups]
    nl = maximum(length, lines)
    lo, hi = ylim
    ticks = nice_ticks(lo, hi)
    tlabs = tick_labels(ticks)
    left = x0 + 22 + (isempty(ylabel) ? 0 : 18) + maximum(l -> _textw(l, fs), tlabs)
    right = x0 + w - 12
    top, bottom = y0 + (legend ? 62 : 42), y0 + h - (12 + 14.5 * nl)
    ypos(v) = bottom - (clamp(v, lo, hi) - lo) / (hi - lo) * (bottom - top)
    gw = (right - left) / ng                      # group width
    for ls in lines, l in ls
        _textw(l, 12) <= gw || throw(ArgumentError("group label \"$l\" is about $(round(Int, _textw(l, 12))) units wide, " *
                                                   "wider than its group ($(round(Int, gw)) units): break it into lines or widen the chart"))
    end
    legw = sum(n -> _textw(n, fs), series) + 15 * ns + 14 * (ns - 1)
    !legend || right - legw >= left ||
        throw(ArgumentError("the legend is about $(round(Int, legw)) units wide, wider than the plot " *
                            "($(round(Int, right - left)) units): shorten the series names or widen the chart"))

    isempty(title) || text!(s, x0 + 12, y0 + 22, title; size = 14, weight = :bold)
    for (t, lab) in zip(ticks, tlabs)
        y = ypos(t)
        line!(s, left, y, right, y; stroke = GRID)  # the lowest one too: the x axis is drawn over it
        line!(s, left - 4, y, left, y)
        text!(s, left - 7, y, lab; size = fs, anchor = :end, valign = :middle, color = GREY)
    end
    isempty(ylabel) || text!(s, x0 + 16, (top + bottom) / 2, ylabel; size = fs, anchor = :middle, rotate = -90)

    block = 0.72 * gw                             # the group's bars and the gaps between them
    pitch = (block + 2) / ns                      # bar width plus one 2-unit gap
    for i in 1:ng, j in 1:ns
        xb = left + (i - 0.5) * gw - block / 2 + (j - 1) * pitch
        yb = ypos(values[i, j])
        rect!(s, xb, yb, pitch - 2, bottom - yb; fill = OKABE_ITO[j])
        value_labels && text!(s, xb + (pitch - 2) / 2, yb - 4, string(round(Int, label_values[i, j], RoundNearestTiesUp));
                              size = 10, anchor = :middle, color = GREY)
    end
    line!(s, left, top - 2, left, bottom)          # the y axis overshoots the top tick by 2 units
    line!(s, left, bottom, right, bottom)
    for (i, ls) in enumerate(lines), (k, l) in enumerate(ls)
        text!(s, left + (i - 0.5) * gw, bottom + 8 + 1.2 * 12 * (k - 1), l; size = 12, anchor = :middle, valign = :top)
    end
    if legend                                     # placed from the right, name by name
        x = right - _textw(series[ns], fs)        # where the last name starts
        for j in ns:-1:1
            rect!(s, x - 15, y0 + 43.5 - 0.725 * fs, 10, 10; fill = OKABE_ITO[j])
            text!(s, x, y0 + 43.5, string(series[j]); size = fs)
            j > 1 && (x -= 15 + 14 + _textw(series[j - 1], fs))
        end
    end
    return s
end

# A colour range (lo, hi): finite, lo < hi.
function _clim(clim)
    lo, hi = clim
    isfinite(lo) && isfinite(hi) && lo < hi || throw(ArgumentError("clim must be (low, high) with low < high, got $clim"))
    return float(lo), float(hi)
end

"""
    colorbar!(s; x0, y0, w, h, clim, label="", fontsize=11, labelsize=12)

The hot colour map from `clim[1]` (left) to `clim[2]` (right) in the box (x0, y0, w, h), outlined in
the axis grey, with 3.5-unit tick marks attached below and `label` under them. (The original code for the
outline and tick marks was not recovered; colour and position are measured on the submitted figure.)
"""
function colorbar!(s::SVG; x0::Real, y0::Real, w::Real, h::Real, clim, label::AbstractString = "",
                   fontsize::Real = 11, labelsize::Real = 12)
    lo, hi = _clim(clim)
    s.ids += 1
    id = "hot$(s.ids)"
    print(s.body, "<defs><linearGradient id=\"", id, "\" x1=\"0\" y1=\"0\" x2=\"1\" y2=\"0\">")
    for (o, c) in _HOT_KNOTS
        print(s.body, "<stop offset=\"", num3(o), "\" stop-color=\"", c, "\"/>")
    end
    print(s.body, "</linearGradient></defs>\n")
    rect!(s, x0, y0, w, h; fill = "url(#$id)", stroke = AXIS, stroke_width = 0.6)
    ticks = nice_ticks(lo, hi)
    for (t, lab) in zip(ticks, tick_labels(ticks))
        x = x0 + (t - lo) / (hi - lo) * w
        line!(s, x, y0 + h, x, y0 + h + 3.5)
        text!(s, x, y0 + h + 5, lab; size = fontsize, anchor = :middle, valign = :top, color = GREY)
    end
    isempty(label) || text!(s, x0 + w / 2, y0 + h + 30.4, label; size = labelsize, anchor = :middle)
    return s
end

"""
    coarsen_faces(F, n) -> Matrix{Int}

Faces of the mesh one subdivision step coarser than the mesh with faces `F`, when vertices 1..n
are the coarse vertices and the others are edge midpoints, each face (a, b, c) having become
(a, ab, ca), (b, bc, ab), (c, ca, bc) and (ab, bc, ca), as in FreeSurfer's icosahedral surfaces
(ico-7 to ico-6 with n = 40962, ico-6 to ico-5 with n = 10242). Faces keep their winding.
"""
function coarsen_faces(F::AbstractMatrix{<:Integer}, n::Integer)
    nv = maximum(F)
    nv > n || throw(ArgumentError("coarsen_faces: no vertex above $n, so nothing to coarsen"))
    parents = [Int[] for _ in 1:nv]                # coarse neighbours of each midpoint
    for f in axes(F, 1), (p, q) in ((1, 2), (2, 3), (3, 1))
        u, v = F[f, p], F[f, q]
        u > n && v <= n && !(v in parents[u]) && push!(parents[u], v)
        v > n && u <= n && !(u in parents[v]) && push!(parents[v], u)
    end
    function other(m, a)
        p = parents[m]
        length(p) == 2 && a in p || throw(ArgumentError("coarsen_faces: vertex $m is not the midpoint of an edge from vertex $a"))
        return p[1] == a ? p[2] : p[1]
    end
    count = Dict{NTuple{3,Int},Int}()
    order = NTuple{3,Int}[]
    for f in axes(F, 1)
        c = findall(<=(n), view(F, f, :))
        isempty(c) && continue                     # a centre face
        length(c) == 1 || throw(ArgumentError("coarsen_faces: face $f joins $(length(c)) vertices up to $n"))
        k = c[1]
        a, m1, m2 = F[f, k], F[f, mod1(k + 1, 3)], F[f, mod1(k + 2, 3)]
        t = (a, other(m1, a), other(m2, a))
        j = argmin(t)
        key = (t[j], t[mod1(j + 1, 3)], t[mod1(j + 2, 3)])
        haskey(count, key) || push!(order, key)
        count[key] = get(count, key, 0) + 1
    end
    all(==(3), values(count)) && 4 * length(order) == size(F, 1) ||
        throw(ArgumentError("coarsen_faces: the faces are not one subdivision of a mesh on vertices 1 to $n"))
    return [order[i][j] for i in eachindex(order), j in 1:3]
end

"""
    join_hemis(Vl, Fl, vl, Vr, Fr, vr; gap=6) -> (V, F, vals)

Both hemispheres in one mesh, moved apart along x so that their medial-most points are `gap` mm
apart (inflated surfaces overlap otherwise; 6 mm is the original figure code's default). `vl` and
`vr` are per-vertex values.
"""
function join_hemis(Vl::AbstractMatrix{<:Real}, Fl::AbstractMatrix{<:Integer}, vl::AbstractVector,
                    Vr::AbstractMatrix{<:Real}, Fr::AbstractMatrix{<:Integer}, vr::AbstractVector; gap::Real = 6)
    L, R = Matrix{Float64}(Vl), Matrix{Float64}(Vr)
    L[:, 1] .-= maximum(L[:, 1]) + gap / 2
    R[:, 1] .-= minimum(R[:, 1]) - gap / 2
    return [L; R], [Fl; Fr .+ size(Vl, 1)], [vl; vr]
end

# The view from below: picture right = the subject's left (-x), picture up = front (+y), and
# towards the viewer = down (-z). Light from the upper left, in front of the picture.
const _LIGHT = normalize([-0.35, 0.45, 1.0])

"""
    brain_fit_scale(V, w, h; pad=4) -> Float64

Units per mm that fit the surface `V`, seen from below, in a `w` x `h` box less `pad` on each side.
"""
function brain_fit_scale(V::AbstractMatrix{<:Real}, w::Real, h::Real; pad::Real = 4)
    xe = maximum(view(V, :, 1)) - minimum(view(V, :, 1))
    ye = maximum(view(V, :, 2)) - minimum(view(V, :, 2))
    return min((w - 2pad) / xe, (h - 2pad) / ye)
end

"""
    brain_svg!(s, V, F, vals; x0, y0, w, h, clim, pad=4, scale=brain_fit_scale(V, w, h; pad),
               nan_color="#d2d2d2", seam=0.4)

The surface (V, F) seen from below, front up, centred in the box (x0, y0, w, h) at `scale` units
per mm. A face is coloured from the hot map at the mean of its three vertex values, clipped to
`clim`, or `nan_color` when a value is NaN; then shaded 0.4 + 0.6 max(0, n.l) with n its smooth
normal. Faces turned away are left out and the rest drawn back to front, each grown by `seam`/2
units on every edge (scaled about its incentre; no corner moves more than 2 `seam`) to close the
hairline gaps between neighbours.
"""
function brain_svg!(s::SVG, V::AbstractMatrix{<:Real}, F::AbstractMatrix{<:Integer}, vals::AbstractVector{<:Real};
                    x0::Real, y0::Real, w::Real, h::Real, clim, pad::Real = 4,
                    scale::Real = brain_fit_scale(V, w, h; pad = pad), nan_color::AbstractString = "#d2d2d2",
                    seam::Real = 0.4)
    size(V, 1) == length(vals) || throw(ArgumentError("one value per vertex: $(size(V, 1)) vertices, $(length(vals)) values"))
    lo, hi = _clim(clim)
    N = vertex_normals(V, F)
    px = -view(V, :, 1); py = view(V, :, 2); pz = -view(V, :, 3)   # right, up, towards the viewer
    cx = (maximum(px) + minimum(px)) / 2
    cy = (maximum(py) + minimum(py)) / 2
    X(i) = x0 + w / 2 + scale * (px[i] - cx)
    Y(i) = y0 + h / 2 - scale * (py[i] - cy)
    grey = _rgb(nan_color)
    shown = Tuple{Float64,Int}[]
    for f in axes(F, 1)
        a, b, c = F[f, 1], F[f, 2], F[f, 3]
        # z of (b - a) x (c - a) below zero: the face looks down, at the viewer
        nz = (V[b, 1] - V[a, 1]) * (V[c, 2] - V[a, 2]) - (V[b, 2] - V[a, 2]) * (V[c, 1] - V[a, 1])
        nz < 0 && push!(shown, ((pz[a] + pz[b] + pz[c]) / 3, f))
    end
    sort!(shown)                                    # far (small pz) first
    io = s.body
    for (_, f) in shown
        a, b, c = F[f, 1], F[f, 2], F[f, 3]
        n = normalize([N[a, k] + N[b, k] + N[c, k] for k in 1:3])
        shade = 0.4 + 0.6 * max(0.0, -n[1] * _LIGHT[1] + n[2] * _LIGHT[2] - n[3] * _LIGHT[3])
        v = (vals[a] + vals[b] + vals[c]) / 3
        rgb = isnan(v) ? grey : hot((clamp(v, lo, hi) - lo) / (hi - lo))
        xs, ys = (X(a), X(b), X(c)), (Y(a), Y(b), Y(c))
        la, lb = hypot(xs[2] - xs[3], ys[2] - ys[3]), hypot(xs[3] - xs[1], ys[3] - ys[1])
        lc = hypot(xs[1] - xs[2], ys[1] - ys[2])
        per = la + lb + lc
        ix, iy = (la * xs[1] + lb * xs[2] + lc * xs[3]) / per, (la * ys[1] + lb * ys[2] + lc * ys[3]) / per
        r = abs((xs[2] - xs[1]) * (ys[3] - ys[1]) - (ys[2] - ys[1]) * (xs[3] - xs[1])) / per   # inradius
        print(io, "<path d=\"")
        for k in 1:3
            dx, dy = xs[k] - ix, ys[k] - iy
            d = hypot(dx, dy)                       # (r + seam/2) / r about the incentre, capped
            e = d > 0 ? min(d * seam / 2 / r, 2seam) / d : 0.0
            print(io, k == 1 ? "M" : "L", num1(xs[k] + e * dx), " ", num1(ys[k] + e * dy))
        end
        print(io, "Z\" fill=\"", hexcolor(rgb .* shade), "\"/>\n")
    end
    return s
end

end # module
