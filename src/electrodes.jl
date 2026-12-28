# SPDX-License-Identifier: AGPL-3.0-or-later
# Electrode layouts: 10-10 positions on a sphere, Fibonacci high-density caps,
# the clinical montages, re-referencing matrices and the head coordinate frame.
#
# Head frame: x to the right, y anterior, z up (towards the vertex).

# Unit vector on the left of the ideal sphere: polar angle `th` from Cz,
# azimuth `ph` from the nasion direction towards the left (degrees).
_left(th, ph) = [-sind(th) * sind(ph), sind(th) * cosd(ph), cosd(th)]
_mirror(u) = [-u[1], u[2], u[3]]

# Point at fraction `f` of the arc from `L` to `M` along the circle through L, M and R.
function _arc_point(L, M, R, f)
    n = normalize(cross(M - L, R - L))
    c = dot(n, L) .* n                       # centre of the circle (plane through L, M, R)
    rho = norm(L - c)
    a = (L - c) ./ rho
    b = cross(n, a)
    am = atan(dot(M - c, b), dot(M - c, a))
    am < 0 && (b = -b; am = -am)
    return c .+ rho .* (cos(f * am) .* a .+ sin(f * am) .* b)
end

# Ideal 10-10 positions (Nz, T9, Iz and T10 on the equator; 18 degrees per 10 %).
function _ideal_tenten()
    P = Dict{String,Vector{Float64}}()
    for (l, th) in (("Nz", 90), ("Fpz", 72), ("AFz", 54), ("Fz", 36), ("FCz", 18), ("Cz", 0))
        P[l] = _left(th, 0)
    end
    for (l, th) in (("CPz", 18), ("Pz", 36), ("POz", 54), ("Oz", 72), ("Iz", 90))
        P[l] = _left(th, 180)
    end
    ring72 = (("Fp1", 18), ("AF7", 36), ("F7", 54), ("FT7", 72), ("T7", 90), ("TP7", 108),
              ("P7", 126), ("PO7", 144), ("O1", 162))
    ring90 = (("F9", 54), ("FT9", 72), ("T9", 90), ("TP9", 108), ("P9", 126))
    for (l, ph) in ring72
        P[l] = _left(72, ph)
    end
    for (l, ph) in ring90
        P[l] = _left(90, ph)
    end
    # inner rows: equal steps along the circle from the ring point through the midline point
    rows = (("AF7", "AFz", ("AF3" => 1 / 2,)),
            ("F7", "Fz", ("F5" => 1 / 4, "F3" => 1 / 2, "F1" => 3 / 4)),
            ("FT7", "FCz", ("FC5" => 1 / 4, "FC3" => 1 / 2, "FC1" => 3 / 4)),
            ("T7", "Cz", ("C5" => 1 / 4, "C3" => 1 / 2, "C1" => 3 / 4)),
            ("TP7", "CPz", ("CP5" => 1 / 4, "CP3" => 1 / 2, "CP1" => 3 / 4)),
            ("P7", "Pz", ("P5" => 1 / 4, "P3" => 1 / 2, "P1" => 3 / 4)),
            ("PO7", "POz", ("PO3" => 1 / 2,)))
    for (ringl, mid, pts) in rows
        L = P[ringl]
        for (l, f) in pts
            P[l] = _arc_point(L, P[mid], _mirror(L), f)
        end
    end
    # right hemisphere by mirroring: odd numbers left, even numbers right
    right = Dict("Fp1" => "Fp2", "AF7" => "AF8", "AF3" => "AF4", "F7" => "F8", "F5" => "F6", "F3" => "F4",
                 "F1" => "F2", "FT7" => "FT8", "FC5" => "FC6", "FC3" => "FC4", "FC1" => "FC2", "T7" => "T8",
                 "C5" => "C6", "C3" => "C4", "C1" => "C2", "TP7" => "TP8", "CP5" => "CP6", "CP3" => "CP4",
                 "CP1" => "CP2", "P7" => "P8", "P5" => "P6", "P3" => "P4", "P1" => "P2", "PO7" => "PO8",
                 "PO3" => "PO4", "O1" => "O2", "F9" => "F10", "FT9" => "FT10", "T9" => "T10",
                 "TP9" => "TP10", "P9" => "P10")
    for (l, r) in right
        P[r] = _mirror(P[l])
    end
    return P
end

"""
    tenten_unit(delta) -> Dict{String,Vector{Float64}}

Unit vectors (head frame: x right, y anterior, z up) of the 10-10 positions,
including Nz, Iz, F9/T9/P9 and F10/T10/P10.  Positions are built on an ideal
sphere with Nz, T9, Iz and T10 on the equator (10 % = 18 degrees): midline and
the two circumferential rings directly, the inner rows (AF3, F1-F5, FC1-FC5,
C1-C5, CP1-CP5, P1-P5, PO3) at equal arc steps along the circle through the
left ring point, the midline point and the right ring point.  The polar angle
is then stretched by (90 + delta)/90, so that the landmark circle lies `delta`
degrees below the equator of the head sphere (the level of the fiducials).
"""
function tenten_unit(delta::Real)
    s = (90 + delta) / 90
    out = Dict{String,Vector{Float64}}()
    for (l, u) in _ideal_tenten()
        th = acosd(clamp(u[3], -1, 1))
        ph = atan(u[1], u[2])
        t2 = th * s
        out[l] = [sind(t2) * sin(ph), sind(t2) * cos(ph), cosd(t2)]
    end
    return out
end

"""
    LAYOUTS

Electrode labels of the label-based layouts: "10-20" (19), "IFCN-25" (10-20
plus the inferior temporal chain F9/T9/P9/F10/T10/P10) and "10-10-64"
(BioSemi 64: has P9/P10 and Iz, lacks F9/T9/F10/T10).  The high-density
layouts are Fibonacci caps (`fibonacci_cap`).
"""
const LAYOUTS = Dict{String,Vector{String}}(
    "10-20" => ["Fp1", "Fp2", "F7", "F3", "Fz", "F4", "F8", "T7", "C3", "Cz", "C4", "T8",
                "P7", "P3", "Pz", "P4", "P8", "O1", "O2"],
    "IFCN-25" => ["Fp1", "Fp2", "F7", "F3", "Fz", "F4", "F8", "T7", "C3", "Cz", "C4", "T8",
                  "P7", "P3", "Pz", "P4", "P8", "O1", "O2", "F9", "T9", "P9", "F10", "T10", "P10"],
    "10-10-64" => ["Fp1", "AF7", "AF3", "F1", "F3", "F5", "F7", "FT7", "FC5", "FC3", "FC1", "C1",
                   "C3", "C5", "T7", "TP7", "CP5", "CP3", "CP1", "P1", "P3", "P5", "P7", "P9",
                   "PO7", "PO3", "O1", "Iz", "Oz", "POz", "Pz", "CPz", "Fpz", "Fp2", "AF8", "AF4",
                   "AFz", "Fz", "F2", "F4", "F6", "F8", "FT8", "FC6", "FC4", "FC2", "FCz", "Cz",
                   "C2", "C4", "C6", "T8", "TP8", "CP6", "CP4", "CP2", "P2", "P4", "P6", "P8",
                   "P10", "PO8", "PO4", "O2"])

"""
    DOUBLE_BANANA

The 18 bipolar pairs of the longitudinal (double banana) 10-20 montage, as in CHB-MIT.
"""
const DOUBLE_BANANA = [("Fp1", "F7"), ("F7", "T7"), ("T7", "P7"), ("P7", "O1"),
                       ("Fp1", "F3"), ("F3", "C3"), ("C3", "P3"), ("P3", "O1"),
                       ("Fp2", "F4"), ("F4", "C4"), ("C4", "P4"), ("P4", "O2"),
                       ("Fp2", "F8"), ("F8", "T8"), ("T8", "P8"), ("P8", "O2"),
                       ("Fz", "Cz"), ("Cz", "Pz")]

"""
    fibonacci_cap(n, thetamax) -> Matrix{Float64}

`n` unit vectors (n x 3) spread evenly over the spherical cap within
`thetamax` degrees of +z: equal-area steps z_i = 1 - (1 - cos thetamax)(i - 1/2)/n
and golden-angle azimuths phi_i = (i - 1) pi (3 - sqrt 5), measured from +x
towards +y.
"""
function fibonacci_cap(n::Integer, thetamax::Real)
    n >= 1 || throw(ArgumentError("n must be positive"))
    zmin = cosd(thetamax)
    ga = pi * (3 - sqrt(5))
    U = Matrix{Float64}(undef, n, 3)
    for i in 1:n
        z = 1 - (1 - zmin) * (i - 0.5) / n
        r = sqrt(max(0.0, 1 - z^2))
        phi = (i - 1) * ga
        U[i, 1] = r * cos(phi)
        U[i, 2] = r * sin(phi)
        U[i, 3] = z
    end
    return U
end

"""
    avgref(n) -> Matrix{Float64}

Average-reference operator I - 11'/n.
"""
avgref(n::Integer) = Matrix{Float64}(I, n, n) .- 1 / n

"""
    bipolar_matrix(labels, pairs) -> Matrix{Float64}

Rows +1 at the first and -1 at the second electrode of each pair.
"""
function bipolar_matrix(labels::AbstractVector{<:AbstractString}, pairs)
    idx = Dict(l => i for (i, l) in enumerate(labels))
    B = zeros(length(pairs), length(labels))
    for (k, (a, b)) in enumerate(pairs)
        (haskey(idx, a) && haskey(idx, b)) || throw(ArgumentError("pair $a-$b not in the layout"))
        B[k, idx[a]] = 1
        B[k, idx[b]] = -1
    end
    return B
end

"""
    head_frame(fid, c, R) -> (frame, delta)

Head coordinate frame centred on the sphere centre `c` (mm): z is the normal
of the fiducial plane (LPA, nasion, RPA) pointing to the vertex, x is RPA - LPA
projected into that plane, y = z x x points to the nasion.  `frame` holds the
axes as columns (surface RAS); `delta` (degrees) = asin(distance from `c` to
the fiducial plane / R).
"""
function head_frame(fid, c::AbstractVector{<:Real}, R::Real)
    n = normalize(cross(fid.nasion - fid.lpa, fid.rpa - fid.lpa))
    dot(n, c - fid.lpa) < 0 && (n = -n)
    x = fid.rpa - fid.lpa
    x = normalize(x - dot(x, n) * n)
    y = cross(n, x)
    h = dot(c - fid.lpa, n)
    return hcat(x, y, n), asind(h / R)
end

"""
    place_on_sphere(U, frame, R) -> Matrix

Positions (relative to the sphere centre, surface RAS orientation) of the
head-frame unit vectors `U` (rows) on a sphere of radius `R`.
"""
place_on_sphere(U::AbstractMatrix{<:Real}, frame::AbstractMatrix{<:Real}, R::Real) = R .* (U * frame')
