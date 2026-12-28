# SPDX-License-Identifier: AGPL-3.0-or-later
# Readers and writers for FreeSurfer surfaces and annotations, and for digitizer
# points in FIF files (fiducials).  All binary fields are big-endian.

const _TRIANGLE_MAGIC = (0xff, 0xff, 0xfe)

_read_be(io, ::Type{T}) where {T} = ntoh(read(io, T))
_read_be(io, ::Type{T}, n::Integer) where {T} = ntoh.(read!(io, Vector{T}(undef, n)))

"""
    read_surf(path) -> (V, F)

Read a FreeSurfer triangle surface (`lh.white`, `bem/inner_skull.surf`, ...).
`V` is nvert x 3 (mm, surface RAS, Float64), `F` is nface x 3 (1-based Int).
"""
function read_surf(path::AbstractString)
    open(path, "r") do io
        magic = (read(io, UInt8), read(io, UInt8), read(io, UInt8))
        magic == _TRIANGLE_MAGIC ||
            error("$path is not a FreeSurfer triangle surface (magic $(magic))")
        readline(io)                     # "created by ..." line
        readline(io)                     # empty line
        nv = Int(_read_be(io, Int32))
        nf = Int(_read_be(io, Int32))
        xyz = _read_be(io, Float32, 3nv)
        tri = _read_be(io, Int32, 3nf)
        V = Matrix{Float64}(permutedims(reshape(xyz, 3, nv)))
        F = Matrix{Int}(permutedims(reshape(tri, 3, nf))) .+ 1
        return V, F
    end
end

"""
    write_surf(path, V, F) -> path

Write a FreeSurfer triangle surface (coordinates stored as Float32, `F` 1-based).
"""
function write_surf(path::AbstractString, V::AbstractMatrix{<:Real}, F::AbstractMatrix{<:Integer})
    size(V, 2) == 3 && size(F, 2) == 3 || throw(DimensionMismatch("V and F must have 3 columns"))
    open(path, "w") do io
        write(io, collect(_TRIANGLE_MAGIC)...)
        write(io, "created by NeuroOS\n\n")
        write(io, hton(Int32(size(V, 1))), hton(Int32(size(F, 1))))
        write(io, hton.(Float32.(vec(permutedims(V)))))
        write(io, hton.(Int32.(vec(permutedims(F)) .- 1)))
    end
    return path
end

_read_cstring(io, n) = (b = read(io, n); String(b[1:something(findfirst(==(0x00), b), n + 1) - 1]))

"""
    read_annot(path) -> (labels, names, rgb)

Read a FreeSurfer annotation (`lh.aparc.annot`).  `labels[v]` is the structure
name of vertex `v` ("" if the vertex carries no label), `names` the colour
table entries and `rgb` their colours (one row each).
"""
function read_annot(path::AbstractString)
    open(path, "r") do io
        nv = Int(_read_be(io, Int32))
        pairs = _read_be(io, Int32, 2nv)
        vno = pairs[1:2:end]
        code = pairs[2:2:end]
        _read_be(io, Int32) == 1 || error("$path has no colour table")
        n = Int(_read_be(io, Int32))
        names = String[]
        rgb = zeros(Int, 0, 3)
        if n > 0                                   # old format
            _read_cstring(io, Int(_read_be(io, Int32)))
            for _ in 1:n
                push!(names, _read_cstring(io, Int(_read_be(io, Int32))))
                c = _read_be(io, Int32, 4)
                rgb = vcat(rgb, [c[1] c[2] c[3]])
            end
        else
            -n == 2 || error("$path: unsupported colour table version $(-n)")
            _read_be(io, Int32)                    # largest structure index
            _read_cstring(io, Int(_read_be(io, Int32)))
            nentries = Int(_read_be(io, Int32))
            for _ in 1:nentries
                _read_be(io, Int32)                # structure index
                push!(names, _read_cstring(io, Int(_read_be(io, Int32))))
                c = _read_be(io, Int32, 4)
                rgb = vcat(rgb, [c[1] c[2] c[3]])
            end
        end
        lookup = Dict(rgb[i, 1] + rgb[i, 2] * 256 + rgb[i, 3] * 65536 => names[i] for i in eachindex(names))
        labels = fill("", nv)
        for (v, c) in zip(vno, code)
            labels[v + 1] = get(lookup, Int(c), "")
        end
        return (labels=labels, names=names, rgb=rgb)
    end
end

const _FIFF_DIG_POINT = 213

"""
    read_fif_dig(path) -> Vector of (kind, ident, r)

Digitizer points of a FIF file, in file order.  `kind` 1 = cardinal point
(`ident` 1 = LPA, 2 = nasion, 3 = RPA), 2 = HPI, 3 = EEG, 4 = extra; `r` in metres.
"""
function read_fif_dig(path::AbstractString)
    pts = NamedTuple{(:kind, :ident, :r),Tuple{Int,Int,Vector{Float64}}}[]
    open(path, "r") do io
        while !eof(io)
            kind = _read_be(io, Int32)
            _read_be(io, Int32)                    # data type
            size = Int(_read_be(io, Int32))
            next = _read_be(io, Int32)
            data = read(io, size)
            length(data) == size || error("$path: truncated tag")
            if kind == _FIFF_DIG_POINT
                b = IOBuffer(data)
                k = Int(_read_be(b, Int32))
                id = Int(_read_be(b, Int32))
                r = Float64.(_read_be(b, Float32, 3))
                push!(pts, (kind=k, ident=id, r=r))
            end
            next == -1 && break
            next > 0 && seek(io, next)
        end
    end
    return pts
end

"""
    fiducials(path) -> (lpa, nasion, rpa)

Cardinal points of a FIF file (e.g. `bem/fsaverage-fiducials.fif`) in mm.
"""
function fiducials(path::AbstractString)
    dig = read_fif_dig(path)
    get1(id) = begin
        i = findfirst(d -> d.kind == 1 && d.ident == id, dig)
        i === nothing && error("$path has no cardinal point $id")
        1000 .* dig[i].r
    end
    return (lpa=get1(1), nasion=get1(2), rpa=get1(3))
end
