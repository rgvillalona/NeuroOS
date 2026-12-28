# SPDX-License-Identifier: AGPL-3.0-or-later
# Electrode placement check on the fsaverage template.
#
#   julia --project=. scripts/check_electrodes.jl <fsaverage folder>
#
# Prints the sphere fitted to the upper scalp, the landmark plane angle, how far
# the template's landmarks are from the corresponding electrodes, and how far
# the real scalp lies along the electrode rays.
using NeuroOS, LinearAlgebra, Statistics, Printf

length(ARGS) == 1 || error("usage: julia --project=. scripts/check_electrodes.jl <fsaverage folder>")
FS = ARGS[1]
fid = fiducials(joinpath(FS, "bem", "fsaverage-fiducials.fif"))
skin, skinF = read_surf(joinpath(FS, "bem", "outer_skin.surf"))
nplane = normalize(cross(fid.nasion - fid.lpa, fid.rpa - fid.lpa))
nplane[3] < 0 && (nplane = -nplane)
upper = [dot(skin[i, :] - fid.lpa, nplane) > 0 for i in axes(skin, 1)]
c, R3 = fit_sphere(skin[upper, :])
frame, delta = head_frame(fid, c, R3)
@printf("sphere centre (%.1f, %.1f, %.1f) mm, scalp radius %.1f mm (%d upper-scalp vertices)\n", c..., R3, count(upper))
@printf("landmark plane %.1f degrees below the equator\n", delta)

P = tenten_unit(delta)
ang(a, b) = acosd(clamp(dot(normalize(a), normalize(b)), -1, 1))
toMRI(u) = frame * u
@printf("Nz %.1f deg from the nasion; T9 %.1f deg from LPA; T10 %.1f deg from RPA\n",
        ang(toMRI(P["Nz"]), fid.nasion - c), ang(toMRI(P["T9"]), fid.lpa - c), ang(toMRI(P["T10"]), fid.rpa - c))
@printf("sphere centre %.1f mm anterior of the LPA-RPA midpoint (frame y)\n", dot(c - (fid.lpa + fid.rpa) / 2, frame[:, 2]))

labels = vcat(LAYOUTS["10-10-64"], ["F9", "T9", "F10", "T10"])
U = vcat(reduce(vcat, (P[l]' for l in labels)), fibonacci_cap(128, 90 + delta), fibonacci_cap(256, 90 + delta))
@printf("%d electrode positions (%d ten-ten, 128 + 256 high-density)\n", size(U, 1), length(labels))

H256 = fibonacci_cap(256, 90 + delta)
near = [minimum(ang(H256[i, :], P[l]) for i in 1:256) for l in ("F9", "T9", "F10", "T10")]
@printf("nearest HD-256 electrode to F9/T9/F10/T10: %.1f/%.1f/%.1f/%.1f deg\n", near...)
thmid = (acosd(P["T7"][3]) + acosd(P["T9"][3])) / 2
@printf("HD-256 electrodes below midway between the T7 and T9 rings: %d\n",
        count(acosd(clamp(H256[i, 3], -1, 1)) > thmid for i in 1:256))

D = ray_distances(skin, skinF, c, U * frame')
@printf("real scalp along the electrode rays: %.0f-%.0f mm (sphere %.1f mm)\n", extrema(D)..., R3)
