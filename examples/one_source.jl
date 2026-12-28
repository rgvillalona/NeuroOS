# SPDX-License-Identifier: AGPL-3.0-or-later
# One active source, 19 electrodes, five inverse methods: how far off is each peak?
#
#   julia --project=. examples/one_source.jl

using NeuroOS

# A three-shell head (brain, skull, scalp) and the 19 electrodes of the 10-20 system
head       = SphereModel([0.080, 0.086, 0.092], [0.33, 0.33 / 80, 0.33])   # radii in m, S/m
positions  = tenten_unit(0)
electrodes = 0.092 .* reduce(vcat, (positions[name]' for name in LAYOUTS["10-20"]))

# 2000 possible sources, 65 mm from the centre, pointing outward
normals = fibonacci_cap(2000, 90)
sources = 0.065 .* normals
G = leadfield_sphere(head, electrodes, sources, normals)     # 19 × 2000, volts per A·m

# The voltages when source 900 is active at 50 nA·m, average reference
A = avgref(19)
y = A * G[:, 900] .* 50e-9

# How far from the true source does each method put its peak?
C = (1e-7)^2 .* A                                            # 0.1 µV of noise per electrode
for method in INVERSE_METHODS
    x = inverse_kernel(A * G, C; method) * y
    d = 1000 * localization_error(sources, x, sources[900, :])
    println(rpad(method, 12), round(d; digits = 1), " mm")
end
