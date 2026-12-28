# SPDX-License-Identifier: AGPL-3.0-or-later
"""
    NeuroOS

EEG source imaging in pure Julia: FreeSurfer and FIF readers, mesh geometry,
standard and high-density electrode layouts, a multi-shell spherical forward
model and minimum-norm-type inverse methods (MNE, dSPM, sLORETA, eLORETA and
a dipole scan), with localization metrics.
"""
module NeuroOS

using LinearAlgebra
using Printf
using Random
using Statistics

export read_surf, write_surf, read_annot, read_fif_dig, fiducials
export face_areas, vertex_areas, vertex_normals, fit_sphere, ray_distances, mesh_adjacency, geodesic_distances
export tenten_unit, LAYOUTS, DOUBLE_BANANA, fibonacci_cap, avgref, bipolar_matrix, head_frame, place_on_sphere
export SphereModel, sphere_coeffs, leadfield_sphere
export whitener, depth_prior, eloreta_weights, inverse_kernel, INVERSE_METHODS
export distance_to, localization_error, spatial_dispersion

include("io_freesurfer.jl")
include("geometry.jl")
include("electrodes.jl")
include("forward_sphere.jl")
include("inverse.jl")

end # module NeuroOS
