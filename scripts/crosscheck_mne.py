# SPDX-License-Identifier: AGPL-3.0-or-later
"""Solve a NeuroOS problem again with MNE-Python and compare the two answers.

    python scripts/crosscheck_mne.py <folder>

<folder> is what scripts/simulate.jl writes when NEUROOS_XCHECK_DIR is set: 64 electrodes, 1500
cortical sources and 10 single dipoles with sensor noise, with NeuroOS's lead field and source
estimates. Needs MNE-Python (pip install mne); NeuroOS itself does not.

1. Lead field, exact series: MNE-Python's shell coefficients and SciPy's Legendre polynomials.
2. Lead field, MNE-Python's own forward solution. It approximates the series with three fitted
   dipoles per source, so a difference of about 0.1 % is expected.
3. Source estimates (MNE, dSPM, sLORETA and eLORETA, lambda^2 = 1/9) from MNE-Python's inverse
   operator on the lead field of step 1, so nothing here uses NeuroOS's lead field. The depth
   weighting is set to the recipe NeuroOS uses. MNE-Python's sLORETA values differ from NeuroOS's by
   one constant, which does not move a peak; it is divided out. MNE-Python rounds the lead field to
   single precision, which sets the size of the remaining differences.

The last line is PASS or FAIL (exit code 1).
"""

import sys
from pathlib import Path

import mne
import numpy as np
from mne._fiff.constants import FIFF
from mne.bem import _fwd_eeg_get_multi_sphere_model_coeffs
from scipy.special import eval_gegenbauer, eval_legendre

mne.set_log_level("ERROR")
METHODS = ("MNE", "dSPM", "sLORETA", "eLORETA")
if len(sys.argv) != 2:
    sys.exit("usage: python scripts/crosscheck_mne.py <folder written with NEUROOS_XCHECK_DIR>")
folder = Path(sys.argv[1])
for name in ("electrodes.tsv", "sources.tsv", "leadfield.tsv", "data.tsv", "estimates.tsv", "params.txt"):
    if not (folder / name).is_file():
        sys.exit(f"{folder / name} not found; run scripts/simulate.jl with NEUROOS_XCHECK_DIR set first")

# ---------------------------------------------------------------- the problem
params = dict(line.split(" = ", 1) for line in (folder / "params.txt").read_text().splitlines())
radii = np.array([float(x) for x in params["radii_m"].strip("[]").split(",")])
sigmas = np.array([float(x) for x in params["sigmas"].strip("[]").split(",")])
noise_sigma = float(params["noise_sigma"])
rows = [line.split("\t") for line in (folder / "electrodes.tsv").read_text().splitlines()[1:]]
labels = [r[0] for r in rows]
E = np.array([[float(x) for x in r[1:]] for r in rows])
src = np.loadtxt(folder / "sources.tsv", skiprows=1)
S, N = src[:, 1:4], src[:, 4:7]
G = np.loadtxt(folder / "leadfield.tsv", skiprows=1)
data = np.loadtxt(folder / "data.tsv", skiprows=1)
estimates = {m: [] for m in METHODS}
for line in (folder / "estimates.tsv").read_text().splitlines()[1:]:
    method, _, *values = line.split("\t")
    estimates[method].append([float(v) for v in values])
estimates = {m: np.array(v) for m, v in estimates.items()}
print(f"MNE-Python {mne.__version__}: {len(labels)} electrodes, {len(S)} sources, {data.shape[1]} data vectors")

failed = []


def report(name, text, difference, limit):
    ok = difference <= limit
    print(f"  {'same' if ok else 'DIFFERS'}  {name}{text}: relative difference {difference:.1e} (limit {limit:.0e})")
    if not ok:
        failed.append(name)


def relative(a, b):
    return np.linalg.norm(a - b) / np.linalg.norm(b)


# ---------------------------------------------------------------- 1. exact series
sphere = mne.make_sphere_model((0.0, 0.0, 0.0), radii[-1], relative_radii=radii / radii[-1], sigmas=sigmas)
R = radii[-1]
b = np.linalg.norm(S, axis=1) / R
nterms = int(np.ceil(np.log(1e-18) / np.log(b.max()))) + 1
f = _fwd_eeg_get_multi_sphere_model_coeffs(sphere, nterms + 1)
rhat = E / np.linalg.norm(E, axis=1, keepdims=True)
shat = S / np.linalg.norm(S, axis=1, keepdims=True)
x = np.clip(rhat @ shat.T, -1, 1)
xyz = np.zeros((*G.shape, 3))        # electrodes x sources x dipole along x, y and z
radial, tangential = np.broadcast_to(shat, xyz.shape), rhat[:, None, :] - x[:, :, None] * shat
for n in range(1, nterms + 1):       # P_n' is the Gegenbauer polynomial C_(n-1)^(3/2)
    xyz += ((2 * n + 1) / n * f[n - 1] * b ** (n - 1))[None, :, None] * (
        n * eval_legendre(n, x)[:, :, None] * radial + eval_gegenbauer(n - 1, 1.5, x)[:, :, None] * tangential)
xyz /= 4 * np.pi * sigmas[-1] * R**2
exact = np.sum(xyz * N, axis=2)
print("lead field")
report("exact series", " (MNE-Python coefficients, SciPy polynomials)", relative(G, exact), 1e-12)

# ---------------------------------------------------------------- 2. MNE-Python's own forward solution
info = mne.create_info(labels, 1000.0, "eeg")
info.set_montage(mne.channels.make_dig_montage(dict(zip(labels, E)), coord_frame="head"))
half = len(S) // 2                   # MNE-Python wants two surfaces; how the sources are split is irrelevant


def surface(which, hemi):
    n = len(S[which])
    return dict(type="surf", id=hemi, coord_frame=FIFF.FIFFV_COORD_HEAD, np=n, rr=S[which], nn=N[which],
                nuse=n, inuse=np.ones(n, int), vertno=np.arange(n), ntri=0, tris=np.zeros((0, 3), int),
                nuse_tri=0, use_tris=np.zeros((0, 3), int), nearest=None, nearest_dist=None, pinfo=None,
                patch_inds=None, dist=None, dist_limit=None, subject_his_id="fsaverage")


spaces = mne.SourceSpaces([surface(slice(0, half), FIFF.FIFFV_MNE_SURF_LEFT_HEMI),
                           surface(slice(half, None), FIFF.FIFFV_MNE_SURF_RIGHT_HEMI)])
fwd = mne.make_forward_solution(info, None, spaces, sphere, meg=False, eeg=True, mindist=0.0)
fixed = mne.convert_forward_solution(fwd, surf_ori=True, force_fixed=True, use_cps=False)
report("MNE-Python's forward solution", " (approximate series)", relative(G, fixed["sol"]["data"]), 5e-3)

# ---------------------------------------------------------------- 3. inverse methods on the exact lead field
fwd["sol"]["data"] = xyz.reshape(len(labels), -1)
fwd["_orig_sol"] = fwd["sol"]["data"].copy()
fwd = mne.convert_forward_solution(fwd, surf_ori=True, force_fixed=False, use_cps=False)
evoked = mne.EvokedArray(data, info, tmin=0.0)
evoked.set_eeg_reference("average", projection=True)
cov = mne.Covariance(np.full(len(labels), noise_sigma**2), labels, bads=[], projs=[], nfree=1)
recipe = dict(exp=0.8, limit=10.0, limit_depth_chs="whiten", combine_xyz=False)
print("source estimates")
for method in METHODS:
    depth = recipe if method in ("MNE", "dSPM") else None
    inverse = mne.minimum_norm.make_inverse_operator(evoked.info, fwd, cov, loose=0.0, depth=depth, use_cps=False)
    extra = dict(eps=1e-10, max_iter=1000) if method == "eLORETA" else None
    stc = mne.minimum_norm.apply_inverse(evoked, inverse, 1 / 9, method, method_params=extra)
    theirs, ours = stc.data, estimates[method]
    factor = np.sum(theirs * ours) / np.sum(ours**2)
    if method != "sLORETA" and abs(factor - 1) > 1e-6:
        failed.append(f"{method} scale")
        print(f"  DIFFERS  {method}: MNE-Python's values are {factor:.6f} times NeuroOS's")
    peaks = np.sum(np.argmax(np.abs(theirs), axis=0) == np.argmax(np.abs(ours), axis=0))
    report(f"{method} values", f", same peak in {peaks} of {data.shape[1]}", relative(factor * ours, theirs), 1e-6)
    if peaks != data.shape[1]:
        failed.append(f"{method} peaks")

print("FAIL: " + ", ".join(failed) if failed else
      "PASS: NeuroOS and MNE-Python agree on the lead field and on all four inverse methods")
sys.exit(1 if failed else 0)
