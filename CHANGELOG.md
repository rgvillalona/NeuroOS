# Changelog

## 0.1.0

First public release. The original 0.1.0 files were lost. This version, rebuilt in December 2026 from
the written methods, has the same public API, algorithms, constants and random seeds, and reproduces
the original runs exactly (see MATCH_REPORT.md).

- FreeSurfer readers, mesh geometry, 10-10 and Fibonacci high-density electrode layouts, the exact
  multi-shell spherical forward model, and the MNE, dSPM, sLORETA, eLORETA and dipole-scan inverse
  kernels with localization metrics.
- `examples/one_source.jl`: a short example that needs no download.
- `scripts/fetch_fsaverage.jl`: downloads the 13 fsaverage template files and checks their SHA-256.
- `scripts/simulate.jl`: the 1000-patch simulation (nominal and whitened λ²), with the optional
  example-patch and cross-check exports. New: it writes `run.log`, whose first line names the λ² mode,
  and first removes the files an earlier run left in its output folder.
- `scripts/summarize.jl`: summary.tsv and summary.md.
- `scripts/ohbm_figures.jl` and `scripts/svgplot.jl`: the abstract's two figures as SVG, drawn from
  the two runs and the example maps. All inputs are read and checked before anything is written, and
  inputs that do not belong together are refused. Rendered at the submitted size, Figure 1 differs
  from the submitted image by at most 8 of 255 grey levels, and Figure 2 in 55 pixels by more than 32
  grey levels, on edges in the brain views and in one corrected label; MATCH_REPORT.md lists what
  differs. The label: Figure 2B's MNE bar for 10-20 reads 61 (59 of 96 sources, 61.46 %) where the
  submitted figure shows 62, a percentage rounded twice. The figures are rebuilt from the submitted
  images and the parts of the original plotting code that were recovered; the original's other figure
  scripts (`figures.jl`, `example_figure.jl`) are not part of this version.
- The example (`NEUROOS_EXAMPLE`) uses the λ² of the run's mode, as the original's final version did:
  with `NEUROOS_LAMBDA=whitened`, each layout's whitened λ² (Figure 2A). New: it writes
  `example_patch_<n>.log`, removes its own earlier table when it starts, and no longer writes
  `patches.tsv`, so that it leaves a run in the same folder untouched.
- `scripts/crosscheck_mne.py`: new; solves a NeuroOS problem again with MNE-Python and compares the lead
  field and the MNE, dSPM, sLORETA and eLORETA estimates. The cross-check export now also writes
  NeuroOS's own estimates (`estimates.tsv`).
- `scripts/compare_ohbm.jl` and `scripts/targets/`: new; compare a run with the numbers recovered from
  the original runs and with the OHBM 2027 abstract, ending with `PASS (exact)`, `PASS (statistical)`
  or `FAIL` (exit code 1). Its Figure 2A line checks the whitened run, whose λ² the submitted maps
  used.
- Input checks that the original did not have: the forward model rejects sources outside the brain
  sphere, non-finite input and mismatched sizes; the inverse functions reject malformed covariances
  and degenerate inputs; the scripts stop with a clear message when a template file or result file is
  missing. The figure script also stops with a message when a summary or the example is empty, cut
  short or holds text where a number belongs, and the plotting module refuses empty charts, a colour
  range whose low end is not below its high end, and legends or group labels wider than their space,
  and replaces characters that SVG cannot hold.
- License: AGPL-3.0-or-later (LICENSE added).
