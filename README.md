# NeuroOS

**NeuroOS is an open-source program, still being built, for finding where in the brain a seizure
starts.** The finished program will take a person's MRI and scalp EEG and show the source on their own
brain. Version 0.1.0 is its engine.

| Step of the full program | Today |
|---|---|
| Turn the MRI into a 3D brain | Done with other tools (dcm2niix, FastSurfer) |
| Read the EEG and find the seizure | [Ictal.jl](https://github.com/rgvillalona/Ictal.jl) has the tools; not connected yet |
| Work out where the signal comes from | **In this version**, tested on simulated data |
| Build the head model from the person's own MRI | Not yet; it uses simple spheres |
| Run it all in one place and see the result on the brain | Not yet |

The engine does EEG source imaging in pure Julia: from the voltages on the scalp, it estimates where in
the cortex they came from. It reads FreeSurfer surfaces, places standard or high-density electrode
layouts on a multi-shell spherical head, computes the lead field exactly, and inverts it with MNE, dSPM,
sLORETA, eLORETA or a single-dipole scan. It uses only Julia's standard library.

![Four brains seen from below, showing one simulated source and three estimates of it, above a bar chart of localization accuracy](docs/figure2.png)

*Top: one simulated source in the left fusiform gyrus, seen from below, and sLORETA's estimate of it
with 19, 25 and 256 electrodes. Bottom: the share of 96 simulated basal temporal sources that each
method puts within 10 mm, by electrode layout.*

**Version 0.1.0 is an early release, tested on simulated data only.** The API can change between
versions.

## What it does

- **Anatomy**: reads FreeSurfer surfaces and annotations and FIF digitizer points; computes areas,
  normals, geodesic distances and sphere fits on the meshes.
- **Electrodes**: the 10-20 system, the 25-electrode IFCN array, a 64-electrode 10-10 cap and evenly
  spread caps of any size, with average-reference and bipolar montages.
- **Head model**: the exact series for a dipole in concentric shells (`leadfield_sphere`), for any
  number of shells.
- **Inverse methods**: MNE, dSPM, sLORETA, eLORETA and a single-dipole scan (`inverse_kernel`), with
  whitening and depth weighting.
- **Scores**: distance from the estimate's peak to the true source, and the spread around it.

## What it does not do yet

- It does not read EEG recordings, and it has not been tested on recorded EEG.
- The head is a set of concentric spheres. There is no boundary-element or finite-element head model.
- Source orientations are fixed; the simulation uses the normal to the cortex.
- You supply the noise covariance. Nothing estimates it from data.

NeuroOS is research software, not a medical device.

## How it is checked

| Check | Result |
|---|---|
| Test suite | 241 tests pass, with Julia 1.10.14 and 1.13.4 |
| Lead field, the same exact series computed with MNE-Python and SciPy | relative difference 9×10⁻¹⁶ |
| MNE, dSPM, sLORETA and eLORETA against MNE-Python | same peak in 10 of 10 test cases; values within about 1×10⁻⁷, MNE-Python's single-precision rounding |
| The simulation behind the abstract, run again | all 1725 comparisons with the original runs and the abstract are exact |

The dipole scan is checked by the test suite only. [MATCH_REPORT.md](MATCH_REPORT.md) has the details,
and the steps below repeat every check.

## Install

Not registered yet. You need Julia 1.10 or later. In the Julia REPL:

```julia
using Pkg
Pkg.add(url = "https://github.com/rgvillalona/NeuroOS")
```

## Try it

This example activates one source in a three-shell head, computes what 19 electrodes would record, and
asks each method where the source is. Paste it into the Julia REPL, or run
`julia --project=. examples/one_source.jl` in a copy of this repository.

```julia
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
```

It prints:

```
MNE         8.9 mm
dSPM        11.4 mm
sLORETA     0.0 mm
eLORETA     0.0 mm
dipole_scan 0.0 mm
```

Without noise, sLORETA, eLORETA and the dipole scan peak exactly on a single source. MNE and dSPM
usually do not.

## Reproduce the abstract

The `scripts/` folder holds the simulation study behind an abstract submitted to OHBM 2027. It places
1000 cortical patches of about 10 cm² on the fsaverage template and simulates their EEG, with
background activity from the whole cortex and sensor noise. It then measures how often each layout and
inverse method puts the estimate's peak within 10 mm of the patch, for six electrode layouts, four
noise levels and three head models.

The original files of version 0.1.0 were lost, and this version was rebuilt in December 2026. It
reproduces the original runs exactly, including every simulation number in the abstract; see
[MATCH_REPORT.md](MATCH_REPORT.md).

### What you need

- Julia 1.10 or later. Only the standard library is used; nothing to install. The exact match with
  the original runs was verified with Julia 1.13.4 on Linux (x86-64, 4 threads). Another Julia
  version, system or processor can change the last bits of the arithmetic, which can move a peak
  where two candidates are nearly tied; `compare_ohbm.jl` then reports a statistical match instead of
  an exact one.
- About 3 minutes per full simulation run with 4 threads, and about 6 GB of memory (5.5 GB peak measured).
- About 45 MB of disk for the fsaverage template (downloaded once by a script below).

### Run it

The commands are for Windows PowerShell. On Linux and macOS the `julia` commands are the same; where a
step sets `$env:NAME = "value"`, put `NAME=value` in front of `julia` instead, for example
`NEUROOS_LAMBDA=whitened julia -t 4 ...`.

Get the code, and run every command below from its folder:

```powershell
git clone https://github.com/rgvillalona/NeuroOS
cd NeuroOS
```

**1. Set up and run the tests.**

```powershell
julia --project=. -e "using Pkg; Pkg.instantiate()"
julia --project=. -e "using Pkg; Pkg.test()"
```

Expected at the end of the tests:

```
Test Summary: | Pass  Total   Time
NeuroOS       |  241    241  29.8s
     Testing NeuroOS tests passed
```

**2. Download the fsaverage template files** (13 files, each checked against its SHA-256 checksum):

```powershell
julia --project=. scripts/fetch_fsaverage.jl data/fsaverage
```

Expected: one line per file, `surf/lh.white: downloaded, checksum OK` (or `already present, checksum
OK` on a second run), then `all 13 template files are present in data/fsaverage`. If a file still
fails its checksum after two attempts, the script stops and names that file.

**3. Run the simulation**, first with λ² = 1/SNR² for every layout (nominal), then with λ² set per
layout from the whitened data (whitened, the setting used in the abstract):

```powershell
julia -t 4 --project=. scripts/simulate.jl data/fsaverage runs/nominal
$env:NEUROOS_LAMBDA = "whitened"; julia -t 4 --project=. scripts/simulate.jl data/fsaverage runs/whitened; Remove-Item Env:NEUROOS_LAMBDA
```

Each run also writes everything it prints to `run.log` in its folder, and first removes the files an
earlier run left there. If you stop the whitened run with Ctrl+C, `Remove-Item` does not run and
`NEUROOS_LAMBDA` stays set in that window: run `Remove-Item Env:NEUROOS_LAMBDA` before anything else,
or the next run is whitened too. The first line of the log names the mode, and `compare_ohbm.jl`
fails a run in the wrong mode.

Expected log (your elapsed seconds, in brackets, and your Julia version will differ):

```
NeuroOS 0.1.0, simulation, lambda nominal, 1000 patches, 4 threads, Julia 1.13.4
[    3 s] sphere centre (0.7, -18.9, 2.9) mm; radii brain 82.4, skull 94.5, scalp 97.9 mm
[    4 s] 452 electrode positions; landmark plane 26.4 degrees below the equator
[    9 s] sources: 18742 inverse (ico-5 white), 74969 data (ico-6 mid-gray, 1287 cm^2 of cortex); clamped 0/0; outside inner skull 0/0
[   10 s] inverse lead fields (452, 18742)
[   12 s] data lead field (skull ratio 80.0)
[   14 s] data lead field (skull ratio 25.0)
[   16 s] 1000 patches, 209 to 1131 data sources each
[   21 s] patch distances
[   26 s] [matched] signals and noise ready
[   34 s] [matched] 10-20 bipolar done
...
[  165 s] finished: runs/nominal/results.tsv
```

The whitened run also logs λ² for each head model and layout, for example
`[matched] 10-20 lambda2 SNR Inf: 0.1111, SNR 10.0: 0.01601, SNR 3.0: 0.1778, SNR 1.0: 1.601`.

**4. Tabulate the results.**

```powershell
julia --project=. scripts/summarize.jl runs/nominal
julia --project=. scripts/summarize.jl runs/whitened
```

Expected: `wrote runs/nominal/summary.tsv (2880 rows) and runs/nominal/summary.md`, and the same for
`runs/whitened`.

**5. Check the results against the original runs and the abstract** (optional):

```powershell
julia --project=. scripts/compare_ohbm.jl runs/nominal runs/whitened scripts/targets runs
```

Expected last line: `PASS (exact): all 1725 checks equal the original runs and the abstract`.
Any difference is listed above it: run, geometry and λ² lines marked `DIFFERS`, table cells under
`cells that are not exact`, abstract numbers marked `DIFF`. The last line then reads
`PASS (statistical)` (every table cell within two binomial standard errors) or `FAIL`. After `FAIL`
the command exits with code 1.

**6. Make the abstract's two figures** (optional). First the maps of the example source, patch 37,
with each layout's whitened λ² as in Figure 2B, written next to the whitened run; then the figures:

```powershell
$env:NEUROOS_LAMBDA = "whitened"; $env:NEUROOS_EXAMPLE = "37"; julia -t 4 --project=. scripts/simulate.jl data/fsaverage runs/whitened; Remove-Item Env:NEUROOS_EXAMPLE, Env:NEUROOS_LAMBDA
julia --project=. scripts/ohbm_figures.jl data/fsaverage runs/whitened runs/nominal runs/whitened/example_patch_37.tsv runs/figures
```

The example adds only `example_patch_37.tsv` and `example_patch_37.log` and leaves the whitened run's
files alone. If you stop the example with Ctrl+C, run `Remove-Item Env:NEUROOS_EXAMPLE, Env:NEUROOS_LAMBDA`
before anything else, or the next simulation in that window makes the example again (its first line
says so). The example prints its λ² and peaks, and keeps them in `runs/whitened/example_patch_37.log`:

```
NeuroOS 0.1.0, example patch 37 (sLORETA, lambda whitened), 1000 patches, 4 threads, Julia 1.13.4
...
example patch 37 (lh fusiform): 10-20 lambda2 0.1778, peak 23.3 mm from the patch
example patch 37 (lh fusiform): IFCN-25 lambda2 0.2079, peak 0.0 mm from the patch
example patch 37 (lh fusiform): HD-256 lambda2 0.9665, peak 0.0 mm from the patch
[   28 s] wrote runs/whitened/example_patch_37.tsv
```

The figure script then prints `wrote ohbm_fig1.svg and ohbm_fig2.svg in runs/figures`. Open the SVG
files in a web browser. Rendered at 1.6 times their size, 992 pixels wide, they are the submitted
images apart from one corrected label (Figure 2B's MNE bar for 10-20 reads 61, not 62; see
MATCH_REPORT.md). To make such a PNG, export the SVG at that width, for example with Inkscape:
`inkscape runs/figures/ohbm_fig1.svg --export-type=png --export-width=992`.

The script says so and writes nothing if a run is in the wrong λ² mode or has no summary, if the two
runs have different numbers of patches, or if the example does not belong to the whitened run: made
with the nominal λ² or another number of patches, renamed, damaged, or left unfinished by an
interrupted run (an example run removes its old table when it starts). Make the example again then.
An example of a patch other than 37 is drawn, with a note that the abstract's Figure 2A shows
patch 37.

**7. Check the methods against MNE-Python** (optional; needs Python). The first command installs
MNE-Python, the second makes NeuroOS write a test problem with its own answers, and the third solves
the problem again with MNE-Python and compares:

```powershell
python -m pip install mne
$env:NEUROOS_XCHECK_DIR = "runs/crosscheck"; julia --project=. scripts/simulate.jl data/fsaverage runs/crosscheck; Remove-Item Env:NEUROOS_XCHECK_DIR
python scripts/crosscheck_mne.py runs/crosscheck
```

Expected last line: `PASS: NeuroOS and MNE-Python agree on the lead field and on all four inverse methods`.

### Options

Set these as `$env:NAME = "value"` before `simulate.jl`, and remove them afterwards with
`Remove-Item Env:NAME`.

| Variable | Effect |
|---|---|
| `NEUROOS_LAMBDA` | `nominal` (default) or `whitened` |
| `NEUROOS_NPATCH` | number of patches (default 1000); `20` gives a quick end-to-end run |
| `NEUROOS_EXAMPLE` | a patch number: writes `example_patch_<n>.tsv` (sLORETA maps at SNR 3 with 10-20, IFCN-25 and HD-256, with the λ² that `NEUROOS_LAMBDA` gives: 1/9, or each layout's own when whitened) and `example_patch_<n>.log`, then stops. Patch 37 with `NEUROOS_LAMBDA=whitened` is the abstract's Figure 2A (step 6) |
| `NEUROOS_XCHECK_DIR` | a folder: writes a 64-electrode, 1500-source problem and NeuroOS's answers as text files for `crosscheck_mne.py` (step 7), then stops |

### Output files

- `run.log`: everything the run printed. The first line names the λ² mode, the numbers of patches and
  threads, and the Julia version.
- `patches.tsv`: one row per patch: centre vertex, hemisphere, region, lobe, depth, number of sources.
- `results.tsv`: one row per head model, layout, SNR, method and patch: the peak's distance from the
  patch (`dmin_mm`), spatial dispersion, whether the peak is in the patch, hemisphere and lobe, and
  where the peak is.
- `summary.tsv` and `summary.md` (from `summarize.jl`): % within 10 mm, median and quartiles of the
  distance, and more, for all patches, basal temporal patches and each lobe.
- `example_patch_<n>.tsv` and `example_patch_<n>.log` (with `NEUROOS_EXAMPLE`): the three sLORETA
  values of every inverse source, and whether it is in the patch; the log names the λ² mode and gives
  each layout's λ² and peak distance.
- `ohbm_fig1.svg` and `ohbm_fig2.svg` (from `ohbm_figures.jl`): the abstract's figures, without captions.

## Layout

| Path | Contents |
|---|---|
| `src/io_freesurfer.jl` | FreeSurfer surface and annotation readers and writers, FIF digitizer points |
| `src/geometry.jl` | areas, normals, sphere fit, ray casting, mesh adjacency, geodesic distances |
| `src/electrodes.jl` | 10-10 positions, layouts, Fibonacci caps, re-referencing, head frame |
| `src/forward_sphere.jl` | multi-shell sphere model and its lead field |
| `src/inverse.jl` | whitening, depth weighting, inverse kernels, localization metrics |
| `examples/one_source.jl` | the example above |
| `scripts/` | template download, simulation, summary, comparison with the abstract, comparison with MNE-Python (`crosscheck_mne.py`), electrode check, and the abstract's figures (`ohbm_figures.jl`, drawn with `svgplot.jl`) |
| `scripts/targets/` | numbers recovered from the original runs, used by `compare_ohbm.jl` |
| `test/runtests.jl` | the test suite |
| `docs/` | the picture at the top of this page |

## Credits and references

- **MNE-Python** (Gramfort et al. 2013) is the reference NeuroOS is checked against. The shell
  coefficients in `sphere_coeffs` follow the formula of its `_fwd_eeg_get_multi_sphere_model_coeffs`,
  and the depth weighting and λ² = 1/SNR² follow its conventions. The code here is written separately,
  in Julia.
- **fsaverage** is FreeSurfer's average brain (Fischl et al. 1999), with the regions of Desikan et al.
  (2006). `fetch_fsaverage.jl` downloads it from the public OpenNeuro dataset
  [ds000248](https://openneuro.org/datasets/ds000248) (CC0). This repository does not contain it.

| Topic | Reference |
|---|---|
| Dipoles in layered spheres | Zhang (1995), Phys Med Biol, [doi:10.1088/0031-9155/40/3/001](https://doi.org/10.1088/0031-9155/40/3/001); Mosher, Leahy and Lewis (1999), IEEE Trans Biomed Eng, [doi:10.1109/10.748978](https://doi.org/10.1109/10.748978) |
| MNE | Hämäläinen and Ilmoniemi (1994), Med Biol Eng Comput, [doi:10.1007/BF02512476](https://doi.org/10.1007/BF02512476) |
| Depth weighting | Lin et al. (2006), NeuroImage, [doi:10.1016/j.neuroimage.2005.11.054](https://doi.org/10.1016/j.neuroimage.2005.11.054) |
| dSPM | Dale et al. (2000), Neuron, [doi:10.1016/S0896-6273(00)81138-1](https://doi.org/10.1016/S0896-6273(00)81138-1) |
| sLORETA | Pascual-Marqui (2002), Methods Find Exp Clin Pharmacol, [PMID 12575463](https://pubmed.ncbi.nlm.nih.gov/12575463/) |
| eLORETA | Pascual-Marqui et al. (2011), Philos Trans R Soc A, [doi:10.1098/rsta.2011.0081](https://doi.org/10.1098/rsta.2011.0081) |
| IFCN electrode array | Seeck et al. (2017), Clin Neurophysiol, [doi:10.1016/j.clinph.2017.06.254](https://doi.org/10.1016/j.clinph.2017.06.254) |
| fsaverage | Fischl et al. (1999), Hum Brain Mapp, [PMC6873338](https://pmc.ncbi.nlm.nih.gov/articles/PMC6873338/) |
| Cortical regions | Desikan et al. (2006), NeuroImage, [doi:10.1016/j.neuroimage.2006.01.021](https://doi.org/10.1016/j.neuroimage.2006.01.021) |
| MNE-Python | Gramfort et al. (2013), Front Neurosci, [doi:10.3389/fnins.2013.00267](https://doi.org/10.3389/fnins.2013.00267) |

## License

GNU Affero General Public License v3.0 or later (AGPL-3.0-or-later); see [LICENSE](LICENSE).
