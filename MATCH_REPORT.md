# NeuroOS 0.1.0 rebuild: match against the original runs and the OHBM 2027 abstract

17 December 2026. The check against MNE-Python was added on 26 December 2026.

## Verdict

The rebuilt NeuroOS reproduces the original 0.1.0 simulation **exactly**. Every number recovered
from the two original runs matches to the last printed digit: geometry, patch sample, regularization
values, all 1,020 percentage cells, all 510 median errors, peak depths, noiseless results and the
example source. That includes the whitened run behind the submitted abstract. All 28 percentages
in the abstract's Results text are reproduced, and so is the Figure 2A example: the 10-20 peak lies
23.3 mm from the source, and the IFCN and 256-electrode peaks lie inside it.

Some parts of the rebuilt whitened run had no original numbers to compare. Its recovered printout
has no SNR 10 tables, no noiseless tables and no SNR 1 table for the 25:1 skull, and its recovered
log holds 12 of its 18 λ² lines (missing: the wrong-skull model's bipolar and 10-20 lines, and the
25:1 skull's bipolar, 10-20, IFCN and 64-electrode lines). None of these is quoted in the abstract.
The missing λ² lines are covered indirectly: the tables that use them match exactly. The noiseless
tables use λ² = 1/9 in both runs and are identical to the nominal run's, which match.

No simulation number in the submitted abstract's text needs correcting. One label in its Figure 2B
does: the MNE bar for 10-20 should read 61, not 62 (59 of 96 sources, 61.46 %; see Figures).

## What was compared

| | Original (recovered) | Rebuilt |
|---|---|---|
| Nominal run: λ² = 1/SNR², fixed (Figure 1B) | the run's own per-cell printout | `simulate.jl`, `NEUROOS_LAMBDA=nominal` |
| Whitened run: λ² set per layout (Figure 1A, Figure 2B, all Results text) | the run's own per-cell printout and its 12 logged λ² lines | `simulate.jl`, `NEUROOS_LAMBDA=whitened` |
| Abstract | the submitted text (Methods, Results, Figure 2A) | `scripts/compare_ohbm.jl` |

Figure 2A's maps come from the example block (`NEUROOS_EXAMPLE=37`), run with
`NEUROOS_LAMBDA=whitened` as the original was. In the original's final version the example used the
run's per-layout λ² rule: here 0.1778 (10-20), 0.2079 (IFCN-25) and 0.9665 (HD-256), with the same
noise as the run. Its peaks are therefore the whitened run's: 23.3 mm from the source with 10-20,
inside it with IFCN and 256 electrodes. The nominal run puts these three peaks in the same places.
An earlier original version used λ² = 1/9 for all three layouts. The first rebuild followed that
version, and the figure comparison below caught the difference.

Figure references follow the final version of the abstract (Figure 1: λ² matched to each layout (A)
or fixed at 1/9 (B)). Both runs match the originals in full, so a version whose numbers came from the
nominal run is reproduced as well.

The original printouts were recovered word for word from the saved log of the work that produced the
abstract. They are in `scripts/targets/`. Both rebuilt runs used 1000 patches and 4 threads, with
Julia 1.13.4 on Linux. They took 165 s (nominal) and 185 s (whitened); the originals took 171 s and
173 s.

## Results

| Check | Matching |
|---|---|
| Geometry log lines: sphere centre and radii, 452 electrodes and the 26.4° landmark plane, 18,742 / 74,969 sources and 1287 cm² of cortex, lead-field size, 209–1131 sources per patch | 5 of 5 identical |
| Patch sample: median 566 sources; depth median 33.55 mm, range 19.47–74.85 mm; lobes 369/254/192/125/39/21; hemispheres 516/484 | identical |
| Whitened λ² (12 logged layout and head-model lines × 4 SNRs) | 48 of 48 identical |
| Nominal run, % within 10 mm (3 head models × 4 SNRs × 6 layouts × 5 methods, all and basal temporal) | 720 of 720 identical |
| Nominal run, median Dmin | 360 of 360 identical |
| Whitened run, % within 10 mm (5 head-model and SNR blocks × 6 × 5, all and basal temporal) | 300 of 300 identical |
| Whitened run, median Dmin | 150 of 150 identical |
| Mean peak depth (MNE, dSPM, sLORETA × 6 layouts), both runs | 36 of 36 identical |
| Noiseless runs, % of peaks inside the patch (6 layouts × 5 methods), both runs | 60 of 60 identical |
| Example patch 37 (left fusiform), sLORETA peak distance and region, 6 layouts, both runs | 12 of 12 identical |
| Percentages in the abstract's Results text | 28 of 28 reproduced |
| Verdict of `compare_ohbm.jl`, counting every check above | `PASS (exact)`: 1725 of 1725 |

Had the patch sample not been recovered, a statistical match (each cell within about two binomial
standard errors) would have been accepted. That fallback was not needed: every cell is exact.

## The abstract, number by number

Whitened run (λ² per layout) unless marked "fixed λ²"; matched head model, SNR 3.

| Abstract statement | Abstract | Rebuilt |
|---|---|---|
| 10-20 average reference: sLORETA / eLORETA / dipole scan | 78 / 76 / 79 % | 78.0 / 76.4 / 79.3 % |
| 10-20 average reference: MNE / dSPM | 34 / 42 % | 33.6 / 41.8 % |
| dSPM peaks too deep on average | 13–14 mm | 12.9 (bipolar), 14.2 (10-20), 13.5 (IFCN) mm |
| Bipolar montage, sLORETA | 74 % | 73.5 % |
| Basal temporal, sLORETA: 10-20 → bipolar | 79 → 73 % | 79.2 → 72.9 % |
| sLORETA with IFCN / 64 / 256 electrodes | 85 / 92 / 95 % | 84.6 / 91.6 / 95.3 % |
| Dipole scan with 256 electrodes | 99 % | 98.6 % |
| Fixed λ² = 1/9: sLORETA with 64 → 256 electrodes | 82 → 75 % | 82.2 → 75.4 % |
| Basal temporal, sLORETA: IFCN; 64 and 256 caps | 97 %; 96 and 98 % | 96.9 %; 95.8 and 97.9 % |
| Basal temporal, eLORETA: 10-20 → IFCN; 64 and 256 caps | 80 → 95 %; 92 and 97 % | 80.2 → 94.8 %; 91.7 and 96.9 % |
| Basal temporal, dipole scan: IFCN; caps | 96 %; 98–99 % | 95.8 %; 97.9 (64) and 99.0 (256) % |
| Wrong skull (80:1 model for 25:1 data), sLORETA, 10-20 | 81 → 76 % | 80.8 → 75.6 % |
| Wrong skull, sLORETA, 64 electrodes | 95 → 91 % | 95.3 → 91.0 % |
| Figure 2A: 10-20 peak distance; IFCN and 256 | 23 mm; inside | 23.3 mm; inside (0.0 mm) |
| Methods: patches, median dipoles, basal temporal patches, source counts | 1000, 566, 96, 74,969 / 18,742 | identical |

## Two details the exact match depended on

1. **Order of the named electrodes.** The script keeps the 68 named 10-10 electrodes in one list. The
   noise generator gives each electrode its own sensor-noise sample, in list order. The original
   order was not recovered. The rebuild first put the list in cap order. With cap order, every result
   that does not depend on that assignment already matched: the 128 and 256 caps within 0.1 point,
   and every λ². But in the matched SNR 3 table the 10-20, IFCN and 64-electrode cells were off by up
   to 2.8 points, and the Figure 2A peak moved to 7.1 mm. Six orders were tested, and only
   alphabetical order reproduced the original, so the rebuild uses it. The order is inferred from the
   match, not recovered. It is the one detail settled by the accuracy numbers themselves instead of
   by geometry: the order changes no geometry, only which noise sample each electrode receives. Four
   alternative constructions of the electrode positions were also tested; none came close (at most 1
   of 20 cells).
2. **Two-decimal distances in the original nominal run.** That run wrote each peak distance with 2
   decimals, so a distance of 10.003 mm counted as "within 10 mm". The later version, used for the
   whitened run, writes 4 decimals, and the rebuild keeps that. The comparison script counts the
   nominal cells the original way. Counted with 4 decimals, 107 of the 720 nominal cells move by one
   patch: at most 0.2 points over all 1000 patches, or 1.1 points over the 96 basal temporal
   patches. No number in the abstract changes.

## Figures

`scripts/ohbm_figures.jl` draws both figures from the rebuilt runs and the example. They were
rendered at the submitted size, 992 pixels wide, with headless Chromium (through Playwright, at 1.6
times the SVG's size), and compared pixel by pixel with the submitted images. No pixel of Figure 1
differs by more than 8 of 255 grey levels. In Figure 2, 55 pixels (0.006 %) differ by more than 32
grey levels: 41 belong to the one corrected label below, and 14 lie on edges in the brain views (the
outlines of the brains and of their coloured patches). The mean difference is 0.07 grey levels in
Figure 1 and 0.13 in Figure 2. Another renderer, Inkscape for example, draws text and edges a little
differently, so its PNGs will differ from the submitted images somewhat more.

- Every bar height and value label comes from the rebuilt summaries. One label differs from the
  submitted figure, on purpose: Figure 2B's MNE bar for 10-20 reads 61 where the submitted figure
  shows 62. 59 of the 96 basal temporal sources were within 10 mm, 61.46 %; the summary printed
  61.5, and the original figure code rounded that printed value again, to 62. The rebuild rounds the
  exact percentage once. The bars are still drawn from the printed values, as in the submitted
  figures.
- All text (titles, legends, tick, value and group labels, the colour bar's labels) falls on the
  same pixels as in the submitted figures, and so do the axes, tick marks, gridlines and legend
  swatches.
- In the four brain panels, the coloured areas overlap the submitted ones by 97 to 99.5 %
  (intersection over union). With λ² = 1/9 for the example the overlap was 67 % for HD-256.
- The colour bar is a smooth gradient through the hot map's four knots, where the original drew 128
  steps; the two differ by at most 7 of 255 levels in any colour channel.

The original figure code was not recovered. Its fragments were: the drawing toolkit's
documentation, a listing of some of its lines, and an earlier draft of the figure script. The
rebuild follows them where they reach, and measurements of the submitted images elsewhere. From the
fragments:
- the y axis starts 22 units in, 18 more with a y label, plus the widest tick label at 0.56 em per
  character;
- tick labels end 7 units left of the axis and are placed by their middle; group labels start 8
  units below the axis and are placed by their top; value labels sit 4 units above their bar; the
  colour bar's tick labels start 5 units below the bar;
- the title is size 14, group labels 12 and value labels 10;
- every triangle of the brain surface is grown by 0.2 units on each edge, which hides the seams
  between neighbours;
- the hemispheres are 6 mm apart.

Measured on the submitted images:
- where the baseline of text placed by its middle or its top falls: 0.35 and 0.765 font sizes below
  the given point;
- the plot's lower edge, 12 + 14.5 units per group-label line above the panel's lower edge; the y
  axis, which starts 2 units above the top tick; group-label lines, 1.2 × 12 units apart; the legend
  swatches, whose top is 0.725 font sizes above the legend's baseline;
- the colours: axes, tick marks and the colour bar's outline in #4d4d4d, labels in #444444, and a
  gridline at every tick, the x axis drawn over the lowest;
- the colour bar's outline and tick marks: the ticks 3.5 units long, attached to the bar.

## Check against MNE-Python

The abstract's Methods quote agreement with MNE-Python within 1.2×10⁻⁷. That check was repeated with
the rebuilt code on 26 December 2026, with MNE-Python 1.13.2 and `scripts/crosscheck_mne.py`: 64
electrodes, 1500 cortical sources, and 10 single dipoles with sensor noise.

| Compared | Relative difference |
|---|---|
| Lead field, exact series (MNE-Python's shell coefficients and SciPy's Legendre polynomials) | 8.9×10⁻¹⁶ |
| Lead field, MNE-Python's own forward solution, which approximates the series with three fitted dipoles | 1.4×10⁻³ |
| MNE estimates (λ² = 1/9) | 7.1×10⁻⁸ |
| dSPM estimates | 1.1×10⁻⁷ |
| sLORETA estimates | 7.5×10⁻⁸ |
| eLORETA estimates | 7.5×10⁻⁸ |

Each method's peak was the same source in 10 of 10 cases. MNE-Python's estimates start from the lead
field in the first row, so they use nothing computed by NeuroOS. MNE-Python's depth weighting was set to
the recipe NeuroOS uses (`limit_depth_chs="whiten"`, `combine_xyz=False`), which is not its default. Its
sLORETA values differ from NeuroOS's by one constant, which does not move a peak. The dipole scan is not
part of this check.

The differences of about 10⁻⁷ are rounding: MNE-Python converts the lead field to single precision. With
that conversion switched off, the four methods agree to within 5.5×10⁻¹⁵.

The test suite also compares the forward model with a 1024-bit boundary-value solution for the shell
coefficients (largest error 2.9×10⁻¹⁵) and with the closed-form single-sphere potential
(7.2×10⁻¹⁵).

## Known limitations, kept on purpose

The rebuild reproduces 0.1.0, including these simplifications:

- T7/T8 and T9/T10 sit about 1 cm forward of their template positions.
- 53 of the 1000 patches cover less than 9 cm² of cortex, because the medial wall counted toward the
  area of a growing patch (hence "about 10 cm²").
- A quarter of the simulated dipoles lie on a mesh vertex that also carries an inverse source, about
  1.3 mm away on the white surface. This may flatter every method slightly.

Fixing all three, and adding an outside check of the dipole scan, are the first candidates for a later
version.

## Reproduce

From the package folder, after `scripts/fetch_fsaverage.jl` (see README.md):

```powershell
julia -t 4 --project=. scripts/simulate.jl data/fsaverage runs/nominal
$env:NEUROOS_LAMBDA = "whitened"; julia -t 4 --project=. scripts/simulate.jl data/fsaverage runs/whitened; Remove-Item Env:NEUROOS_LAMBDA
julia --project=. scripts/compare_ohbm.jl runs/nominal runs/whitened scripts/targets runs
```

The last command prints every check above and ends with
`PASS (exact): all 1725 checks equal the original runs and the abstract`. It also writes
`runs/match_cells.tsv`, with one row per compared cell: the original value, the rebuilt value, the
difference and a verdict.

Figure 2A's maps (sLORETA for 10-20, IFCN-25 and HD-256, with the whitened λ²) and the two figures
are made by:

```powershell
$env:NEUROOS_LAMBDA = "whitened"; $env:NEUROOS_EXAMPLE = "37"; julia -t 4 --project=. scripts/simulate.jl data/fsaverage runs/whitened; Remove-Item Env:NEUROOS_EXAMPLE, Env:NEUROOS_LAMBDA
julia --project=. scripts/summarize.jl runs/nominal
julia --project=. scripts/summarize.jl runs/whitened
julia --project=. scripts/ohbm_figures.jl data/fsaverage runs/whitened runs/nominal runs/whitened/example_patch_37.tsv runs/figures
```
