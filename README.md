# MuRAT.jl

Julia implementation of **MuRAT 4.1** (Multi-Resolution seismic Attenuation
Tomography, MATLAB, https://github.com/LucaDeSiena/MuRAT, release 4.1.2 of
2026-11-28): peak-delay, coda attenuation (Qc) and coda-normalization (Q)
tomography from SAC data.

The code follows the MATLAB functions step by step, uses the same input fields,
fills the same result structure (`Murat.input`, `Murat.rays`, `Murat.PD`,
`Murat.Qc`, `Murat.Q`) and writes the same output tables. On the Mount St. Helens
example it reproduced the results of MATLAB MuRAT 4.0 (see *Validation*). Every
function has a docstring that names its MATLAB counterpart (`?murat_qc` in the Julia
REPL).

## Installation

In the Julia REPL, press `]` to enter the package mode, then:

```
pkg> add https://github.com/LucaDeSiena/MuRAT.jl
pkg> test MuRAT
```

`add` installs MuRAT.jl and all the packages it needs for the computation, the
text tables and the ParaView files.

### Optional features

MuRAT.jl runs the complete analysis (measurements, inversions, tests, text
tables, ParaView files) without any other package. Four packages add optional
features; install only those you need:

| Package | You need it if | Without it |
|---------|----------------|------------|
| CairoMakie | you want the figures (PNG) | no figures (message at the end of the run) |
| MAT | you set `SaveMatFiles = 1` (`.mat` files for MATLAB) | no `.mat` files (message at the end of the run) |
| NCDatasets | your input uses `namev = "LITHO1.0.nc"` | the run stops at the start with an error asking for it |
| GeophysicalModelGenerator (0.8 or later) | you set `topography = true` (topography on the vertical sections of the figures) | the run stops at the start with a message giving the command to install it (if installed, it is loaded automatically) |

Install them with, e.g., `pkg> add CairoMakie MAT`, and load them with `using`
before the run; MuRAT.jl then enables the feature automatically (Julia package
extensions):

```julia
using MuRAT, CairoMakie, MAT     # figures and .mat files
murat = run_murat(input)
```

## Running

A run needs an input file (a `MuratInput`, see *Input*) and is started from the
folder that contains the data folder and `velocity_models/`: the paths in the
input are relative to it, as in MATLAB, and the results go to the `label` folder
there.

```julia
using MuRAT
using CairoMakie, MAT                 # optional: figures, .mat files

cd("/path/to/my/project")             # contains the SAC folder and velocity_models/
input = include("my_input.jl")        # your MuratInput
murat = run_murat(input)
```

**Test data sets.** `examples/` contains the three test data sets of MuRAT
(`sac_MSH`, `sac_Toba`, `sac_Romania`, with their velocity models in
`examples/velocity_models/`; copied from the MuRAT repository), their inputs and
a run script for each. A test run works from any folder; the results go to the
folder you are in:

```julia
using MuRAT
cd("/path/where/results/should/go")
include(joinpath(pkgdir(MuRAT), "examples", "run_MSH.jl"))   # or run_Toba.jl, run_Romania.jl
```

`pkgdir(MuRAT)` gives the folder where MuRAT.jl is installed. The run scripts load
CairoMakie (and NCDatasets for Romania), which must be installed (see *Optional
features*).

**Parallel processing.** The traces are processed with Julia threads (MATLAB:
`parfor`). Start Julia with them, e.g. `julia -t 6`; `Threads.nthreads()` shows
how many are available. In VS Code, set the number of threads with the setting
`julia.NumThreads`. Julia cannot add threads to a running session, so the input
field `workers` (MATLAB: size of the parallel pool) is kept only for
compatibility with the MATLAB input files.

The stages can also be run one by one, like the sections of `MuRAT.m`:

```julia
m = murat_checks(input)      # folders, SAC headers, grid, velocity models
murat_data(m)                # measurements, rays, kernels, data selection
murat_inversion(m)           # peak delay, Qc, Q, checkerboard and spike tests
murat_summary(m)             # average Qc per frequency, Qc-frequency fit
murat_paraview(m)            # ParaView files
murat_matfiles(m)            # .mat files (needs `using MAT`)
murat_plot(m; topo = Topo)   # figures (needs `using CairoMakie`)
```

**Damping.** Since MuRAT 4.1 the damping (and the Tikhonov smoothing) values are
relative to the largest singular value ||A|| of the (weighted) inversion matrix:
`nothing` gives 0.1, 1 weighs model norm and data misfit equally, and the same value
acts alike for Qc and Q. Each inversion prints ||A|| and the absolute weights; a
damping value from an older (4.0) input file is reproduced by dividing it by the
printed ||A||. With `dampingSweepValues = [0.03, 0.1, 0.3]` (for example) `run_murat`
runs the data stage once and the inversion and outputs once per value, in the
folders `<label>_damp_0p03`, ... (`murat_damping_runs`, MATLAB
`Murat_dampingRuns.m`). FISTA warns when it stops at `MaximumIterations` without
converging.

A finished run can be reloaded and plotted again without recomputing it:

```julia
m = murat_load("label/temp/Murat_inverse.jld2")
murat_plot(m; topo = Topo)
```

Runs saved by an earlier version of the package also load: input fields added
since then take their default values.

## Input

`MuratInput` has the fields of `Murat.input` in the MATLAB input files (see
`examples/input_MSH.jl`, `input_Toba.jl` and `input_Romania.jl`, converted from
the MATLAB test inputs). To convert an input
file, copy the values and change:

| MATLAB                              | Julia                               |
|-------------------------------------|-------------------------------------|
| `Murat.input.end = [...]`           | `ending = [...]` (`end` is reserved)|
| `[]`                                | `nothing`                           |
| `'text'`                            | `"text"`                            |
| `[3 6 12 18]`                       | `[3, 6, 12, 18]`                    |
| `Murat.input.originTime = 'o'`      | `originTime = "o"` (header name)    |

Fields that exist only in the Julia version (all optional):

| Field | Default | Meaning |
|-------|---------|---------|
| `velocityFolder` | `"velocity_models"` | folder of the velocity model file |
| `kernelType` | `"differential"` | `"differential"`: kernel at the coda start minus kernel at the coda end (as MuRAT 4.0); `"middle"`: one kernel at the middle of the coda window; `"average"`: mean of the kernels at the centres of `nSubwindows` equal subwindows of the coda window |
| `nSubwindows` | `5` | number of subwindows for `kernelType = "average"` |
| `QcMinRayLength` | `0` | **deprecated** (removed in 0.3; a nonzero value gives a warning): use `minRayLengthQc`. Minimum ray length (km) of the data used for Qc, applied before the mean/median selection; `minRayLengthQc`/`maxRayLengthQc` (m, as MATLAB) are applied after it |
| `QcSelectionCentre` | `"mean"` | Qc outlier selection for `"Linearized"`: `"mean"` keeps Qc⁻¹ < mean + n std (as MATLAB); `"median"` keeps Qc⁻¹ within median ± n · 1.4826 MAD (robust to outliers) |
| `QcSelectionNStd` | `2` | n, width of the Qc selection in standard deviations |
| `plotInterpolation` | `3` | refinement factor of the result and checkerboard maps (1 = flat cells on the grid) |
| `paraviewInterpolation` | `false` | `true` also writes `Results/MuRAT_<f>_Hz_interp.vts`, models and tests trilinearly interpolated on a grid 5 times finer, as the interpolated maps of the `.mat` files (the standard `.vts` stays on the inversion grid) |
| `SaveMatFiles` | `0` | `1` writes the `.mat` files listed in *Outputs* |
| `topography` | `false` | `true` draws the topography on the vertical sections of the figures (see *Topography*) |
| `topographyFile` | `"@earth_relief_15s"` | GMT relief grid for `topography = true` |
| `topographyMargin` | `0.05` | margin (degrees) around the grid limits for the topography |

Fields of MuRAT 4.1 (as in the MATLAB 4.1 input files):

| Field | Default | Meaning |
|-------|---------|---------|
| `dampingValueQc`, `dampingValueQ` | `nothing` (0.1) | damping per frequency, relative to ‖A‖ (absolute in MuRAT 4.0, not interchangeable) |
| `smoothingValueQc`, `smoothingValueQ` | `nothing` | `"Tikhonov"`: weight of a first-difference regulariser per frequency, relative to ‖A‖ (`nothing`/0: none; with smoothing and `nothing` damping, damping is 0) |
| `diffusionConstant` | `"Inverted"` | `"Inverted"`: diffusion constant of the coda-normalization fit estimated from the data; `"Theoretical"`: fixed to D = v_S/(3 B0 Le⁻¹) |
| `dampingSweepValues` | `nothing` | relative damping values of a damping sweep (one run per value) |

`workers` is read but only as the number of threads wanted (see *Running*).

### Topography

The vertical sections of all maps and ray figures can show the topography
profile. Set `topography = true` in the input:

```julia
using MuRAT, CairoMakie
input = include("input_MSH.jl")
input.topography = true            # or topography = true in the input file
murat = run_murat(input)
```

GeophysicalModelGenerator must be installed once
(`using Pkg; Pkg.add("GeophysicalModelGenerator")`); the run then loads it by itself.
If it is not installed, the run stops at the start with a message giving this command.
The topography is downloaded once, at the start of the run, from the GMT data
server (an internet connection is needed; tiles are cached), over the grid limits
plus `topographyMargin` degrees (default 0.05), from the relief grid
`topographyFile` (default `"@earth_relief_15s"`). `murat_plot(murat)` on a loaded
run also follows `topography`. A topography of your own can be passed instead with
the `topo` keyword of `run_murat` or `murat_plot`: the `GeoData` of
`import_topo`, or `(lon, lat, elevation)` in degrees and km.

## Outputs

Inside the `label` folder:

- `TXT/peakdelay_<f>_Hz.txt`, `TXT/Qc_<f>_Hz.txt`, `TXT/Q_<f>_Hz.txt`: same
  columns as MATLAB (model, hit count, checkerboard and spike input and output);
  for Qc the hit count is the number of coda kernels whose sensitivity covers the
  cell, so it is much larger than for Q (both filled since MuRAT 4.2);
- `Results/MuRAT_<f>_Hz.vts`: all models and tests for ParaView, on the nodes of the
  inversion grid (not interpolated); with `paraviewInterpolation = true` also
  `Results/MuRAT_<f>_Hz_interp.vts`, interpolated on a grid 5 times finer;
- `Tests/LCurve/*.txt`: L-curve values (residual norm, solution norm,
  regularization parameter);
- `Tests/DataHeaders.txt`: table of the SAC headers;
- `temp/Murat_checks.jld2`, `temp/Murat_forward.jld2`: the run after the checks
  and after the data stage; `temp/Murat_inverse.jld2`: only the inversion results
  (compressed; `murat_load` on the inverse file adds them to the forward run, so
  keep the two files together); in a damping sweep, the first run folder has one
  `temp/Murat_inverse_damp_<value>.jld2` per run;
- figures (PNG) in `Rays`, `Tests`, `Results`, `Checkerboard`, `Spike` and
  `Kernels`, with `using CairoMakie`;
- empty output folders are removed at the end of the run (as MATLAB MuRAT 4.2,
  `murat_remove_empty_folders`); `murat_inversion` and `murat_plot` recreate them;
- with `SaveMatFiles = 1` and `using MAT`:
  - `matfiles/*.mat`: per frequency `PD_inter`, `PD_not_inter`, `Qc_inter`,
    `Qc_not_inter`, `Q_inter`, `Q_not_inter`, `hitmap`, `Qc_check_in`,
    `Qc_check_out`, with the file and variable names of `Murat_plot.m` (since
    MuRAT 4.2, `Q_inter`/`Q_not_inter` replace `Q_<f>_Hz.mat`);
  - `Murat_summary.mat`: the `Murat` structure (variable `Murat`) without its
    largest arrays (inversion matrices, ray paths), whose names are listed in
    `Murat.skippedFields`.

In Julia the results are in the same places as in the MATLAB structure
(`murat.Qc.inverseQc`, `murat.Qc.modvQc`, `murat.PD.peakDelay`, `murat.Q.modvQ`,
`murat.rays.locationsDeg`, ...). The derived settings that MATLAB adds to
`Murat.input` (grid, velocity models, file list, headers) are in `murat.grid`.

## Differences from MATLAB MuRAT 4.1

### Computation

- **Inversion methods**: only `"Tikhonov"` (FISTA with non-negativity, optional
  first-difference smoothing) is implemented, the method of the three MuRAT 4.1
  examples. `"Particle"`, `"Annealing"` and `"Global"` (MATLAB Global Optimization
  Toolbox) stop with an error.
- **LITHO1.0** velocity models are read with NCDatasets (`using NCDatasets` before
  the run); the profile matches MATLAB `Murat_readLithos1` to single precision.
- **Kernels**: `kernelType = "differential"` is the MATLAB 4.0 and 4.1 computation; the
  `"middle"` and `"average"` options have no MATLAB 4 counterpart. With `"differential"` only the
  two kernels needed are computed (no kernel figure inside the data loop).
- **Random numbers**: the FISTA solver starts its step-size estimate from random
  numbers (seed 0, `murat_inversion(m; seed = 0)`), which cannot reproduce
  MATLAB's; Q maps differ by a few percent (see *Validation*).
- **3D `griddata`** uses Qhull's Delaunay triangulation; on a regular grid the
  triangulation is not unique, so rescaled velocity models differ slightly from
  MATLAB at some nodes.
- **Components** (2 or 3): a component rejected in the data stage (NaN measurements,
  e.g. coda window cut by the end of that file) is skipped when the components of a
  recording are averaged. In MATLAB 4.1 it makes the averages of the recording NaN,
  so its other components are lost.
- **Parallel processing**: Julia threads instead of a MATLAB parallel pool
  (`workers`, see *Running*).
- **Damping sweeps**: the inversion results of each run are saved next to the forward
  data of the first run folder (`temp/Murat_inverse_damp_<value>.jld2`) instead of a
  full `Murat_damp_<value>.mat` in each run folder.

### Files and folders

- An existing `label` folder is moved to the first free name among `label_old1`,
  `label_old2`, ... (as MATLAB MuRAT 4.1; nothing is deleted). Intermediate
  results are compressed JLD2 files in `label/temp` instead of
  `.mat` files in `./temp`, and `Murat_inverse.jld2` contains only the inversion
  results instead of repeating the whole structure. To redo only the inversion,
  e.g. with other damping values, load `Murat_forward.jld2` (or the inverse file),
  change `m.input` and call `murat_inversion(m)`, `murat_summary(m)`.
- `DataHeaders` is a tab-separated text file instead of an Excel file.
- `.mat` files only with `SaveMatFiles = 1`. `matfiles/` also contains the
  `hitmap` and `Qc_check_in/out` files (not saved by MATLAB 4.0 and 4.1), and
  `Murat_summary.mat` replaces the full `Murat.mat` (several GB for large data
  sets). No `.fig` files.
- No `Results/Parameter` folder (the parameter-separation map is disabled in
  MATLAB and not implemented).

### Figures

Made with Makie; same content as MATLAB, different layout:

- **Maps** (results, checkerboards, spikes, hit maps, kernels): three 2D panels
  instead of 3D slices — horizontal section on the left with the aspect of the
  real distances, west-east and south-north sections on the right with vertical
  exaggeration ×2 and **depth** (km, positive down) instead of altitude.
- **Section positions**: results and checkerboards are taken at the exact
  `sections` positions and interpolated `plotInterpolation` times finer (MATLAB:
  fixed `divi = 5` and Gaussian smoothing). Hit maps and spikes are flat cells on
  the grid planes nearest to `sections`; kernel sections pass through the kernel
  maximum.
- **Topography** profile on all vertical sections with `topography = true` in the
  input, or when `topo` is given.
- **Hit map**: `hot` colour map saturated at 50 rays (as `Murat_hitmap.m`).
- **Qc test**: only the measurements within mean ± 1 std, with their 500-point
  moving mean (MATLAB 4.0 and 4.1 plot all measurements and a Picard plot below).
- **Peak-delay test**: logarithmic axes labelled in seconds.
- **Rays**: map view and projections on the west-east and south-north planes;
  no coastline or location panels.
- **L-curves** are saved for every inversion, including the checkerboard and spike
  tests as in MuRAT 4.1 (PNG and TXT).

### MATLAB behaviour kept on purpose

To reproduce the MATLAB results, these details are kept as they are: MATLAB's
colon operator (`a:d:b`) and `round` (halves away from zero); the ray-cell
assignment in `Murat_segments` (sub-segments go to the cell after the one
containing their midpoint, and only ray points with positive x and y are used); the
L-curve without the
residual outside the range of the matrix (MATLAB passes the full `U` of the
SVD); the declustering grid (latitude and longitude steps follow the original code); only
the first column of the first Paasschens sample is corrected.

**Qc weights and `"Peak"` windows (MuRAT 4.1.1).** `murat_qc` stores the correlation
coefficient `|R|` for `"Linearized"` and the misfit uncertainty σ for `"NonLinear"`.
`murat_weight_qc` turns them into weights, |R|² and 1/σ² (the MuRAT 4.0 weights),
used by the Qc inversion, the weighted average Qc and the Qc declustering, which
keeps the pair with the highest weight. `"Linearized"` measurements are kept when
|R| > `fitTresholdLinear`. MATLAB 4.1.0 weighted `"NonLinear"` data by σ² (the worst
fits had the largest weight), rejected no `"Linearized"` measurement for its
correlation, and declustered `"Linearized"` data on the smallest |R|; 4.1.1 fixed
these, as here. With `lapseTimeMethod = "Peak"` each frequency uses its own coda
window for the kernels, the Qc measurement and the coda energies (MuRAT 4.1.1;
4.0 averaged the lapse times for the kernels and used the first frequency's
window for Qc).

Also kept from MATLAB: the Q checkerboard output (column 7 of `modvQ`) keeps the Qc
checkerboard output in cells not crossed by Q rays (MATLAB copies columns 6-8), and
the FISTA iteration-limit warning is also given when the stopping test is met exactly
at the last iteration.

## Validation

The validation below was done for the port of MuRAT 4.0. The MuRAT 4.1 changes
(relative damping, FISTA warm start, Tikhonov smoothing, Qc weights, coda constant
per ray and diffusion constant, declustering of repeated locations, damping sweeps)
were ported from the MATLAB 4.1.0 code and checked with Julia versions of the MATLAB
tests (`Tests/TestRelativeDamping.m`, `Tests/TestTikhonovSmoothing.m`) and unit tests
of the new functions, but not compared with MATLAB 4.1 runs. The data stage of 4.1
differs from 4.0 only where 4.1 changed it (declustering of repeated locations, the
`"Linearized"` Qc uncertainty and the coda window for `"Travel"`). The 4.1.1 fixes
(Qc weights and selection, `"Peak"` windows) were ported from the MATLAB 4.1.1 code
with the same unit tests as MATLAB `Tests/TestQcWeights.m` and
`Tests/TestPeakLapseTime.m`. The 4.1.2 fixes (`"NonLinear"` uncertainty from the misfit probability density,
square-root data weights in the Qc inversion) were ported from the MATLAB 4.1.2 code,
including the follow-up that gives NaN misfits zero probability, and compared with
MATLAB runs: on Toba (`"Linearized"`) and Mount St. Helens (`"NonLinear"`,
`fitTresholdLinear = 0`) the retained Qc data are identical at every frequency and the
Qc model sums agree within 7e-7.
The changes of MATLAB PR #82 (MuRAT 4.2 dev: hit counts of Qc and Q, Qc ray-length
limits `minRayLengthQc`/`maxRayLengthQc`, `Q_inter`/`Q_not_inter` `.mat` files, removal
of empty output folders) were compared with MATLAB master a43bfb7: the Qc hit counts are
identical cell by cell on Mount St. Helens and Toba.
The ray-tracing fixes of MATLAB 4.1.1 (`Murat_cornering`: points on the grid edges;
`Murat_velocity`/`Murat_veldicity`: velocity extended continuously outside the grid;
`Murat_traveling`: travel times in ms in both branches; `Murat_tracing`: tolerance in
ms, warning instead of an error at the point limit, travel times on the final ray) were
ported with the Julia version of `Tests/TestRayTracing.m` and compared with MATLAB
master a43bfb7. On Toba (1D model) the peak-delay models agree to 1e-14 and the
peak-delay, Qc and Q hit counts are identical; the Q models correlate ≥ 0.99997
(they differed by up to 0.6% in correlation before the port). On Mount St. Helens the
crossed cells, retained data and coda constants are the same as MATLAB (within 1e-6);
a few cells differ because of the 3D-model triangulation (see below).

MuRAT.jl was compared with MATLAB MuRAT 4.0 (R2025b) on the three test data sets
distributed with MuRAT (`sac_MSH`, `sac_Toba`, `sac_Romania`, with the input
files in `examples/`), using `inversionMethod = 'Tikhonov'` in both:

| | Mount St. Helens | Toba | Romania |
|---|---|---|---|
| Data | 448 traces, 4 frequencies | 863 recordings (3 components), 2 frequencies | 1059 traces, 4 frequencies |
| Velocity model | 3D (`modvMSH.txt`) | 1D (`iasp91.txt`) | 1D LITHO1.0 |
| Qc measurement | NonLinear | NonLinear, `fitTresholdLinear = 0` | Linearized |
| Velocity grid | median rel. diff. 1e-12 (max 6e-3, triangulation) | ≤ 2e-13 | ≤ 7e-8 (single precision) |
| Peak delays, travel times | identical / ≤ 1e-11 | identical | identical |
| Qc⁻¹, Qc kernels, peak-delay matrix | ≤ 3e-5 | ≤ 1e-6 | ≤ 5e-6 |
| Energy ratios | median 1e-8 | median 3e-5 | median 2e-7 |
| Selected data (all masks) | identical | identical | identical |
| Final maps, correlation (PD / Qc / Q) | 0.988-0.9997 / 1.0000 / ≥ 0.997 | 1.0000 / 1.0000 / 1.0000 | 1.0000 / 1.0000 / 1.0000 |
| Misfit reductions | same | same | same |

The data stage is compared on MATLAB's velocity models (only the data loop
differs), the final maps on Julia's own models: the small map differences for
Mount St. Helens come from the 3D velocity model, whose Delaunay triangulation of
a regular grid is not unique (MATLAB and Qhull choose differently).

Time (Apple M-series): Mount St. Helens MATLAB 75 s (serial), Julia 15-25 s
with 6 threads. On a data set of about 180,000 traces and 2 frequencies, a
complete Julia run with figures takes about 14 minutes with 6 threads.

## MATLAB → Julia functions

| MATLAB | Julia (file) |
|--------|--------------|
| `Murat_checks`, `Murat_modv1D`, `Murat_modv3D`, `Murat_rescale` (`fillNaN3`), `Murat_readLithos1` | `murat_checks`, `murat_modv1d`, `murat_modv3d`, `rescale_field` (`fill_nan3`), `read_litho1` (checks.jl, interpolation.jl, ext/MuratNCExt.jl) |
| `fget_sac`, `Murat_testData` | `read_sac`, `test_data` (io_sac.jl) |
| `Murat_dataParallelized`, `Murat_data` | `murat_data` (data.jl) |
| `Murat_envelope`, `Murat_location`, `Murat_picking`, `Murat_originTime`, `Murat_peakDelay(Check)`, `Murat_codaCheck`, `Murat_Qc`, `Murat_body` | `murat_envelope`, `murat_location`, `murat_picking`, `murat_origin_time`, `murat_peak_delay(_check)`, `murat_coda_check`, `murat_qc`, `murat_body` (measurements.jl) |
| `Murat_rays`, `Murat_tracing`, `Murat_bending`, `Murat_traveling`, `Murat_velocity`, `Murat_veldicity`, `Murat_cornering`, `Murat_segments` | same names in snake_case (rays.jl) |
| `Murat_kernels`, `Murat_paasschensFunction`, `Murat_codaMatrix` (`fixKernelLocal`) | `murat_kernels`, `paasschens`, `convolution_catalog`, `murat_coda_matrix_differential` (`fix_kernel!`), `murat_coda_matrix` for `kernelType = "middle"`, `murat_coda_matrix_average` for `"average"` (kernels.jl) |
| `Murat_selection`, `Murat_dataWarning`, `Murat_components`, `Murat_retainPeakDelay`, `Murat_retainQc`, `Murat_declustering` | same names in snake_case (selection.jl) |
| `Murat_inversion`, `Murat_inversionQc`, `Murat_inversionQ`, `Murat_tikhonovQc/Q`, `Murat_tikhonov_nonneg_fista`, `Murat_gradientOperator`, `Murat_regulariser`, `Murat_printRegularisation`, `Murat_codaConstant`, `Murat_lsqlinQmean`, `Murat_smoothing`, `Murat_inputTesting`, `l_curve_tikh_svd` | `murat_inversion`, `murat_inversion_qc`, `murat_inversion_q`, `tikhonov_solve`, `tikhonov_nonneg_fista`, `murat_gradient_operator`, `murat_regulariser`, `murat_print_regularisation`, `murat_coda_constant`, `murat_lsqlin_qmean`, `murat_smoothing`, `murat_input_testing`, `l_curve_tikh_svd` (inversion.jl) |
| `MuRAT.m`, `Murat_dampingRuns` | `run_murat`, `murat_damping_runs` (MuRAT.jl) |
| `Murat_plot` and `Murat_image*` | `murat_summary`, `murat_paraview` (output.jl), `murat_matfiles` (ext/MuratMATExt.jl), `murat_plot` (ext/MuratMakieExt.jl) |
| `Murat_fold`, `Murat_unfold`, `Murat_unfoldXYZ`, `Murat_DDcoordinates`, `Murat_checkerboard3D`, `envelope(...,'rms')`, `fillmissing(...,'nearest')`, `interp1(...,'pchip')`, `distance`, `reckon`, `fit(...,'Robust','on')`, `fminbnd` | `fold_field`, `unfold_mesh`, `unfold_xyz`, `dd_coordinates`, `checkerboard3d`, `rms_envelope`, `fill_nearest!`, `pchip`, `geodistance`, `georeckon`, `robust_line_fit`, `fminbnd_matlab` (utils.jl, geodesy.jl, interpolation.jl) |

## Credits and license

MuRAT.jl is a Julia implementation of MuRAT
(https://github.com/LucaDeSiena/MuRAT), Copyright (c) 2024 Luca De Siena and
Authors (see MuRAT's `AUTHORS.md`), released under the MIT License. The MuRAT
copyright and permission notice are included in [`LICENSE.md`](LICENSE.md), as
the MIT License requires for copies and derived works. MuRAT.jl itself is
released under the same MIT License, Copyright (c) 2026 Chiara Nardoni and
Luca De Siena.

The test data sets and velocity models in `examples/` are copied from the MuRAT
repository.

If you use MuRAT.jl, please cite this Julia implementation (see
[`CITATION.cff`](CITATION.cff)) together with MuRAT (see its `CITATION.cff` and
Zenodo DOI, [10.5281/zenodo.13996751](https://doi.org/10.5281/zenodo.13996751)).

## How MuRAT.jl was developed

MuRAT.jl was ported from the MATLAB code of MuRAT 4.0, and updated to MuRAT 4.1,
with the help of Claude (Anthropic), an AI coding assistant, under the direction of
the authors. The authors reviewed the code, decided on the changes from MATLAB
(documented in *Differences from MATLAB MuRAT 4.1*) and validated the results of the
4.0 port against MATLAB on the three MuRAT test data sets (see *Validation*). The authors are responsible
for the code.
