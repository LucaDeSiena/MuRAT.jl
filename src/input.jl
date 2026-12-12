# MuRAT input settings and the Murat result container.

"""
    MuratInput(; kwargs...)

User settings of a MuRAT run. Field names are the same as in the MATLAB input
files (`Murat.input.<name>`); the only exception is `end`, a reserved word in
Julia, which is called `ending`. Empty MATLAB values (`[]`) are `nothing`.
See `examples/input_MSH.jl` for a complete input.
MATLAB: the `Murat.input` structure filled by the input script (e.g. `Murat_inputMSH.m`).
Fields without a default are mandatory keywords.

# Fields (units as in the MATLAB input file)
- `dataDirectory`: folder with the SAC files; `label`: output folder name.
- `workers`: kept for compatibility with the MATLAB input files (MATLAB: size of
  the parallel pool). Julia cannot add threads to a running session: start Julia
  with them, e.g. `julia -t 6`.
- `originTime`, `PTime`, `STime`: SAC header fields with origin, P and S times
  (`"o"`, `"a"`, `"t0"` ... `"t9"`); `POrS`: phase used, 2 = P, 3 = S.
- `centralFrequency`: central frequencies (Hz); `envelopeSmoothTime`: envelope
  smoothing time (s); `components`: 1, 2 or 3 components (order E, N, Z);
  `declustering`: grid-division factor for declustering (`nothing` = no declustering).
- `minimumPeakDelay`, `maximumPeakDelay` (s); `stDevPD`: number of standard
  deviations used to keep peak delays close to the average log trend.
- `bodyWindow`: direct-wave (and noise) window length (s); `startNoise`: start of
  the noise window (s); `tresholdNoise`: minimum coda-to-noise energy ratio.
- `lapseTimeMethod`: `"Constant"`, `"Peak"` or `"Travel"`; `startLapseTime`: coda
  start (s after origin) for `"Constant"`, travel-time multiplier for `"Travel"`;
  `codaWindow`: coda window length (s); `mintravel`, `maxtravel`: accepted travel
  times (s); `albedo`, `iExtinctionLength` (1/km): one value per frequency;
  `diffusionConstant`: `"Inverted"` (default) estimates the diffusion constant of the
  coda-normalization fit from the data, `"Theoretical"` fixes it to
  D = v_S/(3 B0 Le⁻¹) (MuRAT 4.1);
  `kernelTreshold`: factor dividing the grid for the kernel computation;
  `kernelType`: `"differential"` (default, MuRAT 4.0: kernel at the coda start minus
  kernel at the coda end), `"middle"` (MuRAT 3: kernel at the middle of the coda
  window) or `"average"` (mean of the kernels at the centres of `nSubwindows`
  equal subwindows of the coda window; `nSubwindows`, default 5);
  `QcMeasurement`: `"Linearized"` or `"NonLinear"`; `fitTresholdLinear`: threshold
  used to retain Qc measurements (`Murat_retainQc`): for `"Linearized"`, the minimum
  absolute correlation coefficient |R| of the linear fit (|R|, not R²: 0.3 keeps fits
  with R² above 0.09; kept fits are weighted by R²); for `"NonLinear"`, the maximum
  uncertainty σ (0 = no threshold).
- `QcMinRayLength`: **deprecated** (removed in MuRAT.jl 0.3), use `minRayLengthQc`.
  Minimum ray length (km) of the data used for Qc (default 0), applied before the
  mean/median selection.
- `minRayLengthQc`, `maxRayLengthQc`: ray-length limits (m) of the data used for Qc,
  applied after the Qc selection as in `Murat_selection.m` (MuRAT 4.2; defaults 0 and
  `Inf`: no limit). Data outside them are also left out of Q, which only uses data
  retained for Qc.
  `QcSelectionCentre`: `"mean"` (default, MuRAT: keep Qc⁻¹ < mean + n std) or
  `"median"` (keep Qc⁻¹ within median ± n · 1.4826 MAD, robust to outliers);
  `QcSelectionNStd`: n (default 2). The mean/median selection is used only with
  `QcMeasurement = "Linearized"`; peak delay and Q are unchanged.
- `origin`, `ending`: grid corners `[lat, lon, altitude in m]`; `gridLat`, `gridLong`,
  `gridZ`: number of nodes; `sections`: figure sections `[lat, lon, altitude in m]`.
- `availableVelocity`: 0 = 1D model, 1 = 3D model; `namev`: model file name;
  `averageVelocityP`, `averageVelocityS`: average velocities (km/s).
- `inversionMethod` (`"Tikhonov"`, ...), `MaximumIterations`, `MaximumStallIterations`,
  `PlotInversion`; `dampingValueQc`, `smoothingValueQc`, `dampingValueQ`,
  `smoothingValueQ`: one value per frequency (MuRAT 4.1). Both are relative to the
  largest singular value ||A|| of the (weighted) inversion matrix: the damping adds
  (damping ||A||)² ||m||² to the misfit (1 weighs model norm and misfit equally;
  `nothing` = 0.1), the smoothing (smoothing ||A||)² ||D m||², D = first differences
  between adjacent grid nodes (`nothing` or 0 = no smoothing; with smoothing and
  `nothing` damping the damping is 0). Damping values of MuRAT 4.0 input files were
  absolute and are not interchangeable.
  `dampingSweepValues`: relative damping values for a damping sweep (one run per
  value, for Qc and Q at all frequencies, in the folders `<label>_damp_<value>`; see
  [`murat_damping_runs`](@ref)); `nothing` (default) for a single run.
- `sizeCheck`: checkerboard block size in nodes (2 or 4); `spikeLocationOrigin`,
  `spikeLocationEnd` (`[lat, lon, altitude in m]`), `spikeValue`: spike test.
- `Plot*`: 1 to create the corresponding figures, 0 to skip them.
- `plotInterpolation`: the result maps (peak delay, Qc, Q) and the checkerboard
  input/output are drawn at the exact section positions, interpolated on a grid
  this many times finer (default 3; 1 = flat cells on the nearest grid planes, as
  the hit map, kernels and spikes). MATLAB `Murat_plot.m` uses a fixed `divi = 5`.
- `paraviewInterpolation`: `false` (default) writes the ParaView files on the
  inversion grid only; `true` also writes `Results/MuRAT_<f>_Hz_interp.vts`, the
  models and tests trilinearly interpolated on a grid 5 times finer (as the
  interpolated maps of the MATLAB files, `divi = 5`; see [`murat_paraview`](@ref)).
- `SaveMatFiles`: 1 to write MATLAB files (needs `using MAT`): the maps of
  `Murat_plot.m` in `<label>/matfiles` and a compact `<label>/Murat_summary.mat`
  (see [`murat_matfiles`](@ref)); 0 (default) to skip them.
- `topography`: `true` to draw the topography on the vertical sections of the
  figures (downloaded once per run with GeophysicalModelGenerator, which must be
  installed and is loaded automatically, see [`murat_topography`](@ref));
  `false` (default) for none. `topographyFile`: GMT
  relief grid (default `"@earth_relief_15s"`); `topographyMargin`: margin (degrees,
  default 0.05) added around the grid limits. A `topo` keyword given to
  `run_murat` or `murat_plot` is used instead.
"""
Base.@kwdef mutable struct MuratInput
    # Data and labels
    dataDirectory::String
    label::String
    workers::Union{Nothing,Int} = nothing        # threads are used if Julia was started with them
    velocityFolder::String = "velocity_models"
    # Header times and phase
    originTime::Union{Nothing,String} = nothing  # nothing -> "o"
    PTime::String = "a"
    STime::Union{Nothing,String} = nothing       # nothing -> "t0"
    POrS::Int = 2
    # Frequencies and components
    centralFrequency::Vector{Float64}
    envelopeSmoothTime::Float64 = 1.0
    components::Int = 1
    declustering::Union{Nothing,Int} = nothing
    # Peak delay
    minimumPeakDelay::Float64
    maximumPeakDelay::Float64
    stDevPD::Float64 = 2.0
    # Coda normalization
    bodyWindow::Float64
    startNoise::Float64
    tresholdNoise::Float64
    # Coda attenuation
    lapseTimeMethod::String
    startLapseTime::Union{Nothing,Float64} = nothing
    codaWindow::Float64
    mintravel::Float64
    maxtravel::Float64
    albedo::Vector{Float64}
    iExtinctionLength::Vector{Float64}
    # "Inverted" or "Theoretical" (MuRAT 4.1)
    diffusionConstant::String = "Inverted"
    kernelTreshold::Float64
    # "differential" (MuRAT 4.0): K(tCoda) - K(tCoda + codaWindow);
    # "middle" (MuRAT 3): K(tCoda + codaWindow/2)
    # "average": mean of K at the centres of nSubwindows subwindows
    kernelType::String = "differential"
    nSubwindows::Int = 5
    QcMeasurement::String
    fitTresholdLinear::Float64
    # Qc data selection: minimum ray length (km, 0 = all; deprecated, use
    # minRayLengthQc), outlier selection centred on
    # the "mean" (MuRAT: Qc⁻¹ < mean + n std) or the "median" (median ± n·1.4826 MAD)
    QcMinRayLength::Float64 = 0
    QcSelectionCentre::String = "mean"
    QcSelectionNStd::Float64 = 2
    # Qc ray-length limits (m) as MATLAB Murat.input.minRayLengthQc/maxRayLengthQc (MuRAT 4.2)
    minRayLengthQc::Float64 = 0
    maxRayLengthQc::Float64 = Inf
    # Grid
    origin::Vector{Float64}
    ending::Vector{Float64}
    gridLat::Int
    gridLong::Int
    gridZ::Int
    sections::Vector{Float64}
    # Velocity model
    availableVelocity::Int
    namev::String
    averageVelocityP::Float64
    averageVelocityS::Float64
    # Inversion
    inversionMethod::String = "Tikhonov"
    MaximumIterations::Int = 2000
    MaximumStallIterations::Int = 100
    PlotInversion::Int = 0
    dampingValueQc::Union{Nothing,Vector{Float64}} = nothing
    smoothingValueQc::Union{Nothing,Vector{Float64}} = nothing
    dampingValueQ::Union{Nothing,Vector{Float64}} = nothing
    smoothingValueQ::Union{Nothing,Vector{Float64}} = nothing
    # Damping sweep (MuRAT 4.1): one run per value, nothing = single run
    dampingSweepValues::Union{Nothing,Vector{Float64}} = nothing
    # Synthetic tests
    sizeCheck::Int = 2
    spikeLocationOrigin::Union{Nothing,Vector{Float64}} = nothing
    spikeLocationEnd::Union{Nothing,Vector{Float64}} = nothing
    spikeValue::Union{Nothing,Float64} = nothing
    # Figures
    PlotRays::Int = 1
    PlotTests::Int = 1
    PlotResults::Int = 1
    PlotCheckers::Int = 1
    PlotSpikes::Int = 1
    PlotParameters::Int = 1
    # Interpolation factor of the result and checkerboard maps (1 = flat cells)
    plotInterpolation::Int = 3
    # ParaView files: false = inversion grid only; true = also an interpolated copy
    # on a grid 5 times finer
    paraviewInterpolation::Bool = false
    # MATLAB files: 1 writes <label>/matfiles (as Murat_plot.m) and
    # <label>/Murat_summary.mat; needs `using MAT`
    SaveMatFiles::Int = 0
    # Topography on the vertical sections of the figures (GeophysicalModelGenerator,
    # must be installed; loaded automatically): GMT relief grid and margin (degrees)
    topography::Bool = false
    topographyFile::String = "@earth_relief_15s"
    topographyMargin::Float64 = 0.05
end

"""
    MuratSection()

A group of results (`rays`, `PD`, `Qc`, `Q` or `grid`), accessed like the
MATLAB structure: `murat.Qc.inverseQc`.
MATLAB: a sub-structure of `Murat` (e.g. `Murat.Qc`). Fields are stored in a
`Dict{Symbol,Any}`, so new fields can be added at any time, as in MATLAB.
"""
struct MuratSection
    d::Dict{Symbol,Any}
end
"""
    MuratSection() -> MuratSection

Empty section, to be filled with `section.name = value`.
"""
MuratSection() = MuratSection(Dict{Symbol,Any}())
# The property overloads below use `getfield(s, :d)` because `s.d` would call the
# overloaded getproperty itself.
"""
    getproperty(s::MuratSection, k::Symbol)

`s.k`: value of field `k` (error if missing), like MATLAB `Murat.Qc.k`.
"""
Base.getproperty(s::MuratSection, k::Symbol) = getfield(s, :d)[k]
"""
    setproperty!(s::MuratSection, k::Symbol, v)

`s.k = v`: creates or replaces field `k`.
"""
Base.setproperty!(s::MuratSection, k::Symbol, v) = (getfield(s, :d)[k] = v)
"""
    propertynames(s::MuratSection)

Names of the stored fields (used by tab completion), like MATLAB `fieldnames`.
"""
Base.propertynames(s::MuratSection) = Tuple(keys(getfield(s, :d)))
"""
    haskey(s::MuratSection, k::Symbol) -> Bool

True if field `k` exists (MATLAB `isfield`).
"""
Base.haskey(s::MuratSection, k::Symbol) = haskey(getfield(s, :d), k)
"""
    show(io::IO, s::MuratSection)

Compact display listing the field names in alphabetical order.
"""
Base.show(io::IO, s::MuratSection) = print(io, "MuratSection(", join(sort(collect(keys(getfield(s, :d)))), ", "), ")")

"""
    Murat

Container of a MuRAT run, mirroring the MATLAB `Murat` structure:
`input` (user settings), `grid` (derived settings: file list, headers,
grids, velocity models), and the results `rays`, `PD`, `Qc` and `Q`.
MATLAB: the `Murat` structure. Difference: the derived settings that MATLAB adds to
`Murat.input` (e.g. `Murat.input.modv`, `listSac`, `x`) are in `grid` here, so that
`input` contains only the user settings.
"""
struct Murat
    input::MuratInput
    grid::MuratSection
    rays::MuratSection
    PD::MuratSection
    Qc::MuratSection
    Q::MuratSection
end
"""
    Murat(input::MuratInput) -> Murat

New run container with the given settings and empty sections.
"""
Murat(input::MuratInput) = Murat(input, MuratSection(), MuratSection(), MuratSection(),
                                 MuratSection(), MuratSection())

"""
    outdir(m::Murat, parts...) -> String

Path inside the output folder of a run: `joinpath(m.input.label, parts...)`, e.g.
`outdir(m, "TXT", "file.txt")`. No MATLAB counterpart (Julia helper).
"""
outdir(m::Murat, parts...) = joinpath(m.input.label, parts...)
