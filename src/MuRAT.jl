"""
    MuRAT

Julia translation of MuRAT (Multi-Resolution seismic Attenuation
Tomography, https://github.com/LucaDeSiena/MuRAT): peak-delay, coda
attenuation (Qc) and coda-normalization (Q) tomography from SAC data.

Main entry point: [`run_murat`](@ref). The stages can also be run one by
one: [`murat_checks`](@ref), [`murat_data`](@ref) (includes the selection),
[`murat_inversion`](@ref), [`murat_summary`](@ref), [`murat_paraview`](@ref)
and, after `using CairoMakie`, `murat_plot`.

Settings are given as a [`MuratInput`](@ref) (MATLAB `Murat.input`); all results are
stored in a [`Murat`](@ref) container (MATLAB `Murat` structure).
"""
module MuRAT

using DelimitedFiles
using DSP
using FFTW
using JLD2
using LinearAlgebra
using MiniQhull
using Printf
using Random
using SparseArrays
using Statistics
using WriteVTK

export MuratInput, Murat, run_murat
export murat_checks, murat_data, murat_selection, murat_inversion, murat_summary
export murat_paraview, murat_save, murat_save_inversion, murat_load, murat_plot, murat_matfiles
export murat_damping_runs, murat_topography, murat_remove_empty_folders
export read_sac, murat_envelope, murat_kernels, murat_coda_matrix, murat_rays

include("utils.jl")
include("geodesy.jl")
include("interpolation.jl")
include("io_sac.jl")
include("input.jl")
include("checks.jl")
include("measurements.jl")
include("rays.jl")
include("kernels.jl")
include("data.jl")
include("selection.jl")
include("inversion.jl")
include("output.jl")

"""
    murat_plot(m::Murat)

Figures of a run (maps, tests, checkerboards, spikes, rays, kernels,
L-curves). Available after `using CairoMakie`.
MATLAB: `Murat_plot.m`. Only the empty generic function is declared here; the method is
defined in the package extension `ext/MuratMakieExt.jl`, loaded with CairoMakie.

# Arguments
- `m`: a run after [`murat_inversion`](@ref) (and [`murat_summary`](@ref)).
"""
function murat_plot end

"""
    murat_matfiles(m::Murat)

MATLAB `.mat` files of a run: the per-frequency maps written by `Murat_plot.m` in
`<label>/matfiles` (peak delay, Qc and Q on the inversion grid and interpolated,
peak-delay hit map, Qc checkerboard input/output; same file and variable names)
and `<label>/Murat_summary.mat`, the `Murat` structure without the largest arrays
(inversion matrices, ray paths, ...), which stays small enough to open in MATLAB.
Available after `using MAT`; called by [`run_murat`](@ref) when the input has
`SaveMatFiles = 1`.
MATLAB: the `save` calls of `Murat_plot.m`; `Murat_summary.mat` replaces the full
`Murat.mat` of `MuRAT.m`, which is several GB for large data sets.
The method is defined in the package extension `ext/MuratMATExt.jl`.

# Arguments
- `m`: a run after [`murat_inversion`](@ref) and [`murat_summary`](@ref).
"""
function murat_matfiles end

"""
    murat_topography(input::MuratInput) -> GeoData

Topography (km) over the grid limits plus `input.topographyMargin` degrees, from the
GMT relief grid `input.topographyFile`, for the vertical sections of the figures.
Called by [`run_murat`](@ref) and [`murat_plot`](@ref) when `input.topography` is
`true`. No MATLAB counterpart. The method is defined in the package extension
`ext/MuratGMGExt.jl`, loaded with `using GeophysicalModelGenerator` (done
automatically for `topography = true` when the package is installed, see
[`load_topography_package`](@ref)).
"""
function murat_topography end

"""
    load_topography_package()

Loads GeophysicalModelGenerator (and with it the extension that defines
[`murat_topography`](@ref)) if it is installed but not loaded. Called only when
`topography = true`. If the package is not installed, stops with the command to
install it; MuRAT.jl does not change the user's Julia environment.
"""
function load_topography_package()
    Base.invokelatest(hasmethod, murat_topography, Tuple{MuratInput}) && return nothing
    id = Base.identify_package("GeophysicalModelGenerator")
    id === nothing &&
        error("topography = true needs GeophysicalModelGenerator, which is not installed. " *
              "Install it once with\n    using Pkg; Pkg.add(\"GeophysicalModelGenerator\")\n" *
              "or set topography = false.")
    @info "topography = true: loading GeophysicalModelGenerator."
    Base.require(id)
    return nothing
end

"""
    input_topography(input::MuratInput, topo) -> topo or nothing

Topography for the figures: `topo` if given, else, with `input.topography = true`,
[`murat_topography`](@ref) (GeophysicalModelGenerator is loaded if needed), else
`nothing`.
"""
function input_topography(input::MuratInput, topo)
    (topo !== nothing || !input.topography) && return topo
    load_topography_package()
    # invokelatest: the method may have been defined just now, by loading the package
    return Base.invokelatest(murat_topography, input)
end

"""
    read_litho1(path, lat, lon) -> Matrix

1D velocity profile of the LITHO1.0 model (NetCDF file `path`) at the model node
nearest to (`lat`, `lon`), as a table `[depth (km), radius (km), vp, vs (km/s)]`
every 1 km from 5 km above sea level, used like a 1D model file
(`availableVelocity = 0`, `namev = "LITHO1.0.nc"`).
MATLAB: `Murat_readLithos1.m` (called by `Murat_checks.m` at the grid centre).
The method is defined in the package extension `ext/MuratNCExt.jl`, loaded with
`using NCDatasets`.
"""
function read_litho1 end

"""
    run_murat(input::MuratInput; plots = true, topo = nothing) -> Murat

Complete MuRAT run, as `MuRAT.m`: checks, data processing and selection,
inversions, summary values, tables, ParaView files and (if CairoMakie is
loaded and `plots = true`) figures. Intermediate results are saved in
`<label>/temp` (compressed JLD2): `Murat_checks.jld2`, `Murat_forward.jld2` (the run
after the data stage) and `Murat_inverse.jld2` (only the inversion results; loading
it with [`murat_load`](@ref) adds them to the forward run).
MATLAB: main script `MuRAT.m` (calls `Murat_checks`, `Murat_dataParallelized`,
`Murat_inversion`, `Murat_plot`). Differences: the `temp` files are JLD2, not `.mat`,
are written inside `<label>/temp` instead of `./temp`, and the inverse file does not
repeat the forward data.

With `input.dampingSweepValues` set (MuRAT 4.1), the data stage runs once, in the folder
of the first damping value, and the inversion, summary, ParaView files and figures are
repeated for each value by [`murat_damping_runs`](@ref); the last run is returned.
`input` itself is not modified.

# Arguments
- `input`: user settings (MATLAB `Murat.input`).
- `plots`: create the figures (needs `using CairoMakie` beforehand).
- `topo`: optional topography for the vertical sections of the figures, e.g. the
  `GeoData` returned by GeophysicalModelGenerator `import_topo` (see `murat_plot`).
  Without it, `input.topography = true` downloads it at the start of the run
  ([`murat_topography`](@ref); GeophysicalModelGenerator, if installed, is loaded
  if needed).

# Returns
- the `Murat` container with all settings and results (also written to
  `<label>/temp/Murat_inverse.jld2`).
"""
function run_murat(input::MuratInput; plots::Bool = true, topo = nothing)
    # Damping sweep (MuRAT 4.1): archive the run folders, data stage in the first one
    sweep = input.dampingSweepValues !== nothing && !isempty(input.dampingSweepValues)
    if sweep
        input = deepcopy(input)
        baseLabel = input.label
        murat_damping_runs(input)
    end

    # Topography for the figures (input.topography), before the long stages so that an
    # missing package or download error stops the run at once
    if plots && hasmethod(murat_plot, Tuple{Murat})
        topo = input_topography(input, topo)
    end

    # Stage 1: folders, SAC header checks, grids and velocity models
    t0 = time()
    m = murat_checks(input)
    murat_save(outdir(m, "temp", "Murat_checks.jld2"), m)
    @printf("Time spent on checks: %.2f s\n", time() - t0)

    # Stage 2: rays, kernels, PD/Qc/Q measurements and data selection
    t1 = time()
    murat_data(m)
    murat_save(outdir(m, "temp", "Murat_forward.jld2"), m)
    @printf("Time spent on data processing: %.2f s\n", time() - t1)

    # Damping sweep: inversions, outputs and figures once per damping value
    if sweep
        m, _ = murat_damping_runs(m, baseLabel; plots = plots, topo = topo)
        @printf("Total time: %.2f s\n", time() - t0)
        return m
    end

    # Stage 3: inversions and synthetic tests, summary values, ParaView output
    t2 = time()
    murat_inversion(m)
    murat_summary(m)
    # Only the inversion results: the forward data are in Murat_forward.jld2
    murat_save_inversion(outdir(m, "temp", "Murat_inverse.jld2"), m)
    murat_paraview(m)
    @printf("Inversion completed (%.2f s)\n", time() - t2)

    # MATLAB files; the murat_matfiles method exists only once MAT is loaded
    if input.SaveMatFiles == 1
        if hasmethod(murat_matfiles, Tuple{Murat})
            t3 = time()
            murat_matfiles(m)
            @printf("MATLAB files written (%.2f s)\n", time() - t3)
        else
            @info "MATLAB files skipped: run `using MAT` before run_murat to write them."
        end
    end

    # The murat_plot method exists only once the CairoMakie extension is loaded
    if plots
        if hasmethod(murat_plot, Tuple{Murat})
            t4 = time()
            murat_plot(m; topo = topo)
            @printf("Figures completed (%.2f s)\n", time() - t4)
        else
            @info "Figures skipped: run `using CairoMakie` before run_murat to create them."
        end
    end
    # End of the run: remove the empty output folders (MATLAB Murat_plot, MuRAT 4.2)
    murat_remove_empty_folders(m.input.label)
    @printf("Total time: %.2f s\n", time() - t0)
    return m
end

"""
    damping_run_folders(input::MuratInput, baseLabel) -> (values, names, folders)

Checks `input.dampingSweepValues` and returns the values, run names (`damp_0p1`, ...)
and output folders (`<baseLabel>_<name>`) of a damping sweep. Errors as MATLAB: values
must be finite and non-negative, distinct and give distinct folder names, the
inversion method must be `"Tikhonov"`, `"Particle"`, `"Annealing"` or `"Global"`
(any case; normalized in `input`), and no output path may be a file.
MATLAB: the checks at the start of `Murat_dampingRuns.m` (MuRAT 4.1).
"""
function damping_run_folders(input::MuratInput, baseLabel)
    values = input.dampingSweepValues
    (values === nothing || isempty(values)) && error("dampingSweepValues is empty: no damping sweep to run.")
    all(v -> isfinite(v) && v >= 0, values) ||
        error("dampingSweepValues must be finite and non-negative.")
    methods = ("Tikhonov", "Particle", "Annealing", "Global")
    match = findfirst(==(lowercase(strip(input.inversionMethod))), lowercase.(methods))
    match === nothing && error("Supported inversion methods: Tikhonov, Particle, Annealing, Global.")
    input.inversionMethod = methods[match]
    allunique(values) || error("Use each damping value only once.")
    # Names such as damp_0p005, precise enough to distinguish close values
    names = ["damp_" * replace(@sprintf("%.15g", v), "." => "p", "-" => "m") for v in values]
    folders = ["$(baseLabel)_$n" for n in names]
    allunique(folders) || error("Damping values produce identical folder names; choose distinct values.")
    for f in folders
        isfile(f) && error("Output path is a file: $f")
    end
    return values, names, folders
end

"""
    murat_damping_runs(input::MuratInput) -> input
    murat_damping_runs(m::Murat, baseLabel = m.input.label; plots = true, topo = nothing)
        -> (m, runs)

`Murat_dampingRuns`: damping sweep (MuRAT 4.1). Each value of
`input.dampingSweepValues` is used as relative damping of both Qc and Q at all
frequencies (it replaces `dampingValueQc` and `dampingValueQ`; smoothing,
frequencies and all other settings are kept), in a run of its own whose results go
to the folder `<baseLabel>_damp_<value>` (e.g. `MSH_damp_0p03`). The data stage is
shared by all runs. [`run_murat`](@ref) calls both methods when
`dampingSweepValues` is set.

The first method (MATLAB phase `'prepare'`, before `murat_checks`) checks the values,
moves existing run folders to `<folder>_old`, `<folder>_old_2`, ... and sets
`input.label` to the first run folder, where the data stage then writes.

The second method (MATLAB phase `'run'`, after `murat_data`) runs, for each value on
a copy of `m`, `murat_inversion`, `murat_summary`, `murat_paraview`, the MATLAB files
(`SaveMatFiles = 1`, needs `using MAT`) and, if `plots` and CairoMakie is loaded,
`murat_plot`. The `Kernels`, `Rays` and `Tests` files of the data stage are copied from
`m.input.label` to each other run folder.
MATLAB: `Murat_dampingRuns.m`. Difference: instead of a full `Murat_damp_<value>.mat`
in each run folder, the inversion results of each run are saved as
`<m.input.label>/temp/Murat_inverse_damp_<value>.jld2`, next to the forward data
that `murat_load` needs (the forward data are not repeated for each run).

# Arguments
- `input`: settings with `dampingSweepValues`; modified in place.
- `m`: run after `murat_data` (not modified).
- `baseLabel`: base name of the run folders; `run_murat` passes the original
  `label` (MATLAB `dampingBaseLabel`).
- `plots`, `topo`: as in [`run_murat`](@ref).

# Returns
- `input` (first method); the last run and a vector with one summary per run
  (`runName`, `label`, `dampingValueQc`, `dampingValueQ`, `cacheFile`,
  `inversionSeconds`, `plottingSeconds`) (second method).
"""
function murat_damping_runs(input::MuratInput)
    _, _, folders = damping_run_folders(input, input.label)
    # Archive all matching runs before murat_checks creates the first folder
    for f in folders
        isdir(f) || continue
        archive = f * "_old"
        k = 2
        while ispath(archive)
            archive = "$(f)_old_$k"
            k += 1
        end
        mv(f, archive)
        println("Archived previous run: $f -> $archive")
    end
    input.label = folders[1]
    return input
end

function murat_damping_runs(m::Murat, baseLabel = m.input.label; plots::Bool = true, topo = nothing)
    sourceLabel = m.input.label
    values, names, folders = damping_run_folders(m.input, baseLabel)
    nF = length(m.input.centralFrequency)
    runs = []
    mi = m
    for (i, v) in enumerate(values)
        # Same data, kernels and forward model for each run: a copy of the input and
        # of the sections (the data arrays are shared, murat_inversion does not
        # modify them)
        mi = Murat(deepcopy(m.input), (MuratSection(copy(getfield(getfield(m, f), :d)))
                                       for f in (:grid, :rays, :PD, :Qc, :Q))...)
        mi.input.label = folders[i]
        mi.input.dampingValueQc = fill(Float64(v), nF)
        mi.input.dampingValueQ = fill(Float64(v), nF)
        make_output_folders(folders[i])
        # Copy only the data-stage diagnostics, not earlier inversion results
        if folders[i] != sourceLabel
            for d in ("Kernels", "Rays", "Tests")
                src = joinpath(sourceLabel, d)
                isdir(src) || continue
                for item in readdir(src)
                    cp(joinpath(src, item), joinpath(folders[i], d, item); force = true)
                end
            end
        end

        println("\nMuRAT run $i/$(length(values)): $(folders[i])")
        tInv = @elapsed begin
            murat_inversion(mi)
            murat_summary(mi)
            murat_paraview(mi)
        end
        @printf("Inversion completed (%.2f s)\n", tInv)
        cacheFile = joinpath(sourceLabel, "temp", "Murat_inverse_$(names[i]).jld2")
        murat_save_inversion(cacheFile, mi)
        tPlot = @elapsed begin
            mi.input.SaveMatFiles == 1 && hasmethod(murat_matfiles, Tuple{Murat}) && murat_matfiles(mi)
            plots && hasmethod(murat_plot, Tuple{Murat}) && murat_plot(mi; topo = topo)
        end
        @printf("Plotting completed (%.2f s)\n", tPlot)
        # Empty output folders of this run (MuRAT 4.2); the data-stage folders of the
        # first run are copied to the later ones only when not empty
        murat_remove_empty_folders(folders[i])
        push!(runs, (runName = names[i], label = folders[i], dampingValueQc = mi.input.dampingValueQc,
                     dampingValueQ = mi.input.dampingValueQ, cacheFile = cacheFile,
                     inversionSeconds = tInv, plottingSeconds = tPlot))
        println("Saved completed run: $cacheFile")
    end
    return mi, runs
end

end # module
