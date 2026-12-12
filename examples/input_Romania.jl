# Romania example (translated from Murat_inputRomania.m of MuRAT 4.1); needs `using NCDatasets` (LITHO1.0)
# Same field names as Murat.input.<name> in MATLAB
# (`end` is called `ending`; MATLAB [] is `nothing`).
# The data are in this folder (examples/); the results go to the folder from
# which the run is started.

using MuRAT

MuratInput(
    # Data folder and output label
    dataDirectory          = joinpath(@__DIR__, "sac_Romania"),
    label                  = "Romania",
    velocityFolder         = joinpath(@__DIR__, "velocity_models"),
    # Threads: kept for compatibility with MATLAB (Julia uses the threads it was
    # started with, e.g. julia -t 6)
    workers                = nothing,

    # SAC header times: origin (nothing = "o"), P and S picks (nothing = "t0")
    originTime             = "o",
    PTime                  = "t0",
    STime                  = "t0",

    # Phase used for picking: 2 = P, 3 = S
    POrS                   = 3,

    # Central frequencies (Hz) and number of components
    centralFrequency       = [3, 6, 12, 18],
    envelopeSmoothTime     = 1,
    components             = 1,

    # Declustering factor (nothing = no declustering)
    declustering           = 5,

    # Peak delay: limits (s) and outlier threshold (standard deviations)
    minimumPeakDelay       = 0.1,
    maximumPeakDelay       = 10,
    stDevPD                = 2,

    # Coda normalization: direct-wave window, noise start (s), noise threshold
    bodyWindow             = 1,
    startNoise             = 5,
    tresholdNoise          = 3,

    # Coda: lapse-time method ("Constant", "Peak" or "Travel"), start, window
    lapseTimeMethod        = "Constant",
    startLapseTime         = 30,
    codaWindow             = 30,
    mintravel              = 0.2,
    maxtravel              = Inf,
    # Ray-length limits (m) of the Qc data, also left out of Q (0 and Inf: all data)
    minRayLengthQc         = 0,
    maxRayLengthQc         = Inf,

    # Kernels: albedo and inverse extinction length per frequency
    albedo                 = [0.5, 0.5, 0.5, 0.5],
    iExtinctionLength      = [0.02, 0.02, 0.02, 0.02],
    # Diffusion constant of the coda-normalization fit: "Inverted" (estimated) or
    # "Theoretical" (D = vS / (3 B0 Le⁻¹), from albedo and inverse extinction length)
    diffusionConstant      = "Inverted",
    kernelTreshold         = 2,
    # Qc kernel: "differential" (MuRAT 4.0, default: kernel at the coda start minus
    # kernel at the coda end), "middle" (MuRAT 3: kernel at the middle of the coda
    # window) or "average" (mean of the kernels at the centres of nSubwindows
    # subwindows of the coda window; nSubwindows is used only with "average")
    kernelType             = "differential",
    nSubwindows            = 5,

    # Qc measurement ("Linearized" or "NonLinear") and fit threshold: minimum |R| of the
    # linear fit for "Linearized" (|R|, not R²; 0.3 keeps R² > 0.09), maximum σ for
    # "NonLinear" (0 = none)
    QcMeasurement          = "Linearized",
    fitTresholdLinear      = 0.3,
    # Qc data selection: outliers removed around
    # the "mean" (MuRAT: Qc⁻¹ < mean + n std) or the "median" (median ± n·1.4826 MAD),
    # with n = QcSelectionNStd; mean/median only with QcMeasurement = "Linearized"
    QcSelectionCentre      = "mean",
    QcSelectionNStd        = 2,

    # Grid: origin and end [lat, lon, altitude (m)], number of nodes
    origin                 = [43, 20, 1000],
    ending                 = [49, 29, -50000],
    gridLat                = 5,
    gridLong               = 9,
    gridZ                  = 6,
    sections               = [45.5, 26.7, -7000],

    # Velocity model: 0 = 1D, 1 = 3D (file in velocityFolder)
    availableVelocity      = 0,
    namev                  = "LITHO1.0.nc",
    averageVelocityP       = 6,
    averageVelocityS       = 3,

    # Inversion
    inversionMethod        = "Tikhonov",
    MaximumIterations      = 2000,
    MaximumStallIterations = 100,
    PlotInversion          = 0,
    # Damping per frequency, relative to the largest singular value ||A|| of the
    # (weighted) inversion matrix: the penalty is (damping ||A||)² ||m||², so 1 weighs
    # model norm and data misfit equally (MuRAT 4.1; values are not interchangeable
    # with older input files). nothing = 0.1; values below about 0.1 may need more
    # than MaximumIterations (a warning is printed). Smoothing per frequency: weight of
    # a first-difference regulariser on the grid, also relative to ||A||;
    # nothing or 0 = no smoothing (with smoothing and nothing damping, damping is 0)
    dampingValueQc         = nothing,
    smoothingValueQc       = nothing,
    dampingValueQ          = nothing,
    smoothingValueQ        = nothing,
    # Damping sweep: one run per relative damping value (for Qc and Q at all
    # frequencies), results in <label>_damp_<value>; nothing = a single run with the
    # damping values above. To compare several values, use e.g.
    # dampingSweepValues   = [0.03, 0.1, 0.3],
    dampingSweepValues     = nothing,

    # Synthetic tests: checkerboard block size and spike [lat, lon, altitude]
    sizeCheck              = 2,
    spikeLocationOrigin    = [44, 23, -10000],
    spikeLocationEnd       = [46, 25, -30000],
    spikeValue             = 0.01,

    # Figures (1 = yes)
    PlotRays               = 1,
    PlotTests              = 1,
    PlotResults            = 1,
    PlotCheckers           = 1,
    PlotSpikes             = 1,
    PlotParameters         = 1,
    # Result and checkerboard maps interpolated on a grid this many times finer
    # (1 = flat cells on the inversion grid)
    plotInterpolation      = 3,
    # Topography on the vertical sections of the figures (downloaded from the GMT
    # server; needs GeophysicalModelGenerator installed: Pkg.add("GeophysicalModelGenerator"))
    topography             = false,
    # Relief grid (GMT name) and margin (degrees) added around the grid limits
    topographyFile         = "@earth_relief_15s",
    topographyMargin       = 0.05,

    # Output files: MATLAB files in <label>/matfiles and <label>/Murat_summary.mat
    # (1 = yes, needs MAT installed and loaded: using MAT); ParaView files also
    # interpolated on a 5 times finer grid (Results/MuRAT_<f>_Hz_interp.vts)
    SaveMatFiles           = 0,
    paraviewInterpolation  = false,
)
