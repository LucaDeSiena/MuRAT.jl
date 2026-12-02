# Tomographic inversions (Murat_inversion, Murat_inversionQc,
# Murat_inversionQ, Murat_tikhonovQc, Murat_tikhonovQ,
# Murat_tikhonov_nonneg_fista, Murat_gradientOperator, Murat_regulariser,
# Murat_printRegularisation, Murat_lsqlinQmean, Murat_smoothing,
# Murat_inputTesting, l_curve_tikh_svd).
#
# Only the "Tikhonov" inversion method is translated: damped (and optionally
# smoothed) least squares with non-negativity, solved by FISTA. Entry point:
# `murat_inversion(m)`.

"""
    tikhonov_nonneg_fista(A, b, lambda; L = I, maxit = 200, tol = 1e-6, x0 = nothing, rng) -> x

`Murat_tikhonov_nonneg_fista`: minimizes ||A x - b||² + λ²||L x||² with
x ≥ 0 by FISTA. The step comes from a power-method estimate of the
Lipschitz constant started from a random vector.
This is the solver behind every Tikhonov inversion in MuRAT (Qc, Q and the
synthetic tests). MATLAB: `Murat_tikhonov_nonneg_fista.m` of MuRAT 4.1; MATLAB passes
function handles for A, A', L, L', here `A` and `L` are matrices (dense or sparse; `L`
from `murat_regulariser`, the identity `I` without smoothing). When nData ≥ nModel,
A'A is formed once (cheaper products, results change only by rounding); L'L is formed
once.
The random start uses `rng`, so results cannot be bit-identical to MATLAB
(only the step size depends on it).
As in MuRAT 4.1, the iteration starts from `x0` projected onto x ≥ 0 (MuRAT 4.0
started from zero), stops on the relative step size and warns when it reaches
`maxit`. MATLAB quirk kept: the warning is also given when the stopping test is met
exactly at iteration `maxit`.

# Arguments
- `A`: forward matrix (nData × nModel).
- `b`: data vector (nData).
- `lambda`: regularization weight λ (the penalty is λ²||L x||²).
- `L`: regularization operator (`I` or a matrix with nModel columns).
- `maxit`: maximum number of FISTA iterations.
- `tol`: stop when ||x_new - x|| ≤ tol · max(||x_new||, eps).
- `x0`: starting model (nModel), `nothing` for zeros.
- `rng`: random number generator for the power-method start vector.

# Returns
- `x`: non-negative solution (nModel).
"""
function tikhonov_nonneg_fista(A, b, lambda; L = I, maxit = 200, tol = 1e-6, x0 = nothing,
                               rng = Random.MersenneTwister(0))
    n = size(A, 2)
    FT = float(promote_type(eltype(A), eltype(b), typeof(lambda)))
    Ab = A' * b
    # A'A v, in place: A'A (nModel × nModel, sparse if A is) is formed once when it is
    # not larger than A, otherwise A'(A v) as in MATLAB
    AtA = size(A, 1) >= n ? A' * A : nothing
    Av = zeros(FT, size(A, 1))
    AtA_mul!(y, v) = AtA === nothing ? mul!(y, A', mul!(Av, A, v)) : mul!(y, AtA, v)
    # L'L v (v itself for L = I)
    LtL = L isa UniformScaling ? nothing : L' * L
    Lv = zeros(FT, n)
    LtL_mul(v) = LtL === nothing ? v : mul!(Lv, LtL, v)
    # Power method on H = A'A + λ²L'L: largest eigenvalue = Lipschitz constant
    # of the gradient, its inverse is the (fixed) step size; the start vector is
    # drawn in Float64, so that every precision starts from the same vector
    v0 = FT.(randn(rng, n))
    v0 ./= norm(v0)
    # Hessian-vector product H v = A'A v + λ² L'L v
    H(v) = AtA_mul!(similar(v), v) .+ lambda^2 .* LtL_mul(v)
    for _ in 1:20
        y = H(v0)
        v0 = y ./ norm(y)
    end
    Ls = max(FT(1e-6), dot(v0, H(v0)))
    t = 1 / Ls
    # FISTA from the starting model projected onto x ≥ 0 (feasible); all vectors
    # updated in place
    x = x0 === nothing ? zeros(FT, n) : max.(zero(FT), FT.(x0))
    yk = copy(x)
    xn, grad, dx = similar(x), similar(x), similar(x)
    tk = one(FT)
    k = 0
    for outer k in 1:maxit
        # Gradient step at the extrapolated point, projection onto x ≥ 0,
        # then Nesterov momentum update
        AtA_mul!(grad, yk)
        grad .= grad .+ lambda^2 .* LtL_mul(yk) .- Ab
        xn .= max.(zero(FT), yk .- t .* grad)
        tk1 = (1 + sqrt(1 + 4tk^2)) / 2
        yk .= xn .+ ((tk - 1) / tk1) .* (xn .- x)
        dx .= xn .- x
        x, xn = xn, x
        # Relative step size (x is now the new iterate)
        norm(dx) <= tol * max(norm(x), eps(FT)) && break
        tk = tk1
    end
    # As MATLAB (k == maxit), also when the test is met at the last iteration
    k == maxit && @warn "Tikhonov inversion stopped at the maximum of $maxit iterations without converging; increase MaximumIterations or the damping."
    return x
end

"""
    murat_gradient_operator(coords) -> D

`Murat_gradientOperator`: first-difference (gradient) operator of a regular 3D grid.
Each row of `D` is the difference between two nodes adjacent along x, y or z, so
`D * m = 0` for a uniform model and ||D m|| measures the model roughness. Used as
smoothing regulariser of the Tikhonov inversions of Qc and Q (MuRAT 4.1).
MATLAB: `Murat_gradientOperator.m` (coordinates grouped with
`uniquetol(c, 1e-6 max(1, max|c|), 'DataScale', 1)`; rows ordered by axis, then by
the first node of the pair).

# Arguments
- `coords`: N × 3 node coordinates of a regular grid, in any order (e.g. `m.grid.modv[:, 1:3]`).

# Returns
- `D`: sparse M × N matrix of -1/+1 (`Int`, so that it follows the element type of
  the model), one row per adjacent node pair.
"""
function murat_gradient_operator(coords)
    N = size(coords, 1)
    sub = zeros(Int, N, 3)
    dims = zeros(Int, 3)
    # Index of each node along each axis: sorted coordinates grouped within tol
    for j in 1:3
        c = coords[:, j]
        tol = 1e-6 * max(1, maximum(abs, c))
        k, ref = 0, zero(eltype(c))
        for i in sortperm(c)
            if k == 0 || c[i] - ref > tol
                k += 1
                ref = c[i]
            end
            sub[i, j] = k
        end
        dims[j] = k
    end
    node = zeros(Int, dims...)
    for i in 1:N
        node[sub[i, 1], sub[i, 2], sub[i, 3]] = i
    end
    # One row per pair (a, b) of nodes adjacent along axis j: -1 at a, +1 at b
    I, J, V = Int[], Int[], Int[]
    nRows = 0
    for j in 1:3
        for a in 1:N
            nb = (sub[a, 1], sub[a, 2], sub[a, 3]) .+ ntuple(==(j), 3)
            all(nb .<= Tuple(dims)) || continue
            b = node[nb...]
            b > 0 || continue
            nRows += 1
            append!(I, (nRows, nRows))
            append!(J, (a, b))
            append!(V, (-1, 1))
        end
    end
    return sparse(I, J, V, nRows, N)
end

"""
    restrict_operator(D, nodes) -> Dk

Columns of the first-difference operator `D` for the selected `nodes` (Bool mask or
indices), keeping only the rows (adjacent pairs) with both nodes in the selection;
`nothing` if `D === nothing`.
MATLAB: local function `restrictOperator` in `Murat_inversion.m` (MuRAT 4.1).
"""
function restrict_operator(D, nodes)
    D === nothing && return nothing
    Dk = D[:, nodes]
    return Dk[vec(sum(abs.(Dk), dims = 2)) .== 2, :]
end

"""
    murat_regulariser(n, dampValue, smoothValue, D) -> (L, lambda)

`Murat_regulariser`: regularization operator of the FISTA solver, which adds
λ²||L m||² to the misfit. Without smoothing (`smoothValue` `nothing` or 0, or `D`
`nothing` or without rows) `L = I` and λ = `dampValue` (zero-order Tikhonov, as
MuRAT 4.0). With smoothing `L = [dampValue I; smoothValue D]` and λ = 1, i.e. the
penalty is dampValue² ||m||² + smoothValue² ||D m||².
MATLAB: `Murat_regulariser.m` (MuRAT 4.1), which returns function handles for L and
L'; here `L` is a sparse matrix.

# Arguments
- `n`: number of model parameters.
- `dampValue`: damping weight (absolute).
- `smoothValue`: weight of the first-difference term (absolute).
- `D`: first-difference operator (rows × n) or `nothing`.

# Returns
- `L`: `I` or sparse (n + rows) × n matrix.
- `lambda`: weight passed to the solver.
"""
function murat_regulariser(n, dampValue, smoothValue, D)
    (smoothValue === nothing || smoothValue == 0 || D === nothing || isempty(D)) &&
        return I, dampValue
    size(D, 2) == n || error("murat_regulariser: D has $(size(D, 2)) columns, expected $n.")
    dv, sv = abs(dampValue), abs(smoothValue)
    return vcat(sparse(dv * I, n, n), sv .* D), one(dv)
end

"""
    l_curve_tikh_svd(U, s, d, npoints; outside_range = false) -> (rho, eta, reg_param)

L-curve of Tikhonov regularization from the SVD (Aster, Borchers and
Thurber). Returns `(rho, eta, reg_param)`: residual norms, solution norms
and regularization parameters.
Used to choose/check the damping of the Qc and Q inversions; the values are
written to `<label>/Tests/LCurve` and plotted by `murat_plot`.
MATLAB: `l_curve_tikh_svd.m` (Aster et al. toolbox, called by
`Murat_tikhonovQc.m` / `Murat_tikhonovQ.m`).

# Arguments
- `U`: left singular vectors of the forward matrix G (nData × p or nData × nData).
- `s`: singular values of G, in decreasing order (length p).
- `d`: data vector (nData).
- `npoints`: number of regularization parameters on the curve.
- `outside_range`: add the part of `d` outside the range of `U` to the
  residual norm (off by default, as in MuRAT, see the comment below).

# Returns
- `rho`: residual norms ||G m - d|| (npoints).
- `eta`: solution norms ||m|| (npoints).
- `reg_param`: regularization parameters, from s[1] down to
  max(s[p], 16 eps s[1]), logarithmically spaced (npoints).
"""
function l_curve_tikh_svd(U, s, d, npoints; outside_range = false)
    m, n = size(U)
    p = length(s)
    # Data projected on the left singular vectors
    dp = U' * d
    # MuRAT passes the full U of svd(G), so this term is ~0 there: it is
    # only added if outside_range = true
    dr = outside_range ? norm(d)^2 - norm(dp)^2 : zero(eltype(dp))
    dp = dp[1:p]
    dps = dp ./ s
    # Regularization parameters: geometric sequence from s[1] (i = 1) to the
    # smallest singular value (i = npoints)
    reg = zeros(eltype(s), npoints)
    reg[npoints] = max(s[p], s[1] * 16 * eps(eltype(s)))
    ratio = (s[1] / reg[npoints])^(1 // (npoints - 1))
    for i in npoints-1:-1:1
        reg[i] = ratio * reg[i+1]
    end
    eta = zeros(eltype(dps), npoints)
    rho = zeros(eltype(dps), npoints)
    s2 = s .^ 2
    # Tikhonov filter factors f = s²/(s² + α²): solution norm from the
    # filtered coefficients, residual norm from the filtered-out part
    for i in 1:npoints
        f = s2 ./ (s2 .+ reg[i]^2)
        eta[i] = norm(f .* dps)
        rho[i] = norm((1 .- f) .* dp)
    end
    (m > n && dr > 0) && (rho = sqrt.(rho .^ 2 .+ dr))
    return rho, eta, reg
end

"""
    tikhonov_solve(G, b, dampValue, x0, maxIt; rng, smoothValue = nothing, D = nothing)
        -> (x, misfit, lcurve)

Common Tikhonov step of the Qc and Q inversions: L-curve data, non-negative
FISTA solution and relative misfit. Minimizes ||G m - b||² + dampValue² ||m||² +
smoothValue² ||D m||² with m ≥ 0 (only the damping term without `smoothValue` and `D`
or with `smoothValue = 0`).
MATLAB: `Murat_tikhonovQc.m` / `Murat_tikhonovQ.m` of MuRAT 4.1 (without the L-curve
figure, which `murat_plot` draws from `lcurve`; the economy SVD gives the same
L-curve as MATLAB's full SVD because the residual outside the range is not
added). The misfit is computed as in MATLAB: norm of the squared residuals.

# Arguments
- `G`: forward matrix (nData × nModel), already weighted for Qc.
- `b`: data vector (nData), weighted like `G`.
- `dampValue`: damping parameter λ (absolute).
- `x0`: starting model (nModel): FISTA starts from it (MuRAT 4.1) and it is the
  reference of the misfit.
- `maxIt`: maximum FISTA iterations.
- `rng`: random number generator passed to the FISTA solver.
- `smoothValue`: weight of the first-difference regulariser (absolute), or `nothing`.
- `D`: first-difference operator for the columns of `G` (`murat_gradient_operator`).

# Returns
- `x`: non-negative solution (nModel).
- `misfit`: relative misfit ||(b - G x).²|| / ||(b - G x0).²|| (< 1 means the
  solution fits better than the starting model).
- `lcurve`: `(rho, eta, reg_param)` from `l_curve_tikh_svd` (100 points).
"""
function tikhonov_solve(G, b, dampValue, x0, maxIt; rng, smoothValue = nothing, D = nothing)
    F = svd(G, full = false)
    lcurve = l_curve_tikh_svd(F.U, F.S, b, 100)
    obj0 = norm((b .- G * x0) .^ 2)
    L, lambda = murat_regulariser(size(G, 2), dampValue, smoothValue, D)
    x = tikhonov_nonneg_fista(G, b, lambda; L = L, maxit = maxIt, tol = 1e-7, x0 = x0, rng = rng)
    obj = norm((b .- G * x) .^ 2)
    return x, obj / obj0, lcurve
end

"""
    murat_print_regularisation(name, normA, dampValue, smoothTikh, smoothValue)

`Murat_printRegularisation`: prints ||A|| and the absolute damping (and Tikhonov
smoothing) weights that the relative values correspond to. A damping value from an
input file older than MuRAT 4.1 (absolute) is reproduced by dividing it by the
printed ||A||.
MATLAB: `Murat_printRegularisation.m` (MuRAT 4.1).

# Arguments
- `name`: `"Qc"` or `"Q"`.
- `normA`: largest singular value of the (weighted) inversion matrix.
- `dampValue`: relative damping.
- `smoothTikh`: `true` if first-difference Tikhonov smoothing is used.
- `smoothValue`: relative smoothing (printed only if `smoothTikh`).
"""
function murat_print_regularisation(name, normA, dampValue, smoothTikh, smoothValue)
    msg = @sprintf("%s inversion: norm(A) = %.4g, damping %.4g (absolute %.4g)",
                   name, normA, dampValue, dampValue * normA)
    smoothTikh && (msg *= @sprintf(", smoothing %.4g (absolute %.4g)", smoothValue, smoothValue * normA))
    println(msg)
end

"""
    murat_smoothing(coordPrior, smoothValue, sigmaM) -> C

`Murat_smoothing`: Gaussian smoothing (covariance) matrix between grid
nodes (`coordPrior`: lon, lat in degrees, z in m).
MATLAB: `Murat_smoothing.m` of MuRAT 4.1 (4.0 read column 1 as latitude and column 2
as longitude, while the callers pass lon, lat). The distance between nodes is the great-circle
(haversine) horizontal distance combined with the vertical difference.
Deliberate difference: when `smoothValue === nothing`, MATLAB indexes
`nearestVals(idx(1))`, which can fail or pick the wrong node; here the first
node at the nearest different depth is used.
Not used by the Tikhonov method (MATLAB uses it for the other inversion methods).

# Arguments
- `coordPrior`: N × 3 node coordinates; column 1 longitude, column 2 latitude
  (degrees), column 3 in m (`modvQc[:, 1:3]`).
- `smoothValue`: correlation length in km, or `nothing` for 3 × the depth step
  of the grid.
- `sigmaM`: model variance (scales the whole matrix).

# Returns
- `C`: N × N matrix sigmaM · exp(-D²/(4 smoothValue²)), D = node distance in
  km; sparse (entries with D > 3 smoothValue set to zero) when N > 2000.
"""
function murat_smoothing(coordPrior, smoothValue, sigmaM)
    # Mean Earth radius (km)
    FT = float(eltype(coordPrior))
    Rk = FT(6371)
    lon = deg2rad.(coordPrior[:, 1])
    lat = deg2rad.(coordPrior[:, 2])
    z = coordPrior[:, 3] ./ 1000
    # Pairwise horizontal distances (km) by the haversine formula
    dlat = lat .- lat'
    dlon = lon .- lon'
    aa = sin.(dlat ./ 2) .^ 2 .+ (cos.(lat) .* cos.(lat')) .* sin.(dlon ./ 2) .^ 2
    dh = Rk .* 2 .* atan.(sqrt.(aa), sqrt.(1 .- aa))
    # 3D straight-line distances (km)
    D = sqrt.(dh .^ 2 .+ (z .- z') .^ 2)
    # Default correlation length: 3 × distance (km) from the first node's depth
    # to the nearest different depth
    if smoothValue === nothing
        v = coordPrior[:, 3]
        d = abs.(v .- v[1])
        d[v .== v[1]] .= Inf
        smoothValue = abs(3 * (v[findfirst(==(minimum(d)), d)] - v[1])) / 1000
    end
    smoothValue = abs(smoothValue)
    # Gaussian covariance; exp(-0.5 D²/(2 s²)) is kept as written in MATLAB
    C = sigmaM .* exp.(-FT(0.5) .* D .^ 2 ./ (2 * smoothValue^2))
    size(coordPrior, 1) > 2000 && (C = sparse((D .<= 3smoothValue) .* C))
    return C
end

"""
    murat_inversion_qc(Ac, Qm, method, iter, wQc, coordPrior, dampValue, smoothValue, D = nothing; rng)
        -> (Qc, misfit, dampValue, lcurve)

`Murat_inversionQc` (Tikhonov): weighted, damped, non-negative inversion of
the measured inverse Qc. Returns `(Qc, misfit, dampValue, lcurve)`.
Maps the inverse coda quality factor measured on each trace onto the grid
cells, using the coda sensitivity kernels (Qc⁻¹ of a trace ≈ kernel-weighted
average of the cell values). The weights `wQc` of `murat_weight_qc` (|R|² for
`"Linearized"`, 1/σ² for `"NonLinear"`) weigh the squared residuals: data and matrix
rows are multiplied by sqrt(wQc) (MuRAT 4.1.2; earlier versions multiplied by wQc,
so the residuals were weighted by wQc²).
MATLAB: `Murat_inversionQc.m` of MuRAT 4.1; only `method == "Tikhonov"` is available
(`"Particle"`, `"Annealing"`, `"Global"` raise an error). MATLAB's lower bound
min(Qm) and smoothing covariance (`Murat_smoothing`) apply only to those other
methods; FISTA uses x ≥ 0 and starts from the regionalized model `m0`.

# Arguments
- `Ac`: Qc inversion matrix, rows = retained traces, columns = crossed cells,
  each row a normalized kernel summing to 1 (nData × nModel).
- `Qm`: measured inverse Qc per trace (nData).
- `method`: inversion method name (`s.inversionMethod`).
- `iter`: maximum solver iterations.
- `wQc`: weight of each Qm measurement (nData), from `murat_weight_qc`.
- `coordPrior`: coordinates of the inverted cells (nModel × 3), unused by the
  Tikhonov method (smoothing covariance of the other methods).
- `dampValue`: damping relative to ||W Ac|| (largest singular value of the weighted
  matrix, MuRAT 4.1): the penalty is (dampValue ||W Ac||)² ||m||², so 1 weighs model
  norm and data misfit equally; `nothing` for 0.1, or 0 when smoothing is used.
- `smoothValue`: weight of the first-difference regulariser `D`, also relative to
  ||W Ac|| (penalty (smoothValue ||W Ac||)² ||D m||², MuRAT 4.1); `nothing` or 0 for
  no smoothing. (MATLAB uses it as correlation length of `Murat_smoothing` for the
  other methods.)
- `D`: first-difference operator for the columns of `Ac` (`restrict_operator` of
  `murat_gradient_operator`), or `nothing`.
- `rng`: random number generator for the FISTA solver.

# Returns
- `Qc`: inverse Qc per cell (nModel).
- `misfit`: relative misfit reduction with respect to the starting model.
- `dampValue`: relative damping actually used (needed by the synthetic tests).
- `lcurve`: `(rho, eta, reg_param)`.
"""
function murat_inversion_qc(Ac, Qm, method, iter, wQc, coordPrior, dampValue, smoothValue, D = nothing; rng)
    # Data weighting: wQc weighs the squared residuals, so W = diag(sqrt(wQc))
    # multiplies both G and the data (MuRAT 4.1.2; 4.0–4.1.1 used diag(wQc))
    W = Diagonal(sqrt.(wQc))
    # Starting model (regionalization): kernel-weighted mean of the data per cell
    m0 = vec(sum(Ac .* Qm, dims = 1)) ./ vec(sum(Ac, dims = 1))
    method == "Tikhonov" ||
        error("Inversion method '$method' is not available yet in the Julia version (use \"Tikhonov\").")
    # Default relative damping 0.1 (0 if smoothing alone regularizes); damping and
    # smoothing are relative to the largest singular value of the weighted matrix,
    # so the same values act alike for Qc and Q
    smoothTikh = smoothValue !== nothing && smoothValue != 0 && D !== nothing && !isempty(D)
    G = W * Ac
    dampValue = dampValue !== nothing ? abs(dampValue) : float(eltype(G))(smoothTikh ? 0 : 0.1)
    normA = opnorm(G)
    murat_print_regularisation("Qc", normA, dampValue, smoothTikh, smoothValue)
    x, misfit, lcurve = tikhonov_solve(G, W * Qm, dampValue * normA, m0, iter; rng = rng,
                                       smoothValue = smoothValue === nothing ? nothing : smoothValue * normA,
                                       D = D)
    return x, misfit, dampValue, lcurve
end

"""
    murat_coda_constant(cf, l, Qc, tCm, te, D, v, tl) -> cCoda

`Murat_codaConstant`: coda constant of each ray from the diffusion model (Wu 1985;
Wu and Aki 1988; Sato et al. 2012). The coda-normalization data
d = log(E r²/Ec)/(2π f), with E the direct energy integrated over the body window
`tl` and Ec the coda energy integrated over [tCm, te] and rescaled to `tl`
(Ec = tl mean(E_D), as measured by `murat_body`), follow d = -t Q⁻¹ + cCoda with

    cCoda = [1.5 log(4π D) - log(mean(t^-1.5 exp(-r²/(4 D t) - 2π f Qc t))) - log(4π v tl)] / (2π f),

the mean taken over the coda window by the trapezoidal rule on 51 points, in
logarithms (log-sum-exp) to avoid underflow.
MATLAB: `Murat_codaConstant.m` (MuRAT 4.1); MuRAT 4.0 used the difference of the
diffusive energies at the window ends (`(tCm + te)^-1.5` in the first term).

# Arguments
- `cf`: central frequency (Hz); `l`: ray lengths (km); `Qc`: inverse Qc per ray.
- `tCm`, `te`: start and end of the coda window per ray (s).
- `D`: diffusion constant (km²/s), scalar.
- `v`: average S-wave velocity (km/s); `tl`: length of the body-wave window (s).

# Returns
- `cCoda`: coda constant per ray, `NaN` where it is not finite.
"""
function murat_coda_constant(cf, l, Qc, tCm, te, D, v, tl)
    FT = float(promote_type(typeof(cf), eltype(l), eltype(Qc), eltype(tCm), eltype(te), typeof(D),
                            typeof(v), typeof(tl)))
    nT = 51
    # logF of ray i at the j-th time sample of its window
    function logF(i, j)
        t = tCm[i] + (te[i] - tCm[i]) * (j - 1) / (nT - 1)
        return -FT(1.5) * log(t) - l[i]^2 / (4 * D * t) - FT(2π) * cf * Qc[i] * t
    end
    # Log of the trapezoidal mean of exp(logF) over the window: log-sum-exp, ray by ray
    Xmax = fill(FT(-Inf), length(l))
    S = zeros(FT, length(l))
    for i in eachindex(l)
        for j in 1:nT
            Xmax[i] = max(Xmax[i], logF(i, j))
        end
        for j in 1:nT
            S[i] += (j == 1 || j == nT ? FT(0.5) : one(FT)) * exp(logF(i, j) - Xmax[i])
        end
    end
    logA = Xmax .+ log.(S) .- log(FT(nT - 1))
    cCoda = (FT(1.5) * log(4FT(π) * D) .- logA .- log(4FT(π) * v * tl)) ./ (2FT(π) * cf)
    cCoda[.!isfinite.(cCoda)] .= NaN
    return cCoda
end

"""
    fit_qmean(data, time0, cRay) -> (misfit, QiEst, varQi)

Least-squares average inverse Q for `data - cRay = -time0 Q⁻¹`: estimate, sum of
squared residuals and variance; `(Inf, NaN, NaN)` if a coda constant is `NaN`.
MATLAB: local function `fitQ` in `Murat_lsqlinQmean.m` (MuRAT 4.1).
"""
function fit_qmean(data, time0, cRay)
    T = float(eltype(data))
    any(isnan, cRay) && return T(Inf), T(NaN), T(NaN)
    dataQ = data .- cRay
    G = -time0
    GG = dot(G, G)
    QiEst = dot(G, dataQ) / GG
    res = G .* QiEst .- dataQ
    misfit = dot(res, res)
    dof = max(length(G) - 1, 1)
    return misfit, QiEst, misfit / dof / GG
end

"""
    murat_lsqlin_qmean(cf, l, time0, rapsp, Qc, tCm, te, v, tl, Dfix = nothing)
        -> (d0, Q0, mDest, cRay)

`Murat_lsqlinQmean`: average inverse Q from the coda-normalized energy ratios,
data for the Q inversion and diffusion constant.
The data log(E_direct/E_coda · l²)/(2π f) follow -t Q⁻¹ + cCoda, with the coda constant
of each ray from the diffusion model (`murat_coda_constant`). For a given diffusion
constant D the average Q⁻¹ is the least-squares fit after removing cCoda ray by ray.
With `Dfix` (input `diffusionConstant = "Theoretical"`) D is fixed; otherwise
(`"Inverted"`) D is the value minimizing the misfit on a logarithmic grid of 241
values from 1e-3 to 1e3 km²/s, refined by `fminbnd` between the neighbours of the
grid minimum.
MATLAB: `Murat_lsqlinQmean.m` of MuRAT 4.1 (MuRAT 4.0 fitted a constant coda constant
and searched D afterwards).

# Arguments
- `cf`: central frequency (Hz).
- `l`: total ray length per trace (km).
- `time0`: travel time per trace (s).
- `rapsp`: direct-to-coda energy ratio per trace.
- `Qc`: inverse Qc per trace.
- `tCm`: coda start lapse time per trace (s).
- `te`: coda end lapse time per trace (s), `tCm + codaWindow`.
- `v`: average S-wave velocity (km/s).
- `tl`: length of the body-wave window (s).
- `Dfix`: fixed diffusion constant (km²/s), or `nothing` to estimate it.

# Returns
- `d0`: data for the Q inversion, log term minus the coda constant of each ray (nData).
- `Q0`: 2 × 2, `[mean coda constant  0; average inverse Q  variance]`.
- `mDest`: diffusion constant used (`Dfix` if given, km²/s).
- `cRay`: coda constant per ray (nData).
"""
function murat_lsqlin_qmean(cf, l, time0, rapsp, Qc, tCm, te, v, tl, Dfix = nothing)
    FT = float(promote_type(typeof(cf), eltype(l), eltype(time0), eltype(rapsp), eltype(Qc),
                            eltype(tCm), eltype(te), typeof(v), typeof(tl)))
    data = log.(rapsp .* l .^ 2) ./ (FT(2π) * cf)
    # Misfit of the average inverse Q fit for a diffusion constant D
    codaFit(D) = fit_qmean(data, time0, murat_coda_constant(cf, l, Qc, tCm, te, D, v, tl))[1]
    if Dfix !== nothing
        mDest = Dfix
    else
        # Grid search over log10(D) (grid points evaluated on threads), then local refinement
        logDs = FT.(range(-3, 3, length = 241))
        misfit = similar(data, length(logDs))
        Threads.@threads for n in eachindex(logDs)
            misfit[n] = codaFit(FT(10)^logDs[n])
        end
        all(isinf, misfit) &&
            error("The coda constant is undefined for some rays for all diffusion constants at $cf Hz.")
        # First minimum, as MATLAB min
        iMin = argmin(misfit)
        (iMin == 1 || iMin == length(logDs)) &&
            @warn "The estimated diffusion constant at $cf Hz is at the edge of the search range [1e-3 1e3]."
        iL, iR = max(iMin - 1, 1), min(iMin + 1, length(logDs))
        mDest = FT(10)^fminbnd_matlab(x -> codaFit(FT(10)^x), logDs[iL], logDs[iR])
    end
    cRay = murat_coda_constant(cf, l, Qc, tCm, te, mDest, v, tl)
    any(isnan, cRay) &&
        error(@sprintf("The coda constant is undefined for %d rays with the diffusion constant %.4g at %g Hz.",
                       count(isnan, cRay), mDest, cf))
    _, QiEst, varQi = fit_qmean(data, time0, cRay)
    Q0 = [mean(cRay) zero(FT); QiEst varQi]
    return data .- cRay, Q0, mDest, cRay
end

"""
    murat_inversion_q(A, d0, rapsp, method, Q0, iter, coordPrior, dampValue, smoothValue, D = nothing; rng)
        -> (Q, misfit, dampValue, lcurve)

`Murat_inversionQ` (Tikhonov): inversion of the coda-normalized energy
ratios for Q along the rays. Returns `(Q, misfit, dampValue, lcurve)`.
The data `d0` (from `murat_lsqlin_qmean`, ≈ -t Q⁻¹ per trace) are modelled
as `A * Qinv`, with A = minus the travel time spent in each cell, so the
result is the total-attenuation (inverse Q) value per cell.
MATLAB: `Murat_inversionQ.m` of MuRAT 4.1; only `method == "Tikhonov"` is available. In
the Tikhonov branch MATLAB does not use `Q0` and `coordPrior` (they serve the other
methods), so they are unused here too.

# Arguments
- `A`: Q matrix, minus the travel time (s) of each ray in each cell; rows =
  traces, columns = crossed cells (nData × nModel).
- `d0`: coda-normalized data (nData).
- `rapsp`: direct-to-coda energy ratios (nData), no longer used (MuRAT 4.1 keeps the
  argument so that existing calls keep working).
- `method`: inversion method name (`s.inversionMethod`).
- `Q0`: average coda constant and inverse Q (2 × 2, see `murat_lsqlin_qmean`).
- `iter`: maximum solver iterations.
- `coordPrior`: coordinates of the inverted cells (unused by Tikhonov).
- `dampValue`: damping relative to ||A|| (largest singular value, MuRAT 4.1): the
  penalty is (dampValue ||A||)² ||m||²; `nothing` for 0.1, or 0 when smoothing is used.
- `smoothValue`: weight of the first-difference regulariser `D`, relative to ||A||
  (MuRAT 4.1); `nothing` or 0 for no smoothing.
- `D`: first-difference operator for the columns of `A`, or `nothing`.
- `rng`: random number generator for the FISTA solver.

# Returns
- `Q`: inverse Q per cell (nModel).
- `misfit`: relative misfit reduction with respect to the starting model.
- `dampValue`: relative damping actually used.
- `lcurve`: `(rho, eta, reg_param)`.
"""
function murat_inversion_q(A, d0, rapsp, method, Q0, iter, coordPrior, dampValue, smoothValue, D = nothing; rng)
    MQ = size(A, 2)
    # Starting model (regionalization): d = d0 / (-travel time) = Q⁻¹ per
    # trace, averaged per cell with weights = fraction of the cell's total time
    d = d0 ./ vec(sum(A, dims = 2))
    Ab = abs.(A ./ sum(A, dims = 1))
    m0 = [sum(Ab[Ab[:, i] .> 0, i] .* d[Ab[:, i] .> 0]) for i in 1:MQ]
    method == "Tikhonov" ||
        error("Inversion method '$method' is not available yet in the Julia version (use \"Tikhonov\").")
    # Default relative damping 0.1 (0 if smoothing alone regularizes), relative to the
    # largest singular value of A as the smoothing weight
    smoothTikh = smoothValue !== nothing && smoothValue != 0 && D !== nothing && !isempty(D)
    dampValue = dampValue !== nothing ? abs(dampValue) : float(eltype(A))(smoothTikh ? 0 : 0.1)
    normA = opnorm(A)
    murat_print_regularisation("Q", normA, dampValue, smoothTikh, smoothValue)
    x, misfit, lcurve = tikhonov_solve(A, d0, dampValue * normA, m0, iter; rng = rng,
                                       smoothValue = smoothValue === nothing ? nothing : smoothValue * normA,
                                       D = D)
    return x, misfit, dampValue, lcurve
end

"""
    murat_input_testing(I, spike_o, spike_e, x, y, z) -> (checkInput, spike)

`Murat_inputTesting`: checkerboard pattern in MuRAT list order and cells of
the spike (between `spike_o` and `spike_e`, given as lat, lon, altitude).
MATLAB: `Murat_inputTesting.m`.

# Arguments
- `I`: checkerboard array (nx × ny × nz) of 0/1 from `checkerboard3d`.
- `spike_o`, `spike_e`: opposite corners of the spike box, `[lat, lon,
  altitude (m)]` (`spike_o` is the top), or `spike_o === nothing` for no spike.
- `x`, `y`, `z`: grid vectors (longitude °, latitude °, altitude m).

# Returns
- `checkInput`: checkerboard values per cell in MuRAT list order (x slowest,
  z fastest).
- `spike`: Bool mask of the cells strictly inside the box, or `nothing`.
"""
function murat_input_testing(I, spike_o, spike_e, x, y, z)
    # (nx, ny, nz) array to list with z fastest, as reshape(permute(I,[3 2 1]),[],1)
    checkInput = vec(permutedims(I, (3, 2, 1)))
    spike_o === nothing && return checkInput, nothing
    # r columns: lon, lat, altitude, compared with spike [lat, lon, altitude]
    r = unfold_xyz(x, y, z)
    spike = (r[:, 1] .> spike_o[2]) .& (r[:, 1] .< spike_e[2]) .&
            (r[:, 2] .> spike_o[1]) .& (r[:, 2] .< spike_e[1]) .&
            (r[:, 3] .< spike_o[3]) .& (r[:, 3] .> spike_e[3])
    return checkInput, spike
end

"""
    valueat(v, k)

`v[k]`, or `nothing` if `v === nothing`: per-frequency optional input values
(damping, smoothing), as MATLAB's `if ~isempty(v), v(k), else [] end`.
No MATLAB counterpart (Julia helper).
"""
valueat(v, k) = v === nothing ? nothing : v[k]

"""
    murat_inversion(m::Murat; seed = 0) -> Murat

`Murat_inversion`: peak-delay regionalization, Qc and Q inversions,
checkerboard and spike tests, for each frequency. Writes the result tables
in `<label>/TXT` and the L-curve data in `<label>/Tests/LCurve`.
Third stage of a run, after `murat_data` (measurements, rays, kernels,
selection) and before `murat_summary` / `murat_plot`.
MATLAB: `Murat_inversion.m` of MuRAT 4.1 (relative damping, first-difference
smoothing, coda constant per ray, `diffusionConstant`). Differences: the L-curves are
stored in `m.Qc.lcurves` (keys `"Qc_<f>_Hz"`, `"Q_<f>_Hz"` and, for the synthetic
tests, `"Qc_Checkerboard_<f>_Hz"`, `"Q_Spike_<f>_Hz"`, ...) and written as text
(MATLAB saves figures); the solver
outputs/exit flags of the other methods are not stored; the FISTA random
start comes from `seed`.

# Arguments
- `m`: run after `murat_data`, modified in place.
- `seed`: seed of the random generator used by the FISTA solver.

# Returns
- `m`, with `m.PD.modvPeakDelay` (nCells × 5 × nFreq), `m.Qc.modvQc` and
  `m.Q.modvQ` (nCells × 9 × nFreq), relative misfits, relative damping values,
  L-curves, coda constants (`m.Q.codaConstants`, 2 × nFreq: a priori, estimated),
  average Q (`m.Q.averageQ`, 2 × 2 × nFreq, see `murat_lsqlin_qmean`) and diffusion
  constant (`m.Q.estimatedDiffusion`, nFreq). Columns of
  `modv*[:, :, f]`: 1-3 lon, lat, altitude (m); 4 model (peak-delay
  variation, inverse Qc or inverse Q); 5 hit count (peak delay: rays crossing the
  cell; Qc: coda kernels whose sensitivity covers the cell, so much larger than for
  Q; Q: rays crossing the cell; MuRAT 4.2, zero for Qc and Q before); 6-7 checkerboard input/output; 8-9 spike input/output.
"""
function murat_inversion(m::Murat; seed = 0)
    s = m.input
    # Output folders removed at the end of an earlier run when empty (MuRAT 4.2)
    make_output_folders(s.label)
    g = m.grid
    rng = Random.MersenneTwister(seed)
    cf = s.centralFrequency
    modvP = g.modvPlot
    x, y, z = g.x, g.y, g.z
    nxyz = length(x) * length(y) * length(z)
    tWm = s.codaWindow
    vS = s.averageVelocityS
    tl = s.bodyWindow
    # Diffusion constant D = v_S / (3 Le⁻¹ B0) per frequency (Wu 1985; Wu and
    # Aki 1988), from the S velocity, inverse extinction length and albedo;
    # "Theoretical" fixes it in the coda-normalization fit, "Inverted" estimates it
    D = vS ./ 3 ./ s.iExtinctionLength ./ s.albedo
    diffMethod = lowercase(s.diffusionConstant)
    diffMethod in ("inverted", "theoretical") ||
        error("diffusionConstant must be \"Inverted\" or \"Theoretical\".")
    fixD = diffMethod == "theoretical"

    # Data, matrices and selection masks from `murat_data` (rows = traces,
    # columns of the matrices = grid cells; rcXX = cells crossed, retainXX =
    # traces kept, both per frequency)
    Apd_i = m.PD.inversionMatrixPeakDelay
    Ac_i = m.Qc.inversionMatrixQc
    A_i = m.Q.inversionMatrixQ
    luntot = m.rays.totalLengthRay
    time0 = m.rays.travelTime
    Qm = m.Qc.inverseQc
    RZZ = m.Qc.uncertaintyQc
    lpdelta = m.PD.variationPeakDelay
    rapE = m.Q.energyRatioBodyCoda
    retainPD, retainQc, retainQ = m.PD.retainPeakDelay, m.Qc.retainQc, m.Q.retainQ
    rcPD, rcQc, rcQ = m.PD.raysPeakDelay, m.Qc.raysQc, m.Q.raysQ
    tCoda = m.Qc.tCoda
    nFreq = size(rcPD, 2)

    # Output models: modvPD columns [lon lat alt ΔlogPD hitCount]; modvQc and
    # modvQ columns [lon lat alt model hitC checkIn checkOut spikeIn spikeOut]
    modvPD = zeros(nxyz, 5, nFreq)
    modvQc = zeros(nxyz, 9, nFreq)
    modvQ = zeros(nxyz, 9, nFreq)
    residualQc = zeros(nFreq)
    residualQ = zeros(nFreq)
    dValueQc = zeros(nFreq)
    dValueQ = zeros(nFreq)
    cConstants = zeros(2, nFreq)
    lcurves = Dict{String,Any}()
    averageQ = zeros(2, 2, nFreq)
    averageD = zeros(nFreq)

    # First-difference operator on the regular (metric) grid, for the Tikhonov
    # smoothing (MuRAT 4.1); restricted to the crossed cells in each inversion
    if size(g.modv, 1) == nxyz
        Dgrid = murat_gradient_operator(g.modv[:, 1:3])
    else
        Dgrid = nothing
        sm = [something(s.smoothingValueQc, [0.0]); something(s.smoothingValueQ, [0.0])]
        any(!=(0), sm) && s.inversionMethod == "Tikhonov" &&
            @warn "Grid of m.grid.modv does not match the model grid: Tikhonov smoothing is not applied."
    end

    # Checkerboard (0/1 blocks of sizeCheck cells) and spike mask, frequency
    # independent (MATLAB builds them inside the loop, once)
    I = checkerboard3d((length(x), length(y), length(z)), s.sizeCheck)
    checkInput, spikeInput = murat_input_testing(I, s.spikeLocationOrigin, s.spikeLocationEnd, x, y, z)

    for k in 1:nFreq
        cf_k = cf[k]
        fcName = replace(string(fmt_g(cf_k)), "." => "_")
        D_k = D[k]
        modvPD[:, 1:3, k] .= modvP[:, 1:3]
        modvQc[:, 1:3, k] .= modvP[:, 1:3]
        modvQ[:, 1:3, k] .= modvP[:, 1:3]

        # Peak-delay regionalization
        # (no inversion: each cell gets the mean log10 peak-delay variation of
        # the rays crossing it; cells without data get the mean of all cells)
        rcpd, rtpd = rcPD[:, k], retainPD[:, k]
        Apd_k = Apd_i[rtpd, rcpd]
        boxes = Apd_k .> 0
        counts = vec(sum(boxes, dims = 1))
        mpd = vec(sum(boxes .* lpdelta[rtpd, k], dims = 1)) ./ counts
        mpd[isnan.(mpd)] .= mean(filter(!isnan, mpd))
        modvPD[rcpd, 4, k] .= mpd
        modvPD[rcpd, 5, k] .= counts

        # Qc inversion
        rcqc, rtqc = rcQc[:, k], retainQc[:, k]
        Ac_k = Ac_i[rtqc, rcqc, k]
        wQc_k = murat_weight_qc(RZZ[rtqc, k], s.QcMeasurement)
        Qm_k = Qm[rtqc, k]
        coordQc = modvQc[rcqc, 1:3, k]
        DQc_k = restrict_operator(Dgrid, rcqc)
        sol, fval, dQc, lc = murat_inversion_qc(Ac_k, Qm_k, s.inversionMethod, s.MaximumIterations,
                                                wQc_k, coordQc, valueat(s.dampingValueQc, k),
                                                valueat(s.smoothingValueQc, k), DQc_k; rng = rng)
        modvQc[rcqc, 4, k] .= sol
        # Hit count: data with nonzero sensitivity in the cell (MuRAT 4.2)
        modvQc[rcqc, 5, k] .= vec(count(!iszero, Ac_k; dims = 1))
        residualQc[k] = fval
        # L-curves of this frequency, by inversion (MuRAT 4.1 keeps those of the
        # synthetic tests apart; 4.0 overwrote the data ones with them)
        lcs = Dict{String,Any}("Qc" => lc)
        @printf("Qc relative misfit reduction at %gHz is: %.4f\n", cf_k, fval)

        # Q inversion
        # (traces retained for both Q and Qc, because coda normalization uses Qc)
        rcq, rtq = rcQ[:, k], retainQ[:, k]
        keep = rtq .& rtqc
        # Dense block: the SVD of the L-curve needs it anyway
        A_k = Matrix(A_i[keep, rcq])
        Qc_k = Qm[keep, k]
        l = luntot[keep] ./ 1000
        time0_k = time0[keep]
        rapE_k = rapE[keep, k]
        tCm = tCoda[keep, k]
        coordQ = modvQ[rcq, 1:3, k]
        DQ_k = restrict_operator(Dgrid, rcq)
        te = tCm .+ tWm
        # A priori coda constant per trace from the diffusion model with the
        # theoretical D_k (printed and stored for comparison; NaN rays left out)
        cCoda = murat_coda_constant(cf_k, l, Qc_k, tCm, te, D_k, vS, tl)
        cPrior = mean(filter(!isnan, cCoda))
        # Coda constant per ray (cSynth, also used by the synthetic tests), average
        # Q⁻¹ and diffusion constant (fixed to D_k for "Theoretical")
        Dfix_k = fixD ? D_k : nothing
        d0, Q0, mDest, cSynth = murat_lsqlin_qmean(cf_k, l, time0_k, rapE_k, Qc_k, tCm, te, vS, tl, Dfix_k)
        cEst = Q0[1, 1]
        cConstants[:, k] .= (cPrior, cEst)
        @printf("A priori and estimated coda constants are %.4g and %.4g at %g Hz\n", cPrior, cEst, cf_k)
        if fixD
            @printf("Theoretical diffusion constant %.4g fixed in the inversion at %g Hz\n", D_k, cf_k)
        else
            @printf("A priori and estimated diffusion constants are %.4g and %.4g at %g Hz\n",
                    D_k, mDest, cf_k)
        end
        # Every frequency is kept (MuRAT 4.1; 4.0 kept the last one)
        averageQ[:, :, k] .= Q0
        averageD[k] = mDest
        solQ, fvalQ, dQ, lcQ = murat_inversion_q(A_k, d0, rapE_k, s.inversionMethod, Q0,
                                                 s.MaximumIterations, coordQ,
                                                 valueat(s.dampingValueQ, k),
                                                 valueat(s.smoothingValueQ, k), DQ_k; rng = rng)
        modvQ[rcq, 4, k] .= solQ
        modvQ[rcq, 5, k] .= vec(count(!iszero, A_k; dims = 1))
        residualQ[k] = fvalQ
        lcs["Q"] = lcQ
        @printf("Q relative misfit reduction at %gHz is: %.4f\n", cf_k, fvalQ)

        # Checkerboard
        # Input: checkerboard alternating min and max measured Qc⁻¹ (col 6);
        # spike input = mean Qc⁻¹ background with spikeValue in the box (col 8)
        modvQc[checkInput .== 1, 6, k] .= minimum(Qm_k)
        modvQc[checkInput .== 0, 6, k] .= maximum(Qm_k)
        modvQc[:, 8, k] .= mean(Qm_k)
        spikeInput === nothing || (modvQc[spikeInput, 8, k] .= s.spikeValue)

        # Synthetic Qc data from the input, inverted with the same matrix,
        # weights and damping as the real data (col 7 = recovered model)
        re_check = Ac_k * modvQc[rcqc, 6, k]
        solc, _, _, lcs["Qc_Checkerboard"] = murat_inversion_qc(Ac_k, re_check, s.inversionMethod, s.MaximumIterations,
                                           wQc_k, coordQc, dQc, valueat(s.smoothingValueQc, k), DQc_k;
                                           rng = rng)
        modvQc[rcqc, 7, k] .= solc

        # Q tests reuse the Qc inputs (cols 6-8). MATLAB quirk kept: col 7 (the Qc
        # checkerboard output) is copied too, so cells not crossed by Q rays keep the
        # Qc output in modvQ col 7. Synthetic energy ratios
        # E = exp(2πf (c + ∫Q⁻¹)) / l², with the coda constant c of each ray (MuRAT
        # 4.1; 4.0 used the mean), go through the same coda-normalization fit and Q
        # inversion as the real data
        modvQ[:, 6:8, k] .= modvQc[:, 6:8, k]
        re_checkQ = A_k * modvQ[rcq, 6, k]
        synth = exp.(2π * cf_k .* (cSynth .+ re_checkQ)) ./ l .^ 2
        d0c, Q0c, _ = murat_lsqlin_qmean(cf_k, l, time0_k, synth, Qc_k, tCm, te, vS, tl, Dfix_k)
        solcQ, _, _, lcs["Q_Checkerboard"] = murat_inversion_q(A_k, d0c, rapE_k, s.inversionMethod, Q0c,
                                           s.MaximumIterations, coordQ, dQ,
                                           valueat(s.smoothingValueQ, k), DQ_k; rng = rng)
        modvQ[rcq, 7, k] .= solcQ

        # Spike
        # (same procedure as the checkerboard, input col 8, output col 9)
        if spikeInput !== nothing
            re_spike = Ac_k * modvQc[rcqc, 8, k]
            sols, _, _, lcs["Qc_Spike"] = murat_inversion_qc(Ac_k, re_spike, s.inversionMethod, s.MaximumIterations,
                                               wQc_k, coordQc, dQc, valueat(s.smoothingValueQc, k), DQc_k;
                                               rng = rng)
            modvQc[rcqc, 9, k] .= sols
            re_spikeQ = A_k * modvQ[rcq, 8, k]
            synth = exp.(2π * cf_k .* (cSynth .+ re_spikeQ)) ./ l .^ 2
            d0s, Q0s, _ = murat_lsqlin_qmean(cf_k, l, time0_k, synth, Qc_k, tCm, te, vS, tl, Dfix_k)
            solsQ, _, _, lcs["Q_Spike"] = murat_inversion_q(A_k, d0s, rapE_k, s.inversionMethod, Q0s,
                                               s.MaximumIterations, coordQ, dQ,
                                               valueat(s.smoothingValueQ, k), DQ_k; rng = rng)
            modvQ[rcq, 9, k] .= solsQ
        end

        dValueQc[k] = dQc
        dValueQ[k] = dQ

        # Result tables (same names and columns as MATLAB) and L-curve values
        write_table(outdir(m, "TXT", "peakdelay_$(fcName)_Hz.txt"),
                    ["Lon", "Lat", "Depth", "ΔlogPD", "HitC"], modvPD[:, :, k])
        hdr9 = ["Check In", "Check Out", "Spike In", "Spike Out"]
        write_table(outdir(m, "TXT", "Qc_$(fcName)_Hz.txt"),
                    vcat(["Lon", "Lat", "Depth", "Qc", "HitC"], hdr9), modvQc[:, :, k])
        write_table(outdir(m, "TXT", "Q_$(fcName)_Hz.txt"),
                    vcat(["Lon", "Lat", "Depth", "Q", "HitC"], hdr9), modvQ[:, :, k])
        for (name, lc) in lcs
            lcurves["$(name)_$(fcName)_Hz"] = lc
            write_table(outdir(m, "Tests", "LCurve", "L-curve_$(name)_$(fcName)_Hz.txt"),
                        ["rho", "eta", "reg_param"], hcat(lc...))
        end
    end

    # Store the results in the run (same fields as the MATLAB structure;
    # DiffConstant goes to m.grid instead of Murat.input)
    g.DiffConstant = D
    m.PD.modvPeakDelay = modvPD
    m.Qc.modvQc = modvQc
    m.Qc.residualRedQc = residualQc
    m.Qc.dampingValueQc = dValueQc
    m.Qc.lcurves = lcurves
    m.Q.residualRedQ = residualQ
    m.Q.dampingValueQ = dValueQ
    m.Q.modvQ = modvQ
    m.Q.codaConstants = cConstants
    m.Q.averageQ = averageQ
    m.Q.estimatedDiffusion = averageD
    return m
end

"""
    fmt_g(x::Real)

`x` as an `Int` if it is integer-valued, so that frequencies print like
MATLAB `num2str` in file names (`6` rather than `6.0`, `1.5` stays `1.5`).
No MATLAB counterpart (Julia helper).
"""
fmt_g(x::Real) = isinteger(x) ? Int(x) : x

"""
    write_table(path, header, M)

Tab-delimited table with a header line (as MATLAB `writecell`).
Writes `header` (vector of column names) and the rows of the numeric
matrix `M`, each value with 15 significant digits. Used for the `TXT` result
tables and the L-curve files. MATLAB: `writecell(..., 'Delimiter', '\\t')` in
`Murat_inversion.m`.
"""
function write_table(path, header, M)
    open(path, "w") do io
        println(io, join(header, '\t'))
        for r in axes(M, 1)
            println(io, join([@sprintf("%.15g", v) for v in M[r, :]], '\t'))
        end
    end
end
