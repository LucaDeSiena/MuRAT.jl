# Coda sensitivity kernels (Murat_paasschensFunction, Murat_kernels,
# Murat_codaMatrix). Original creators: Angel De La Torre & Edoardo Del Pezzo.
#
# Units in this file: distances r, R, DR, D0 in km; coordinates of grids, events
# and stations in m; velocity v in km/s; times in s; inverse extinction length
# Le_1 in 1/km; albedo B0 dimensionless.

"""
    paasschens(r, v, B0, Le_1, dt, T) -> (t0, A0, N, coda)

Paasschens approximation of the energy Green's function (radiative transfer with
isotropic scattering) at distance `r` from the source: a delta (direct, coherent
energy) of amplitude `A0` at `t0 = r/v`, plus a coda sampled every `dt` from `t0`
to `T + 2dt`. Building block of the coda sensitivity kernel (`murat_kernels`).
MATLAB: `Murat_paasschensFunction.m` (the time vector output `t` is not returned).

# Arguments
- `r`: source distance (km).
- `v`: average velocity (km/s).
- `B0`, `Le_1`: albedo and inverse extinction length (1/km), vectors (one value per
  frequency).
- `dt`: time step (s).
- `T`: lapse time of interest (s).

# Returns
- `t0`: arrival time of the delta = start of the coda (s).
- `A0`: delta amplitude, `exp(-Le_1 v t0) / (4π r² v)`, one value per frequency.
- `N`: number of coda samples.
- `coda`: N × length(B0) coda samples at `t0, t0 + dt, ...`.
"""
function paasschens(r, v, B0, Le_1, dt, T)
    # Working precision: the promoted float type of the arguments
    FT = float(promote_type(typeof(r), typeof(v), eltype(B0), eltype(Le_1), typeof(dt), typeof(T)))
    t0 = r / v
    t = matlab_colon(t0, dt, T + 2dt)
    N = length(t)
    A0 = exp.(-Le_1 .* v .* t0) ./ (FT(4π) * r^2 * v)
    lR = length(B0)
    coda = zeros(FT, N, lR)
    # Coda E(r, t) = f1 * f2 * f3 * F, with F(x) = exp(x) sqrt(1 + 2.026/x)
    # (Paasschens' approximation); one_minus = 1 - t0²/t² clipped at 0.
    # Rational exponents are converted to the type of the base (exact here)
    for c in 1:lR, n in 1:N
        one_minus = max(1 - t0^2 / t[n]^2, zero(FT))
        f1 = one_minus^(1 // 8)
        f2 = (3 * B0[c] * Le_1[c] / (FT(4π) * v) / t[n])^(3 // 2)
        f3 = exp(-Le_1[c] * v * t[n])
        x = v * t[n] * B0[c] * Le_1[c] * one_minus^(3 // 4)
        F = x > 1e-30 ? exp(x) * sqrt(1 + FT(2.026) / x) : zero(x)
        coda[n, c] = f1 * f2 * f3 * F
    end
    # The sample at t0 is singular but integrable: MuRAT stores 2/3 of the next
    # sample there (MATLAB `coda(1)` is linear indexing, hence first column only)
    N >= 2 && (coda[1, 1] = coda[2, 1] * 2 / 3)   # as in MuRAT: first column only
    return t0, A0, N, coda
end

"""
    murat_kernels(T, event, station, modv, v, kT, B0, Le_1, lapseTimeMethod) -> (K, r)

Coda sensitivity kernel at lapse time `T` for an event-station couple, on a
regular grid around them (spacing = inversion grid step / kT). The kernel at a
point at distances r1 (from the source) and r2 (from the station) is the
convolution of the two Paasschens energy Green's functions evaluated at `T`; it is
non-zero only inside the ellipsoid r1 + r2 < v T. Used in `murat_data` to build the
Qc inversion matrix (through `murat_coda_matrix`).
MATLAB: `Murat_kernels.m`. Differences: no interactive pause when the grid has more
than 50e6 points (only a warning); K is points × frequencies (MATLAB points × 1 ×
frequencies).

# Arguments
- `T`: lapse time (s); a vector (one per frequency) is averaged when
  `lapseTimeMethod == "Peak"` (MuRAT 4.0; see the comment in the code for 4.1).
- `event`, `station`: coordinates `[x, y, z]` in m (only the first 3 are used).
- `modv`: inversion grid, nModel × ≥3 `[x y z ...]` in m (sets the grid step).
- `v`: average (S-wave) velocity (km/s).
- `kT`: factor dividing the inversion grid step (`kernelTreshold` setting); larger
  is finer and slower.
- `B0`, `Le_1`: albedo and inverse extinction length (1/km), one per frequency.
- `lapseTimeMethod`: `"Peak"`, `"Constant"` or `"Travel"`.

# Returns
- `K`: Nxyz × nFreq kernel values (zero outside the ellipsoid).
- `r`: Nxyz × 3 kernel grid coordinates in m (same reference as `event`), MuRAT list
  order.
"""
function murat_kernels(T, event, station, modv, v, kT, B0, Le_1, lapseTimeMethod)
    K, r, _ = kernels_with_axes(T, event, station, modv, v, kT, B0, Le_1, lapseTimeMethod)
    return K, r
end

"""
    kernels_with_axes(T, event, station, modv, v, kT, B0, Le_1, lapseTimeMethod)
        -> (K, r, axes)

`murat_kernels`, also returning the kernel grid vectors `axes = (x, y, z)` (m;
z descending), equal to `grid_axes(r)` but without sorting the Nxyz coordinates.
"""
function kernels_with_axes(T, event, station, modv, v, kT, B0, Le_1, lapseTimeMethod)
    # Working precision: the promoted float type of the arguments
    FT = float(promote_type(eltype(T), eltype(event), eltype(station), eltype(modv), typeof(v),
                            typeof(kT), eltype(B0), eltype(Le_1)))
    # Time step (s) of the Paasschens functions
    DT = FT(0.5)
    lR = length(B0)
    # Kernel grid steps (m) = inversion grid steps / kT (DRz < 0: z descending);
    # DR = smallest step in km, used as distance step of the catalogue
    x1 = sort(unique(modv[:, 1]))
    y1 = sort(unique(modv[:, 2]))
    z1 = sort(unique(modv[:, 3]), rev = true)
    DRx = (x1[2] - x1[1]) / kT
    DRy = (y1[2] - y1[1]) / kT
    DRz = (z1[2] - z1[1]) / kT
    DR = minimum((DRx, DRy, abs(DRz))) / 1000

    # Local reference centred on the source-station midpoint; S = half-size of the
    # kernel grid (m): distance v T travelled at lapse time plus a 5 km cushion
    origin = (event[1:3] .+ station[1:3]) ./ 2
    # MuRAT 4.1 removed this average ("each frequency retains its own lapse time"), but
    # its Murat_kernels then uses the vector T in scalar expressions (colon ranges,
    # zeros(NT, ...)), which cannot give one kernel per frequency; not ported, the 4.0
    # average is kept (no change with one frequency or the other lapse-time methods)
    lapseTimeMethod == "Peak" && (T = mean(T))
    S = (v * T + 5) * 1000
    xyzs = event[1:3] .- origin
    xyzr = station[1:3] .- origin
    # Source-station distance (km)
    D0 = sqrt(sum(abs2, xyzr .- xyzs)) / 1000

    # Grid: horizontally from -S to S; vertically from the top of the inversion
    # grid down to -S
    x_grid = matlab_colon(-S + DRx, DRx, S)
    y_grid = matlab_colon(-S + DRy, DRy, S)
    z_grid = matlab_colon(maximum(z1) - origin[3], DRz, -S)
    Nxyz = length(x_grid) * length(y_grid) * length(z_grid)
    Nxyz > 50e6 && @warn "A lot of points are going to be included in the kernel grid ($Nxyz points)"
    r_grid = unfold_xyz(x_grid, y_grid, z_grid)

    # Distances (km) of each grid point from the source (r1) and the station (r2);
    # only points inside the ellipsoid r1 + r2 < v T get a kernel value
    r1 = @views sqrt.((r_grid[:, 1] .- xyzs[1]) .^ 2 .+ (r_grid[:, 2] .- xyzs[2]) .^ 2 .+
                      (r_grid[:, 3] .- xyzs[3]) .^ 2) ./ 1000
    r2 = @views sqrt.((r_grid[:, 1] .- xyzr[1]) .^ 2 .+ (r_grid[:, 2] .- xyzr[2]) .^ 2 .+
                      (r_grid[:, 3] .- xyzr[3]) .^ 2) ./ 1000
    interior = r1 .+ r2 .< T * v

    # Catalog of Paasschens functions
    # (one per distance R = DR, 2DR, ..., v T)
    R = matlab_colon(DR, DR, T * v)
    NR = length(R)
    t0_R = zeros(FT, NR)
    A_R = zeros(FT, NR, lR)
    codas = Vector{Matrix{FT}}(undef, NR)
    for (ir, r) in enumerate(R)
        t0, A, _, coda = paasschens(r, v, B0, Le_1, DT, T)
        t0_R[ir] = t0
        A_R[ir, :] .= A
        codas[ir] = coda
    end
    # Pack the codas into NTmax × nFreq × NR (zero-padded). MATLAB preallocates
    # ceil((T+DT)/DT) rows and grows the array if a coda is longer; the max
    # reproduces that
    NTmax = max(ceil(Int, (T + DT) / DT), maximum(size.(codas, 1)))
    codaM = zeros(FT, NTmax, lR, NR)
    for ir in 1:NR
        codaM[1:size(codas[ir], 1), :, ir] .= codas[ir]
    end

    Kint = convolution_catalog(R, t0_R, A_R, codaM, T, DT, v, D0, DR)

    # Kernel on the grid: bilinear interpolation of the catalogue K(r1, r2) at
    # each interior point (exterior points stay 0)
    K = zeros(FT, Nxyz, lR)
    idx = findall(interior)
    for c in 1:lR
        Kc = @view Kint[:, :, c]
        if !isempty(idx)
            for n in idx
                K[n, c] = interp2_linear_clamped(R, R, Kc, r1[n], r2[n])
            end
            # Remaining NaN replaced by the maximum (MATLAB max ignores NaN)
            if any(isnan, view(K, :, c))
                mx = maximum(filter(!isnan, view(K, :, c)))
                K[isnan.(view(K, :, c)), c] .= mx
            end
        end
    end
    # Back to the original reference (m); the grid vectors shifted the same way
    r_out = r_grid .+ reshape(collect(origin), 1, 3)
    axes_out = (sort(unique(x_grid .+ origin[1])), sort(unique(y_grid .+ origin[2])),
                sort(unique(z_grid .+ origin[3]), rev = true))
    return K, r_out, axes_out
end

"""
    grid_axes(r) -> (x, y, z)

Grid vectors of a grid in MuRAT list order (`r`: n × ≥3, `[x y z ...]`): the sorted
unique coordinates, z descending.
"""
grid_axes(r) = (sort(unique(r[:, 1])), sort(unique(r[:, 2])), sort(unique(r[:, 3]), rev = true))

"""
    convolution_catalog(R, t0_R, A_R, codaM, T, DT, v, D0, DR) -> Kint

Catalog of the r1 - r2 convolutions of the Paasschens functions evaluated
at lapse time `T` (coda × coda plus coda × delta terms), NR × NR × nFreq.
Entry (i1, i2) is the kernel value for a point at distance `R[i1]` from the source
and `R[i2]` from the station:
`∫ E_coda(R[i1], u) E_coda(R[i2], T - u) du + A(R[i1]) E_coda(R[i2], T - t0(R[i1]))
+ A(R[i2]) E_coda(R[i1], T - t0(R[i2]))`, computed only when
`D0 - 2DR ≤ R[i1] + R[i2] < (T + DT) v` (otherwise 0). Symmetric in (i1, i2).
MATLAB: inlined in `Murat_kernels.m` (`coda_coda + coda_delta`).

# Arguments
- `R`: distances of the catalogue (km), length NR.
- `t0_R`, `A_R`: delta arrival times (s, length NR) and amplitudes (NR × nFreq).
- `codaM`: coda samples, NTmax × nFreq × NR (row u = time `t0 + (u-1) DT`).
- `T`, `DT`: lapse time and time step (s).
- `v`: average velocity (km/s).
- `D0`: source-station distance (km).
- `DR`: distance step (km).

# Returns
- `Kint`: NR × NR × nFreq kernel catalogue.
"""
function convolution_catalog(R, t0_R, A_R, codaM, T, DT, v, D0, DR)
    NR, lR = length(R), size(A_R, 2)
    Kint = zeros(promote_type(eltype(A_R), eltype(codaM), typeof(DT)), NR, NR, lR)
    # Lower triangle only, mirrored at the end of each step
    for i1 in 1:NR, i2 in 1:i1
        # Number of samples in the overlap of E(r1, t) and E(r2, T - t)
        # (MATLAB round: ties away from zero; `Int(round(...))` also works for BigFloat)
        N_mues = Int(round((T - t0_R[i1] - t0_R[i2]) / DT, RoundNearestTiesAway))
        if R[i1] + R[i2] >= (D0 - 2DR) && R[i1] + R[i2] < (T + DT) * v && N_mues >= 1
            for c in 1:lR
                # delta1 × coda2 + delta2 × coda1
                cd = A_R[i1, c] * codaM[N_mues+1, c, i2] + A_R[i2, c] * codaM[N_mues+1, c, i1]
                # coda1 × coda2: discrete convolution, sample times add up to ≈ T
                cc = zero(eltype(codaM))
                for u in 1:N_mues+1
                    cc += codaM[u, c, i1] * codaM[N_mues+2-u, c, i2]
                end
                Kint[i1, i2, c] = Kint[i2, i1, c] = cc * DT + cd
            end
        end
    end
    return Kint
end

"""
    murat_coda_matrix(modvQc, K, r) -> a

Coda sensitivity kernel moved to the inversion grid: the kernel `K` (one frequency)
is linearly interpolated at the inversion grid nodes `modvQc`; if any value is NaN
or all are zero, NaN and zeros are replaced by `floatmin` of the element type
(`floatmin()` for Float64, as MATLAB); the result is normalized to sum 1. Gives one
row of the Qc inversion matrix (MuRAT list order).
Used with `kernelType = "middle"` (MuRAT 3 behaviour: one kernel, at the middle of
the coda window); the MuRAT 4.0 default is [`murat_coda_matrix_differential`](@ref).
MATLAB: `Murat_codaMatrix.m` of MuRAT 3 (which received two kernels but only used
the second one); the kernel figure is not produced here.

# Arguments
- `modvQc`: inversion grid, nModel × ≥3 `[x y z ...]` in m.
- `K`: kernel values for one frequency (length Nxyz), from `murat_kernels`.
- `r`: Nxyz × 3 kernel grid coordinates in m, from `murat_kernels`.

# Returns
- `a`: Qc inversion matrix row (length nModel), sum 1.
"""
function murat_coda_matrix(modvQc, K::AbstractVector, r)
    return coda_matrix_row(K, grid_axes(r), grid_axes(modvQc))
end

"""
    coda_matrix_row(K, kaxes, iaxes) -> a

`murat_coda_matrix` with the grid vectors of the kernel grid (`kaxes`) and of the
inversion grid (`iaxes`) given, as returned by `grid_axes`; `murat_data` computes
them once per kernel and once per run.
"""
function coda_matrix_row(K::AbstractVector, kaxes, iaxes)
    # As MATLAB interp3: NaN where the inversion node is outside the kernel grid
    mK = kernel_on_grid(K, kaxes, iaxes)
    if any(isnan, mK) || all(==(0), mK)
        mK[isnan.(mK)] .= floatmin(eltype(mK))
        mK[mK .== 0] .= floatmin(eltype(mK))
    end
    # Back to MuRAT list order, normalized
    a = unfold_field(mK)
    return a ./ sum(a)
end

"""
    kernel_on_grid(K, kaxes, iaxes) -> mK

Kernel `K` (one frequency, MuRAT list order on the grid with vectors `kaxes`)
linearly interpolated at the nodes of the inversion grid with vectors `iaxes`
(NaN outside the kernel grid, as MATLAB `interp3`). Grid vectors as `grid_axes`
(z descending).

# Returns
- `mK`: kernel on the inversion grid, meshgrid array (ny, nx, nz).
"""
function kernel_on_grid(K::AbstractVector, kaxes, iaxes)
    xK, yK, zK = kaxes
    x, y, z = iaxes
    # Kernel as meshgrid array (ny, nx, nz): `fold_field` without copying
    KMesh = PermutedDimsArray(reshape(K, length(zK), length(yK), length(xK)), (2, 3, 1))
    return [interp3_linear(xK, yK, zK, KMesh, xi, yj, zk) for yj in y, xi in x, zk in z]
end

"""
    fix_kernel!(mK, K, r, x, y, z) -> mK

Repairs a kernel on the inversion grid, as `fixKernelLocal` in MuRAT 4.0: NaN
values become `floatmin` of the element type (`floatmin()` for Float64), negative
values 0; if no value is then above it, the kernel becomes a single 1 at the
inversion node nearest to the maximum of the original kernel `K` (grid `r`).

# Arguments
- `mK`: kernel on the inversion grid (ny, nx, nz), modified in place.
- `K`, `r`: the original kernel and its grid (from `murat_kernels`).
- `x`, `y`, `z`: inversion grid vectors (m; z descending).
"""
function fix_kernel!(mK, K::AbstractVector, r, x, y, z)
    tiny = floatmin(eltype(mK))
    mK[isnan.(mK)] .= tiny
    mK[mK .< 0] .= 0
    if !any(>(tiny), mK)
        # MATLAB max ignores NaN; ties go to the first index (also for min)
        idx = argmax(map(k -> isnan(k) ? oftype(k, -Inf) : k, K))
        nodes = unfold_xyz(x, y, z)
        d = vec(sum((nodes[:, 1:3] .- r[idx:idx, 1:3]) .^ 2, dims = 2))
        single = zeros(eltype(mK), size(nodes, 1))
        single[argmin(d)] = 1
        mK .= fold_field(x, y, z, single)
    end
    return mK
end

"""
    murat_coda_matrix_differential(modvQc, KS, rS, KE, rE) -> a

Differential coda sensitivity kernel on the inversion grid (MuRAT 4.0 default,
`kernelType = "differential"`): the kernels at the start (`KS`, lapse time tCoda)
and at the end (`KE`, tCoda + codaWindow) of the coda window are interpolated at
the inversion nodes, each repaired if it has NaN or is all zero, then
`KS - KE` is repaired (`fix_kernel!`: negative values set to 0) and normalized to
sum 1. One row of the Qc inversion matrix (MuRAT list order).
MATLAB: `Murat_codaMatrix.m` of MuRAT 4.0 (`mK = -(mKE - mKS)`); the kernel figure
is not produced here.

# Arguments
- `modvQc`: inversion grid, nModel × ≥3 `[x y z ...]` in m.
- `KS`, `rS`: kernel at the coda start (one frequency) and its grid.
- `KE`, `rE`: kernel at the coda end (one frequency) and its grid.

# Returns
- `a`: Qc inversion matrix row (length nModel), sum 1.
"""
function murat_coda_matrix_differential(modvQc, KS::AbstractVector, rS, KE::AbstractVector, rE)
    return coda_matrix_row_differential(KS, rS, grid_axes(rS), KE, rE, grid_axes(rE),
                                        grid_axes(modvQc))
end

"""
    coda_matrix_row_differential(KS, rS, aS, KE, rE, aE, iaxes) -> a

`murat_coda_matrix_differential` with the grid vectors of the two kernel grids
(`aS`, `aE`) and of the inversion grid (`iaxes`) given, as returned by `grid_axes`.
"""
function coda_matrix_row_differential(KS::AbstractVector, rS, aS, KE::AbstractVector, rE, aE, iaxes)
    mKS = kernel_on_grid(KS, aS, iaxes)
    mKE = kernel_on_grid(KE, aE, iaxes)
    (any(isnan, mKS) || all(==(0), mKS)) && fix_kernel!(mKS, KS, rS, iaxes...)
    (any(isnan, mKE) || all(==(0), mKE)) && fix_kernel!(mKE, KE, rE, iaxes...)
    # Sensitivity of the energy lost between the start and the end of the window
    mK = -(mKE .- mKS)
    fix_kernel!(mK, KE, rE, iaxes...)
    a = unfold_field(mK)
    return a ./ sum(a)
end

"""
    murat_coda_matrix_average(modvQc, kernels, j) -> a

Average coda sensitivity kernel on the inversion grid (`kernelType = "average"`):
the kernels at the centres of the `nSubwindows` subwindows of the coda window are
interpolated at the inversion nodes and averaged (midpoint rule for the time
average of the kernel over the window, as `trapz(t, K) / codaWindow`). The
average is repaired and normalized as in [`murat_coda_matrix`](@ref): with one
subwindow it gives the same row as `kernelType = "middle"`. No MATLAB counterpart.

# Arguments
- `modvQc`: inversion grid, nModel × ≥3 `[x y z ...]` in m.
- `kernels`: vector of `(K, r)` from `murat_kernels`, one per subwindow.
- `j`: frequency index (column of each `K`).

# Returns
- `a`: Qc inversion matrix row (length nModel), sum 1.
"""
function murat_coda_matrix_average(modvQc, kernels, j::Integer)
    iaxes = grid_axes(modvQc)
    return coda_matrix_row_average([(view(K, :, j), grid_axes(r)) for (K, r) in kernels], iaxes)
end

"""
    coda_matrix_row_average(kernels, iaxes) -> a

`murat_coda_matrix_average` with, for each subwindow, the kernel for one frequency
and the grid vectors of its kernel grid given as `(K, kaxes)`, and the grid vectors
of the inversion grid (`iaxes`), as returned by `grid_axes`.
"""
function coda_matrix_row_average(kernels, iaxes)
    mK = nothing
    hasNaN = false
    for (K, kaxes) in kernels
        mKk = kernel_on_grid(K, kaxes, iaxes)
        # A node outside one kernel grid counts as zero sensitivity at that time
        hasNaN |= any(isnan, mKk)
        mKk[isnan.(mKk)] .= 0
        mK === nothing ? (mK = mKk) : (mK .+= mKk)
    end
    mK ./= length(kernels)
    if hasNaN || all(==(0), mK)
        mK[mK .== 0] .= floatmin(eltype(mK))
    end
    a = unfold_field(mK)
    return a ./ sum(a)
end
