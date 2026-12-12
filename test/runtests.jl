# Unit tests of MuRAT.jl. The comparison with MATLAB MuRAT 4.0 on the MuRAT test
# data sets is summarised in the README (Validation).
using MuRAT
using Test
using Statistics
using LinearAlgebra
using Random

@testset "MuRAT.jl" begin
    @testset "MATLAB colon operator" begin
        v = MuRAT.matlab_colon(1e-5, 1e-5, 1e-1)
        @test length(v) == 10000
        @test v[1] == 1e-5 && v[end] == 0.1
        @test MuRAT.matlab_colon(0.5, 1, 3.2) == [0.5, 1.5, 2.5]
        @test MuRAT.matlab_colon(3, -1.5, 0) == [3.0, 1.5, 0.0]
        @test isempty(MuRAT.matlab_colon(1, 1, 0))
    end

    @testset "smooth (moving average)" begin
        y = collect(1.0:10.0) .^ 2
        s = MuRAT.smooth_moving(y, 5)
        @test s[1] == y[1]
        @test s[2] ≈ mean(y[1:3])
        @test s[5] ≈ mean(y[3:7])
        @test s[end] == y[end]
        @test MuRAT.smooth_moving(y, 6) == s          # even spans are reduced to odd
    end

    @testset "grid formats" begin
        x, y, z = [1.0, 2.0, 3.0], [10.0, 20.0], [0.0, -5.0, -10.0, -15.0]
        r = MuRAT.unfold_xyz(x, y, z)
        @test size(r) == (24, 3)
        @test r[1, :] == [1, 10, 0] && r[2, :] == [1, 10, -5] && r[5, :] == [1, 20, 0]
        v = collect(1.0:24.0)
        V = MuRAT.fold_field(x, y, z, v)
        @test size(V) == (2, 3, 4)
        @test MuRAT.unfold_field(V) == v
        X, Y, Z = MuRAT.meshgrid3(x, y, z)
        @test MuRAT.unfold_mesh(X, Y, Z, V)[:, 4] == v
        # Axes with a single node (MATLAB TestUnfoldXYZ): kernel grids at short lapse times
        for (x, y, z) in (([5.0], [10.0, 20], [-1.0, -2]), ([1.0, 2], [72.0], [-1.0, -2, -3]),
                          ([1.0, 2], [10.0, 20, 30], [-7.0]), ([1.0], [2.0], [3.0]))
            @test MuRAT.unfold_xyz(x, y, z) ==
                  reduce(vcat, [[a b c] for a in x for b in y for c in z])
        end
    end

    @testset "example inputs" begin
        # MATLAB TestInputMethods: the examples use an inversion method that exists
        for f in ("input_MSH.jl", "input_Toba.jl", "input_Romania.jl")
            input = include(joinpath(pkgdir(MuRAT), "examples", f))
            @test input isa MuratInput && input.inversionMethod == "Tikhonov"
            @test input.topography == false
        end
    end

    @testset "topography option" begin
        input = include(joinpath(pkgdir(MuRAT), "examples", "input_MSH.jl"))
        mytopo = ([0.0, 1.0], [0.0, 1.0], zeros(2, 2))
        @test MuRAT.input_topography(input, nothing) === nothing      # topography = false
        input.topography = true
        @test MuRAT.input_topography(input, mytopo) === mytopo         # topo keyword first
        # GeophysicalModelGenerator is not installed in the test environment: a clear
        # error with the command to install it
        @test_throws "Pkg.add(\"GeophysicalModelGenerator\")" MuRAT.input_topography(input, nothing)
    end

    @testset "envelope smoothing time" begin
        # MATLAB TestEnvelope
        data = randn(Random.MersenneTwister(1), 2000)
        sp = murat_envelope([3.0, 6.0], data, 100.0, 1.0)
        @test size(sp) == (2000, 2) && all(>=(0), sp)
        @test murat_envelope([3.0, 6.0], data, 100.0, 0.25) != sp
    end

    @testset "coda window" begin
        # MATLAB TestCodaCheck: the window starts at the lapse time from the origin,
        # also with a non-zero origin time (4.0 added it twice for "Travel")
        t = collect(0:1/50:180)
        pick, tCm, tWm, pd = 8.0, 1.5, 30.0, 2.0
        for o in (0.0, 30.0), (method, lapse) in (("Travel", tCm * pick), ("Constant", tCm),
                                                  ("Peak", pick + pd))
            tC, c0, c1 = MuRAT.murat_coda_check(o, o + pick, 50.0, tCm, tWm, t, [pd], method)
            @test first(tC) ≈ lapse
            @test t[first(c0)] ≈ o + lapse atol = 3 / 50
            @test t[first(c1)] - t[first(c0)] ≈ tWm atol = 2 / 50
        end
    end

    @testset "geodesy" begin
        d, az = MuRAT.geodistance(45.9805, -122.503, 46.39, -122.0)
        @test isapprox(d, 59832.39, atol = 0.01)
        lat, lon = MuRAT.georeckon(45.9805, -122.503, d, az)
        @test isapprox(lat, 46.39, atol = 1e-9) && isapprox(lon, -122.0, atol = 1e-9)
        @test MuRAT.geodistance(10.0, 20.0, 10.0, 20.0) == (0.0, 0.0)
    end

    @testset "interpolation" begin
        x, y, z = [0.0, 1.0, 2.0], [0.0, 1.0], [2.0, 1.0, 0.0]       # decreasing z
        X, Y, Z = MuRAT.meshgrid3(x, y, z)
        V = X .+ 2 .* Y .+ 3 .* Z
        @test MuRAT.interp3_linear(x, y, z, V, 0.5, 0.25, 1.5) ≈ 0.5 + 0.5 + 4.5
        @test isnan(MuRAT.interp3_linear(x, y, z, V, 3.0, 0.0, 0.0))
        K = [1.0 2.0; 3.0 4.0]
        @test MuRAT.interp2_linear_clamped([0.0, 1.0], [0.0, 1.0], K, 0.5, 0.5) ≈ 2.5
        @test MuRAT.interp2_linear_clamped([0.0, 1.0], [0.0, 1.0], K, -1.0, 0.8) == 2.0  # nearest node
        # fillmissing(...,'nearest') results checked in MATLAB R2025b
        @test MuRAT.fill_nearest!([1.0, NaN, 3.0]) == [1.0, 3.0, 3.0]
        @test MuRAT.fill_nearest!([5.0, NaN, NaN, NaN, 9.0]) == [5.0, 5.0, 9.0, 9.0, 9.0]
        @test MuRAT.fill_nearest!([NaN, NaN, 2.0, NaN]) == [2.0, 2.0, 2.0, 2.0]
        @test all(isnan, MuRAT.fill_nearest!([NaN, NaN]))
        A = reshape(collect(1.0:27.0), 3, 3, 3)
        B = copy(A); B[:, :, 1] .= NaN
        @test MuRAT.fill_nan3(B)[:, :, 1] == A[:, :, 2]
    end

    @testset "RMS envelope (MATLAB envelope(x, n, 'rms'))" begin
        x = [1.0, -2.0, 3.0, -4.0, 5.0, -6.0]
        xm = sum(x) / 6
        c = x .- xm
        e = MuRAT.rms_envelope(x, 4)          # even window: 1 sample before, 2 after
        @test e[1] ≈ xm + sqrt(sum(abs2, c[1:3]) / 3)
        @test e[3] ≈ xm + sqrt(sum(abs2, c[2:5]) / 4)
        @test e[6] ≈ xm + sqrt(sum(abs2, c[5:6]) / 2)
        @test MuRAT.rms_envelope(x, 3)[2] ≈ xm + sqrt(sum(abs2, c[1:3]) / 3)
    end

    @testset "pchip (MATLAB interp1 'pchip', 'extrap')" begin
        # values from MATLAB R2025b: interp1([0 1 2.5 4 7],[1 3 2 2.5 9],xq,'pchip','extrap')
        x, y = [0, 1, 2.5, 4, 7], [1.0, 3, 2, 2.5, 9]
        @test MuRAT.pchip(x, y, x) ≈ y
        p = MuRAT.pchip(x, y, collect(0:0.01:1))
        @test all(diff(p) .>= -1e-12)                 # monotone where the data are
        @test MuRAT.pchip([0.0, 1.0], [0.0, 2.0], [0.5, 2.0]) ≈ [1.0, 4.0]
        @test MuRAT.pchip([0, 1, 2], [0, 1, 4], [0.5]) isa Vector{Float64}   # integers: Float64
    end

    @testset "checkerboard and robust fit" begin
        I = MuRAT.checkerboard3d((4, 4, 4), 2)
        @test I[1, 1, 1] == I[2, 2, 1]
        @test I[1, 1, 1] != I[3, 1, 1]
        @test I[1, 1, 1] == I[1, 1, 2] && I[1, 1, 1] != I[1, 1, 3]
        x = collect(1.0:20.0)
        y = 2 .* x .+ 1
        y[5] += 50
        p = MuRAT.robust_line_fit(x, y)
        @test isapprox(p[1], 2, atol = 1e-3) && isapprox(p[2], 1, atol = 1e-2)
    end

    @testset "Qc from a synthetic coda" begin
        srate, f, Qc = 100.0, 6.0, 0.004
        t = collect(0:1/srate:40)
        E = t .^ -1.5 .* exp.(-2π * f * Qc .* t)
        E[1] = E[2]
        sp = reshape(E, :, 1)
        cs = round(Int, 15 * srate)
        ce = cs + round(Int, 10 * srate) - 1
        q, unc = MuRAT.murat_qc([f], sp, cs, ce, t[cs], srate, "NonLinear")
        @test isapprox(q[1], Qc, rtol = 0.02)
        ql, uncl = MuRAT.murat_qc([f], sp, cs, ce, t[cs], srate, "Linearized")
        @test isapprox(ql[1], Qc, rtol = 0.02)
        # MuRAT 4.1: the "Linearized" uncertainty is the correlation coefficient |R|
        @test 0.99 < uncl[1] <= 1
        # Late coda at 24 Hz: exp(-2πf L Qc⁻¹) underflows for the largest trial values,
        # whose NaN misfits are ignored (as MATLAB min)
        f, cs, t = 24.0, round(Int, 40 * srate), collect(0:1/srate:70)
        E = t .^ -1.5 .* exp.(-2π * f * Qc .* t)
        q, _ = MuRAT.murat_qc([f], reshape(E, :, 1), cs, cs + round(Int, 20 * srate) - 1, t[cs], srate, "NonLinear")
        @test isapprox(q[1], Qc, rtol = 0.02)
    end

    @testset "Paasschens function" begin
        t0, A, N, coda = MuRAT.paasschens(5.0, 2.5, [0.8], [0.1], 0.5, 20.0)
        @test t0 == 2.0
        @test N == length(MuRAT.matlab_colon(2.0, 0.5, 21.0))
        @test all(coda[2:end, 1] .> 0)
        @test A[1] ≈ exp(-0.1 * 2.5 * 2.0) / (4π * 25 * 2.5)
    end

    @testset "SAC files" begin
        # Header: 70 Float32, 40 Int32, 192 characters, then the Float32 samples
        function write_sac(path; a = 2.5f0, stla = 46.2f0, swap = false)
            fl = fill(-12345.0f0, 70)
            fl[1], fl[6], fl[7], fl[8], fl[9], fl[11] = 0.01f0, -1.0f0, -0.96f0, 0.0f0, a, 4.0f0
            fl[32], fl[33], fl[34], fl[36], fl[37], fl[39], fl[40] =
                stla, -122.2f0, 1500.0f0, 46.1f0, -122.3f0, 5.0f0, 2.1f0
            it = fill(Int32(-12345), 40)
            it[7], it[10] = 6, 5                         # nvhdr, npts
            ch = fill(UInt8(' '), 192)
            ch[1:3] .= codeunits("STA")
            ch[161:163] .= codeunits("HHZ")
            data = Float32[1, -2, 3.5, 0, 0.25]
            sw(v) = swap ? bswap.(v) : v
            open(io -> (write(io, sw(fl), sw(it), ch, sw(data))), path, "w")
            return path
        end
        mktempdir() do dir
            f = write_sac(joinpath(dir, "a.SAC"))
            t, d, h = read_sac(f)
            @test h.npts == 5 && h.delta == 0.01f0 && h.b == -1 && h.a == 2.5 && h.o == 0
            @test h.t[1] == 4 && h.t[2] == MuRAT.SAC_UNDEF
            @test h.stla == 46.2f0 && h.stel == 1500 && h.evdp == 5 && h.mag == 2.1f0
            @test h.kstnm == "STA" && h.kcmpnm == "HHZ"
            @test t ≈ -1 .+ 0.01f0 .* (0:4)
            @test d == [1, -2, 3.5, 0, 0.25]
            @test MuRAT.sac_time(h, "SAChdr.times.t0") == 4
            # Byte-swapped file reads identically
            @test read_sac(write_sac(joinpath(dir, "b.SAC"), swap = true)) == (t, d, h)
            # Missing P time or coordinate: an error naming the file
            for (name, kw) in (("noP.SAC", (a = -12345.0f0,)), ("noLat.SAC", (stla = -12345.0f0,)))
                g = write_sac(joinpath(dir, name); kw...)
                err = try
                    MuRAT.test_data([g], "o", "a", "t0")
                catch e
                    e
                end
                @test err isa ErrorException && occursin(g, err.msg)
            end
            _, _, flag = MuRAT.test_data([f], "o", "a", "t1")     # t1 undefined: S missing
            @test flag == 2
            # Undefined event depth is detected before the km -> m conversion (MuRAT 4.1)
            hd(evdp) = MuRAT.SacHeader(0.01, 0, 1, 0, 1, ntuple(_ -> -12345.0, 10), 46.2, -122.2, 1500,
                                       46.1, -122.3, evdp, 2.1, 5, "STA", "HHZ")
            @test_throws "missing event location" MuRAT.murat_location([46.0, -122.5, 0.0], hd(-12345.0))
            @test MuRAT.murat_location([46.0, -122.5, 0.0], hd(5.0))[1][3] == 5000
        end
    end

    @testset "SAC list and 3D model coverage (MuRAT 4.2, MATLAB PR #85)" begin
        mktempdir() do dir
            for f in ("a.sac", "b.SAC", "saved_traces.txt", ".hidden.sac")
                touch(joinpath(dir, f))
            end
            mkdir(joinpath(dir, "sub.sac"))                  # a folder, not a file
            files, skipped = MuRAT.list_sac(dir, Val(:skipped))
            @test basename.(files) == ["a.sac", "b.SAC"]
            @test skipped == ["saved_traces.txt"]
            @test MuRAT.list_sac(dir) == files
            empty = mkdir(joinpath(dir, "empty"))
            @test MuRAT.list_sac(empty, Val(:skipped)) == (String[], String[])
        end
        nodes(x0, x1, y0, y1, zt, zb) = vec.(collect.(ndgrid_like(range(x0, x1, 5), range(y0, y1, 5), range(zt, zb, 5))))
        ndgrid_like(a, b, c) = ([x for x in a, y in b, z in c], [y for x in a, y in b, z in c],
                                [z for x in a, y in b, z in c])
        g = collect(0.0:500:10000)
        # Model covers the grid: no warning, zero gaps
        x, y, z = nodes(-1000, 11000, -1000, 11000, 3000, -21000)
        gap = @test_logs MuRAT.murat_check_velocity_coverage(x, y, z, g, g, collect(2000.0:-500:-20000))
        @test all(==(0), values(gap))
        # Grid 2 km beyond the model to the east and 4 km below it
        x, y, z = nodes(0, 8000, 0, 10000, 1000, -4000)
        gap = @test_logs (:warn, r"east by 2.0 km, bottom by 4.0 km") MuRAT.murat_check_velocity_coverage(
            x, y, z, g, g, collect(1000.0:-200:-8000))
        @test gap.east == 2000 && gap.bottom == 4000
        @test gap.west + gap.south + gap.north + gap.top == 0
        # Less than half a grid step beyond the model: tolerated
        x, y, z = nodes(200, 10000, 0, 10000, 2000, -20000)
        @test_logs MuRAT.murat_check_velocity_coverage(x, y, z, g, g, collect(2000.0:-500:-20000))
    end

    @testset "ray tracing" begin
        x, y, z = collect(0.0:1000:5000), collect(0.0:1000:4000), collect(0.0:-1000:-4000)
        grid = (x = x, y = y, z = z)
        pvel = fill(5.0, length(y), length(x), length(z))
        # Homogeneous model: the traced ray is the straight source-receiver segment
        src, rec = [500.0, 700.0, -3300.0], [4300.0, 3500.0, -200.0]
        rma = MuRAT.murat_tracing(hcat(src, rec), grid, pvel)
        @test size(rma, 1) > 3
        @test rma[1, 2:4] == src && rma[end, 2:4] == rec
        u = (rec .- src) ./ norm(rec .- src)
        @test all(norm(cross(rma[i, 2:4] .- src, u)) < 1e-6 for i in axes(rma, 1))

        # Linear velocity field: trilinear interpolation and its gradient are exact
        lin(xx, yy, zz) = 4.0 + 2e-4 * xx - 1e-4 * yy - 3e-4 * zz
        pl = [lin(x[i], y[j], z[k]) for j in eachindex(y), i in eachindex(x), k in eachindex(z)]
        for p in ([1234.0, 2345.0, -1500.0], [4999.0, 10.0, -3999.0], [2000.0, 3000.0, -1000.0])
            @test MuRAT.murat_velocity(p..., grid, pl) ≈ lin(p...)
            @test collect(MuRAT.murat_veldicity(p..., grid, pl)) ≈ [2e-4, -1e-4, -3e-4]
        end
        # Outside the grid (MuRAT 4.1.1): gradient on the nearest face, zero along x
        @test collect(MuRAT.murat_veldicity(6000.0, 0.0, 0.0, grid, pl)) ≈ [0, -1e-4, -3e-4]
        @test MuRAT.murat_velocity(6000.0, 0.0, 0.0, grid, pl) ≈ lin(5000.0, 0.0, 0.0)

        # Matrix rows: inversion grid = propagation grid (as with a 1D model)
        modv = hcat(MuRAT.unfold_xyz(x, y, z), fill(5.0, length(x) * length(y) * length(z)))
        Apd, AQ, luntot, rplot, rc = murat_rays(modv, grid, pvel, vcat(src, rec))
        c = Apd .> 0
        @test all(>=(0), Apd) && count(c) > 1
        @test AQ[c] ≈ -Apd[c] ./ modv[c, 4] && all(==(0), AQ[.!c])
        @test luntot ≈ 1000 * sum(Apd) && luntot ≈ norm(rec .- src)
        @test size(rplot) == (100, 5) && sum(rc) >= count(c)
        # MuRAT quirk kept on purpose: a ray inside one cell is assigned to the next row
        a, b = [1200.0, 1300.0, -1200.0], [1800.0, 1700.0, -1900.0]
        cell = findfirst(r -> r[1] == 1000 && r[2] == 1000 && r[3] == -1000, eachrow(modv))
        Apd1, _, l1, _, _ = murat_rays(modv, grid, pvel, vcat(a, b))
        @test findall(>(0), Apd1) == [cell + 1] && l1 ≈ norm(b .- a)
    end

    @testset "ray tracing at the grid edges (MuRAT 4.1.1, Tests/TestRayTracing.m)" begin
        g = (x = collect(0.0:100:2000), y = collect(0.0:100:1500), z = collect(1000.0:-100:-2000))
        # pvel[j, i, k] in km/s, faster with depth
        pvel = [1.5 + 0.001 * (1000 - zk) for yj in g.y, xi in g.x, zk in g.z]
        # Velocity and gradient on every grid edge (points on the first/last nodes)
        corners = ([g.x[1], g.y[1], g.z[1]], [g.x[end], g.y[end], g.z[end]],
                   [g.x[1], g.y[end], g.z[1]], [g.x[end], g.y[1], g.z[end]])
        for c in corners
            @test MuRAT.murat_velocity(c..., g, pvel) ≈ 1.5 + 0.001 * (1000 - c[3]) atol = 1e-12
            @test collect(MuRAT.murat_veldicity(c..., g, pvel)) ≈ [0, 0, -0.001] atol = 1e-12
        end
        # Continuous outside the grid, no gradient across the face
        @test MuRAT.murat_velocity(500.0, 700.0, -2500.0, g, pvel) ≈
              MuRAT.murat_velocity(500.0, 700.0, -2000.0, g, pvel) atol = 1e-12
        @test MuRAT.murat_velocity(-300.0, 700.0, -350.0, g, pvel) ≈ 1.5 + 0.001 * 1350 atol = 1e-12
        @test collect(MuRAT.murat_veldicity(500.0, 700.0, -2500.0, g, pvel)) ≈ [0, 0, 0] atol = 1e-12
        # A point on a node belongs to the cell that starts there; the last node to the last cell
        @test MuRAT.murat_cornering(0.0, 0.0, 1000.0, g) == (1, 1, 1, 0)
        @test MuRAT.murat_cornering(100.0, 200.0, 700.0, g) == (2, 3, 4, 0)
        @test MuRAT.murat_cornering(2000.0, 1500.0, -2000.0, g) == (20, 15, 30, 0)
        # Homogeneous model, corner to corner: straight ray, travel time in s
        ph = fill(2.0, length(g.y), length(g.x), length(g.z))
        ray = [g.x[1] g.x[end]; g.y[1] g.y[end]; g.z[1] g.z[end]]
        rma = MuRAT.murat_tracing(ray, g, ph)
        @test rma[end, 5] ≈ norm(ray[:, 2] .- ray[:, 1]) / 2000 rtol = 1e-9
        @test rma[[1, end], 2:4] ≈ permutedims(ray) atol = 1e-9
        # Rays from and to the grid edges: travel times between the extreme velocities,
        # never zero, increasing along the ray
        srcs = ([g.x[1], g.y[1], g.z[end]], [g.x[1], 800.0, g.z[end]],
                [1000.0, g.y[1], g.z[end]], [g.x[end], g.y[end], -1000.0])
        recs = ([g.x[end], g.y[1], g.z[1]], [g.x[1], g.y[end], g.z[1]])
        for s in srcs, r in recs
            rma = MuRAT.murat_tracing(hcat(s, r), g, pvel)
            d = norm(r .- s)
            @test d / 3500 < rma[end, 5] < d / 1500
            @test issorted(rma[:, 5])
        end
        # Long first segment (> 5 cells): the long branch of murat_traveling, also in ms
        xs, ys, zs = [0.0, 1900.0], [0.0, 0.0], [0.0, 0.0]
        v = MuRAT.murat_velocity.(xs, ys, zs, Ref(g), Ref(ph))
        @test MuRAT.murat_traveling(xs, ys, zs, g, v, ph)[2] ≈ 1900 / 2.0
    end

    @testset "coda kernels" begin
        x = collect(0.0:5000:20000)
        z = collect(0.0:-5000:-20000)
        modv = MuRAT.unfold_xyz(x, x, z)
        modvQc = modv .+ [2500.0 2500.0 -2500.0]                 # cell centres
        ev, st = [5000.0, 5000.0, -10000.0], [15000.0, 12000.0, 0.0]
        v, T, W, B0, Le = 2.5, 10.0, 5.0, [0.8, 0.4], [0.12, 0.1]
        K, r = murat_kernels(T, ev, st, modv, v, 1, B0, Le, "Constant")
        @test size(K, 2) == 2 && size(r, 1) == size(K, 1)
        @test all(isfinite, K) && all(>=(0), K) && any(>(0), K)
        r1 = vec(sqrt.(sum(abs2, r .- ev', dims = 2))) ./ 1000
        r2 = vec(sqrt.(sum(abs2, r .- st', dims = 2))) ./ 1000
        @test all(==(0), K[r1 .+ r2 .> v * T * (1 + 1e-9), :])

        # Catalogue of convolutions: symmetric, non-negative, zero beyond (T + DT) v
        DT, DR = 0.5, 2.0
        R = MuRAT.matlab_colon(DR, DR, T * v)
        P = [MuRAT.paasschens(rr, v, B0, Le, DT, T) for rr in R]
        NT = maximum(p -> size(p[4], 1), P)
        codaM = zeros(NT, 2, length(R))
        for (i, p) in enumerate(P)
            codaM[1:size(p[4], 1), :, i] .= p[4]
        end
        Kint = MuRAT.convolution_catalog(R, first.(P), permutedims(hcat(getindex.(P, 2)...)),
                                         codaM, T, DT, v, 8.0, DR)
        @test all(isfinite, Kint) && all(>=(0), Kint) && any(>(0), Kint)
        @test Kint ≈ permutedims(Kint, (2, 1, 3))
        @test all(Kint[i, j, :] == [0, 0] for i in eachindex(R), j in eachindex(R)
                  if R[i] + R[j] >= (T + DT) * v)

        # Qc matrix rows: non-negative weights summing to 1
        KE, rE = murat_kernels(T + W, ev, st, modv, v, 1, B0, Le, "Constant")
        for j in 1:2
            a = murat_coda_matrix(modvQc, K[:, j], r)
            ad = MuRAT.murat_coda_matrix_differential(modvQc, K[:, j], r, KE[:, j], rE)
            # "average": one subwindow is the "middle" row; several give a valid row
            a1 = MuRAT.murat_coda_matrix_average(modvQc, [(K, r)], j)
            a2 = MuRAT.murat_coda_matrix_average(modvQc, [(K, r), (KE, rE)], j)
            @test a1 ≈ a
            for row in (a, ad, a2)
                @test length(row) == size(modv, 1) && all(>=(0), row) && sum(row) ≈ 1
            end
        end
    end

    @testset "inversion" begin
        rng = Random.MersenneTwister(1)
        A = randn(rng, 30, 6)
        lambda = 0.3
        # Positive true model: FISTA gives the unconstrained damped least squares
        xt = [1.0, 2.0, 0.5, 1.5, 3.0, 0.8]
        b = A * xt
        x = MuRAT.tikhonov_nonneg_fista(A, b, lambda; maxit = 5000, tol = 1e-12)
        xr = (A' * A + lambda^2 * I) \ (A' * b)
        @test all(>(0), xr)
        @test x ≈ xr rtol = 1e-6
        # Negative entry: the unconstrained solution goes negative, FISTA stays ≥ 0
        b2 = A * [1.0, -2.0, 0.5, 1.5, -3.0, 0.8]
        @test any(<(0), (A' * A + lambda^2 * I) \ (A' * b2))
        @test all(>=(0), MuRAT.tikhonov_nonneg_fista(A, b2, lambda; maxit = 5000))

        # L-curve: decreasing damping, decreasing residual, increasing solution norm
        F = svd(A)
        rho, eta, reg = MuRAT.l_curve_tikh_svd(F.U, F.S, b .+ 0.1 .* randn(rng, 30), 50)
        @test reg[1] ≈ F.S[1] && reg[end] ≈ F.S[end] && all(diff(reg) .< 0)
        @test all(diff(rho) .<= 1e-12) && all(diff(eta) .>= -1e-12)

        # MATLAB fminbnd (its documentation example: minimum of cos on [3, 4] at π)
        @test MuRAT.fminbnd_matlab(cos, 3, 4) ≈ π atol = 1e-4
        @test MuRAT.fminbnd_matlab(x -> (x - 2)^2 + 1, 0, 5) ≈ 2 atol = 1e-4

        # Coda constant per ray: the formula with a plain trapezoidal mean on 51 points
        cf, Qi, v, tl, Dt = 6.0, 0.005, 3.5, 1.0, 0.8
        l = collect(10.0:5:55)
        t0 = l ./ v
        Qc, tC = fill(0.004, 10), fill(15.0, 10)
        c = MuRAT.murat_coda_constant(cf, l, Qc, tC, tC .+ 10, Dt, v, tl)
        ts = range(15, 25, length = 51)
        wt = [0.5; ones(49); 0.5]
        Fm = [sum(wt .* ts .^ -1.5 .* exp.(-r^2 ./ (4Dt .* ts) .- 2π * cf * 0.004 .* ts)) / 50 for r in l]
        @test c ≈ (1.5log(4π * Dt) .- log.(Fm) .- log(4π * v * tl)) ./ (2π * cf) rtol = 1e-12
        @test all(isnan, MuRAT.murat_coda_constant(cf, l, Qc, tC, tC .+ 10, 0.0, v, tl))   # D = 0
        # Coda normalization from exact data log(E l²)/(2πf) = c(D) - t Q⁻¹:
        # D fixed ("Theoretical") and estimated ("Inverted")
        E = exp.(2π * cf .* (c .- t0 .* Qi)) ./ l .^ 2
        d0, Q0, mD, cR = MuRAT.murat_lsqlin_qmean(cf, l, t0, E, Qc, tC, tC .+ 10, v, tl, Dt)
        @test mD == Dt && cR ≈ c && d0 ≈ -t0 .* Qi
        @test Q0[1, 1] ≈ mean(c) && Q0[2, 1] ≈ Qi && Q0[1, 2] == 0 && abs(Q0[2, 2]) < 1e-20
        d0, Q0, mD, cR = MuRAT.murat_lsqlin_qmean(cf, l, t0, E, Qc, tC, tC .+ 10, v, tl)
        @test mD ≈ Dt rtol = 1e-3
        @test Q0[2, 1] ≈ Qi rtol = 1e-3

        # Relative damping, warm start and iteration-limit warning (MATLAB
        # Tests/TestRelativeDamping.m): random non-negative ray lengths through 40 cells
        function problem(seed)
            r = Random.MersenneTwister(seed)
            A = rand(r, 120, 40) .* (rand(r, 120, 40) .< 0.3)
            return A, 0.004 .+ 0.002 .* rand(r, 40)
        end
        quiet(f) = redirect_stdout(f, devnull)          # inversions print ||A|| and damping
        A, mt = problem(1)
        @test_logs (:warn, r"maximum of 2 iterations") MuRAT.tikhonov_nonneg_fista(A, A * mt, 1e-6; maxit = 2, tol = 1e-12)
        # From the exact solution of a consistent undamped problem FISTA stops at once
        A, mt = problem(2)
        x = @test_logs MuRAT.tikhonov_nonneg_fista(A, A * mt, 0.0; maxit = 5, tol = 1e-7, x0 = mt)
        @test x ≈ mt rtol = 1e-6
        # Q: scaling A and the data does not change the model
        A, mt = problem(3)
        d0, Q0 = -A * mt, [0 0; mean(mt) 0]
        invq(A, d, damp) = quiet(() -> MuRAT.murat_inversion_q(A, d, nothing, "Tikhonov", Q0, 5000, nothing, damp,
                                                               nothing; rng = Random.MersenneTwister(1)))[1]
        for c in (1e-3, 1e3)
            @test invq(-c .* A, c .* d0, 0.1) ≈ invq(-A, d0, 0.1) rtol = 1e-4
        end
        # Qc: larger data weights scale the weighted matrix and data alike
        A, mt = problem(4)
        Qm = A * mt ./ vec(sum(A, dims = 2))
        invqc(RZZ) = quiet(() -> MuRAT.murat_inversion_qc(A, Qm, "Tikhonov", 5000, RZZ, nothing, 0.1, nothing;
                                                           rng = Random.MersenneTwister(1)))[1]
        @test invqc(ones(120) ./ 30) ≈ invqc(ones(120)) rtol = 1e-4
        # More damping: smaller model norm, larger misfit
        A, mt = problem(5)
        d0 = -A * mt .* (1 .+ 0.05 .* randn(Random.MersenneTwister(6), 120))
        Q0 = [0 0; mean(mt) 0]
        sols = [invq(-A, d0, dv) for dv in (0.03, 0.1, 0.3, 1)]
        @test all(diff(norm.(sols)) .< 0)
        @test all(diff([norm(-A * q - d0) for q in sols]) .> 0)
        # Default relative damping 0.1, returned as used
        @test quiet(() -> MuRAT.murat_inversion_q(-A, d0, nothing, "Tikhonov", Q0, 5000, nothing, nothing, nothing;
                                                  rng = Random.MersenneTwister(1)))[3] == 0.1
        # First-difference smoothing (MATLAB Tests/TestTikhonovSmoothing.m)
        function grid3(nx, ny, nz)
            # nodes in MATLAB ndgrid(z, y, x) order: z fastest
            return [[x, y, z] for z in -(0:nz-1) .* 2000.0, y in (0:ny-1) .* 8000.0, x in (0:nx-1) .* 9000.0] |>
                   vec |> v -> permutedims(reduce(hcat, v))
        end
        c = grid3(4, 3, 5)[randperm(Random.MersenneTwister(7), 60), :]
        D = MuRAT.murat_gradient_operator(c)
        nPairs = 3 * 3 * 5 + 4 * 2 * 5 + 4 * 3 * 4
        @test size(D) == (nPairs, 60) && D isa MuRAT.SparseMatrixCSC
        @test all(iszero, sum(D, dims = 2)) && all(==(2), sum(abs.(D), dims = 2)) && iszero(D * ones(60))
        @test all(r -> count(abs.(c[findall(!iszero, D[r, :])[1], :] .- c[findall(!iszero, D[r, :])[2], :]) .> 0) == 1,
                  1:nPairs)
        D3 = MuRAT.murat_gradient_operator(grid3(3, 3, 3))
        for sv in (nothing, 0)
            @test MuRAT.murat_regulariser(27, 0.7, sv, D3) == (I, 0.7)
        end
        @test MuRAT.murat_regulariser(27, 0.7, 0.2, nothing) == (I, 0.7)
        D = MuRAT.murat_gradient_operator(grid3(3, 4, 2))
        L, lam = MuRAT.murat_regulariser(24, 0.3, 2, D)
        x = randn(Random.MersenneTwister(8), 24)
        @test lam == 1
        @test norm(L * x)^2 ≈ 0.09 * norm(x)^2 + 4 * norm(D * x)^2 rtol = 1e-12
        # Rays as random straight segments through a 12 × 12 grid
        function smooth_problem(seed)
            r = Random.MersenneTwister(seed)
            mt = vec([0.004 + 0.002 * sin(i / 3) * cos(j / 4) for i in 1:12, j in 1:12])
            A = zeros(300, 144)
            for k in 1:300
                p, q = 12 .* rand(r, 2), 12 .* rand(r, 2)
                for t in range(0, 1, length = 200)
                    xy = p .+ t .* (q .- p)
                    A[k, min(12, floor(Int, xy[1]) + 1) + 12 * min(11, floor(Int, xy[2]))] += norm(q .- p) / 200
                end
            end
            return A, mt
        end
        D = MuRAT.murat_gradient_operator(grid3(12, 12, 1))
        # (iteration-limit warnings of these comparisons are not shown)
        silent(f) = Base.CoreLogging.with_logger(f, Base.CoreLogging.NullLogger())
        tik(A, d, damp, x0, it; kw...) =
            silent(() -> MuRAT.tikhonov_solve(A, d, damp, x0, it; rng = Random.MersenneTwister(1), kw...)[1])
        A, mt = smooth_problem(1)
        m6 = tik(A, A * mt, 0.05, mt, 500)
        @test tik(A, A * mt, 0.05, mt, 500; smoothValue = 0, D = D) == m6
        A, mt = smooth_problem(2)
        d = A * mt .* (1 .+ 0.1 .* randn(Random.MersenneTwister(3), 300))
        err(m) = norm(m - mt) / norm(mt)
        lams = 10 .^ (-3:0.5:1)
        @test minimum(l -> err(tik(A, d, 0, mt, 2000; smoothValue = l, D = D)), lams) <
              minimum(l -> err(tik(A, d, l, mt, 2000)), lams)
        # A uniform model is in the null space of D: smoothing keeps the best mean
        A, mt = smooth_problem(4)
        d = A * mt
        a1 = A * ones(144)
        cBest = (a1' * d) / (a1' * a1)
        mWeak = tik(A, d, 0, mt, 2000; smoothValue = 1, D = D)
        mStrong = tik(A, d, 0, mt, 2000; smoothValue = 30, D = D)
        @test std(mStrong) / mean(mStrong) < std(mWeak) / mean(mWeak)
        @test mean(mStrong) ≈ cBest rtol = 1e-2
        @test mean(tik(A, d, 30, mt, 2000)) < 0.5 * cBest
        # Smoothing alone: default damping 0 (otherwise 0.1)
        A, mt = smooth_problem(5)
        dq(sv) = silent(() -> quiet(() -> MuRAT.murat_inversion_q(-A, -A * mt, nothing, "Tikhonov", [0 0; mean(mt) 0],
                                                                  200, nothing, nothing, sv, D;
                                                                  rng = Random.MersenneTwister(1))))[3]
        @test dq(0.5) == 0 && dq(nothing) == 0.1

    end

    @testset "data selection" begin
        # Two recordings × 3 components, 2 frequencies; missing components are skipped
        pd = [1.0 10; 2 20; 3 30; 4 40; 5 50; 6 60]
        miss = falses(6, 2, 3)
        miss[2, 1, 1] = true                        # recording 1, f1: PD of component 2
        miss[4:6, 2, 1] .= true                     # recording 2, f2: no valid PD
        miss[1:3, 1, 2] .= true                     # recording 1, f1: no valid Qc
        q = pd ./ 100
        p, qm, rz, ra, rc = MuRAT.murat_components(3, pd, q, q, pd, pd, miss)
        @test p[1, 1] == 2 && p[1, 2] == 20 && p[2, 1] == 5 && isnan(p[2, 2])
        @test isnan(qm[1, 1]) && isnan(rz[1, 1]) && qm[2, 1] ≈ 0.05 && qm[1, 2] ≈ 0.2
        @test ra == [2.0 20; 5 50] && rc == ra
        # A rejected trace (NaN measurements) is skipped like a missing component
        # (MATLAB 4.1 returns NaN for the whole recording)
        pdn, qn = copy(pd), copy(q)
        pdn[6, :] .= NaN
        qn[6, :] .= NaN
        missn = copy(miss)
        missn[6, :, 1] .= true                      # NaN peak delays fail the limits
        p, qm, rz, ra, rc = MuRAT.murat_components(3, pdn, qn, qn, pdn, pdn, missn)
        @test p[2, 1] == 4.5 && qm[2, 1] ≈ 0.045 && rz[2, 2] ≈ 0.45 && ra == [2.0 20; 4.5 45] && rc == ra

        # Qc retained: "NonLinear" = positive Qc and uncertainty below fT
        Qm = [0.01, 0.02, -0.01, 0.03, 0.0, 0.02]
        RZZ = [0.001, 0.01, 0.001, 0.002, 0.001, NaN]
        @test MuRAT.murat_retain_qc(0.006, Qm, RZZ, "NonLinear") == [1, 0, 0, 1, 0, 0]
        @test MuRAT.murat_retain_qc(0, Qm, RZZ, "NonLinear") == [1, 0, 0, 1, 0, 0]
        # "Linearized": |R| > fT and Qc below mean + 2 std (the 0.5 outlier goes)
        Qm = [fill(0.01, 5); fill(0.012, 5); 0.5; -0.01; 0.011]
        RZZ = [fill(0.9, 11); 0.9; 0.001]
        @test MuRAT.murat_retain_qc(0.006, Qm, RZZ, "Linearized") == [trues(10); 0; 0; 0]
        # Defaults (mean, 2 std, no ray-length cut) are the MATLAB selection
        @test MuRAT.murat_retain_qc(0.006, Qm, RZZ, "Linearized"; centre = "mean", nStd = 2,
                                    rayLength = fill(5000.0, 13), minRayLength = 0) ==
              [trues(10); 0; 0; 0]
        # "median": median ± n·1.4826 MAD, symmetric (a low outlier also goes)
        Qmm = [0.010, 0.011, 0.012, 0.010, 0.011, 0.012, 0.010, 0.011, 0.001, 0.5]
        RZm = fill(0.9, 10)
        @test MuRAT.murat_retain_qc(0.006, Qmm, RZm, "Linearized"; centre = "median") ==
              [trues(8); 0; 0]
        @test MuRAT.murat_retain_qc(0.006, Qmm, RZm, "Linearized"; centre = "mean") ==
              [trues(9); 0]
        @test_throws ErrorException MuRAT.murat_retain_qc(0.006, Qmm, RZm, "Linearized"; centre = "mode")
        # Minimum ray length (km; rayLength in m), for both measurement methods
        len = [fill(20e3, 8); 5e3; 5e3]
        @test MuRAT.murat_retain_qc(0.006, Qmm, RZm, "Linearized"; centre = "median",
                                    rayLength = len, minRayLength = 10) == [trues(8); 0; 0]
        @test MuRAT.murat_retain_qc(0.006, Qmm, fill(0.001, 10), "NonLinear";
                                    rayLength = len, minRayLength = 10) == [trues(8); 0; 0]

        # Declustering keeps, per station and cell, the highest quality; a repeated
        # location (rows 1 and 2) uses the first recording's uncertainty and index
        # (MuRAT 4.1; 4.0 indexed the uncertainties by the reduced list: [0, 1, 1, 0])
        loc = [0.5 0.5 5000 0.2 0.2 0; 0.5 0.5 5000 0.2 0.2 0; 0.5 0.5 5000 0.3 0.3 0; 0.6 0.6 5000 0.2 0.2 0]
        @test MuRAT.murat_declustering([0, 0, 0], [1, 1, -10000], [0, 1], [0, 1], [0, -10000],
                                       1 ./ [0.5, 0.1, 0.2, 0.3], loc, 1) == [0, 0, 1, 1]
        # Events binned once per cell give the same result as the brute-force search over
        # all refined cells (the former code), with events exactly on cell boundaries
        # (in no cell) and outside the grid
        function declustering_bruteforce(origin, ending, x, y, z, uncertainty, locationsDeg, factor)
            lat_grid = collect(range(origin[2], ending[2], length = length(y) * factor))
            lon_grid = collect(range(origin[1], ending[1], length = length(x) * factor))
            z_grid = -collect(range(origin[3], ending[3], length = length(z) * factor))
            loc, idx = MuRAT.unique_rows_stable(locationsDeg)
            indKeep = falses(length(uncertainty))
            kept = zeros(0, 8)
            for i in 1:length(lon_grid)-1, j in 1:length(lat_grid)-1, k in 1:length(z_grid)-1
                f = @views findall((loc[:, 1] .> lon_grid[i]) .& (loc[:, 1] .< lon_grid[i+1]) .&
                                   (loc[:, 2] .> lat_grid[j]) .& (loc[:, 2] .< lat_grid[j+1]) .&
                                   (loc[:, 3] .> z_grid[k]) .& (loc[:, 3] .< z_grid[k+1]))
                isempty(f) && continue
                orig = idx[f]
                ev = hcat(loc[f, :], 1 ./ uncertainty[orig], orig)
                d, _ = MuRAT.sortrows_matlab(ev, [4, 7])
                kept = vcat(kept, d[MuRAT.unique_last_indices(d[:, 4]), :])
            end
            isempty(kept) && return indKeep
            indKeep[Int.(MuRAT.sortrows_matlab(kept, [8])[1][:, 8])] .= true
            return indKeep
        end
        origin, ending = [46.0, -122.5, 2000], [46.4, -122.0, -8000]
        lon_grid = collect(range(origin[1], ending[1], length = 3 * 2))
        lat_grid = collect(range(origin[2], ending[2], length = 4 * 2))
        z_grid = -collect(range(origin[3], ending[3], length = 3 * 2))
        rngd = Random.MersenneTwister(3)
        n = 400
        ev = hcat(origin[1] .+ (ending[1] - origin[1]) .* (1.2 .* rand(rngd, n) .- 0.1),
                  origin[2] .+ (ending[2] - origin[2]) .* (1.2 .* rand(rngd, n) .- 0.1),
                  -origin[3] .+ (origin[3] - ending[3]) .* (1.2 .* rand(rngd, n) .- 0.1))
        ev[1:40, 1] .= rand(rngd, lon_grid, 40)     # on boundaries (incl. the grid edges)
        ev[41:80, 2] .= rand(rngd, lat_grid, 40)
        ev[81:120, 3] .= rand(rngd, z_grid, 40)
        ev = ev[rand(rngd, 1:n, 2n), :]              # repeated events
        sta = [46.1 -122.1 100; 46.2 -122.3 200; 46.3 -122.2 300][rand(rngd, 1:3, 2n), :]
        locs = hcat(ev, sta)
        unc = rand(rngd, 2n)
        keep = MuRAT.murat_declustering(origin, ending, 1:3, 1:4, 1:3, 1 ./ unc, locs, 2)
        @test keep == declustering_bruteforce(origin, ending, 1:3, 1:4, 1:3, unc, locs, 2)
        @test 0 < count(keep) < 2n

        # Peak delay: robust line in log-log, the outlier and invalid data are not kept
        n = 20
        tp = collect(range(0.2, 1.2, length = n))
        lpd = 0.5 .* tp .+ 0.1 .+ 0.01 .* sin.(1:n)
        lpd[7] += 1
        yes = trues(n)
        yes[3] = false
        Apd = Matrix{Float64}(I, n, n)
        pab, lpdelta, keep, cross = MuRAT.murat_retain_peak_delay(tp, lpd, yes, Apd, 2)
        @test isapprox(pab, [0.5, 0.1], atol = 0.02)
        @test lpdelta ≈ lpd .- (pab[1] .* tp .+ pab[2])
        @test findall(.!keep) == [3, 7] && cross == keep
    end

    @testset "NonLinear uncertainty and weighted least squares (MuRAT 4.1.2)" begin
        # Same values as MATLAB Murat_Qc / Murat_uncertaintyNonLinear (R2025b) on a
        # deterministic envelope and on a misfit curve
        sr, cf, tC = 20, 3.0, 60.0
        t = collect(tC + 1/sr:1/sr:tC + 20)
        coda(a) = t .^ -1.5 .* exp.(-2π * cf * 0.004 .* t) .* (1 .+ a .* sin.(7 .* t)) .^ 2
        q, s = MuRAT.murat_qc([cf], reshape(coda(0.3), :, 1), 1, length(t), tC, sr, "NonLinear")
        @test q[1] ≈ 0.00394 rtol = 1e-12
        @test s[1] ≈ 4.7193376599092901e-05 rtol = 1e-8
        qv = collect(1e-5:1e-5:1e-2)
        E = 10 .+ 1e3 .* abs.(qv .- 0.004)
        @test MuRAT.murat_uncertainty_nonlinear(qv, E, 50) ≈ 0.00028281321904599112 rtol = 1e-8
        # σ grows with the noise and does not depend on the amplitude scale
        _, s0 = MuRAT.murat_qc([cf], reshape(coda(0.05), :, 1), 1, length(t), tC, sr, "NonLinear")
        _, s2 = MuRAT.murat_qc([cf], reshape(1e6 .* coda(0.3), :, 1), 1, length(t), tC, sr, "NonLinear")
        @test s0[1] < s[1]
        @test s2[1] ≈ s[1] rtol = 1e-9
        # Sharper misfit curve, smaller σ; a perfect fit falls back to the grid step
        @test MuRAT.murat_uncertainty_nonlinear(qv, 10 .+ 1e4 .* abs.(qv .- 0.004), 50) <
              MuRAT.murat_uncertainty_nonlinear(qv, E, 50)
        @test MuRAT.murat_uncertainty_nonlinear(qv, 1e4 .* abs.(qv .- 0.004), 50) ≈ 1e-5
        # NaN misfits (underflowing predictions) have zero probability
        En = copy(E); En[qv .> 0.008] .= NaN
        keep = qv .<= 0.008
        @test MuRAT.murat_uncertainty_nonlinear(qv, En, 50) ≈
              MuRAT.murat_uncertainty_nonlinear(qv[keep], E[keep], 50) rtol = 1e-12
        @test MuRAT.murat_uncertainty_nonlinear(qv, En, 50) ≈ 0.0002828131877079459 rtol = 1e-8
        # Two measurements of one cell: the solution is sum(w Qm)/sum(w), w = 1/σ²
        w = MuRAT.murat_weight_qc([1e-3, 2e-3], "NonLinear")
        Qm = [0.004, 0.008]
        sol = redirect_stdout(devnull) do
            MuRAT.murat_inversion_qc(reshape([1.0, 1.0], 2, 1), Qm, "Tikhonov", 5000, w,
                                     nothing, 0, nothing; rng = Random.MersenneTwister(1))[1]
        end
        @test sol[1] ≈ sum(w .* Qm) / sum(w) rtol = 1e-3
    end

    @testset "Qc weights and Peak coda windows (MuRAT 4.1.1)" begin
        # Weights: |R|² for "Linearized", 1/σ² for "NonLinear", 0 for invalid values
        @test MuRAT.murat_weight_qc([0.9, 0.5, 0.0, NaN], "Linearized") ≈ [0.81, 0.25, 0, 0]
        w = MuRAT.murat_weight_qc([1e-3, 2e-3, 0.0], "NonLinear")
        @test w ≈ [1e6, 2.5e5, 0] && w[1] > w[2]
        @test_throws ErrorException MuRAT.murat_weight_qc([0.1], "Other")
        # "Linearized" selection keeps the good fits (|R| above fT)
        @test MuRAT.murat_retain_qc(0.5, [0.0040, 0.0041, 0.0039, 0.0040, 0.0041],
                                    [0.95, 0.9, 0.8, 0.2, 0.1], "Linearized") == [1, 1, 1, 0, 0]
        # "NonLinear" warning flags the uncertainties murat_retain_qc discards
        nl = redirect_stdout(devnull) do
            MuRAT.murat_data_warning(["a", "b", "c"], 0, 10, 0.1, 6e-3, fill(1.0, 3, 1),
                                     fill(0.004, 3, 1), reshape([1e-4, 5e-3, 1e-2], 3, 1),
                                     fill(10.0, 3, 1), fill(10.0, 3, 1), 1, 0, "NonLinear")
        end
        @test nl[3][1] == ["c"]
        # Declustering keeps the highest quality of two pairs in the same cell
        loc2 = [0.5 0.5 5000 0.2 0.2 0; 0.5 0.6 5000 0.2 0.2 0]
        @test MuRAT.murat_declustering([0, 0, 0], [1, 1, -10000], [0, 1], [0, 1], [0, -10000],
                                       [0.2, 0.9], loc2, 1) == [0, 1]
        # A poor "NonLinear" fit (large σ) barely moves the Qc model
        rngw = Random.MersenneTwister(3)
        A = rand(rngw, 80, 20) .* (rand(rngw, 80, 20) .< 0.4)
        A[vec(sum(A, dims = 2)) .== 0, 1] .= 1
        A = A ./ sum(A, dims = 2)
        mt = fill(0.005, 20)
        Qm = A * mt
        sig = fill(1e-4, 80)
        Qm[1], sig[1] = 0.05, 1e-2
        sol = redirect_stdout(devnull) do
            MuRAT.murat_inversion_qc(A, Qm, "Tikhonov", 5000, MuRAT.murat_weight_qc(sig, "NonLinear"),
                                     nothing, 0.01, nothing; rng = Random.MersenneTwister(1))[1]
        end
        @test maximum(abs.(sol .- mt)) / 0.005 < 0.1

        # "Peak": each frequency uses its own coda window
        srate = 100
        tt = collect((1:6000) ./ srate)
        cf, iq = [2.0, 8.0], [0.004, 0.002]
        env(f, q) = tt .^ -1.5 .* exp.(-2π .* f .* tt .* q)
        sp = hcat(env(cf[1], iq[1]), env(cf[2], iq[2]))
        # before 24 s frequency 2 decays ten times faster: the window of frequency 1
        # (10-20 s) would give a wrong value
        early = 1:24srate
        fast = env(cf[2], 10iq[2])
        sp[early, 2] .= fast[early] .* (sp[24srate, 2] / fast[24srate])
        tC = [10.0, 25.0]
        cS = floor.(Int, tC .* srate .- 1)
        cE = cS .+ (10srate - 1)
        q, _ = MuRAT.murat_qc(cf, sp, cS, cE, tC, srate, "Linearized")
        @test q ≈ iq rtol = 1e-2
        # A scalar window gives the same values as that window repeated
        q1, _ = MuRAT.murat_qc(cf, sp, cS[2], cE[2], tC[2], srate, "Linearized")
        q2, _ = MuRAT.murat_qc(cf, sp, [cS[2], cS[2]], [cE[2], cE[2]], [tC[2], tC[2]], srate, "Linearized")
        @test q1 == q2
        # Coda energies in each frequency's window
        spb = ones(3000, 2)
        spb[1001:2000, 1] .= 4
        spb[2001:3000, 2] .= 9
        rBC, _ = MuRAT.murat_body(1, 0.1, 100, spb, 100, [1001, 2001], [2000, 3000])
        @test rBC ≈ [1 / 4, 1 / 9] rtol = 0.02
        # Kernels take one lapse time at a time
        @test_throws ErrorException MuRAT.murat_kernels([10.0, 20.0], [0, 0, -5000], [1000, 0, 0],
                                                         [0 0 0; 1000 1000 -1000], 3.0, 1, [0.5], [0.02], "Peak")
    end

    @testset "element types" begin
        # The computational functions follow the element type of their inputs: Float32
        # in gives Float32 out (close to Float64); BigFloat agrees with Float64
        cv(T, x::AbstractFloat) = T(x)
        cv(T, x::AbstractArray{<:AbstractFloat}) = T.(x)
        cv(T, x::Union{Tuple,NamedTuple}) = map(y -> cv(T, y), x)
        cv(T, x) = x
        floats(x::AbstractFloat) = Any[x]
        floats(x::Union{Tuple,AbstractArray}) = reduce(vcat, map(floats, collect(x)); init = Any[])
        floats(x) = Any[]
        function check(f, args...; rtol = 1e-5, big = true)
            r64 = Float64.(floats(f(args...)))
            r32 = floats(f(cv(Float32, args)...))
            @test !isempty(r32) && all(x -> x isa Float32, r32)
            @test Float64.(r32) ≈ r64 rtol = rtol
            if big
                rb = floats(f(cv(BigFloat, args)...))
                @test all(x -> x isa BigFloat, rb)
                @test Float64.(rb) ≈ r64 rtol = 1e-12
            end
        end
        rng = Random.MersenneTwister(1)

        @testset "utilities and interpolation" begin
            check(MuRAT.matlab_colon, 0.5, 0.25, 3.0)
            @test MuRAT.matlab_colon(1, 1, 3) isa Vector{Float64}            # integers: Float64
            data = randn(rng, 500)
            check(MuRAT.detrend_linear, data)
            check(MuRAT.rms_envelope, data, 25)
            check(r -> MuRAT.tukeywin(50, r), 0.3)
            check(MuRAT.trapz_columns, [1.0 2; 3 4; 5 7.5], 0.1)
            check(MuRAT.unfold_xyz, [1.0, 2], [3.0, 4, 5], [-1.0, -2])
            check(MuRAT.robust_line_fit, collect(1.0:20), 2 .* (1:20) .+ 1 .+ sin.(1:20))
            x, y, z = [0.0, 1, 2], [0.0, 1], [2.0, 1, 0]
            X, Y, Z = MuRAT.meshgrid3(x, y, z)
            check(MuRAT.interp3_linear, x, y, z, X .+ 2 .* Y .* Z, 0.5, 0.25, 1.5)
            @test MuRAT.interp3_linear(Float32.(x), Float32.(y), Float32.(z), Float32.(X), 3.0f0, 0.0f0, 0.0f0) isa Float32
            check(MuRAT.interp2_linear_clamped, [0.0, 1], [0.0, 1], [1.0 2; 3 4.5], 0.3, 0.6)
        end

        @testset "coda kernels" begin
            check(MuRAT.paasschens, 5.0, 2.47, [0.8, 0.4], [0.1, 0.12], 0.5, 20.0)
            x = collect(0.0:5000:20000)
            z = collect(0.0:-5000:-20000)
            modv = MuRAT.unfold_xyz(x, x, z)
            modvQc = modv .+ [2500.0 2500.0 -2500.0]
            ev, st = [5000.0, 5000.0, -10000.0], [15000.0, 12000.0, 0.0]
            kern(T, ev, st, modv, v, B0, Le) = murat_kernels(T, ev, st, modv, v, 1, B0, Le, "Constant")
            check(kern, 10.0, ev, st, modv, 2.47, [0.8, 0.4], [0.12, 0.1])
            function rows(T, ev, st, modv, modvQc, v, B0, Le)
                K, r = kern(T, ev, st, modv, v, B0, Le)
                KE, rE = kern(T + 5, ev, st, modv, v, B0, Le)
                return murat_coda_matrix(modvQc, K[:, 1], r),
                       MuRAT.murat_coda_matrix_differential(modvQc, K[:, 2], r, KE[:, 2], rE),
                       murat_coda_matrix(modvQc .+ 10^6, K[:, 1], r)       # outside: floatmin
            end
            check(rows, 10.0, ev, st, modv, modvQc, 2.47, [0.8, 0.4], [0.12, 0.1])
        end

        @testset "rays" begin
            x, y, z = collect(0.0:1000:5000), collect(0.0:1000:4000), collect(0.0:-1000:-4000)
            grid = (x = x, y = y, z = z)
            pvel = [4 + xi / 5000 - yj / 10000 - 3zk / 10000 + sin(xi / 700) / 2
                    for yj in y, xi in x, zk in z]
            check(MuRAT.murat_velocity, 1234.0, 2345.0, -1500.0, grid, pvel)
            check(MuRAT.murat_veldicity, 1234.0, 2345.0, -1500.0, grid, pvel)
            locM = [500.0, 700.0, -3300.0, 4300.0, 3500.0, -200.0]
            check((l, g, M) -> MuRAT.murat_tracing(reshape(l, 3, 2), g, M), locM, grid, pvel)
            modv = hcat(MuRAT.unfold_xyz(x, y, z), vec(permutedims(pvel, (3, 1, 2))))
            # Apd, AQ, luntot, rplot (the hit counts stay Float64)
            check((m, g, M, l) -> murat_rays(m, g, M, l)[1:4], modv, grid, pvel, locM)
        end

        @testset "measurements" begin
            data = randn(rng, 2000)
            check(d -> murat_envelope([3.0, 6.0], d, 100.0, 0.25), data; rtol = 1e-6)
            t = collect(0:0.01:40)
            E = t .^ -1.5 .* exp.(-2π * 6 * 0.004 .* t) .* (1 .+ 0.05 .* sin.(1:length(t)))
            E[1] = E[2]
            sp = hcat(E, E .^ 1.1)
            check((cf, sp, tC) -> MuRAT.murat_qc(cf, sp, 1500, 2499, tC, 100, "Linearized"), [6.0, 3.0], sp, t[1500])
            check((cf, sp, tC) -> MuRAT.murat_qc(cf, sp, 1500, 2499, tC, 100, "NonLinear"), [6.0, 3.0], sp, t[1500])
            check(MuRAT.murat_body, 2.5, 1.0, 100.0, sp, 300, 1500, 2499)
        end

        @testset "inversion" begin
            A = abs.(randn(rng, 30, 6))
            b = A * [1.0, 2.0, 0.5, 1.5, 3.0, 0.8] .+ 0.1 .* randn(rng, 30)
            check((A, b, l) -> MuRAT.tikhonov_nonneg_fista(A, b, l; maxit = 5000, tol = 1e-12), A, b, 0.3)
            F = svd(A)
            check((U, s, b) -> MuRAT.l_curve_tikh_svd(U, s, b, 20; outside_range = true), F.U, F.S, b)
            # LAPACK SVD and pinv: Float32 and Float64 only
            check((A, b, l, x0) -> MuRAT.tikhonov_solve(A, b, l, x0, 3000; rng = Random.MersenneTwister(2)),
                  A, b, 0.3, ones(6); big = false)
            Ac, Qm, RZZ = A ./ sum(A, dims = 2), 0.004 .+ 0.001 .* rand(rng, 30), 1 .+ rand(rng, 30)
            coord = hcat(46 .+ 0.01 .* (1:6), -122 .+ 0.02 .* (1:6), -1000.0 .* [1, 1, 2, 2, 3, 3])
            check((Ac, Qm, RZZ, coord) -> redirect_stdout(devnull) do
                      MuRAT.murat_inversion_qc(Ac, Qm, "Tikhonov", 3000, RZZ, coord, nothing, 5.0;
                                               rng = Random.MersenneTwister(2))[1:3]
                  end,
                  Ac, Qm, RZZ, coord; big = false)
            check(MuRAT.murat_smoothing, coord, 5.0, 0.3; rtol = 1e-4)
            l = collect(10.0:5:55)
            t0 = l ./ 3.5
            E = exp.(2π * 6 .* (0.3 .- t0 .* 0.005)) ./ l .^ 2 .* (1 .+ 0.05 .* sin.(1:10))
            check((l, Qc, tC, D, v, tl) -> MuRAT.murat_coda_constant(6, l, Qc, tC, tC .+ 10, D, v, tl),
                  l, fill(0.004, 10), fill(15.0, 10), 0.8, 3.5, 1.0)
            check((l, t0, E, Qc, tC, v, tl, D) -> MuRAT.murat_lsqlin_qmean(6, l, t0, E, Qc, tC, tC .+ 10, v, tl, D)[1:2],
                  l, t0, E, fill(0.004, 10), fill(15.0, 10), 3.5, 1.0, 0.8)
        end
    end

    # Reference values generated with this version of MuRAT.jl (MuRAT 4.1.2 port) on
    # Julia 1.11.9; the run writes its output folder MSH into a temporary directory
    @testset "empty output folders (MuRAT 4.2)" begin
        root = joinpath(mktempdir(), "run")
        mkpath(joinpath(root, "Spike", "Qc")); mkpath(joinpath(root, "Spike", "Q"))
        mkpath(joinpath(root, "Results", "Q")); mkpath(joinpath(root, "Results", "Qc"))
        touch(joinpath(root, "Results", "Qc", "a.png"))
        removed = redirect_stdout(() -> murat_remove_empty_folders(root), devnull)
        @test length(removed) == 4
        @test !isdir(joinpath(root, "Spike")) && !isdir(joinpath(root, "Results", "Q"))
        @test isfile(joinpath(root, "Results", "Qc", "a.png"))
        # The root is kept even when it ends up empty
        rm(joinpath(root, "Results"); recursive = true)
        @test isempty(murat_remove_empty_folders(root)) && isdir(root)
        # make_output_folders recreates them
        MuRAT.make_output_folders(root)
        @test all(f -> isdir(joinpath(root, f)), MuRAT.OUTPUT_FOLDERS)
    end

    @testset "Mount St. Helens example (regression)" begin
        # Sums of the hit counts (column 5) of TXT/Qc_<f>_Hz.txt: same as MATLAB MuRAT
        # master a43bfb7 (4.2 dev), cell by cell. Q: Julia values; MATLAB gives
        # [700, 1012, 1519, 1692] (one cell differs at 3 Hz: the Delaunay triangulation of
        # the 3D velocity model is not unique, see the README)
        MSH_HITC_QC = [31916, 37926, 38549, 41708]
        MSH_HITC_Q = [701, 1012, 1519, 1692]
        cd(mktempdir()) do
            input = include(joinpath(pkgdir(MuRAT), "examples", "input_MSH.jl"))
            # The example data have no origin and S times (expected warnings)
            # The MSH grid ends at 122.000°W, the model at 122.074°W (MATLAB gives the same)
            warnings = ((:warn, "Missing origin times."), (:warn, "Missing S-wave times."),
                        (:warn, r"beyond the 3D velocity model \(east by 5\.4 km\)"))
            # With the MuRAT 4.1.1 Qc weights FISTA converges before MaximumIterations
            # (4.1.0 weights: 12 iteration-limit warnings)
            m = @test_logs warnings... redirect_stdout(() -> run_murat(input; plots = false), devnull)
            sumk(M) = [sum(M[:, k]) for k in 1:4]
            col(M, c, f) = [f(M[:, c, k]) for k in 1:4]
            # Largest elementwise relative difference from the reference values
            relerr(v, ref) = maximum(abs.(v .- ref) ./ abs.(ref))

            # Data stage
            @test length(m.grid.listSac) == 448
            @test sumk(m.PD.retainPeakDelay) == [416, 402, 410, 420]
            # Same counts as MATLAB 4.1.2 with fitTresholdLinear = 0 (4.1.1 with 0.006:
            # [162, 264, 248, 255]; 4.1.0: [145, 247, 228, 234])
            @test sumk(m.Qc.retainQc) == [271, 263, 248, 254]
            @test sumk(m.Q.retainQ) == [143, 202, 242, 238]
            # Crossed cells as MATLAB master (with the MuRAT 4.1.1 ray tracing)
            @test sumk(m.PD.raysPeakDelay) == [169, 169, 168, 166]
            @test sumk(m.Qc.raysQc) == [527, 562, 578, 587]
            @test sumk(m.Q.raysQ) == [140, 159, 166, 166]
            @test size(m.Qc.modvQc) == size(m.Q.modvQ) == (720, 9, 4)
            @test size(m.PD.modvPeakDelay) == (720, 5, 4)
            @test relerr([sum(m.Qc.inverseQc[m.Qc.retainQc[:, k], k]) for k in 1:4],
                         [1.90525, 1.06774, 0.34653, 0.20554]) < 1e-6
            # MATLAB master: 7.388012180e6 m (3D model: the triangulation differs)
            @test sum(m.rays.totalLengthRay) ≈ 7.3879563549e6 rtol = 1e-6
            @test sum(m.PD.inversionMatrixPeakDelay) ≈ 7387.9563549 rtol = 1e-6
            @test relerr(m.PD.fitrobust, [0.3208804066 0.5927370014 0.6183381918 0.6384875599;
                                          0.3269452372 0.09979159832 0.06098681161 0.03825904072]) < 1e-6

            # Inversions (Qc model sums agree with MATLAB 4.1.2 within 7e-7, with the same
            # retained data: 1.39752498, 0.5885368874, 0.3130299463, 0.1729528865)
            @test relerr(col(m.Qc.modvQc, 4, sum), [1.397525961, 0.5885369335, 0.3130299429, 0.1729528864]) < 1e-4
            @test relerr(col(m.Qc.modvQc, 4, norm), [0.1276191146, 0.05813039893, 0.03119328236, 0.0129534987]) < 1e-4
            @test relerr(col(m.Q.modvQ, 4, sum), [4.68155997, 2.41357681, 1.012661244, 0.8131890237]) < 1e-4
            @test relerr(col(m.Q.modvQ, 4, norm), [0.7692642823, 0.3568840117, 0.133427395, 0.09722094344]) < 1e-4
            @test relerr(col(m.PD.modvPeakDelay, 4, sum), [1.591025345, 0.08994704982, -0.5911138763, -13.38414193]) < 1e-4
            @test relerr(col(m.PD.modvPeakDelay, 4, norm), [0.8898687574, 0.6161905861, 0.5416660843, 2.329852318]) < 1e-4
            @test relerr(m.Qc.residualRedQc, [0.42384763, 0.3221493389, 0.4044533195, 0.5794773501]) < 1e-4
            @test relerr(m.Q.residualRedQ, [0.6011915295, 0.702891887, 0.7089770536, 0.7419354323]) < 1e-4
            # Coda normalization: theoretical diffusion constant (diffusionConstant =
            # "Theoretical"), average Q⁻¹ for every frequency (MuRAT 4.1)
            @test m.Q.estimatedDiffusion ≈ 2.5 ./ 3 ./ [0.12, 0.12, 0.1, 0.1] ./ [0.8, 0.6, 0.4, 0.2]
            @test size(m.Q.averageQ) == (2, 2, 4)
            @test relerr(m.Q.averageQ[2, 1, :], [0.02343871115, 0.01128811218, 0.004279129577, 0.003598231556]) < 1e-6
            @test relerr(m.Q.codaConstants[2, :], [0.5883201987, 0.3088355997, 0.1538713798, 0.1094697118]) < 1e-6
            # Checkerboard outputs at 12 Hz depend on the FISTA step size, i.e. on the
            # randn stream, which differs between Julia 1.10 and 1.11+ (up to 6e-4)
            @test relerr(col(m.Qc.modvQc, 7, sum), [2.29900347, 1.061438722, 0.6821136708, 0.2577257461]) < 2e-3
            @test relerr(col(m.Qc.modvQc, 7, norm), [0.1555749272, 0.06912653079, 0.04140211339, 0.01550964315]) < 2e-3
            @test relerr(col(m.Q.modvQ, 7, sum), [2.587387731, 1.259873763, 0.767292895, 0.2970344096]) < 2e-3
            @test relerr(col(m.Q.modvQ, 7, norm), [0.1849772296, 0.08788743467, 0.04983844359, 0.01936104518]) < 2e-3

            # Hit counts of Qc and Q (MuRAT 4.2; zero before): data with nonzero
            # sensitivity in a cell; for Qc every crossed cell has at least one
            for k in 1:4
                @test (m.Qc.modvQc[:, 5, k] .> 0) == m.Qc.raysQc[:, k]
                @test all(m.Q.modvQ[.!m.Q.raysQ[:, k], 5, k] .== 0)
                @test 0 < count(>(0), m.Q.modvQ[:, 5, k]) <= count(m.Q.raysQ[:, k])
            end
            @test col(m.Qc.modvQc, 5, sum) == MSH_HITC_QC
            @test col(m.Q.modvQ, 5, sum) == MSH_HITC_Q

            # Qc ray-length limits (m, MuRAT 4.2): data outside them are left out of Qc
            mr = deepcopy(m)
            L = median(mr.rays.totalLengthRay)
            mr.input.maxRayLengthQc = L
            Base.CoreLogging.with_logger(Base.CoreLogging.NullLogger()) do
                redirect_stdout(() -> murat_selection(mr), devnull)
            end
            # (no subset test: declustering, after the cut, may then keep other data)
            @test sum(mr.Qc.retainQc) < sum(m.Qc.retainQc)
            @test all(mr.rays.totalLengthRay[vec(any(mr.Qc.retainQc; dims = 2))] .<= L)
            # Empty output folders are removed at the end of the run
            @test !isdir(joinpath("MSH", "Spike", "Qc")) || !isempty(readdir(joinpath("MSH", "Spike", "Qc")))

            # Output files; the saved inverse run loads back
            @test isfile(joinpath("MSH", "TXT", "Qc_3_Hz.txt"))
            # L-curves of the synthetic tests are kept apart (MuRAT 4.1)
            @test isfile(joinpath("MSH", "Tests", "LCurve", "L-curve_Q_Checkerboard_3_Hz.txt"))
            @test length(m.Qc.lcurves) == 24 && haskey(m.Qc.lcurves, "Qc_Spike_18_Hz")
            @test isfile(joinpath("MSH", "Results", "MuRAT_3_Hz.vts"))
            @test !isfile(joinpath("MSH", "Results", "MuRAT_3_Hz_interp.vts"))
            # paraviewInterpolation = true: interpolated copies on a grid 5 times finer
            m.input.paraviewInterpolation = true
            vts = murat_paraview(m)
            @test length(vts) == 8 && all(isfile, vts)
            @test isfile(joinpath("MSH", "Results", "MuRAT_3_Hz_interp.vts"))
            m.input.paraviewInterpolation = false
            @test isfile(joinpath("MSH", "temp", "Murat_inverse.jld2"))
            @test murat_load(joinpath("MSH", "temp", "Murat_inverse.jld2")).Qc.modvQc == m.Qc.modvQc

            # Damping sweep (MuRAT 4.1): the run with the default damping 0.1 gives the
            # same models; damping 1 shrinks the Q model; m is not modified
            mq = copy(m.Q.modvQ)
            silent(f) = Base.CoreLogging.with_logger(f, Base.CoreLogging.NullLogger())
            sw = deepcopy(input)
            sw.dampingSweepValues = m.input.dampingSweepValues = [0.1, 1]
            ml, runs = silent(() -> redirect_stdout(() -> murat_damping_runs(m, "sweep"; plots = false), devnull))
            m.input.dampingSweepValues = nothing
            @test [r.label for r in runs] == ["sweep_damp_0p1", "sweep_damp_1"]
            @test ml.input.label == "sweep_damp_1" && ml.Q.dampingValueQ == ml.Qc.dampingValueQc == fill(1.0, 4)
            @test m.input.label == "MSH" && m.Q.modvQ == mq
            m01 = murat_load(runs[1].cacheFile)
            @test m01.Qc.modvQc == m.Qc.modvQc && m01.Q.modvQ == m.Q.modvQ
            @test norm(ml.Q.modvQ[:, 4, :]) < norm(m.Q.modvQ[:, 4, :])
            @test isfile(joinpath("sweep_damp_1", "TXT", "Q_3_Hz.txt"))
            @test isfile(joinpath("sweep_damp_1", "Tests", "DataHeaders.txt"))
            # Before the data stage: existing run folders are archived, label = first run
            sw.label = "sweep"
            redirect_stdout(() -> murat_damping_runs(sw), devnull)
            @test sw.label == "sweep_damp_0p1" && isdir("sweep_damp_1_old") && !isdir("sweep_damp_1")
            sw.dampingSweepValues = [0.1, 0.1]
            @test_throws ErrorException murat_damping_runs(sw)
            sw.dampingSweepValues = [-0.1]
            @test_throws ErrorException murat_damping_runs(sw)

            # A new run keeps the earlier output folders (MSH_old1, MSH_old2, ...)
            for old in ("MSH_old1", "MSH_old2")
                @test_logs (:info, "Folder \"MSH\" found: moved to \"$old\"") warnings... murat_checks(input)
            end
            @test isfile(joinpath("MSH_old1", "temp", "Murat_inverse.jld2"))
            @test isdir("MSH_old2") && isdir("MSH")

            # QcMinRayLength is deprecated: a nonzero value gives a warning
            label0 = input.label
            input.QcMinRayLength, input.label = 10, "depr"
            @test_logs (:warn, r"QcMinRayLength is deprecated") match_mode = :any murat_checks(input)
            input.QcMinRayLength, input.label = 0, label0
            rm("depr"; recursive = true)

            # Ray matrices are stored sparse
            @test m.PD.inversionMatrixPeakDelay isa MuRAT.SparseMatrixCSC
            @test m.Q.inversionMatrixQ isa MuRAT.SparseMatrixCSC

            # murat_selection (run by murat_data) averages the components: with 2 or 3
            # components it cannot run again on its own output. Here the 448 traces are
            # read as 224 two-component recordings, on a copy of m
            mc = Murat(deepcopy(m.input), (MuRAT.MuratSection(copy(getfield(getfield(m, f), :d)))
                                           for f in (:grid, :rays, :PD, :Qc, :Q))...)
            mc.input.components, mc.input.declustering = 2, nothing
            redirect_stdout(() -> murat_selection(mc), devnull)
            @test size(mc.PD.peakDelay, 1) == 224
            @test_throws "already" redirect_stdout(() -> murat_selection(mc), devnull)

            # A trace that fails in the data stage (here: P pick after the end of the
            # trace) is skipped with a warning; the other traces are not affected
            files = m.grid.listSac
            mkdir("sac_fail")
            for f in files
                cp(f, joinpath("sac_fail", basename(f)))
            end
            bad = joinpath("sac_fail", basename(files[2]))
            bytes = read(bad)
            swap = !(1 <= reinterpret(Int32, bytes[305:308])[1] <= 20)     # nvhdr, as read_sac
            a = reinterpret(UInt8, [swap ? bswap(1.0f6) : 1.0f6])
            bytes[33:36] .= a                                              # header a (P pick)
            write(bad, bytes)
            input.dataDirectory, input.label = "sac_fail", "fail"
            mf = @test_logs warnings... murat_checks(input)
            @test_logs (:warn, r"Skipping .*Picking is after the end") redirect_stdout(() -> murat_data(mf), devnull)
            @test all(isnan, mf.Qc.inverseQc[2, :]) && all(isnan, mf.PD.peakDelay[2, :])
            @test iszero(mf.PD.inversionMatrixPeakDelay[2, :]) && iszero(mf.Qc.inversionMatrixQc[2, :, :])
            @test mf.PD.inversionMatrixPeakDelay[3:end, :] == m.PD.inversionMatrixPeakDelay[3:end, :]
            @test isequal(mf.Qc.inverseQc[3:end, :], m.Qc.inverseQc[3:end, :])
        end
    end
end
