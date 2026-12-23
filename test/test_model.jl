using CLASSmodel: esat, desat, init_model, step!

@testset "model" begin
    @testset "saturation" begin
        @test esat(293.15)≈2339 rtol=0.01     # textbook value at 20 C
        @test desat(285.0)≈(esat(285.0 + 1e-4) - esat(285.0 - 1e-4)) / 2e-4 rtol=1e-8
    end

    @testset "variable_info" begin
        @test_throws ArgumentError variable_info(:nonsense)
        @test variable_info(:X; species = [:X]).unit == "ppb"
    end

    @testset "mixed_layer_profile" begin
        x = ModelInput(; runtime = 3600, gammatheta = 0.005, gammaq = -2e-6, dq = -0.002)
        out = run_model(x)
        p = mixed_layer_profile(x, out, 1; ztop = 1000)
        @test p.z == [0, 200, 200, 1000]
        @test p.theta ≈ [288, 288, 289, 289 + 0.005 * 800]
        @test p.q ≈ [0.008, 0.008, 0.006, 0.006 - 2e-6 * 800]

        i = length(out.h)                                    # a later row uses that row's state
        p = mixed_layer_profile(x, out, i)
        @test p.theta[3] - p.theta[2] ≈ out.dtheta[i] && p.z[2] == out.h[i]
        @test_throws ArgumentError mixed_layer_profile(x, out, 1; ztop = 100)

        # a corner at each height where a lapse rate changes
        y = ModelInput(; gammatheta = Segments([500], [0.01, 0]))
        p = mixed_layer_profile(y, run_model(y), 1; ztop = 1000)
        @test p.z == [0, 200, 200, 500, 1000] && p.theta ≈ [288, 288, 289, 292, 292]
    end

    @testset "progress callback" begin
        x = ModelInput(; runtime = 3600, dt = 60)
        full = run_model(x)
        calls = Int[]
        out = run_model(x; progress_every = 7,
            progress = (i, n, o) -> (push!(calls, i); i < 10))
        @test calls == [7, 14] && isequal(out, map(v -> v[1:14], full))
        @test_throws ArgumentError run_model(x; progress_every = 0)
        calls = Int[]
        run_model(x; progress_every = 25, progress = (i, n, o) -> push!(calls, i))
        @test calls == [25, 50, 60]
    end

    @testset "run loop" begin
        x = ModelInput(; runtime = 1000, dt = 60, tstart = 6, wCO2 = 0.2, sw_ml = false)
        s = init_model(x)
        @test s.t == 0
        @test s.mixed_layer.wCO2 ≈ 0.2 * 28.9 / (1.2 * 44)

        out = run_model(x)
        @test length(out.t) == 16                                  # floor(1000 / 60)
        @test length(run_model(ModelInput(; runtime = 0.3, dt = 0.1)).t) == 3
        @test out.t ≈ 6 .+ (0:15) .* 60 / 3600
        @test all(==(x.h), out.h) && all(==(x.u), out.u)           # mixed layer off: no change
        @test out.wCO2 ≈ fill(0.2, 16)                             # unit conversion round trip
        @test all(isnan, out.Swin)                                 # not computed
        @test all(==(x.z0m), out.z0m) && all(==(x.z0h), out.z0h) && all(==(0), out.wCO2M)
        @test run_model(ModelInput{Float32}()) isa ModelOutput{Float32}

        # stepping by hand gives the run's state: the row of step n holds the state before it
        y = ModelInput(; runtime = 600)
        s = init_model(y)
        for _ in 1:3
            step!(s)
        end
        @test s.t == 3 && s.mixed_layer.h ≈ run_model(y).h[4]
    end

    @testset "unstable runs end in a DomainError" begin
        # surface friction of a thin layer: Cm * ueff * dt / h above 2, the wind grows
        x = ModelInput(;
            runtime = 14400, dt = 120, h = 74, u = -20, v = -17, z0m = 2, z0h = 2,
            sw_sl = true, sw_wind = true, sw_rad = true)
        @test_throws "wind is not finite" run_model(x)
        # a shear entrainment that blows up lifts h past the top of the atmosphere
        x = ModelInput(;
            runtime = 4500, dt = 60, h = 116, u = 18.7, v = 18.8, z0m = 2, z0h = 2,
            dtheta = 1.2, sw_sl = true, sw_ls = true, sw_wind = true, sw_shearwe = true,
            sw_rad = true)
        @test_throws "top of the atmosphere" run_model(x)
        # a cooling that takes more than the heat of the layer in one step
        @test_throws "not above 0 K" run_model(ModelInput(; wtheta = -1000))
    end

    @testset "step! does not allocate" begin
        # a flux shape, Segments, wind and clouds: the abstract field type must not box the call
        x = ModelInput(; runtime = 3600, sw_sl = true, sw_rad = true, sw_wind = true,
            sw_cu = true, wtheta = Sine(0.1), wq = Block(1e-5), wCO2 = Deposition(0.001),
            gammatheta = Segments([1000.0], [0.006, 0.003]))
        s = CLASSmodel.init_model(x)
        CLASSmodel.step!(s)
        @test (@allocated CLASSmodel.step!(s)) == 0
    end

    @testset "every output is written" begin
        # a column the run loop forgets to write would stay at zero
        out = run_model(ModelInput(;
            runtime = 3600, sw_rad = true, sw_sl = true, sw_ls = true,
            sw_cu = true, sw_chem = true, sw_wind = true, ls_type = :ags, Wl = 1e-4,
            dC = map(_ -> 1.0, 1:22), wC = map(_ -> 1.0, 1:22)))
        for name in keys(out)
            name in (:wqM, :wCO2M, :M, :ac, :cc) && continue    # zero without clouds
            @test any(!=(0), out[name])
        end
    end
end
