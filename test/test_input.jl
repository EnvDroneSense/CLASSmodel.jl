@testset "input" begin
    @testset "element type" begin
        y = ModelInput{Float32}(; h = 300)
        @test y isa ModelInput{Float32} && y.h === 300.0f0
        # every built-in shape takes the number type of the input
        for f in (Sine(1), Cosine(1), Block(1), Interpolated([1, 2]), Sun(1), Deposition(1))
            S = Base.typename(typeof(f)).wrapper
            @test f isa S{Float64}
            @test ModelInput{Float32}(; wCO2 = f).wCO2 isa S{Float32}
        end
        @test ModelInput{Float32}(; gammatheta = Segments([1.0], [0.0, 1.0])).gammatheta isa
              Segments{Float32}
        @test AGsParameters(:c3) isa AGsParameters{Float64}
        @test AGsParameters{Float32}(:c4; gmin = 1e-3).gmin === 1.0f-3
        @test_throws ArgumentError AGsParameters(:c5)
    end

    @testset "input_info" begin
        x = ModelInput()
        @test keys(CLASSmodel.INPUT_INFO) == fieldnames(ModelInput)   # every field, no extra
        for name in fieldnames(ModelInput)
            info, v = input_info(name), getfield(x, name)
            @test keys(info) == (:title, :unit, :symbol, :min, :max, :options)
            if v isa Vector{<:Union{Real, FluxShape}}    # one value for each species
                @test all(e -> info.min <= e <= info.max, v)
            elseif v isa Symbol
                @test v in info.options
            elseif v isa Vector    # species and reactions: no range
                @test info.min === info.options === nothing
            elseif v isa Bool
                @test info.min === nothing && info.max === nothing
            else
                @test info.min <= v <= info.max
            end
        end
        for preset in [map(soil_preset, keys(CLASSmodel.SOILS))...,
            map(surface_preset, keys(CLASSmodel.SURFACES))...]
            @test all(input_info(k).min <= v <= input_info(k).max
            for (k, v) in pairs(preset) if v isa Real)
        end
        @test_throws ArgumentError input_info(:nonsense)
    end

    @testset "presets" begin
        defaults = ModelInput()
        @test all(getfield(defaults, k) == v for (k, v) in pairs(soil_preset(:sandy_loam)))
        @test all(getfield(defaults, k) == v
        for (k, v) in pairs(surface_preset(:short_grass)))
        @test ModelInput(; surface_preset(:maize)...).c3c4 == :c4
        @test_throws ArgumentError soil_preset(:rock)
        # the values of landsoil.cpp, here the ones that fix the water retention and the stomata
        @test [(p.wsat, p.b) for p in map(soil_preset, (:sandy_loam, :sand, :clay))] ==
              [(0.472, 4.9), (0.403, 4.05), (0.614, 11.4)]
        @test [(p.LAI, p.rsmin, p.gD)
               for p in map(surface_preset, (:short_grass, :maize, :broadleaf_trees))] ==
              [(2.0, 110.0, 0.0), (3.0, 180.0, 0.0), (5.0, 200.0, 0.03)]
        # trees have no 2 m values: their roughness reaches that height
        out = run_model(ModelInput(;
            surface_preset(:broadleaf_trees)..., sw_sl = true, runtime = 600))
        @test all(isnan, out.T2m) && all(isnan, out.u2m) && all(isfinite, out.ustar)
    end

    @testset "validation" begin
        invalid = (
            (; dt = 0), (; runtime = 30, dt = 60), (; h = -1),
            (; cc = 1.5), (; cveg = -0.1), (; c_beta = 2),
            (; ls_type = :other), (; c3c4 = :c5),
            (; sw_ls = true, LAI = 0), (; sw_ls = true, wfc = 0.1, wwilt = 0.2),
            (; sw_ls = true, ls_type = :ags),   # A-Gs needs radiation
            (; dtheta = 0), (; sw_ml = false, sw_cu = true, dtheta = 0),   # division by dtheta
            (; sw_ls = true, w2 = 0.472), (; sw_cu = true, dz_h = 0),
            (; theta = NaN), (; wtheta = Sine(NaN)),
            (; dtheta = 0, beta = 0, dq = 0, gammatheta = 0),   # no inversion needs a lapse rate
            (; sw_chem = true,
                reactions = [Reaction(
                    :x, :nonsense, [:O3 => 1], [:Product => 1.0], ntuple(_ -> 1.0, 7))]),
            (; C = map(_ -> -1.0, 1:22)), (; wC = map(_ -> NaN, 1:22)),
            (; tod_ref = 25), (; P_ref = 0), (; qcbl_ref = -0.1),
            (; theta = -5), (; q = -1), (; beta = -1), (; ustar = -1), (; alpha = 2),
            (; lat = 500), (; sw_sl = true, z0m = 50), (; sw_curad = true),
            (; sw_ls = true, CGsat = -1), (; sw_ls = true, wg = 2),
            (; sw_ls = true, rsmin = -10), (; sw_ls = true, Wl = -1),
            (; sw_ls = true, ls_type = :ags, sw_rad = true, wCO2 = 0.1),
            (; wtheta = Deposition(0.01)),
            (; species = [CLASSmodel.SPECIES[1:21]..., :Inert]),
            (; species = [CLASSmodel.SPECIES[1:21]..., :h]),
            (; sw_chem = true, reactions = CLASSmodel.REACTIONS[[1, 1]]),
            map(
                ((c, k),) -> (; sw_chem = true,
                    reactions = [Reaction(
                        :x, :power, [:O3 => c], [:Product => 1.0], k)]),
                ((0, ntuple(_ -> 1.0, 7)), (1, (NaN, 1, 1, 1, 1, 1, 1)),
                    (1, (-1, 1, 1, 1, 1, 1, 1)), (1, (1, 0, 1, 1, 1, 1, 1))))...
        )
        for kw in invalid
            @test_throws ArgumentError ModelInput(; kw...)
        end
        @test ModelInput(; sw_ls = true, ls_type = :ags, sw_rad = true) isa ModelInput
        @test ModelInput(; LAI = 0) isa ModelInput   # land surface checks need sw_ls
        @test ModelInput(; dtheta = 0, sw_ml = false) isa ModelInput
        @test ModelInput(; Wmax = 0, dz_h = 0) isa ModelInput
        for shape in (() -> Sine(1; period = 0), () -> Block(1; period = -120),
            () -> Interpolated(Float64[]), () -> Interpolated([1.0]; interval = 0),
            () -> Deposition(-0.01))
            @test_throws ArgumentError shape()
        end
    end

    @testset "own copies and equality" begin
        values, z = [0.1, 0.2], [500.0]
        make() = ModelInput(;
            wtheta = Interpolated(values), gammatheta = Segments(z, [0.006, 0.003]))
        x = make()
        @test x == make() && hash(x) == hash(make()) && x != ModelInput()
        values[1], z[1] = 1, 1
        @test x.wtheta.values[1] == 0.1 && x.gammatheta.z[1] == 500
        # a change of one input leaves the defaults alone
        pop!(x.reactions[1].outputs)
        pop!(x.reactions)
        pop!(x.species)
        @test ModelInput().reactions == CLASSmodel.REACTIONS != x.reactions
        @test length(CLASSmodel.REACTIONS[1].outputs) == 2
        @test length(ModelInput().species) == 22
        @test_throws ArgumentError CLASSmodel.init_model(x)   # checked again
    end
end
