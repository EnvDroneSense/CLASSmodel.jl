using CLASSmodel: E1

@testset "A-Gs" begin
    # exponential integral at known values
    @test E1(1.0) ≈ 0.21938393439552029
    @test E1(0.1) ≈ 1.8229239584193906
    # series and continued fraction agree, also for large arguments and for Float32
    @test E1(5.0)≈1.1482955912753257e-3 rtol=1e-14
    @test E1(40.0)≈1.036773261451657e-19 rtol=1e-14
    @test E1(3.0f0) isa Float32
    @test E1(3.0f0)≈E1(3.0) rtol=1e-6

    ags(; kw...) = run_model(ModelInput(;
        runtime = 600, sw_rad = true, sw_sl = true, sw_ls = true, ls_type = :ags, kw...))

    # a negative CO2 below -2 times the compensation point has no canopy integral
    @test_throws DomainError ags(CO2 = -1000)

    # by day the canopy takes up CO2 and the soil releases it, for both plant types
    out, c4 = ags(), ags(c3c4 = :c4)
    @test all(out.wCO2A .< 0) && all(out.wCO2R .> 0)
    @test out.wCO2 ≈ out.wCO2A + out.wCO2R
    @test all(c4.wCO2A .< 0) && c4.wCO2A != out.wCO2A

    # the plant keyword replaces the preset of c3c4, but not its plant type
    inp = ModelInput(;
        runtime = 600, sw_rad = true, sw_sl = true, sw_ls = true, ls_type = :ags)
    @test run_model(inp; plant = AGsParameters(:c3)).wCO2A == out.wCO2A
    @test run_model(inp; plant = AGsParameters(:c3; gmin = 1e-3)).wCO2A != out.wCO2A
    @test_throws ArgumentError run_model(inp; plant = AGsParameters(:c4))

    # a vapor pressure deficit above f0/ad has no valid ci
    @test_throws r"f0/ad" ags(
        c3c4 = :c4, q = 0.002, theta = 310, Ts = 310, Tsoil = 310, T2 = 310)

    # drier soil, stronger water stress, higher surface resistance; the stronger the
    # curvature of the stress, the lower the resistance
    rs(; kw...) = ags(; kw...).rs[1]
    @test rs(w2 = 0.2) > rs(w2 = 0.3)
    @test rs(w2 = 0.2, c_beta = 0) > rs(w2 = 0.2, c_beta = 0.5) > rs(w2 = 0.2, c_beta = 1)
end
