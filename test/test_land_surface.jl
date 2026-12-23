@testset "land surface" begin
    x = (; runtime = 3600, sw_rad = true, sw_sl = true, sw_ls = true)
    out = run_model(ModelInput(; x...))

    # the skin temperature closes the energy balance
    @test out.Q≈out.H + out.LE + out.G rtol=1e-9
    @test out.LE ≈ out.LEveg + out.LEsoil + out.LEliq
    @test all(==(0), out.LEliq)                      # dry canopy: no open-water evaporation
    # the fluxes are the ones the mixed layer sees
    @test out.wtheta ≈ out.H ./ (1.2 * 1005)
    @test out.wq ≈ out.LE ./ (1.2 * 2.5e6)
    # other constants reach the fluxes and the lifting condensation level
    c = PhysicalConstants(; Lv = 2.4e6, cp = 1100, rho = 1.0, g = 9.0)
    out = run_model(ModelInput(; x...); constants = c)
    @test out.Q≈out.H + out.LE + out.G rtol=1e-9
    @test out.wtheta ≈ out.H ./ (c.rho * c.cp) && out.wq ≈ out.LE ./ (c.rho * c.Lv)
    T_lcl = out.theta[1] - c.g / c.cp * out.lcl[1]
    @test out.q[1] / CLASSmodel.qsat(T_lcl, 101300 - c.rho * c.g * out.lcl[1])≈1 atol=2e-4

    # more leaves give a lower surface resistance; a soil at wilting point blocks transpiration
    rs(; kw...) = run_model(ModelInput(; x..., runtime = 600, kw...)).rs[1]
    @test rs(LAI = 4) < rs(LAI = 2)
    @test rs(w2 = 0.1) > 1e6
    # the vapor pressure deficit raises rs by exp(gD * deficit / 100 Pa)
    ml = CLASSmodel.init_model(ModelInput(; x...)).mixed_layer
    @test rs(gD = 0.03) / rs(gD = 0)≈exp(0.03 * (ml.esat - ml.e) / 100) rtol=1e-6

    # sw_sea: open water at the fixed Ts, without the soil and its input checks
    out = run_model(ModelInput(; x..., sw_sea = true, w2 = 0.6))   # w2 > wsat
    @test all(==(0), out.rs) && all(==(0), out.LEsoil) && all(==(0), out.LEveg)
    @test out.LE == out.LEliq == out.LEpot && all(isnan, out.G) && all(isnan, out.LEref)
    @test out.H[1] > 0 && out.LE[1] > 0
    @test_throws ArgumentError ModelInput(; x..., w2 = 0.6)
end

@testset "land surface limits" begin
    land = (; sw_ls = true, sw_sl = true, sw_rad = true, runtime = 600)
    # no wind: the effective wind has a floor, so ra and the fluxes stay finite
    for sl in (false, true)
        out = run_model(ModelInput(; land..., sw_sl = sl, u = 0, v = 0))
        @test all(isfinite, out.ra) && all(isfinite, out.H) && all(isfinite, out.LE)
    end
    # outside 273-323 K the stomata close: rs is positive
    @test all(>(0), run_model(ModelInput(; land..., theta = 272, q = 0.003)).rs)
    # humid air over a cold surface (dew): A-Gs gives a positive rs, also in the initial state
    dew = ModelInput(; land..., ls_type = :ags, theta = 295, q = 0.016, Ts = 278)
    @test CLASSmodel.init_model(dew).land_surface.rs > 0
end
