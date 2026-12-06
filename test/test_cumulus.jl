@testset "cumulus" begin
    moist = ModelInput(; runtime = 6 * 3600, sw_rad = true, sw_sl = true,
        sw_ls = true, sw_cu = true, q = 0.01, dq = -0.002, wq = 1e-4)
    out = run_model(moist)

    # clouds form in the moist run
    @test maximum(out.ac) > 0 && maximum(out.M) > 0
    @test all(out.M .>= 0) && all(out.wqM .>= 0)
    @test all(out.dz_h .>= 50)

    # a dry mixed layer stays below saturation at its top: no clouds
    dry = run_model(ModelInput(; runtime = 3600, sw_rad = true, sw_sl = true, sw_ls = true,
        sw_cu = true, q = 0.002, dq = -0.001, wq = 0))
    @test all(==(0), dry.ac) && all(==(0), dry.M)

    # the cloud mass flux slows the growth of the mixed layer
    off = run_model(ModelInput(;
        runtime = 6 * 3600, sw_rad = true, sw_sl = true, sw_ls = true,
        sw_cu = false, q = 0.01, dq = -0.002, wq = 1e-4))
    @test out.h[end] < off.h[end]

    # clouds carry CO2 out of the layer only when the jump at its top is negative
    out = run_model(ModelInput(; runtime = 6 * 3600, sw_cu = true))
    @test any(>(0), out.ac) && any(>(0), out.wCO2M) && all(>=(0), out.wCO2M)
    out = run_model(ModelInput(; runtime = 6 * 3600, sw_cu = true, dCO2 = 10))
    @test any(>(0), out.ac) && all(==(0), out.wCO2M)

    # sw_curad: the radiation uses the cloud cover 2 ac of the step before
    x = (;
        runtime = 6 * 3600, sw_rad = true, sw_cu = true, cc = 0.1, q = 0.010, dq = -0.002)
    off = run_model(ModelInput(; x...))
    on = run_model(ModelInput(; x..., sw_curad = true))
    @test all(==(0.1), off.cc)
    @test on.cc == min.(2 .* on.ac, 1)
    @test any(>(0), on.ac)
    # the transmission uses the cover of the previous row: 1 - 0.4 cc
    i = 2:length(on.cc)
    @test on.Swin[i] ./ off.Swin[i] ≈ (1 .- 0.4 .* on.cc[i .- 1]) ./ (1 - 0.4 * 0.1)
    # 2 ac above 1 counts as full cover: at most half of the photolysis is lost
    chem = run_model(ModelInput(; x..., sw_curad = true, sw_chem = true))
    clear = run_model(ModelInput(; x..., cc = 0, sw_chem = true))
    @test maximum(chem.cc) == 1 && all(chem.k_r05 .>= 0.499 .* clear.k_r05)
end

@testset "cumulus limits" begin
    # the cloud flux has no variance below zero: no NaN when the jump or the flux changes sign
    out = run_model(ModelInput(; runtime = 43200, sw_cu = true, gammaq = 5e-6, wq = 0))
    @test all(isfinite, out.h) && all(isfinite, out.wqM)
    # a saturated top: the cloud mass flux empties the layer, which is an error
    @test_throws DomainError run_model(ModelInput(;
        runtime = 43200, sw_cu = true, q = 0.012))
end
