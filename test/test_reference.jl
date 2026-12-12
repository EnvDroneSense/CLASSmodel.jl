using TOML

# Every element within rtol, or within atol; equal NaN patterns.
function elementwise_close(a, b; rtol, atol)
    return all(zip(a, b)) do (x, y)
        isnan(x) || isnan(y) ? isnan(x) && isnan(y) :
        abs(x - y) <= max(rtol * max(abs(x), abs(y)), atol)
    end
end

@testset "modelpy reference" begin
    ref = TOML.parsefile(joinpath(@__DIR__, "reference", "modelpy.toml"))
    rows = pop!(ref, "rows")
    value(v) = v isa String ? Symbol(v) : v
    @testset "$name" for (name, case) in ref
        out = run_model(ModelInput(;
            (Symbol(k) => value(v) for (k, v) in case["input"])...))
        @testset "$column" for (column, y) in case["output"]
            # L: the Newton iteration stops at |dL| < 1 mm, so round-off can change the last step.
            # The atol is for values that pass through zero.
            rtol, atol_frac = column == "L" ? (1e-10, 0.0) : (1e-12, 1e-13)
            atol = atol_frac * maximum(abs, filter(!isnan, y); init = 0.0)
            @test elementwise_close(out[Symbol(column)][rows], y; rtol, atol)
        end
    end
end

# Numbers of the C++ CLASS model, built with `pow` for `powf` and the night photolysis rate
# of the free troposphere set to zero.
@testset "chemistry reference" begin
    @testset "reaction table" begin
        term(n, c) = c == 1 ? "$n" : "$(isinteger(c) ? Int(c) : c) $n"
        side(s) = join((term(n, c) for (n, c) in s), " + ")
        table = [
            "r01 photolysis: O3 -> O1D + O2",
            "r02 arrhenius: O1D + H2O -> 2 OH",
            "r03 arrhenius: O1D + N2 -> O3",
            "r04 arrhenius: O1D + O2 -> O3",
            "r05 photolysis: NO2 -> NO + O3",
            "r06 photolysis: CH2O -> HO2",
            "r07 constant: OH + CO -> HO2",
            "r08 arrhenius: OH + CH4 -> CH3O2",
            "r09 constant: OH + ISO -> RO2",
            "r10 constant: OH + MVK -> HO2 + CH2O",
            "r11 arrhenius: OH + HO2 -> H2O + O2",
            "r12 arrhenius: OH + H2O2 -> H2O + HO2",
            "r13 arrhenius: HO2 + NO -> OH + NO2",
            "r14 arrhenius: CH3O2 + NO -> HO2 + NO2 + CH2O",
            "r15 constant: RO2 + NO -> HO2 + NO2 + MVK + CH2O",
            "r16 arrhenius: OH + CH2O -> HO2 + CO",
            "r17 ho2: 2 HO2 -> H2O2",
            "r18 arrhenius: CH3O2 + HO2 -> Product",
            "r19 constant: RO2 + HO2 -> 0 OH + Product",
            "r20 arrhenius: OH + NO2 -> HNO3",
            "r21 arrhenius: NO + O3 -> NO2",
            "r22 arrhenius: NO + NO3 -> 2 NO2",
            "r23 arrhenius: NO2 + O3 -> NO3 + O2",
            "r24 falloff: NO2 + NO3 -> N2O5",
            "r25 decomposition: N2O5 -> NO3 + NO2",
            "r26 arrhenius: N2O5 + H2O -> 2 HNO3",
            "r27 power: N2O5 + 2 H2O -> 2 HNO3 + H2O",
            "r28 arrhenius: OH + O3 -> HO2 + O2"
        ]
        @test ["$(rx.name) $(rx.form): $(side(rx.inputs)) -> $(side(rx.outputs))"
               for rx in CLASSmodel.REACTIONS] == table
        nitrogen = Dict(:N2 => 2, :NO => 1, :NO2 => 1, :NO3 => 1, :N2O5 => 2, :HNO3 => 1)
        natoms(s) = sum(c * get(nitrogen, n, 0) for (n, c) in s)
        # r03 returns the fixed N2, which is not in its outputs
        @test all(natoms(rx.outputs) == natoms(rx.inputs)
        for rx in CLASSmodel.REACTIONS if rx.name != :r03)
    end

    @testset "rate constants" begin
        scheme = CLASSmodel.ChemistryScheme{Float64}(
            collect(CLASSmodel.SPECIES), CLASSmodel.REACTIONS)
        # p [Pa], T [K], q [kg kg-1], cos(zenith), cloud factor
        K = CLASSmodel.rate_constants!(zeros(28), scheme, 95000.0, 285.0, 0.008, 0.5, 1.0)
        reference = [
            8.509789286150011e-6, 4.858470945614884, 0.7637346239423501, 0.9665108727121512,
            0.006111089649015728, 4.557131254465172e-5, 0.005795525619437094,
            0.00011674308418028358, 2.4148023414321225, 0.5795525619437094,
            2.7866530301592762, 0.03994524969048885, 0.20319345011578052,
            0.19372769260822786, 0.24148023414321224, 0.20593222586828733,
            0.15467154115983386, 0.13757694473128784, 0.3622203512148184,
            0.27864761509258695, 0.0003751823608865799, 0.6394057316726652,
            5.822695969500214e-7, 0.015620709207300496, 0.00432629680451231,
            6.0370058535803054e-12, 1.0496286626734909e-18, 0.001516773175719568]
        @test elementwise_close(K, reference; rtol = 1e-12, atol = 0)
    end

    # the default 12 h run with chemistry; species at rows 361 and 720 [ppb]
    @testset "run, constant state and photolysis: $constant" for (constant, reference) in (
        true => (
            O3 = [45.77001324100508, 52.52370507113797],
            NO = [0.10456321864956683, 3.502479087399356e-18],
            NO2 = [0.42278249935426093, 0.3134945119949613],
            OH = [5.107861073133139e-5, 4.059772230863655e-23],
            HO2 = [0.024302872395006024, 0.0008111501141564504],
            CH2O = [4.373838492680852, 4.113896598878],
            HNO3 = [0.4699112221329957, 0.6510141687179793],
            N2O5 = [6.951797139787848e-5, 0.004947418159966142],
            CO = [98.68012979160883, 97.9229952233883]),
        false => (
            O3 = [42.81545742425254, 48.253920131865485],
            NO = [0.17240941247655586, 5.497570104322991e-23],
            NO2 = [0.6391486351474789, 0.4507976380903608],
            OH = [6.374808615234441e-5, 2.2775312722333854e-28],
            HO2 = [0.022972508897717164, 0.00038999106648034604],
            CH2O = [4.7760868378991335, 4.951662476173969],
            HNO3 = [0.1832515109216561, 0.45239544739587834],
            N2O5 = [0.00014905617273122936, 0.02168566603432164],
            CO = [99.74121956059567, 99.17758774969826]))
        out = run_model(ModelInput(;
            sw_chem = true, sw_chem_constant = constant, sw_photo_constant = constant))
        for (name, y) in pairs(reference)
            @test elementwise_close(out[name][[361, 720]], y; rtol = 1e-9, atol = 1e-12)
        end
    end
end
