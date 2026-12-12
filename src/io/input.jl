# Model input, physical constants and A-Gs plant parameters.

"""
    CLASSmodel.SPECIES

The 22 default chemical species, the default of the `ModelInput` field `species`. The vectors
`C`, `dC`, `gammaC`, `advC` and `wC` and the species columns of the output follow this order.
"""
const SPECIES = (:Inert, :O3, :O1D, :NO, :NO2, :CH4, :CH2O, :CH3O2, :MVK, :ISO, :RO2, :OH,
    :HO2, :CO, :H2O, :Product, :O2, :N2, :HNO3, :H2O2, :NO3, :N2O5)
const NSPECIES = length(SPECIES)
# default mixing ratios [ppb] and surface fluxes [ppb m s-1]
const SPECIES_ZERO = zeros(NSPECIES)
const SPECIES_C0 = float.([
    0, 30, 0, 0.4, 0.6, 1724, 0, 0, 0, 0, 0, 0, 0, 100, 0, 0, 0.2e9, 0.8e9,
    0, 0, 0, 0])
const SPECIES_WC0 = float.([
    1, 0, 0, 0, 0, 0, 0, 0, 0, 0.5, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0])

"""
    PhysicalConstants{T}(; kwargs...)

Physical constants of the model. Give a keyword to replace a default.

| Field | Default | Unit | Meaning |
|:------|:--------|:-----|:--------|
| `Lv` | 2.5e6 | J kg-1 | heat of vaporization |
| `cp` | 1005 | J kg-1 K-1 | specific heat of dry air |
| `rho` | 1.2 | kg m-3 | density of air |
| `k` | 0.4 | - | Von Karman constant |
| `g` | 9.81 | m s-2 | gravity acceleration |
| `Rd` | 287 | J kg-1 K-1 | gas constant for dry air |
| `bolz` | 5.67e-8 | W m-2 K-4 | Stefan-Boltzmann constant |
| `rhow` | 1000 | kg m-3 | density of water |
| `S0` | 1368 | W m-2 | solar constant |
| `mco2` | 44 | g mol-1 | molecular weight of CO2 |
| `mair` | 28.9 | g mol-1 | molecular weight of air |
| `nuco2q` | 1.6 | - | ratio of the molecular viscosity of water to that of CO2 |
| `Cw` | 0.0016 | - | constant of the water stress correction of soil respiration |
| `wmax` | 0.55 | - | upper reference value of soil water |
| `wmin` | 0.005 | - | lower reference value of soil water |
| `R10` | 0.23 | mg CO2 m-2 s-1 | respiration at 10 C |
| `E0` | 53.3e3 | J mol-1 | activation energy of the soil respiration |
"""
Base.@kwdef struct PhysicalConstants{T <: Real}
    Lv::T = 2.5e6           # heat of vaporization [J kg-1]
    cp::T = 1005            # specific heat of dry air [J kg-1 K-1]
    rho::T = 1.2            # density of air [kg m-3]
    k::T = 0.4              # Von Karman constant [-]
    g::T = 9.81             # gravity acceleration [m s-2]
    Rd::T = 287             # gas constant for dry air [J kg-1 K-1]
    bolz::T = 5.67e-8       # Stefan-Boltzmann constant [W m-2 K-4]
    rhow::T = 1000          # density of water [kg m-3]
    S0::T = 1368            # solar constant [W m-2]
    mco2::T = 44            # molecular weight CO2 [g mol-1]
    mair::T = 28.9          # molecular weight air [g mol-1]
    nuco2q::T = 1.6         # ratio of molecular viscosity of water to carbon dioxide [-]
    Cw::T = 0.0016          # constant of the water stress correction of soil respiration [-]
    wmax::T = 0.55          # upper reference value of soil water [-]
    wmin::T = 0.005         # lower reference value of soil water [-]
    R10::T = 0.23           # respiration at 10 C [mg CO2 m-2 s-1]
    E0::T = 53.3e3          # activation energy [J mol-1]
end
PhysicalConstants(args...) = PhysicalConstants{Float64}(args...)

"""
    AGsParameters(plant; kwargs...)
    AGsParameters{T}(plant; kwargs...)

Parameters of the A-Gs scheme: the values of the plant type `plant` (`:c3` or `:c4`), with each
keyword in place of the value of that name, as in `AGsParameters(:c3; gmin = 1e-3)`.

| Field | `:c3` | `:c4` | Unit | Meaning |
|:------|:------|:------|:-----|:--------|
| `c3c4` | | | - | plant type of the values, must equal the input `c3c4` |
| `CO2comp298` | 68.5 | 4.3 | mg kg-1 | CO2 compensation concentration at 298 K |
| `Q10CO2` | 1.5 | 1.5 | - | Q10 of the CO2 compensation concentration |
| `gm298` | 7.0 | 17.5 | mm s-1 | mesophyll conductance at 298 K |
| `Ammax298` | 2.2 | 1.7 | mg m-2 s-1 | maximal primary productivity at 298 K |
| `Q10gm` | 2.0 | 2.0 | - | Q10 of the mesophyll conductance |
| `T1gm`, `T2gm` | 278, 301 | 286, 309 | K | lower and upper reference temperature of the mesophyll conductance |
| `Q10Am` | 2.0 | 2.0 | - | Q10 of the maximal primary productivity |
| `T1Am`, `T2Am` | 281, 311 | 286, 311 | K | lower and upper reference temperature of the maximal primary productivity |
| `f0` | 0.89 | 0.85 | - | maximum value of Cfrac |
| `ad` | 0.07 | 0.15 | kPa-1 | regression coefficient of Cfrac |
| `alpha0` | 0.017 | 0.014 | mg J-1 | initial low light conditions |
| `Kx` | 0.7 | 0.7 | - | extinction coefficient of PAR |
| `gmin` | 0.25e-3 | 0.25e-3 | m s-1 | cuticular (minimum) conductance |
"""
Base.@kwdef struct AGsParameters{T <: Real}
    c3c4::Symbol    # plant type of the values, must equal the input `c3c4`
    CO2comp298::T   # CO2 compensation concentration [mg kg-1], times rho in the model
    Q10CO2::T       # parameter of the CO2 compensation concentration [-]
    gm298::T        # mesophyll conductance at 298 K [mm s-1]
    Ammax298::T     # maximal primary productivity [mg m-2 s-1]
    Q10gm::T        # parameter of the mesophyll conductance [-]
    T1gm::T         # lower reference temperature of the mesophyll conductance [K]
    T2gm::T         # upper reference temperature of the mesophyll conductance [K]
    Q10Am::T        # parameter of the maximal primary productivity [-]
    T1Am::T         # lower reference temperature of the maximal primary productivity [K]
    T2Am::T         # upper reference temperature of the maximal primary productivity [K]
    f0::T           # maximum value of Cfrac [-]
    ad::T           # regression coefficient of Cfrac [kPa-1]
    alpha0::T       # initial low light conditions [mg J-1]
    Kx::T           # extinction coefficient of PAR [-]
    gmin::T         # cuticular (minimum) conductance [m s-1]
end

const PLANTS = (
    c3 = (
        CO2comp298 = 68.5, Q10CO2 = 1.5, gm298 = 7.0, Ammax298 = 2.2, Q10gm = 2.0, T1gm = 278,
        T2gm = 301, Q10Am = 2.0, T1Am = 281, T2Am = 311, f0 = 0.89, ad = 0.07, alpha0 = 0.017,
        Kx = 0.7, gmin = 0.25e-3),
    c4 = (
        CO2comp298 = 4.3, Q10CO2 = 1.5, gm298 = 17.5, Ammax298 = 1.7, Q10gm = 2.0, T1gm = 286,
        T2gm = 309, Q10Am = 2.0, T1Am = 286, T2Am = 311, f0 = 0.85, ad = 0.15, alpha0 = 0.014,
        Kx = 0.7, gmin = 0.25e-3)
)

AGsParameters(plant::Symbol; kwargs...) = AGsParameters{Float64}(plant; kwargs...)
function AGsParameters{T}(plant::Symbol; kwargs...) where {T}
    values = preset(PLANTS, plant, "plant type")
    return AGsParameters{T}(; c3c4 = plant, values..., kwargs...)
end

# A value that does not fit its field is an ArgumentError that names the field.
function typed_field(name, F, v)
    try
        return convert(F, v)
    catch e
        e isa Union{InexactError, MethodError} || rethrow()
        throw(ArgumentError("$name must be a $F, got $(repr(v))"))
    end
end

"""
    ModelInput{T}(; kwargs...)
    ModelInput(; kwargs...)    # T = Float64

All input of a run. The defaults describe a dry mixed layer with fixed surface
fluxes. The input is checked when it is constructed (see [`validate`](@ref)) and holds its
own copies of the vectors. Do not change them: make a new input.

| Group | Fields |
|:------|:-------|
| time | `runtime`, `dt` |
| switches | `sw_ml`, `sw_shearwe`, `sw_fixft`, `sw_wind`, `sw_sl`, `sw_rad`, `sw_ls`, `sw_sea`, `sw_cu`, `sw_curad` |
| mixed layer | `h`, `Ps`, `divU`, `fc`, `beta` |
| heat, moisture, CO2 | `theta`, `dtheta`, `gammatheta`, `advtheta`, `wtheta`, `q`, `dq`, `gammaq`, `advq`, `wq`, `CO2`, `dCO2`, `gammaCO2`, `advCO2`, `wCO2` |
| chemical species | `species`, `C`, `dC`, `gammaC`, `advC`, `wC` (one value for each of `species`) |
| chemistry | `sw_chem`, `sw_chem_constant`, `sw_photo_constant`, `reactions`, `tod_ref`, `Tcbl_ref`, `Tft_ref`, `qcbl_ref`, `qft_ref`, `P_ref` |
| wind | `u`, `du`, `gammau`, `advu`, `v`, `dv`, `gammav`, `advv` |
| surface layer | `ustar`, `z0m`, `z0h` |
| radiation | `lat`, `lon`, `doy`, `tstart`, `cc`, `Q`, `dFz` |
| land surface | `ls_type`, `c3c4`, `c_beta`, soil (`wg`, `w2`, `Tsoil`, `T2`, `a`, `b`, `p`, `CGsat`, `wsat`, `wfc`, `wwilt`, `C1sat`, `C2ref`), vegetation (`LAI`, `gD`, `rsmin`, `rssoilmin`, `alpha`, `cveg`, `Wmax`, `Wl`), `Ts`, `Lambda` |
| cumulus | `dz_h` |

Notes: `wtheta`, `wq`, `wCO2` and each entry of `wC` take a number or a [`FluxShape`](@ref). `gammatheta`,
`gammaq`, `gammaCO2`, `gammau` and `gammav` take a number or [`Segments`](@ref); `gammaC` and the `adv*`
fields take numbers only. `lon` is positive east, so the default -4.93 is west of Greenwich
(the value of modelpy). `wCO2` is in mg CO2 m-2 s-1. With `dtheta = 0`, `beta = 0`
and `dq = 0` the mixed layer grows by encroachment (not with `sw_cu`): it has no inversion and
the jump is `gammatheta * h`. Use [`soil_preset`](@ref) and [`surface_preset`](@ref) for preset
parameter sets. See the switches and chemistry pages.
"""
Base.@kwdef struct ModelInput{T <: Real}
    # time
    runtime::T = 12 * 3600      # duration of the run [s]
    dt::T = 60                  # time step [s]

    # switches
    sw_ml::Bool = true          # mixed-layer model
    sw_shearwe::Bool = false    # shear growth of the mixed layer
    sw_fixft::Bool = false      # fixed free-troposphere
    sw_wind::Bool = false       # prognostic wind
    sw_sl::Bool = false         # surface layer
    sw_rad::Bool = false        # radiation
    sw_ls::Bool = false         # land surface
    sw_sea::Bool = false        # sea instead of land in the land surface (only with sw_ls)
    sw_cu::Bool = false         # cumulus parameterization
    sw_curad::Bool = false      # cloud cover of the radiation follows the cumulus, cc = min(2 ac, 1)
    sw_chem::Bool = false       # chemical reactions of the species

    # mixed layer
    h::T = 200                  # initial ABL height [m]
    Ps::T = 101300              # surface pressure [Pa]
    divU::T = 0                 # horizontal large-scale divergence of wind [s-1]
    fc::T = 1e-4                # Coriolis parameter [s-1]
    beta::T = 0.2               # entrainment ratio for virtual heat [-]

    # heat
    theta::T = 288              # initial mixed-layer potential temperature [K]
    dtheta::T = 1               # initial temperature jump at h [K]
    gammatheta::Union{T, Segments{T}} = 0.006       # free atmosphere potential temperature lapse rate [K m-1]
    advtheta::T = 0             # advection of heat [K s-1]
    wtheta::Union{T, FluxShape} = 0.1    # surface kinematic heat flux [K m s-1]

    # moisture
    q::T = 0.008                # initial mixed-layer specific humidity [kg kg-1]
    dq::T = -0.001              # initial specific humidity jump at h [kg kg-1]
    gammaq::Union{T, Segments{T}} = 0.0              # free atmosphere specific humidity lapse rate [kg kg-1 m-1]
    advq::T = 0                 # advection of moisture [kg kg-1 s-1]
    wq::Union{T, FluxShape} = 0.1e-3     # surface kinematic moisture flux [kg kg-1 m s-1]

    # CO2
    CO2::T = 422                # initial mixed-layer CO2 [ppm]
    dCO2::T = -44               # initial CO2 jump at h [ppm]
    gammaCO2::Union{T, Segments{T}} = 0.0            # free atmosphere CO2 lapse rate [ppm m-1]
    advCO2::T = 0               # advection of CO2 [ppm s-1]
    wCO2::Union{T, FluxShape} = 0.0      # surface kinematic CO2 flux [mg CO2 m-2 s-1, see notes]

    # chemical species: the names and, in that order, one value for each
    species::Vector{Symbol} = collect(SPECIES)
    C::Vector{T} = SPECIES_C0                       # initial mixing ratio [ppb]
    dC::Vector{T} = SPECIES_ZERO                    # initial jump at h [ppb]
    gammaC::Vector{T} = SPECIES_ZERO                # lapse rate above h [ppb m-1]
    advC::Vector{T} = SPECIES_ZERO                  # advection [ppb s-1]
    wC::Vector{Union{T, FluxShape}} = SPECIES_WC0   # surface flux [ppb m s-1]

    # chemistry, used with sw_chem
    sw_chem_constant::Bool = true   # rates at the reference state instead of the mixed layer
    sw_photo_constant::Bool = true  # photolysis with the sun at tod_ref in the day
    reactions::Vector{Reaction} = REACTIONS   # the reactions that run
    tod_ref::T = 12                 # reference time of the day for the photolysis [h UTC]
    Tcbl_ref::T = 298               # reference temperature of the mixed layer [K]
    Tft_ref::T = 298                # reference temperature of the free troposphere [K]
    qcbl_ref::T = 0.010             # reference specific humidity of the mixed layer [kg kg-1]
    qft_ref::T = 0.010              # reference specific humidity of the free troposphere [kg kg-1]
    P_ref::T = 100000               # reference pressure [Pa]

    # wind
    u::T = 6                    # initial mixed-layer u-wind speed [m s-1]
    du::T = 4                   # initial u-wind jump at h [m s-1]
    gammau::Union{T, Segments{T}} = 0.0              # free atmosphere u-wind lapse rate [s-1]
    advu::T = 0                 # advection of u-wind [m s-2]
    v::T = -4                   # initial mixed-layer v-wind speed [m s-1]
    dv::T = 4                   # initial v-wind jump at h [m s-1]
    gammav::Union{T, Segments{T}} = 0.0              # free atmosphere v-wind lapse rate [s-1]
    advv::T = 0                 # advection of v-wind [m s-2]

    # surface layer
    ustar::T = 0.3              # surface friction velocity [m s-1]
    z0m::T = 0.02               # roughness length for momentum [m]
    z0h::T = 0.002              # roughness length for scalars [m]

    # radiation
    lat::T = 51.97              # latitude [deg]
    lon::T = -4.93              # longitude [deg]
    doy::T = 268                # day of the year [-]
    tstart::T = 6.8             # start time of the day [h UTC]
    cc::T = 0                   # cloud cover fraction [-]
    Q::T = 400                  # net radiation [W m-2]
    dFz::T = 0                  # cloud top radiative divergence [W m-2]

    # land surface
    ls_type::Symbol = :js       # :js (Jarvis-Stewart) or :ags (A-Gs)
    wg::T = 0.21                # volumetric water content top soil layer [m3 m-3]
    w2::T = 0.21                # volumetric water content deeper soil layer [m3 m-3]
    Tsoil::T = 285              # temperature top soil layer [K]
    T2::T = 286                 # temperature deeper soil layer [K]
    a::T = 0.219                # Clapp and Hornberger retention curve parameter a [-]
    b::T = 4.90                 # Clapp and Hornberger retention curve parameter b [-]
    p::T = 4                    # Clapp and Hornberger retention curve parameter p [-]
    CGsat::T = 3.56e-6          # saturated soil conductivity for heat [K m2 J-1]
    wsat::T = 0.472             # saturated volumetric water content [m3 m-3]
    wfc::T = 0.323              # volumetric water content at field capacity [m3 m-3]
    wwilt::T = 0.171            # volumetric water content at wilting point [m3 m-3]
    C1sat::T = 0.132            # force-restore coefficient C1 at saturation [-]
    C2ref::T = 1.8              # force-restore coefficient C2 at reference [-]
    c_beta::T = 0               # curvature of the plant water-stress factor (0..1) [-]
    LAI::T = 2                  # leaf area index [-]
    gD::T = 0                   # correction factor of transpiration for VPD [hPa-1]
    rsmin::T = 110              # minimum resistance of transpiration [s m-1]
    rssoilmin::T = 50           # minimum resistance of soil evaporation [s m-1]
    alpha::T = 0.25             # surface albedo [-]
    cveg::T = 0.85              # vegetation fraction [-]
    Ts::T = 290                 # initial surface temperature [K]
    Wmax::T = 0.0002            # thickness of water layer on wet vegetation [m]
    Wl::T = 0.0                 # equivalent water layer depth on wet vegetation [m]
    Lambda::T = 5.9             # thermal diffusivity of the skin layer [W m-2 K-1]

    # A-Gs
    c3c4::Symbol = :c3          # plant type, :c3 or :c4

    # cumulus
    dz_h::T = 150               # transition layer thickness [m]

    function ModelInput{T}(args...) where {T <: Real}
        input = new{T}(map(
            typed_field, fieldnames(ModelInput{T}), fieldtypes(ModelInput{T}),
            map((F, v) -> fieldvalue(T, F, v), fieldtypes(ModelInput{T}), args))...)
        validate(input)
        return input
    end
end
ModelInput(args...) = ModelInput{Float64}(args...)

# equal fields make equal inputs, and equal parts of an input
fieldlist(x) = Any[getfield(x, i) for i in 1:nfields(x)]
for S in (:ModelInput, :Segments, :Interpolated, :Reaction)
    @eval Base.:(==)(a::$S, b::$S) = isequal(fieldlist(a), fieldlist(b))
    @eval Base.hash(a::$S, h::UInt) = hash(fieldlist(a), hash($(QuoteNode(S)), h))
end

"""
    validate(input::ModelInput)

Throw an `ArgumentError` if `input` cannot be run. The [`ModelInput`](@ref) constructor and
[`init_model`](@ref) call it. It checks finite values, ranges, the species names, one value per
species, the reactions (with `sw_chem`) and inputs that need or exclude each other. The soil and
vegetation values are checked only for land (`sw_ls` without `sw_sea`).
"""
function validate(x::ModelInput)
    fail(msg) = throw(ArgumentError(msg))
    check(ok, name, rule) = require(ok, name, rule, getfield(x, name))
    each(ok, rule, names) = foreach(n -> check(ok(getfield(x, n)), n, rule), names)
    positive(names...) = each(>(0), "> 0", names)
    nonnegative(names...) = each(>=(0), ">= 0", names)
    fraction(names...) = each(v -> 0 <= v <= 1, "in [0, 1]", names)

    # values
    foreach(n -> check_finite(n, getfield(x, n)), fieldnames(typeof(x)))
    # the vectors of a Segments can be changed after construction
    for n in (:gammatheta, :gammaq, :gammaCO2, :gammau, :gammav)
        g = getfield(x, n)
        g isa Segments && check_segments(n, g.z, g.gamma)
    end
    positive(:runtime, :dt, :h, :Ps, :P_ref, :Tcbl_ref, :Tft_ref, :z0m, :z0h, :theta)
    nonnegative(:qcbl_ref, :qft_ref, :q, :beta, :ustar)
    check(x.q <= qsat(x.theta, x.Ps), :q,
        "at most the saturation value $(qsat(x.theta, x.Ps)) at theta and Ps")
    fraction(:cc, :cveg, :c_beta, :alpha)
    check(0 <= x.tod_ref <= 24, :tod_ref, "in [0, 24]")
    check(-90 <= x.lat <= 90, :lat, "in [-90, 90]")
    x.runtime >= x.dt || fail("runtime must be at least dt")
    x.ls_type in (:js, :ags) || fail("ls_type must be :js or :ags, got :$(x.ls_type)")
    x.c3c4 in (:c3, :c4) || fail("c3c4 must be :c3 or :c4, got :$(x.c3c4)")

    # species and reactions
    allunique(x.species) && !any(n -> haskey(BASE_INFO, n), x.species) ||
        fail("species must be unique and no output column, got $(x.species)")
    for (name, v) in pairs((; x.C, x.dC, x.gammaC, x.advC, x.wC))
        length(v) == length(x.species) || fail("$name needs one value for each species")
    end
    check(all(>=(0), x.C), :C, ">= 0")
    all(>=(0), map(+, x.C, x.dC)) || fail("C + dC, the free troposphere, must be >= 0")
    if x.sw_chem
        allunique(rx.name for rx in x.reactions) || fail("reaction names must be unique")
        foreach(rx -> check_reaction(rx, x.species), x.reactions)
    end

    # switches and the inputs they need
    # the surface layer reaches from z0 up to 0.1 h
    x.sw_sl && each(<(x.h / 10), "below 0.1 h", (:z0m, :z0h))
    if (x.sw_ml || x.sw_cu) && x.dtheta == 0   # the entrainment divides by the jump
        encroachment(x) && !x.sw_cu ||
            fail("dtheta must be nonzero, or zero with beta = 0 and dq = 0 (encroachment)")
        # the jump of the layer without an inversion is gamma * h
        all(>(0), lapse_values(x.gammatheta)) || fail("encroachment needs gammatheta > 0")
    end
    x.sw_ls && (x.wtheta isa FluxShape || x.wq isa FluxShape) &&
        fail("with sw_ls the land surface sets the fluxes: wtheta and wq must be numbers")
    for n in (:wtheta, :wq)
        getfield(x, n) isa Deposition &&
            fail("$n must not be a Deposition (a flux of a species)")
    end
    x.sw_curad && !(x.sw_cu && x.sw_rad) && fail("sw_curad needs sw_cu and sw_rad")
    x.sw_cu && positive(:dz_h)
    if x.sw_ls && !x.sw_sea
        positive(:LAI, :Wmax, :wg, :b, :p, :CGsat, :C1sat, :rsmin)
        nonnegative(:a, :C2ref, :wwilt, :gD, :rssoilmin, :Lambda, :Wl)
        fraction(:wsat)
        check(x.wg <= x.wsat, :wg, "at most wsat")
        0 < x.w2 < x.wsat || fail("need 0 < w2 < wsat")
        x.wwilt < x.wfc <= x.wsat || fail("need wwilt < wfc <= wsat")
        if ags_active(x)
            x.sw_rad || fail("ls_type = :ags needs sw_rad = true")
            x.wCO2 == 0 || fail("ls_type = :ags sets the CO2 flux: wCO2 must be 0")
        end
    end
    return x
end
