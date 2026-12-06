# Mixed-layer model: diagnostics, tendencies and time integration.

"""
    prescribed_fluxes!(s::ModelState)

Set the prescribed surface fluxes of the step from the inputs `wtheta`, `wq`, `wCO2` and `wC`
(a number or a [`FluxShape`](@ref)). A step uses the flux at its end. With `sw_ls` the land
surface sets the heat and moisture fluxes, and A-Gs the CO2 flux.
"""
function prescribed_fluxes!(s::ModelState)
    x, ml, sp = s.input, s.mixed_layer, s.species
    t = (s.t + 1) * x.dt
    if !x.sw_ls
        ml.wtheta = typed_flux(x.wtheta, x, t, ml.theta)
        ml.wq = typed_flux(x.wq, x, t, ml.q)
    end
    if !ags_active(x)
        f = mg_to_ppm(s.constants)   # the input flux is in mg CO2 m-2 s-1, the layer in ppm
        ml.wCO2 = typed_flux(x.wCO2, x, t, ml.CO2 / f) * f
    end
    for i in eachindex(sp.wC)
        sp.wC[i] = typed_flux(x.wC[i], x, t, sp.C[i])
    end
    return s
end

# The field is a Union with an abstract shape: a check of each shape of the package avoids the
# runtime dispatch (and its allocation); a shape of the user takes the last line.
@inline function typed_flux(f, x::ModelInput{T}, t, c) where {T}
    f isa T && return f
    f isa Sine{T} && return flux(f, x, t, c)::T
    f isa Cosine{T} && return flux(f, x, t, c)::T
    f isa Block{T} && return flux(f, x, t, c)::T
    f isa Interpolated{T} && return flux(f, x, t, c)::T
    f isa Sun{T} && return flux(f, x, t, c)::T
    f isa Deposition{T} && return flux(f, x, t, c)::T
    return flux(f, x, t, c)::T
end

"A-Gs sets the CO2 flux of the land surface."
ags_active(x::ModelInput) = x.sw_ls && !x.sw_sea && x.ls_type === :ags

"""
    statistics!(s::ModelState)

Virtual temperatures, values at the top of the mixed layer and the lifting condensation level.
"""
function statistics!(s::ModelState)
    x, c, ml = s.input, s.constants, s.mixed_layer

    ml.esat = esat(ml.theta)
    ml.qsat = qsat(ml.theta, x.Ps)
    ml.e = ml.q * x.Ps / ε

    ml.thetav = ml.theta + VIRT * ml.theta * ml.q
    ml.wthetav = ml.wtheta + VIRT * ml.theta * ml.wq
    ml.dthetav = (ml.theta + ml.dtheta) * (1 + VIRT * (ml.q + ml.dq)) -
                 ml.theta * (1 + VIRT * ml.q)

    ml.P_h = x.Ps - c.rho * c.g * ml.h
    ml.T_h = ml.theta - c.g / c.cp * ml.h
    ml.RH_h = ml.q / qsat(ml.T_h, ml.P_h)

    if s.t == 0 || !isfinite(ml.lcl)
        lcl = ml.h
        RHlcl = 0.5
    else
        lcl = ml.lcl
        RHlcl = 0.9998
    end
    itmax = 30
    it = 0
    while (RHlcl <= 0.9999 || RHlcl >= 1.0001) && it < itmax
        lcl += (1 - RHlcl) * 1000
        p_lcl = x.Ps - c.rho * c.g * lcl
        T_lcl = ml.theta - c.g / c.cp * lcl
        RHlcl = ml.q / qsat(T_lcl, p_lcl)
        it += 1
    end
    # air too dry to saturate, or a saturated start, does not converge: no level
    converged = 0.9999 < RHlcl < 1.0001
    converged ||
        @warn "LCL iteration did not converge (air too dry or saturated): lcl is NaN" RHlcl lcl maxlog=1
    ml.lcl = converged ? lcl : oftype(lcl, NaN)
    return s
end

# Surface momentum fluxes from the friction velocity `ustar` and the wind direction, for
# runs without the surface layer.
function prescribed_stress!(s::ModelState)
    w, sl = s.wind, s.surface_layer
    speed = hypot(w.u, w.v)
    sl.uw = iszero(speed) ? zero(speed) : -sl.ustar^2 * w.u / speed
    sl.vw = iszero(speed) ? zero(speed) : -sl.ustar^2 * w.v / speed
    return nothing
end

# Smallest mixed-layer height [m] of a run.
const H_MIN = 10

# Encroachment: a start without an inversion and without entrainment of the air above.
encroachment(x::ModelInput) = x.beta == 0 && x.dtheta == 0 && x.dq == 0

# Tendencies of a mixed-layer scalar and of its jump at h, from the surface, entrainment and
# cloud fluxes, the advection, the lapse rate above h and the growth relative to it.
function scalar_tendencies(flux, flux_e, flux_M, adv, gamma, h, wrel_ft)
    tend = (flux - flux_e - flux_M) / h + adv
    return tend, gamma * wrel_ft - tend
end

"""
    mixed_layer!(s::ModelState)

Entrainment, fluxes and tendencies of the mixed layer, the species, the wind and the
transition layer `dz_h`. With encroachment the jump is `gammatheta * h`. Without the surface
layer the momentum fluxes follow from `ustar` and the wind direction.
"""
function mixed_layer!(s::ModelState)
    x, c, ml, w, sl, cu = s.input, s.constants, s.mixed_layer, s.wind, s.surface_layer,
    s.cumulus

    x.sw_sl || prescribed_stress!(s)

    ml.ws = -x.divU * ml.h
    # vertical velocity that keeps the free troposphere fixed under subsidence
    ws_ft = x.sw_fixft ? ml.ws : zero(ml.ws)

    ml.wstar = ml.wthetav > 0 ? ((c.g * ml.h * ml.wthetav) / ml.thetav)^(1 / 3) : 1e-6

    ml.wthetave = -x.beta * ml.wthetav

    # without an inversion the layer grows into the stable air: the jump is gamma * h
    encr = encroachment(x)
    jump = encr ? lapse(x.gammatheta, ml.h) * ml.h : ml.dtheta
    ml.wf = x.dFz / (c.rho * c.cp * jump)
    if encr
        ml.we = ml.wthetav / jump
    elseif x.sw_shearwe
        ml.we = (-ml.wthetave + 5 * sl.ustar^3 * ml.thetav / (c.g * ml.h)) / ml.dthetav
    else
        ml.we = -ml.wthetave / ml.dthetav
    end
    # no shrinking of the boundary layer
    ml.we = max(ml.we, 0)

    # the layer grows into the free troposphere with we + wf (wf: the heating dFz at its top)
    wef = ml.we + ml.wf
    ml.wthetae = -ml.we * ml.dtheta
    ml.wqe = -wef * ml.dq
    ml.wCO2e = -wef * ml.dCO2

    # growth of the layer relative to the free troposphere, and of the layer itself
    wrel = wef - cu.M
    ml.htend = wrel + ml.ws

    wrel_ft = wrel + ws_ft
    ml.thetatend, ml.dthetatend = scalar_tendencies(
        ml.wtheta, ml.wthetae, 0, x.advtheta, lapse(x.gammatheta, ml.h), ml.h, wrel_ft)
    ml.qtend, ml.dqtend = scalar_tendencies(
        ml.wq, ml.wqe, cu.wqM, x.advq, lapse(x.gammaq, ml.h), ml.h, wrel_ft)
    ml.CO2tend, ml.dCO2tend = scalar_tendencies(
        ml.wCO2, ml.wCO2e, cu.wCO2M, x.advCO2, lapse(x.gammaCO2, ml.h), ml.h, wrel_ft)
    sp = s.species
    for i in eachindex(sp.C)
        sp.wCe[i] = -wef * sp.dC[i]
        sp.Ctend[i], sp.dCtend[i] = scalar_tendencies(
            sp.wC[i], sp.wCe[i], sp.wCM[i], x.advC[i], x.gammaC[i], ml.h, wrel_ft)
    end

    # the wind above the layer is geostrophic: u + du = ug
    if x.sw_wind
        w.utend = -x.fc * w.dv + (sl.uw + wef * w.du) / ml.h + x.advu
        w.vtend = x.fc * w.du + (sl.vw + wef * w.dv) / ml.h + x.advv

        w.dutend = lapse(x.gammau, ml.h) * wrel_ft - w.utend
        w.dvtend = lapse(x.gammav, ml.h) * wrel_ft - w.vtend
    end

    # dz_h relaxes to lcl - h with a 2 h time scale when clouds exist or lcl - h < 300 m;
    # without an lcl (NaN) it stays as it is
    cu.dztend = isfinite(ml.lcl) && (cu.ac > 0 || ml.lcl - ml.h < 300) ?
                ((ml.lcl - ml.h) - cu.dz_h) / 7200 : zero(cu.dztend)
    return s
end

"Advance the mixed layer, the species, `dz_h` and (with `sw_wind`) the wind by one forward Euler step."
function integrate_mixed_layer!(s::ModelState)
    x, ml, w, cu = s.input, s.mixed_layer, s.wind, s.cumulus
    dt = x.dt

    ml.h += dt * ml.htend
    ml.h < H_MIN && throw(DomainError(ml.h,
        "the mixed layer is thinner than $H_MIN m at t = $(s.t * dt) s: it shrinks " *
        "through subsidence or a cloud mass flux that exceeds the entrainment"))
    x.Ps - s.constants.rho * s.constants.g * ml.h > 0 || throw(DomainError(ml.h,
        "the mixed layer reaches the top of the atmosphere (h = $(ml.h) m, no pressure left) " *
        "at t = $(s.t * dt) s: the run is unstable, for example a shear entrainment that " *
        "blows up or a layer that grows without a limit"))
    ml.theta += dt * ml.thetatend
    ml.theta > 0 || throw(DomainError(ml.theta,
        "the mixed-layer temperature is not above 0 K at t = $(s.t * dt) s: the run is " *
        "unstable, for example a time step that is too large for the surface heat flux"))
    ml.dtheta += dt * ml.dthetatend
    ml.q += dt * ml.qtend
    ml.dq += dt * ml.dqtend
    ml.CO2 += dt * ml.CO2tend
    ml.dCO2 += dt * ml.dCO2tend
    @. s.species.C += dt * s.species.Ctend
    @. s.species.dC += dt * s.species.dCtend
    cu.dz_h += dt * cu.dztend
    # the transition layer is at least 50 m thick
    cu.dz_h = max(cu.dz_h, 50)

    if x.sw_wind
        w.u += dt * w.utend
        w.du += dt * w.dutend
        w.v += dt * w.vtend
        w.dv += dt * w.dvtend
        isfinite(w.u) && isfinite(w.v) || throw(DomainError(hypot(w.u, w.v),
            "the wind is not finite at t = $(s.t * dt) s: the run is unstable, for example " *
            "a time step that is too large for the surface friction of a thin layer " *
            "(Cm * ueff * dt / h above 2)"))
    end
    return s
end
