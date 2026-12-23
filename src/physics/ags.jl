# A-Gs: photosynthesis-based canopy resistance and surface CO2 flux.

"""
    E1(x)

Exponential integral E1 for `x > 0`: the power series for `x <= 1`, a continued fraction
(modified Lentz) above.
"""
function E1(x)
    if x <= 1
        s = zero(x)
        term = one(x)   # (-x)^k / k!, built up term by term
        for k in 1:30
            term *= -x / k
            s += term / k
        end
        return -0.57721566490153286060 - log(x) - s
    end
    b = x + 1
    c = oftype(x, 1e30)
    d = inv(b)
    h = d
    for i in 1:200
        a = -i^2
        b += 2
        d = inv(a * d + b)
        c = b + a / c
        del = c * d
        h *= del
        abs(del - 1) < eps(x) && break
    end
    return h * exp(-x)
end

# Value at temperature `T` of a rate with the value `v298` at 298 K, the factor `Q10` per
# 10 K, and a decrease below `T1` and above `T2`.
function q10_response(v298, Q10, T1, T2, T)
    return v298 * Q10^(0.1 * (T - 298)) /
           ((1 + exp(0.3 * (T1 - T))) * (1 + exp(0.3 * (T - T2))))
end

"""
    ags!(s::ModelState)

Surface resistance `rs` for moisture from the CO2 assimilation of the canopy (A-Gs), and
the surface CO2 fluxes: assimilation `wCO2A`, soil respiration `wCO2R` and their sum
`wCO2`, in ppm m s-1. Uses `ra` and the incoming shortwave radiation of the current step and
the skin temperature `Ts` of the previous step. With `sw_curad` the shortwave radiation holds the
cloud cover of the previous step, while the output `cc` is the cover of the current step. The leaf
temperature is `thetasurf`, or `theta` without `sw_sl`.
"""
function ags!(s::ModelState)
    x, c, p, ml, sl, ls = s.input, s.constants, s.plant, s.mixed_layer, s.surface_layer,
    s.land_surface
    rho = c.rho
    f = mg_to_ppm(c)

    # CO2 compensation concentration and mesophyll conductance
    Tleaf = x.sw_sl ? sl.thetasurf : ml.theta   # thetasurf is only set with the surface layer
    CO2comp = p.CO2comp298 * rho * p.Q10CO2^(0.1 * (Tleaf - 298))
    gm = q10_response(p.gm298, p.Q10gm, p.T1gm, p.T2gm, Tleaf) / 1000   # [m s-1]

    # CO2 concentration inside the leaf
    fmin0 = p.gmin / c.nuco2q - 1 / 9 * gm
    fmin = (-fmin0 + sqrt(fmin0^2 + 4 * p.gmin / c.nuco2q * gm)) / (2 * gm)
    Ds = (esat(ls.Ts) - ml.e) / 1000   # vapor pressure deficit [kPa]
    D0 = (p.f0 - fmin) / p.ad
    # fmin cancels here and in Dstar: it has no effect on the results
    cfrac = p.f0 * (1 - (Ds / D0)) + fmin * (Ds / D0)
    cfrac < 0 && throw(DomainError(Ds,
        "A-Gs: vapor pressure deficit $Ds kPa is above f0/ad = $(p.f0 / p.ad) kPa, " *
        "so ci falls below the CO2 compensation point"))
    co2abs = ml.CO2 / f   # ppm to mg CO2 m-3
    ci = cfrac * (co2abs - CO2comp) + CO2comp

    # maximal gross assimilation, with the effect of soil moisture stress
    Ammax = q10_response(p.Ammax298, p.Q10Am, p.T1Am, p.T2Am, Tleaf)
    betaw = clamp((x.w2 - x.wwilt) / (x.wfc - x.wwilt), 1e-3, 1)
    if x.c_beta == 0
        fstr = betaw
    else
        # stress function of Combe et al. (2016)
        P = x.c_beta < 0.25 ? 6.4 * x.c_beta :
            x.c_beta < 0.5 ? 7.6 * x.c_beta - 0.3 : 2^(3.66 * x.c_beta + 0.34) - 1
        fstr = (1 - exp(-P * betaw)) / (1 - exp(-P))
    end

    # leaf assimilation and light use efficiency
    Am = Ammax * (1 - exp(-(gm * (ci - CO2comp) / Ammax)))
    Rdark = (1 / 9) * Am
    PAR = 0.5 * max(1e-1, s.radiation.Swin * x.cveg)
    alphac = p.alpha0 * (co2abs - CO2comp) / (co2abs + 2 * CO2comp)

    # upscaling from leaf to canopy: gross CO2 uptake (Rdark not subtracted) and conductance
    y = alphac * p.Kx * PAR / (Am + Rdark)
    # alphac and Am share their sign unless the CO2 is below -2 CO2comp, a negative concentration
    y < 0 && throw(DomainError(ml.CO2,
        "A-Gs: the CO2 of the mixed layer is $(ml.CO2) ppm, a negative concentration " *
        "below -2 times the compensation point, so the canopy integral has no value"))
    An = (Am + Rdark) * (1 - 1 / (p.Kx * x.LAI) * (E1(y * exp(-p.Kx * x.LAI)) - E1(y)))
    a1 = 1 / (1 - p.f0)
    Dstar = D0 / (a1 * (p.f0 - fmin))
    # 1 + Ds / Dstar is negative for dew below -Dstar: at least 0.1 keeps rs positive
    gcco2 = x.LAI *
            (p.gmin / c.nuco2q +
             a1 * fstr * An / ((co2abs - CO2comp) * max(1 + Ds / Dstar, 0.1)))

    # surface resistance for moisture and CO2, and the net CO2 flux into the plant
    ls.rs = 1 / (c.nuco2q * gcco2)
    rsCO2 = 1 / gcco2
    Anet = -(co2abs - ci) / (sl.ra + rsCO2)

    # soil respiration
    fw = c.Cw * c.wmax / (ls.wg + c.wmin)
    Resp = c.R10 * (1 - fw) * exp(c.E0 / (283.15 * 8.314) * (1 - 283.15 / ls.Tsoil))

    ml.wCO2A = Anet * f
    ml.wCO2R = Resp * f
    ml.wCO2 = ml.wCO2A + ml.wCO2R
    return nothing
end
