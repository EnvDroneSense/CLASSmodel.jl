# Output table: names, type, storage of a step and the mixed-layer profile.

"""
    ModelOutput{T}

Time series of one run: a `NamedTuple` with one vector per variable (a table in the sense
of Tables.jl). The species columns come last, one mixing ratio [ppb] for each name in
`input.species`, so the names depend on the input. `t` is the time in hours since midnight
of the start day, so it exceeds 24 in runs longer than a day. `wCO2*` are in mg CO2 m-2 s-1.
See [`variable_info`](@ref) for the title and unit of a column.
"""
const ModelOutput{T} = NamedTuple{N, V} where {N, V <: Tuple{Vararg{Vector{T}}}}

"""
    mixed_layer_profile(input, out, i; ztop = 2 * out.h[i]) -> NamedTuple

Corner points `(z, theta, q)` of the profiles at row `i` of `run_model(input)`: constant up to `h`,
a jump at `h`, then the lapse rates of `input` up to `ztop`, with a point at each height of
[`Segments`](@ref) in between.
"""
function mixed_layer_profile(
        input::ModelInput, out::ModelOutput, i::Integer; ztop::Real = 2 * out.h[i])
    checkbounds(out.h, i)
    h = out.h[i]
    ztop > h || throw(ArgumentError("ztop must exceed the boundary-layer height $h"))
    theta, dtheta, q, dq = out.theta[i], out.dtheta[i], out.q[i], out.dq[i]
    inside = [z for g in (input.gammatheta, input.gammaq)
              for z in breakpoints(g)
              if h < z < ztop]
    above = [sort!(unique!(inside)); ztop]
    return (
        z = [zero(h); h; h; above],
        theta = [theta; theta; theta + dtheta;
                 [theta + dtheta + rise(input.gammatheta, h, z) for z in above]],
        q = [q; q; q + dq; [q + dq + rise(input.gammaq, h, z) for z in above]]
    )
end

# The names are only known at run time (the species), so the type of the result is too.
function empty_output(::Type{T}, n::Integer, species) where {T}
    names = Tuple([collect(keys(BASE_INFO)); species])
    return NamedTuple{names}(ntuple(_ -> zeros(T, n), length(names)))
end

"Write the current state into row `s.t + 1` of `out`."
function store!(out::ModelOutput, s::ModelState)
    i = s.t + 1
    x = s.input
    ml, w, rad, sl, ls, cu = s.mixed_layer,
    s.wind, s.radiation, s.surface_layer, s.land_surface, s.cumulus
    f = mg_to_ppm(s.constants)

    out.t[i] = s.t * x.dt / 3600 + x.tstart
    out.h[i] = ml.h

    out.theta[i] = ml.theta
    out.thetav[i] = ml.thetav
    out.dtheta[i] = ml.dtheta
    out.dthetav[i] = ml.dthetav
    out.wtheta[i] = ml.wtheta
    out.wthetav[i] = ml.wthetav
    out.wthetae[i] = ml.wthetae
    out.wthetave[i] = ml.wthetave

    out.q[i] = ml.q
    out.dq[i] = ml.dq
    out.wq[i] = ml.wq
    out.wqe[i] = ml.wqe
    out.wqM[i] = cu.wqM
    out.qsat[i] = ml.qsat
    out.e[i] = ml.e
    out.esat[i] = ml.esat

    out.CO2[i] = ml.CO2
    out.dCO2[i] = ml.dCO2
    out.wCO2[i] = ml.wCO2 / f
    out.wCO2e[i] = ml.wCO2e / f
    out.wCO2R[i] = ml.wCO2R / f
    out.wCO2A[i] = ml.wCO2A / f
    out.wCO2M[i] = cu.wCO2M / f

    out.u[i] = w.u
    out.du[i] = w.du
    out.uw[i] = sl.uw
    out.v[i] = w.v
    out.dv[i] = w.dv
    out.vw[i] = sl.vw

    out.T2m[i] = sl.T2m
    out.q2m[i] = sl.q2m
    out.u2m[i] = sl.u2m
    out.v2m[i] = sl.v2m
    out.e2m[i] = sl.e2m
    out.esat2m[i] = sl.esat2m

    out.thetasurf[i] = sl.thetasurf
    out.thetavsurf[i] = sl.thetavsurf
    out.qsurf[i] = sl.qsurf
    out.ustar[i] = sl.ustar
    out.z0m[i] = x.z0m
    out.z0h[i] = x.z0h
    out.Cm[i] = sl.Cm
    out.Cs[i] = sl.Cs
    out.L[i] = sl.L
    out.Rib[i] = sl.Rib

    out.Swin[i] = rad.Swin
    out.Swout[i] = rad.Swout
    out.Lwin[i] = rad.Lwin
    out.Lwout[i] = rad.Lwout
    out.Q[i] = rad.Q
    out.cc[i] = rad.cc

    out.ra[i] = sl.ra
    out.rs[i] = ls.rs
    out.H[i] = ls.H
    out.LE[i] = ls.LE
    out.LEliq[i] = ls.LEliq
    out.LEveg[i] = ls.LEveg
    out.LEsoil[i] = ls.LEsoil
    out.LEpot[i] = ls.LEpot
    out.LEref[i] = ls.LEref
    out.G[i] = ls.G

    out.lcl[i] = ml.lcl
    out.RH_h[i] = ml.RH_h

    out.ac[i] = cu.ac
    out.M[i] = cu.M
    out.dz_h[i] = cu.dz_h

    out.phi[i] = s.chemistry.phi
    out.k_r05[i] = s.chemistry.k_r05

    # The species are the last columns. `getfield` by position: `values(out)` builds a
    # tuple of unknown length on every step.
    C = s.species.C
    for k in eachindex(C)
        col = getfield(out, length(BASE_INFO) + k)::typeof(out.t)
        col[i] = C[k]
    end
    return out
end
