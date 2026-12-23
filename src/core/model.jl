# Time stepping and the run loop.

"""
    compute!(s::ModelState; first = false)

Run the components for the current time: the diagnostics, then radiation, surface layer,
land surface, cumulus and mixed layer, as far as they are switched on. With `first` (the
initial state) the surface layer iterates 10 times and the cumulus gets entrainment fluxes.
"""
function compute!(s::ModelState; first::Bool = false)
    x = s.input
    prescribed_fluxes!(s)
    statistics!(s)
    x.sw_rad && radiation!(s)
    if x.sw_sl
        for _ in 1:(first ? 10 : 1)
            surface_layer!(s)
        end
    end
    x.sw_ls && land_surface!(s)
    if x.sw_cu
        first && mixed_layer!(s)   # cumulus! needs the entrainment fluxes of mixed_layer!
        cumulus!(s)
    end
    x.sw_ml && mixed_layer!(s)
    return s
end

"Advance the land surface and the mixed layer by one time step, then the chemistry."
function integrate!(s::ModelState)
    x = s.input
    x.sw_ls && integrate_land_surface!(s)
    x.sw_ml && integrate_mixed_layer!(s)
    s.t += 1
    x.sw_chem && chemistry!(s, x.dt)   # for the new state, at the new time
    return s
end

"""
    step!(s::ModelState)

Advance the model by one time step: compute the components, then integrate the
land surface, the mixed layer and the chemistry. After the call the prognostic values
(`h`, `theta`, `q`, the species, ...) are at the new time `s.t`, while the fluxes and the
diagnostics are still those of the old time. `step!` does not stop at `runtime`.
"""
function step!(s::ModelState)
    compute!(s)
    integrate!(s)
    return s
end

"""
    run_model(input; constants = PhysicalConstants{T}(), plant = ..., progress = nothing,
        progress_every = 100) -> ModelOutput

Run the model for `floor(runtime / dt)` steps (round-off in the quotient does not lose a step)
and return the time series (see [`ModelOutput`](@ref)). Each row holds the state before the
time step is integrated; row 1 is stored after a second compute at `t = 0`, so `ra` (with
`sw_ls`) and `L` (with `sw_sl`) differ from the `init_model` state. `constants` and `plant` go to
[`init_model`](@ref). It throws a `DomainError` when the mixed layer becomes thinner than 10 m,
when the mixed-layer temperature is not above 0 K, when the mixed layer reaches the top of the
atmosphere (no pressure left) or the wind is not finite (unstable runs), or with
`ls_type = :ags` when the vapor pressure deficit is above `f0 / ad` (C3 12.7 kPa, C4 5.7 kPa)
or the CO2 is below -2 times the compensation point.

`progress(i, n, out)` is called after every `progress_every` steps and after the last step
`n`. The rows after `i` of `out` are still zero. If it returns `false`, the run stops and the
output holds the rows `1:i`. `progress_every` must be above zero.
"""
function run_model(x::ModelInput{T}; progress = nothing, progress_every::Integer = 100,
        kwargs...) where {T}
    progress_every > 0 ||
        throw(ArgumentError("progress_every must be > 0, got $progress_every"))
    s = init_model(x; kwargs...)
    q = x.runtime / x.dt
    n = floor(Int, q + 4eps(float(q)))   # 0.3 / 0.1 is just below 3
    return run_loop(s, empty_output(T, n, x.species), n, progress, progress_every)
end

# The loop is a separate function so that it is compiled for the concrete type of `out`.
function run_loop(s::ModelState, out, n, progress, progress_every)
    for i in 1:n
        compute!(s)
        store!(out, s)
        integrate!(s)
        if progress !== nothing && (i % progress_every == 0 || i == n) &&
           progress(i, n, out) === false
            foreach(v -> resize!(v, i), out)
            break
        end
    end
    return out
end
