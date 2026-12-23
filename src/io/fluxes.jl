# Prescribed surface fluxes: a number, or a shape that gives the flux as a function of time.

# Throw an `ArgumentError` "name must be rule, got v" unless `ok`; else return `v`.
function require(ok, name, rule, v)
    ok || throw(ArgumentError("$name must be $rule, got $v"))
    return v
end
require_positive(name, v) = require(v > 0, name, "> 0", v)

"""
    FluxShape

A surface flux that changes in time. `wtheta`, `wq`, `wCO2` and each entry of `wC` take a
number (constant flux) or one of [`Sine`](@ref), [`Cosine`](@ref), [`Block`](@ref),
[`Interpolated`](@ref), [`Sun`](@ref), [`Deposition`](@ref). An amplitude has the unit of the
flux. The input converts the numbers of these shapes to its number type. A new shape needs one
method of [`CLASSmodel.flux`](@ref); the input keeps it as it is. `wtheta` and `wq` do not
take [`Deposition`](@ref).
"""
abstract type FluxShape end

"""
    Sine(amplitude; period = 43200, start = 0)

`amplitude * sin(pi (t - start) / period)` for `start < t <= start + period` [s], else zero.
`period` must be above zero.
"""
struct Sine{T <: Real} <: FluxShape
    amplitude::T
    period::T
    start::T
    function Sine{T}(amplitude, period, start) where {T}
        return new{T}(amplitude, require_positive("Sine period", period), start)
    end
end

"""
    Cosine(amplitude; period = 43200, start = 0)

`amplitude / 2 * (1 - cos(2 pi (t - start) / period))` for `start < t <= start + period` [s],
else zero. `period` must be above zero.
"""
struct Cosine{T <: Real} <: FluxShape
    amplitude::T
    period::T
    start::T
    function Cosine{T}(amplitude, period, start) where {T}
        return new{T}(amplitude, require_positive("Cosine period", period), start)
    end
end

"""
    Block(amplitude; period = 43200, start = 0)

`amplitude` for `start < t <= start + period` [s], else zero.
`period` must be above zero.
"""
struct Block{T <: Real} <: FluxShape
    amplitude::T
    period::T
    start::T
    function Block{T}(amplitude, period, start) where {T}
        return new{T}(amplitude, require_positive("Block period", period), start)
    end
end

"""
    Interpolated(values; interval = 3600)

One value every `interval` [s] from the start of the run, with linear interpolation. After the
last value the flux stays at that value. `values` is copied and must not be empty. `interval`
must be above zero.
"""
struct Interpolated{T <: Real} <: FluxShape
    values::Vector{T}
    interval::T
    function Interpolated{T}(values, interval) where {T}
        isempty(values) && throw(ArgumentError("Interpolated needs at least one value"))
        return new{T}(
            collect(T, values), require_positive("Interpolated interval", interval))
    end
end

"""
    Sun(amplitude)

`amplitude` times the sine of the solar elevation divided by its noon value. Zero at night.
"""
struct Sun{T <: Real} <: FluxShape
    amplitude::T
end

"""
    Deposition(vd)

Dry deposition: the flux is `-vd * c`, with the deposition velocity `vd >= 0` [m s-1]. The step
is explicit: keep `vd * dt` below `h`, else `c` changes sign. For `wCO2`, `c` is in mg CO2 m-3.
Not for `wtheta` and `wq`.
"""
struct Deposition{T <: Real} <: FluxShape
    vd::T
    function Deposition{T}(vd) where {T}
        return new{T}(require(vd >= 0, "Deposition vd", ">= 0", vd))
    end
end

for S in (:Sine, :Cosine, :Block)
    @eval $S(amplitude; period = 43200, start = 0) = $S(promote(
        float(amplitude), period, start)...)
    @eval $S(amplitude::T, period::T, start::T) where {T <: Real} = $S{T}(
        amplitude, period, start)
end
function Interpolated(values; interval = 3600)
    v = float.(collect(values))
    T = promote_type(eltype(v), typeof(float(interval)))
    return Interpolated{T}(v, interval)
end
for S in (:Sun, :Deposition)
    @eval $S(v::Union{Integer, Rational}) = $S(float(v))
end
Deposition(vd::T) where {T <: Real} = Deposition{T}(vd)

# Throw if a number inside a field of an input is not finite (a Bool and other types pass).
check_finite(name, v::Real) = v isa Bool || require(isfinite(v), name, "finite", v)
check_finite(name, v::AbstractVector) = foreach(w -> check_finite(name, w), v)
function check_finite(name, v::FluxShape)
    foreach(n -> check_finite(name, getfield(v, n)), fieldnames(typeof(v)))
end
check_finite(name, v) = nothing

# The value of a flux or lapse-rate field of an input with number type `T`: numbers become `T`,
# also inside `Segments` and the shapes of this file.
fieldvalue(::Type{T}, v::Real) where {T} = T(v)
fieldvalue(::Type{T}, v::Union{FluxShape, Segments{T}}) where {T} = v
fieldvalue(::Type{T}, v::Segments) where {T} = Segments{T}(v.z, v.gamma)
for S in (:Sine, :Cosine, :Block, :Interpolated, :Sun, :Deposition)
    @eval fieldvalue(::Type{T}, f::$S) where {T} = $S{T}(
        ntuple(i -> getfield(f, i), fieldcount($S))...)
end
# The same for a field of type `F`: only a field that takes `T` or a shape is converted.
function fieldvalue(::Type{T}, ::Type{F}, v) where {T, F}
    F !== T && T <: F && return fieldvalue(T, v)
    F <: AbstractVector && eltype(F) <: Union{Real, FluxShape} && v isa AbstractVector &&
        return eltype(F)[fieldvalue(T, eltype(F), w) for w in v]
    F <: AbstractVector && return deepcopy(v)   # the input owns its species and reactions
    return v
end

# Fraction of the window that has passed, or nothing outside the window.
function window(f, t)
    p = (t - f.start) / f.period
    return 0 < p <= 1 ? p : nothing   # a step uses the flux at its end
end

"""
    CLASSmodel.flux(shape, x::ModelInput, t, c)

Flux of `shape` at the time `t` [s] from the start of the run, which is the end of the step.
`c` is the mixed-layer value of the quantity, in the unit of the flux without `m s-1` (for
`wCO2` in mg CO2 m-3). A number is a constant flux. A new [`FluxShape`](@ref) adds a method.
The method must return the number type of the input, for example with `oftype(c, value)`.
"""
flux(v::Real, x, t, c) = v
function flux(f::Sine, x, t, c)
    window(f, t) === nothing && return zero(c)
    return f.amplitude * sin(pi / f.period * (t - f.start))
end
function flux(f::Cosine, x, t, c)
    p = window(f, t)
    return p === nothing ? zero(c) : f.amplitude / 2 * (1 - cospi(2p))
end
flux(f::Block, x, t, c) = window(f, t) === nothing ? zero(c) : f.amplitude
function flux(f::Interpolated, x, t, c)
    i = floor(Int, t / f.interval) + 1
    i >= length(f.values) && return f.values[end]
    p = t / f.interval - (i - 1)
    return f.values[i] + p * (f.values[i + 1] - f.values[i])
end
function flux(f::Sun, x, t, c)
    return f.amplitude * max(solar_elevation(x, utc_seconds(x, t)), 0) /
           solar_elevation_max(x)
end
flux(f::Deposition, x, t, c) = -f.vd * c
