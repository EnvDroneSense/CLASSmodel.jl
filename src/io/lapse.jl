# Lapse rate that changes with height.

"""
    Segments(z, gamma)

A lapse rate that changes with height: `gamma[i]` holds below `z[i]` [m] and `gamma[end]`
above `z[end]`, so `gamma` has one entry more than the ascending `z`. `gamma` has the unit
of the lapse rate field. `gammatheta`, `gammaq`,
`gammaCO2`, `gammau` and `gammav` take a number or `Segments`.
"""
struct Segments{T <: Real}
    z::Vector{T}
    gamma::Vector{T}
    function Segments{T}(z, gamma) where {T}
        check_segments("Segments", z, gamma)
        return new{T}(collect(T, z), collect(T, gamma))
    end
end
Segments(z, gamma) = Segments{Float64}(z, gamma)

# Throw unless `z` is finite and ascending and `gamma` is finite with one more entry.
function check_segments(name, z, gamma)
    issorted(z) && length(gamma) == length(z) + 1 && all(isfinite, z) &&
        all(isfinite, gamma) ||
        throw(ArgumentError("$name needs finite, ascending z and one more gamma than z"))
    return nothing
end

# The lapse rates of a number or of `Segments`, as a collection.
lapse_values(g::Real) = (g,)
lapse_values(g::Segments) = g.gamma

# The heights where the lapse rate changes.
breakpoints(g::Real) = typeof(g)[]
breakpoints(g::Segments) = g.z

"Lapse rate just above the height `h`."
lapse(g::Real, h) = g
lapse(g::Segments, h) = g.gamma[searchsortedlast(g.z, h) + 1]

# Increase of a quantity with the lapse rate `g` from the height `h` to `ztop`.
rise(g::Real, h, ztop) = g * (ztop - h)
function rise(g::Segments, h, ztop)
    edges = [h; filter(z -> h < z < ztop, g.z); ztop]
    return sum(lapse(g, edges[i]) * (edges[i + 1] - edges[i])
    for i in 1:(length(edges) - 1))
end
