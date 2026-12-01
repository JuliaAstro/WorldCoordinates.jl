"""
The supertype of the projections of the sphere onto a plane (and its inverse), by their parameters: `project(p)` maps the native coordinates `(ϕ=.., θ=..)` to the planar
coordinates `(x=.., y=..)` in degrees, and `deproject(p)` is its inverse. A point that the projection does not define is `NaN`. See Calabretta & Greisen 2002.
"""
abstract type AbstractProjection end

const PROJECTION = Dict()

#  The inverse functions of the projections are NaN, and not an error, for a point that is not on the sphere (the planar coordinates are outside the region of the projection), as it is for
#  WCSLIB: a round-off of 1e-12 at the limits is the limit
nanasin(x::Real) = abs(x) <= 1 + 1e-12 ? asin(clamp(x, -1, 1)) : oftype(float(x), NaN)
nanasind(x::Real) = abs(x) <= 1 + 1e-12 ? asind(clamp(x, -1, 1)) : oftype(float(x), NaN)
nansqrt(x::Real) = x >= -1e-12 ? sqrt(max(x, zero(x))) : oftype(float(x), NaN)

"""
Apply `f(xi, yi)` elementwise over `x` and `y`, returning a pair of vectors
rather than a vector of pairs, so callers of `project`/`deproject` don't
need to unzip per-point results with `first.`/`last.` afterwards.
"""
function elementwise(f, x::AbstractVector{<:Real}, y::AbstractVector{<:Real})
    a = similar(x, Float64)
    b = similar(x, Float64)
    for i in eachindex(x, y)
        a[i], b[i] = f(x[i], y[i])
    end
    return (a, b)
end

"""
Functor applying a projection's spherical-to-planar map: native coordinates
`(ϕ=.., θ=..)` to projected planar coordinates `(x=.., y=..)`. Registered
with `InverseFunctions.jl` so that `inverse(project(p)) == deproject(p)`.
"""
struct project{T<:AbstractProjection}
    projection::T
end

"""
Functor applying a projection's planar-to-spherical map: projected planar
coordinates `(x=.., y=..)` to native coordinates `(ϕ=.., θ=..)`. Registered
with `InverseFunctions.jl` so that `inverse(deproject(p)) == project(p)`.
"""
struct deproject{T<:AbstractProjection}
    projection::T
end

inverse(f::project) = deproject(f.projection)
inverse(f::deproject) = project(f.projection)

outputkeys(::project) = (:x, :y)
outputkeys(::deproject) = (:ϕ, :θ)

include("projections/azimuthal.jl")
include("projections/conic.jl")
include("projections/cylindrical.jl")
include("projections/pseudoconic.jl")
include("projections/quadcube.jl")
include("projections/healpix.jl")
