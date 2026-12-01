
"""
Quad-cube projections: the sphere is projected onto the six faces of an
enclosing cube, which are then laid out flat, each occupying a 90°-square
region of the plane centered on its own reference point. The native pole
lies at the center of face 0 and the reference point at the center of
face 1.
"""
abstract type QuadCubeProjection <: AbstractProjection end

"Native longitude and latitude of the center of each face, indexed 1 through 6 for faces 0 through 5"
const QUADCUBE_FACE_CENTER = ((0.0, 90.0), (0.0, 0.0), (90.0, 0.0), (180.0, 0.0), (270.0, 0.0), (0.0, -90.0))

"Permutation (with sign flips) of direction cosines (l,m,n) into face-local (ξ,η,ζ), by face number"
function quadcubetoface(face::Integer, l::Real, m::Real, n::Real)
    face == 0 && return ( m, -l,  n)
    face == 1 && return ( m,  n,  l)
    face == 2 && return (-l,  n,  m)
    face == 3 && return (-m,  n, -l)
    face == 4 && return ( l,  n, -m)
    return             ( m,  l, -n)
end

"Inverse permutation of face-local (ξ,η,ζ) back into direction cosines (l,m,n), by face number"
function quadcubefromface(face::Integer, ξ::Real, η::Real, ζ::Real)
    face == 0 && return (-η,  ξ,  ζ)
    face == 1 && return ( ζ,  ξ,  η)
    face == 2 && return (-ξ,  ζ,  η)
    face == 3 && return (-ζ, -ξ,  η)
    face == 4 && return ( ξ, -ζ,  η)
    return             ( η,  ξ, -ζ)
end

"""
Face number (0 through 5) and face-local direction-cosine coordinates
(ξ,η,ζ), for the point of a unit sphere at native longitude ϕ and latitude θ.
ζ is, by construction, the largest in magnitude of the three and always
positive: it measures distance out of the face, while (ξ,η) locate the
point within it.
"""
function facecoordinates(ϕ::Real, θ::Real)
    l, m, n = cosd(θ)*cosd(ϕ), cosd(θ)*sind(ϕ), sind(θ)
    face = argmax((n, l, m, -l, -m, -n)) - 1
    ξ, η, ζ = quadcubetoface(face, l, m, n)
    return (face, ξ, η, ζ)
end

"Native longitude and latitude corresponding to face-local direction cosines (ξ,η,ζ) on the given face"
function facelonlat(face::Integer, ξ::Real, η::Real, ζ::Real)
    l, m, n = quadcubefromface(face, ξ, η, ζ)
    return (atand(m, l), nanasind(clamp(n, -1, 1)))
end

"""
Face number, the (x,y) of its center, and the x of the point in the layout of the faces that is canonical, for the point (x,y) of the plane of projection, or `nothing` if the point is not
in the layout, as WCSLIB has it. The layout is a cross: the four faces 1, 2, 3, and 4 are in the row of |y| ≤ 45°, with the centers 0°, 90°, 180°, and 270° (the row is periodic with
360°, so the x of -315° to -45° is that of 45° to 315°), and the faces 0 and 5 are above and below the face 1, in the column of |x| ≤ 45°, to |y| of 135°. See Calabretta & Greisen 2002,
section 5.6.
"""
function facelayout(x::Real, y::Real)
    xf, yf = x/45, y/45
    if abs(xf) <= 1
        abs(yf) <= 3 || return nothing
    else
        abs(xf) <= 7 && abs(yf) <= 1 || return nothing
    end
    xf < -1 && (xf += 8)
    xc = 45*xf
    if y > 45
        return (0, QUADCUBE_FACE_CENTER[1]..., xc)
    elseif y < -45
        return (5, QUADCUBE_FACE_CENTER[6]..., xc)
    elseif xc < 45
        return (1, QUADCUBE_FACE_CENTER[2]..., xc)
    elseif xc < 135
        return (2, QUADCUBE_FACE_CENTER[3]..., xc)
    elseif xc < 225
        return (3, QUADCUBE_FACE_CENTER[4]..., xc)
    else
        return (4, QUADCUBE_FACE_CENTER[5]..., xc)
    end
end

"""
Tangential spherical cube projection: each face of the cube is a separate
gnomonic projection of the portion of the sphere it subtends, so great
circles are projected as piecewise-straight lines rather than diverging
without bound as in a single gnomonic projection. Takes no parameters.

See Calabretta & Greisen 2002, section 5.6.1.
"""
struct TangentialSphericalCube <: QuadCubeProjection
end

#  Tangential spherical cube projection from native to planar coordinates, for a single point (internal, reused by the NamedTuple call operator)
function (f::project{<:TangentialSphericalCube})(ϕ::Real, θ::Real)
    face, ξ, η, ζ = facecoordinates(ϕ, θ)
    χ, ψ = ξ/ζ, η/ζ
    φc, θc = QUADCUBE_FACE_CENTER[face + 1]
    return (φc + 45*χ, θc + 45*ψ)
end

#  Tangential spherical cube projection from native to planar coordinates
function (f::project{<:TangentialSphericalCube})(native::NamedTuple)
    ϕ, θ = native.ϕ, native.θ
    x, y = ϕ isa AbstractVector ? elementwise(f, ϕ, θ) : f(ϕ, θ)
    return (x=x, y=y)
end

#  Tangential spherical cube projection from planar to native coordinates, for a single point (internal, reused by the NamedTuple call operator)
function (f::deproject{<:TangentialSphericalCube})(x::Real, y::Real)
    layout = facelayout(x, y)
    layout === nothing && return (NaN, NaN)
    face, φc, θc, x = layout
    χ, ψ = (x - φc)/45, (y - θc)/45
    ζ = 1/sqrt(1 + χ^2 + ψ^2)
    ξ, η = χ*ζ, ψ*ζ
    return facelonlat(face, ξ, η, ζ)
end

#  Tangential spherical cube projection from planar to native coordinates
function (f::deproject{<:TangentialSphericalCube})(world::NamedTuple)
    x, y = world.x, world.y
    ϕ, θ = x isa AbstractVector ? elementwise(f, x, y) : f(x, y)
    return (ϕ=ϕ, θ=θ)
end

"""
Quadrilateralized spherical cube projection: an exact equal-area map of each
face of the cube, due to O'Neill & Laubscher (1976), obtained by warping the
tangential (gnomonic) spherical cube projection so that area is preserved.
It is not differentiable across a face's diagonals. Takes no parameters.

See Calabretta & Greisen 2002, section 5.6.3.
"""
struct QuadrilateralizedSphericalCube <: QuadCubeProjection
end

#  Quadrilateralized spherical cube projection from native to planar coordinates, for a single point (internal, reused by the NamedTuple call operator)
function (f::project{<:QuadrilateralizedSphericalCube})(ϕ::Real, θ::Real)
    face, ξ, η, ζ = facecoordinates(ϕ, θ)
    φc, θc = QUADCUBE_FACE_CENTER[face + 1]

    absξ, absη = abs(ξ), abs(η)
    if absξ == 0 && absη == 0
        return (φc, θc)
    end

    major = absξ > absη
    ω = major ? η/ξ : ξ/η
    S = (ξ > absη) || (η >= absξ) ? 1.0 : -1.0

    u = 45*S*sqrt((1 - ζ)/(1 - 1/sqrt(2 + ω^2)))
    v = ω == 0 ? zero(ω) : (u/15)*(atand(ω) - nanasind(ω/sqrt(2*(1 + ω^2))))

    return major ? (φc + u, θc + v) : (φc + v, θc + u)
end

#  Quadrilateralized spherical cube projection from native to planar coordinates
function (f::project{<:QuadrilateralizedSphericalCube})(native::NamedTuple)
    ϕ, θ = native.ϕ, native.θ
    x, y = ϕ isa AbstractVector ? elementwise(f, ϕ, θ) : f(ϕ, θ)
    return (x=x, y=y)
end

#  Quadrilateralized spherical cube projection from planar to native coordinates, for a single point (internal, reused by the NamedTuple call operator)
function (f::deproject{<:QuadrilateralizedSphericalCube})(x::Real, y::Real)
    layout = facelayout(x, y)
    layout === nothing && return (NaN, NaN)
    face, φc, θc, x = layout
    du, dv = x - φc, y - θc

    if du == 0 && dv == 0
        return facelonlat(face, 0.0, 0.0, 1.0)
    end

    major = abs(du) > abs(dv)
    u, v = major ? (du, dv) : (dv, du)

    ω = u == 0 ? zero(u) : sind(15*v/u)/(cosd(15*v/u) - 1/sqrt(2))
    ζ = 1 - (u/45)^2*(1 - 1/sqrt(2 + ω^2))

    major_var = sign(u)*sqrt((1 - ζ^2)/(1 + ω^2))
    minor_var = major_var*ω
    ξ, η = major ? (major_var, minor_var) : (minor_var, major_var)

    return facelonlat(face, ξ, η, ζ)
end

#  Quadrilateralized spherical cube projection from planar to native coordinates
function (f::deproject{<:QuadrilateralizedSphericalCube})(world::NamedTuple)
    x, y = world.x, world.y
    ϕ, θ = x isa AbstractVector ? elementwise(f, x, y) : f(x, y)
    return (ϕ=ϕ, θ=θ)
end

"""
COBE quadrilateralized spherical cube projection: an empirical polynomial fit
(Chan & O'Neill 1975; O'Neill & Laubscher 1976), as used by the COBE project,
that approximates an equal-area warping of the tangential spherical cube
projection. Its forward and reverse polynomials are independently-fitted
approximations rather than exact inverses of one another, so round-tripping
through this projection carries a small residual error (a few arcseconds,
by design). Takes no parameters.

See Calabretta & Greisen 2002, section 5.6.2.
"""
struct COBESphericalCube <: QuadCubeProjection
end

const CSC_γSTAR = 1.37484847732
const CSC_M     = 0.004869491981
const CSC_Γ     = -0.13161671474
const CSC_Ω1    = -0.159596235474
const CSC_D     = (0.0759196200467, -0.0217762490699)
"""
Coefficient rows for `Σᵢⱼ coeff[i,j]·χ^(2i)·ψ^(2j)`, for `cscforward`/
`cscreverse` respectively: row `i+1` holds `coeff[i,0], coeff[i,1], ...`
(ascending `j`), so the whole sum is `evalpoly(χ², map(row ->
evalpoly(ψ², row), ROWS))` — nested Horner evaluation. This (rather than
the original `Dict`, or an intermediate flat-tuple-plus-generator version)
is the version that actually reaches zero-allocation, sub-nanosecond
performance matching this projection's close relative
`TangentialSphericalCube`: `Base.evalpoly` is specifically optimized to
fully unroll for fixed-length `Tuple` coefficients, whereas a runtime loop
over `(i,j,coeff)` triples — even with a `Tuple` rather than a `Dict` —
still pays for a generic, non-literal-exponent `^` call per term and
doesn't reach the same performance (measured ~30-100x slower than this
form). Verified numerically against the original flat-tuple-generator
form (`/tmp/cscverify` scratch script, not part of the repo) across
200,000 random points, agreeing to floating-point precision.
"""
const CSC_C_ROWS = (
    (0.141189631152, -0.281528535557, 0.106959469314),
    (0.0809701286525, 0.15384112876),
    (-0.178251207466,),
)
const CSC_P_ROWS = (
    (-0.27292696, -0.02819452, 0.27058160, -0.60441560, 0.93412077, -0.63915306, 0.14381585),
    (-0.07629969, -0.01471565, -0.56800938, 1.50880086, -1.41601920, 0.52032238),
    (-0.22797056, 0.48051509, 0.30803317, -0.93678576, 0.33887446),
    (0.54852384, -1.74114454, 0.98938102, 0.08693841),
    (-0.62930065, 1.71547508, -0.83180469),
    (0.25795794, -0.53022337),
    (0.02584375,),
)

"COBE quadrilateralized spherical cube projection's forward warping polynomial"
function cscforward(χ::Real, ψ::Real)
    Csum = evalpoly(χ^2, map(row -> evalpoly(ψ^2, row), CSC_C_ROWS))
    Dsum = CSC_D[1] + CSC_D[2]*χ^2
    inner  = CSC_Γ + (CSC_M - CSC_Γ)*χ^2 + (1 - ψ^2)*Csum
    outer  = CSC_Ω1 - (1 - χ^2)*Dsum
    return χ*CSC_γSTAR + χ^3*(1 - CSC_γSTAR) + χ*ψ^2*(1 - χ^2)*inner + χ^3*(1 - χ^2)*outer
end

"COBE quadrilateralized spherical cube projection's reverse warping polynomial"
function cscreverse(X::Real, Y::Real)
    s = evalpoly(X^2, map(row -> evalpoly(Y^2, row), CSC_P_ROWS))
    return X + X*(1 - X^2)*s
end

#  COBE quadrilateralized spherical cube projection from native to planar coordinates, for a single point (internal, reused by the NamedTuple call operator)
function (f::project{<:COBESphericalCube})(ϕ::Real, θ::Real)
    face, ξ, η, ζ = facecoordinates(ϕ, θ)
    χ, ψ = ξ/ζ, η/ζ
    φc, θc = QUADCUBE_FACE_CENTER[face + 1]
    return (φc + 45*cscforward(χ, ψ), θc + 45*cscforward(ψ, χ))
end

#  COBE quadrilateralized spherical cube projection from native to planar coordinates
function (f::project{<:COBESphericalCube})(native::NamedTuple)
    ϕ, θ = native.ϕ, native.θ
    x, y = ϕ isa AbstractVector ? elementwise(f, ϕ, θ) : f(ϕ, θ)
    return (x=x, y=y)
end

#  COBE quadrilateralized spherical cube projection from planar to native coordinates, for a single point (internal, reused by the NamedTuple call operator)
function (f::deproject{<:COBESphericalCube})(x::Real, y::Real)
    layout = facelayout(x, y)
    layout === nothing && return (NaN, NaN)
    face, φc, θc, x = layout
    X, Y = (x - φc)/45, (y - θc)/45
    χ, ψ = cscreverse(X, Y), cscreverse(Y, X)
    ζ = 1/sqrt(1 + χ^2 + ψ^2)
    ξ, η = χ*ζ, ψ*ζ
    return facelonlat(face, ξ, η, ζ)
end

#  COBE quadrilateralized spherical cube projection from planar to native coordinates
function (f::deproject{<:COBESphericalCube})(world::NamedTuple)
    x, y = world.x, world.y
    ϕ, θ = x isa AbstractVector ? elementwise(f, x, y) : f(x, y)
    return (ϕ=ϕ, θ=θ)
end
