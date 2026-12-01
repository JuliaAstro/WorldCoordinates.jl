
"""
HEALPix projections: a hybrid of a cylindrical equal-area projection in
the equatorial zone and an interrupted Collignon (triangular) projection
in the polar zones, constructed so the sphere divides into equal-area
diamond facets suitable for the HEALPix pixelisation scheme.

See Calabretta & Roukema 2007, "Mapping on the HEALPix grid" ("WCS Paper
V"), and Calabretta & Lowe 2013, "Representing the 'Butterfly' Projection
in FITS -- Projection Code XPH" ("WCS Paper VI").
"""
abstract type HEALPixProjection <: AbstractProjection end

"""
HEALPix projection: `H` facets in longitude and `K` facets in latitude
(standard HEALPix grid: `H=4, K=3`, though both are free real parameters
here and must be supplied explicitly — this package does not bake
defaults into parametrized projection constructors, matching e.g.
`Azimuthal`/`Airy`/`ZenithalPolynomial`). Unlike the zenithal projections
this native reference point is `(φ0,θ0)=(0,0)` (the equator), not
`(0,90)` — a caller building a `Spherical` around `HPX` must supply
`PVi_1a`/`PVi_2a` explicitly (`sphericalheader`'s zenithal-only default
does not apply, the same already-documented situation as for
conic/cylindrical projections).

Equatorial zone (`|θ| ≤ θ×=nanasind((K-1)/K)`): a plain cylindrical
equal-area relation, `x=φ`, `y=(90°K/H)·sinθ` (Eqs. 15-16).

Polar zone (an "interrupted Collignon projection", one right-triangular
half-facet per octant): `σ=√(K(1-|sinθ|))`, `x=φc+(φ-φc)·σ`,
`y=±(180°/H)·((K+1)/2-σ)` (Eqs. 17-19), where `φc` is the center
longitude of the current `180°/H`-wide facet column — plus, when `K` is
even, a checkerboard half-facet offset applied to the southern polar cap
only (Eq. 20-21; ported directly from WCSLIB 8.7's `hpxs2x`/`hpxx2s`,
`C/prj.c:7941-8291`, the single most bug-prone detail of this projection).

See Calabretta & Roukema 2007 (WCS Paper V), Eqs. 15-27, cross-checked
against WCSLIB 8.7's C implementation.
"""
struct HPX{T<:Real} <: HEALPixProjection
    H::T
    K::T
end
HPX(H::Real, K::Real) = HPX(promote(H, K)...)

"Center longitude of the `360°/H`-wide facet column containing `ϕ` (or `x`, in the inverse direction)"
hpxfacetcenter(v::Real, H::Real) = -180 + (2*floor(Int, (v + 180)/(360/H)) + 1)*(180/H)

"""
Checkerboard half-facet adjustment to `Δ` (either `ϕ-ϕc` or `x-xc`),
applied only in the southern polar cap when `K` is even (Eq. 20-21):
the facet-column half-index `h` (at twice the longitude resolution of
`hpxfacetcenter`) determines whether to shift by a full facet width.
"""
function hpxcheckerboard(Δ::Real, v::Real, H::Real, K::Real, southern::Bool)
    isodd(round(Int, K)) && return Δ
    !southern && return Δ
    h = floor(Int, v/(180/H)) + (isodd(round(Int, H)) ? 1 : 0)
    return isodd(h) ? Δ - 180/H : Δ + 180/H
end

#  HEALPix projection from native to planar coordinates, for a single point (internal, reused by the NamedTuple call operator)
function (f::project{<:HPX})(ϕ::Real, θ::Real)
    (isfinite(ϕ) && isfinite(θ)) || return (NaN, NaN)
    p = f.projection
    H, K = p.H, p.K
    θx = nanasind((K - 1)/K)

    abs(θ) <= θx && return (ϕ, (90*K/H)*sind(θ))

    ϕc = hpxfacetcenter(ϕ, H)
    Δ = hpxcheckerboard(ϕ - ϕc, ϕ, H, K, θ <= 0)
    σ = sqrt(K*(1 - abs(sind(θ))))
    x = ϕ + Δ*(σ - 1)
    y = (180/H)*((K + 1)/2 - σ)
    return (x, θ >= 0 ? y : -y)
end

#  HEALPix projection from native to planar coordinates
function (f::project{<:HPX})(native::NamedTuple)
    ϕ, θ = native.ϕ, native.θ
    x, y = ϕ isa AbstractVector ? elementwise(f, ϕ, θ) : f(ϕ, θ)
    return (x=x, y=y)
end

#  HEALPix projection from planar to native coordinates, for a single point (internal, reused by the NamedTuple call operator)
function (f::deproject{<:HPX})(x::Real, y::Real)
    p = f.projection
    H, K = p.H, p.K
    ylim_eq = 90*(K - 1)/H
    ylim_pole = 90*(K + 1)/H
    absy = abs(y)

    absy <= ylim_eq && return (x, nanasind(y*H/(90*K)))

    #  the points that are beyond the poles, or outside of the triangle of the facet of the polar zone, have no place on the sphere (WCSLIB has them invalid)
    absy <= ylim_pole || return (NaN, NaN)

    xc = hpxfacetcenter(x, H)
    Δ = hpxcheckerboard(x - xc, x, H, K, y <= 0)
    σ = (K + 1)/2 - absy*H/180
    abs(Δ) <= σ*180/H*(1 + 1e-12) + 1e-12 || return (NaN, NaN)
    if σ == 0.0
        sfac = 1e9
        θ = 90.0
    else
        t = 1 - σ^2/K
        t < -1 && return (NaN, NaN)
        sfac = 1/σ
        θ = nanasind(t)
    end
    y < 0 && (θ = -θ)
    ϕ = x + Δ*(sfac - 1)
    return (ϕ, θ)
end

#  HEALPix projection from planar to native coordinates
function (f::deproject{<:HPX})(world::NamedTuple)
    x, y = world.x, world.y
    ϕ, θ = x isa AbstractVector ? elementwise(f, x, y) : f(x, y)
    return (ϕ=ϕ, θ=θ)
end

"""
HEALPix "butterfly" projection: HPX's four polar octant-pairs (fixed
`H=4, K=3`) folded into a single diamond covering the whole sphere
without repetition, so that the sphere is represented without the
repeated polar facets of the plain `HPX` layout. Takes no parameters;
uses the ordinary zenithal reference point `(φ0,θ0)=(0,90)` (unlike
`HPX`'s `(0,0)`).

Ported directly from WCSLIB 8.7's `xphs2x`/`xphx2s` (`C/prj.c:8293-8640`):
a 4-quadrant dispatch (on the sign of the rotated/scaled planar
coordinates in the forward direction, on the sign of the native
longitude's rounded octant in the inverse direction) around the same
equatorial/polar-zone structure as `HPX`.

See Calabretta & Lowe 2013 (WCS Paper VI).
"""
struct XPH <: HEALPixProjection
end

#  HEALPix butterfly projection from native to planar coordinates, for a single point (internal, reused by the NamedTuple call operator)
function (f::project{<:XPH})(ϕ::Real, θ::Real)
    (isfinite(ϕ) && isfinite(θ)) || return (NaN, NaN)
    χ = mod(ϕ + 180, 360) - 180   # wrap to [-180,180)
    ψ = mod(χ + 180, 90)

    sinthe = sind(θ)
    abssin = abs(sinthe)

    local ξ, η
    if abssin <= 2/3
        ξ = ψ
        η = 67.5*sinthe
    else
        # Only the true north pole (θ near +90, not -90) needs the
        # numerically-stable small-angle form: at θ=-90, abssin=1 already
        # gives σ=0 exactly via the general formula with no cancellation.
        σ = θ < 90 - 1e-4*sqrt(2/3)*rad2deg(1) ? sqrt(3*(1 - abssin)) :
            (90 - θ)*sqrt(1.5)*deg2rad(1)
        ξ = 45 + (ψ - 45)*σ
        η = 45*(2 - σ)
        θ < 0 && (η = -η)
    end
    ξ -= 45
    η -= 90

    w0 = 1/sqrt(2)
    if χ < -90
        return w0*(-ξ + η), w0*(-ξ - η)
    elseif χ < 0
        return w0*(ξ + η), w0*(-ξ + η)
    elseif χ < 90
        return w0*(ξ - η), w0*(ξ + η)
    else
        return w0*(-ξ - η), w0*(ξ - η)
    end
end

#  HEALPix butterfly projection from native to planar coordinates
function (f::project{<:XPH})(native::NamedTuple)
    ϕ, θ = native.ϕ, native.θ
    x, y = ϕ isa AbstractVector ? elementwise(f, ϕ, θ) : f(ϕ, θ)
    return (x=x, y=y)
end

#  HEALPix butterfly projection from planar to native coordinates, for a single point (internal, reused by the NamedTuple call operator)
function (f::deproject{<:XPH})(x::Real, y::Real)
    xr, yr = x/sqrt(2), y/sqrt(2)

    local ξ1, η1, ϕbase
    if xr <= 0 && yr > 0
        ξ1, η1, ϕbase = -xr - yr, xr - yr, -180.0
    elseif xr < 0 && yr <= 0
        ξ1, η1, ϕbase = xr - yr, xr + yr, -90.0
    elseif xr >= 0 && yr < 0
        ξ1, η1, ϕbase = xr + yr, -xr + yr, 0.0
    else
        ξ1, η1, ϕbase = -xr + yr, -xr - yr, 90.0
    end

    ξ, η = ξ1 + 45, η1 + 90
    absη = abs(η)
    #  the points that are outside of the butterfly (the latitude, or the longitude of the facet) have no place on the sphere (WCSLIB has them invalid)
    absη <= 90 || return (NaN, NaN)
    -1e-9 <= ξ <= 90 + 1e-9 || return (NaN, NaN)

    if absη <= 45
        return (ϕbase + ξ, nanasind(η/67.5))
    end

    σ = (90 - absη)/45
    ϕ = if xr == 0
        yr <= 0 ? 0.0 : 180.0
    elseif yr == 0
        xr < 0 ? -90.0 : 90.0
    else
        ϕbase + 45 + ξ1/σ
    end

    θ = σ < 1e-4 ? 90 - σ*sqrt(2/3)*rad2deg(1) : nanasind(1 - σ^2/3)
    η < 0 && (θ = -θ)
    xr != 0 && yr != 0 && !(-1e-9 <= ϕ - ϕbase <= 90 + 1e-9) && return (NaN, NaN)
    return (ϕ, θ)
end

#  HEALPix butterfly projection from planar to native coordinates
function (f::deproject{<:XPH})(world::NamedTuple)
    x, y = world.x, world.y
    ϕ, θ = x isa AbstractVector ? elementwise(f, x, y) : f(x, y)
    return (ϕ=ϕ, θ=θ)
end
