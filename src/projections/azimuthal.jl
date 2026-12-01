
"Zenithal (azimuthal) projections: the sphere is projected onto a plane tangent at the native pole, so meridians are straight lines radiating from the reference point and parallels are concentric circles centered on it"
abstract type AzimuthalProjection <: AbstractProjection end

"""
Azimuthal (zenithal) perspective projection: the sphere is projected
onto a tangent plane from a point of perspective on the line through the
center at distance (1+μ)R0 from it, with the plane itself tilted by γ.

See Calabretta & Greisen 2002, section 5.1.1.
"""
struct Azimuthal{T<:Real} <: AzimuthalProjection
    "Distance of the point of perspective from the center of the sphere, in units of R0. Default 0 (with γ=0, this is the Gnomonic projection)"
    μ::T
    "Slant angle of the plane of projection, in degrees. Default 0 (no slant)"
    γ::T

    function Azimuthal{T}(μ::T, γ::T) where T<:Real
        μ == -1 && error("Azimuthal: μ = -1 gives a divergent projection (r0(μ+1) = 0)")
        cosd(γ) == 0 && error("Azimuthal: γ = ±90° gives a divergent projection (cosγ = 0)")
        return new{T}(μ, γ)
    end
end
Azimuthal(μ::T, γ::T) where T<:Real = Azimuthal{T}(μ, γ)
Azimuthal(μ::Real, γ::Real) = Azimuthal(promote(μ, γ)...)

#  Azimuthal (zenithal) projection from native to planar coordinates.
#  For |μ|>1, native latitudes below θx = asin(-1/μ) lie in the region where
#  the sphere folds onto itself in superposition (both segments still map to
#  finite, positive-radius points, but the mapping is no longer one-to-one)
#  and are rejected; separately, any native coordinates for which the
#  denominator of R(θ,ϕ) is non-positive (the point of perspective cannot see
#  that part of the sphere) are rejected regardless of μ. See Calabretta &
#  Greisen 2002, section 5.1.1, Eq. (16)-(19).
function (f::project{<:Azimuthal})(native::NamedTuple)
    p = f.projection
    ϕ, θ = native.ϕ, native.θ
    D  = p.μ .+ sind.(θ) .+ cosd.(θ).*cosd.(ϕ).*tand(p.γ)
    #  the points in the region of overlap (θ < asin(-1/μ) if |μ| > 1), and those that the point of perspective cannot see (D ≤ 0), have no place in the plane
    visible = (D .> 1e-12) .& (abs(p.μ) > 1 ? θ .>= nanasind(-1/p.μ) : true)
    R  = ifelse.(visible, rad2deg(1).*(1 + p.μ).*cosd.(θ)./D, NaN)
    x  =  R.*sind.(ϕ)
    y  = -R.*secd(p.γ).*cosd.(ϕ)
    return (x=x, y=y)
end

"""
Generic 2D Newton solve for (ϕ, θ) such that fwd(ϕ, θ) == (x, y), given an
initial guess (ϕ0, θ0). Used to invert projections whose forward map does not
separate cleanly into independent equations for ϕ and θ (e.g. the Azimuthal
and AzimuthalSlant projections), since the algebra otherwise runs into
sign/branch ambiguities that are error-prone to resolve in closed form.
"""
function newton_deproject(fwd, x::Real, y::Real, ϕ0::Real, θ0::Real;
    maxiter::Int=100, tol::Real=1e-12, h::Real=1e-6)

    #  a point that is not a number, or that the projection does not reach (it does not converge), is invalid: NaN
    (isfinite(x) && isfinite(y)) || return oftype(float(x), NaN), oftype(float(x), NaN)
    ϕ, θ = ϕ0, θ0
    for _ in 1:maxiter
        fx, fy = fwd(ϕ, θ)
        Fx, Fy = fx - x, fy - y
        (abs(Fx) < tol && abs(Fy) < tol) && return ϕ, θ

        fxp, fyp = fwd(ϕ + h, θ)
        fxm, fym = fwd(ϕ - h, θ)
        dFxdϕ, dFydϕ = (fxp - fxm)/2h, (fyp - fym)/2h

        fxp2, fyp2 = fwd(ϕ, θ + h)
        fxm2, fym2 = fwd(ϕ, θ - h)
        dFxdθ, dFydθ = (fxp2 - fxm2)/2h, (fyp2 - fym2)/2h

        det = dFxdϕ*dFydθ - dFxdθ*dFydϕ
        (det == 0 || !isfinite(det)) && return oftype(float(x), NaN), oftype(float(x), NaN)
        δϕ = ( Fx*dFydθ - Fy*dFxdθ)/det
        δθ = (-Fx*dFydϕ + Fy*dFxdϕ)/det
        ϕ -= δϕ
        θ -= δθ
    end
    return oftype(float(x), NaN), oftype(float(x), NaN)
end

#  Azimuthal (zenithal) projection from planar to native coordinates, for a single point (internal, reused by the NamedTuple call operator)
function (f::deproject{<:Azimuthal})(x::Real, y::Real)
    x, y = x/rad2deg(1), y/rad2deg(1)
    p = f.projection
    μ, γ, cγ = p.μ, p.γ, cosd(p.γ)
    fwd(ϕ, θ) = begin
        D = μ + sind(θ) + cosd(θ)*cosd(ϕ)*tand(γ)
        R = (1 + μ)*cosd(θ)/D
        (R*sind(ϕ), -R*cosd(ϕ)/cγ)
    end

    R0  = sqrt(x^2 + y^2*cγ^2)
    ϕ0  = atand(x, -y*cγ)
    θ0  = atand(1, R0)
    return newton_deproject(fwd, x, y, ϕ0, θ0)
end

#  Azimuthal (zenithal) projection from planar to native coordinates
function (f::deproject{<:Azimuthal})(world::NamedTuple)
    x, y = world.x, world.y
    ϕ, θ = x isa AbstractVector ? elementwise(f, x, y) : f(x, y)
    return (ϕ=ϕ, θ=θ)
end

"""
Slant zenithal perspective projection: a generalization of the Azimuthal
projection in which the point of perspective, still at distance (1+μ)R0 from
the sphere's center, is offset from the polar axis towards native coordinates
(ϕc, θc) rather than lying on it.

See Calabretta & Greisen 2002, section 5.1.2.
"""
struct AzimuthalSlant{T<:Real} <: AzimuthalProjection
    "Distance of the point of perspective from the center of the sphere, in units of R0. Default 0"
    μ::T
    "Native longitude of the point of perspective's direction from the center, in degrees. Default 0"
    ϕc::T
    "Native latitude of the point of perspective's direction from the center, in degrees. Default 90 (on the polar axis, reducing this to the Azimuthal projection with γ=0)"
    θc::T
end
AzimuthalSlant(μ::Real, ϕc::Real, θc::Real) = AzimuthalSlant(promote(μ, ϕc, θc)...)

#  Slant zenithal perspective projection from native to planar coordinates
function (f::project{<:AzimuthalSlant})(native::NamedTuple)
    p = f.projection
    ϕ, θ = native.ϕ, native.θ
    xp = -p.μ*cosd(p.θc)*sind(p.ϕc)
    yp =  p.μ*cosd(p.θc)*cosd(p.ϕc)
    zp =  p.μ*sind(p.θc) + 1

    D  = zp .- (1 .- sind.(θ))
    #  the points that the point of perspective cannot see (D ≤ 0) have no place in the plane
    D  = ifelse.(D .> 0, D, NaN)
    x  =  rad2deg(1).*(zp.*cosd.(θ).*sind.(ϕ) .- xp.*(1 .- sind.(θ)))./D
    y  = -rad2deg(1).*(zp.*cosd.(θ).*cosd.(ϕ) .+ yp.*(1 .- sind.(θ)))./D
    return (x=x, y=y)
end

#  Slant zenithal perspective projection from planar to native coordinates, for a single point (internal, reused by the NamedTuple call operator): Eqs. (38)-(44) of Calabretta & Greisen 2002
function (f::deproject{<:AzimuthalSlant})(x::Real, y::Real)
    X, Y = x/rad2deg(1), y/rad2deg(1)
    p = f.projection
    xp = -p.μ*cosd(p.θc)*sind(p.ϕc)
    yp =  p.μ*cosd(p.θc)*cosd(p.ϕc)
    zp =  p.μ*sind(p.θc) + 1

    X0, Y0 = (X - xp)/zp, (Y - yp)/zp
    a = X0^2 + Y0^2 + 1
    b = X0*(X - X0) + Y0*(Y - Y0)
    c = (X - X0)^2 + (Y - Y0)^2 - 1
    disc = b^2 - a*c
    disc < 0 && return (NaN, NaN)
    # the two values of sin θ that are on the sphere: the one that is closer to 90° is the one that is seen if both are
    roots = filter(t -> abs(t) <= 1 + 1e-12, ((-b + sqrt(disc))/a, (-b - sqrt(disc))/a))
    isempty(roots) && return (NaN, NaN)
    sinθ = clamp(maximum(roots), -1, 1)
    return (atand(X - X0*(1 - sinθ), -(Y - Y0*(1 - sinθ))), asind(sinθ))
end

#  Slant zenithal perspective projection from planar to native coordinates
function (f::deproject{<:AzimuthalSlant})(world::NamedTuple)
    x, y = world.x, world.y
    ϕ, θ = x isa AbstractVector ? elementwise(f, x, y) : f(x, y)
    return (ϕ=ϕ, θ=θ)
end

"""
Gnomonic projection: a zenithal projection with no additional parameters.

See Calabretta & Greisen 2002, section 5.1.3.

Composing `deproject`/`project` of this type (using its natural,
unscaled-by-`rad2deg(1)` radius) with [`asunitsphere`](@ref)/
[`asunitsphere_inv`](@ref) is the same geometry as gwcs's
`geometry.ToDirectionCosines`/`FromDirectionCosines` (a vector's direction
cosines, treating it as `(x,y,1)`), up to a `φ=0`-axis relabeling — that
pair isn't implemented separately in this package for that reason.
"""
struct Gnomonic <: AzimuthalProjection
end

#  Gnomonic projection from native to planar coordinates
function (f::project{<:Gnomonic})(native::NamedTuple)
    ϕ, θ = native.ϕ, native.θ
    #  the points of the hemisphere that is not visible from the center of the sphere have no place in the plane (WCSLIB has them invalid)
    R  = ifelse.(θ .> 1e-12, rad2deg(1).*cosd.(θ)./sind.(θ), NaN)
    x  =  R.*sind.(ϕ)
    y  = -R.*cosd.(ϕ)
    return (x=x, y=y)
end

#  Gnomonic projection from planar to native coordinates
function (f::deproject{<:Gnomonic})(world::NamedTuple)
    x, y = world.x, world.y
    R  = sqrt.(x.*x .+ y.*y)./rad2deg(1)
    ϕ  = atand.(x, -y)
    θ  = atand.(1, R)
    return (ϕ=ϕ, θ=θ)
end

"""
Stereographic projection: a conformal zenithal projection, equivalent
to the Azimuthal projection with μ=1 and γ=0. Takes no additional parameters.

See Calabretta & Greisen 2002, section 5.1.4.
"""
struct Stereographic <: AzimuthalProjection
end

#  Stereographic projection from native to planar coordinates
function (f::project{<:Stereographic})(native::NamedTuple)
    ϕ, θ = native.ϕ, native.θ
    R  = rad2deg(1).*2 .*cosd.(θ)./(1 .+ sind.(θ))
    x  =  R.*sind.(ϕ)
    y  = -R.*cosd.(ϕ)
    return (x=x, y=y)
end

#  Stereographic projection from planar to native coordinates
function (f::deproject{<:Stereographic})(world::NamedTuple)
    x, y = world.x, world.y
    R  = sqrt.(x.*x .+ y.*y)./rad2deg(1)
    ϕ  = atand.(x, -y)
    θ  = 90 .- 2 .*atand.(R./2)
    return (ϕ=ϕ, θ=θ)
end

"""
Slant orthographic projection: the sphere viewed in perspective from
infinite distance, generalized by (ξ, η) to allow the viewpoint to be
displaced off the polar axis (a synthesis aperture antenna's response,
for example).

See Calabretta & Greisen 2002, section 5.1.5.
"""
struct SlantOrthographic{T<:Real} <: AzimuthalProjection
    "Obliqueness parameter along native x. Default 0 (classical orthographic projection when ξ=η=0)"
    ξ::T
    "Obliqueness parameter along native y. Default 0"
    η::T
end
SlantOrthographic(ξ::Real, η::Real) = SlantOrthographic(promote(ξ, η)...)

#  Slant orthographic projection from native to planar coordinates
function (f::project{<:SlantOrthographic})(native::NamedTuple)
    p = f.projection
    ϕ, θ = native.ϕ, native.θ
    #  the points that face the direction of the projection, (ξ, η, 1), are visible (the hemisphere of θ ≥ 0 if ξ = η = 0)
    visible = (cosd.(θ).*(p.ξ.*sind.(ϕ) .- p.η.*cosd.(ϕ)) .+ sind.(θ)) .>= -1e-13
    x  =  ifelse.(visible, rad2deg(1).*(cosd.(θ).*sind.(ϕ) .+ p.ξ.*(1 .- sind.(θ))), NaN)
    y  =  ifelse.(visible, rad2deg(1).*(-cosd.(θ).*cosd.(ϕ) .+ p.η.*(1 .- sind.(θ))), NaN)
    return (x=x, y=y)
end

#  Slant orthographic projection from planar to native coordinates
function (f::deproject{<:SlantOrthographic})(world::NamedTuple)
    p = f.projection
    x, y = world.x./rad2deg(1), world.y./rad2deg(1)
    ξ, η = p.ξ, p.η
    a  = 1 + ξ^2 + η^2
    b  = @. -2*(x*ξ + y*η + 1)
    c  = @. x*x + y*y

    disc = @. b*b - 4*a*c
    z1 = @. (-b + nansqrt(disc))/(2a)
    z2 = @. (-b - nansqrt(disc))/(2a)
    valid(z) = 0 <= z <= 2
    z  = map(z1, z2) do z1i, z2i
        valid(z1i) && (!valid(z2i) || z1i < z2i) ? z1i : z2i
    end

    θ  = nanasind.(1 .- z)
    ϕ  = atand.(x .- ξ.*z, η.*z .- y)
    return (ϕ=ϕ, θ=θ)
end

"""
Zenithal equidistant projection: radial distance from the reference
point is directly proportional to native colatitude. Takes no additional
parameters.

See Calabretta & Greisen 2002, section 5.1.6.
"""
struct ZenithalEquidistant <: AzimuthalProjection
end

#  Zenithal equidistant projection from native to planar coordinates
function (f::project{<:ZenithalEquidistant})(native::NamedTuple)
    ϕ, θ = native.ϕ, native.θ
    R  = 90 .- θ
    x  =  R.*sind.(ϕ)
    y  = -R.*cosd.(ϕ)
    return (x=x, y=y)
end

#  Zenithal equidistant projection from planar to native coordinates
function (f::deproject{<:ZenithalEquidistant})(world::NamedTuple)
    x, y = world.x, world.y
    R  = sqrt.(x.*x .+ y.*y)
    ϕ  = atand.(x, -y)
    θ  = 90 .- R
    return (ϕ=ϕ, θ=θ)
end

"""
Zenithal polynomial projection: radial distance from the reference
point is given by an arbitrary-degree polynomial in native colatitude, so it
can approximate almost any other zenithal projection over a limited range.

See Calabretta & Greisen 2002, section 5.1.7.
"""
struct ZenithalPolynomial{N,T<:Real} <: AzimuthalProjection
    "Polynomial coefficients (p0, p1, p2, ...) for R(χ) = (180°/π)(p0 + p1χ + p2χ² + ...), with the colatitude χ = 90°-θ in radians (Eq. 68 of Calabretta & Greisen 2002). No defaults; must be supplied (p1=1 with all others 0 reduces this to the equidistant projection)"
    p::NTuple{N,T}

    function ZenithalPolynomial{N,T}(p::NTuple{N,T}) where {N,T<:Real}
        k = findlast(!iszero, p)
        k === nothing && error("ZenithalPolynomial: coefficients cannot all be zero")
        k >= 3 && p[2] <= 0 && error("ZenithalPolynomial: p1 must be positive when a higher-degree term is present")
        return new{N,T}(p)
    end
end
ZenithalPolynomial(p::Tuple{T,Vararg{T}}) where {T<:Real} = ZenithalPolynomial{length(p),T}(p)
ZenithalPolynomial(::Tuple{}) = error("ZenithalPolynomial: coefficients cannot all be zero")
ZenithalPolynomial(p::Tuple) = ZenithalPolynomial(promote(p...))

#  Zenithal polynomial projection from native to planar coordinates
function (f::project{<:ZenithalPolynomial})(native::NamedTuple)
    p = f.projection
    ϕ, θ = native.ϕ, native.θ
    χ  = deg2rad.(90 .- θ)
    R  = rad2deg(1).*evalpoly.(χ, Ref(p.p))
    x  =  R.*sind.(ϕ)
    y  = -R.*cosd.(ϕ)
    return (x=x, y=y)
end

#  Zenithal polynomial projection from planar to native coordinates
function (f::deproject{<:ZenithalPolynomial})(world::NamedTuple)
    p = f.projection
    x, y = world.x, world.y
    R  = sqrt.(x.*x .+ y.*y)./rad2deg(1)
    ϕ  = atand.(x, -y)

    χ  = map(R) do Ri
        χi = Ri
        for _ in 1:50
            resid = evalpoly(χi, p.p) - Ri
            df = evalpoly(χi, Base.tail(p.p).*ntuple(k -> k, length(p.p)-1))
            δ  = df == 0 ? zero(resid) : resid/df
            χi -= δ
            abs(δ) < 1e-12 && break
        end
        χi
    end
    θ  = 90 .- rad2deg.(χ)
    return (ϕ=ϕ, θ=θ)
end

"""
Zenithal equal-area projection: Lambert's azimuthal equal-area
projection, which preserves relative areas. Takes no additional parameters.

See Calabretta & Greisen 2002, section 5.1.8.
"""
struct ZenithalEqualArea <: AzimuthalProjection
end

#  Zenithal equal-area projection from native to planar coordinates
function (f::project{<:ZenithalEqualArea})(native::NamedTuple)
    ϕ, θ = native.ϕ, native.θ
    R  = rad2deg(1).*2 .*sind.((90 .- θ)./2)
    x  =  R.*sind.(ϕ)
    y  = -R.*cosd.(ϕ)
    return (x=x, y=y)
end

#  Zenithal equal-area projection from planar to native coordinates
function (f::deproject{<:ZenithalEqualArea})(world::NamedTuple)
    x, y = world.x, world.y
    R  = sqrt.(x.*x .+ y.*y)./rad2deg(1)
    ϕ  = atand.(x, -y)
    θ  = 90 .- 2 .*nanasind.(R./2)
    return (ϕ=ϕ, θ=θ)
end

"""
Airy projection: minimizes the mean-square error in radial scale over
a disk bounded by θb, making it well suited to imaging round fields of view.

See Calabretta & Greisen 2002, section 5.1.9.
"""
struct Airy{T<:Real} <: AzimuthalProjection
    "Native latitude of the bounding circle within which the error is minimized, in degrees. Default 90 (i.e. the whole sphere)"
    θb::T
end

"Radial function for the Airy projection"
function airyR(θ::Real, θb::Real)
    abs(θ) <= 90 || return oftype(float(θ), NaN)
    ξ  = deg2rad(90 - θ)/2
    ξb = deg2rad(90 - θb)/2
    term1 = ξ == 0 ? zero(ξ) : log(cos(ξ))/tan(ξ)
    #  (θb = 90° is the default: log(cos ξb)/tan²ξb is 0/0 at ξb = 0, and its limit is -1/2)
    term2 = (ξb == 0 ? -one(ξb)/2 : log(cos(ξb))/tan(ξb)^2) * tan(ξ)
    return -2*(term1 + term2)
end

#  Airy projection from native to planar coordinates
function (f::project{<:Airy})(native::NamedTuple)
    p = f.projection
    ϕ, θ = native.ϕ, native.θ
    R  = rad2deg(1).*airyR.(θ, p.θb)
    x  =  R.*sind.(ϕ)
    y  = -R.*cosd.(ϕ)
    return (x=x, y=y)
end

#  Airy projection from planar to native coordinates
function (f::deproject{<:Airy})(world::NamedTuple)
    p = f.projection
    x, y = world.x, world.y
    R  = sqrt.(x.*x .+ y.*y)./rad2deg(1)
    ϕ  = atand.(x, -y)

    # Bisection (airyR has no closed-form inverse). Exits as soon as fmid
    # converges to within tol rather than always spending all 60
    # iterations — a real, measured hot-path cost, since each iteration
    # calls airyR (log/tan) twice. 60 iterations is still the guaranteed
    # worst-case bound: bisection halves the bracket each time, so by then
    # the bracket width is far below any Float64-representable difference
    # for R's O(1) magnitude, and further iterations couldn't change `mid`.
    θ  = map(R) do Ri
        lo, hi = -90.0, 90.0
        flo = airyR(lo, p.θb) - Ri
        mid = (lo + hi)/2
        for _ in 1:60
            mid  = (lo + hi)/2
            fmid = airyR(mid, p.θb) - Ri
            abs(fmid) < 1e-12 && break
            if sign(fmid) == sign(flo)
                lo, flo = mid, fmid
            else
                hi = mid
            end
        end
        mid
    end
    return (ϕ=ϕ, θ=θ)
end
