
"""
Cylindrical projections: the sphere is projected onto a cylinder whose axis
coincides with the polar axis, which is then unrolled. Native meridians and
parallels map onto a rectangular grid: x depends only on longitude and y only
on latitude.
"""
abstract type CylindricalProjection <: AbstractProjection end

"""
Cylindrical perspective projection: the sphere is projected onto a cylinder
of radius λ (in spherical radii) from a point on the equatorial plane at
distance μ (in spherical radii) from the center, on the side opposite the
cylinder.

See Calabretta & Greisen 2002, section 5.2.1.
"""
struct CylindricalPerspective{T<:Real} <: CylindricalProjection
    "Distance of the point of projection from the center of the sphere, in spherical radii. Default 1"
    μ::T
    "Radius of the cylinder, in spherical radii. Default 1"
    λ::T

    function CylindricalPerspective{T}(μ::T, λ::T) where T<:Real
        λ == 0 && error("CylindricalPerspective: λ = 0 gives a degenerate (zero-radius) cylinder")
        μ + λ == 0 && error("CylindricalPerspective: μ + λ = 0 gives a divergent projection")
        return new{T}(μ, λ)
    end
end
CylindricalPerspective(μ::T, λ::T) where T<:Real = CylindricalPerspective{T}(μ, λ)
CylindricalPerspective(μ::Real, λ::Real) = CylindricalPerspective(promote(μ, λ)...)

#  Cylindrical perspective projection from native to planar coordinates
function (f::project{<:CylindricalPerspective})(native::NamedTuple)
    p = f.projection
    ϕ, θ = native.ϕ, native.θ
    x = p.λ.*ϕ
    y = rad2deg(1)*(p.μ + p.λ).*sind.(θ)./(p.μ .+ cosd.(θ))
    return (x=x, y=y)
end

#  Cylindrical perspective projection from planar to native coordinates
function (f::deproject{<:CylindricalPerspective})(world::NamedTuple)
    p = f.projection
    x, y = world.x, world.y
    ϕ = x./p.λ
    k = y./(rad2deg(1)*(p.μ + p.λ))
    θ = atand.(k, 1) .+ nanasind.(k.*p.μ./sqrt.(k.^2 .+ 1))
    return (ϕ=ϕ, θ=θ)
end

"""
Cylindrical equal-area projection: the special case of the cylindrical
perspective projection with the point of projection infinitely distant, so
that the projection is by parallel rays perpendicular to the cylinder's axis.

See Calabretta & Greisen 2002, section 5.2.2.
"""
struct CylindricalEqualArea{T<:Real} <: CylindricalProjection
    "Radius of the cylinder, in spherical radii. Default 1 (this is conformal at latitudes ±45°; other values of λ trade conformality at other latitudes for less distortion elsewhere)"
    λ::T

    function CylindricalEqualArea{T}(λ::T) where T<:Real
        (λ <= 0 || λ > 1) && error("CylindricalEqualArea: λ must satisfy 0 < λ ≤ 1")
        return new{T}(λ)
    end
end
CylindricalEqualArea(λ::Real) = CylindricalEqualArea{typeof(λ)}(λ)

#  Cylindrical equal-area projection from native to planar coordinates
function (f::project{<:CylindricalEqualArea})(native::NamedTuple)
    p = f.projection
    ϕ, θ = native.ϕ, native.θ
    x = ϕ
    y = rad2deg(1).*sind.(θ)./p.λ
    return (x=x, y=y)
end

#  Cylindrical equal-area projection from planar to native coordinates
function (f::deproject{<:CylindricalEqualArea})(world::NamedTuple)
    p = f.projection
    x, y = world.x, world.y
    ϕ = x
    θ = nanasind.(p.λ.*y./rad2deg(1))
    return (ϕ=ϕ, θ=θ)
end

"""
Plate carrée projection: longitude and latitude are mapped directly onto a
rectangular grid with no scaling at all. Takes no additional parameters.

See Calabretta & Greisen 2002, section 5.2.3.
"""
struct PlateCarree <: CylindricalProjection
end

#  Plate carrée projection from native to planar coordinates
function (f::project{<:PlateCarree})(native::NamedTuple)
    return (x=native.ϕ, y=native.θ)
end

#  Plate carrée projection from planar to native coordinates
function (f::deproject{<:PlateCarree})(world::NamedTuple)
    return (ϕ=world.x, θ=world.y)
end

"""
Mercator projection: the unique cylindrical projection that is conformal,
so that a line of constant bearing is projected as a straight line. Takes no
additional parameters.

See Calabretta & Greisen 2002, section 5.2.4.
"""
struct Mercator <: CylindricalProjection
end

#  Mercator projection from native to planar coordinates
function (f::project{<:Mercator})(native::NamedTuple)
    ϕ, θ = native.ϕ, native.θ
    x = ϕ
    y = ifelse.(abs.(θ) .<= 90, rad2deg(1).*log.(max.(tand.(45 .+ θ./2), 0)), NaN)
    return (x=x, y=y)
end

#  Mercator projection from planar to native coordinates
function (f::deproject{<:Mercator})(world::NamedTuple)
    x, y = world.x, world.y
    ϕ = x
    θ = 2 .*atand.(exp.(y./rad2deg(1))) .- 90
    return (ϕ=ϕ, θ=θ)
end
