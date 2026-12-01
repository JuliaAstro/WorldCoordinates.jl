
"""
Pseudocylindrical projections: like cylindrical projections, meridians and
parallels are mapped onto a plane with the native pole coincident with the
polar axis, but parallels are projected at diminishing length towards the
poles to reduce distortion there, so meridians are curved rather than
straight. The reference point is always the origin.
"""
abstract type PseudocylindricalProjection <: AbstractProjection end

"""
Sanson-Flamsteed projection: parallels are equispaced and projected at their
true length, which makes this an equal-area projection. Takes no parameters.

See Calabretta & Greisen 2002, section 5.3.1.
"""
struct SansonFlamsteed <: PseudocylindricalProjection
end

#  Sanson-Flamsteed projection from native to planar coordinates
function (f::project{<:SansonFlamsteed})(native::NamedTuple)
    ϕ, θ = native.ϕ, native.θ
    x = ϕ.*cosd.(θ)
    y = θ
    return (x=x, y=y)
end

#  Sanson-Flamsteed projection from planar to native coordinates
function (f::deproject{<:SansonFlamsteed})(world::NamedTuple)
    x, y = world.x, world.y
    θ = y
    c = cosd.(θ)
    ϕ = ifelse.(c .== 0, zero.(x), x./ifelse.(c .== 0, one.(c), c))
    return (ϕ=ϕ, θ=θ)
end

"""
Parabolic projection: meridians are projected as parabolic arcs that
intersect the poles and correctly divide the equator, and parallels are
spaced to make it an equal-area projection. Takes no parameters.

See Calabretta & Greisen 2002, section 5.3.2.
"""
struct Parabolic <: PseudocylindricalProjection
end

#  Parabolic projection from native to planar coordinates
function (f::project{<:Parabolic})(native::NamedTuple)
    ϕ, θ = native.ϕ, native.θ
    x = ϕ.*(2 .*cosd.(2 .*θ./3) .- 1)
    y = 180 .*sind.(θ./3)
    return (x=x, y=y)
end

#  Parabolic projection from planar to native coordinates
function (f::deproject{<:Parabolic})(world::NamedTuple)
    x, y = world.x, world.y
    θ = 3 .*nanasind.(y./180)
    # 2cos(2θ/3)-1 = 1-4sin²(θ/3) = 1-4(y/R0)², which vanishes only at the poles,
    # where x also vanishes, so 0/0 is resolved to ϕ=0 by convention
    d = 1 .- 4 .*(y./180).^2
    ϕ = ifelse.(d .== 0, zero.(x), x./ifelse.(d .== 0, one.(d), d))
    return (ϕ=ϕ, θ=θ)
end

"""
Mollweide projection: meridians are projected as ellipses that correctly
divide the equator, and parallels are spaced to make it an equal-area
projection. Takes no parameters.

See Calabretta & Greisen 2002, section 5.3.3.
"""
struct Mollweide <: PseudocylindricalProjection
end

"""
Auxiliary angle γ (in radians) solving 2γ+sin(2γ)=π·sind(θ), used by the
Mollweide projection to space its parallels for equal area.
"""
function mollweideauxiliary(θ::Real)
    γ = deg2rad(θ)
    for _ in 1:50
        f  = 2γ + sin(2γ) - π*sind(θ)
        df = 2 + 2*cos(2γ)
        δ  = df == 0 ? zero(f) : f/df
        γ -= δ
        abs(δ) < 1e-14 && break
    end
    return γ
end

#  Mollweide projection from native to planar coordinates
function (f::project{<:Mollweide})(native::NamedTuple)
    ϕ, θ = native.ϕ, native.θ
    γ = mollweideauxiliary.(θ)
    x = (2*sqrt(2)/π).*ϕ.*cos.(γ)
    y = sqrt(2)*rad2deg(1).*sin.(γ)
    return (x=x, y=y)
end

#  Mollweide projection from planar to native coordinates
function (f::deproject{<:Mollweide})(world::NamedTuple)
    x, y = world.x, world.y
    γ = nanasin.(y./(sqrt(2)*rad2deg(1)))
    θ = nanasind.(clamp.((2 .*γ .+ sin.(2 .*γ))./π, -1, 1))
    c = cos.(γ)
    ϕ = ifelse.(c .== 0, zero.(x), π.*x./ifelse.(c .== 0, one.(c), 2*sqrt(2).*c))
    return (ϕ=ϕ, θ=θ)
end

"""
Hammer-Aitoff projection: developed from the equatorial case of the zenithal
equal-area projection by doubling the equatorial scale and longitude
coverage, so that the whole sphere is mapped while preserving the equal-area
property (though the equator is not evenly divided). Takes no parameters.

See Calabretta & Greisen 2002, section 5.3.4.
"""
struct HammerAitoff <: PseudocylindricalProjection
end

#  Hammer-Aitoff projection from native to planar coordinates
function (f::project{<:HammerAitoff})(native::NamedTuple)
    ϕ, θ = native.ϕ, native.θ
    γ = rad2deg(1).*sqrt.(2 ./(1 .+ cosd.(θ).*cosd.(ϕ./2)))
    x = 2 .*γ.*cosd.(θ).*sind.(ϕ./2)
    y = γ.*sind.(θ)
    return (x=x, y=y)
end

#  Hammer-Aitoff projection from planar to native coordinates
function (f::deproject{<:HammerAitoff})(world::NamedTuple)
    x, y = world.x, world.y
    R0 = rad2deg(1)
    Z² = 1 .- (x./(4*R0)).^2 .- (y./(2*R0)).^2
    #  the points of the outline of the sphere are those of Z² of 1/2 or more (Eq. 109)
    Z  = ifelse.(Z² .>= 0.5 - 1e-12, sqrt.(max.(Z², 0)), NaN)
    ϕ  = 2 .*atand.(Z.*x./(2*R0), 2 .*Z.^2 .- 1)
    θ  = nanasind.(Z.*y./R0)
    return (ϕ=ϕ, θ=θ)
end
