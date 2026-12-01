
"""
Conic projections: the sphere is projected onto a cone whose axis coincides
with the polar axis and which is then unrolled, so native meridians become
uniformly spaced rays radiating from a single point and parallels become
concentric circular arcs. Two standard parallels, at latitudes θa-η and
θa+η, are projected at their true length; the reference point (native
longitude 0) lies on the parallel midway between them, at latitude θa.
"""
abstract type ConicProjection <: AbstractProjection end

"Cone constant: the apical half-angle of the unrolled cone, as a fraction of a full turn"
coneconstant(p::ConicProjection) = error("coneconstant not implemented for $(typeof(p))")

"Radius, in the plane of projection, of the arc traced out by native latitude θ"
radius(p::ConicProjection, θ::Real) = error("radius not implemented for $(typeof(p))")

"Native latitude whose arc has the given radius in the plane of projection"
colatitude(p::ConicProjection, Rθ::Real) = error("colatitude not implemented for $(typeof(p))")

"y-offset applied so that the reference point (native longitude 0, latitude θa) maps to the origin"
Y0(p::ConicProjection) = radius(p, p.θa)

#  Conic projection from native to planar coordinates
function (f::project{<:ConicProjection})(native::NamedTuple)
    p = f.projection
    ϕ, θ = native.ϕ, native.θ
    C = coneconstant(p)
    R = radius.(Ref(p), θ)
    x =  R.*sind.(C.*ϕ)
    y = -R.*cosd.(C.*ϕ) .+ Y0(p)
    return (x=x, y=y)
end

#  Conic projection from planar to native coordinates
function (f::deproject{<:ConicProjection})(world::NamedTuple)
    p = f.projection
    x, y = world.x, world.y
    C  = coneconstant(p)
    y0 = Y0(p)
    s  = sign(p.θa)
    R  = s.*sqrt.(x.*x .+ (y0 .- y).^2)
    # x = R*sind(Aφ) and y0-y = R*cosd(Aφ) for the *signed* R above (negative
    # for a southern cone), so both arguments need the same sign correction
    # before atand, or the recovered angle is off by 180°
    ϕ  = atand.(s.*x, s.*(y0 .- y))./C
    θ  = colatitude.(Ref(p), R)
    return (ϕ=ϕ, θ=θ)
end

"""
Conic perspective projection: the sphere is projected onto a cone from a
point at its apex, the cone secant to (or, for a single standard parallel,
tangent to) the sphere at the standard parallels.

See Calabretta & Greisen 2002, section 5.4.1.
"""
struct ConicPerspective{T<:Real} <: ConicProjection
    "Latitude midway between the two standard parallels, in degrees. No default"
    θa::T
    "Half the angular separation of the two standard parallels, in degrees. Default 0 (a single standard parallel, the cone tangent to the sphere there)"
    η::T
end
ConicPerspective(θa::Real, η::Real) = ConicPerspective(promote(θa, η)...)

coneconstant(p::ConicPerspective) = sind(p.θa)

function radius(p::ConicPerspective, θ::Real)
    #  the parallels that are 90° or more from the parallel of the cone have no place in the plane (WCSLIB has them invalid)
    return abs(θ - p.θa) < 90 - 1e-9 ? rad2deg(1)*cosd(p.η)*(cotd(p.θa) - tand(θ - p.θa)) : oftype(float(θ), NaN)
end

function colatitude(p::ConicPerspective, Rθ::Real)
    return p.θa + atand(cotd(p.θa) - Rθ/(rad2deg(1)*cosd(p.η)))
end

"""
Conic equal-area projection: the standard parallels are projected as
concentric arcs of their true length, separated so that the area between
them equals the corresponding area on the sphere, which is sufficient to
make the whole projection equal-area.

See Calabretta & Greisen 2002, section 5.4.2.
"""
struct ConicEqualArea{T<:Real} <: ConicProjection
    "Latitude midway between the two standard parallels, in degrees. No default"
    θa::T
    "Half the angular separation of the two standard parallels, in degrees. Default 0 (a single standard parallel)"
    η::T
end
ConicEqualArea(θa::Real, η::Real) = ConicEqualArea(promote(θa, η)...)

"Twice the cone constant of an equal-area conic projection"
gamma(p::ConicEqualArea) = 2*sind(p.θa)*cosd(p.η)

coneconstant(p::ConicEqualArea) = gamma(p)/2

function radius(p::ConicEqualArea, θ::Real)
    γ = gamma(p)
    s1s2 = sind(p.θa)^2 - sind(p.η)^2
    return 2*rad2deg(1)/γ*sqrt(1 + s1s2 - γ*sind(θ))
end

function colatitude(p::ConicEqualArea, Rθ::Real)
    γ = gamma(p)
    s1s2 = sind(p.θa)^2 - sind(p.η)^2
    return nanasind((1 + s1s2)/γ - γ*(Rθ/(2*rad2deg(1)))^2)
end

"""
Conic equidistant projection: the standard parallels are projected at their
true length and true separation, and the other parallels are then drawn as
concentric arcs spaced at their true distance from the standard parallels.

See Calabretta & Greisen 2002, section 5.4.3.
"""
struct ConicEquidistant{T<:Real} <: ConicProjection
    "Latitude midway between the two standard parallels, in degrees. No default"
    θa::T
    "Half the angular separation of the two standard parallels, in degrees. Default 0 (a single standard parallel)"
    η::T
end
ConicEquidistant(θa::Real, η::Real) = ConicEquidistant(promote(θa, η)...)

"""
sind(η)/η and η·cotd(η), for η measured in degrees. Both are removable
singularities at η=0 (a single standard parallel): since d/dη sind(η) = 1/rad2deg(1)
at η=0, the respective limits are 1/rad2deg(1) and rad2deg(1) rather than the values
(1 and 1) that the same expressions would have for η in radians.
"""
sincdeg(η::Real) = η == 0 ? 1/rad2deg(1) : sind(η)/η
coscotdeg(η::Real) = η == 0 ? rad2deg(1) : η*cotd(η)

coneconstant(p::ConicEquidistant) = rad2deg(1)*sind(p.θa)*sincdeg(p.η)

function radius(p::ConicEquidistant, θ::Real)
    return p.θa - θ + coscotdeg(p.η)*cotd(p.θa)
end

function colatitude(p::ConicEquidistant, Rθ::Real)
    return p.θa + Y0(p) - Rθ
end

"""
Conic orthomorphic projection: Lambert's conformal conic projection, the
unique conic projection that preserves angles (and hence local shape).

See Calabretta & Greisen 2002, section 5.4.4.
"""
struct ConicOrthomorphic{T<:Real} <: ConicProjection
    "Latitude midway between the two standard parallels, in degrees. No default"
    θa::T
    "Half the angular separation of the two standard parallels, in degrees. Default 0 (a single standard parallel)"
    η::T
    "Cone constant, cached at construction: both this and `S` need `log`/several `cosd`/`ψvar` calls to
    compute, and `radius`/`colatitude` are each called once per point by the generic
    `project`/`deproject{<:ConicProjection}` methods, and `Y0` a further time per call — recomputing from
    `θa`/`η` on every one of those would repeat the same expensive calls redundantly"
    C::T
    "Scale factor, cached for the same reason as `C`"
    S::T
end
function ConicOrthomorphic(θa::Real, η::Real)
    θa, η = promote(θa, η)
    C = if η == 0
        sind(θa)
    else
        θ1, θ2 = θa - η, θa + η
        log(cosd(θ1)/cosd(θ2))/log(ψvar(θ1)/ψvar(θ2))
    end
    θ1 = θa - η
    S = rad2deg(1)*cosd(θ1)/(C*ψvar(θ1)^C)
    return ConicOrthomorphic(θa, η, C, S)
end

"tan((90°-θ)/2), the variable in terms of which the conformal conic's radius is a simple power law"
ψvar(θ::Real) = tand((90 - θ)/2)

coneconstant(p::ConicOrthomorphic) = p.C

"Scale factor relating tan((90°-θ)/2) to the radius of a conformal conic projection"
scale(p::ConicOrthomorphic) = p.S

radius(p::ConicOrthomorphic, θ::Real) = abs(θ) <= 90 ? scale(p)*ψvar(θ)^coneconstant(p) : oftype(float(θ), NaN)

function colatitude(p::ConicOrthomorphic, Rθ::Real)
    return 90 - 2*atand((Rθ/scale(p))^(1/coneconstant(p)))
end
