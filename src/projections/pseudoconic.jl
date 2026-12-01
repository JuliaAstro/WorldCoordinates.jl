
"""
Pseudoconic projections: like conic projections, native parallels are
projected as circular arcs, but the arcs are not concentric and meridians
are curved rather than straight rays. As with pseudocylindrical projections,
the reference point is always the origin.
"""
abstract type PseudoconicProjection <: AbstractProjection end

"""
Bonne's equal-area projection: all parallels are projected as concentric*
equidistant arcs of their true length and true spacing (*concentric about
the pole, though not about the reference point), which is sufficient to
guarantee an equal-area projection. It is conformal at latitude θ1 and along
the central meridian.

See Calabretta & Greisen 2002, section 5.5.1.
"""
struct BonneEqualArea{T<:Real} <: PseudoconicProjection
    "Latitude at which the projection is conformal, in degrees. No default. At θ1=0 the formulæ are divergent and this reduces to the Sanson-Flamsteed projection"
    θ1::T
end

#  Bonne's equal-area projection from native to planar coordinates
function (f::project{<:BonneEqualArea})(native::NamedTuple)
    p = f.projection
    p.θ1 == 0 && return project(SansonFlamsteed())(native)

    ϕ, θ = native.ϕ, native.θ
    Rθ1 = rad2deg(1)*cotd(p.θ1)
    Y0  = Rθ1 + p.θ1
    Rθ  = Y0 .- θ
    Aφ  = rad2deg(1).*ϕ.*cosd.(θ)./Rθ
    x   =  Rθ.*sind.(Aφ)
    y   = -Rθ.*cosd.(Aφ) .+ Y0
    return (x=x, y=y)
end

#  Bonne's equal-area projection from planar to native coordinates
function (f::deproject{<:BonneEqualArea})(world::NamedTuple)
    p = f.projection
    p.θ1 == 0 && return deproject(SansonFlamsteed())(world)

    x, y = world.x, world.y
    Rθ1 = rad2deg(1)*cotd(p.θ1)
    Y0  = Rθ1 + p.θ1
    s   = sign(p.θ1)
    Rθ  = s.*sqrt.(x.*x .+ (Y0 .- y).^2)
    Aφ  = atand.(s.*x, s.*(Y0 .- y))
    θ   = Y0 .- Rθ
    c   = cosd.(θ)
    ϕ   = ifelse.(c .== 0, zero.(x), Aφ.*Rθ./ifelse.(c .== 0, one.(c), rad2deg(1).*c))
    return (ϕ=ϕ, θ=θ)
end

"""
Polyconic projection: each parallel is projected as a circular arc of its
true length and true curvature, as it would appear on a cone tangent to the
sphere at that latitude, so parallels are not concentric and only the
central meridian is straight.

See Calabretta & Greisen 2002, section 5.5.2.
"""
struct Polyconic <: PseudoconicProjection
end

#  Polyconic projection from native to planar coordinates
function (f::project{<:Polyconic})(native::NamedTuple)
    ϕ, θ = native.ϕ, native.θ
    Rθ    = rad2deg(1).*cotd.(θ)
    Aφ    = ϕ.*sind.(θ)
    atpole = θ .== 0
    x = ifelse.(atpole, ϕ, Rθ.*sind.(Aφ))
    y = ifelse.(atpole, zero.(θ), θ .+ Rθ.*(1 .- cosd.(Aφ)))
    return (x=x, y=y)
end

#  Solve x² - 2R0·cotd(θ)·(y-θ) + (y-θ)² = 0 for θ, the transcendental equation
#  relating a Polyconic projection's planar coordinates back to native latitude
#  (the equation has no closed-form solution in θ), for a single point. Squaring
#  during its derivation from the forward formulæ introduces an extraneous root
#  outside [-90°,90°], so this brackets the search to the (native-latitude-sign)
#  half of that range and bisects rather than using Newton's method, which can
#  converge to the spurious root instead.
function (f::deproject{<:Polyconic})(x::Real, y::Real; maxiter::Int=60)
    y == 0 && return (x, zero(y))

    # Exits as soon as fmid converges to within tol rather than always
    # spending all of maxiter iterations (a real, measured hot-path cost
    # otherwise — see the identical fix for Airy's deproject). 60
    # iterations is still the guaranteed worst-case bound: bisection
    # halves the bracket each time, so by then the bracket width is far
    # below any Float64-representable difference over this domain.
    fθ(θ) = x^2 - 2*rad2deg(1)*cotd(θ)*(y - θ) + (y - θ)^2
    lo, hi = y > 0 ? (1e-9, 90.0) : (-90.0, -1e-9)
    flo = fθ(lo)
    θ = (lo + hi)/2
    for _ in 1:maxiter
        θ  = (lo + hi)/2
        fmid = fθ(θ)
        abs(fmid) < 1e-12 && break
        if sign(fmid) == sign(flo)
            lo, flo = θ, fmid
        else
            hi = θ
        end
    end

    Rθ = rad2deg(1)*cotd(θ)
    # x = Rθ*sind(Aφ) and Rθ-(y-θ) = Rθ*cosd(Aφ), but Rθ<0 for θ<0, so (as in
    # the conic projections) both atand arguments need the same sign
    # correction or the recovered angle is off by 180°
    s  = sign(θ)
    Aφ = atand(s*x, s*(Rθ - (y - θ)))
    ϕ  = Aφ/sind(θ)
    return (ϕ, θ)
end

#  Polyconic projection from planar to native coordinates
function (f::deproject{<:Polyconic})(world::NamedTuple)
    x, y = world.x, world.y
    ϕ, θ = x isa AbstractVector ? elementwise(f, x, y) : f(x, y)
    return (ϕ=ϕ, θ=θ)
end
