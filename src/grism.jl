"""
Grism world coordinate function: relates wavelength λ to the
diffraction/refraction angle γ of a disperser (grating, prism, or grism),
via the grating interference equation combined with Snell's law of
refraction, linearized about a reference wavelength λr.

See Greisen et al. 2006, Sect. 5.1.1.
"""
struct Grism{T<:Real} <: AbstractTransform
    "Grating ruling density, in m⁻¹. Zero for a pure prism"
    G::T
    "Interference order. Zero for a pure prism"
    m::T
    "Angle of incidence of the light, in degrees"
    α::T
    "Index of refraction of the disperser material at the reference wavelength λr"
    nr::T
    "Derivative of the index of refraction with respect to wavelength at λr, in m⁻¹"
    n′r::T
    "Angle between the grating/prism normal and the dispersion plane, in degrees"
    ε::T
    "Reference wavelength about which the index of refraction is linearized, in m"
    λr::T
end
Grism(G::Real, m::Real, α::Real, nr::Real, n′r::Real, ε::Real, λr::Real) =
    Grism(promote(G, m, α, nr, n′r, ε, λr)...)

"""
Functor applying the grism equation: wavelength λ as a function of the
diffraction/refraction angle γ. Accepts either a scalar γ or a NamedTuple
`(γ=..,)`, returning `(λ=..,)` in the latter case. Registered with
`InverseFunctions.jl` so that `inverse(disperse(g)) == disperse_inv(g)`.

See Greisen et al. 2006, Sect. 5.1.1, Eq. (70).
"""
struct disperse{T<:Grism}
    transform::T
end
function (f::disperse)(γ::Real)
    g = f.transform
    return ((g.nr - g.n′r*g.λr)*sind(g.α) + sind(γ)) / (g.G*g.m/cosd(g.ε) - g.n′r*sind(g.α))
end
(f::disperse)(native::NamedTuple) = (λ=f(native.γ),)

"""
Functor applying the inverse grism equation: diffraction/refraction angle γ
as a function of wavelength λ. Accepts either a scalar λ or a NamedTuple
`(λ=..,)`, returning `(γ=..,)` in the latter case. Registered with
`InverseFunctions.jl` so that `inverse(disperse_inv(g)) == disperse(g)`.

See Greisen et al. 2006, Sect. 5.1.1, Eq. (84).
"""
struct disperse_inv{T<:Grism}
    transform::T
end
function (f::disperse_inv)(λ::Real)
    g = f.transform
    return asind(λ*(g.G*g.m/cosd(g.ε) - g.n′r*sind(g.α)) - (g.nr - g.n′r*g.λr)*sind(g.α))
end
(f::disperse_inv)(world::NamedTuple) = (γ=f(world.λ),)

inverse(f::disperse) = disperse_inv(f.transform)
inverse(f::disperse_inv) = disperse(f.transform)

outputkeys(::disperse) = (:λ,)
outputkeys(::disperse_inv) = (:γ,)

"""
Functor applying the grism axis relationship between the pixel-linear
intermediate coordinate `w` and the wavelength `λ` (vacuum, for a GRI
axis, or air, for GRA — whichever `g.λr` is expressed in), per Greisen
et al. 2006, Sect. 5.1.1-5.1.3, Eqs. (70), (72)-(83). Composes with
`redefine`/`derivative` (via `∘`) for a declared spectral type other than
wavelength itself: pass `dλdS = derivative(S, VacuumWavelen_or_AirWavelen,
value_at_r)`; the default `dλdS=1` covers the common case where the axis
is directly `WAVE-GRI`/`AWAV-GRA` (`S ≡ λ`). Registered with
`InverseFunctions.jl` so that `inverse(tilt(g,θ)) == tilt_inv(g,θ)`.
"""
struct tilt{G<:Grism, T<:Real}
    grism::G
    θ::T
    "Eq. (71): γ at the reference wavelength, disperse_inv(grism)(grism.λr)"
    γr::T
    "Eq. (81)-(82) collapsed via the chain rule: dΓ/dλ|r * dλdS"
    dΓdw::T
end

function tilt(g::Grism, θ::Real; dλdS::Real=1)
    γr = disperse_inv(g)(g.λr)
    dΓdλ = (g.G*g.m/cosd(g.ε) - g.n′r*sind(g.α)) / (cosd(γr)*cosd(θ)^2)
    θ2, γr2, dΓdw2 = promote(float(θ), float(γr), float(dΓdλ*dλdS))
    return tilt{typeof(g), typeof(θ2)}(g, θ2, γr2, dΓdw2)
end

function (f::tilt)(nt::NamedTuple)
    Γ = -tand(f.θ) + nt.w*f.dΓdw   # Eq. (77), Γr = -tanθ (Eq. 76)
    γ = atand(Γ) + f.γr + f.θ      # Eq. (83)
    return (λ = disperse(f.grism)(γ),)
end

"Inverse of `tilt`, wrapping the same precomputed constants."
struct tilt_inv{F<:tilt}
    forward::F
end

function (f::tilt_inv)(nt::NamedTuple)
    ft = f.forward
    γ = disperse_inv(ft.grism)(nt.λ)
    Γ = tand(γ - ft.γr - ft.θ)              # Eq. (75)
    return (w = (Γ + tand(ft.θ))/ft.dΓdw,)   # inverse of Eq. (77)
end

inverse(f::tilt) = tilt_inv(f)
inverse(f::tilt_inv) = f.forward

outputkeys(::tilt) = (:λ,)
outputkeys(::tilt_inv) = (:w,)
