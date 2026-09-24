"""
Spectral coordinate types used by the non-linear spectral algorithms of
Greisen, Calabretta, Valdes & Allen 2006 (FITS WCS Paper III), Table 1.
"""
abstract type SpectralType end

"Frequency, ν, in Hz"
struct Frequency <: SpectralType end

"Vacuum wavelength, λ, in m"
struct VacuumWavelen <: SpectralType end

"Air wavelength, λₐ, in m"
struct AirWavelen <: SpectralType end

"Apparent radial velocity, v, in m/s"
struct RadialVelocity <: SpectralType end

"Radio velocity, V, in m/s"
struct RadioVelocity <: SpectralType end

"Energy, E, in J"
struct Energy <: SpectralType end

"Wavenumber, κ, in m⁻¹"
struct Wavenumber <: SpectralType end

"Optical velocity, Z, in m/s"
struct OpticalVelocity <: SpectralType end

"Redshift, z, unitless"
struct Redshift <: SpectralType end

"Beta factor, β = v/c, unitless"
struct Beta <: SpectralType end

"Canonical field-name symbol for a spectral coordinate type's physical value, used by `redefine`'s NamedTuple call operator."
spectralsymbol(::Type{Frequency}) = :ν
spectralsymbol(::Type{VacuumWavelen}) = :λ
spectralsymbol(::Type{AirWavelen}) = :λₐ
spectralsymbol(::Type{RadialVelocity}) = :v
spectralsymbol(::Type{RadioVelocity}) = :V
spectralsymbol(::Type{Energy}) = :E
spectralsymbol(::Type{Wavenumber}) = :κ
spectralsymbol(::Type{OpticalVelocity}) = :Z
spectralsymbol(::Type{Redshift}) = :z
spectralsymbol(::Type{Beta}) = :β

"""
Index of refraction of dry air at standard temperature and pressure, as a
function of vacuum or air wavelength `λ` in meters (the two are close enough
that either may be used, per the discussion following Eq. (67)).

See Greisen et al. 2006, Sect. 4, Eq. (65) (International Union of Geodesy
and Geophysics 1999).
"""
n_air(λ::Real) = oftype(λ, 1 + REFRACTION_SCALE*REFRACTION_AIR(1/(λ*1e6)^2))

"""
Functor applying a spectral coordinate conversion from `From` to `To`,
following the non-linear algorithms of Greisen et al. 2006, Table 2 (all
except the detector-dispersion algorithms GRI/GRA and the table-lookup
algorithm TAB), for use with `∘`/`|>`. Takes/returns a NamedTuple keyed by
each type's canonical symbol (see `spectralsymbol`), e.g.
`redefine(Frequency, VacuumWavelen)((ν=1e14,)) == (λ=..,)`. `rest` supplies
the rest frequency/wavelength required by conversions that need one (e.g.
`redefine(Frequency, RadialVelocity, ν0)`); omit it otherwise. Registered
with `InverseFunctions.jl` so that `inverse(redefine(From,To)) ==
redefine(To,From)` (carrying the same `rest`, if any) — this holds
regardless of how each direction's call operator is implemented, so it's
declared once, generically, below, rather than once per pair.
"""
struct redefine{From<:SpectralType, To<:SpectralType, R<:Union{Real,Nothing}}
    rest::R
end
redefine(::Type{From}, ::Type{To}) where {From<:SpectralType,To<:SpectralType} =
    redefine{From,To,Nothing}(nothing)
function redefine(::Type{From}, ::Type{To}, rest::Real) where {From<:SpectralType,To<:SpectralType}
    rest == 0 && error("redefine($From, $To, rest): rest frequency/wavelength cannot be zero")
    return redefine{From,To,typeof(rest)}(rest)
end

inverse(f::redefine{From,To}) where {From,To} = redefine{To,From,typeof(f.rest)}(f.rest)

outputkeys(::redefine{From,To}) where {From,To} = (spectralsymbol(To),)

"Frequency to vacuum wavelength: λ = c/ν. See Greisen et al. 2006, Table 3, Eq. (10)."
function (f::redefine{Frequency,VacuumWavelen})(nt::NamedTuple)
    nt.ν == 0 && error("redefine(Frequency, VacuumWavelen): ν = 0 is not a valid frequency")
    return (λ = SPEED_OF_LIGHT/nt.ν,)
end

"Vacuum wavelength to frequency: ν = c/λ. See Greisen et al. 2006, Table 3, Eq. (6)."
function (f::redefine{VacuumWavelen,Frequency})(nt::NamedTuple)
    nt.λ == 0 && error("redefine(VacuumWavelen, Frequency): λ = 0 is not a valid wavelength")
    return (ν = SPEED_OF_LIGHT/nt.λ,)
end

"""
Frequency to apparent radial velocity, given rest frequency `ν0` (as `f.rest`):
v = c(ν0²-ν²)/(ν0²+ν²). See Greisen et al. 2006, Table 3, Eq. (14).
"""
function (f::redefine{Frequency,RadialVelocity})(nt::NamedTuple)
    ν0, ν = f.rest, nt.ν
    return (v = SPEED_OF_LIGHT*(ν0^2 - ν^2)/(ν0^2 + ν^2),)
end

"""
Apparent radial velocity to frequency, given rest frequency `ν0`:
ν = ν0(c-v)/√(c²-v²). See Greisen et al. 2006, Table 3, Eq. (8).
"""
function (f::redefine{RadialVelocity,Frequency})(nt::NamedTuple)
    ν0, v = f.rest, nt.v
    abs(v) == SPEED_OF_LIGHT && error("redefine(RadialVelocity, Frequency): v = ±c is not a valid apparent radial velocity")
    return (ν = ν0*(SPEED_OF_LIGHT - v)/sqrt(SPEED_OF_LIGHT^2 - v^2),)
end

"""
Vacuum wavelength to apparent radial velocity, given rest wavelength `λ0`:
v = c(λ²-λ0²)/(λ²+λ0²). See Greisen et al. 2006, Table 3, Eq. (16).
"""
function (f::redefine{VacuumWavelen,RadialVelocity})(nt::NamedTuple)
    λ0, λ = f.rest, nt.λ
    return (v = SPEED_OF_LIGHT*(λ^2 - λ0^2)/(λ^2 + λ0^2),)
end

"""
Apparent radial velocity to vacuum wavelength, given rest wavelength `λ0`:
λ = λ0(c+v)/√(c²-v²). See Greisen et al. 2006, Table 3, Eq. (12).
"""
function (f::redefine{RadialVelocity,VacuumWavelen})(nt::NamedTuple)
    λ0, v = f.rest, nt.v
    abs(v) == SPEED_OF_LIGHT && error("redefine(RadialVelocity, VacuumWavelen): v = ±c is not a valid apparent radial velocity")
    return (λ = λ0*(SPEED_OF_LIGHT + v)/sqrt(SPEED_OF_LIGHT^2 - v^2),)
end

"Vacuum wavelength to air wavelength: λₐ = λ/n(λ). See Greisen et al. 2006, Sect. 4, Eq. (67)."
(f::redefine{VacuumWavelen,AirWavelen})(nt::NamedTuple) = (λₐ = nt.λ/n_air(nt.λ),)

"Air wavelength to vacuum wavelength: λ = n(λₐ)λₐ. See Greisen et al. 2006, Sect. 4, Eq. (64)."
(f::redefine{AirWavelen,VacuumWavelen})(nt::NamedTuple) = (λ = n_air(nt.λₐ)*nt.λₐ,)

"""
Frequency to air wavelength, chained through vacuum wavelength since the
air-wavelength relation is defined only in terms of wavelength.
See Greisen et al. 2006, Sect. 4.
"""
(f::redefine{Frequency,AirWavelen})(nt::NamedTuple) =
    (redefine(VacuumWavelen, AirWavelen) ∘ redefine(Frequency, VacuumWavelen))(nt)

"Air wavelength to frequency, chained through vacuum wavelength."
(f::redefine{AirWavelen,Frequency})(nt::NamedTuple) =
    (redefine(VacuumWavelen, Frequency) ∘ redefine(AirWavelen, VacuumWavelen))(nt)

"""
Apparent radial velocity to air wavelength, given rest wavelength `λ0`,
chained through vacuum wavelength.
"""
(f::redefine{RadialVelocity,AirWavelen})(nt::NamedTuple) =
    (redefine(VacuumWavelen, AirWavelen) ∘ redefine(RadialVelocity, VacuumWavelen, f.rest))(nt)

"""
Air wavelength to apparent radial velocity, given rest wavelength `λ0`,
chained through vacuum wavelength.
"""
(f::redefine{AirWavelen,RadialVelocity})(nt::NamedTuple) =
    (redefine(VacuumWavelen, RadialVelocity, f.rest) ∘ redefine(AirWavelen, VacuumWavelen))(nt)

"Radio velocity to frequency, given rest frequency `ν0`: ν = ν0(1-V/c). See Greisen et al. 2006, Table 4, Eq. (18)."
function (f::redefine{RadioVelocity,Frequency})(nt::NamedTuple)
    ν0, V = f.rest, nt.V
    return (ν = ν0*(1 - V/SPEED_OF_LIGHT),)
end

"Frequency to radio velocity, given rest frequency `ν0`: V = c(ν0-ν)/ν0. See Greisen et al. 2006, Table 4, Eq. (20)."
function (f::redefine{Frequency,RadioVelocity})(nt::NamedTuple)
    ν0, ν = f.rest, nt.ν
    return (V = SPEED_OF_LIGHT*(ν0 - ν)/ν0,)
end

"Energy to frequency: ν = E/h. See Greisen et al. 2006, Table 4, Eq. (22)."
(f::redefine{Energy,Frequency})(nt::NamedTuple) = (ν = nt.E/PLANCK_CONSTANT,)

"Frequency to energy: E = hν. See Greisen et al. 2006, Table 4, Eq. (24)."
(f::redefine{Frequency,Energy})(nt::NamedTuple) = (E = PLANCK_CONSTANT*nt.ν,)

"Wavenumber to frequency: ν = cκ. See Greisen et al. 2006, Table 4, Eq. (26)."
(f::redefine{Wavenumber,Frequency})(nt::NamedTuple) = (ν = SPEED_OF_LIGHT*nt.κ,)

"Frequency to wavenumber: κ = ν/c. See Greisen et al. 2006, Table 4, Eq. (28)."
(f::redefine{Frequency,Wavenumber})(nt::NamedTuple) = (κ = nt.ν/SPEED_OF_LIGHT,)

"Optical velocity to vacuum wavelength, given rest wavelength `λ0`: λ = λ0(1+Z/c). See Greisen et al. 2006, Table 4, Eq. (30)."
function (f::redefine{OpticalVelocity,VacuumWavelen})(nt::NamedTuple)
    λ0, Z = f.rest, nt.Z
    return (λ = λ0*(1 + Z/SPEED_OF_LIGHT),)
end

"Vacuum wavelength to optical velocity, given rest wavelength `λ0`: Z = c(λ-λ0)/λ0. See Greisen et al. 2006, Table 4, Eq. (32)."
function (f::redefine{VacuumWavelen,OpticalVelocity})(nt::NamedTuple)
    λ0, λ = f.rest, nt.λ
    return (Z = SPEED_OF_LIGHT*(λ - λ0)/λ0,)
end

"Redshift to vacuum wavelength, given rest wavelength `λ0`: λ = λ0(1+z). See Greisen et al. 2006, Table 4, Eq. (34)."
function (f::redefine{Redshift,VacuumWavelen})(nt::NamedTuple)
    λ0, z = f.rest, nt.z
    return (λ = λ0*(1 + z),)
end

"Vacuum wavelength to redshift, given rest wavelength `λ0`: z = (λ-λ0)/λ0. See Greisen et al. 2006, Table 4, Eq. (36)."
function (f::redefine{VacuumWavelen,Redshift})(nt::NamedTuple)
    λ0, λ = f.rest, nt.λ
    return (z = (λ - λ0)/λ0,)
end

"Beta factor to apparent radial velocity: v = cβ. See Greisen et al. 2006, Table 4, Eq. (38)."
(f::redefine{Beta,RadialVelocity})(nt::NamedTuple) = (v = SPEED_OF_LIGHT*nt.β,)

"Apparent radial velocity to beta factor: β = v/c. See Greisen et al. 2006, Table 4, Eq. (40)."
(f::redefine{RadialVelocity,Beta})(nt::NamedTuple) = (β = nt.v/SPEED_OF_LIGHT,)

"""
Derivative of a spectral coordinate conversion, for use in chain-rule
computations, following Greisen et al. 2006, Tables 3 and 4. Arguments match
the corresponding `redefine` functor's type parameters: the first two select
the initial and final spectral types, and the third is the value of the
initial type at which the derivative is evaluated (with a rest frequency or
wavelength as a fourth argument where `redefine` also requires one).
"""
function derivative end

"dν/dλ = -c/λ². See Greisen et al. 2006, Table 3, Eq. (7)."
derivative(::Type{VacuumWavelen}, ::Type{Frequency}, λ::Real) = -SPEED_OF_LIGHT/λ^2

"dλ/dν = -c/ν². See Greisen et al. 2006, Table 3, Eq. (11)."
derivative(::Type{Frequency}, ::Type{VacuumWavelen}, ν::Real) = -SPEED_OF_LIGHT/ν^2

"dν/dv = -cν0/((c+v)√(c²-v²)), given rest frequency `ν0`. See Greisen et al. 2006, Table 3, Eq. (9)."
derivative(::Type{RadialVelocity}, ::Type{Frequency}, v::Real, ν0::Real) =
    -SPEED_OF_LIGHT*ν0/((SPEED_OF_LIGHT + v)*sqrt(SPEED_OF_LIGHT^2 - v^2))

"dv/dν = -4cνν0²/(ν²+ν0²)², given rest frequency `ν0`. See Greisen et al. 2006, Table 3, Eq. (15)."
derivative(::Type{Frequency}, ::Type{RadialVelocity}, ν::Real, ν0::Real) =
    -4*SPEED_OF_LIGHT*ν*ν0^2/(ν^2 + ν0^2)^2

"dλ/dv = cλ0/((c-v)√(c²-v²)), given rest wavelength `λ0`. See Greisen et al. 2006, Table 3, Eq. (13)."
derivative(::Type{RadialVelocity}, ::Type{VacuumWavelen}, v::Real, λ0::Real) =
    SPEED_OF_LIGHT*λ0/((SPEED_OF_LIGHT - v)*sqrt(SPEED_OF_LIGHT^2 - v^2))

"dv/dλ = 4cλλ0²/(λ²+λ0²)², given rest wavelength `λ0`. See Greisen et al. 2006, Table 3, Eq. (17)."
derivative(::Type{VacuumWavelen}, ::Type{RadialVelocity}, λ::Real, λ0::Real) =
    4*SPEED_OF_LIGHT*λ*λ0^2/(λ^2 + λ0^2)^2

"""
dλₐ/dλ, the exact derivative of λₐ = λ/n(λ) (Eq. (67)). See Greisen et al.
2006, Sect. 4.
"""
function derivative(::Type{VacuumWavelen}, ::Type{AirWavelen}, λ::Real)
    χ = 1/(λ*1e6)^2
    n = n_air(λ)
    dndχ = Polynomials.derivative(REFRACTION_AIR)(χ)
    return (n + 2*REFRACTION_SCALE*χ*dndχ)/n^2
end

"""
dλ/dλₐ = 1 + 1e-6(287.6155 - 1.62887/λₐ² - 0.0408/λₐ⁴), the derivative of
the approximate relation λ ≈ n(λₐ)λₐ (Eq. (64)). See Greisen et al. 2006,
Sect. 4, Eq. (66).
"""
function derivative(::Type{AirWavelen}, ::Type{VacuumWavelen}, λa::Real)
    χ = 1/(λa*1e6)^2
    n = n_air(λa)
    dndχ = Polynomials.derivative(REFRACTION_AIR)(χ)
    return n - 2*REFRACTION_SCALE*χ*dndχ
end

"dν/dV = -ν0/c, given rest frequency `ν0`. See Greisen et al. 2006, Table 4, Eq. (19)."
derivative(::Type{RadioVelocity}, ::Type{Frequency}, V::Real, ν0::Real) = -ν0/SPEED_OF_LIGHT

"dV/dν = -c/ν0, given rest frequency `ν0`. See Greisen et al. 2006, Table 4, Eq. (21)."
derivative(::Type{Frequency}, ::Type{RadioVelocity}, ν::Real, ν0::Real) = -SPEED_OF_LIGHT/ν0

"dν/dE = 1/h. See Greisen et al. 2006, Table 4, Eq. (23)."
derivative(::Type{Energy}, ::Type{Frequency}, E::Real) = 1/PLANCK_CONSTANT

"dE/dν = h. See Greisen et al. 2006, Table 4, Eq. (25)."
derivative(::Type{Frequency}, ::Type{Energy}, ν::Real) = PLANCK_CONSTANT

"dν/dκ = c. See Greisen et al. 2006, Table 4, Eq. (27)."
derivative(::Type{Wavenumber}, ::Type{Frequency}, κ::Real) = SPEED_OF_LIGHT

"dκ/dν = 1/c. See Greisen et al. 2006, Table 4, Eq. (29)."
derivative(::Type{Frequency}, ::Type{Wavenumber}, ν::Real) = 1/SPEED_OF_LIGHT

"dλ/dZ = λ0/c, given rest wavelength `λ0`. See Greisen et al. 2006, Table 4, Eq. (31)."
derivative(::Type{OpticalVelocity}, ::Type{VacuumWavelen}, Z::Real, λ0::Real) = λ0/SPEED_OF_LIGHT

"dZ/dλ = c/λ0, given rest wavelength `λ0`. See Greisen et al. 2006, Table 4, Eq. (33)."
derivative(::Type{VacuumWavelen}, ::Type{OpticalVelocity}, λ::Real, λ0::Real) = SPEED_OF_LIGHT/λ0

"dλ/dz = λ0, given rest wavelength `λ0`. See Greisen et al. 2006, Table 4, Eq. (35)."
derivative(::Type{Redshift}, ::Type{VacuumWavelen}, z::Real, λ0::Real) = λ0

"dz/dλ = 1/λ0, given rest wavelength `λ0`. See Greisen et al. 2006, Table 4, Eq. (37)."
derivative(::Type{VacuumWavelen}, ::Type{Redshift}, λ::Real, λ0::Real) = 1/λ0

"dv/dβ = c. See Greisen et al. 2006, Table 4, Eq. (39)."
derivative(::Type{Beta}, ::Type{RadialVelocity}, β::Real) = SPEED_OF_LIGHT

"dβ/dv = 1/c. See Greisen et al. 2006, Table 4, Eq. (41)."
derivative(::Type{RadialVelocity}, ::Type{Beta}, v::Real) = 1/SPEED_OF_LIGHT

"""
Functor applying the logarithmic non-linear spectral algorithm: S = Sr·exp(x/Sr),
where `x` is the intermediate (linearly-sampled) coordinate and `Sr` is the
coordinate reference value. Applies to any spectral coordinate type sampled
logarithmically. Registered with `InverseFunctions.jl` so that
`inverse(expS(Sr)) == logS(Sr)`.

See Greisen et al. 2006, Sect. 3.2, Eq. (5).
"""
struct expS{T<:Real}
    Sr::T
end
expS() = expS(1)
(f::expS)(nt::NamedTuple) = (S = f.Sr*exp(nt.x/f.Sr),)

"""
Functor applying the inverse of the logarithmic non-linear spectral
algorithm: recovers the intermediate coordinate `x` from a spectral
coordinate value `S`, given the coordinate reference value `Sr`. Registered
with `InverseFunctions.jl` so that `inverse(logS(Sr)) == expS(Sr)`.

See Greisen et al. 2006, Sect. 3.2, Eq. (5).
"""
struct logS{T<:Real}
    Sr::T
end
logS() = logS(1)
(f::logS)(nt::NamedTuple) = (x = f.Sr*log(nt.S/f.Sr),)

inverse(f::expS) = logS(f.Sr)
inverse(f::logS) = expS(f.Sr)

outputkeys(::expS) = (:S,)
outputkeys(::logS) = (:x,)
