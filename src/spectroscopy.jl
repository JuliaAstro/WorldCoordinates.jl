"""
Spectrograph optical-path models: the grating dispersion equation (paraxial
and 3D/direction-cosine forms), Snell's law of refraction (direction-cosine
form), and the Sellmeier dispersion formula for a glass's index of
refraction, as used to compose JWST NIRSpec-style optical models (ray
direction cosines, refracted through prism surfaces, dispersed by a
grating).

Ported from the Python `gwcs` package's `spectroscopy` module (the only
`gwcs`-specific transform primitives beyond generic composition/frames —
see `docs/gwcs-overview.md`), which has no FITS-standard/WCSLIB analogue.
"""

"""
Paraxial (small-angle) grating dispersion equation: wavelength as a
function of the sines of the incident and diffracted angles (or, for
oblique incidence, their direction cosines).

`groovedensity` is the grating's ruling density (in m⁻¹); `spectralorder`
is the spectral order. No inverse is provided (2 inputs, 1 output — the
individual angles aren't recoverable from `λ` alone), matching gwcs's own
`WavelengthFromGratingEquation`, which likewise has no registered inverse.
"""
struct Grating1D{T<:Real}
    groovedensity::T
    spectralorder::T
end
Grating1D(groovedensity::Real, spectralorder::Real) = Grating1D(promote(groovedensity, spectralorder)...)

function (f::Grating1D)(nt::NamedTuple)
    return (λ = (nt.αin + nt.αout)/(f.groovedensity*f.spectralorder),)
end

"""
Grating dispersion equation in direction-cosine space: the refracted
direction cosines `(αout,βout,γout)` given the incident direction cosines
`(αin,βin)` and wavelength `λ`.

`groovedensity` is the grating's ruling density (in m⁻¹); `spectralorder`
is the spectral order. No inverse is provided, matching gwcs's own
`AnglesFromGratingEquation3D`.

See gwcs's `spectroscopy.AnglesFromGratingEquation3D`.
"""
struct Grating3D{T<:Real}
    groovedensity::T
    spectralorder::T
end
Grating3D(groovedensity::Real, spectralorder::Real) = Grating3D(promote(groovedensity, spectralorder)...)

function (f::Grating3D)(nt::NamedTuple)
    αout = -f.groovedensity*f.spectralorder*nt.λ + nt.αin
    βout = -nt.βin
    γout = sqrt(1 - αout^2 - βout^2)
    return (αout=αout, βout=βout, γout=γout)
end

"""
Snell's law of refraction in direction-cosine space: the refracted
direction cosines `(αout,βout,γout)` given the incident direction cosines
`(αin,βin,γin)` and the refractive-index ratio `n` (index of the medium
being entered relative to the one being left).

No parameters (`n` is a call input, not a fixed property of this
transform, unlike every other struct in this file) and no inverse
provided, matching gwcs's own `Snell3D` (which would need `1/n`, not
registered upstream either).

See gwcs's `spectroscopy.Snell3D`.
"""
struct Snell
end

function (f::Snell)(nt::NamedTuple)
    αout = nt.αin/nt.n
    βout = nt.βin/nt.n
    γout = sqrt(1 - αout^2 - βout^2)
    return (αout=αout, βout=βout, γout=γout)
end

"Pure Sellmeier dispersion arithmetic, λ already in μm (internal; shared by `Sellmeier` and `SellmeierZemax`)"
function sellmeier(λ::Real, B::NTuple{3,Real}, C::NTuple{3,Real})
    return sqrt(1 + B[1]*λ^2/(λ^2 - C[1]) + B[2]*λ^2/(λ^2 - C[2]) + B[3]*λ^2/(λ^2 - C[3]))
end

"""
Sellmeier equation for the wavelength-dependent index of refraction of a
glass: `n(λ)² = 1 + Σₖ Bₖλ²/(λ²-Cₖ)` for `k=1:3`.

`B` are the (dimensionless) `B` coefficients; `C` are the `C` coefficients
in μm² (the literature/gwcs convention). `λ` is in metres at this
functor's own call boundary (matching this package's convention elsewhere,
e.g. [`n_air`](@ref)), converted to μm internally for the formula above.

See gwcs's `spectroscopy.SellmeierGlass`; https://en.wikipedia.org/wiki/Sellmeier_equation.
"""
struct Sellmeier{T<:Real}
    B::NTuple{3,T}
    C::NTuple{3,T}
end
function Sellmeier(B::NTuple{3,<:Real}, C::NTuple{3,<:Real})
    T = promote_type(eltype(B), eltype(C))
    return Sellmeier(NTuple{3,T}(B), NTuple{3,T}(C))
end

(f::Sellmeier)(nt::NamedTuple) = (n = sellmeier(nt.λ*1e6, f.B, f.C),)

"""
Temperature- and pressure-corrected Sellmeier equation ("Zemax" form),
used for JWST NIRSpec's as-built glass calibrations: rescales the input
wavelength by the ratio of the (modified-Edlén) reference-air index of
refraction at the observed vs. reference temperature/pressure before
applying the base [`Sellmeier`](@ref) formula, then applies an additional
temperature-difference correction (`D`/`E` coefficients) to the resulting
absolute index.

`temperature`/`reftemperature` are in kelvin; `pressure`/`refpressure` are
in atmospheres; `B`/`C` are as in [`Sellmeier`](@ref) (`C` in μm²); `D` is
3 coefficients describing the glass's thermo-optic behavior; `E` is
`(E0, E1, λₜₖ)` (`λₜₖ` in μm). `λ` is in metres at this functor's own call
boundary, converted to μm internally, matching [`Sellmeier`](@ref) — note
this differs from gwcs's own `SellmeierZemax`, which (unlike its
`SellmeierGlass`) declares no `input_units` and so expects a bare
micron-valued input; ported here with the same metre-in convention as the
rest of this package instead, for API consistency.

See gwcs's `spectroscopy.SellmeierZemax`.
"""
struct SellmeierZemax{T<:Real}
    temperature::T
    reftemperature::T
    refpressure::T
    pressure::T
    B::NTuple{3,T}
    C::NTuple{3,T}
    D::NTuple{3,T}
    E::NTuple{3,T}
end
function SellmeierZemax(temperature::Real, reftemperature::Real, refpressure::Real, pressure::Real,
        B::NTuple{3,<:Real}, C::NTuple{3,<:Real}, D::NTuple{3,<:Real}, E::NTuple{3,<:Real})
    T = promote_type(typeof(temperature), typeof(reftemperature), typeof(refpressure), typeof(pressure),
        eltype(B), eltype(C), eltype(D), eltype(E))
    return SellmeierZemax(T(temperature), T(reftemperature), T(refpressure), T(pressure),
        NTuple{3,T}(B), NTuple{3,T}(C), NTuple{3,T}(D), NTuple{3,T}(E))
end

function (f::SellmeierZemax)(nt::NamedTuple)
    λ = nt.λ*1e6
    KtoC = 273.15
    temp, reftemp = f.temperature - KtoC, f.reftemperature - KtoC
    delta = temp - reftemp
    D0, D1, D2 = f.D
    E0, E1, λtk = f.E

    nref = 1 + (6432.8 + 2949810*λ^2/(146*λ^2 - 1) + 5540*λ^2/(41*λ^2 - 1))*1e-8

    nairobs = 1 + ((nref - 1)*f.pressure)/(1 + (temp - 15)*3.4785e-3)
    nairref = 1 + ((nref - 1)*f.refpressure)/(1 + (reftemp - 15)*3.4785e-3)

    λrel = λ*nairobs/nairref
    nrel = sellmeier(λrel, f.B, f.C)
    nabsref = nrel*nairref

    delnabs = (0.5*(nrel^2 - 1)/nrel)*(D0*delta + D1*delta^2 + D2*delta^3 +
        (E0*delta + E1*delta^2)/(λrel^2 - λtk^2))
    nabsobs = nabsref + delnabs

    return (n = nabsobs/nairobs,)
end
