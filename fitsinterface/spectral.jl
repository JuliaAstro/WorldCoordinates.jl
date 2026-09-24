"""
Simulated FITS-header interface for the spectral coordinate part of the
World Coordinate System, building WorldCoordinates.jl's `redefine` functor
from header keyword values.
"""

using WorldCoordinates
# Explicit import needed to *extend* (not shadow with a new local
# function) inverse/outputkeys for the airwavelenkey/airwavelenkey_inv
# functors defined below — `using` alone only makes them callable, not
# extensible, from outside the WorldCoordinates module.
import WorldCoordinates: inverse, outputkeys

"Table 1 (Greisen et al. 2006): 4-character CTYPEka spectral variable code to `SpectralType`."
const SPECTRALTYPE = Dict{String,Type}(
    "FREQ" => Frequency, "WAVE" => VacuumWavelen, "AWAV" => AirWavelen,
    "VELO" => RadialVelocity, "VRAD" => RadioVelocity, "ENER" => Energy,
    "WAVN" => Wavenumber, "VOPT" => OpticalVelocity, "ZOPT" => Redshift,
    "BETA" => Beta,
)

"Single-letter code (used in the 3-character linear-conversion algorithm code, e.g. the 'F'/'W' in \"F2W\") to `SpectralType`, for the 4 basic spectral variables."
const SPECTRALCODE = Dict{Char,Type}(
    'F' => Frequency, 'W' => VacuumWavelen, 'A' => AirWavelen, 'V' => RadialVelocity,
)

"""
P-type letter for each declared CTYPE type: the basic spectral variable (F,
W, A, or V) that a declared type is linearly related to (Greisen et al.
2006, Table 4). This is fixed by the declared type itself, not read from the
algorithm code — the code's own trailing letter, when present, must merely
be consistent with it. The 4 basic types (F/W/A/V) are their own P-type.
"""
const SPECTRAL_PTYPE = Dict{String,Char}(
    "FREQ" => 'F', "ENER" => 'F', "WAVN" => 'F', "VRAD" => 'F',
    "WAVE" => 'W', "VOPT" => 'W', "ZOPT" => 'W',
    "AWAV" => 'A',
    "VELO" => 'V', "BETA" => 'V',
)

"Declared CTYPE types whose linear (Table 4) relation to their P-type requires a rest frequency/wavelength."
const SPECTRAL_NEEDSREST = Set(("VRAD", "VOPT", "ZOPT"))

"""
Rest frequency (Hz) or, if `kind === :λ0`, rest vacuum wavelength (m), read
from `RESTFRQ`/`RESTWAV`, converting between the two if only one is given.
`RESTFREQ`, used in older FITS files, is recognized as equivalent to
`RESTFRQ` per Greisen et al. 2006, Sect. 3.4.4.
"""
function restvalue(header::AbstractDict, kind::Symbol)
    restfrq = get(header, "RESTFRQ", get(header, "RESTFREQ", nothing))
    restwav = get(header, "RESTWAV", nothing)
    restfrq === nothing && restwav === nothing &&
        error("this spectral axis requires RESTFRQ or RESTWAV")
    kind === :ν0 && return restfrq !== nothing ? restfrq : redefine(VacuumWavelen, Frequency)((λ=restwav,)).ν
    return restwav !== nothing ? restwav : redefine(Frequency, VacuumWavelen)((ν=restfrq,)).λ
end

"Split CTYPEka into its 4-character declared type and algorithm code, e.g. `splitspectralctype(\"ZOPT-F2W\") == (\"ZOPT\", \"F2W\")`."
function splitspectralctype(ctype::AbstractString)
    s = rstrip(ctype)
    styp = rstrip(s[1:min(4, length(s))])
    code = length(s) >= 6 ? s[6:end] : ""
    return (styp, code)
end

"""
The `NamedTuple` key `spectralheader`'s returned transform expects as its
input — the axis's own linearly-sampled X-type symbol, or `:w` for a
grism axis (matching `tilt`'s own hardcoded key). Needed by
`spectralgraphheader` (asdfinterface/frame.jl) to correctly name the pixel
frame's axis, since `affine_inv`/`spectralheader`'s pass-through keying
means this isn't always the declared type's own symbol (see e.g. this
package's own `pixeltoλ((ν=10.0,))` / `pixeltoλ((w=1801.7,))` usage in
test/fitsinterface.jl).
"""
function spectralinputkey(styp::AbstractString, code::AbstractString)
    (code == "GRI" || code == "GRA") && return :w
    Pchar = SPECTRAL_PTYPE[styp]
    Xchar = code == "" ? Pchar : code[1]
    return spectralsymbol(SPECTRALCODE[Xchar])
end

"""
Build the `redefine` functor for one linear or non-linear conversion step
between `From` and `To`, supplying a rest value from `header` when
`needsrest` is true.
"""
function stepconversion(From::Type, To::Type, header::AbstractDict, needsrest::Bool)
    !needsrest && return redefine(From, To)
    kind = (From === Frequency || To === Frequency) ? :ν0 : :λ0
    return redefine(From, To, restvalue(header, kind))
end

"""
Renames a grism `tilt` step's literal `:λ` output key to `:λₐ`: `tilt`
always emits `:λ` regardless of whether its `Grism.λr` is a vacuum or air
wavelength (see grism.jl), but `AirWavelen`'s own canonical `redefine` key
is `:λₐ`. Needed unconditionally whenever a grism's native type is
`AirWavelen` (`GRA`), even when no further type conversion follows —
including the zero-hop case (e.g. a declared `AWAV-GRA` axis).
"""
struct airwavelenkey end
(::airwavelenkey)(nt::NamedTuple) = (λₐ = nt.λ,)
outputkeys(::airwavelenkey) = (:λₐ,)

"Inverse of `airwavelenkey`, see its docstring."
struct airwavelenkey_inv end
(::airwavelenkey_inv)(nt::NamedTuple) = (λ = nt.λₐ,)
outputkeys(::airwavelenkey_inv) = (:λ,)

inverse(::airwavelenkey) = airwavelenkey_inv()
inverse(::airwavelenkey_inv) = airwavelenkey()

"CTYPEka grism algorithm code ('GRI'/'GRA', Greisen et al. 2006, Sect. 5.1.2) to the grism's native wavelength `SpectralType`."
const GRISM_NATIVE = Dict("GRI" => VacuumWavelen, "GRA" => AirWavelen)

"""
Build the grism-axis transform (intermediate pixel-linear coordinate `w` to
declared spectral type) from a simulated FITS header, given the axis
number and the already-parsed `styp`/`Stype`/`Ptype` (see `spectralheader`,
which calls this for `code in ("GRI", "GRA")`). Reads the grism parameters
`PVi_0a`-`PVi_6a` (Table 6: `G, m, α, nr, n′r, ε, θ`, defaulting to
`0,0,0,1,0,0,0`) and `CRVALka` (the declared-type reference value,
converted to a reference wavelength `λr` in the grism's native units if the
declared type differs from it), building `Grism`+`tilt` and, if needed,
chaining the same hub-based conversion `spectralheader` already uses
elsewhere for non-grism axes (`VacuumWavelen`/`AirWavelen` are each
directly connected to every hub type, so this is always at most one
additional hop beyond the hub→declared-type conversion).

See Greisen et al. 2006, Sect. 5.1.1-5.1.3.
"""
function grismstep(header::AbstractDict, axis::Integer, styp::AbstractString,
        Stype::Type, Ptype::Type, code::AbstractString)
    nativetype = GRISM_NATIVE[code]

    G   = get(header, "PV$(axis)_0", 0.0)
    m   = get(header, "PV$(axis)_1", 0.0)
    α   = get(header, "PV$(axis)_2", 0.0)
    nr  = get(header, "PV$(axis)_3", 1.0)
    n′r = get(header, "PV$(axis)_4", 0.0)
    ε   = get(header, "PV$(axis)_5", 0.0)
    θ   = get(header, "PV$(axis)_6", 0.0)

    nativetohub = nativetype === Ptype ? nothing :
        stepconversion(nativetype, Ptype, header, Ptype === RadialVelocity)
    hubtodeclared = Ptype === Stype ? nothing :
        stepconversion(Ptype, Stype, header, styp in SPECTRAL_NEEDSREST)

    # λr: CRVAL is given in declared (Stype) units; convert backward
    # through hubtodeclared then nativetohub to get it in native units.
    λr = header["CRVAL$axis"]
    if hubtodeclared !== nothing
        λr = inverse(hubtodeclared)(NamedTuple{(spectralsymbol(Stype),)}((λr,)))[spectralsymbol(Ptype)]
    end
    if nativetohub !== nothing
        λr = inverse(nativetohub)(NamedTuple{(spectralsymbol(Ptype),)}((λr,)))[spectralsymbol(nativetype)]
    end

    g = Grism(G, m, α, nr, n′r, ε, λr)
    forward = tilt(g, θ)
    nativetype === AirWavelen && (forward = airwavelenkey() ∘ forward)
    nativetohub !== nothing && (forward = nativetohub ∘ forward)
    hubtodeclared !== nothing && (forward = hubtodeclared ∘ forward)
    return forward
end

"""
Build the `redefine` functor (or composition of two) for a spectral axis
from a simulated FITS header, given the axis number. Reads `CTYPEka`,
following Greisen et al. 2006, Sects. 2-3, Tables 1-2 and 4:

- The declared 4-character type (S-type) is linearly related (Table 4) to
  one of 4 basic spectral variables (P-type: frequency `F`, vacuum
  wavelength `W`, air wavelength `A`, or apparent radial velocity `V`) —
  fixed by the declared type itself (e.g. `ZOPT`'s P-type is always `W`).
- The axis may instead be linearly *sampled* (its CRVAL/CDELT expressed) in
  a *different* basic variable (X-type), encoded as the algorithm code
  (characters 6-8 of CTYPEka, e.g. the `F` in `"ZOPT-F2W"` — the trailing
  letter `W` there must match the declared type's P-type). When X-type ≠
  P-type, a non-linear Table 2/3 conversion is needed between them; when
  P-type ≠ S-type, a linear Table 4 conversion is needed. Either, both, or
  neither may apply, so this returns a single `redefine`, a composition of
  two (`∘`), or errors if neither is needed.
- Any conversion step involving `RadialVelocity` requires a rest value, read
  from `RESTFRQ`/`RESTWAV`.

A blank algorithm code means the axis is sampled directly in its own
P-type (X-type = P-type); a `"-LOG"`/`"-TAB"` code is out of scope here
(not handled by `redefine` — see `expS`/`logS` for logarithmic sampling),
matching WCSLIB's own `spcspxe`, which likewise declines to handle them.

# Examples
```
spectralheader(Dict("CTYPE1"=>"WAVE-F2W"), 1) isa redefine{Frequency,VacuumWavelen}
spectralheader(Dict("CTYPE1"=>"AWAV-W2A"), 1) isa redefine{VacuumWavelen,AirWavelen}
spectralheader(Dict("CTYPE1"=>"ZOPT-F2W"), 1) isa ComposedFunction  # Frequency -> VacuumWavelen -> Redshift
spectralheader(Dict("CTYPE1"=>"VRAD-V2F", "RESTFRQ"=>1.42040575e9), 1) isa ComposedFunction
spectralheader(Dict("CTYPE1"=>"VELO-F2V", "RESTFRQ"=>1.42040575e9), 1) isa redefine{Frequency,RadialVelocity}
```

See Greisen et al. 2006, Sect. 2-3, Tables 1-2 and 4.
"""
function spectralheader(header::AbstractDict, axis::Integer)
    ctype = header["CTYPE$axis"]
    styp, code = splitspectralctype(ctype)

    haskey(SPECTRALTYPE, styp) || error("unrecognized spectral CTYPE: $styp")
    Stype = SPECTRALTYPE[styp]
    Pchar = SPECTRAL_PTYPE[styp]
    Ptype = SPECTRALCODE[Pchar]

    (code == "GRI" || code == "GRA") && return grismstep(header, axis, styp, Stype, Ptype, code)

    (code == "LOG" || code == "TAB") &&
        error("CTYPE=\"$ctype\": logarithmic/tabular axes aren't handled by spectralheader; use expS/logS directly")

    Xchar = if code == ""
        Pchar
    else
        m = match(r"^([FWAV])2([FWAV?])$", code)
        m === nothing && error("unrecognized spectral algorithm code: $code")
        x, p = m.captures[1][1], m.captures[2][1]
        (p == '?' || p == Pchar) ||
            error("algorithm code $code inconsistent with declared type $styp (expected P-type '$Pchar')")
        x == p ? Pchar : x  # degenerate code (e.g. "W2W") collapses to blank
    end

    xp = Xchar == Pchar ? nothing :
        stepconversion(SPECTRALCODE[Xchar], Ptype, header, Xchar == 'V' || Pchar == 'V')
    ps = Ptype === Stype ? nothing :
        stepconversion(Ptype, Stype, header, styp in SPECTRAL_NEEDSREST)

    xp === nothing && ps === nothing && error("CTYPE=\"$ctype\" needs no type conversion")
    xp === nothing && return ps
    ps === nothing && return xp
    return ps ∘ xp
end
