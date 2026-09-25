"""
Simulated FITS-header interface for the WAT (TNX and ZPX "projections")
legacy distortion convention (NOAO/IRAF;
fits.gsfc.nasa.gov/registry/tnx/tnxdoc.html,
fits.gsfc.nasa.gov/registry/zpxwcs/zpx.html), building
WorldCoordinates.jl's `PolynomialDistortion`/`Distortions` from the
`WATj_nnn` concatenated-string mini-language.

TNX = a TAN (gnomonic) projection plus a sequent 2D polynomial correction
("lngcor"/"latcor"). ZPX = a ZPN (zenithal polynomial) projection — its
own radial-polynomial parameters ("projp0-5", equivalent to `PVi_ma`) are
*also* embedded in the WAT string — plus the same lngcor/latcor mechanism
as TNX. Both predate and are independent of FITS WCS Paper IV's
`CPDISja`/`DPja` scheme, like SIP/TPV/DSS (see `fitsinterface/sip.jl`'s
module docstring for the same point).

Unlike SIP/TPV, real TNX/ZPX headers use `CDi_ja` (not `PCi_ja`+
`CDELTia`) for the linear part — `affineheader` (`fitsinterface/
transform.jl`) doesn't support `CDi_ja`, so [`cdaffineheader`](@ref) is
a small bespoke reader instead (precedent: `dssheader`'s own bespoke
`Affine` construction). `CRVAL`/`LONPOLE` *are* ordinary header keywords
here (unlike DSS), so `sphericalheader` is reused unchanged.

WAT is a *sequent*, purely *additive* distortion (`xi' = xi +
lngcor(xi,eta)`) — unlike TPV/DSS, no "subtract identity" conversion is
needed.
"""

using WorldCoordinates
using Polynomials: Polynomial, ChebyshevT
import Polynomials
using SpecialPolynomials: Legendre

"""
Monomial-coefficient vector (length `m+1`, low-to-high degree) for the
degree-`m` Chebyshev polynomial, via `Polynomials.jl`'s `ChebyshevT` basis
type (already a WorldCoordinates.jl dependency, used in `src/spectral.jl`)
rather than hand-rolling the standard 3-term recurrence.
"""
function chebyshevmono(m::Integer)
    onehot = zeros(Float64, m + 1)
    onehot[end] = 1.0
    return Polynomials.coeffs(convert(Polynomial, ChebyshevT(onehot)))
end

"""
Monomial-coefficient vector for the degree-`m` Legendre polynomial, via
`SpecialPolynomials.jl`'s `Legendre` basis type (no Legendre type exists
in `Polynomials.jl` itself).
"""
function legendremono(m::Integer)
    onehot = zeros(Float64, m + 1)
    onehot[end] = 1.0
    return Polynomials.coeffs(convert(Polynomial, Legendre(onehot)))
end

"""
Ordered `Tuple` of `(m,n)` power-pairs for a WAT surface of the given
`xorder`/`yorder` (powers range `0:xorder-1`, `0:yorder-1`) and
`xterms` cross-term mode (`0`=none: `m=0` or `n=0` only; `1`=full: every
pair; `2`=half: `m+n <= max(xorder,yorder)-1`), enumerated `n`-major,
`m`-minor — the order in which WAT's `lngcor`/`latcor` coefficient list
is written, per fits.gsfc.nasa.gov/registry/tnx/tnxdoc.html (verified
against two real fixtures' coefficient counts: 10 for xorder=yorder=4,
half-cross; 6 for xorder=yorder=3, half-cross).
"""
function watterms(xorder::Integer, yorder::Integer, xterms::Integer)
    threshold = max(xorder, yorder) - 1
    keep(m, n) = xterms == 1 ? true :
                 xterms == 0 ? (m == 0 || n == 0) :
                 xterms == 2 ? (m + n <= threshold) :
                 error("watterms: unrecognized cross-terms mode $xterms")
    return Tuple((m, n) for n in 0:(yorder - 1) for m in 0:(xorder - 1) if keep(m, n))
end

"""
Parse one axis's concatenated `WAT{axis}_nnn` string (sequence-numbered
cards joined in order, per the WAT convention — no spaces re-added, since
coefficients may be split mid-token across cards) into `(pairs, surface)`:
`pairs` is a `Dict{String,String}` of every `key=value`/`key="..."` token
(`wtype`, `axtype`, and for ZPX also `projp0`-`projp5`); `surface` is the
`lngcor`/`latcor` value (selected via `key`, `"lngcor"` or `"latcor"`)
split into its numeric fields (`surface_type, xorder, yorder, xterms,
xmin, xmax, ymin, ymax, c1, c2, ...`).
"""
function parsewatstring(header::AbstractDict, axis::Integer, key::AbstractString)
    s = ""
    nnn = 1
    while haskey(header, "WAT$(axis)_$(lpad(nnn, 3, '0'))")
        s *= header["WAT$(axis)_$(lpad(nnn, 3, '0'))"]
        nnn += 1
    end

    pairs = Dict{String,String}()
    for m in eachmatch(r"(\w+)\s*=\s*(?:\"([^\"]*)\"|(\S+))", s)
        pairs[m.captures[1]] = something(m.captures[2], m.captures[3])
    end

    surface = parse.(Float64, split(strip(pairs[key])))
    return pairs, surface
end

"""
Build one axis's sequent `PolynomialDistortion` from its WAT surface
definition (`key` is `"lngcor"` or `"latcor"`, matching whichever this
axis's WAT string declares). Plain monomial (`surface_type=3`): the
`(m,n)` coefficient maps directly to that raw-variable-power term, no
normalization. Chebyshev/Legendre (`1`/`2`): the two independent
variables `(xi,eta)` are affinely normalized to `(xin,etan) ∈ [-1,1]`
via `xmin/xmax/ymin/ymax` — `PolynomialDistortion`'s auxiliary-variable
mechanism, the same one DSS/TPV use for their own normalized/radial
variables — then each `Pm(xin)·Pn(etan)` coefficient is expanded into its
monomial basis (via [`chebyshevmono`](@ref)/[`legendremono`](@ref)) and
*accumulated* into the shared `(im,in)` monomial slot for every `im≤m,
in≤n` (the same accumulate-into-overlapping-slots pattern already used
for DSS's higher-order terms, here data-driven rather than a fixed table).
"""
function watpolynomial(header::AbstractDict, axis::Integer, key::AbstractString)
    _, surface = parsewatstring(header, axis, key)
    kind = Int(surface[1])
    xorder, yorder, xterms = Int(surface[2]), Int(surface[3]), Int(surface[4])
    xmin, xmax, ymin, ymax = surface[5], surface[6], surface[7], surface[8]
    coeffs = surface[9:end]

    terms = watterms(xorder, yorder, xterms)
    length(terms) == length(coeffs) ||
        error("watpolynomial: expected $(length(terms)) coefficients for " *
              "xorder=$xorder, yorder=$yorder, xterms=$xterms, got $(length(coeffs))")

    if kind == 3
        termvarpower = Float64[k == 1 ? m : n for (m, n) in terms, k in 1:2]
        return PolynomialDistortion((0.0, 0.0), (1.0, 1.0), collect(coeffs), termvarpower)
    end

    kind in (1, 2) || error("watpolynomial: unrecognized surface type $kind")
    mono = kind == 1 ? chebyshevmono : legendremono

    x0, dx = (xmax + xmin)/2, (xmax - xmin)/2
    y0, dy = (ymax + ymin)/2, (ymax - ymin)/2
    auxconst = (-x0/dx, -y0/dy)
    auxcoeff = [1/dx 0.0; 0.0 1/dy]
    auxpower = [1.0 0.0; 0.0 1.0]
    auxouterpower = (1.0, 1.0)

    acc = Dict{Tuple{Int,Int},Float64}()
    for ((m, n), coeff) in zip(terms, coeffs)
        coeffm, coeffn = mono(m), mono(n)
        for im in 0:m, in in 0:n
            (coeffm[im + 1] == 0.0 || coeffn[in + 1] == 0.0) && continue
            key2 = (im, in)
            acc[key2] = get(acc, key2, 0.0) + coeff*coeffm[im + 1]*coeffn[in + 1]
        end
    end

    keysvec = collect(keys(acc))
    termcoeff = [acc[k] for k in keysvec]
    termvarpower = zeros(length(keysvec), 2)
    termauxpower = Float64[k[j] for k in keysvec, j in 1:2]

    return PolynomialDistortion((0.0, 0.0), (1.0, 1.0), auxconst, auxouterpower,
        auxcoeff, auxpower, termcoeff, termvarpower, termauxpower)
end

"""
Build an `Affine` transform for an `n`-axis WCS from `CRPIXja`/`CDi_ja`
header keyword values (required, no defaults, matching `affineheader`'s
own convention for the analogous keywords) — the linear-transformation
convention real TNX/ZPX headers use, which `affineheader`
(`fitsinterface/transform.jl`, `PCi_ja`+`CDELTia` only) doesn't support.
"""
function cdaffineheader(header::AbstractDict, n::Integer)
    crpix = [header["CRPIX$j"] for j in 1:n]
    CD = [header["CD$(i)_$(j)"] for i in 1:n, j in 1:n]
    return Affine(crpix, CD, ones(n))
end

"""
Build a full `Distortions` collection spanning `n` image axes for a
TNX-distorted celestial axis pair, given the axis numbers of the
celestial longitude/latitude axes. `lngcor`/`latcor` both take `(xi,eta)`
in the *same*, unswapped order (matching [`sipheader`](@ref)'s
fixed-order convention, not [`tpvheader`](@ref)'s swap).
"""
function tnxheader(header::AbstractDict, n::Integer, lonaxis::Integer, lataxis::Integer)
    pdlon = watpolynomial(header, lonaxis, "lngcor")
    pdlat = watpolynomial(header, lataxis, "latcor")
    corrections = ntuple(j -> j == lonaxis ? pdlon : j == lataxis ? pdlat : nothing, n)
    axes = ntuple(j -> (j == lonaxis || j == lataxis) ? (lonaxis, lataxis) : nothing, n)
    return Distortions(corrections, axes)
end

"""
Build the ZPX translation for an `n`-axis WCS: the same `Distortions`
construction as [`tnxheader`](@ref), plus the `ZenithalPolynomial`
projection built from the WAT string's `projp0`-`projp5` values (ZPX's
own encoding of the ZPN projection's `PVi_ma` parameters — read from
`lonaxis`'s WAT string; both axes carry identical `projpM` values per the
real fixture). Returns `(distortions, proj)` since, unlike TNX's implicit
`Gnomonic()`, the projection itself is header-derived.
"""
function zpxheader(header::AbstractDict, n::Integer, lonaxis::Integer, lataxis::Integer)
    pairs, _ = parsewatstring(header, lonaxis, "lngcor")
    projp = Float64[]
    m = 0
    while haskey(pairs, "projp$m")
        push!(projp, parse(Float64, pairs["projp$m"]))
        m += 1
    end

    distortions = tnxheader(header, n, lonaxis, lataxis)
    return (distortions = distortions, proj = ZenithalPolynomial(Tuple(projp)))
end
