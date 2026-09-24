"""
Simulated FITS-header interface for the SIP (Simple Imaging Polynomial)
distortion convention (Shupe, Moshir, Hook, Li, Makovoz & Narron 2005, "The
SIP Convention for Representing Distortion in FITS Image Headers"),
building WorldCoordinates.jl's `PolynomialDistortion`/`Distortions` from
header keyword values.

SIP predates FITS WCS Paper IV and is entirely independent of it: it is
signaled only by a `-SIP` suffix on `CTYPE1`/`CTYPE2` (e.g.
`'RA---TAN-SIP'`), never via `CPDISja`/`DPja` — confirmed against a real,
complete worked header fixture shipped with WCSLIB 8.7
(`C/test/SIP.keyrec`, a genuine Spitzer-IRAC-derived example). So this is a
standalone interface, kept in its own file rather than folded into
`fitsinterface/distortion.jl` (Paper IV's own `CPDISja`/`DPja` scheme) —
matching how later legacy conventions (TPV/DSS/WAT) are expected to get
their own files too.

Only the forward (`A_p_q`/`B_p_q`) polynomials are read here. `AP_p_q`/
`BP_p_q` (an inverse direction) are an independently-fit, approximate
*fast-path* inverse — not a true algebraic inverse of `A`/`B` (the paper
notes their coefficients are only "roughly" the negation of the forward
ones, and not even that for more distorted fields) — provided purely as a
speed optimization over numerical inversion. This package's `distort_inv`
already performs general Newton-iteration inversion for any `Distortions`,
so `AP`/`BP` would only be a performance shortcut, not new capability, and
are deliberately not read here.
"""

using WorldCoordinates

"""
Build the SIP forward-distortion `PolynomialDistortion` for one axis
(`letter = "A"` for the longitude axis, `"B"` for latitude) from a
simulated FITS header. Per Shupe et al. 2005 Eq. (2)-(3): enumerates every
`(p,q)` with `2 ≤ p+q ≤ letter_ORDER` (SIP's `f`/`g` are, by definition,
strictly the quadratic-and-higher-order terms — degree 0/1 are absorbed
into `CRPIX`/`CD` directly, confirmed against the real WCSLIB `SIP.keyrec`
fixture, whose coefficient list contains no `A_0_0`/`A_1_0`/`A_0_1`),
reading `letter_p_q` with a `0.0` default (not every valid slot need be
present).
"""
function sippolynomial(header::AbstractDict, letter::AbstractString, crpix::NTuple{2,Real})
    order = Int(header["$(letter)_ORDER"])
    VT = valtype(header)
    V = isconcretetype(VT) && VT <: Real ? VT : Float64

    # Tuple comprehension (not a Vector one): `pairs` is a transient index
    # list, not a PolynomialDistortion field itself, so there's no reason
    # for it to be heap-allocated — unlike termcoeff/termvarpower below,
    # which *must* stay Vector/Matrix to match PolynomialDistortion's own
    # field types (M, the term count, isn't a type parameter there).
    pairs = Tuple((p, q) for p in 0:order for q in 0:(order - p) if p + q >= 2)
    termcoeff = V[get(header, "$(letter)_$(p)_$(q)", zero(V)) for (p, q) in pairs]
    ps, qs = first.(pairs), last.(pairs)
    termvarpower = V[k == 1 ? ps[m] : qs[m] for m in eachindex(pairs), k in 1:2]

    return PolynomialDistortion(V.(crpix), (one(V), one(V)), termcoeff, termvarpower)
end

"""
Build a full `Distortions` collection spanning `n` image axes for a
SIP-distorted celestial axis pair, given the axis numbers of the celestial
longitude/latitude axes. Reads `CRPIXlonaxis`/`CRPIXlataxis` (required, no
default, matching `affineheader`'s existing convention for the same
keywords) and both `A_*`/`B_*` polynomials via [`sippolynomial`](@ref).

Unlike [`distortionsheader`](@ref) (Paper IV's `CPDISja`/`DPja` scheme),
SIP is entirely independent of `CPDISja`/`DPja` (see module docstring
above), so this is a standalone function, not another
`distortionsheader` branch.
"""
function sipheader(header::AbstractDict, n::Integer, lonaxis::Integer, lataxis::Integer)
    crpix = (header["CRPIX$lonaxis"], header["CRPIX$lataxis"])
    pdA = sippolynomial(header, "A", crpix)
    pdB = sippolynomial(header, "B", crpix)

    corrections = ntuple(j -> j == lonaxis ? pdA : j == lataxis ? pdB : nothing, n)
    axes = ntuple(j -> (j == lonaxis || j == lataxis) ? (lonaxis, lataxis) : nothing, n)
    return Distortions(corrections, axes)
end
