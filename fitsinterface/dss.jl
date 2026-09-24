"""
Simulated FITS-header interface for the DSS (Digitized Sky Survey) plate-
solution convention (Calabretta, Valdes, Greisen & Allen 2004, "FITS WCS
Paper IV", Sect. 4.1/5.2; the original DSS booklet), building
WorldCoordinates.jl's `Affine`/`PolynomialDistortion`/`Distortions` from
`AMDX1-20`/`AMDY1-20` and plate-geometry header keyword values.

Unlike SIP/TPV (`fitsinterface/sip.jl`, `fitsinterface/tpv.jl`), a DSS
header carries no `CRPIXja`/`CDELTia`/`CRVALia`/`PCi_ja` keywords at all —
Paper IV states this explicitly ("The basic FITS header cards, CRPIX ja,
CDELTi, CTYPEi, CRVALi do not appear in the DSS header"). These must
instead be *derived* from the plate polynomial's own linear part (Paper IV
Eqs. 37-48), so [`dssheader`](@ref) returns the derived `Affine` pieces
alongside the `Distortions`, rather than a `Distortions` alone.

Cross-checked against WCSLIB 8.7's `C/dis.c` `dssset()` and, uniquely among
the legacy conventions implemented so far, against a real worked example:
`C/test/DSS.keyrec`'s `WCSNAMEA` section gives WCSLIB's own computed
`CRPIX`/`PC`/`CDELT`/`CRVAL` for this exact method, matching this file's
formulas to their full published precision (see `test/fitsinterface.jl`).
"""

using WorldCoordinates
using LinearAlgebra: I

hms2deg(h::Real, m::Real, s::Real) = 15 * (h + m/60 + s/3600)
dms2deg(sign::Real, d::Real, m::Real, s::Real) = sign * (d + m/60 + s/3600)

"""
Build the 14-term sequent `PolynomialDistortion` for one axis of the DSS
plate solution, given its own 13 *already rescaled and signed* AMD-style
coefficients `A0` (Paper IV's `(A0m,B0m)=(-Am,Bm)/S` — note the sign
differs between the longitude and latitude axes, so callers must apply it
before calling this function), the shared reference point `(X0,Y0)`
(Paper IV Eqs. 43-44) and its own-axis counterparts `(B0₁,B0₂)` needed for
the auxiliary-variable transform, and `ownfirst` (whether this axis's own
PC-transformed pixel coordinate `q` is the first or second raw independent
variable, in the fixed `(q_lon, q_lat)` order shared by both axes — see
module docstring point 5 in the design notes: unlike TPV, DSS does *not*
swap this order between axes).

Builds the 13 accumulated terms of Paper IV Eq. (29)/(30) in terms of the
auxiliary variables `(aux1,aux2)` (which are `(X,Y)` for the longitude
axis, `(Y,X)` for the latitude axis — only the *auxiliary-variable role*
swaps, not the raw-variable order), plus a 14th `-q_own` term that converts
DSS's *direct* convention into this package's additive one (see design
notes point 7).
"""
function dsspolynomial(A0::NTuple{13,V}, X0::V, Y0::V,
        A0₁::V, A0₂::V, B0₁::V, B0₂::V, ownfirst::Bool) where {V<:Real}
    auxconst = ownfirst ? (X0, Y0) : (Y0, X0)
    auxcoeff = ownfirst ? V[-B0₁ A0₂; B0₂ -A0₁] : V[B0₂ -A0₁; -B0₁ A0₂]
    auxpower = ones(V, 2, 2)
    auxouterpower = (one(V), one(V))

    # (aux1power, aux2power, coeff) for the 13 terms of Eq. (29)/(30),
    # accumulated per Paper IV's X²+Y²-type identities (verified against
    # WCSLIB's dssset() and an independent from-scratch polynomial
    # evaluation, see plan notes).
    terms = (
        (1, 0, A0[1]),
        (0, 1, A0[2]),
        (0, 0, A0[3]),
        (2, 0, A0[4] + A0[7]),
        (1, 1, A0[5]),
        (0, 2, A0[6] + A0[7]),
        (3, 0, A0[8] + A0[12]),
        (2, 1, A0[9]),
        (1, 2, A0[10] + A0[12]),
        (0, 3, A0[11]),
        (5, 0, A0[13]),
        (3, 2, 2*A0[13]),
        (1, 4, A0[13]),
    )
    M = length(terms) + 1
    termcoeff = V[m <= length(terms) ? terms[m][3] : -one(V) for m in 1:M]
    termvarpower = V[m == M && ((ownfirst && n == 1) || (!ownfirst && n == 2)) ? one(V) : zero(V)
                     for m in 1:M, n in 1:2]
    termauxpower = V[m <= length(terms) ? terms[m][k] : zero(V) for m in 1:M, k in 1:2]

    return PolynomialDistortion((zero(V), zero(V)), (one(V), one(V)),
        auxconst, auxouterpower, auxcoeff, auxpower, termcoeff, termvarpower, termauxpower)
end

"""
Build the full DSS translation for an `n`-axis WCS, given the axis numbers
of the celestial longitude/latitude axes. Reads the plate geometry
(`PPO3`/`PPO6`/`XPIXELSZ`/`YPIXELSZ`/`CNPIX1`/`CNPIX2`), the plate-centre
pointing (`PLTRAH`/`PLTRAM`/`PLTRAS`/`PLTDECSN`/`PLTDECD`/`PLTDECM`/
`PLTDECS`), and both 13-coefficient plate polynomials (`AMDX1-13`,
`AMDY1-13`; `AMDX14-20`/`AMDY14-20` are historical colour/magnitude terms
with no translation into this framework, and are not read here — same
situation as SIP's `AP`/`BP`, see module docstring).

Returns a `NamedTuple` `(pixel_to_mm, mm_to_deg, crval, distortions)`:
`pixel_to_mm` and `mm_to_deg` are the two `Affine` halves of the derived
linear WCS (kept separate, rather than a single `Affine`, because DSS's
distortion is *sequent* but sits *between* the `PC` matrix and `CDELTia*,
whereas `Affine`/`affine_inv` fuse shift+shear+scale into one atomic step
— see design notes point 1); `crval` is the derived celestial fiducial
point (degrees), for constructing a `Spherical` rotation; `distortions` is
the sequent, additive-converted `Distortions`. Compose as
`affine_inv(mm_to_deg) ∘ distort(distortions) ∘ affine_inv(pixel_to_mm)`.
"""
function dssheader(header::AbstractDict, n::Integer, lonaxis::Integer, lataxis::Integer)
    VT = valtype(header)
    V = isconcretetype(VT) && VT <: Real ? VT : Float64

    AMDX = Tuple(V(header["AMDX$m"]) for m in 1:13)
    AMDY = Tuple(V(header["AMDY$m"]) for m in 1:13)
    Xc, Yc = V(header["PPO3"])/1000, V(header["PPO6"])/1000
    Rx, Ry = V(header["XPIXELSZ"])/1000, V(header["YPIXELSZ"])/1000
    CNPIX1, CNPIX2 = V(header["CNPIX1"]), V(header["CNPIX2"])

    A1, A2, A3 = AMDX[1], AMDX[2], AMDX[3]
    B1, B2, B3 = AMDY[1], AMDY[2], AMDY[3]
    det = A1*B1 - A2*B2
    X0, Y0 = (A2*B3 - A3*B1)/det, (A3*B2 - A1*B3)/det
    S = sqrt(abs(det))
    A0₁, A0₂ = -A1/S, -A2/S
    B0₁, B0₂ = B1/S, B2/S

    crpix1 = (Xc - X0)/Rx - (CNPIX1 - one(V)/2)
    crpix2 = (Yc + Y0)/Ry - (CNPIX2 - one(V)/2)
    # Paper IV's CDELT1=-S/3600, CDELT2=S/3600 (Sect. 5.2), in degrees,
    # matching WCSLIB's own published CRPIX/PC/CDELT in DSS.keyrec's
    # WCSNAMEA section (used to verify the rest of this function).
    cdelt1, cdelt2 = -S/3600, S/3600

    crpix = V[j == lonaxis ? crpix1 : j == lataxis ? crpix2 : zero(V) for j in 1:n]
    cdelt = V[j == lonaxis ? cdelt1 : j == lataxis ? cdelt2 : one(V) for j in 1:n]
    pc = V[i == lonaxis && j == lonaxis ? -A0₁*Rx :
           i == lonaxis && j == lataxis ?  A0₂*Ry :
           i == lataxis && j == lonaxis ? -B0₂*Rx :
           i == lataxis && j == lataxis ?  B0₁*Ry :
           (i == j ? one(V) : zero(V))
           for i in 1:n, j in 1:n]

    pixel_to_mm = Affine(crpix, pc, ones(V, n))
    mm_to_deg = Affine(zeros(V, n), Matrix{V}(I, n, n), cdelt)

    crval = (hms2deg(header["PLTRAH"], header["PLTRAM"], header["PLTRAS"]),
             dms2deg(header["PLTDECSN"] == "-" ? -one(V) : one(V),
                     header["PLTDECD"], header["PLTDECM"], header["PLTDECS"]))

    A0 = Tuple(-a/S for a in AMDX)
    B0 = Tuple(b/S for b in AMDY)
    pdlon = dsspolynomial(A0, X0, Y0, A0₁, A0₂, B0₁, B0₂, true)
    pdlat = dsspolynomial(B0, X0, Y0, A0₁, A0₂, B0₁, B0₂, false)
    corrections = ntuple(j -> j == lonaxis ? pdlon : j == lataxis ? pdlat : nothing, n)
    axes = ntuple(j -> (j == lonaxis || j == lataxis) ? (lonaxis, lataxis) : nothing, n)

    return (pixel_to_mm = pixel_to_mm, mm_to_deg = mm_to_deg, crval = crval,
            distortions = Distortions(corrections, axes))
end
