"""
Simulated FITS-header interface for the TPV (Tangent Plane with PV
distortion) convention (fits.gsfc.nasa.gov/registry/tpvwcs/tpv.html), building
WorldCoordinates.jl's `PolynomialDistortion`/`Distortions` from `PVi_ma`
header keyword values. TPV commandeers the celestial projection's own
`PVi_ma` keywords for distortion terms (`m=0..39`), predates and is
independent of FITS WCS Paper IV's own `CPDISja`/`DPja` scheme — see
`fitsinterface/sip.jl`'s module docstring for the same point about SIP.
"""

using WorldCoordinates

"""
The `(p, q, auxpower)` for each TPD/TPV term index `m = 0:39` (`m+1`th
tuple), per WCSLIB 8.7's `dis.h` documented term table, cross-checked
against its `tpd3()` evaluator: a plain term contributes `x^p * y^q`
(`x`=own axis, `y`=other), `auxpower` is the odd power of the radial
auxiliary variable `r=√(x²+y²)` for the 4 radial slots (`m=3,11,23,39`,
where `(p,q)=(0,0)`), else `0`.
"""
const TPV_TERMS = let
    terms = Tuple{Int,Int,Int}[(0, 0, 0)]  # m=0: constant
    for degree in 1:7
        for p in degree:-1:0
            push!(terms, (p, degree - p, 0))
        end
        isodd(degree) && push!(terms, (0, 0, degree))
    end
    Tuple(terms)
end

"""
Build the TPV `PolynomialDistortion` for one axis from a simulated FITS
header. `axis` is the image axis this polynomial is *attached to* — its
own coordinate is always the first ("x") independent variable (see
[`tpvheader`](@ref) for how the two axes' independent-variable order is
assembled into a full `Distortions`). Converts TPV's "direct" convention
into this package's additive one by subtracting 1 from the `m=1`
coefficient (see fitsinterface/tpv.jl's design notes — mathematically
exact, not an approximation); every other slot defaults to `0.0`, `m=1`
defaults to `1.0`. Always declares the radial auxiliary variable
(`ρ=√(x²+y²)`), used by 4 of the 40 terms, matching Paper IV's own `ρ`
convention.
"""
function tpvpolynomial(header::AbstractDict, axis::Integer)
    VT = valtype(header)
    V = isconcretetype(VT) && VT <: Real ? VT : Float64

    auxconst = (zero(V),)
    auxouterpower = (V(1//2),)
    auxcoeff = V[one(V) one(V)]
    auxpower = V[V(2) V(2)]

    M = length(TPV_TERMS)
    termcoeff = Vector{V}(undef, M)
    termvarpower = Matrix{V}(undef, M, 2)
    termauxpower = Matrix{V}(undef, M, 1)
    for (i, (p, q, auxpow)) in enumerate(TPV_TERMS)
        m = i - 1
        default = m == 1 ? one(V) : zero(V)
        raw = V(get(header, "PV$(axis)_$(m)", default))
        termcoeff[i] = m == 1 ? raw - one(V) : raw
        termvarpower[i, 1] = V(p)
        termvarpower[i, 2] = V(q)
        termauxpower[i, 1] = V(auxpow)
    end

    return PolynomialDistortion((zero(V), zero(V)), (one(V), one(V)),
        auxconst, auxouterpower, auxcoeff, auxpower, termcoeff, termvarpower, termauxpower)
end

"""
Build a full `Distortions` collection spanning `n` image axes for a
TPV-distorted celestial axis pair. Unlike [`sipheader`](@ref) (where both
polynomials use the same `(lonaxis, lataxis)` variable order), TPV's two
polynomials use *opposite* orders — each one's own axis is always first:
the longitude polynomial's independent variables are `(lonaxis, lataxis)`,
the latitude polynomial's are `(lataxis, lonaxis)`.

Reuse note: unlike `sipheader`'s prior placement, this is a *sequent*
distortion — compose as `distort(d) ∘ affine_inv(a)`, applied after the
linear WCS step, not before.
"""
function tpvheader(header::AbstractDict, n::Integer, lonaxis::Integer, lataxis::Integer)
    pdlon = tpvpolynomial(header, lonaxis)
    pdlat = tpvpolynomial(header, lataxis)

    corrections = ntuple(j -> j == lonaxis ? pdlon : j == lataxis ? pdlat : nothing, n)
    axes = ntuple(n) do j
        j == lonaxis && return (lonaxis, lataxis)
        j == lataxis && return (lataxis, lonaxis)
        return nothing
    end
    return Distortions(corrections, axes)
end
