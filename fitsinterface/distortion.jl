"""
Simulated FITS-header interface for the distortion part of the World
Coordinate System, building WorldCoordinates.jl's `PolynomialDistortion`/
`Distortions` from header keyword values, following Greisen, Calabretta,
Valdes & Allen 2004 ("Representations of distortions in FITS world
coordinate systems", Paper IV, unpublished draft), Sect. 2.5, 3.1.

Only the `Polynomial` distortion type is covered here. `Lookup` requires a
second, separate FITS extension (its own CRPIX/CDELT/CRVAL plus the
correction-array data, selected via `DPja.EXTVER`) — a genuinely different
shape from every other function in this directory, and out of scope here.
`Cubic-spline`/`B-spline` have no defined keyword scheme at all: Paper IV's
Sects. 3.2/3.3 are each a single, unfinished placeholder sentence.

Following this codebase's existing simplification for other record-valued
FITS keywords (e.g. `PVi_ma` is already flattened to plain dict keys like
`"PV1_0"`, not literal FITS record-string parsing), each `DPja` field
becomes one flat dict key embedding the full field-specifier verbatim,
e.g. `"DP1.NAXES"`, `"DP1.AXIS.1"`, `"DP1.AUX.1.COEFF.0"`,
`"DP1.TERM.1.VAR.2"`.
"""

using WorldCoordinates

"""
Build a `PolynomialDistortion` from a simulated FITS header's `DPja` (or
`DQia`, for a sequent distortion — pass `prefix="DQ"`) record keywords, for
the axis being corrected, `j`. Reads `DPja.NAXES`/`AXIS.ĵ` (which image axes
are this correction's independent variables), `DPja.OFFSET.ĵ`/`SCALE.ĵ`
(per-axis renormalization, Sect. 2.5.2), `DPja.NAUX`/`AUX.k.COEFF.ĵ`/
`AUX.k.POWER.ĵ` (auxiliary variables, Eq. (11) — note `ĵ=0` is the
auxiliary variable's own constant/outer-power slot), and
`DPja.NTERMS`/`TERM.m.COEFF`/`TERM.m.VAR.ĵ`/`TERM.m.AUX.k` (polynomial
terms, Eq. (12)) — following Paper IV Table 3, cross-checked against
WCSLIB 8.7's `dis.c` field-specifier parsing.

Returns `(distortion, axes)`: the `PolynomialDistortion` itself, and the
tuple of image axis numbers it depends on (`DPja.AXIS.ĵ`). Which axis of
the full pixel vector this correction applies *to* is the caller's own
`j`, not read from the header — Paper IV's own `DPja` numbering already
encodes that via the `j` subscript.
"""
function polynomialheader(header::AbstractDict, j::Integer; prefix::AbstractString="DP")
    key = "$prefix$j"
    Nhat = Int(get(header, "$key.NAXES", 0))
    Nhat > 0 || error("polynomialheader: $key.NAXES is required and must be > 0")

    # Use the header's own value type when it's concretely numeric, so the
    # resulting arrays are no larger than necessary (e.g. a Dict{String,
    # Float32} header stays Float32 rather than being widened to Float64).
    # Fall back to Float64 only when the header's value type is abstract
    # (e.g. Dict{String,Any}, or Dict{String,Real} — which is what a Dict
    # literal mixing Int and Float64 values infers to, since NAXES/AXIS/
    # NTERMS/NAUX are naturally integers alongside float coefficients) and
    # so carries no information about the smallest applicable type.
    VT = valtype(header)
    V = isconcretetype(VT) && VT <: Real ? VT : Float64

    axes = ntuple(n̂ -> Int(get(header, "$key.AXIS.$n̂", n̂)), Nhat)
    offset = ntuple(n̂ -> V(get(header, "$key.OFFSET.$n̂", zero(V))), Nhat)
    scale = ntuple(n̂ -> V(get(header, "$key.SCALE.$n̂", one(V))), Nhat)

    K = Int(get(header, "$key.NAUX", 0))
    auxconst = ntuple(k -> V(get(header, "$key.AUX.$k.COEFF.0", zero(V))), K)
    auxouterpower = ntuple(k -> V(get(header, "$key.AUX.$k.POWER.0", one(V))), K)
    # V[...] type-prefixed comprehensions build proper K×Nhat / M×Nhat /
    # M×K matrices, matching PolynomialDistortion's own field shapes, and
    # force a concrete Matrix{V} unconditionally: relying on eltype
    # inference alone is fragile here (an empty comprehension for K=0 or
    # M=0 can't infer anything from zero evaluations, and would otherwise
    # silently produce a Matrix{Any}, which PolynomialDistortion's
    # constructor then rejects).
    auxcoeff = V[get(header, "$key.AUX.$k.COEFF.$n̂", zero(V)) for k in 1:K, n̂ in 1:Nhat]
    auxpower = V[get(header, "$key.AUX.$k.POWER.$n̂", one(V)) for k in 1:K, n̂ in 1:Nhat]

    M = Int(get(header, "$key.NTERMS", 0))
    termcoeff = V[get(header, "$key.TERM.$m.COEFF", one(V)) for m in 1:M]
    termvarpower = V[get(header, "$key.TERM.$m.VAR.$n̂", zero(V)) for m in 1:M, n̂ in 1:Nhat]
    termauxpower = V[get(header, "$key.TERM.$m.AUX.$k", zero(V)) for m in 1:M, k in 1:K]

    pd = PolynomialDistortion(offset, scale, auxconst, auxouterpower, auxcoeff, auxpower,
                               termcoeff, termvarpower, termauxpower)
    return (pd, axes)
end

"""
Build a full `Distortions` collection spanning `n` image axes from a
simulated FITS header, checking `CPDISja` (or `CQDISia` for sequent
distortions — pass `sequent=true`) per axis: an axis with no `CPDISja` key
is left uncorrected (`nothing`); an axis with `CPDISja = "Polynomial"` is
built via [`polynomialheader`](@ref); any other value errors (only
`Polynomial` is supported here — see this file's module docstring for why
`Lookup`/`Cubic-spline`/`B-spline` are out of scope).
"""
function distortionsheader(header::AbstractDict, n::Integer; sequent::Bool=false)
    cpdiskey = sequent ? "CQDIS" : "CPDIS"
    dpprefix = sequent ? "DQ" : "DP"
    corrections = ntuple(n) do j
        cpdis = get(header, "$cpdiskey$j", nothing)
        cpdis === nothing && return (nothing, nothing)
        cpdis == "Polynomial" || error("distortionsheader: unrecognized $cpdiskey$j: $cpdis")
        return polynomialheader(header, j; prefix=dpprefix)
    end
    return Distortions(map(first, corrections), map(last, corrections))
end
