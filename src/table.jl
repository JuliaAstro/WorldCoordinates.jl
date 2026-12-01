"""
Table lookup coordinate representation (Greisen et al. 2006, Sect. 6): `M`
correlated tabular axes share one `(M+1)`-dimensional coordinate array `C`
(dims `M, K₁,...,Kₘ`), each axis indexed via its own optional 1-D indexing
vector (empty ⇒ direct 1-based indexing, per Sect. 6.1.1).
"""
struct TableLookup{M,T<:Real,D}
    Ψ::NTuple{M,Vector{T}}
    C::Array{T,D}

    function TableLookup{M,T,D}(Ψ::NTuple{M,Vector{T}}, C::Array{T,D}) where {M,T<:Real,D}
        ndims(C) == M+1 || error("TableLookup: C must have M+1 = $(M+1) dimensions")
        size(C, 1) == M || error("TableLookup: size(C,1) must equal M = $M")
        for m in 1:M
            isempty(Ψ[m]) || length(Ψ[m]) == size(C, m+1) ||
                error("TableLookup: length(Ψ[$m]) must equal size(C,$(m+1))")
        end
        # Sect. 6.1.1: "degenerate axes are forbidden" for the joint M>1
        # case (unlike M=1, which explicitly allows Kₘ=1, Sect. 6.1.2) —
        # a Kₘ=1 axis here would make that dimension's contribution to the
        # multilinear interpolation identically constant, leaving the
        # M-dimensional Newton inverse with a structurally singular
        # Jacobian.
        M > 1 && any(m -> size(C, m+1) <= 1, 1:M) &&
            error("TableLookup: degenerate axes (Kₘ=1) are forbidden when M>1")
        return new{M,T,D}(Ψ, C)
    end
end
TableLookup(Ψ::NTuple{M,Vector{T}}, C::Array{T,D}) where {M,T<:Real,D} = TableLookup{M,T,D}(Ψ, C)

"""
Fractional index Υ of `ψ` in the monotonic (increasing or decreasing)
indexing vector `Ψ`, per Greisen et al. 2006, Sect. 6.1.1-6.1.2, Eq. (88).
Handles linear extrapolation beyond the end points (within half the
boundary spacing, or ±0.5 for a length-1 vector) and errors on an exact
match at a degenerate (repeated) index value, where the result is
undefined.
"""
function searchindex(Ψ::AbstractVector{<:Real}, ψ::Real)
    K = length(Ψ)
    if K == 1
        abs(ψ - Ψ[1]) <= 0.5 || return oftype(float(ψ), NaN)
        return oftype(float(ψ), 1)
    end

    # Normalize to increasing order so only one direction needs handling.
    s = Ψ[2] >= Ψ[1] ? 1 : -1
    Ψs = s .* Ψ
    ψs = s * ψ

    lo = Ψs[1] - (Ψs[2] - Ψs[1])/2
    hi = Ψs[K] + (Ψs[K] - Ψs[K-1])/2
    (lo <= ψs <= hi) || return oftype(float(ψ), NaN)

    k = if ψs < Ψs[1]
        1
    elseif ψs > Ψs[K]
        K - 1
    else
        something(findfirst(i -> Ψs[i] <= ψs <= Ψs[i+1], 1:K-1), K-1)
    end
    Ψk, Ψk1 = Ψs[k], Ψs[k+1]

    # Degenerate exact-match cases (Sect. 6.1.2): ψ exactly hits a
    # repeated index value, so the fractional index is ambiguous.
    Ψk == Ψk1 && return oftype(float(ψ), NaN)
    (ψs == Ψk1 && k+1 < K && Ψs[k+2] == Ψk1) && return oftype(float(ψ), NaN)
    (ψs == Ψk && k > 1 && Ψs[k-1] == Ψk) && return oftype(float(ψ), NaN)

    return k + (ψs - Ψk)/(Ψk1 - Ψk)
end

"Ensure a direct (no indexing vector) axis index lies in the valid extrapolation range, per Sect. 6.1.1."
function checkdirectindex(ψ::Real, K::Integer)
    (0.5 <= ψ <= K + 0.5) || return oftype(float(ψ), NaN)
    return ψ
end

"""
Interpolate (or extrapolate, by clamping to the first/last interval) a
vector `v` at the real-valued index `idx`. Used both for Eq. (89) (in the
`M=1` case) and for the inverse of Eq. (88) (interpolating an indexing
vector at a known fractional index), which the paper notes is the same
kind of operation.
"""
function interpvalue(v::AbstractVector{<:Real}, idx::Real)
    K = length(v)
    K == 1 && return float(v[1])
    k = clamp(floor(Int, idx), 1, K-1)
    return v[k] + (idx - k)*(v[k+1] - v[k])
end

"""
Multilinear interpolation (Eq. (89) generalized to `M` dimensions) of an
`M`-dimensional array `C` at the real-valued index tuple `idxs`, clamping
each dimension's interval to the first/last for extrapolation.
"""
function interpvalue(C::AbstractArray{<:Real,M}, idxs::NTuple{M,Real}) where M
    ks = ntuple(m -> size(C, m) == 1 ? 1 : clamp(floor(Int, idxs[m]), 1, size(C, m)-1), M)
    fracs = ntuple(m -> size(C, m) == 1 ? zero(float(idxs[m])) : idxs[m] - ks[m], M)
    total = zero(float(first(C)))
    for corner in Iterators.product(ntuple(_ -> (0, 1), M)...)
        w = prod(ntuple(m -> corner[m] == 0 ? (1 - fracs[m]) : fracs[m], M))
        w == 0 && continue
        total += w * C[ntuple(m -> ks[m] + corner[m], M)...]
    end
    return total
end

"""
Fractional index Υ such that interpolating `C` (Eq. (89)) at Υ gives
`target`, for the `M=1` case (Sect. 6.1.2's inverse construction): scan
`C` for a bracketing pair, skipping any pair whose corresponding indexing
values are equal (a zero-width degenerate interval that must not be
selected).
"""
function searchcoordinate(C::AbstractVector{<:Real}, Ψ::AbstractVector{<:Real}, target::Real)
    K = length(C)
    K == 1 && return oftype(float(target), 1)
    for k in 1:K-1
        Ck, Ck1 = C[k], C[k+1]
        between = (Ck <= target <= Ck1) || (Ck1 <= target <= Ck)
        between || continue
        !isempty(Ψ) && Ψ[k] == Ψ[k+1] && continue
        Ck == Ck1 && return oftype(float(target), k)
        return k + (target - Ck)/(Ck1 - Ck)
    end
    return oftype(float(target), NaN)
end

"""
`M`-dimensional Newton solve for Υ::NTuple{M,Real} such that
`interpvalue(Cslices[m], Υ) == target[m]` for every `m`, given an initial
guess `Υ0`. The general-`M` analogue of `newton_deproject`
(`src/projections/azimuthal.jl`): multilinear interpolation has no
closed-form inverse for `M>1`. `M` is fixed at the type level throughout
(`TableLookup{M,T,D}`), so the accumulator is kept as an `SVector{M}`
internally (`StaticArrays.setindex`, a non-mutating "functional update",
builds each Jacobian column) rather than a `Vector`/`Matrix` rebuilt with
`zeros`/`copy` every iteration — the public `NTuple`-based signature is
unchanged.
"""
function newton_tableinverse(Cslices::NTuple{M,AbstractArray}, target::NTuple{M,Real}, Υ0::NTuple{M,Real};
    maxiter::Int=100, tol::Real=1e-10, h::Real=1e-4) where M

    Υ = SVector{M}(float.(Υ0))
    for _ in 1:maxiter
        F = SVector(ntuple(m -> interpvalue(Cslices[m], Tuple(Υ)) - target[m], M))
        maximum(abs, F) < tol && return Tuple(Υ)

        J = reduce(hcat, ntuple(M) do j
            Υp, Υn = setindex(Υ, Υ[j] + h, j), setindex(Υ, Υ[j] - h, j)
            SVector(ntuple(m -> (interpvalue(Cslices[m], Tuple(Υp)) - interpvalue(Cslices[m], Tuple(Υn)))/2h, M))
        end)
        det(J) == 0 && return ntuple(_ -> oftype(float(first(Υ)), NaN), M)
        Υ = Υ - J \ F
    end
    return ntuple(_ -> oftype(float(first(Υ)), NaN), M)
end

"""
Functor applying the `-TAB` forward lookup (Greisen et al. 2006, Sect. 6):
per-axis index interpolation (Eq. (88)) followed by an `M`-dimensional
coordinate-array lookup (Eq. (89), multilinear for `M>1`). For `M=1`,
takes/returns a plain `Real` (`lookup(tbl)((ψ=2.3,)) == (C=...,)`); for
`M>1`, an `NTuple{M,Real}` (`lookup(tbl)((ψ=(2.3,4.1),)) == (C=(...,...),)`)
since there's no fixed set of field names for a general `M` — unlike
`redefine`, `-TAB` isn't tied to specific named physical quantities.
Registered with `InverseFunctions.jl` so that `inverse(lookup(tbl)) ==
lookup_inv(tbl)`.
"""
struct lookup{M,T<:Real,D}
    table::TableLookup{M,T,D}
end

function (f::lookup{M})(nt::NamedTuple) where M
    tbl = f.table
    ψ = M == 1 ? (nt.ψ,) : nt.ψ
    Υ = ntuple(M) do m
        isempty(tbl.Ψ[m]) ? checkdirectindex(ψ[m], size(tbl.C, m+1)) : searchindex(tbl.Ψ[m], ψ[m])
    end
    #  a pixel that is not in the table is not defined: NaN
    any(isnan, Υ) && return M == 1 ? (C = oftype(float(first(Υ)), NaN),) : (C = ntuple(_ -> oftype(float(first(Υ)), NaN), M),)
    C = ntuple(m -> interpvalue(selectdim(tbl.C, 1, m), Υ), M)
    return M == 1 ? (C = C[1],) : (C = C,)
end

"""
Functor applying the inverse `-TAB` lookup: given a coordinate value (or,
for `M>1`, an `NTuple{M,Real}` of them), recovers the corresponding
intermediate value(s) `ψ`. For `M=1` this is the direct construction given
in Sect. 6.1.2; for `M>1`, since multilinear interpolation has no
closed-form inverse, an `M`-dimensional Newton solve
(`newton_tableinverse`) is used instead. Registered with
`InverseFunctions.jl` so that `inverse(lookup_inv(tbl)) == lookup(tbl)`.
"""
struct lookup_inv{M,T<:Real,D}
    table::TableLookup{M,T,D}
end

function (f::lookup_inv{M})(nt::NamedTuple) where M
    tbl = f.table
    target = M == 1 ? (nt.C,) : nt.C
    Υ = if M == 1
        (searchcoordinate(selectdim(tbl.C, 1, 1), tbl.Ψ[1], target[1]),)
    else
        Cslices = ntuple(m -> selectdim(tbl.C, 1, m), M)
        Υ0 = ntuple(m -> (size(tbl.C, m+1) + 1)/2, M)
        Υn = newton_tableinverse(Cslices, target, Υ0)
        #  (the table is extrapolated by half a cell at most, as the pixels are: a coordinate that is farther is not in it)
        all(m -> 0.5 <= Υn[m] <= size(tbl.C, m+1) + 0.5, 1:M) ? Υn : ntuple(_ -> oftype(float(first(Υn)), NaN), M)
    end
    ψ = ntuple(m -> isnan(Υ[m]) ? Υ[m] : isempty(tbl.Ψ[m]) ? Υ[m] : interpvalue(tbl.Ψ[m], Υ[m]), M)
    return M == 1 ? (ψ = ψ[1],) : (ψ = ψ,)
end

inverse(f::lookup) = lookup_inv(f.table)
inverse(f::lookup_inv) = lookup(f.table)

outputkeys(::lookup) = (:C,)
outputkeys(::lookup_inv) = (:ψ,)
