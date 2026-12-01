using DataInterpolations: CubicSpline, BSplineInterpolation

"""
Common supertype for the distortion functions of Greisen, Calabretta, Valdes
& Allen 2004 ("Representations of distortions in FITS world coordinate
systems", Paper IV, unpublished draft), Sect. 3. Each concrete subtype
computes a single axis's correction `δ` as a function of `Nhat` already-
selected independent pixel (or intermediate-pixel) values; assembling
several of these into a correction for a full pixel vector, and applying it
as a prior or sequent correction (Sect. 2.1), is the job of [`Distortions`](@ref).
"""
abstract type AbstractDistortion end

"""
General polynomial distortion function (Paper IV, Sect. 2.5.1-2.5.2, 3.1):
the correction for one axis as a function of `Nhat` independent pixel
coordinates, via `K` auxiliary variables (Eq. (11)) and a fully general
polynomial (Eq. (12)) in the renormalized independent variables and the
auxiliary variables.

Renormalization (Sect. 2.5.2): p̂ₙ = (pₙ - offset[n])*scale[n].

Auxiliary variables (Eq. (11)): ρₖ = (auxconst[k] + Σₙ auxcoeff[k,n]*p̂ₙ^auxpower[k,n])^auxouterpower[k]
(the worked example in Sect. 3.1, ρ = √(x²+y²), sets auxouterpower=0.5,
auxcoeff=(1,1), auxpower=(2,2), auxconst=0).

Polynomial terms (Eq. (12)): δ = Σₘ termcoeff[m]*Πₙ p̂ₙ^termvarpower[m,n]*Πₖ ρₖ^termauxpower[m,k].
Per Sect. 3.1, if any factor in a term has zero base (and a nonzero power,
i.e. it actually participates), the whole term is taken to be zero rather
than evaluated (this is what makes indeterminate terms like x/ρ well
defined at the origin).
"""
struct PolynomialDistortion{Nhat,K,T<:Real,L} <: AbstractDistortion
    offset::NTuple{Nhat,T}
    scale::NTuple{Nhat,T}
    auxconst::NTuple{K,T}
    auxouterpower::NTuple{K,T}
    auxcoeff::SMatrix{K,Nhat,T,L}
    auxpower::SMatrix{K,Nhat,T,L}
    termcoeff::Vector{T}
    termvarpower::Matrix{T}
    termauxpower::Matrix{T}
end

function PolynomialDistortion(offset::NTuple{Nhat,<:Real}, scale::NTuple{Nhat,<:Real},
        auxconst::NTuple{K,<:Real}, auxouterpower::NTuple{K,<:Real},
        auxcoeff::AbstractMatrix{<:Real}, auxpower::AbstractMatrix{<:Real},
        termcoeff::AbstractVector{<:Real}, termvarpower::AbstractMatrix{<:Real},
        termauxpower::AbstractMatrix{<:Real}) where {Nhat,K}
    size(auxcoeff) == (K, Nhat) || error("PolynomialDistortion: auxcoeff must be K×Nhat = $K×$Nhat")
    size(auxpower) == (K, Nhat) || error("PolynomialDistortion: auxpower must be K×Nhat = $K×$Nhat")
    M = length(termcoeff)
    size(termvarpower) == (M, Nhat) || error("PolynomialDistortion: termvarpower must be M×Nhat = $M×$Nhat")
    size(termauxpower) == (M, K) || error("PolynomialDistortion: termauxpower must be M×K = $M×$K")
    T = float(promote_type(eltype(offset), eltype(scale), eltype(termcoeff),
                            eltype(auxcoeff), eltype(auxpower)))
    L = K*Nhat
    return PolynomialDistortion{Nhat,K,T,L}(
        T.(offset), T.(scale), T.(auxconst), T.(auxouterpower),
        SMatrix{K,Nhat,T,L}(auxcoeff), SMatrix{K,Nhat,T,L}(auxpower),
        T.(termcoeff), Matrix{T}(termvarpower), Matrix{T}(termauxpower))
end

"Convenience constructor for a polynomial distortion with no auxiliary variables (K=0)."
PolynomialDistortion(offset::NTuple{Nhat,<:Real}, scale::NTuple{Nhat,<:Real},
    termcoeff::AbstractVector{<:Real}, termvarpower::AbstractMatrix{<:Real}) where {Nhat} =
    PolynomialDistortion(offset, scale, (), (), zeros(0, Nhat), zeros(0, Nhat),
        termcoeff, termvarpower, zeros(length(termcoeff), 0))

function (f::PolynomialDistortion{Nhat,K})(p::NTuple{Nhat,Real}) where {Nhat,K}
    phat = ntuple(n -> (p[n] - f.offset[n])*f.scale[n], Nhat)
    ρ = ntuple(K) do k
        s = f.auxconst[k]
        for n in 1:Nhat
            f.auxpower[k,n] == 0 && continue
            s += f.auxcoeff[k,n]*phat[n]^f.auxpower[k,n]
        end
        return s^f.auxouterpower[k]
    end
    δ = zero(float(promote_type(eltype(phat), eltype(f.termcoeff))))
    for m in eachindex(f.termcoeff)
        term = f.termcoeff[m]
        zeroed = false
        for n in 1:Nhat
            λ = f.termvarpower[m,n]
            λ == 0 && continue
            if phat[n] == 0
                zeroed = true
                break
            end
            term *= phat[n]^λ
        end
        if !zeroed
            for k in 1:K
                μ = f.termauxpower[m,k]
                μ == 0 && continue
                if ρ[k] == 0
                    zeroed = true
                    break
                end
                term *= ρ[k]^μ
            end
        end
        δ += zeroed ? zero(term) : term
    end
    return δ
end
function (f::PolynomialDistortion{Nhat})(nt::NamedTuple) where Nhat
    p = Nhat == 1 ? (nt.p,) : nt.p
    return (δ = f(p),)
end

"""
Continuous distortion-array pixel-coordinate index of `p` along each of
`Nhat` axes (Paper IV, Sect. 3.4, Eq. (16)), NaN (the correction is not defined) if the point falls
outside the array `C` along any axis — unlike Paper III's `-TAB`,
Paper IV explicitly forbids extrapolation for distortion functions.
"""
function distortionindex(crpix::NTuple{Nhat,Real}, cdelt::NTuple{Nhat,Real}, crval::NTuple{Nhat,Real},
        C::AbstractArray{<:Real,Nhat}, p::NTuple{Nhat,Real}) where Nhat
    return ntuple(Nhat) do n̂
        idx = crpix[n̂] + (p[n̂] - crval[n̂])/cdelt[n̂]
        (1 <= idx <= size(C, n̂)) || return oftype(float(idx), NaN)
        idx
    end
end

"""
Grid-array distortion function, Paper IV's "Lookup" (Sect. 3.4, Eqs. (13),
(16)-(18)): the correction for one axis is read from a regularly-spaced
`Nhat`-dimensional array `C` of correction values via multilinear
interpolation, reusing [`interpvalue`](@ref) (the same multilinear
interpolation used for Paper III's `-TAB`, Eq. (89) there being the same
math as Eq. (17)-(18) here).
"""
struct GridDistortion{Nhat,T<:Real} <: AbstractDistortion
    "Distortion-array reference pixel, r̂"
    crpix::NTuple{Nhat,T}
    "Distortion-array grid step size, ŝ"
    cdelt::NTuple{Nhat,T}
    "Image pixel coordinate corresponding to crpix, ŵ"
    crval::NTuple{Nhat,T}
    C::Array{T,Nhat}
end
GridDistortion(crpix::NTuple{Nhat,<:Real}, cdelt::NTuple{Nhat,<:Real}, crval::NTuple{Nhat,<:Real},
    C::Array{<:Real,Nhat}) where {Nhat} =
    GridDistortion(promote(crpix, cdelt, crval)..., float.(C))

function (f::GridDistortion{Nhat})(p::NTuple{Nhat,Real}) where Nhat
    Υ = distortionindex(f.crpix, f.cdelt, f.crval, f.C, p)
    any(isnan, Υ) && return oftype(float(first(Υ)), NaN)
    return interpvalue(f.C, Υ)
end
function (f::GridDistortion{Nhat})(nt::NamedTuple) where Nhat
    p = Nhat == 1 ? (nt.p,) : nt.p
    return (δ = f(p),)
end

"""
Recursive tensor-product interpolation of an `N`-dimensional array `C` at
the continuous index tuple `Υ`, collapsing one dimension at a time: for
every fixed combination of the remaining dimensions' grid indices, a 1-D
interpolant is built along the current axis (via `make1d(values, 1:K)`) and
evaluated at that axis's coordinate. Used by [`CubicSplineDistortion`](@ref)
and [`BSplineDistortion`](@ref), which differ only in `make1d`.
"""
function tensorproductinterp(make1d, C::AbstractArray{<:Real,N}, Υ::NTuple{N,Real}) where N
    N == 0 && return C[]
    K = size(C, 1)
    t = Float64.(1:K)
    restdims = size(C)[2:end]
    reduced = Array{Float64}(undef, restdims...)
    for idx in CartesianIndices(restdims)
        u = vec(C[:, Tuple(idx)...])
        itp = make1d(u, t)
        reduced[idx] = itp(Υ[1])
    end
    return tensorproductinterp(make1d, reduced, Base.tail(Υ))
end

"""
Tensor-product cubic-spline distortion function, built on
`DataInterpolations.CubicSpline` for the 1-D basis along each axis. Unlike
[`GridDistortion`](@ref), this is **not** part of Paper IV: Sect. 3.2
("Cubic-spline") names this distortion code but gives no formula at all
(confirmed absent from WCSLIB 8.7's `dis.c`/`dis.h` too), so this is this
package's own convention for filling that gap, reusing the same grid-array/
`CRPIX`-`CDELT`-`CRVAL` indexing convention as [`GridDistortion`](@ref)
(Sect. 3.4, Eq. (16)) but with a global natural cubic spline along each axis
in place of multilinear interpolation.
"""
struct CubicSplineDistortion{Nhat,T<:Real,S} <: AbstractDistortion
    crpix::NTuple{Nhat,T}
    cdelt::NTuple{Nhat,T}
    crval::NTuple{Nhat,T}
    C::Array{T,Nhat}
    "Axis-1 splines, one per combination of the trailing `Nhat-1` axes' grid indices (flattened in `CartesianIndices` order), cached at construction since `f.C` never changes afterward"
    splines::Vector{S}
end
function CubicSplineDistortion(crpix::NTuple{Nhat,<:Real}, cdelt::NTuple{Nhat,<:Real}, crval::NTuple{Nhat,<:Real},
        C::Array{<:Real,Nhat}) where {Nhat}
    Cf = float.(C)
    t = Float64.(1:size(Cf, 1))
    restdims = size(Cf)[2:end]
    splines = vec([CubicSpline(vec(Cf[:, Tuple(idx)...]), t) for idx in CartesianIndices(restdims)])
    return CubicSplineDistortion(promote(crpix, cdelt, crval)..., Cf, splines)
end

function (f::CubicSplineDistortion{Nhat})(p::NTuple{Nhat,Real}) where Nhat
    Υ = distortionindex(f.crpix, f.cdelt, f.crval, f.C, p)
    any(isnan, Υ) && return oftype(float(first(Υ)), NaN)
    restdims = size(f.C)[2:end]
    reduced = Array{Float64}(undef, restdims...)
    for (k, idx) in enumerate(CartesianIndices(restdims))
        reduced[idx] = f.splines[k](Υ[1])
    end
    return tensorproductinterp((u, t) -> CubicSpline(u, t), reduced, Base.tail(Υ))
end
function (f::CubicSplineDistortion{Nhat})(nt::NamedTuple) where Nhat
    p = Nhat == 1 ? (nt.p,) : nt.p
    return (δ = f(p),)
end

"""
Tensor-product B-spline distortion function, built on
`DataInterpolations.BSplineInterpolation` for the 1-D basis along each axis
(using an average knot vector, appropriate for interpolation). As with
[`CubicSplineDistortion`](@ref), this is this package's own convention (not
part of Paper IV, see Sect. 3.3), reusing the same grid-array indexing
convention as [`GridDistortion`](@ref). `degree` (the B-spline degree) has
no paper or WCSLIB precedent; it is this convention's own parameter.
"""
struct BSplineDistortion{Nhat,T<:Real,S} <: AbstractDistortion
    crpix::NTuple{Nhat,T}
    cdelt::NTuple{Nhat,T}
    crval::NTuple{Nhat,T}
    C::Array{T,Nhat}
    degree::Int
    "Axis-1 splines, one per combination of the trailing `Nhat-1` axes' grid indices (flattened in `CartesianIndices` order), cached at construction since `f.C` never changes afterward"
    splines::Vector{S}
end
function BSplineDistortion(crpix::NTuple{Nhat,<:Real}, cdelt::NTuple{Nhat,<:Real}, crval::NTuple{Nhat,<:Real},
        C::Array{<:Real,Nhat}, degree::Integer) where {Nhat}
    Cf = float.(C)
    t = Float64.(1:size(Cf, 1))
    restdims = size(Cf)[2:end]
    splines = vec([BSplineInterpolation(vec(Cf[:, Tuple(idx)...]), t, Int(degree), :Average) for idx in CartesianIndices(restdims)])
    return BSplineDistortion(promote(crpix, cdelt, crval)..., Cf, Int(degree), splines)
end

function (f::BSplineDistortion{Nhat})(p::NTuple{Nhat,Real}) where Nhat
    Υ = distortionindex(f.crpix, f.cdelt, f.crval, f.C, p)
    any(isnan, Υ) && return oftype(float(first(Υ)), NaN)
    restdims = size(f.C)[2:end]
    reduced = Array{Float64}(undef, restdims...)
    for (k, idx) in enumerate(CartesianIndices(restdims))
        reduced[idx] = f.splines[k](Υ[1])
    end
    return tensorproductinterp((u, t) -> BSplineInterpolation(u, t, f.degree, :Average), reduced, Base.tail(Υ))
end
function (f::BSplineDistortion{Nhat})(nt::NamedTuple) where Nhat
    p = Nhat == 1 ? (nt.p,) : nt.p
    return (δ = f(p),)
end

"""
Collection of per-axis distortion corrections for an `N`-axis pixel vector
(Paper IV, Sect. 2.1, 2.5.1): `corrections[j]` is either `nothing` (axis `j`
is not corrected) or an [`AbstractDistortion`](@ref) giving axis `j`'s
correction as a function of the axes named in `axes[j]` (an `NTuple` of
source axis indices into the full `N`-vector, matching the axis-coupling of
Sect. 2.5.1). Whether a `Distortions` object represents a *prior* correction
(applied to raw pixel coordinates `p`, before [`affine_inv`](@ref)) or a
*sequent* correction (applied to intermediate pixel coordinates `q`, after
it) is purely a matter of where it is placed in a `∘` chain — the
mathematics (Sect. 2.1) does not distinguish them.
"""
struct Distortions{N,C<:Tuple,A<:Tuple} <: AbstractTransform
    corrections::C
    axes::A
    function Distortions(corrections::Tuple, axes::Tuple)
        length(corrections) == length(axes) ||
            error("Distortions: corrections and axes must have the same length")
        # Parametrizing on the concrete tuple types (rather than the
        # abstract `Tuple` supertype) lets the compiler infer d.corrections[j]
        # concretely once `j` is a compile-time-known index (see distort's
        # ntuple-based forward pass below) -- heterogeneous correction types
        # across axes (PolynomialDistortion/GridDistortion/nothing/...) are
        # still fully supported, only the *declared* field type is now
        # concrete per-instantiation, not the element types themselves.
        return new{length(corrections), typeof(corrections), typeof(axes)}(corrections, axes)
    end
end

"""
Functor applying a [`Distortions`](@ref) collection's forward correction to
a full pixel vector: `pⱼ′ = pⱼ + δⱼ(p[axes[j]])` for each axis `j` with a
defined correction, passing uncorrected axes through unchanged (Eqs. (3)-(6)
of Paper IV, generalized to any axis subset). Registered with
`InverseFunctions.jl` so that `inverse(distort(d)) == distort_inv(d)`.
"""
struct distort{T<:Distortions}
    transform::T
end
function _distortioncorrection(c::AbstractDistortion, jaxes::Tuple, p, j)
    inputs = ntuple(i -> p[jaxes[i]], length(jaxes))
    return p[j] + c(inputs)
end
_distortioncorrection(::Nothing, ::Nothing, p, j) = p[j]

function (f::distort{<:Distortions{N}})(p::AbstractVector{<:Real}) where N
    d = f.transform
    # ntuple (rather than a runtime `for j in eachindex(p)` loop) unrolls at
    # compile time, so each literal index j accesses d.corrections[j]/
    # d.axes[j] at a statically-known position in the (now concretely-typed,
    # see Distortions) heterogeneous tuple -- a runtime-variable index into
    # the same tuple would still be ::Any regardless of the field type.
    return SVector(ntuple(j -> _distortioncorrection(d.corrections[j], d.axes[j], p, j), N))
end
function (f::distort)(nt::NamedTuple)
    v = f(SVector(values(nt)))
    return NamedTuple{keys(nt)}(Tuple(v))
end

"""
Newton solve for `p` such that `p + Δ(p) == target`, given a vector-valued
correction function `Δ`. Starts from `p0 = target`, per Paper IV's own
observation (Sect. 1, 2.2) that distortion corrections are expected to be
small and smoothly varying, which promotes rapid convergence. Generalizes
`newton_tableinverse` (`table.jl`).
"""
function newton_distortinverse(Δ::Function, target::AbstractVector{<:Real};
    maxiter::Int=100, tol::Real=1e-10, h::Real=1e-6)

    N = length(target)
    p = float.(copy(target))
    for _ in 1:maxiter
        F = p .+ Δ(p) .- target
        any(isnan, F) && return p .* NaN
        maximum(abs, F) < tol && return p

        J = zeros(eltype(F), N, N)
        for j in 1:N
            pp = copy(p); pp[j] += h
            pn = copy(p); pn[j] -= h
            J[:, j] = ((pp .+ Δ(pp)) .- (pn .+ Δ(pn))) ./ 2h
        end
        δ = J \ F
        p .-= δ
    end
    return p .* NaN
end

"""
Same as the general `AbstractVector` method above, specialized for
`StaticVector` targets (`SVector`, in practice): builds the Jacobian via
`StaticArrays.setindex` (a non-mutating "functional update", returning a
new `SVector` with one element replaced) and solves with `SMatrix`'s own
allocation-free `\\`, instead of `zeros`/`copy`-ing a `Vector`/`Matrix`
every iteration. `distort_inv`'s and `lookup_inv`'s callers construct an
`SVector` target, so this method is the one actually hit in practice —
the `AbstractVector` method remains as a fallback for arbitrary/non-
static-sized use.
"""
function newton_distortinverse(Δ::Function, target::StaticVector{N,<:Real};
    maxiter::Int=100, tol::Real=1e-10, h::Real=1e-6) where N

    p = float.(target)
    for _ in 1:maxiter
        F = p .+ Δ(p) .- target
        any(isnan, F) && return p .* NaN
        maximum(abs, F) < tol && return p

        J = reduce(hcat, ntuple(N) do j
            pp, pn = setindex(p, p[j] + h, j), setindex(p, p[j] - h, j)
            ((pp .+ Δ(pp)) .- (pn .+ Δ(pn))) ./ 2h
        end)
        p = p - J \ F
    end
    return p .* NaN
end

"""
Functor applying the inverse of a [`Distortions`](@ref) collection's
correction: given the corrected pixel vector, recovers the original pixel
vector via [`newton_distortinverse`](@ref) (distortion functions have no
general analytic inverse, Paper IV, Sect. 2.2). Registered with
`InverseFunctions.jl` so that `inverse(distort_inv(d)) == distort(d)`.
"""
struct distort_inv{T<:Distortions}
    transform::T
end
function (f::distort_inv{<:Distortions{N}})(target::AbstractVector{<:Real}) where N
    d = f.transform
    function Δ(p)
        return SVector(ntuple(N) do j
            d.corrections[j] === nothing ? zero(eltype(p)) :
                d.corrections[j](ntuple(i -> p[d.axes[j][i]], length(d.axes[j])))
        end)
    end
    return newton_distortinverse(Δ, SVector{N}(target))
end
function (f::distort_inv)(nt::NamedTuple)
    v = f(SVector(values(nt)))
    return NamedTuple{keys(nt)}(Tuple(v))
end

inverse(f::distort) = distort_inv(f.transform)
inverse(f::distort_inv) = distort(f.transform)

outputkeys(::distort) = :passthrough
outputkeys(::distort_inv) = :passthrough
