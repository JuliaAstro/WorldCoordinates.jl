"""
The supertype of the transforms that have the parameters of a transformation of coordinates, e.g., [`Affine`](@ref), [`Spherical`](@ref), and [`Grism`](@ref), and are composed with `∘`.
"""
abstract type AbstractTransform end


"""
Linear transformation between pixel and intermediate world coordinates,
combining a translation to the reference pixel, a matrix encoding rotation
and skew, and a per-axis scale factor.

See Greisen & Calabretta 2002, section 2.1, Eq. (3).
"""
struct Affine{N,T<:Real,L} <: AbstractTransform
    "Pixel coordinates of the reference point"
    shift::SVector{N,T}
    "Linear transformation matrix, e.g. rotation and skew"
    shear::SMatrix{N,N,T,L}
    "Coordinate increment per axis at the reference point"
    scale::SVector{N,T}
    "Inverse of `shear`, cached at construction since `forward` needs it on every call"
    invshear::SMatrix{N,N,T,L}
end

"""
Outer constructor accepting plain `AbstractVector`/`AbstractMatrix` (as
built by e.g. `fitsinterface/transform.jl`'s `affineheader` from
runtime-determined-`n` header values), converting to `SVector`/`SMatrix`
internally — the same "accept generic input, store as `StaticArrays`"
pattern already used by [`PolynomialDistortion`](@ref). Since real WCS
images have a handful of axes at most, every per-point `affine`/
`affine_inv` evaluation then stays stack-allocated instead of paying for
a `Vector`/`Matrix` heap allocation on every call.
"""
function Affine(shift::AbstractVector{<:Real}, shear::AbstractMatrix{<:Real}, scale::AbstractVector{<:Real})
    N = length(shift)
    length(scale) == N ||
        error("Affine: scale must have length N = $N")
    size(shear) == (N, N) ||
        error("Affine: shear must be N×N = $N×$N")
    T = float(promote_type(eltype(shift), eltype(shear), eltype(scale)))
    L = N*N
    shearS = SMatrix{N,N,T,L}(shear)
    return Affine{N,T,L}(SVector{N,T}(shift), shearS, SVector{N,T}(scale), inv(shearS))
end

"""
Functor applying the forward direction of an [`Affine`](@ref) transform
(world to pixel coordinates). Accepts either a vector or a NamedTuple; since
`Affine` is dimension-generic rather than fixed to a particular axis naming,
the NamedTuple form reuses whatever field names it is given, e.g.
`affine(a)((x=.., y=..))` returns `(x=.., y=..)`. Registered with
`InverseFunctions.jl` so that `inverse(affine(a)) == affine_inv(a)`.
"""
struct affine{T<:Affine}
    transform::T
end
function (f::affine)(world::AbstractVector{<:Real})
    return f.transform.invshear * (world ./ f.transform.scale) .+ f.transform.shift
end
function (f::affine)(world::NamedTuple)
    v = f(SVector(values(world)))
    return NamedTuple{keys(world)}(Tuple(v))
end

"""
Functor applying the reverse direction of an [`Affine`](@ref) transform
(pixel to world coordinates), reusing whatever field names its NamedTuple
argument has (see [`affine`](@ref)). Registered with `InverseFunctions.jl`
so that `inverse(affine_inv(a)) == affine(a)`.
"""
struct affine_inv{T<:Affine}
    transform::T
end
function (f::affine_inv)(pixel::AbstractVector{<:Real})
    return f.transform.scale .* (f.transform.shear * (pixel .- f.transform.shift))
end
function (f::affine_inv)(pixel::NamedTuple)
    v = f(SVector(values(pixel)))
    return NamedTuple{keys(pixel)}(Tuple(v))
end

inverse(f::affine) = affine_inv(f.transform)
inverse(f::affine_inv) = affine(f.transform)

outputkeys(::affine) = :passthrough
outputkeys(::affine_inv) = :passthrough

"""
Rotation of the native spherical coordinate system, in which a projection is
defined with its pole at the fiducial point, onto the celestial coordinate
system in which the sky is observed.

See Calabretta & Greisen 2002, section 2.3 and Appendix B.
"""
struct Spherical{T<:Real} <: AbstractTransform
    "Native longitude & latitude of the fiducial point"
    ϕ₀::T
    θ₀::T
    "Celestial longitude & latitude of the fiducial point"
    α₀::T
    δ₀::T
    "Native longitude & latitude of the celestial pole"
    ϕₚ::T
    θₚ::T
    "Celestial longitude & latitude of the native pole"
    αₚ::T
    δₚ::T
end

"""
Default native longitude of the celestial pole, ϕₚ, when not otherwise
specified: this is the condition for the celestial latitude to increase in
the same direction as the native latitude at the fiducial point.

See Calabretta & Greisen 2002, section 2.2, as corrected by Calabretta &
Greisen 2013 (errata, correction 2.1): the default is ϕ₀ (not 0°) for
δ₀ ≥ θ₀, or ϕ₀ + 180° (not 180°) for δ₀ < θ₀ — the original paper omitted
the ϕ₀ term, which only matters when a non-zero ϕ₀ has been set via the
longitude axis's PVi_1a card.
"""
defaultlonpole(ϕ₀::Real, δ₀::Real, θ₀::Real) = δ₀ >= θ₀ ? ϕ₀ : ϕ₀ + oftype(ϕ₀, 180)

"""
Celestial longitude and latitude (αₚ, δₚ) of the native pole, given the
native longitude and latitude of the fiducial point (ϕ₀, θ₀), the celestial
longitude and latitude of the fiducial point (α₀, δ₀), and the native
longitude of the celestial pole (ϕₚ).

For the zenithal case θ₀ = 90°, (αₚ, δₚ) = (α₀, δ₀) directly (section 2.3).
Otherwise this implements the general non-polar case of section 2.4,
Eq. (8)-(10): Eq. (8) generally admits two solutions for δₚ, of which the
one closest to `latpole` (default 90°, the "northerly" convention) is
chosen; where only one solution is valid, `latpole` is ignored. In the
degenerate case θ₀ = 0, δ₀ = 0, ϕₚ - ϕ₀ = ±90°, δₚ is not determined by
Eq. (8) at all and is `latpole`: Paper II has no default for it there, but WCSLIB
uses the default of `latpole`, 90°, as it is done here.

See Calabretta & Greisen 2002, section 2.4.

Following Calabretta & Greisen's own reference implementation (WCSLIB's
`celset`), a tolerance of 1e-10° is used throughout: `θ₀` marginally beyond
±90° is clamped rather than rejected, an `Eq. (8)` argument marginally
outside [-1,1] is clamped to ±1 rather than rejected, and a δₚ solution
marginally outside [-90°,90°] is treated as valid and clamped.
"""
function nativepole(ϕ₀::Real, θ₀::Real, α₀::Real, δ₀::Real, ϕₚ::Real; latpole::Union{Real,Nothing}=nothing)
    tol = 1e-10
    if abs(θ₀) > 90
        abs(θ₀) > 90 + tol && error("θ₀ is out of range: |θ₀| = $(abs(θ₀)) > 90°")
        θ₀ = clamp(θ₀, -90, 90)
    end
    θ₀ == 90 && return (α₀, δ₀)

    Δϕ = mod(ϕₚ - ϕ₀ + 180, 360) - 180
    if θ₀ == 0 && δ₀ == 0 && abs(Δϕ) == 90
        # δp is LATPOLE, which is 90° if it is not given (Paper II has no default here, WCSLIB does)
        # Errata correction 2.6: LATPOLEa outside [-90°,90°] denotes δp=±90°.
        δₚ = clamp(latpole === nothing ? oftype(float(δ₀), 90) : latpole, -90, 90)
        return (nativepolelongitude(ϕ₀, θ₀, α₀, δ₀, ϕₚ, δₚ), δₚ)
    end

    base = atand(sind(θ₀), cosd(θ₀)*cosd(Δϕ))
    argcos = sind(δ₀)/sqrt(1 - (cosd(θ₀)*sind(Δϕ))^2)
    if abs(argcos) > 1
        abs(argcos) - 1 > tol && error("no solution for δₚ: ϕ₀, θ₀, α₀, δ₀, and ϕₚ are inconsistent")
        argcos = sign(argcos)*one(argcos)
    end
    offset = acosd(argcos)

    #  the two solutions are angles, which are a latitude of the sphere if they are in (-90°, 90°) after they are put in (-180°, 180°]: 330° is -30°
    wrap(a) = mod(a + 180, 360) - 180
    δp1, δp2 = wrap(base + offset), wrap(base - offset)
    valid1, valid2 = abs(δp1) < 90 + tol, abs(δp2) < 90 + tol
    !valid1 && !valid2 && error("no valid solution for δₚ")

    lp = latpole === nothing ? oftype(δ₀, 90) : latpole
    δₚ = if valid1 && valid2
        abs(δp1 - lp) <= abs(δp2 - lp) ? δp1 : δp2
    else
        valid1 ? δp1 : δp2
    end
    δₚ = clamp(δₚ, -90, 90)

    return (nativepolelongitude(ϕ₀, θ₀, α₀, δ₀, ϕₚ, δₚ), δₚ)
end

"""
Celestial longitude αₚ of the native pole given δₚ, the third step of
[`nativepole`](@ref) (Eq. (9)-(10)), handling the two special cases where
Eq. (9)-(10) are degenerate: δ₀ = ±90° (αₚ is simply undefined, so we take
αₚ = α₀ by convention), and δₚ = ±90°.
"""
function nativepolelongitude(ϕ₀::Real, θ₀::Real, α₀::Real, δ₀::Real, ϕₚ::Real, δₚ::Real)
    abs(δ₀) == 90 && return α₀
    δₚ == 90 && return α₀ + ϕₚ - ϕ₀ - 180
    δₚ == -90 && return α₀ - ϕₚ + ϕ₀

    sinarg = sind(ϕₚ - ϕ₀)*cosd(θ₀)/cosd(δ₀)
    cosarg = (sind(θ₀) - sind(δₚ)*sind(δ₀))/(cosd(δₚ)*cosd(δ₀))
    return α₀ - atand(sinarg, cosarg)
end

"""
Rotation matrix R such that native direction cosines (l,m,n) = R * (l',m',n'),
where (l',m',n') are the corresponding celestial direction cosines, per
Calabretta & Greisen 2002, Appendix B.1, Eq. (B.1)-(B.2). Depends only on
(αₚ, δₚ, ϕₚ): the native latitude of the celestial pole, θₚ, does not enter
the rotation itself and is otherwise used only to derive these from the
FITS header keywords.
"""
function rotationmatrix(sphere::Spherical)
    αₚ, δₚ, ϕₚ = sphere.αₚ, sphere.δₚ, sphere.ϕₚ
    r11 = -sind(αₚ)*sind(ϕₚ) - cosd(αₚ)*cosd(ϕₚ)*sind(δₚ)
    r12 =  cosd(αₚ)*sind(ϕₚ) - sind(αₚ)*cosd(ϕₚ)*sind(δₚ)
    r13 =  cosd(ϕₚ)*cosd(δₚ)
    r21 =  sind(αₚ)*cosd(ϕₚ) - cosd(αₚ)*sind(ϕₚ)*sind(δₚ)
    r22 = -cosd(αₚ)*cosd(ϕₚ) - sind(αₚ)*sind(ϕₚ)*sind(δₚ)
    r23 =  sind(ϕₚ)*cosd(δₚ)
    r31 =  cosd(αₚ)*cosd(δₚ)
    r32 =  sind(αₚ)*cosd(δₚ)
    r33 =  sind(δₚ)
    return SMatrix{3,3}(r11, r21, r31, r12, r22, r32, r13, r23, r33)
end

"""
Elemental rotation matrix about the x-axis by `θ` degrees (positive `θ` =
counterclockwise looking down the +x axis, i.e. a passive/frame rotation —
matches `astropy.modeling.rotations`/SOFA.jl's `Rx` convention, except in
degrees rather than radians, consistent with every angle elsewhere in
this package). Compose a rotation sequence with ordinary matrix
multiplication, e.g. `Rz(γ)*Ry(β)*Rx(α)` applies `Rx(α)` first, then
`Ry(β)`, then `Rz(γ)`.
"""
Rx(θ::Real) = SMatrix{3,3}(1, 0, 0, 0, cosd(θ), -sind(θ), 0, sind(θ), cosd(θ))

"Elemental rotation matrix about the y-axis by `θ` degrees. See [`Rx`](@ref)."
Ry(θ::Real) = SMatrix{3,3}(cosd(θ), 0, sind(θ), 0, 1, 0, -sind(θ), 0, cosd(θ))

"Elemental rotation matrix about the z-axis by `θ` degrees. See [`Rx`](@ref)."
Rz(θ::Real) = SMatrix{3,3}(cosd(θ), -sind(θ), 0, sind(θ), cosd(θ), 0, 0, 0, 1)

"""
Functor applying the forward direction of a [`Spherical`](@ref) transform
(celestial to native coordinates). Registered with `InverseFunctions.jl` so
that `inverse(rotate(s)) == rotate_inv(s)`.
"""
struct rotate{T<:Spherical}
    transform::T
end
function (f::rotate)(celest::NamedTuple)
    #  a coordinate that is not finite, or a latitude that is not on the sphere, is not a point of the sky: it is NaN (the trigonometric functions of an infinite number are errors)
    valid = isfinite.(celest.α) .& isfinite.(celest.δ) .& (abs.(celest.δ) .<= 90 + 1e-9)
    α, δ = ifelse.(valid, celest.α, NaN), ifelse.(valid, celest.δ, NaN)
    R = rotationmatrix(f.transform)
    lp, mp, np = cosd.(δ).*cosd.(α), cosd.(δ).*sind.(α), sind.(δ)
    l = R[1,1].*lp .+ R[1,2].*mp .+ R[1,3].*np
    m = R[2,1].*lp .+ R[2,2].*mp .+ R[2,3].*np
    n = R[3,1].*lp .+ R[3,2].*mp .+ R[3,3].*np
    return (ϕ=atand.(m, l), θ=asind.(clamp.(n, -1, 1)))
end

"""
Functor applying the reverse direction of a [`Spherical`](@ref) transform
(native to celestial coordinates). Registered with `InverseFunctions.jl` so
that `inverse(rotate_inv(s)) == rotate(s)`.
"""
struct rotate_inv{T<:Spherical}
    transform::T
end
function (f::rotate_inv)(world::NamedTuple)
    ϕ, θ = world.ϕ, world.θ
    R = rotationmatrix(f.transform)
    l, m, n = cosd.(θ).*cosd.(ϕ), cosd.(θ).*sind.(ϕ), sind.(θ)
    # transpose of R, since R is orthogonal (a proper rotation) and this is its inverse
    lp = R[1,1].*l .+ R[2,1].*m .+ R[3,1].*n
    mp = R[1,2].*l .+ R[2,2].*m .+ R[3,2].*n
    np = R[1,3].*l .+ R[2,3].*m .+ R[3,3].*n
    #  a native latitude that is not on the sphere, or a native longitude that is not in (-180°, 180°], is not a point of the sky (WCSLIB has them invalid)
    valid = (abs.(θ) .<= 90 + 1e-9) .& (abs.(ϕ) .<= 180 + 1e-9)
    return (α=ifelse.(valid, atand.(mp, lp), NaN), δ=ifelse.(valid, asind.(clamp.(np, -1, 1)), NaN))
end

inverse(f::rotate) = rotate_inv(f.transform)
inverse(f::rotate_inv) = rotate(f.transform)

outputkeys(::rotate) = (:ϕ, :θ)
outputkeys(::rotate_inv) = (:α, :δ)

"""
Embed a point on the unit sphere, given as native spherical coordinates
`(ϕ,θ)` in degrees, as Cartesian `(x,y,z)`. Registered with
`InverseFunctions.jl` so that `inverse(asunitsphere) == asunitsphere_inv`.

A plain function rather than a struct-wrapped functor (unlike every other
transform in this package): it has no parameters to hold, matching
`n_air`/`rotationmatrix`/`nativepole`'s existing precedent for fixed-
formula transforms.

See gwcs's `geometry.SphericalToCartesian`. gwcs's `ToDirectionCosines`/
`FromDirectionCosines` (a vector's direction cosines, treating it as
`(x,y,1)` regardless of its actual `z`) are *not* ported here: composing
`asunitsphere`/`asunitsphere_inv` with `project`/`deproject` of `Gnomonic`,
using its natural (unscaled-by-`rad2deg(1)`) radius, reproduces the same
geometry (up to a `φ=0`-axis relabeling), so a separate implementation
would be redundant.
"""
asunitsphere(nt::NamedTuple) = (x=cosd(nt.θ)*cosd(nt.ϕ), y=cosd(nt.θ)*sind(nt.ϕ), z=sind(nt.θ))

"""
Recover native spherical coordinates `(ϕ,θ)`, in degrees, from a Cartesian
point `(x,y,z)` (assumed on, or radially projected onto, the unit sphere).
Registered with `InverseFunctions.jl` so that `inverse(asunitsphere_inv)
== asunitsphere`.
"""
asunitsphere_inv(nt::NamedTuple) = (ϕ=atand(nt.y, nt.x), θ=atand(nt.z, hypot(nt.x, nt.y)))

inverse(::typeof(asunitsphere)) = asunitsphere_inv
inverse(::typeof(asunitsphere_inv)) = asunitsphere

outputkeys(::typeof(asunitsphere)) = (:x, :y, :z)
outputkeys(::typeof(asunitsphere_inv)) = (:ϕ, :θ)
