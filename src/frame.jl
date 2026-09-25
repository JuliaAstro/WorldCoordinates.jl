"""
Default `(unit, type)` metadata for the package's existing, documented,
one-symbol-one-meaning `NamedTuple` keys used throughout transform.jl,
projection.jl, spectral.jl, and grism.jl (e.g. `spectralsymbol`, and the
`x,y`/`ϕ,θ`/`α,δ`/`γ`/`w` conventions). A [`Frame`](@ref) axis name found
here has its `unit`/`type` auto-filled unless given explicitly; axis names
outside this registry (e.g. `-TAB`'s `ψ`/`C`, which is deliberately generic,
see [`TableLookup`](@ref)) default to `:unknown`/`:unknown` unless given
explicitly.

`type` here denotes the axis's physical type (GWCS's `axis_physical_types`),
not this package's unrelated [`SpectralType`](@ref) family.
"""
const AXIS_REGISTRY = Dict{Symbol, NamedTuple{(:unit, :type), Tuple{Symbol,Symbol}}}(
    :x  => (unit=:pix, type=:pixel),
    :y  => (unit=:pix, type=:pixel),
    :ϕ  => (unit=:deg, type=:native_longitude),
    :θ  => (unit=:deg, type=:native_latitude),
    :α  => (unit=:deg, type=:pos_eq_ra),
    :δ  => (unit=:deg, type=:pos_eq_dec),
    :γ  => (unit=:deg, type=:grism_angle),
    :w  => (unit=:pix, type=:pixel),
    :ν  => (unit=:Hz,  type=:em_freq),
    :λ  => (unit=:m,   type=:em_wl),
    :λₐ => (unit=:m,   type=:em_wl_air),
    :v  => (unit=Symbol("m/s"), type=:radial_velocity_apparent),
    :V  => (unit=Symbol("m/s"), type=:radial_velocity_radio),
    :E  => (unit=:J,   type=:em_energy),
    :κ  => (unit=Symbol("1/m"), type=:em_wavenumber),
    :Z  => (unit=Symbol("m/s"), type=:radial_velocity_optical),
    :z  => (unit=:dimensionless, type=:redshift),
    :β  => (unit=:dimensionless, type=:beta_factor),
)

"""
Metadata describing one coordinate frame in a [`Graph`](@ref): a `name`
identifying the frame, the `NamedTuple` field names (`axes`) that a
graph step's transform uses for this frame's coordinates, the `unit` and
physical `type` of each axis (auto-filled from [`AXIS_REGISTRY`](@ref) when
not given explicitly), and an optional reference `frame` (e.g. `:ICRS`),
which has no default since it is instance-specific rather than implied by
the axis names alone.

Pure metadata: a `Frame` carries no behavior and is never itself evaluated —
see [`Graph`](@ref) for how frames attach to the actual transform
functors.
"""
struct Frame{N}
    name::Symbol
    axes::NTuple{N,Symbol}
    unit::NTuple{N,Symbol}
    type::NTuple{N,Symbol}
    frame::Any
end

function Frame(name::Symbol, axes::NTuple{N,Symbol};
        unit::Union{NTuple{N,Symbol},Nothing}=nothing,
        type::Union{NTuple{N,Symbol},Nothing}=nothing,
        frame=nothing) where N
    default(s) = get(AXIS_REGISTRY, s, (unit=:unknown, type=:unknown))
    u = unit === nothing ? ntuple(i -> default(axes[i]).unit, N) : unit
    t = type === nothing ? ntuple(i -> default(axes[i]).type, N) : type
    return Frame{N}(name, axes, u, t, frame)
end

"""
The `NamedTuple` keys a transform functor produces when called, for
statically verifying (at [`Graph`](@ref) construction) that one step's
transform actually produces the next step's declared [`Frame`](@ref)
`axes`. Returns one of:
- `NTuple{N,Symbol}`, for a functor whose output keys are fixed regardless
  of input (e.g. `outputkeys(::rotate) == (:ϕ, :θ)`).
- `:passthrough`, for a functor whose output keys equal whatever keys its
  input had (e.g. `affine`/`affine_inv`/`distort`/`distort_inv`, which are
  all documented as reusing the caller's own field names).
- `nothing`, the fallback for any callable with no more specific method —
  meaning "unverifiable," so [`Graph`](@ref) construction silently skips
  the check for that step rather than erroring on an unrecognized
  transform.

Extend this for a custom transform type by adding your own method, e.g.
`outputkeys(::MyTransform) = (:a, :b)`.
"""
function outputkeys end

outputkeys(::Any) = nothing

outputkeys(::typeof(identity)) = :passthrough

"""
Resolves a [`ComposedFunction`](@extref Base)'s output keys by recursing
through pass-through outer layers: a fixed-key layer's output never depends
on its input, so it's always correct to stop as soon as one is found; a
pass-through layer never determines the real answer on its own, so it's
always correct to keep recursing inward past it. Sound regardless of how
deeply or in which associativity order the chain nests.
"""
function outputkeys(c::ComposedFunction)
    o = outputkeys(c.outer)
    return o === :passthrough ? outputkeys(c.inner) : o
end

"""
A named, ordered sequence of [`Frame`](@ref)s and the transforms connecting
them, constructed GWCS-style from `frame => transform` pairs, ordered from
the graph's input frame to its output frame:

```julia
Graph(pixelframe => pixeltocelestial, skyframe => nothing)
```

Every step's transform must be given except the last, which has none (it
only names the graph's output frame). The composed forward evaluation is
precomputed once at construction (`forward`), so calling a `Graph`
(`p(x)`, or `x |> p`) costs nothing beyond evaluating the same `∘` chain a
caller would have written by hand.

Unlike every other "data" struct in this package (`Affine`, `Spherical`,
etc.), a `Graph` is itself callable rather than requiring a separate
lowercase functor wrapper: there is no "parameters vs. evaluation" split to
preserve here, since `forward` already *is* the precomputed composed
closure.
"""
struct Graph{S<:Tuple,F}
    steps::S
    forward::F

    function Graph(steps::Vararg{Pair{<:Frame},N}) where N
        N >= 1 || error("Graph: at least one step is required")
        transforms = [last(s) for s in steps[1:end-1]]
        any(isnothing, transforms) &&
            error("Graph: only the last step may have no transform")
        last(steps[end]) === nothing ||
            error("Graph: the last step must have no transform (it only names the output frame)")
        for i in 1:N-1
            framei, transformi = steps[i]
            framenext = first(steps[i+1])
            ok = outputkeys(transformi)
            if ok isa Tuple
                Set(ok) == Set(framenext.axes) ||
                    error("Graph: step $i's transform produces keys $ok, but frame :$(framenext.name) declares axes $(framenext.axes)")
            elseif ok === :passthrough
                Set(framei.axes) == Set(framenext.axes) ||
                    error("Graph: step $i's transform passes keys through unchanged, but frame :$(framei.name) axes $(framei.axes) don't match frame :$(framenext.name) axes $(framenext.axes)")
            end
        end
        forward = foldl((acc, t) -> t ∘ acc, transforms; init=identity)
        return new{typeof(steps),typeof(forward)}(steps, forward)
    end
end

(p::Graph)(x) = p.forward(x)

"The ordered tuple of [`Frame`](@ref)s in a [`Graph`](@ref)."
frames(p::Graph) = map(first, p.steps)

"The ordered tuple of frame names in a [`Graph`](@ref), see [`frames`](@ref)."
framenames(p::Graph) = map(f -> f.name, frames(p))

"The first (input) [`Frame`](@ref) of a [`Graph`](@ref)."
inputframe(p::Graph) = first(frames(p))

"The last (output) [`Frame`](@ref) of a [`Graph`](@ref)."
outputframe(p::Graph) = last(frames(p))

"""
The transform between two named frames of a [`Graph`](@ref), in either
direction: if `from` precedes `to` in the graph, the forward
sub-composition is returned directly; if `from` follows `to`, the
sub-composition from `to` to `from` is computed and then inverted via
[`inverse`](@ref).
"""
function getgraph(p::Graph, from::Symbol, to::Symbol)
    names = framenames(p)
    i, j = findfirst(==(from), names), findfirst(==(to), names)
    i === nothing && error("getgraph: unknown frame name `$from`")
    j === nothing && error("getgraph: unknown frame name `$to`")
    transforms = [last(s) for s in p.steps]
    i == j && return identity
    lo, hi = minmax(i, j)
    sub = foldl((acc, t) -> t ∘ acc, transforms[lo:hi-1]; init=identity)
    return i < j ? sub : inverse(sub)
end

"""
The reverse of a [`Graph`](@ref): frame order reversed, and each
transform replaced by its own [`inverse`](@ref). Registered with
`InverseFunctions.jl`.
"""
function inverse(p::Graph)
    fs = frames(p)
    n = length(fs)
    transforms = [last(s) for s in p.steps[1:end-1]]
    revtransforms = reverse(inverse.(transforms))
    newsteps = ntuple(n) do k
        fr = fs[n - k + 1]
        k < n ? (fr => revtransforms[k]) : (fr => nothing)
    end
    return Graph(newsteps...)
end

function Base.show(io::IO, p::Graph)
    println(io, "  From      Transform")
    for s in p.steps
        fr, t = s
        label = t === nothing ? "None" : string(nameof(typeof(t)))
        println(io, "  ", fr.name, "      ", label)
    end
end
