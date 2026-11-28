"""
    onaxes(transform, indices, keys)

Functor applying `transform`, which maps a `NamedTuple` to a `NamedTuple`,
to some of the coordinates of a vector, and leaving the other coordinates as
they are: the coordinates `indices` of the vector are the values of the
`NamedTuple` with the field names `keys`, and the values of the `NamedTuple`
that `transform` returns replace them, in order. The transform has as many
output values as input values.

It joins the transforms of groups of axes into a transform of all of the
axes of an image, e.g., a celestial projection of axes 1 and 2 and a
spectral conversion of axis 3, the same as the concatenation (`&`) of
GWCS. Registered with `InverseFunctions.jl`, where the inverse has the
output keys of `transform` (see [`outputkeys`](@ref)) as its input keys, so
`transform` must have output keys that are known.

```julia
pixeltoworld = onaxes(deproject, (1, 2), (:x, :y)) ∘ affine_inv(a)
```
"""
struct onaxes{I<:Tuple,K<:Tuple,F}
    indices::I
    keys::K
    transform::F
    function onaxes(transform::F, indices::I, keys::K) where {F,I<:Tuple,K<:Tuple}
        length(indices) == length(keys) ||
            error("onaxes: there must be one key for each of the axes $indices, but there are $(length(keys)) keys")
        length(unique(indices)) == length(indices) ||
            error("onaxes: the axes $indices must be different")
        return new{I,K,F}(indices, keys, transform)
    end
end

function (f::onaxes)(v::AbstractVector{<:Real})
    input = NamedTuple{f.keys}(map(i -> v[i], f.indices))
    output = f.transform(input)
    length(output) == length(f.indices) ||
        error("onaxes: the transform returned $(length(output)) values for the axes $(f.indices)")
    return replaceaxes(float.(v), f.indices, values(output))
end

"The vector `v` with the values `x` in place of the coordinates `indices`."
function replaceaxes(v::StaticVector, indices::Tuple, x::Tuple)
    return foldl((a, (i, xi)) -> Base.setindex(a, xi, i), zip(indices, x); init=v)
end
function replaceaxes(v::AbstractVector, indices::Tuple, x::Tuple)
    out = collect(v)
    for (i, xi) in zip(indices, x)
        out[i] = xi
    end
    return out
end

function inverse(f::onaxes)
    keys = outputkeys(f.transform)
    keys isa Tuple ||
        error("onaxes: the inverse needs the output keys of the transform, which are not known (see outputkeys)")
    return onaxes(inverse(f.transform), f.indices, keys)
end
