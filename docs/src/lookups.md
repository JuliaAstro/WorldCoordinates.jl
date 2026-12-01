# Lookups and distortions

## Table lookup

The coordinate of an axis is looked up in a coordinate array with an optional indexing vector (`-TAB`, Paper III, Sect. 6): [`TableLookup`](@ref) is the table, [`lookup`](@ref) is the
functor from the index `ψ` to the coordinate `C`, and [`lookup_inv`](@ref) is its inverse. The coordinate array is interpolated linearly (multilinearly for the table of more than one
axis) and extrapolated half a cell beyond its ends, and not beyond: the position that is not in the table is `NaN`.

```@example lookups
using WorldCoordinates

table = TableLookup(([1.0, 2.0, 3.0, 4.0],), reshape([10.0, 20.0, 40.0, 70.0], 1, 4))
lookup(table)((ψ = 2.5,))
```

```@example lookups
inverse(lookup(table))((C = 30.0,))
```

```@example lookups
lookup(table)((ψ = 9.0,)), inverse(lookup(table))((C = 100.0,))
```

## Distortions

The distortions of Paper IV correct the pixel coordinates before the linear transformation (the prior corrections) or the intermediate pixel coordinates after it (the sequent ones):
`pⱼ′ = pⱼ + δⱼ(p)`. The correction of an axis is a [`PolynomialDistortion`](@ref), a [`GridDistortion`](@ref) (a lookup in an array, which is not extrapolated: `NaN` outside of it), a
[`CubicSplineDistortion`](@ref), or a [`BSplineDistortion`](@ref); [`Distortions`](@ref) collects the corrections of the axes, [`distort`](@ref) applies them, and [`distort_inv`](@ref)
finds the inverse by Newton's method.

```@example lookups
grid = GridDistortion((1.0,), (1.0,), (1.0,), [0.0, 1.0, 4.0, 9.0])
grid((2.5,)), grid((0.0,))
```
