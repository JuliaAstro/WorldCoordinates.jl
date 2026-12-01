# Pipelines

A transformation is a small object, a *functor*, that is applied to a `NamedTuple` and returns a `NamedTuple`. The compose operator, `∘`, joins the functors into a pipeline, a pipeline
is applied to data with a call or with `|>`, and `inverse` (from [InverseFunctions.jl](https://github.com/JuliaMath/InverseFunctions.jl)) is the inverse of a functor or of a pipeline.

The steps of the FITS WCS (Paper I, Sect. 2) from the pixel `p` of an image to its world coordinates are the linear transformation to the intermediate world coordinates, the projection
of the plane onto the sphere of the native coordinates, and the rotation of the native sphere to the celestial one:

| Step | Functors (pixel to world) | Keys |
|:-----|:--------------------------|:-----|
| Linear transformation | [`affine_inv`](@ref) of an [`Affine`](@ref) | `(x, y)` |
| Projection | [`deproject`](@ref) of a projection | `(ϕ, θ)` |
| Spherical rotation | [`rotate_inv`](@ref) of a [`Spherical`](@ref) | `(α, δ)` |

The functors of the other direction are [`affine`](@ref), [`project`](@ref), and [`rotate`](@ref).

## The linear transformation

[`Affine`](@ref) has the pixel of the reference point (`CRPIX`), the matrix (`PC` or `CD`), and the scale (`CDELT`) of Eq. 3 of Paper I.

```@example pipelines
using WorldCoordinates

a = Affine([256.0, 257.0], [1.0 0.0; 0.0 1.0], [-0.003, 0.003])
affine_inv(a)([1.0, 2.0])
```

## The rotation of the sphere

[`Spherical`](@ref) has the native and the celestial coordinates of the fiducial point and of the poles. [`nativepole`](@ref) gives the celestial coordinates of the native pole from
the coordinates of the fiducial point and `LONPOLE` and `LATPOLE`, whose default values are those of [`defaultlonpole`](@ref) and of WCSLIB (the pole closest to `LATPOLE`, which is
90° by default, and 90° in the degenerate case).

```@example pipelines
nativepole(0.0, 0.0, 200.0, -60.0, 180.0)                 # the northern pole, δp = 30°
```

```@example pipelines
nativepole(0.0, 0.0, 200.0, -60.0, 180.0; latpole = -90.0)  # the southern one, δp = -30°
```

## The pipeline

The steps are composed from the right to the left: the pixel is the input of the first step on the right.

```@example pipelines
sphere = Spherical(0.0, 90.0, 45.83, 63.57, 180.0, 63.57, 45.83, 63.57)
pixeltocelestial = rotate_inv(sphere) ∘ deproject(Gnomonic()) ∘ affine_inv(a)
(x = 1.0, y = 2.0) |> pixeltocelestial
```

The pipeline of the other direction is the composition of the functors of the other direction, in the reverse order, and `inverse` makes one pipeline from the other:

```@example pipelines
celestialtopixel = affine(a) ∘ project(Gnomonic()) ∘ rotate(sphere)
inverse(celestialtopixel)((x = 1.0, y = 2.0))
```

```@example pipelines
(α = 47.503264, δ = 62.795111) |> celestialtopixel
```

The keys of one step are the keys that the next step takes: `(x, y)` for the pixel, `(ϕ, θ)` for the native coordinates, and `(α, δ)` for the celestial ones, so no glue is needed.

## The axes of an image of more than two dimensions

[`onaxes`](@ref) applies a transform to some of the axes of a vector of N coordinates and leaves the others as they are, which joins the transforms of groups of axes, e.g., a celestial
projection of the axes 1 and 2 and a spectral conversion of the axis 3.

```@example pipelines
a3 = Affine([256.0, 257.0, 5.0], [1.0 0.0 0.0; 0.0 1.0 0.0; 0.0 0.0 1.0], [-0.003, 0.003, 2.0])
sky = project(Gnomonic()) ∘ rotate(sphere)
celestial = onaxes(inverse(sky), (1, 2), (:x, :y))
pixeltoworld = celestial ∘ affine_inv(a3)
pixeltoworld([1.0, 2.0, 5.0])
```
