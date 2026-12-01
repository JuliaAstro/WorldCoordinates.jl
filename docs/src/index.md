# WorldCoordinates.jl

WorldCoordinates.jl (WC) is a Julia implementation of the Flexible Image Transport System (FITS) World Coordinate System (WCS) specification as described in version 4.0 of the FITS
specification document and papers I to VI of the WCS specification documents. WC implements the 26 cartographic projection transformations and various other transformations. The
compose operator, `∘`, and its inverse, `inverse`, can be used to create a transformation pipeline.

## Installation

```julia
julia> using Pkg; Pkg.add("WorldCoordinates")
```

## Example

The pixel coordinates of an image of the gnomonic (`TAN`) projection to the celestial coordinates, and back (Greisen & Calabretta 2002, Sect. 7.3.1): the linear transformation of
the pixel, the projection onto the sphere, and the rotation of the sphere that puts the native pole at the celestial one.

```@example index
using WorldCoordinates

a = Affine([256.0, 257.0], [1.0 0.0; 0.0 1.0], [-0.003, 0.003])   # reference pixel, matrix, and scale
sphere = Spherical(0.0, 90.0, 45.83, 63.57, 180.0, 63.57, 45.83, 63.57)
celestialtopixel = affine(a) ∘ project(Gnomonic()) ∘ rotate(sphere)
pixeltocelestial = inverse(celestialtopixel)

(x = 1.0, y = 2.0) |> pixeltocelestial
```

```@example index
(α = 47.503264, δ = 62.795111) |> celestialtopixel
```

## Conventions

- A transformation is applied to a `NamedTuple` of coordinates and returns a `NamedTuple`, whose keys are the names of the coordinates: `(x, y)` for the pixels and the intermediate
  world coordinates, `(ϕ, θ)` for the native spherical coordinates, `(α, δ)` for the celestial ones, and the keys of the spectral and the lookup axes. The keys of one step are
  the keys that the next step takes, so a pipeline needs no glue.
- All the angles are in degrees, and the planar coordinates of the projections are in degrees too (Paper II sets the radius of the generating sphere to 180°/π).
- A coordinate or a position that a transformation does not define is `NaN`, and not an error, as it is in [WCSLIB](https://www.atnf.csiro.au/people/mcalabre/WCS/): the far side of
  the sphere for the gnomonic projection, a pixel outside of a projection, a latitude of more than 90°, a pixel outside of a `-TAB` table, or a value that is not a number.

```@example index
project(Gnomonic())((ϕ = 10.0, θ = -30.0))
```

## Validation

The values of the projections are those of WCSLIB, the reference of the world-coordinate systems: `test/wcslib.jl` has the points that WCSLIB gives for 23 cases of the projections
(the planar and the native coordinates), and the planar points that it has invalid. The 26 projections and the two HEALPix projections were also compared with WCSLIB, in several
configurations of `CRVAL`, `LONPOLE`, and `LATPOLE`, and so were the spectral axes. The COBE cube ([`COBESphericalCube`](@ref)) is the polynomial fit of the standard, and it differs
from WCSLIB by 1e-5° at most.

[FITSFiles.jl](https://github.com/JuliaAstro/FITSFiles.jl) reads the keywords of a FITS header and builds the pipeline of the WCS of an HDU from these transformations.

## References

- *Definition of the Flexible Image Transport System (FITS)*, version 4.0, the FITS Standard (Sect. 8, world coordinate systems)
- Greisen & Calabretta 2002, *Representations of world coordinates in FITS*, A&A 395, 1061 (Paper I)
- Calabretta & Greisen 2002, *Representations of celestial coordinates in FITS*, A&A 395, 1077 (Paper II)
- Greisen, Calabretta, Valdes & Allen 2006, *Representations of spectral coordinates in FITS*, A&A 446, 747 (Paper III)
- Calabretta et al., *Representations of distortions in FITS world coordinate systems* (Paper IV, draft)
- Calabretta & Roukema 2007, *Mapping on the HEALPix grid*, MNRAS 381, 865 (Paper V)
- Calabretta & Lowe 2013, *Representing the "Butterfly" projection in FITS: projection code XPH*, PASA (Paper VI)
