# WorldCoordinates.jl

[![Stable](https://img.shields.io/badge/docs-stable-blue.svg)](https://juliaastro.org/WorldCoordinates.jl/stable/)
[![Dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://juliaastro.org/WorldCoordinates.jl/dev/)

[![CI](https://github.com/JuliaAstro/WorldCoordinates.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/JuliaAstro/WorldCoordinates.jl/actions/workflows/CI.yml?query=branch%3Amain)
[![codecov](https://codecov.io/gh/JuliaAstro/WorldCoordinates.jl/graph/badge.svg)](https://codecov.io/gh/JuliaAstro/WorldCoordinates.jl)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE)

WorldCoordinates.jl (WC) is a Julia implementation of the Flexible Image Transport System (FITS) World Coordinate System (WCS) specification as described in version 4.0 of the FITS
specification document and papers I to VI of the WCS specification documents. WC implements the 26 cartographic projection transformations and various other transformations. The
compose operator, `∘`, and its inverse, `inverse`, can be used to create a transformation pipeline.

The [documentation](https://juliaastro.org/WorldCoordinates.jl/stable/) has the pipelines, the projections, and the reference of the types and functions.

## Installation

```julia
julia> using Pkg; Pkg.add("WorldCoordinates")
```

## Example

The pixel coordinates of an image of the gnomonic (`TAN`) projection to the celestial coordinates, and back (Greisen & Calabretta 2002, Sect. 7.3.1): the linear
transformation of the pixel, the projection onto the sphere, and the rotation of the sphere that puts the native pole at the celestial one.

```julia
julia> using WorldCoordinates

julia> a = Affine([256.0, 257.0], [1.0 0.0; 0.0 1.0], [-0.003, 0.003]);   # reference pixel, matrix, and scale

julia> sphere = Spherical(0.0, 90.0, 45.83, 63.57, 180.0, 63.57, 45.83, 63.57);

julia> celestialtopixel = affine(a) ∘ project(Gnomonic()) ∘ rotate(sphere);

julia> pixeltocelestial = inverse(celestialtopixel);

julia> (x = 1.0, y = 2.0) |> pixeltocelestial
(α = 47.50326377236703, δ = 62.79511082956175)

julia> (α = 47.503264, δ = 62.795111) |> celestialtopixel
(x = 0.999966799421685, y = 2.0000577100139196)
```

A coordinate or a position that a transformation does not define is `NaN`, and not an error, as it is in [WCSLIB](https://www.atnf.csiro.au/people/mcalabre/WCS/): the far side of
the sphere for the gnomonic projection, a pixel outside of a projection, a latitude of more than 90°, or a value that is not a number.

```julia
julia> project(Gnomonic())((ϕ = 10.0, θ = -30.0))
(x = NaN, y = NaN)

julia> tbl = TableLookup(([1.0, 2.0, 3.0, 4.0],), reshape([10.0, 20.0, 40.0, 70.0], 1, 4));   # a -TAB table

julia> lookup(tbl)((ψ = 2.5,)), lookup(tbl)((ψ = 9.0,))
((C = 30.0,), (C = NaN,))
```

## What it has

All the angles are in degrees.

- **Linear and spherical transforms:** `Affine`, and `Spherical`, the rotation of the native sphere to the celestial one (Sect. 2 of Calabretta & Greisen 2002, with `LONPOLE` and
  `LATPOLE` as in WCSLIB), as the functors `affine`, `rotate`, and their inverses; `onaxes` applies a transform to some of the axes of N dimensions.
- **The 26 cartographic projections of the standard** (Calabretta & Greisen 2002, Paper II), as `project` and `deproject`: zenithal (`Azimuthal` (AZP), `AzimuthalSlant` (SZP),
  `Gnomonic` (TAN), `Stereographic` (STG), `SlantOrthographic` (SIN), `ZenithalEquidistant` (ARC), `ZenithalPolynomial` (ZPN), `ZenithalEqualArea` (ZEA), `Airy` (AIR)), cylindrical
  (`CylindricalPerspective` (CYP), `CylindricalEqualArea` (CEA), `PlateCarree` (CAR), `Mercator` (MER)), pseudocylindrical (`SansonFlamsteed` (SFL), `Parabolic` (PAR), `Mollweide` (MOL),
  `HammerAitoff` (AIT)), conic (`ConicPerspective` (COP), `ConicEqualArea` (COE), `ConicEquidistant` (COD), `ConicOrthomorphic` (COO)), pseudoconic (`BonneEqualArea` (BON),
  `Polyconic` (PCO)), and the quadrilateralized cubes (`TangentialSphericalCube` (TSC), `QuadrilateralizedSphericalCube` (QSC), `COBESphericalCube` (CSC)); and the two HEALPix
  projections, `HPX` (Calabretta & Roukema 2007, Paper V) and `XPH` (Calabretta & Lowe 2013, Paper VI).
- **Spectral conversions** (Greisen et al. 2006, Paper III): `redefine(Frequency, VacuumWavelen)` and the others between frequency, wavelengths in vacuum and in air, and the velocities.
- **Table lookups** (`-TAB` of Greisen et al. 2006, Paper III): `TableLookup`, `lookup`, and `lookup_inv`.
- **Distortions** (Calabretta et al., Paper IV): polynomial, grid, and spline corrections of the coordinates (`PolynomialDistortion`, `GridDistortion`, and others).
- **Grisms** (`Grism`, `Grating1D`, `Grating3D`, `Snell`, `Sellmeier`), and the **frames** and the **graph** of transforms of gwcs (`Frame`, `Graph`).

## Validation

The values of the projections are those of WCSLIB, the reference of the world-coordinate systems: `test/wcslib.jl` has the points that WCSLIB gives for 23 cases of the projections
(the planar and the native coordinates), and the planar points that it has invalid. The 26 projections and the two HEALPix projections were also compared with WCSLIB, in several
configurations of `CRVAL`, `LONPOLE`, and `LATPOLE`, and so were the spectral axes. The COBE cube (`COBESphericalCube`) is the polynomial fit of the standard, and it differs from WCSLIB by 1e-5° at most.

## References

- *Definition of the Flexible Image Transport System (FITS)*, version 4.0, the FITS Standard (Sect. 8, world coordinate systems)
- Greisen & Calabretta 2002, *Representations of world coordinates in FITS*, A&A 395, 1061 (Paper I)
- Calabretta & Greisen 2002, *Representations of celestial coordinates in FITS*, A&A 395, 1077 (Paper II)
- Greisen, Calabretta, Valdes & Allen 2006, *Representations of spectral coordinates in FITS*, A&A 446, 747 (Paper III)
- Calabretta et al., *Representations of distortions in FITS world coordinate systems* (Paper IV, draft)
- Calabretta & Roukema 2007, *Mapping on the HEALPix grid*, MNRAS 381, 865 (Paper V)
- Calabretta & Lowe 2013, *Representing the "Butterfly" projection in FITS: projection code XPH*, PASA (Paper VI)

## License

MIT, see [LICENSE](LICENSE).
