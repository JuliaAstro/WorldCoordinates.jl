# Projections

The 26 cartographic projections of the standard (Calabretta & Greisen 2002, Paper II), and the two HEALPix projections (Papers V and VI), are the types below. [`project`](@ref) maps the
native coordinates `(ϕ, θ)` to the planar coordinates `(x, y)`, and [`deproject`](@ref) is its inverse, both in degrees.

```@example projections
using WorldCoordinates

p = Mollweide()
xy = project(p)((ϕ = 30.0, θ = 45.0))
```

```@example projections
deproject(p)(xy)
```

| Code | Type | Parameters (`PVi_m`) |
|:-----|:-----|:---------------------|
| AZP | [`Azimuthal`](@ref) | `μ`, `γ` |
| SZP | [`AzimuthalSlant`](@ref) | `μ`, `ϕc`, `θc` |
| TAN | [`Gnomonic`](@ref) | |
| STG | [`Stereographic`](@ref) | |
| SIN | [`SlantOrthographic`](@ref) | `ξ`, `η` |
| ARC | [`ZenithalEquidistant`](@ref) | |
| ZPN | [`ZenithalPolynomial`](@ref) | `P0`, `P1`, ... |
| ZEA | [`ZenithalEqualArea`](@ref) | |
| AIR | [`Airy`](@ref) | `θb` |
| CYP | [`CylindricalPerspective`](@ref) | `μ`, `λ` |
| CEA | [`CylindricalEqualArea`](@ref) | `λ` |
| CAR | [`PlateCarree`](@ref) | |
| MER | [`Mercator`](@ref) | |
| SFL | [`SansonFlamsteed`](@ref) | |
| PAR | [`Parabolic`](@ref) | |
| MOL | [`Mollweide`](@ref) | |
| AIT | [`HammerAitoff`](@ref) | |
| COP | [`ConicPerspective`](@ref) | `θa`, `η` |
| COE | [`ConicEqualArea`](@ref) | `θa`, `η` |
| COD | [`ConicEquidistant`](@ref) | `θa`, `η` |
| COO | [`ConicOrthomorphic`](@ref) | `θa`, `η` |
| BON | [`BonneEqualArea`](@ref) | `θ1` |
| PCO | [`Polyconic`](@ref) | |
| TSC | [`TangentialSphericalCube`](@ref) | |
| CSC | [`COBESphericalCube`](@ref) | |
| QSC | [`QuadrilateralizedSphericalCube`](@ref) | |
| HPX | [`HPX`](@ref) | `H`, `K` |
| XPH | [`XPH`](@ref) | |

## Points that are not defined

A native position that a projection does not map, or a planar one that is not on the sphere, is `NaN`, and not an error, as it is in WCSLIB:

```@example projections
project(Gnomonic())((ϕ = 10.0, θ = -30.0))      # the far side of the sphere
```

```@example projections
deproject(Mollweide())((x = 400.0, y = 10.0))   # a pixel outside of the projection: the native longitude is beyond 180°
```

The rotation of the sphere ([`rotate_inv`](@ref)) makes the position of the sky `NaN` if the native latitude is not in [-90°, 90°] or the native longitude is not in [-180°, 180°].

```@example projections
sphere = Spherical(0.0, 0.0, 120.0, -35.0, 180.0, 55.0, 300.0, 90.0)
rotate_inv(sphere)(deproject(Mollweide())((x = 400.0, y = 10.0)))
```

## The quadrilateralized cubes

The faces of the cubes are laid out as a cross, periodic with 360° in `x` (the faces 1 to 4 are in the row of |y| ≤ 45°, with the centers at x = 0°, 90°, 180°, and 270°, and the faces
0 and 5 are above and below the face 1), and the corners of the cross are not on the sphere: `NaN`.

```@example projections
deproject(TangentialSphericalCube())((x = -60.0, y = -60.0))
```
