"""
WorldCoordinates: the transformations of the world-coordinate systems of the pixels of an image, which know nothing of the file formats: the affine and the spherical transforms, the
projections of the sphere (Calabretta & Greisen 2002), the spectral conversions (Greisen et al. 2006), the lookup tables, the distortions (Calabretta et al. 2004), and the grisms.
The points that a transformation does not define are `NaN`.
"""
module WorldCoordinates

using StaticArrays
using Polynomials: Polynomial
import Polynomials
using LinearAlgebra
import InverseFunctions: inverse

include("constants.jl")
include("transform.jl")
include("axes.jl")
include("frame.jl")
include("projection.jl")
include("projections/pseudocylindrical.jl")
include("spectral.jl")
include("grism.jl")
include("table.jl")
include("distortion.jl")
include("spectroscopy.jl")

export AbstractTransform, Affine, Spherical, Grism
export onaxes
export affine, affine_inv, rotate, rotate_inv, disperse, disperse_inv, tilt, tilt_inv, inverse,
    asunitsphere, asunitsphere_inv

export Frame, Graph, frames, framenames, inputframe, outputframe, getgraph, outputkeys

export AbstractProjection
export AzimuthalProjection, Azimuthal, AzimuthalSlant, Gnomonic, Stereographic,
    SlantOrthographic, ZenithalEquidistant, ZenithalPolynomial, ZenithalEqualArea, Airy
export ConicProjection, ConicPerspective, ConicEqualArea, ConicEquidistant, ConicOrthomorphic
export CylindricalProjection, CylindricalPerspective, CylindricalEqualArea, PlateCarree, Mercator
export PseudoconicProjection, BonneEqualArea, Polyconic
export PseudocylindricalProjection, SansonFlamsteed, Parabolic, Mollweide, HammerAitoff
export QuadCubeProjection, TangentialSphericalCube, QuadrilateralizedSphericalCube, COBESphericalCube
export HEALPixProjection, HPX, XPH

export SpectralType, Frequency, VacuumWavelen, AirWavelen, RadialVelocity, RadioVelocity,
    Energy, Wavenumber, OpticalVelocity, Redshift, Beta
export redefine, spectralsymbol

export rotationmatrix, Rx, Ry, Rz, project, deproject, derivative, expS, logS, n_air,
    defaultlonpole, nativepole

export TableLookup, lookup, lookup_inv

export AbstractDistortion, PolynomialDistortion, GridDistortion,
    CubicSplineDistortion, BSplineDistortion, Distortions, distort, distort_inv

export Grating1D, Grating3D, Snell, Sellmeier, SellmeierZemax

end
