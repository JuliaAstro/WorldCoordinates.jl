"""
Simulated FITS-header interface for the linear and spherical-rotation parts
of the World Coordinate System, building WorldCoordinates.jl's `Affine` and
`Spherical` transforms from header keyword values.
"""

using WorldCoordinates

"""
Build an `Affine` transform for an `n`-axis WCS from a simulated FITS
header, reading the reference pixel (CRPIXj), the linear transformation
matrix (PCi_j, defaulting to the identity), and the coordinate increment
(CDELTi).

See Greisen & Calabretta 2002 (FITS WCS Paper I), Eq. (1).
"""
function affineheader(header::AbstractDict, n::Integer)
    shift = [header["CRPIX$j"] for j in 1:n]
    scale = [header["CDELT$i"] for i in 1:n]
    shear = [Float64(get(header, "PC$(i)_$(j)", i == j ? 1.0 : 0.0)) for i in 1:n, j in 1:n]
    return Affine(shift, shear, scale)
end

"""
Build a `Spherical` rotation from a simulated FITS header, given the axis
numbers of the celestial longitude and latitude axes. Reads the native
longitude and latitude of the fiducial point from PVi_1a/PVi_2a (defaulting
to (0°, 90°), the zenithal convention), the celestial fiducial point from
CRVALka, and the native longitude of the celestial pole from LONPOLEa
(defaulting per Calabretta & Greisen 2002, Sect. 2.2, if absent). LATPOLEa,
if present, is used to resolve the quadrant ambiguity of Sect. 2.4 that
arises for projections with a non-polar fiducial point (θ0 ≠ 90°).

Note that the (0°, 90°) default for (φ0, θ0) is only correct for zenithal
projections; other projection classes have other class-specific defaults
(e.g. (0°, θa) for conics, (0°, 0°) for cylindricals) that this simulated
interface does not know how to infer from CTYPEka alone, so PVi_1a/PVi_2a
on the longitude axis must be given explicitly whenever θ0 ≠ 90°.

See Calabretta & Greisen 2002, Sects. 2.2-2.4.
"""
function sphericalheader(header::AbstractDict, lonaxis::Integer, lataxis::Integer)
    ϕ0 = get(header, "PV$(lonaxis)_1", 0.0)
    θ0 = get(header, "PV$(lonaxis)_2", 90.0)
    α0 = header["CRVAL$lonaxis"]
    δ0 = header["CRVAL$lataxis"]
    ϕp = get(header, "LONPOLE", defaultlonpole(ϕ0, δ0, θ0))
    latpole = get(header, "LATPOLE", nothing)
    αp, δp = nativepole(ϕ0, θ0, α0, δ0, ϕp; latpole=latpole)
    return Spherical(ϕ0, θ0, α0, δ0, ϕp, δp, αp, δp)
end
