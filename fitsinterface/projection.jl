"""
Simulated FITS-header interface for the projection (celestial coordinate)
part of the World Coordinate System, of the kind a package such as
FITSFiles.jl would implement on top of WorldCoordinates.jl. Maps CTYPEka
header values, e.g. "TLON-AZP", to an axis number and the corresponding
WorldCoordinates.jl projection type.
"""

using WorldCoordinates

"""
Registry of the 3-character non-linear algorithm codes (characters 6-8 of
CTYPEka) recognized by Calabretta & Greisen 2002 (FITS WCS Paper II), mapping
each to its WorldCoordinates.jl projection type.
"""
const PROJECTION = Dict{String,Type}(
    "AZP" => Azimuthal,
    "SZP" => AzimuthalSlant,
    "TAN" => Gnomonic,
    "STG" => Stereographic,
    "SIN" => SlantOrthographic,
    "ARC" => ZenithalEquidistant,
    "ZPN" => ZenithalPolynomial,
    "ZEA" => ZenithalEqualArea,
    "AIR" => Airy,
    "COP" => ConicPerspective,
    "COE" => ConicEqualArea,
    "COD" => ConicEquidistant,
    "COO" => ConicOrthomorphic,
    "CYP" => CylindricalPerspective,
    "CEA" => CylindricalEqualArea,
    "CAR" => PlateCarree,
    "MER" => Mercator,
    "BON" => BonneEqualArea,
    "PCO" => Polyconic,
    "SFL" => SansonFlamsteed,
    "PAR" => Parabolic,
    "MOL" => Mollweide,
    "AIT" => HammerAitoff,
    "TSC" => TangentialSphericalCube,
    "QSC" => QuadrilateralizedSphericalCube,
    "CSC" => COBESphericalCube,
    "HPX" => HPX,
    "XPH" => XPH,
)

"""
Split a CTYPEka value such as "TLON-AZP" into its 4-character coordinate
type (characters 1-4, e.g. "TLON") and 3-character non-linear algorithm
code (characters 6-8, e.g. "AZP"), per Calabretta & Greisen 2002, Sect. 3.
The code is empty for a linear axis (characters 5-8 blank).
"""
function splitctype(ctype::AbstractString)
    s = rstrip(ctype)
    coordtype = rstrip(s[1:min(4, length(s))])
    code = length(s) >= 6 ? s[6:end] : ""
    return (coordtype, code)
end

"""
Axis number `k` from a header keyword name such as "CTYPE1", per the
CTYPEka convention (`k` is the numeric suffix following "CTYPE").
"""
function axisnumber(keyword::AbstractString)
    m = match(r"^CTYPE(\d+)"i, keyword)
    m === nothing && error("not a CTYPEka keyword: $keyword")
    return parse(Int, m.captures[1])
end

"""
Projection type registered for the algorithm code of `ctype`, e.g.
`projectiontype("TLON-AZP") === Azimuthal`.
"""
function projectiontype(ctype::AbstractString)
    _, code = splitctype(ctype)
    haskey(PROJECTION, code) || error("unrecognized projection code: $code")
    return PROJECTION[code]
end

"""
Identify the axis number, coordinate type, and projection type described by
a CTYPEka header card: `identify("CTYPE1", "TLON-AZP")` returns
`(1, "TLON", Azimuthal)`.
"""
function identify(keyword::AbstractString, ctype::AbstractString)
    axis = axisnumber(keyword)
    coordtype, code = splitctype(ctype)
    haskey(PROJECTION, code) || error("unrecognized projection code: $code")
    return (axis, coordtype, PROJECTION[code])
end
