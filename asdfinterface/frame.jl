"""
Simulated ASDF-style interface for building a named [`Frame`](@ref)/
[`Graph`](@ref) pair for a celestial WCS: unlike plain FITS WCS, which has
no notion of a coordinate frame at all, GWCS's `Frame`/graph model is
specifically what ASDF-serialized WCS objects carry, so this — not
`fitsinterface/` — is where named-frame construction belongs.

For now, the underlying per-axis values are still read from a simulated
FITS-style header `Dict` (reusing `affineheader`/`sphericalheader`/
`projectiontype` from `fitsinterface/`), purely as a convenient stand-in
data source: parsing an actual ASDF tree is a separate, much larger
undertaking (schemas/converters) that is out of scope here. What this file
demonstrates is the `Frame`/`Graph` construction itself, not ASDF
(de)serialization.
"""

using WorldCoordinates

"""
Build a 2-frame `:pixel` ↔ `:sky` `Graph` for a celestial WCS, given the
axis numbers of the celestial longitude and latitude axes. Reuses
`affineheader`, `sphericalheader`, and `projectiontype` (see module
docstring above) to construct exactly the same `celestialtopixel`/
`pixeltocelestial` chain a caller would otherwise have to hand-assemble
(see test/fitsinterface.jl), wrapped with named, introspectable frames.

Scope-limited to a pure 2-axis celestial WCS; a general N-axis, mixed-domain
(celestial+spectral+distortion) frame-graph assembler is out of scope here.
"""
function celestialgraphheader(header::AbstractDict, lonaxis::Integer, lataxis::Integer)
    a = affineheader(header, 2)
    sphere = sphericalheader(header, lonaxis, lataxis)
    proj = projectiontype(header["CTYPE$lonaxis"])()

    celestialtopixel = affine(a) ∘ project(proj) ∘ rotate(sphere)
    pixeltocelestial = inverse(celestialtopixel)

    pixelframe = Frame(:pixel, (:x, :y))
    skyframe = Frame(:sky, (:α, :δ); frame=:ICRS)

    return Graph(pixelframe => pixeltocelestial, skyframe => nothing)
end
