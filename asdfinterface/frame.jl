"""
Simulated ASDF-style interface for building named [`Frame`](@ref)/
[`Graph`](@ref) pairs for celestial, spectral (including grism), and
distortion WCS axes: unlike plain FITS WCS, which has no notion of a
coordinate frame at all, GWCS's `Frame`/graph model is specifically what
ASDF-serialized WCS objects carry, so this — not `fitsinterface/` — is
where named-frame construction belongs.

For now, the underlying per-axis values are still read from a simulated
FITS-style header `Dict` (reusing `affineheader`/`sphericalheader`/
`projectiontype`/`spectralheader`/`distortionsheader` from
`fitsinterface/`), purely as a convenient stand-in data source: parsing an
actual ASDF tree is a separate, much larger undertaking (schemas/
converters) that is out of scope here. What this file demonstrates is the
`Frame`/`Graph` construction itself, not ASDF (de)serialization.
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

"""
Build a 2-frame `:pixel` ↔ `:spectral` `Graph` for a spectral (including
grism) WCS axis, given the axis number. Reuses `affineheader` and
`spectralheader` (which already handles both the ordinary and grism cases
uniformly — see fitsinterface/spectral.jl) to construct the same
pixel↔declared-type chain a caller would otherwise have to hand-assemble,
wrapped with named, introspectable frames.

Unlike the celestial `:pixel` frame's fixed `(:x, :y)` axes, this frame's
axis name matches whatever key `spectralheader`'s transform expects as
input (`spectralinputkey`) — e.g. `:ν` for a frequency-sampled axis, `:w`
for a grism axis — since `affine`/`affine_inv` are pass-through-keyed and
this package's own convention already reuses that key positionally for the
pixel argument. Its `unit`/`type` are set explicitly to pixel-like values
rather than auto-filled from `AXIS_REGISTRY`, since that registry's entry
for the same symbol describes its meaning as a *final* declared physical
quantity, not its role here as a pixel stand-in.
"""
function spectralgraphheader(header::AbstractDict, axis::Integer)
    styp, code = splitspectralctype(header["CTYPE$axis"])

    a = affineheader(header, 1)
    conv = spectralheader(header, axis)  # validates styp/code fully; call before spectralinputkey
    inputkey = spectralinputkey(styp, code)

    pixeltospectral = conv ∘ affine_inv(a)

    pixelframe = Frame(:pixel, (inputkey,); unit=(:pix,), type=(:pixel,))
    spectralframe = Frame(:spectral, (spectralsymbol(SPECTRALTYPE[styp]),))

    return Graph(pixelframe => pixeltospectral, spectralframe => nothing)
end

"""
Build a 2-frame `:pixel` ↔ `:corrected` `Graph` for the `n`-axis distortion
correction described by a simulated FITS header, via `distortionsheader`
(see fitsinterface/distortion.jl, which already handles both `Polynomial`
and `Lookup` axes — pass `sequent`/`extensions` through unchanged).

Unlike the celestial/spectral cases, both frames use the *same* generic
axis names `(:p1, :p2, ..., :pn)` (matching this package's own
`Distortions`/`distort` docstrings and tests, e.g. `f((p1=10.0,p2=5.0))`):
`distort`/`distort_inv` are pass-through-keyed (see `outputkeys(::distort)
== :passthrough`), so there is no declared-type-style renaming to reflect
here — only the frame *names* (`:pixel` vs `:corrected`) distinguish
"before" from "after". Per `Distortions`'s own docstring, whether this
correction is a *prior* (raw pixel) or *sequent* (intermediate pixel)
distortion is purely a matter of where the caller places this `Graph` in a
larger composition, not something reflected in the frame names.
"""
function distortiongraphheader(header::AbstractDict, n::Integer;
        sequent::Bool=false, extensions::AbstractDict=Dict{Int,Any}())
    d = distortionsheader(header, n; sequent=sequent, extensions=extensions)
    axes = ntuple(i -> Symbol(:p, i), n)

    pixelframe = Frame(:pixel, axes; unit=ntuple(_ -> :pix, n), type=ntuple(_ -> :pixel, n))
    correctedframe = Frame(:corrected, axes; unit=ntuple(_ -> :pix, n), type=ntuple(_ -> :pixel, n))

    return Graph(pixelframe => distort(d), correctedframe => nothing)
end
