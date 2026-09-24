# GWCS (Python) documentation summary

Notes from reviewing the user-facing `.rst` documentation of the Python
[`gwcs`](https://github.com/spacetelescope/gwcs) package (source staged at
`/private/tmp/gwcs_src`), for informing design decisions in WorldCoordinates.jl.
This is a docs-only summary — it does not cover gwcs's internal implementation.

## Core model: frames + pipeline of steps

A GWCS object is a sequence of **steps**. Each step pairs an input coordinate
frame with the transform that converts that frame's coordinates to the next
step's frame:

```
[(detector_frame, det2sky), (sky_frame, None)]
```

- The last step has no transform — it just names the output frame.
- Frames aren't just tags: they carry `axes_names`, `axes_order`, `unit`, and
  (for celestial frames) a reference frame (e.g. ICRS). They're an information
  container, not only a pipeline marker.
- Intermediate frames are first-class: e.g. an `undistorted_frame` between
  `detector` and `icrs`, or a slit-plane frame for spectrographs. Transforms
  between any two named frames can be extracted (`get_transform`), replaced
  (`set_transform`), or spliced (`insert_transform`).
- Transforms are built by composing simple models with `|` (pipe/compose) and
  `&` (concatenate/stack): shifts, scales, rotations, projections, polynomials
  all combine into one callable "compound model."

## Pixel/array coordinate convention

- GWCS pixel coordinates are `(x, y)` (Cartesian, horizontal-first). Calling
  the WCS uses this order.
- Numpy array indexing is `(y, x)` (row-major, reversed). Extracting a data
  value at the same physical location uses the opposite order from the WCS
  call.
- Both pixel and array coordinates are 0-indexed (unlike FITS WCS, which is
  1-indexed via `CRPIX`).
- Pixel centers are integers; a pixel at `(0, 0)` spans `[-0.5, 0.5]` in each
  axis. This convention only applies to 2D/3D spatial axes — other axis types
  (time, wavelength) can have arbitrary pixel↔array mappings.

## Building a WCS

Canonical imaging example: shift to center pixel → scale to plate scale →
sky projection (e.g. `Pix2Sky_TAN`) → `RotateNative2Celestial(ra, dec, lon_pole)`
using the fiducial point. `lon_pole` is 180° for north-up detectors with a
tangent projection.

A FITS-equivalent WCS can be built either by composing the same primitives
(shift by `CRPIX`, rotate by the `PC` matrix, project, celestial-rotate by
`CRVAL`), or via a dedicated `FITSImagingWCSTransform` convenience class that
takes `crpix`/`crval`/`pc` directly.

Distortion is added as its own step with its own intermediate frame:
`detector --[distortion polynomial]--> undistorted_frame --[linear WCS]--> icrs`.
Distortion is modeled as arbitrary composed transforms (e.g. 4th-degree 2D
polynomials in x and y), not limited to a fixed catalog of FITS-standard
models (contrast with FITS SIP).

## Discontiguous / multi-region WCS (IFU case)

For instruments where different detector regions (slices/slitlets) need
different transforms (e.g. IFU slices, MOS slitlets):
- A `LabelMapperArray` maps `(x, y)` pixel indices to a region label.
- A `RegionsSelector` maps each label to its own transform, evaluating the
  right one per pixel; undefined regions yield a fill value (`NaN`).
- `fix_inputs`-style tooling can specialize one general parametrized
  transform to a specific slit/order by fixing an index input, avoiding
  duplicating the full transform per region.
- Custom label→transform dispatch is also possible via a hand-written model
  when no pixel mask is available.

## Fitting a WCS to data

Two constructor helpers (`gwcs.wcstools`):
- `wcs_from_fiducial(fiducial, projection=..., transform=...)` — build a WCS
  from a sky fiducial point + projection + optional prepended linear
  transform (shift/scale/rotate).
- `wcs_from_points(xy, radec, proj_point, ...)` — least-squares fit a WCS
  (projection + rotation/scale/skew + optional polynomial distortion of a
  given degree/basis: polynomial, Chebyshev, or Legendre) from matched
  pixel/sky point pairs. Useful for recovering or refining a WCS from
  centroided sources matched to a catalog.
- `grid_from_bounding_box(bounding_box)` — generate the `(x, y)` grid implied
  by a WCS's bounding box, for bulk evaluation.

## Using a constructed WCS

- `wcs.available_frames`, `wcs.input_frame`, `wcs.output_frame` introspect the
  pipeline.
- Calling `wcs(x, y)` evaluates the forward transform; `wcs.pixel_to_world` /
  `wcs.world_to_pixel` (and `*_values` variants) go through Astropy's common
  WCS API and return high-level objects (`SkyCoord`) rather than raw tuples.
- `wcs.invert(...)` uses an analytical inverse if the transform provides one,
  else falls back to `numerical_inverse` (iterative). `NoConvergence` can be
  raised for out-of-domain points; `detect_divergence`/`maxiter`/`quiet`
  control the iteration.
- **Bounding box gotcha**: GWCS and Astropy disagree on tuple ordering for
  multi-dimensional bounding boxes — GWCS uses `"F"` order
  (`((xmin,xmax), (ymin,ymax), ...)`), Astropy uses `"C"` order (reversed).
  Setting the bounding box on the transform vs. on the WCS object itself can
  therefore silently produce different results. The docs recommend always
  setting it on the WCS object, not the underlying transform.
- Performance note: evaluating a GWCS model has meaningful per-call overhead
  from the compound-model expression tree; batch many points into one array
  call rather than looping point-by-point.

## Serialization (ASDF)

- GWCS's core motivation is that the transform pipeline and frame metadata
  travel *with the data* in a file, rather than FITS's approach of encoding
  only instructions for external libraries to interpret.
- Serialization format is ASDF only (YAML-based tree + binary blocks); GWCS
  registers converters/extensions with ASDF so any object graph containing a
  WCS serializes/deserializes transparently (`aff['wcs'] = wcsobj`).
  JWST embeds this as an ASDF extension inside FITS files.
  Each transform primitive (shift, affine, gnomonic projection, polynomial,
  rotate3d, compose, concatenate/remap_axes) has its own ASDF schema/tag
  (e.g. `tag:stsci.edu:gwcs/step-1.0.0`, `transform/affine-1.2.0`), which is
  what makes the pipeline round-trip losslessly, including analytical
  inverses stored alongside forward transforms.
- Validation happens transparently via ASDF schemas (in the separate
  `asdf-wcs-schemas` package) on read/write; users don't interact with it
  directly. Instruments/packages can register their own transform schemas as
  ASDF extensions without needing a FITS-standard update.

## Motivation vs. FITS WCS (why GWCS exists)

Documented pain points with FITS WCS that motivate GWCS's design:
- Fixed, closed vocabulary of projections/distortions (e.g. only SIP for
  polynomial distortion) — can't compose or extend within the standard.
- Transformation machinery lives in external libraries (wcslib/astropy.wcs)
  interpreting header instructions, not with the data; custom WCS schemes
  require bespoke tooling per-format.
- No support for intermediate/named frames along the pipeline.
- Concrete HST/ACS case: needed 3 combined distortion components (SIP
  polynomial + residual grid + per-chip discontinuous offset) — impossible to
  express as standard FITS WCS, forcing nonstandard workarounds (nested FITS
  files in extensions, multiple keyword versions) and header keyword-length
  limits capping polynomial degree.
- Spectral/unresampled data is poorly served by FITS WCS in general.

GWCS's answers: arbitrary composition of transforms from primitives, named
intermediate frames, association with Astropy's reference-frame machinery
(and its unit system), and extensible ASDF-based serialization that keeps
transform + data + metadata together.

## Relevance to WorldCoordinates.jl

Points worth carrying into design discussions for this package:
- The **frame + step-pipeline** abstraction (vs. a single monolithic
  transform) is the main structural idea worth evaluating — it's what enables
  intermediate-frame introspection, sub-pipeline extraction, and per-segment
  transform replacement.
- The **pixel `(x,y)` vs. array `(row,col)` convention split** is a recurring
  source of bugs in ports of this kind; needs an explicit, documented
  decision here.
- **Region-dispatched transforms** (IFU/MOS case) is a distinct capability
  from a single composed transform and would need its own construct if ever
  in scope.
- **Bounding-box ordering** ("F" vs "C") is a known footgun even within the
  Python ecosystem — worth deciding a single unambiguous convention up front
  rather than supporting both.
- Serialization (ASDF) is out of scope for a direct port unless this package
  intends to read/write ASDF-tagged WCS trees; that's a separate, sizeable
  undertaking (schemas + converters) from the transform/frame math itself.

## Frame abstraction: applying this to WorldCoordinates.jl

WorldCoordinates.jl already has the "pipeline" half of GWCS's model: every
stage (`affine`, `project`/`deproject`, `rotate`/`rotate_inv`, `lookup`,
`disperse`, etc. — see [transform.jl](../src/transform.jl),
[projection.jl](../src/projection.jl), [table.jl](../src/table.jl)) is a
functor over `NamedTuple`s, and pipelines are built with plain Julia function
composition and reversed automatically via `InverseFunctions.jl`:

```julia
celestialtopixel = affine(a) ∘ project(proj) ∘ rotate(sphere)
pixeltocelestial = inverse(celestialtopixel)
```

(see [test/pipeline.jl](../test/pipeline.jl)). What's missing relative to
GWCS is the **frame** half: today, frame identity is only *implicit* in
whatever `NamedTuple` keys a step happens to use (`x,y` → `ϕ,θ` → `α,δ`).
There is no reified frame object carrying units, axis names/order, or a
reference frame, and no introspection API (list available frames, extract
the sub-transform between two named frames, etc.).

Proposed shape for closing that gap, without disturbing the fast,
allocation-light composition already in place:

1. **`Frame` as pure metadata, not a wrapper around evaluation.** A
   lightweight struct — `name`, `axes::NTuple{N,Symbol}`, `unit`,
   `type` (physical type, e.g. `:pixel`/`:pos_eq_ra`/`:em_freq`),
   optional `frame` (reference frame, e.g. `:ICRS`) — with no behavior of
   its own. It must never
   sit in the hot per-point evaluation path: GWCS's own docs flag runtime
   overhead from evaluating through its compound-model objects, and this
   repo's plain-`∘` approach already avoids that class of problem.
2. **A `Graph`/`WCS` struct wrapping an ordered list of `(Frame,
   transform)` steps**, whose stored forward function is exactly the
   already-composed `∘` chain (computed once at construction, zero added
   overhead at call time). This struct provides the GWCS-style
   introspection: `frames`/`framenames`, `inputframe`/`outputframe`, and
   `getgraph(graph, from, to)` — the last implemented by slicing the
   step list and re-`∘`-composing on demand, not by runtime dispatch
   machinery.
3. **Make frames immutable/functional, not mutable like GWCS's Python
   objects.** GWCS mutates a WCS in place (`set_transform`,
   `insert_transform`). A Julia-idiomatic equivalent should have those
   return a *new* `Graph` (structural update), consistent with how
   `Affine`/`TableLookup`/etc. are already immutable value types here.

**Resolved:** the open question was whether `Frame` axis names should be
tracked at the *type* level (`Frame{(:α,:δ)}`) so graph construction can
statically verify that consecutive steps' `NamedTuple` keys line up.
Reading every functor in the package directly showed this can't actually
deliver static cross-step verification: no functor anywhere tracks its
*output* `NamedTuple` keys at the type level, so `Frame` alone doing so
would only add type-parameter complexity for cosmetic purposes, not
correctness — real verification would require also adding an output-key
trait to every functor type (transform.jl/projection.jl/table.jl/
spectral.jl/grism.jl/distortion.jl), which is a much larger, separate
undertaking, deliberately deferred rather than attempted here.

What that same reading *did* establish is that every `NamedTuple` key in the
package already has one fixed, precise, intentional meaning within its
domain — `x,y` (pixel/planar), `ϕ,θ` (native spherical), `α,δ` (celestial),
`γ` (grism angle), `w` (grism pixel-linear coordinate), and one canonical
symbol per `SpectralType` (`ν,λ,λₐ,v,V,E,κ,Z,z,β`, via `spectralsymbol`).
Only `-TAB`'s `ψ`/`C` (table.jl) and `expS`/`logS`'s `x`/`S` (spectral.jl)
are deliberately generic, by design, not oversights. So `Frame` is a plain
runtime struct (`name`, `axes::NTuple{N,Symbol}`, `unit`, `type`, `frame`),
but its `unit`/`type` fields are auto-filled from a small, explicit
`AXIS_REGISTRY::Dict{Symbol,NamedTuple}` mapping each of the package's
canonical symbols to its default unit/physical-type — turning this
previously-implicit, docstring-scattered convention into one reusable,
documented source of truth, without requiring or implying static
verification. This is now built: `outputkeys(transform)` is a per-functor
trait (one method per functor type, defined alongside each functor in
transform.jl/projection.jl/table.jl/spectral.jl/grism.jl/distortion.jl,
plus a generic fallback/`ComposedFunction`/`identity` handling in
frame.jl), returning either a fixed `NTuple{N,Symbol}`, the sentinel
`:passthrough` for functors that reuse whatever keys their input had
(`affine`/`affine_inv`/`distort`/`distort_inv`), or `nothing` for any
callable with no more specific method (meaning "unverifiable," so
construction permissively skips the check rather than erroring on an
unrecognized transform). `Graph`'s constructor checks this once, at
construction, for every step — zero added cost at evaluation time, since
`forward` is still just the same precomputed `∘` chain. One refinement
from the original sketch: the check compares `Set(outputkeys(transform))
== Set(next_frame.axes)` rather than exact tuple equality, since every
transform in the package accesses `NamedTuple` fields by name, never
positionally — a `Frame`'s declared axis *order* is documentation, not a
functional contract, so exact-order equality would risk spurious
construction failures for a harmlessly-reordered `Frame`.

Out of scope regardless: GWCS's region-selector/IFU dispatch and actual ASDF
(de)serialization (reading/writing real `.asdf` files, schemas/converters) —
neither is implied by adopting the frame abstraction and both are separably
large undertakings.

**Note on `fitsinterface/` vs. `asdfinterface/`**: plain FITS WCS has no
concept of a coordinate frame at all — that's specifically what GWCS's
ASDF-serialized model carries. So named-`Frame`/`Graph` construction
(`celestialgraphheader`) lives in `asdfinterface/frame.jl`, not
`fitsinterface/`, even though today it still reads its raw per-axis values
from a simulated FITS-style header `Dict` via `fitsinterface/`'s existing
`affineheader`/`sphericalheader`/`projectiontype` helpers, purely as a
convenient stand-in data source — real ASDF-tree parsing remains out of
scope. Whenever that's tackled, it should follow Julia-idiomatic
serialization patterns (e.g. multiple dispatch, or an existing Julia
serialization/YAML package's own extension points) rather than porting
GWCS's Python `Converter`/`Extension` class hierarchy verbatim.
