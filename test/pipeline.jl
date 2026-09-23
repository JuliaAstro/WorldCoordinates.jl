@testset "Pixel-to-celestial pipeline (Greisen & Calabretta 2002, Sect. 7.3.1)" begin
    # Header interpretation example 1: a simple RA---TAN/DEC--TAN image.
    # The CDELT values are scaled by π/180 because this package's zenithal
    # projections use a generating-sphere radius R0=1, not the FITS
    # standard's R0=180/π (see the same rationale in test/projections/conic.jl).
    a = Affine([256.0, 257.0], [1.0 0.0; 0.0 1.0], [-0.003, 0.003].*(π/180))
    sphere = Spherical(0.0, 90.0, 45.83, 63.57, 180.0, 63.57, 45.83, 63.57)
    proj = Gnomonic()

    # Celestial (α,δ) to pixel coordinates, composing Affine, Gnomonic, and
    # Spherical via ∘; field names line up end-to-end (α,δ -> ϕ,θ -> x,y ->
    # x,y) so no glue lambdas are needed.
    celestialtopixel = affine(a) ∘ project(proj) ∘ rotate(sphere)

    # The inverse pipeline: pixel coordinates back to celestial (α,δ),
    # obtained via InverseFunctions.jl's `inverse` rather than hand-assembling
    # the reverse chain. The composed chains are then applied to data via |>.
    pixeltocelestial = inverse(celestialtopixel)

    # Table 6 sample calculations for the SE, NE, and NW corners of the image
    corners = (
        (pixel=[1.0, 2.0],     α=47.503264, δ=62.795111),
        (pixel=[1.0, 512.0],   α=47.595581, δ=64.324332),
        (pixel=[511.0, 512.0], α=44.064419, δ=64.324332),
    )

    for c in corners
        celest = (x=c.pixel[1], y=c.pixel[2]) |> pixeltocelestial
        @test celest.α ≈ c.α atol=1e-5
        @test celest.δ ≈ c.δ atol=1e-5

        pixel_rt = (α=celest.α, δ=celest.δ) |> celestialtopixel
        @test [pixel_rt.x, pixel_rt.y] ≈ c.pixel atol=1e-6
    end
end
