# Relies on affineheader/sphericalheader/projectiontype already being
# defined by test/fitsinterface.jl's own includes (see test/runtests.jl,
# which includes fitsinterface.jl immediately before this file).
include(joinpath(@__DIR__, "..", "asdfinterface", "frame.jl"))

@testset "Celestial Graph (Frame) assembled from header builders" begin
    # Same header/example as test/fitsinterface.jl's "Celestial pipeline
    # assembled from header builders" testset, but via
    # celestialgraphheader's Frame/Graph wrapping, cross-checked
    # numerically against the same Table 6 reference corners.
    header = Dict(
        "CTYPE1" => "RA---TAN", "CTYPE2" => "DEC--TAN",
        "CRPIX1" => 256.0, "CRPIX2" => 257.0,
        "CDELT1" => -0.003*(π/180), "CDELT2" => 0.003*(π/180),
        "CRVAL1" => 45.83, "CRVAL2" => 63.57,
        "LONPOLE" => 180.0,
    )

    p = celestialgraphheader(header, 1, 2)
    @test framenames(p) == (:pixel, :sky)
    @test outputframe(p).frame === :ICRS

    corners = (
        (pixel=[1.0, 2.0],     α=47.503264, δ=62.795111),
        (pixel=[1.0, 512.0],   α=47.595581, δ=64.324332),
        (pixel=[511.0, 512.0], α=44.064419, δ=64.324332),
    )

    pixel_to_sky = getgraph(p, :pixel, :sky)
    sky_to_pixel = getgraph(p, :sky, :pixel)

    for c in corners
        celest = p((x=c.pixel[1], y=c.pixel[2]))
        @test celest.α ≈ c.α atol=1e-5
        @test celest.δ ≈ c.δ atol=1e-5
        @test pixel_to_sky((x=c.pixel[1], y=c.pixel[2])) == celest

        pixel_rt = sky_to_pixel((α=celest.α, δ=celest.δ))
        @test [pixel_rt.x, pixel_rt.y] ≈ c.pixel atol=1e-6
    end
end
