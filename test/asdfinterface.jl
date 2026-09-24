# Relies on affineheader/sphericalheader/projectiontype/spectralheader/
# distortionsheader (plus spectralheader's SPECTRALTYPE/splitspectralctype/
# spectralinputkey helpers) already being defined by test/fitsinterface.jl's
# own includes (see test/runtests.jl, which includes fitsinterface.jl
# immediately before this file).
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

@testset "Spectral/Grism Graph (Frame) assembled from header builders" begin
    # Ordinary (non-grism) case: same header/expected value as
    # test/fitsinterface.jl's "Spectral pipeline assembled from header
    # builders" testset ("WAVE-F2W"), but via spectralgraphheader's
    # Frame/Graph wrapping.
    header = Dict("CTYPE1" => "WAVE-F2W", "CRPIX1" => 0.0, "CDELT1" => 1e5)
    g = spectralgraphheader(header, 1)

    @test framenames(g) == (:pixel, :spectral)
    @test inputframe(g).axes == (:ν,)
    @test inputframe(g).unit == (:pix,)
    @test outputframe(g).axes == (:λ,)

    celest = g((ν=10.0,))
    @test celest.λ ≈ WorldCoordinates.SPEED_OF_LIGHT/(1e5*10.0) rtol=1e-12

    pixel_to_spectral = getgraph(g, :pixel, :spectral)
    spectral_to_pixel = getgraph(g, :spectral, :pixel)
    @test pixel_to_spectral((ν=10.0,)) == celest
    @test spectral_to_pixel((λ=celest.λ,)).ν ≈ 10.0 atol=1e-6
    @test inverse(g)((λ=celest.λ,)).ν ≈ 10.0 atol=1e-6

    # Grism case: same KPNO Coudé Feed header/expected value as
    # test/fitsinterface.jl's grism testset ("AWAV-GRA").
    Å = 1e-10
    header_grism = Dict(
        "CTYPE1" => "AWAV-GRA",
        "CRPIX1" => 1801.7, "CRVAL1" => 5225.2*Å, "CDELT1" => -0.4334*Å,
        "PV1_0" => 3.16e5, "PV1_1" => 1.0, "PV1_2" => 13.9,
    )
    ggrism = spectralgraphheader(header_grism, 1)

    @test framenames(ggrism) == (:pixel, :spectral)
    @test inputframe(ggrism).axes == (:w,)
    @test outputframe(ggrism).axes == (:λₐ,)

    @test ggrism((w=1801.7,)).λₐ ≈ 522.52e-9 atol=1e-15
    @test inverse(ggrism)((λₐ=522.52e-9,)).w ≈ 1801.7 atol=1e-6
end

@testset "Distortion Graph (Frame) assembled from header builders" begin
    # Same Polynomial correction as test/fitsinterface.jl's distortion
    # testset (δ = 0.1*p1, axis 1 only), via distortiongraphheader's
    # Frame/Graph wrapping. Both frames share the same generic axis names
    # (:p1, :p2, ...), matching Distortions/distort's own convention (see
    # test/distortion.jl's `f((p1=10.0, p2=5.0))` usage) — distort is
    # pass-through-keyed, so there's no declared-type-style renaming here,
    # only the frame names (:pixel vs :corrected) distinguish the two ends.
    header = Dict(
        "CPDIS1" => "Polynomial",
        "DP1.NAXES" => 1, "DP1.AXIS.1" => 1,
        "DP1.NTERMS" => 1, "DP1.TERM.1.COEFF" => 0.1, "DP1.TERM.1.VAR.1" => 1.0,
    )
    g = distortiongraphheader(header, 2)

    @test framenames(g) == (:pixel, :corrected)
    @test inputframe(g).axes == (:p1, :p2)
    @test inputframe(g).unit == (:pix, :pix)

    corrected = g((p1 = 10.0, p2 = 5.0))
    @test corrected == (p1 = 11.0, p2 = 5.0)   # 10 + 0.1*10 = 11; axis 2 untouched

    pixel_to_corrected = getgraph(g, :pixel, :corrected)
    corrected_to_pixel = getgraph(g, :corrected, :pixel)
    @test pixel_to_corrected((p1 = 10.0, p2 = 5.0)) == corrected

    rt = corrected_to_pixel(corrected)
    @test rt.p1 ≈ 10.0 atol=1e-8
    @test rt.p2 ≈ 5.0 atol=1e-8

    ginv = inverse(g)
    @test framenames(ginv) == (:corrected, :pixel)
    @test ginv(corrected).p1 ≈ 10.0 atol=1e-8
end
