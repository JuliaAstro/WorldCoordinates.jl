include(joinpath(@__DIR__, "..", "fitsinterface", "transform.jl"))
include(joinpath(@__DIR__, "..", "fitsinterface", "projection.jl"))
include(joinpath(@__DIR__, "..", "fitsinterface", "spectral.jl"))

@testset "Celestial pipeline assembled from header builders" begin
    # Greisen & Calabretta 2002, Sect. 7.3.1 (the same RA---TAN/DEC--TAN
    # example as test/pipeline.jl), but with every piece — Affine,
    # Spherical, and the projection type itself — built from a simulated
    # FITS header via affineheader/sphericalheader/projectiontype, rather
    # than constructed directly. This is the structural check that a
    # downstream package (e.g. FITSFiles.jl) can assemble a fully
    # composable pixel<->celestial pipeline purely from header values.
    header = Dict(
        "CTYPE1" => "RA---TAN", "CTYPE2" => "DEC--TAN",
        "CRPIX1" => 256.0, "CRPIX2" => 257.0,
        "CDELT1" => -0.003*(π/180), "CDELT2" => 0.003*(π/180),
        "CRVAL1" => 45.83, "CRVAL2" => 63.57,
        "LONPOLE" => 180.0,
    )

    a = affineheader(header, 2)
    sphere = sphericalheader(header, 1, 2)
    proj = projectiontype(header["CTYPE1"])()

    celestialtopixel = affine(a) ∘ project(proj) ∘ rotate(sphere)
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

@testset "Spectral pipeline assembled from header builders" begin
    # A frequency-linear axis reported as vacuum wavelength: CRPIX/CDELT
    # are in Hz (X-type F), converted via spectralheader's redefine functor
    # to the declared type (P-type = S-type = W here, no rest needed).
    header = Dict("CTYPE1" => "WAVE-F2W", "CRPIX1" => 0.0, "CDELT1" => 1e5)
    a = affineheader(header, 1)
    conv = spectralheader(header, 1)
    @test conv isa redefine{Frequency,VacuumWavelen}

    pixeltoλ = conv ∘ affine_inv(a)
    celest = pixeltoλ((ν=10.0,))
    @test celest.λ ≈ WorldCoordinates.SPEED_OF_LIGHT/(1e5*10.0) rtol=1e-12

    λtopixel = inverse(pixeltoλ)
    @test λtopixel((λ=celest.λ,)).ν ≈ 10.0 atol=1e-6

    # A rest-requiring, two-step composed conversion (Table 2/3 then Table
    # 4: frequency -> vacuum wavelength -> redshift), composed with an
    # outer affine step too — proving a 3-deep ∘ chain built entirely from
    # header values (including its inverse) works correctly.
    ν0 = 1.42040575e9
    header2 = Dict(
        "CTYPE1" => "ZOPT-F2W", "CRPIX1" => 0.0, "CDELT1" => ν0,
        "RESTFRQ" => ν0,
    )
    a2 = affineheader(header2, 1)
    conv2 = spectralheader(header2, 1)
    @test conv2 isa ComposedFunction

    pixeltoz = conv2 ∘ affine_inv(a2)
    # pixel 1.0 samples exactly the rest frequency (CRPIX=0, CDELT=ν0), so
    # the redshift there must be ≈0
    z = pixeltoz((ν=1.0,)).z
    @test z ≈ 0.0 atol=1e-6

    ztopixel = inverse(pixeltoz)
    @test ztopixel((z=z,)).ν ≈ 1.0 atol=1e-6

    # RESTFREQ (used in older FITS files) is recognized as equivalent to
    # RESTFRQ, per Greisen et al. 2006, Sect. 3.4.4
    header3 = Dict("CTYPE1" => "VELO-F2V", "RESTFREQ" => ν0)
    @test spectralheader(header3, 1) isa redefine{Frequency,RadialVelocity}
end
