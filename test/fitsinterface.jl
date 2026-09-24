include(joinpath(@__DIR__, "..", "fitsinterface", "transform.jl"))
include(joinpath(@__DIR__, "..", "fitsinterface", "projection.jl"))
include(joinpath(@__DIR__, "..", "fitsinterface", "spectral.jl"))
include(joinpath(@__DIR__, "..", "fitsinterface", "distortion.jl"))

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

@testset "Grism pipeline assembled from header builders (Sect. 5.1-5.2)" begin
    Å = 1e-10

    # KPNO Coudé Feed grating worked example (Greisen et al. 2006, Sect.
    # 5.2, Fig. 3) — the same numbers test/grism.jl's own Grism(...)
    # example already uses (522.52e-9 m = 5225.2 Å), but built end-to-end
    # from a simulated FITS header instead of constructed directly. Note
    # the pixel/intermediate-coordinate argument is keyed `:w`, not `:x`:
    # affine_inv/tilt are both pass-through-keyed, so the caller must pick
    # whatever key `tilt` (the innermost step) expects, exactly as the
    # existing "WAVE-F2W" test below keys its pixel argument `:ν` to match
    # `redefine(Frequency,...)`'s expected key.
    header = Dict(
        "CTYPE1" => "AWAV-GRA",
        "CRPIX1" => 1801.7, "CRVAL1" => 5225.2*Å, "CDELT1" => -0.4334*Å,
        "PV1_0" => 3.16e5, "PV1_1" => 1.0, "PV1_2" => 13.9,
    )
    a = affineheader(header, 1)
    conv = spectralheader(header, 1)
    pixeltoλ = conv ∘ affine_inv(a)

    # The reference pixel must give exactly the reference wavelength (same
    # shape of check as test/grism.jl's f0((w=0.0,)).λ ≈ g.λr) — also the
    # regression test for the airwavelenkey rename: without it, this would
    # throw a MethodError (no `.λₐ` field), not just a wrong value, since
    # `tilt` alone returns `(λ=...,)`.
    @test pixeltoλ((w=1801.7,)).λₐ ≈ 522.52e-9 atol=1e-15

    λtopixel = inverse(pixeltoλ)
    @test λtopixel((λₐ=522.52e-9,)).w ≈ 1801.7 atol=1e-6

    # Round trip at a non-reference pixel too
    out = pixeltoλ((w=1000.0,))
    @test λtopixel(out).w ≈ 1000.0 atol=1e-6

    # Zero-hop GRI (vacuum) case: declared type equals native type
    # directly, symmetric to the GRA case above but with no airwavelenkey
    # rename needed.
    header_gri = Dict(
        "CTYPE1" => "WAVE-GRI",
        "CRPIX1" => 1801.7, "CRVAL1" => 522.52e-9, "CDELT1" => -0.4334*Å,
        "PV1_0" => 3.16e5, "PV1_1" => 1.0, "PV1_2" => 13.9,
    )
    a_gri = affineheader(header_gri, 1)
    conv_gri = spectralheader(header_gri, 1)
    pixeltoλ_gri = conv_gri ∘ affine_inv(a_gri)
    @test pixeltoλ_gri((w=1801.7,)).λ ≈ 522.52e-9 atol=1e-15
    @test inverse(pixeltoλ_gri)((λ=522.52e-9,)).w ≈ 1801.7 atol=1e-6

    # Two-hop declared-type case (exercises nativetohub: VacuumWavelen ->
    # RadialVelocity -> Beta). Deliberately GRI (vacuum-native), not GRA:
    # a GRA-native hop to/from RadialVelocity necessarily routes through
    # AirWavelen<->VacuumWavelen, whose two directions are only
    # approximate inverses of each other (n_air is evaluated at the air
    # wavelength one way and the vacuum wavelength the other — see
    # test/spectral.jl's "VacuumWavelen <-> AirWavelen" testset, ~1e-9
    # accurate per the paper) — amplified here by the Doppler formula's
    # high sensitivity to λ near v≈0, an unrelated, pre-existing numerical
    # fragility that would make this test flaky rather than a meaningful
    # check of this phase's own routing logic. The GRI hop below (Eq. 12/16)
    # has no such approximation, so a tight tolerance is a real check: the
    # reference pixel must round-trip back to exactly the declared CRVAL
    # (β0), since λr was itself derived by inverting this same chain.
    β0 = 1e-4
    header_beta = Dict(
        "CTYPE1" => "BETA-GRI",
        "CRPIX1" => 100.0, "CRVAL1" => β0, "CDELT1" => 1.0,
        "PV1_0" => 3.16e5, "PV1_1" => 1.0, "PV1_2" => 13.9,
        "RESTWAV" => 500.0e-9,
    )
    a_beta = affineheader(header_beta, 1)
    conv_beta = spectralheader(header_beta, 1)
    pixeltoβ = conv_beta ∘ affine_inv(a_beta)
    @test pixeltoβ((w=100.0,)).β ≈ β0 atol=1e-9

    βtopixel = inverse(pixeltoβ)
    @test βtopixel((β=β0,)).w ≈ 100.0 atol=1e-6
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

@testset "Distortion pipeline assembled from header builders (Sect. 2.5, 3.1, 3.4)" begin
    # Paper IV's own Sect. 3.1 worked example: ρ = √(x²+y²), encoded as the
    # one auxiliary variable (NAUX:1, AUX.1.COEFF/POWER.0/1/2), with a
    # single term δ=ρ (NTERMS:1, TERM.1.COEFF:1, TERM.1.AUX.1:1) — the same
    # numbers test/distortion.jl's "auxiliary radial variable" testset
    # already uses, but built end-to-end from a simulated header.
    header = Dict(
        "DP1.NAXES" => 2, "DP1.AXIS.1" => 1, "DP1.AXIS.2" => 2,
        "DP1.NAUX" => 1,
        "DP1.AUX.1.COEFF.0" => 0.0, "DP1.AUX.1.POWER.0" => 0.5,
        "DP1.AUX.1.COEFF.1" => 1.0, "DP1.AUX.1.POWER.1" => 2.0,
        "DP1.AUX.1.COEFF.2" => 1.0, "DP1.AUX.1.POWER.2" => 2.0,
        "DP1.NTERMS" => 1,
        "DP1.TERM.1.COEFF" => 1.0, "DP1.TERM.1.AUX.1" => 1.0,
    )
    pd, axes = polynomialheader(header, 1)
    @test axes == (1, 2)
    @test pd((3.0, 4.0)) ≈ 5.0
    @test pd((0.0, 0.0)) ≈ 0.0
    @test pd((p = (6.0, 8.0),)) == (δ = 10.0,)

    # Axis-coupling case (Sect. 2.5.1, Fabry-Perot stand-in): axis 3's
    # correction is a simple linear combination of axes 1 and 2, matching
    # test/distortion.jl's own "axis coupling" testset.
    header2 = Dict(
        "DP3.NAXES" => 2, "DP3.AXIS.1" => 1, "DP3.AXIS.2" => 2,
        "DP3.NTERMS" => 2,
        "DP3.TERM.1.COEFF" => 0.001, "DP3.TERM.1.VAR.1" => 1.0,
        "DP3.TERM.2.COEFF" => 0.002, "DP3.TERM.2.VAR.2" => 1.0,
    )
    pd2, axes2 = polynomialheader(header2, 3)
    @test axes2 == (1, 2)
    @test pd2((100.0, 200.0)) ≈ 0.001*100 + 0.002*200

    # End-to-end distortionsheader + affine composition (prior distortion,
    # Fig. 1), matching test/distortion.jl's "distort composed with Affine"
    # testset exactly: axis 1 is corrected (CPDIS1='Polynomial'), axis 2 is
    # left uncorrected (no CPDIS2 key).
    header3 = Dict(
        "CPDIS1" => "Polynomial",
        "DP1.NAXES" => 1, "DP1.AXIS.1" => 1,
        "DP1.NTERMS" => 1, "DP1.TERM.1.COEFF" => 0.1, "DP1.TERM.1.VAR.1" => 1.0,
        "CRPIX1" => 0.0, "CRPIX2" => 0.0,
        "CDELT1" => 2.0, "CDELT2" => 2.0,
    )
    d3 = distortionsheader(header3, 2)
    a3 = affineheader(header3, 2)
    chain3 = affine_inv(a3) ∘ distort(d3)

    w3 = chain3((p1 = 10.0, p2 = 5.0))
    @test w3 == (p1 = 22.0, p2 = 10.0)   # (10+0.1*10)*2=22, 5*2=10

    invchain3 = inverse(chain3)
    @test invchain3(w3).p1 ≈ 10.0 atol=1e-8
    @test invchain3(w3).p2 ≈ 5.0 atol=1e-8

    # An axis with no CPDISja key at all is left uncorrected
    @test distortionsheader(Dict("CPDIS1" => "Polynomial", "DP1.NAXES" => 1,
        "DP1.AXIS.1" => 1, "DP1.NTERMS" => 0), 2) isa Distortions

    # --- Lookup (GridDistortion, Sect. 3.4) ---

    # 1-D case: same numbers as test/distortion.jl's own 1-D GridDistortion
    # testset. The extension header (CRPIXĵ/CDELTĵ/CRVALĵ) is a *separate*
    # Dict from the main image header, simulating Paper IV's own
    # EXTNAME='WCSDVARR' extension (Sect. 3.4) — a genuinely different FITS
    # HDU, not additional DPja records.
    header_gd = Dict("DP1.NAXES" => 1, "DP1.AXIS.1" => 1)
    extheader_gd = Dict("CRPIX1" => 1.0, "CDELT1" => 1.0, "CRVAL1" => 1.0)
    C_gd = [0.0, 1.0, 4.0, 9.0]
    gd, axes_gd = griddistortionheader(header_gd, extheader_gd, C_gd, 1)
    @test axes_gd == (1,)
    @test gd((1.0,)) == 0.0
    @test gd((4.0,)) == 9.0
    @test gd((2.5,)) ≈ 2.5

    # 2-D case: same numbers as test/distortion.jl's own 2-D GridDistortion
    # testset.
    header_gd2 = Dict("DP1.NAXES" => 2, "DP1.AXIS.1" => 1, "DP1.AXIS.2" => 2)
    extheader_gd2 = Dict(
        "CRPIX1" => 1.0, "CRPIX2" => 1.0, "CDELT1" => 1.0, "CDELT2" => 1.0,
        "CRVAL1" => 1.0, "CRVAL2" => 1.0,
    )
    C_gd2 = reshape([0.0, 1.0, 2.0, 10.0, 11.0, 12.0], 2, 3)
    gd2, axes_gd2 = griddistortionheader(header_gd2, extheader_gd2, C_gd2, 1)
    @test axes_gd2 == (1, 2)
    @test gd2((1.0, 1.0)) == C_gd2[1, 1]
    @test gd2((2.0, 3.0)) == C_gd2[2, 3]
    @test gd2((1.5, 1.0)) ≈ (C_gd2[1, 1] + C_gd2[2, 1])/2

    # End-to-end distortionsheader + affine composition for a Lookup axis,
    # via the `extensions` keyword mapping DPja.EXTVER => (extheader, data).
    header4 = Dict(
        "CPDIS1" => "Lookup",
        "DP1.NAXES" => 1, "DP1.AXIS.1" => 1,
        "CRPIX1" => 0.0, "CRPIX2" => 0.0,
        "CDELT1" => 1.0, "CDELT2" => 1.0,
    )
    extheader4 = Dict("CRPIX1" => 1.0, "CDELT1" => 1.0, "CRVAL1" => 1.0)
    C4 = [0.0, 1.0, 4.0, 9.0]
    d4 = distortionsheader(header4, 2; extensions=Dict(1 => (extheader4, C4)))
    a4 = affineheader(header4, 2)
    chain4 = affine_inv(a4) ∘ distort(d4)

    w4 = chain4((p1 = 2.0, p2 = 5.0))
    @test w4 == (p1 = 3.0, p2 = 5.0)   # pixel 2.0 -> array index 2.0 -> C[2]=1.0, so 2+1=3

    invchain4 = inverse(chain4)
    @test invchain4(w4).p1 ≈ 2.0 atol=1e-8
    @test invchain4(w4).p2 ≈ 5.0 atol=1e-8

    # A Lookup axis with no matching entry in `extensions` errors clearly
    @test_throws ErrorException distortionsheader(
        Dict("CPDIS1" => "Lookup", "DP1.NAXES" => 1, "DP1.AXIS.1" => 1), 1)

    # Genuinely unrecognized CPDISja values still error
    @test_throws ErrorException distortionsheader(Dict("CPDIS1" => "SIP"), 1)
end
