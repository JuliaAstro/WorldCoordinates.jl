include(joinpath(@__DIR__, "..", "fitsinterface", "transform.jl"))
include(joinpath(@__DIR__, "..", "fitsinterface", "projection.jl"))
include(joinpath(@__DIR__, "..", "fitsinterface", "spectral.jl"))
include(joinpath(@__DIR__, "..", "fitsinterface", "distortion.jl"))
include(joinpath(@__DIR__, "..", "fitsinterface", "sip.jl"))
include(joinpath(@__DIR__, "..", "fitsinterface", "tpv.jl"))
include(joinpath(@__DIR__, "..", "fitsinterface", "dss.jl"))
include(joinpath(@__DIR__, "..", "fitsinterface", "wat.jl"))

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
        "CDELT1" => -0.003, "CDELT2" => 0.003,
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

@testset "SIP distortion assembled from header builders" begin
    # Real Spitzer-IRAC Channel 4 coefficients (Shupe, Moshir, Hook, Li,
    # Makovoz & Narron 2005, "The SIP Convention...", Sect. 3), also
    # matching WCSLIB 8.7's own SIP.keyrec test fixture structure.
    header = Dict(
        "CRPIX1" => 128.0, "CRPIX2" => 128.0,
        "A_ORDER" => 2, "A_0_2" => 1.569e-5, "A_1_1" => 5.232e-5, "A_2_0" => 3.31e-5,
        "B_ORDER" => 2, "B_0_2" => 4.172e-5, "B_1_1" => 2.213e-5, "B_2_0" => -9.819e-7,
    )

    # Term enumeration for A_ORDER=2 must give exactly the 3 real degree-2
    # coefficients, in (p,q) order (0,2),(1,1),(2,0) — no degree-0/1 terms
    # (SIP's f/g are, by definition, strictly quadratic-and-higher), and no
    # missing degree-2 combination.
    pdA = sippolynomial(header, "A", (128.0, 128.0))
    @test pdA.termcoeff == [1.569e-5, 5.232e-5, 3.31e-5]
    @test pdA.termvarpower == [0.0 2.0; 1.0 1.0; 2.0 0.0]

    d = sipheader(header, 2, 1, 2)
    f, finv = distort(d), distort_inv(d)

    # At CRPIX exactly, u=v=0, so the correction must be exactly zero —
    # cheap, exact, not tolerance-dependent.
    @test f([128.0, 128.0]) == [128.0, 128.0]

    # Round trip at a representative pixel away from CRPIX (so the
    # distortion is actually nonzero) — no published numeric example
    # exists for this (unlike Paper IV's ρ example), so this is a
    # self-consistency check against the real, published coefficients,
    # via distort_inv's existing general Newton-iteration inversion.
    p = [50.0, 200.0]
    pcorr = f(p)
    @test pcorr != p   # confirm the distortion is actually nonzero here
    @test finv(pcorr) ≈ p atol=1e-6
end

@testset "TPV distortion assembled from header builders" begin
    # Term-table regression check against WCSLIB 8.7's dis.h documented
    # table (cross-checked independently against its tpd3() evaluator too
    # — see fitsinterface/tpv.jl's design notes): pin down both ends and
    # m=8 ("xxy"), the specific term used to trace the per-axis "x=own,
    # y=other" swap convention, the detail most at risk of a
    # transcription bug that a round-trip test alone wouldn't catch.
    @test TPV_TERMS[1] == (0, 0, 0)    # m=0: constant
    @test TPV_TERMS[2] == (1, 0, 0)    # m=1: x
    @test TPV_TERMS[3] == (0, 1, 0)    # m=2: y
    @test TPV_TERMS[4] == (0, 0, 1)    # m=3: r
    @test TPV_TERMS[9] == (2, 1, 0)    # m=8: xxy
    @test TPV_TERMS[40] == (0, 0, 7)   # m=39: r^7
    @test length(TPV_TERMS) == 40

    # Identity check: with only the "no correction" baseline (PV*_1=1.0)
    # present, every term coefficient must be exactly zero after the
    # m=1 -> m=1-1 conversion.
    d0 = tpvheader(Dict("PV1_1" => 1.0, "PV2_1" => 1.0), 2, 1, 2)
    @test all(iszero, d0.corrections[1].termcoeff)
    @test all(iszero, d0.corrections[2].termcoeff)

    # Real coefficients from WCSLIB 8.7's SIPTPV.keyrec test fixture
    # (C/test/SIPTPV.keyrec, "native TPV representation" — the *same*
    # real Palomar Transient Factory distortion also encoded as SIP in
    # the same file, per its own header comments). m=11 (a radial term)
    # is absent in this real example, confirming the default works.
    header = Dict(
        "PV1_1" => 1.0, "PV1_4" => -0.01616956178892100, "PV1_5" => -0.00517474938746320,
        "PV1_6" => -0.00023850435805678, "PV1_7" => 0.00629760478963159,
        "PV1_8" => 0.00397207946734115, "PV1_9" => -0.00067729620645185,
        "PV1_10" => 0.00050354679706662, "PV1_12" => -0.00097355342974408,
        "PV1_13" => -0.00102312736844768, "PV1_14" => 0.00025362356834782,
        "PV1_15" => -0.00020021192475813, "PV1_16" => -6.2162660705097e-05,
        "PV2_1" => 1.0, "PV2_4" => -0.00074364565692291, "PV2_5" => 0.00018425002539649,
        "PV2_6" => 0.02197159197666640, "PV2_7" => -7.5449775263740e-05,
        "PV2_8" => 0.00064935718511019, "PV2_9" => -0.00081219646536117,
        "PV2_10" => -0.01050984336151780, "PV2_12" => -2.1755521894303e-05,
        "PV2_13" => -7.9010371768005e-05, "PV2_14" => -0.00015571170306733,
        "PV2_15" => 0.00016933561718011, "PV2_16" => 0.00186540574051853,
    )
    d = tpvheader(header, 2, 1, 2)
    f, finv = distort(d), distort_inv(d)

    # TPV operates on *intermediate world coordinates* (ξ,η — post-CD-matrix,
    # typically degree-scale, not pixel-scale): a pixel-scale test point
    # (e.g. hundreds) would blow up through the up-to-7th-degree terms.
    # A realistic field extent for this fixture is ~0.3-0.6 deg (its own
    # CD1_1 ~ 2.9e-4 deg/pixel over ~2048 pixels).
    p = [0.05, -0.03]
    pcorr = f(p)
    @test pcorr != p   # confirm the distortion is actually nonzero here
    @test finv(pcorr) ≈ p atol=1e-9
end

@testset "DSS distortion assembled from header builders" begin
    # Real STScI DSS archive header (object 'IC418'), from WCSLIB 8.7's
    # C/test/DSS.keyrec test fixture. Only AMDX1-13/AMDY1-13 are nonzero
    # (14-20 are historical colour/magnitude terms, not read by dssheader —
    # see its module docstring).
    header = Dict(
        "PPO3" => 177500.000000, "PPO6" => 177500.000000,
        "XPIXELSZ" => 15.0295, "YPIXELSZ" => 15.0000,
        "CNPIX1" => 6498, "CNPIX2" => 19120,
        "PLTRAH" => 5, "PLTRAM" => 22, "PLTRAS" => 16.12,
        "PLTDECSN" => "-", "PLTDECD" => 14, "PLTDECM" => 57, "PLTDECS" => 10.8,
        "AMDX1" => 67.1586924213, "AMDX2" => -0.319046525929, "AMDX3" => -307.222397476,
        "AMDX4" => -2.94727512097e-5, "AMDX5" => 3.57034551060e-5, "AMDX6" => -7.81953205318e-6,
        "AMDX7" => 0.0, "AMDX8" => 2.01662503008e-6, "AMDX9" => -6.78953469514e-8,
        "AMDX10" => 2.32375502821e-6, "AMDX11" => -5.70870090870e-8, "AMDX12" => 0.0, "AMDX13" => 0.0,
        "AMDY1" => 67.1648535547, "AMDY2" => 0.317194761999, "AMDY3" => 295.118096783,
        "AMDY4" => 1.99924027359e-6, "AMDY5" => -5.19116622905e-5, "AMDY6" => 1.19237255768e-5,
        "AMDY7" => 0.0, "AMDY8" => 2.02173052273e-6, "AMDY9" => -6.68994178481e-8,
        "AMDY10" => 2.11529862425e-6, "AMDY11" => -6.66974464403e-8, "AMDY12" => 0.0, "AMDY13" => 0.0,
    )

    d = dssheader(header, 2, 1, 2)

    # Derived-parameter regression check against the fixture's own WCSNAMEA
    # section — CRPIX/PC/CDELT/CRVAL "computed by WCSLIB using the method
    # derived in Sect. 5.2 of WCS Paper IV" — matched to full published
    # precision, the strongest check available in this arc so far.
    @test d.pixel_to_mm.shift ≈ [5009.62946648, -7580.52942578] atol=1e-6
    @test d.pixel_to_mm.shear ≈ [0.0150286420582 7.12554775909e-5; -7.09812292194e-5 0.0150005197625] atol=1e-12
    @test d.mm_to_deg.scale ≈ [-0.0186562573103, 0.0186562573103] atol=1e-12
    @test d.crval[1] ≈ 80.5671666667 atol=1e-9
    @test d.crval[2] ≈ -14.953 atol=1e-9

    # Full pipeline: pixel -> mm (PC-only affine) -> sequent distortion
    # (mm-space) -> mm -> deg (CDELT-only affine) -> native -> celestial.
    ϕ0, θ0 = 0.0, 90.0
    ϕp = 180.0
    αp, δp = nativepole(ϕ0, θ0, d.crval[1], d.crval[2], ϕp)
    sphere = Spherical(ϕ0, θ0, d.crval[1], d.crval[2], ϕp, δp, αp, δp)
    proj = Gnomonic()

    pixel_to_sky = rotate_inv(sphere) ∘ deproject(proj) ∘ affine_inv(d.mm_to_deg) ∘
                   distort(d.distortions) ∘ affine_inv(d.pixel_to_mm)
    sky_to_pixel = inverse(pixel_to_sky)

    # Independent from-scratch computation via Paper IV Eqs. (27)-(32),
    # evaluated directly from the same raw header values (no package
    # internals), at an arbitrary pixel away from CRPIX so the higher-order
    # terms are actually exercised.
    p1, p2 = 100.0, 100.0
    Xc, Yc = header["PPO3"]/1000, header["PPO6"]/1000
    Rx, Ry = header["XPIXELSZ"]/1000, header["YPIXELSZ"]/1000
    P1 = p1 + (header["CNPIX1"] - 0.5)
    P2 = p2 + (header["CNPIX2"] - 0.5)
    X = Xc - Rx*P1
    Y = Ry*P2 - Yc
    AMDX = [header["AMDX$m"] for m in 1:13]
    AMDY = [header["AMDY$m"] for m in 1:13]
    Ξ = AMDX[1]*X + AMDX[2]*Y + AMDX[3] + AMDX[4]*X^2 + AMDX[5]*X*Y + AMDX[6]*Y^2 +
        AMDX[7]*(X^2+Y^2) + AMDX[8]*X^3 + AMDX[9]*X^2*Y + AMDX[10]*X*Y^2 +
        AMDX[11]*Y^3 + AMDX[12]*X*(X^2+Y^2) + AMDX[13]*X*(X^2+Y^2)^2
    H = AMDY[1]*Y + AMDY[2]*X + AMDY[3] + AMDY[4]*Y^2 + AMDY[5]*X*Y + AMDY[6]*X^2 +
        AMDY[7]*(X^2+Y^2) + AMDY[8]*Y^3 + AMDY[9]*X*Y^2 + AMDY[10]*X^2*Y +
        AMDY[11]*X^3 + AMDY[12]*Y*(X^2+Y^2) + AMDY[13]*Y*(X^2+Y^2)^2
    ξ, η = Ξ/3600, H/3600
    κ = π/180
    αc, δc = d.crval
    α_expected = αc + atand(κ*ξ/cosd(δc), 1 - κ*η*tand(δc))
    δ_expected = atand((κ*η + tand(δc))*cosd(α_expected - αc), 1 - κ*η*tand(δc))

    celest = pixel_to_sky((x=p1, y=p2))
    @test celest.α ≈ α_expected atol=1e-9
    @test celest.δ ≈ δ_expected atol=1e-9

    pixel_rt = sky_to_pixel(celest)
    @test [pixel_rt.x, pixel_rt.y] ≈ [p1, p2] atol=1e-6

    # Term-table spot check: accumulated coefficients at representative
    # slots, direct from the fixture's AMDX values.
    A0 = -[header["AMDX$m"] for m in 1:13] ./ sqrt(abs(header["AMDX1"]*header["AMDY1"] - header["AMDX2"]*header["AMDY2"]))
    pdlon = d.distortions.corrections[1]
    @test pdlon.termcoeff[4] ≈ A0[4] + A0[7] atol=1e-14
    @test pdlon.termcoeff[12] ≈ 2*A0[13] atol=1e-14
end

@testset "TNX distortion assembled from header builders" begin
    # watterms regression check against fits.gsfc.nasa.gov/registry/tnx/tnxdoc.html's
    # own two explicit examples: order=4,4/half-cross -> 10 terms in the
    # documented C00,C10,C20,C30,C01,C11,C21,C02,C12,C03 order; order=3,3/
    # half-cross -> 6 terms (also used below for the ZPX testset).
    @test watterms(4, 4, 2) == ((0,0),(1,0),(2,0),(3,0),(0,1),(1,1),(2,1),(0,2),(1,2),(0,3))
    @test watterms(3, 3, 2) == ((0,0),(1,0),(2,0),(0,1),(1,1),(0,2))
    @test length(watterms(4, 4, 1)) == 16   # full cross-terms
    @test length(watterms(4, 4, 0)) == 7    # no cross-terms

    # tnxdoc.html's own worked example (Figure 1/2): a plain-polynomial
    # (surface_type=3) surface, order 4,4, half cross-terms. Cross-checked
    # against the doc's own fully-expanded algebraic formula (Sect. "In the
    # example with a simple polynomial..."), computed independently here
    # from the same real coefficients (Figure 2's two columns).
    header_doc = Dict(
        "CRPIX1" => 4268.3258, "CRPIX2" => 2256.2481,
        "CD1_1" => -6.8295807e-08, "CD2_1" => 7.3313414e-05,
        "CD1_2" => 7.374228e-05, "CD2_2" => -1.1927219e-06,
        "CTYPE1" => "RA---TNX", "CTYPE2" => "DEC--TNX",
        "CRVAL1" => 310.08145293602507, "CRVAL2" => 20.663666538998399,
        "WAT1_001" => "wtype=tnx axtype=ra lngcor = \"3. 4. 4. 2. " *
            "-0.3171856965643079 -0.0150652479325533 -0.3126038394350166 -0.1511955040928311 " *
            "0.002318100364838772 0.01749134520424022 -0.01082784423020123 -0.1387962673564234 " *
            "-4.307309762939804E-4 0.009069288008295441 0.002875265278754504 -0.04487658756007625 " *
            "-0.1058043162287004 -0.0686214765375767 \"",
        "WAT2_001" => "wtype=tnx axtype=dec latcor = \"3. 4. 4. 2. " *
            "-0.3171856965643079 -0.0150652479325533 -0.3126038394350166 -0.1511955040928311 " *
            "0.005534819578784082 0.01258790793029932 0.01016780085575339 0.01541083298696018 " *
            "0.03531979587941362 0.0150096457430599 -0.1086479352595234 0.0399806086902122 " *
            "0.02341002785565408 -0.07773808393244387 \"",
    )

    d_doc = tnxheader(header_doc, 2, 1, 2)
    f_doc = distort(d_doc)
    xi, eta = 0.05, -0.1
    lngcor = 0.002318100364838772 + 0.01749134520424022*xi + (-0.01082784423020123)*xi^2 +
        (-0.1387962673564234)*xi^3 + (-4.307309762939804e-4)*eta + (-0.04487658756007625)*eta^2 +
        (-0.0686214765375767)*eta^3 + 0.009069288008295441*xi*eta + 0.002875265278754504*xi^2*eta +
        (-0.1058043162287004)*xi*eta^2
    latcor = 0.005534819578784082 + 0.01258790793029932*xi + 0.01016780085575339*xi^2 +
        0.01541083298696018*xi^3 + 0.03531979587941362*eta + 0.0399806086902122*eta^2 +
        (-0.07773808393244387)*eta^3 + 0.0150096457430599*xi*eta + (-0.1086479352595234)*xi^2*eta +
        0.02341002785565408*xi*eta^2
    corrected = f_doc([xi, eta])
    @test corrected[1] ≈ xi + lngcor atol=1e-12
    @test corrected[2] ≈ eta + latcor atol=1e-12

    # Real WCSLIB 8.7 C/test/TNX.keyrec fixture: a Chebyshev (surface_type=1)
    # surface, order 4,4, half cross-terms, exercised via literal multi-card
    # WAT1_001../005 entries (unlike header_doc's single-card convenience
    # form) to genuinely test WATj_nnn concatenation. Cross-checked against
    # an *independent* direct evaluation of Σ Cmn·Tm(xin)·Tn(etan) via the
    # Chebyshev recurrence computed here (not through chebyshevmono/
    # watpolynomial), the key correctness check for the expansion path.
    header_real = Dict(
        "WAT1_001" => "wtype=tnx axtype=ra lngcor = \"1. 4. 4. 2. 0.001557694712335736 0.305",
        "WAT1_002" => "7102603054315 0.005633525451388214 0.1588647710905971 -2.72411800297",
        "WAT1_003" => "7662E-4 -5.016761279169355E-5 -6.340301962177909E-4 -1.0797192943864",
        "WAT1_004" => "45E-4 1.534942429540643E-5 -2.213747676057557E-4 2.327260049467782E-",
        "WAT1_005" => "5 -4.002114665208721E-5 -4.983803710224544E-5 8.510395910450919E-6 \"",
        "WAT2_001" => "wtype=tnx axtype=dec latcor = \"1. 4. 4. 2. 0.001557694712335736 0.30",
        "WAT2_002" => "57102603054315 0.005633525451388214 0.1588647710905971 -5.7496618045",
        "WAT2_003" => "44368E-5 2.798727771824332E-5 -8.197621587790417E-5 -4.7555453405034",
        "WAT2_004" => "02E-6 -5.527174083684728E-5 -3.848408247593560E-4 -1.042206172116658",
        "WAT2_005" => "E-4 -9.938238339522108E-5 1.44544039115055E-5 -1.55190291513441E-5 \"",
    )

    pdlon = watpolynomial(header_real, 1, "lngcor")

    ximin, ximax, etamin, etamax = 0.001557694712335736, 0.3057102603054315,
        0.005633525451388214, 0.1588647710905971
    lngcoeffs = (-2.724118002977662e-4, -5.016761279169355e-5, -6.340301962177909e-4,
        -1.079719294386445e-4, 1.534942429540643e-5, -2.213747676057557e-4,
        2.327260049467782e-5, -4.002114665208721e-5, -4.983803710224544e-5, 8.510395910450919e-6)

    xi2, eta2 = 0.1, 0.05
    xin = (2*xi2 - (ximax + ximin))/(ximax - ximin)
    etan = (2*eta2 - (etamax + etamin))/(etamax - etamin)

    function chebyshevpowers(x, maxdeg)
        T = zeros(maxdeg + 1)
        T[1] = 1.0
        maxdeg >= 1 && (T[2] = x)
        for k in 2:maxdeg
            T[k+1] = 2x*T[k] - T[k-1]
        end
        return T
    end
    Tx, Ty = chebyshevpowers(xin, 3), chebyshevpowers(etan, 3)
    lngcor_expected = sum(c*Tx[m+1]*Ty[n+1] for ((m, n), c) in zip(watterms(4, 4, 2), lngcoeffs))

    @test pdlon((xi2, eta2)) ≈ lngcor_expected atol=1e-12

    # Full pipeline round trip (CD-matrix affine + sequent distortion +
    # Gnomonic + Spherical), at a pixel away from CRPIX.
    d_real = tnxheader(header_real, 2, 1, 2)
    a = cdaffineheader(header_doc, 2)   # reuse header_doc's real CRPIX/CD/CRVAL
    sphere = sphericalheader(header_doc, 1, 2)
    proj = Gnomonic()

    pixel_to_sky = rotate_inv(sphere) ∘ deproject(proj) ∘ distort(d_doc) ∘ affine_inv(a)
    sky_to_pixel = inverse(pixel_to_sky)

    p = [4300.0, 2300.0]
    celest = pixel_to_sky((x=p[1], y=p[2]))
    pixel_rt = sky_to_pixel(celest)
    @test [pixel_rt.x, pixel_rt.y] ≈ p atol=1e-6
end

@testset "ZPX distortion assembled from header builders" begin
    # Real WCSLIB 8.7 C/test/ZPX.keyrec fixture (== zpx.html's own worked
    # example): plain-polynomial (surface_type=3), order 3,3, half
    # cross-terms, plus ZPN projp0-5 embedded in the same WAT string.
    header = Dict(
        "CRPIX1" => 4167.56175625891, "CRPIX2" => 4120.25894749731,
        "CD1_1" => -5.2588308681025e-8, "CD2_1" => -7.2772379161132e-5,
        "CD1_2" => -7.2753930850119e-5, "CD2_2" => -1.8637632244742e-8,
        "CTYPE1" => "RA---ZPX", "CTYPE2" => "DEC--ZPX",
        "CRVAL1" => 320.687374999995, "CRVAL2" => 36.908555555556,
        "WAT1_001" => "wtype=zpx axtype=ra projp0=0. projp1=1. projp2=0. projp3=337.74 proj" *
            "p4=0. projp5=632052. lngcor = \"3. 3. 3. 2. 0.001876397956622823 0.29" *
            "99113930557312 0.1542460039112511 0.3032873851581314 1.9247409545894" *
            "95E-5 -1.348328290485618E-5 1.414186703253352E-4 -1.792784764381400E" *
            "-4 -1.276226238774833E-4 4.339217671825231E-4 \"",
        "WAT2_001" => "wtype=zpx axtype=dec projp0=0. projp1=1. projp2=0. projp3=337.74 pro" *
            "jp4=0. projp5=632052. latcor = \"3. 3. 3. 2. 0.001876397956622823 0.2" *
            "999113930557312 0.1542460039112511 0.3032873851581314 9.963957331149" *
            "402E-5 -1.378185066830135E-4 1.559892401479664E-4 -8.280442729203771" *
            "E-4 3.966701903249366E-4 0.001678960379199465 \"",
    )

    @test watterms(3, 3, 2) == ((0,0),(1,0),(2,0),(0,1),(1,1),(0,2))

    r = zpxheader(header, 2, 1, 2)
    @test r.proj isa ZenithalPolynomial
    @test r.proj.p == (0.0, 1.0, 0.0, 337.74, 0.0, 632052.0)

    # Doc's own algebraic cross-check (same shape as the TNX plain-
    # polynomial case above), using this fixture's real coefficients. Note
    # order 3,3/half-cross-terms gives only 6 terms (C00,C10,C20,C01,C11,
    # C02 -- no cubic terms, unlike the order-4 TNX example above); the
    # coefficients themselves are the *last* 6 numbers in the WAT string
    # (the 4 numbers before them are xmin/xmax/ymin/ymax, unused for a
    # plain-polynomial surface, not coefficients).
    xi, eta = 0.05, -0.1
    lngcor = 1.924740954589495e-5 + (-1.348328290485618e-5)*xi + 1.414186703253352e-4*xi^2 +
        (-1.792784764381400e-4)*eta + (-1.276226238774833e-4)*xi*eta + 4.339217671825231e-4*eta^2

    f = distort(r.distortions)
    corrected = f([xi, eta])
    @test corrected[1] ≈ xi + lngcor atol=1e-12

    # Full pipeline round trip through ZenithalPolynomial's project/deproject.
    a = cdaffineheader(header, 2)
    sphere = sphericalheader(header, 1, 2)

    pixel_to_sky = rotate_inv(sphere) ∘ deproject(r.proj) ∘ distort(r.distortions) ∘ affine_inv(a)
    sky_to_pixel = inverse(pixel_to_sky)

    p = [4200.0, 4150.0]
    celest = pixel_to_sky((x=p[1], y=p[2]))
    pixel_rt = sky_to_pixel(celest)
    # Looser than the other round-trip checks in this file: ZenithalPolynomial's
    # deproject uses its own Newton solve for χ (src/projections/azimuthal.jl),
    # which accumulates slightly more error through the full chain than a
    # closed-form deprojection (e.g. Gnomonic's) does.
    @test [pixel_rt.x, pixel_rt.y] ≈ p atol=1e-5
end
