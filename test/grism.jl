@testset "Grism equation round trip" begin
    # KPNO Coudé Feed grating (Fig. 3): 316 lines/mm, 1st order, 13.9° incidence
    g = Grism(3.16e5, 1.0, 13.9, 1.0, 0.0, 0.0, 522.52e-9)

    γ = -10.0
    λ = disperse(g)(γ)
    @test disperse_inv(g)(λ) ≈ γ atol=1e-9

    λ2 = 500.0e-9
    γ2 = disperse_inv(g)(λ2)
    @test disperse(g)(γ2) ≈ λ2 atol=1e-15
end

@testset "Grism equation at the reference wavelength (Eq. 71)" begin
    # γ evaluated at λ = λr must equal γr = asind(Gmλr/cosε - nr*sind(α))
    # (Eq. 71), since the n′r*λr terms cancel algebraically in Eq. (84)
    g = Grism(4.5e5, 1.0, 27.0, 1.765, -1.077e6, 0.0, 725.0e-9)
    γr = asind(g.G*g.m*g.λr/cosd(g.ε) - g.nr*sind(g.α))
    @test disperse_inv(g)(g.λr) ≈ γr atol=1e-9
    @test disperse(g)(γr) ≈ g.λr atol=1e-15
end

@testset "Grism equation, pure prism (G = m = 0)" begin
    g = Grism(0.0, 0.0, 20.0, 1.5, -1e5, 0.0, 600.0e-9)
    γ = 5.0
    λ = disperse(g)(γ)
    @test disperse_inv(g)(λ) ≈ γ atol=1e-9
end

@testset "Grism axis (tilt/tilt_inv, Sect. 5.1.1-5.1.3)" begin
    # KPNO Coudé Feed grating (Fig. 3): 316 lines/mm, 1st order, 13.9° incidence
    g = Grism(3.16e5, 1.0, 13.9, 1.0, 0.0, 0.0, 522.52e-9)

    f0 = tilt(g, 0.0)
    finv0 = tilt_inv(f0)

    # w=0 must give exactly λ=λr (Eq. 76: Γr=-tanθ=0 when θ=0, so Eq. 83
    # reduces to γ=γr directly)
    @test f0((w=0.0,)).λ ≈ g.λr atol=1e-15

    # round trip, at a realistic w scale (CDELT-like: ~1e-11 m/pixel over
    # a few thousand pixels gives w of order 1e-8 m)
    for w in (-2e-8, -1e-9, 5e-10, 1e-8, 3e-8)
        out = f0((w=w,))
        @test finv0(out).w ≈ w rtol=1e-9
    end

    @test inverse(f0) isa tilt_inv
    @test inverse(finv0) isa tilt
    @test (finv0 ∘ f0)((w=1.5e-8,)).w ≈ 1.5e-8 rtol=1e-9

    # a non-zero tilt angle round-trips too
    f1 = tilt(g, 5.0)
    finv1 = tilt_inv(f1)
    for w in (-1e-8, 0.0, 2e-8)
        @test finv1(f1((w=w,))).w ≈ w atol=1e-14
    end

    # composes with redefine for a declared type other than wavelength
    # itself (here air wavelength), matching an independent computation
    f2 = redefine(VacuumWavelen, AirWavelen) ∘ tilt(g, 0.0)
    expected = redefine(VacuumWavelen, AirWavelen)((λ = tilt(g, 0.0)((w=1e-8,)).λ,))
    @test f2((w=1e-8,)) == expected

    # dλdS scales dΓ/dw linearly (Eq. 82 collapsed via the chain rule)
    f3 = tilt(g, 0.0; dλdS=2.0)
    @test f3.dΓdw ≈ 2*f0.dΓdw rtol=1e-12
end
