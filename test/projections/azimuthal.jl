@testset "Gnomonic" begin
    p = Gnomonic()
    @test roundtrips(p, ϕ, θ)

    x, y = project(p)((ϕ=[0.0], θ=[90.0]))
    @test x ≈ [0.0] atol=1e-12
    @test y ≈ [0.0] atol=1e-12
end

@testset "Stereographic" begin
    p = Stereographic()
    @test roundtrips(p, ϕ, θ)
end

@testset "SlantOrthographic" begin
    @test roundtrips(SlantOrthographic(0.0, 0.0), ϕ, θ)
    @test roundtrips(SlantOrthographic(0.1, 0.05), ϕ, θ)

    # ξ=η=0 reduces to the classical orthographic projection
    p = SlantOrthographic(0.0, 0.0)
    x, y = project(p)((ϕ=[30.0], θ=[60.0]))
    @test x[1] ≈ rad2deg(1)*cosd(60)*sind(30) atol=1e-12
    @test y[1] ≈ -rad2deg(1)*cosd(60)*cosd(30) atol=1e-12
end

@testset "ZenithalEquidistant" begin
    p = ZenithalEquidistant()
    @test roundtrips(p, ϕ, θ)

    x, y = project(p)((ϕ=[0.0], θ=[45.0]))
    @test x[1] ≈ 0.0 atol=1e-12
    @test y[1] ≈ -45.0 atol=1e-12
end

@testset "ZenithalEqualArea" begin
    p = ZenithalEqualArea()
    @test roundtrips(p, ϕ, θ)
end

@testset "ZenithalPolynomial" begin
    # p = (0, 1, 0, 0) reduces the polynomial to the equidistant projection
    p = ZenithalPolynomial((0.0, 1.0, 0.0, 0.0))
    @test roundtrips(p, ϕ, θ)

    arc = ZenithalEquidistant()
    xz, yz = project(p)((ϕ=ϕ, θ=θ))
    xa, ya = project(arc)((ϕ=ϕ, θ=θ))
    @test xz ≈ xa atol=1e-10
    @test yz ≈ ya atol=1e-10

    # a genuinely non-linear polynomial should still round-trip
    p2 = ZenithalPolynomial((0.0, 1.0, 0.01, 0.001))
    @test roundtrips(p2, ϕ, θ; atol=1e-8)

    # all-zero coefficients are rejected
    @test_throws ErrorException ZenithalPolynomial((0.0, 0.0, 0.0))
    @test_throws ErrorException ZenithalPolynomial(())
    # a nonpositive p1 is fine with no higher-degree term present (no point
    # of inflection to worry about)...
    @test ZenithalPolynomial((0.0, -1.0, 0.0, 0.0)) isa ZenithalPolynomial
    # ...but rejected once a quadratic-or-higher term makes p1's sign matter
    @test_throws ErrorException ZenithalPolynomial((0.0, -1.0, 0.01))
end

@testset "Airy" begin
    p = Airy(45.0)
    @test roundtrips(p, ϕ, θ; atol=1e-6)

    x, y = project(p)((ϕ=[0.0], θ=[90.0]))
    @test x ≈ [0.0] atol=1e-8
    @test y ≈ [0.0] atol=1e-8
end

@testset "Azimuthal" begin
    @test roundtrips(Azimuthal(0.0, 0.0), ϕ, θ)
    @test roundtrips(Azimuthal(0.5, 0.0), ϕ, θ)
    @test roundtrips(Azimuthal(0.5, 20.0), ϕ, θ)
    @test roundtrips(Azimuthal(2.0, 30.0), ϕ, θ)

    # negative μ combined with a near-equatorial θ makes the perspective
    # projection genuinely two-to-one (a real feature of this projection,
    # not a bug), so exercise negative μ only away from that region
    θ_moderate = [80.0, 60.0, 45.0, 89.0]
    ϕ_moderate = [10.0, 30.0, -45.0, 170.0]
    @test roundtrips(Azimuthal(-0.5, 10.0), ϕ_moderate, θ_moderate)

    # μ=0, γ=0 is exactly the Gnomonic projection
    xa, ya = project(Azimuthal(0.0, 0.0))((ϕ=ϕ, θ=θ))
    xg, yg = project(Gnomonic())((ϕ=ϕ, θ=θ))
    @test xa ≈ xg atol=1e-12
    @test ya ≈ yg atol=1e-12

    # divergent geometry is rejected at construction
    @test_throws ErrorException Azimuthal(-1.0, 0.0)
    @test_throws ErrorException Azimuthal(0.0, 90.0)

    # native coordinates outside the region visible from the point of
    # perspective are NaN (invalid, as in WCSLIB) rather than silently mismapped
    @test all(isnan, project(Azimuthal(-0.5, 10.0))((ϕ=170.0, θ=1.0)))

    # |μ|>1: native latitudes below θx = asin(-1/μ) are in the region of
    # overlap and NaN; just above θx succeeds
    p = Azimuthal(2.0, 0.0)
    θx = asind(-1/2)
    @test θx ≈ -30.0 atol=1e-12
    @test all(isnan, project(p)((ϕ=0.0, θ=θx - 1.0)))
    @test all(isfinite, project(p)((ϕ=0.0, θ=θx + 1.0)))
end

@testset "newton_deproject convergence" begin
    # a target the forward map can never reach does not converge, which is
    # invalid (NaN) rather than a bogus (ϕ,θ), and so is a point that is not a number
    @test all(isnan, WorldCoordinates.newton_deproject((ϕ, θ) -> (0.0, 0.0), 1.0, 1.0, 0.0, 0.0))
    @test all(isnan, WorldCoordinates.newton_deproject((ϕ, θ) -> (ϕ, θ), NaN, 1.0, 0.0, 0.0))
end

@testset "AzimuthalSlant" begin
    @test roundtrips(AzimuthalSlant(0.0, 0.0, 90.0), ϕ, θ)
    @test roundtrips(AzimuthalSlant(0.5, 30.0, 80.0), ϕ, θ)
    @test roundtrips(AzimuthalSlant(0.3, -40.0, 60.0), ϕ, θ)

    # μ=0 is independent of (ϕc, θc) and reduces to the Gnomonic projection
    xs, ys = project(AzimuthalSlant(0.0, 0.0, 90.0))((ϕ=ϕ, θ=θ))
    xg, yg = project(Gnomonic())((ϕ=ϕ, θ=θ))
    @test xs ≈ xg rtol=1e-12
    @test ys ≈ yg rtol=1e-12
end
