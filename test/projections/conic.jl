@testset "ConicPerspective" begin
    @test roundtrips(ConicPerspective(45.0, 25.0), ϕ, θ)
    @test roundtrips(ConicPerspective(45.0, 0.0), ϕ, θ)
    @test roundtrips(ConicPerspective(-45.0, 25.0), ϕ, -θ)

    # θa=90, η=0 (tangent at the pole) is the Gnomonic projection,
    # up to the constant of proportionality (180/π) built into the conic
    # radius formulæ (unlike the zenithal projections, which use R0=1)
    xc, yc = project(ConicPerspective(90.0, 0.0))((ϕ=ϕ, θ=θ))
    xg, yg = project(Gnomonic())((ϕ=ϕ, θ=θ))
    @test xc ≈ (180/π).*xg atol=1e-8
    @test yc ≈ (180/π).*yg atol=1e-8
end

@testset "ConicEqualArea" begin
    @test roundtrips(ConicEqualArea(45.0, 25.0), ϕ, θ)
    @test roundtrips(ConicEqualArea(30.0, 0.0), ϕ, θ)
    @test roundtrips(ConicEqualArea(-45.0, 25.0), ϕ, -θ)
end

@testset "ConicEquidistant" begin
    @test roundtrips(ConicEquidistant(45.0, 25.0), ϕ, θ)
    @test roundtrips(ConicEquidistant(45.0, 0.0), ϕ, θ)
    @test roundtrips(ConicEquidistant(-45.0, 25.0), ϕ, -θ)

    # θa=90, η=0 is exactly the Zenithal equidistant projection:
    # both conventions use R0=180/π by default here
    xc, yc = project(ConicEquidistant(90.0, 0.0))((ϕ=ϕ, θ=θ))
    xa, ya = project(ZenithalEquidistant())((ϕ=ϕ, θ=θ))
    @test xc ≈ xa atol=1e-10
    @test yc ≈ ya atol=1e-10
end

@testset "ConicOrthomorphic" begin
    @test roundtrips(ConicOrthomorphic(45.0, 25.0), ϕ, θ)
    @test roundtrips(ConicOrthomorphic(45.0, 0.0), ϕ, θ)
    @test roundtrips(ConicOrthomorphic(-45.0, 25.0), ϕ, -θ)
end
