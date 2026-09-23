@testset "CylindricalPerspective" begin
    @test roundtrips(CylindricalPerspective(1.0, 1.0), ϕ, θ)

    # Gall's stereographic projection: μ=1, λ=√2/2
    p = CylindricalPerspective(1.0, sqrt(2)/2)
    @test roundtrips(p, ϕ, θ)

    x, y = project(p)((ϕ=[30.0], θ=[40.0]))
    @test x[1] ≈ 30.0/sqrt(2) atol=1e-12
    @test y[1] ≈ (180/π)*(1 + sqrt(2)/2)*tand(40/2) atol=1e-10

    # a zero-radius cylinder or a divergent μ+λ=0 are rejected at construction
    @test_throws ErrorException CylindricalPerspective(1.0, 0.0)
    @test_throws ErrorException CylindricalPerspective(1.0, -1.0)
end

@testset "CylindricalEqualArea" begin
    @test roundtrips(CylindricalEqualArea(1.0), ϕ, θ)
    @test roundtrips(CylindricalEqualArea(0.5), ϕ, θ)

    # μ→∞ limit of CylindricalPerspective is CylindricalEqualArea with the same λ
    cyp = CylindricalPerspective(1e8, 1.0)
    cea = CylindricalEqualArea(1.0)
    xp, yp = project(cyp)((ϕ=ϕ, θ=θ))
    xa, ya = project(cea)((ϕ=ϕ, θ=θ))
    @test xp ≈ xa atol=1e-6
    @test yp ≈ ya atol=1e-6

    # λ must satisfy 0 < λ ≤ 1
    @test_throws ErrorException CylindricalEqualArea(0.0)
    @test_throws ErrorException CylindricalEqualArea(-0.5)
    @test_throws ErrorException CylindricalEqualArea(1.5)
end

@testset "PlateCarree" begin
    p = PlateCarree()
    @test roundtrips(p, ϕ, θ)

    x, y = project(p)((ϕ=ϕ, θ=θ))
    @test x ≈ ϕ atol=1e-12
    @test y ≈ θ atol=1e-12
end

@testset "Mercator" begin
    p = Mercator()
    @test roundtrips(p, ϕ, θ)

    x, y = project(p)((ϕ=[0.0], θ=[0.0]))
    @test x[1] ≈ 0.0 atol=1e-12
    @test y[1] ≈ 0.0 atol=1e-12
end
