@testset "TangentialSphericalCube" begin
    p = TangentialSphericalCube()
    ϕq, θq = quadcubegrid()
    @test roundtrips(p, ϕq, θq)

    # the reference point and the pole are exact fixed points
    x0, y0 = project(p)((ϕ=[0.0], θ=[0.0]))
    @test x0[1] ≈ 0.0 atol=1e-12
    @test y0[1] ≈ 0.0 atol=1e-12

    x1, y1 = project(p)((ϕ=[0.0], θ=[90.0]))
    @test x1[1] ≈ 0.0 atol=1e-12
    @test y1[1] ≈ 90.0 atol=1e-12
end

@testset "QuadrilateralizedSphericalCube" begin
    p = QuadrilateralizedSphericalCube()
    ϕq, θq = quadcubegrid()
    @test roundtrips(p, ϕq, θq)

    x0, y0 = project(p)((ϕ=[0.0], θ=[0.0]))
    @test x0[1] ≈ 0.0 atol=1e-12
    @test y0[1] ≈ 0.0 atol=1e-12

    x1, y1 = project(p)((ϕ=[0.0], θ=[90.0]))
    @test x1[1] ≈ 0.0 atol=1e-12
    @test y1[1] ≈ 90.0 atol=1e-12
end

@testset "COBESphericalCube" begin
    p = COBESphericalCube()

    # This projection's forward and reverse polynomials are independently-fitted
    # approximations rather than exact inverses of one another (per the
    # standard), so round-tripping only holds to within a few arcminutes
    # near face edges, rather than to machine precision
    ϕq, θq = quadcubegrid()
    @test roundtrips(p, ϕq, θq; atol=0.05)

    x0, y0 = project(p)((ϕ=[0.0], θ=[0.0]))
    @test x0[1] ≈ 0.0 atol=1e-12
    @test y0[1] ≈ 0.0 atol=1e-12

    x1, y1 = project(p)((ϕ=[0.0], θ=[90.0]))
    @test x1[1] ≈ 0.0 atol=1e-12
    @test y1[1] ≈ 90.0 atol=1e-12
end
