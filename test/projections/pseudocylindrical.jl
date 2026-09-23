@testset "SansonFlamsteed" begin
    p = SansonFlamsteed()
    @test roundtrips(p, ϕ, θ)

    x, y = project(p)((ϕ=[30.0], θ=[60.0]))
    @test x[1] ≈ 30*cosd(60) atol=1e-12
    @test y[1] ≈ 60.0 atol=1e-12

    # ϕ is undefined at the pole (where cosθ=0), handled as ϕ=0 there
    x0, y0 = project(p)((ϕ=[0.0], θ=[90.0]))
    ϕ0, θ0 = deproject(p)((x=x0, y=y0))
    @test ϕ0[1] ≈ 0.0 atol=1e-12
    @test θ0[1] ≈ 90.0 atol=1e-12
end

@testset "Parabolic" begin
    p = Parabolic()
    @test roundtrips(p, ϕ, θ)

    x0, y0 = project(p)((ϕ=[0.0], θ=[90.0]))
    ϕ0, θ0 = deproject(p)((x=x0, y=y0))
    @test ϕ0[1] ≈ 0.0 atol=1e-12
    @test θ0[1] ≈ 90.0 atol=1e-8
end

@testset "Mollweide" begin
    p = Mollweide()
    @test roundtrips(p, ϕ, θ; atol=1e-8)

    x, y = project(p)((ϕ=[0.0], θ=[90.0]))
    @test x[1] ≈ 0.0 atol=1e-10
    @test y[1] ≈ sqrt(2)*180/π atol=1e-8

    x0, y0 = project(p)((ϕ=[0.0], θ=[0.0]))
    @test x0[1] ≈ 0.0 atol=1e-12
    @test y0[1] ≈ 0.0 atol=1e-12
end

@testset "HammerAitoff" begin
    p = HammerAitoff()
    @test roundtrips(p, ϕ, θ)

    x, y = project(p)((ϕ=[0.0], θ=[0.0]))
    @test x[1] ≈ 0.0 atol=1e-12
    @test y[1] ≈ 0.0 atol=1e-12

    x0, y0 = project(p)((ϕ=[0.0], θ=[90.0]))
    @test x0[1] ≈ 0.0 atol=1e-10
    @test y0[1] ≈ sqrt(2)*180/π atol=1e-8
end
