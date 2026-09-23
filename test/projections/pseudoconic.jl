@testset "BonneEqualArea" begin
    @test roundtrips(BonneEqualArea(45.0), ϕ, θ)
    @test roundtrips(BonneEqualArea(-45.0), ϕ, θ)

    # θ1=0 is divergent and reduces to the Sanson-Flamsteed projection
    @test roundtrips(BonneEqualArea(0.0), ϕ, θ)
    xb, yb = project(BonneEqualArea(0.0))((ϕ=ϕ, θ=θ))
    xs, ys = project(SansonFlamsteed())((ϕ=ϕ, θ=θ))
    @test xb ≈ xs atol=1e-12
    @test yb ≈ ys atol=1e-12
end

@testset "Polyconic" begin
    @test roundtrips(Polyconic(), ϕ, θ)

    # every longitude along the equator should round-trip, both
    # hemispheres, including near the θ=0 singularity in cotd(θ)
    ϕwide = collect(-170.0:20.0:170.0)
    for t in (-89.0, -60.0, -30.0, -1.0, 1.0, 30.0, 60.0, 89.0)
        @test roundtrips(Polyconic(), ϕwide, fill(t, length(ϕwide)))
    end

    # θ=0 is the equator, which behaves like plate carrée there
    x0, y0 = project(Polyconic())((ϕ=[30.0], θ=[0.0]))
    @test x0[1] ≈ 30.0 atol=1e-12
    @test y0[1] ≈ 0.0 atol=1e-12
end
