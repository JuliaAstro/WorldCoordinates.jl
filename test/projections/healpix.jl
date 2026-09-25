@testset "HPX" begin
    # Standard grid (H=4, K=3, odd K -- never exercises the checkerboard
    # offset branch, see the K=2 testset below).
    @test roundtrips(HPX(4.0, 3.0), ϕ, θ)

    # Equatorial closed-form check (Calabretta & Roukema 2007, Eqs. 15-16),
    # computed independently here, not just round-trip self-consistency.
    p = HPX(4.0, 3.0)
    ϕ0, θ0 = 20.0, 10.0   # well within the equatorial zone (θ×=asind(2/3)≈41.8°)
    x, y = project(p)((ϕ=ϕ0, θ=θ0))
    @test x ≈ ϕ0 atol=1e-12
    @test y ≈ (90*3/4)*sind(θ0) atol=1e-12

    # H genuinely generalizes, not just the default H=4 (the paper's own
    # rescaled H=6/H=3 variants).
    @test roundtrips(HPX(6.0, 3.0), ϕ, θ)
    @test roundtrips(HPX(3.0, 3.0), ϕ, θ)

    # Checkerboard half-facet offset (only taken for even K, southern
    # polar cap) -- the default K=3 config above never exercises this
    # branch, so exercise it explicitly with K=2 across both hemispheres'
    # polar zones and multiple facet columns.
    θ_polar = [70.0, -70.0, 85.0, -85.0, 60.0, -60.0]
    ϕ_polar = [10.0, 30.0, -45.0, 170.0, -160.0, 100.0]
    @test roundtrips(HPX(4.0, 2.0), ϕ_polar, θ_polar)
end

@testset "XPH" begin
    @test roundtrips(XPH(), ϕ, θ)

    # Points deliberately chosen so the native-to-planar quadrant dispatch
    # (on the sign of the wrapped native longitude, see project{<:XPH})
    # visits all four branches at least once, in both the equatorial and
    # polar zones.
    ϕ_quad = [-170.0, -100.0, -10.0, 50.0, 130.0]
    θ_quad = [10.0, 80.0, -80.0, 20.0, -10.0]
    @test roundtrips(XPH(), ϕ_quad, θ_quad)

    # deproject{<:XPH}'s own quadrant dispatch (on the sign of (xr,yr))
    # gets exercised implicitly by the round trips above, but check it
    # directly reaches all four branches too, via a small grid of planar
    # points with every sign combination.
    for (x, y) in ((1.0, 1.0), (-1.0, 1.0), (-1.0, -1.0), (1.0, -1.0))
        native = deproject(XPH())((x=x, y=y))
        replanar = project(XPH())(native)
        @test replanar.x ≈ x atol=1e-8
        @test replanar.y ≈ y atol=1e-8
    end
end
