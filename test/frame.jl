@testset "Frame construction" begin
    # Registry auto-fill for a known celestial pair
    sky = Frame(:sky, (:α, :δ))
    @test sky.unit == (:deg, :deg)
    @test sky.type == (:pos_eq_ra, :pos_eq_dec)
    @test sky.frame === nothing

    # Explicit reference frame, still auto-filling unit/type
    icrs = Frame(:sky, (:α, :δ); frame=:ICRS)
    @test icrs.unit == (:deg, :deg)
    @test icrs.type == (:pos_eq_ra, :pos_eq_dec)
    @test icrs.frame === :ICRS

    # Unregistered axis name defaults to :unknown/:unknown
    tab = Frame(:table, (:ψ, :C))
    @test tab.unit == (:unknown, :unknown)
    @test tab.type == (:unknown, :unknown)

    # Explicit unit/type override still works, including for unregistered names
    custom = Frame(:table, (:ψ, :C); unit=(:m, :m), type=(:length, :length))
    @test custom.unit == (:m, :m)
    @test custom.type == (:length, :length)
end

@testset "Graph introspection" begin
    # Same pieces as test/pipeline.jl's Table 6 example
    a = Affine([256.0, 257.0], [1.0 0.0; 0.0 1.0], [-0.003, 0.003].*(π/180))
    sphere = Spherical(0.0, 90.0, 45.83, 63.57, 180.0, 63.57, 45.83, 63.57)
    proj = Gnomonic()

    celestialtopixel = affine(a) ∘ project(proj) ∘ rotate(sphere)
    pixeltocelestial = inverse(celestialtopixel)

    pixelframe = Frame(:pixel, (:x, :y))
    skyframe = Frame(:sky, (:α, :δ); frame=:ICRS)
    p = Graph(pixelframe => pixeltocelestial, skyframe => nothing)

    @test framenames(p) == (:pixel, :sky)
    @test inputframe(p) === pixelframe
    @test outputframe(p) === skyframe

    corner = (pixel=[1.0, 2.0], α=47.503264, δ=62.795111)

    # Direct call vs |> equivalence
    celest1 = p((x=corner.pixel[1], y=corner.pixel[2]))
    celest2 = (x=corner.pixel[1], y=corner.pixel[2]) |> p
    @test celest1 == celest2
    @test celest1.α ≈ corner.α atol=1e-5
    @test celest1.δ ≈ corner.δ atol=1e-5

    # getgraph forward direction matches direct evaluation
    pixel_to_sky = getgraph(p, :pixel, :sky)
    celest3 = pixel_to_sky((x=corner.pixel[1], y=corner.pixel[2]))
    @test celest3.α ≈ corner.α atol=1e-5
    @test celest3.δ ≈ corner.δ atol=1e-5

    # getgraph backward direction matches inverse(graph)
    sky_to_pixel = getgraph(p, :sky, :pixel)
    pixel_rt = sky_to_pixel((α=celest1.α, δ=celest1.δ))
    @test [pixel_rt.x, pixel_rt.y] ≈ corner.pixel atol=1e-6

    # Same-name request returns identity
    @test getgraph(p, :pixel, :pixel) === identity

    # Unknown frame name errors
    @test_throws ErrorException getgraph(p, :pixel, :nope)
end

@testset "Graph inverse round-trip" begin
    a = Affine([256.0, 257.0], [1.0 0.0; 0.0 1.0], [-0.003, 0.003].*(π/180))
    sphere = Spherical(0.0, 90.0, 45.83, 63.57, 180.0, 63.57, 45.83, 63.57)
    proj = Gnomonic()

    celestialtopixel = affine(a) ∘ project(proj) ∘ rotate(sphere)
    pixeltocelestial = inverse(celestialtopixel)

    pixelframe = Frame(:pixel, (:x, :y))
    skyframe = Frame(:sky, (:α, :δ))
    p = Graph(pixelframe => pixeltocelestial, skyframe => nothing)
    pinv = inverse(p)

    @test framenames(pinv) == (:sky, :pixel)

    corners = (
        (pixel=[1.0, 2.0],     α=47.503264, δ=62.795111),
        (pixel=[1.0, 512.0],   α=47.595581, δ=64.324332),
        (pixel=[511.0, 512.0], α=44.064419, δ=64.324332),
    )

    for c in corners
        celest = p((x=c.pixel[1], y=c.pixel[2]))
        @test celest.α ≈ c.α atol=1e-5
        @test celest.δ ≈ c.δ atol=1e-5

        pixel_rt = pinv((α=celest.α, δ=celest.δ))
        @test [pixel_rt.x, pixel_rt.y] ≈ c.pixel atol=1e-6
    end
end

@testset "outputkeys" begin
    a = Affine([256.0, 257.0], [1.0 0.0; 0.0 1.0], [-0.003, 0.003].*(π/180))
    sphere = Spherical(0.0, 90.0, 45.83, 63.57, 180.0, 63.57, 45.83, 63.57)
    proj = Gnomonic()

    # Fixed keys, regardless of input
    @test outputkeys(rotate(sphere)) == (:ϕ, :θ)
    @test outputkeys(rotate_inv(sphere)) == (:α, :δ)
    @test outputkeys(project(proj)) == (:x, :y)
    @test outputkeys(deproject(proj)) == (:ϕ, :θ)

    tbl = TableLookup(([1.0, 2.0, 3.0, 4.0],), reshape([10.0, 20.0, 40.0, 70.0], 1, 4))
    @test outputkeys(lookup(tbl)) == (:C,)
    @test outputkeys(lookup_inv(tbl)) == (:ψ,)

    g = Grism(3.16e5, 1.0, 13.9, 1.0, 0.0, 0.0, 522.52e-9)
    @test outputkeys(disperse(g)) == (:λ,)
    @test outputkeys(disperse_inv(g)) == (:γ,)
    ftilt = tilt(g, 0.0)
    @test outputkeys(ftilt) == (:λ,)
    @test outputkeys(inverse(ftilt)) == (:w,)

    @test outputkeys(expS()) == (:S,)
    @test outputkeys(logS()) == (:x,)

    # Type-parameter-dependent key
    @test outputkeys(redefine(Frequency, VacuumWavelen)) == (:λ,)
    @test outputkeys(redefine(VacuumWavelen, Redshift, 500.0e-9)) == (:z,)

    # Pass-through: output keys equal whatever input keys were given
    @test outputkeys(affine(a)) === :passthrough
    @test outputkeys(affine_inv(a)) === :passthrough
    pd = PolynomialDistortion((0.0,), (1.0,), [0.01], [(2.0,)])
    d = Distortions((pd, nothing), ((1,), nothing))
    @test outputkeys(distort(d)) === :passthrough
    @test outputkeys(distort_inv(d)) === :passthrough
    @test outputkeys(identity) === :passthrough

    # ComposedFunction recursion, both directions of the package's own
    # celestialtopixel/pixeltocelestial fixture (this is exactly the case
    # the design review traced: a naive non-recursive check would
    # false-positive on one of these two directions)
    celestialtopixel = affine(a) ∘ project(proj) ∘ rotate(sphere)
    pixeltocelestial = inverse(celestialtopixel)
    @test outputkeys(celestialtopixel) == (:x, :y)
    @test outputkeys(pixeltocelestial) == (:α, :δ)

    # Unknown/unrecognized callable: unverifiable, not an error
    @test outputkeys(x -> x) === nothing
end

@testset "Graph construction verification" begin
    a = Affine([256.0, 257.0], [1.0 0.0; 0.0 1.0], [-0.003, 0.003].*(π/180))
    sphere = Spherical(0.0, 90.0, 45.83, 63.57, 180.0, 63.57, 45.83, 63.57)
    proj = Gnomonic()
    pixeltocelestial = inverse(affine(a) ∘ project(proj) ∘ rotate(sphere))

    pixelframe = Frame(:pixel, (:x, :y))

    # Fixed-key mismatch: transform produces (:α,:δ) but frame declares (:foo,:bar)
    badsky = Frame(:sky, (:foo, :bar))
    @test_throws ErrorException Graph(pixelframe => pixeltocelestial, badsky => nothing)

    # Passthrough mismatch: affine passes (:x,:y) through unchanged, but the
    # next frame declares different axis names
    badpixel = Frame(:notpixel, (:u, :v))
    @test_throws ErrorException Graph(badpixel => affine_inv(a), pixelframe => nothing)

    # Valid construction (same pieces, correctly named frames) still succeeds
    skyframe = Frame(:sky, (:α, :δ))
    @test Graph(pixelframe => pixeltocelestial, skyframe => nothing) isa Graph
end

@testset "Graph show" begin
    pixelframe = Frame(:pixel, (:x, :y))
    skyframe = Frame(:sky, (:α, :δ))
    a = Affine([256.0, 257.0], [1.0 0.0; 0.0 1.0], [-0.003, 0.003].*(π/180))
    sphere = Spherical(0.0, 90.0, 45.83, 63.57, 180.0, 63.57, 45.83, 63.57)
    proj = Gnomonic()
    pixeltocelestial = inverse(affine(a) ∘ project(proj) ∘ rotate(sphere))
    p = Graph(pixelframe => pixeltocelestial, skyframe => nothing)

    io = IOBuffer()
    show(io, p)
    output = String(take!(io))
    @test occursin("pixel", output)
    @test occursin("sky", output)
end
