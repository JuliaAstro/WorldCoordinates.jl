@testset "The transform of some axes" begin
    @testset "onaxes" begin
        # A cube of the RA---TAN/DEC--TAN image of Greisen & Calabretta 2002, Sect. 7.3.1, and a linear third axis,
        # which is the intermediate coordinate and the reference value (CRVAL3 = 100), the sum that an Affine of
        # the opposite shift, the identity, and the unit scale gives.
        a = Affine([256.0, 257.0, 5.0], [1.0 0.0 0.0; 0.0 1.0 0.0; 0.0 0.0 1.0], [-0.003, 0.003, 2.0])
        sphere = Spherical(0.0, 90.0, 45.83, 63.57, 180.0, 63.57, 45.83, 63.57)
        sky = project(Gnomonic()) ∘ rotate(sphere)
        celestial = onaxes(inverse(sky), (1, 2), (:x, :y))
        offset = Affine([0.0, 0.0, -100.0], [1.0 0.0 0.0; 0.0 1.0 0.0; 0.0 0.0 1.0], [1.0, 1.0, 1.0])
        pixeltoworld = celestial ∘ affine_inv(offset) ∘ affine_inv(a)
        worldtopixel = inverse(pixeltoworld)

        corners = (
            (pixel=[1.0, 2.0],     α=47.503264, δ=62.795111),
            (pixel=[1.0, 512.0],   α=47.595581, δ=64.324332),
            (pixel=[511.0, 512.0], α=44.064419, δ=64.324332),
        )
        for c in corners, p3 in (1.0, 5.0, 10.5)
            w = pixeltoworld([c.pixel; p3])
            @test w[1] ≈ c.α atol=1e-5
            @test w[2] ≈ c.δ atol=1e-5
            @test w[3] ≈ 100 + 2 * (p3 - 5)
            @test worldtopixel(w) ≈ [c.pixel; p3] atol=1e-6
        end
        # A static vector stays one, and the integers are floats
        @test pixeltoworld(SVector(1.0, 2.0, 5.0)) isa SVector{3,Float64}
        @test pixeltoworld(SVector(1, 2, 5)) isa SVector{3,Float64}
        @test pixeltoworld([1, 2, 5]) isa AbstractVector{Float64}
        @test WorldCoordinates.replaceaxes([1.0, 2.0, 3.0], (2,), (9.0,)) == [1.0, 9.0, 3.0]

        # The axes are not next to each other, and the transform keys do not depend on their order
        swap = onaxes(identity ∘ (nt -> (u=nt.y, v=nt.x)), (3, 1), (:x, :y))
        @test swap([1.0, 2.0, 3.0]) == [3.0, 2.0, 1.0]
        skyc = onaxes(inverse(sky), (1, 3), (:x, :y))
        a3 = Affine([256.0, 5.0, 257.0], [1.0 0.0 0.0; 0.0 1.0 0.0; 0.0 0.0 1.0], [-0.003, 2.0, 0.003])
        w = (skyc ∘ affine_inv(a3))([1.0, 5.0, 2.0])
        @test w[1] ≈ 47.503264 atol=1e-5
        @test w[3] ≈ 62.795111 atol=1e-5
        @test w[2] == 0.0

        # The errors
        @test_throws ErrorException onaxes(identity, (1, 2), (:x,))
        @test_throws ErrorException onaxes(identity, (1, 1), (:x, :y))
        @test_throws ErrorException inverse(onaxes(identity, (1,), (:x,)))
        @test_throws ErrorException onaxes(nt -> (a=nt.x,), (1, 2), (:x, :y))([1.0, 2.0])
    end
end
