using WorldCoordinates
using InverseFunctions
using Test

"Check that deproject(project(ϕ, θ)) recovers (ϕ, θ) modulo a 360° wrap in ϕ"
function roundtrips(p::AbstractProjection, ϕ, θ; atol=1e-6)
    xy = project(p)((ϕ=ϕ, θ=θ))
    native = deproject(p)(xy)
    dϕ = mod.(native.ϕ .- ϕ .+ 180, 360) .- 180
    return all(isapprox.(dϕ, 0; atol=atol)) && all(isapprox.(native.θ, θ; atol=atol))
end

"A grid of native (ϕ, θ) points spanning every face of a quad-cube projection"
function quadcubegrid()
    ϕs = collect(-175.0:10.0:175.0)
    θs = collect(-85.0:10.0:85.0)
    ϕ = vec([a for a in ϕs, b in θs])
    θ = vec([b for a in ϕs, b in θs])
    return ϕ, θ
end

# ϕ is undefined at the pole (θ=90°, where R=0), so it is excluded here
# and checked separately via the projected (x, y) values instead.
const ϕ = [10.0, 30.0, -45.0, 170.0, -160.0]
const θ = [80.0, 60.0, 45.0, 89.0, 1.0]

@testset "WorldCoordinates.jl" begin
    include("transform.jl")
    include("axes.jl")
    include("spectral.jl")
    include("wcslib.jl")
    include("grism.jl")
    include("table.jl")
    include("distortion.jl")
    include("spectroscopy.jl")
    include("pipeline.jl")
    include("frame.jl")
    include("fitsinterface.jl")
    include("asdfinterface.jl")

    include("projections/azimuthal.jl")
    include("projections/conic.jl")
    include("projections/cylindrical.jl")
    include("projections/pseudoconic.jl")
    include("projections/pseudocylindrical.jl")
    include("projections/quadcube.jl")
    include("projections/healpix.jl")

    @testset "Scalar inputs" begin
        ϕs, θs = 30.0, 60.0

        projections = (
            Gnomonic(),
            Stereographic(),
            SlantOrthographic(0.1, 0.05),
            ZenithalEquidistant(),
            ZenithalPolynomial((0.0, 1.0, 0.01, 0.001)),
            ZenithalEqualArea(),
            Airy(45.0),
            Azimuthal(0.5, 20.0),
            AzimuthalSlant(0.3, -40.0, 60.0),
            ConicPerspective(45.0, 25.0),
            ConicEqualArea(45.0, 25.0),
            ConicEquidistant(45.0, 25.0),
            ConicOrthomorphic(45.0, 25.0),
            CylindricalPerspective(1.0, 1.0),
            CylindricalEqualArea(1.0),
            PlateCarree(),
            Mercator(),
            SansonFlamsteed(),
            Parabolic(),
            Mollweide(),
            HammerAitoff(),
            BonneEqualArea(45.0),
            Polyconic(),
            TangentialSphericalCube(),
            QuadrilateralizedSphericalCube(),
        )

        for p in projections
            x, y = project(p)((ϕ=ϕs, θ=θs))
            @test x isa Real
            @test y isa Real

            ϕ2, θ2 = deproject(p)((x=x, y=y))
            @test ϕ2 isa Real
            @test θ2 isa Real
            @test ϕ2 ≈ ϕs atol=1e-6
            @test θ2 ≈ θs atol=1e-6
        end

        # COBESphericalCube is only an approximate inverse (see its own
        # testset), so it needs a looser tolerance than the other projections
        pcsc = COBESphericalCube()
        xcsc, ycsc = project(pcsc)((ϕ=ϕs, θ=θs))
        @test xcsc isa Real
        @test ycsc isa Real
        ϕcsc, θcsc = deproject(pcsc)((x=xcsc, y=ycsc))
        @test ϕcsc isa Real
        @test θcsc isa Real
        @test ϕcsc ≈ ϕs atol=0.01
        @test θcsc ≈ θs atol=0.01

        # scalar and single-element array inputs must agree
        p = Gnomonic()
        xs, ys = project(p)((ϕ=ϕs, θ=θs))
        xv, yv = project(p)((ϕ=[ϕs], θ=[θs]))
        @test xs ≈ xv[1] atol=1e-12
        @test ys ≈ yv[1] atol=1e-12
    end
end
