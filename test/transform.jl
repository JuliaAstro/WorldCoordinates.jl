using LinearAlgebra
using StaticArrays

@testset "Affine" begin
    shift = [3.0, -2.0]
    shear = [1.0 0.2; -0.1 0.9]
    scale = [0.5, 2.0]
    a = Affine(shift, shear, scale)
    fwd, rev = affine(a), affine_inv(a)

    pixel = [10.0, -4.0]
    world = rev(pixel)
    @test fwd(world) ≈ pixel atol=1e-12

    world2 = [1.5, -0.75]
    pixel2 = fwd(world2)
    @test rev(pixel2) ≈ world2 atol=1e-12

    # NamedTuple form reuses whatever field names are supplied, and must
    # agree numerically with the vector form
    pixelnt = (x=10.0, y=-4.0)
    worldnt = rev(pixelnt)
    @test keys(worldnt) == (:x, :y)
    @test collect(values(worldnt)) ≈ world atol=1e-12
    @test collect(values(fwd(worldnt))) ≈ collect(values(pixelnt)) atol=1e-12
end

@testset "Spherical" begin
    # fiducial point at the native pole, celestial pole coincident with it,
    # the standard configuration used by the zenithal projections
    sphere = Spherical(0.0, 90.0, 45.0, 30.0, 180.0, 30.0, 45.0, 30.0)

    R = rotationmatrix(sphere)
    @test R isa StaticArrays.SMatrix{3,3}
    @test R * R' ≈ I atol=1e-12
    @test det(R) ≈ 1.0 atol=1e-12

    fwd, rev = rotate(sphere), rotate_inv(sphere)

    α = [10.0, 100.0, -60.0, 179.0]
    δ = [80.0, 60.0, 45.0, 1.0]
    native = fwd((α=α, δ=δ))
    celest = rev(native)
    dα = mod.(celest.α .- α .+ 180, 360) .- 180
    @test all(isapprox.(dα, 0; atol=1e-10))
    @test celest.δ ≈ δ atol=1e-10

    ϕ = [10.0, 100.0, -60.0, 179.0]
    θ = [80.0, 60.0, 45.0, 1.0]
    celest2 = rev((ϕ=ϕ, θ=θ))
    native2 = fwd(celest2)
    dϕ = mod.(native2.ϕ .- ϕ .+ 180, 360) .- 180
    @test all(isapprox.(dϕ, 0; atol=1e-10))
    @test native2.θ ≈ θ atol=1e-10
end

@testset "InverseFunctions functors" begin
    a = Affine([3.0, -2.0], [1.0 0.2; -0.1 0.9], [0.5, 2.0])
    fwd, rev = affine(a), affine_inv(a)

    @test inverse(fwd) isa affine_inv
    @test inverse(rev) isa affine
    @test inverse(fwd).transform === a
    @test inverse(rev).transform === a

    world = (x=1.5, y=-0.75)
    pixel = fwd(world)
    @test collect(values(pixel)) ≈ collect(values(affine(a)(world))) atol=1e-12

    roundtrip = (rev ∘ fwd)(world)
    @test collect(values(roundtrip)) ≈ collect(values(world)) atol=1e-12

    roundtrip2 = (inverse(fwd) ∘ fwd)(world)
    @test collect(values(roundtrip2)) ≈ collect(values(world)) atol=1e-12

    s = Spherical(0.0, 90.0, 45.0, 30.0, 180.0, 30.0, 45.0, 30.0)
    fwds, revs = rotate(s), rotate_inv(s)

    @test inverse(fwds) isa rotate_inv
    @test inverse(revs) isa rotate

    celest = (α=10.0, δ=80.0)
    roundtrips = (revs ∘ fwds)(celest)
    dα = mod(roundtrips.α - celest.α + 180, 360) - 180
    @test dα ≈ 0.0 atol=1e-10
    @test roundtrips.δ ≈ celest.δ atol=1e-10

    roundtrips2 = (inverse(fwds) ∘ fwds)(celest)
    dα2 = mod(roundtrips2.α - celest.α + 180, 360) - 180
    @test dα2 ≈ 0.0 atol=1e-10
    @test roundtrips2.δ ≈ celest.δ atol=1e-10

    g = Grism(3.16e5, 1.0, 13.9, 1.0, 0.0, 0.0, 522.52e-9)
    fwdg, revg = disperse(g), disperse_inv(g)

    @test inverse(fwdg) isa disperse_inv
    @test inverse(revg) isa disperse

    world_λ = fwdg((γ=-10.0,))
    @test world_λ.λ ≈ fwdg(-10.0) atol=1e-12
    roundtripg = (revg ∘ fwdg)((γ=-10.0,))
    @test roundtripg.γ ≈ -10.0 atol=1e-9
end

@testset "defaultlonpole" begin
    # Calabretta & Greisen 2002, Sect. 2.2, as corrected by errata 2.1: the
    # default includes ϕ0, not just 0°/180°.
    @test defaultlonpole(0.0, 30.0, 90.0) == 180.0   # zenithal, δ0 < θ0
    @test defaultlonpole(0.0, 90.0, 90.0) == 0.0      # zenithal, δ0 == θ0
    @test defaultlonpole(0.0, -25.0, -25.0) == 0.0    # conic example, δ0 == θ0
    @test defaultlonpole(0.0, -30.0, -25.0) == 180.0
    # non-zero ϕ0: the errata's actual correction
    @test defaultlonpole(40.0, 90.0, 90.0) == 40.0
    @test defaultlonpole(40.0, 30.0, 90.0) == 220.0
end

@testset "nativepole" begin
    # zenithal shortcut: θ0=90 always gives (αp,δp) = (α0,δ0)
    @test nativepole(0.0, 90.0, 45.0, 30.0, 123.0) == (45.0, 30.0)

    # Calabretta & Greisen 2002, Sect. 7.3.2, Table 8: conic equal area
    # projection (θ0=θa=-25°), galactic coordinates
    αp, δp = nativepole(0.0, -25.0, 90.0, -25.0, 0.0)
    @test αp ≈ -90.0 atol=1e-9
    @test δp ≈ 90.0 atol=1e-9

    # same example, ecliptic coordinates: Eq. (8) has two valid solutions
    # and LATPOLE selects the one it names (here, exactly)
    αp2, δp2 = nativepole(0.0, -25.0, -7.0300934, 34.8474143, 6.3839706; latpole=29.8114400)
    @test αp2 ≈ -179.9767827 atol=1e-6
    @test δp2 ≈ 29.8114400 atol=1e-6

    # special case 1: δ0 = ±90° makes αp undefined by Eq. (9)-(10), so
    # αp = α0 by convention regardless of the (self-consistent) δp branch
    @test nativepole(0.0, -25.0, 200.0, 90.0, 0.0)[1] == 200.0

    # the two solutions of δp are angles that are put in (-180°, 180°] (330° is -30°), so that the northern and the southern solutions are both there, and LATPOLE chooses between them as it does in WCSLIB
    @test all(nativepole(0.0, 0.0, 200.0, -60.0, 180.0) .≈ (200.0, 30.0))
    @test all(nativepole(0.0, 0.0, 200.0, -60.0, 180.0; latpole=-90.0) .≈ (20.0, -30.0))
    @test all(nativepole(0.0, 0.0, 200.0, -60.0, 180.0; latpole=30.0) .≈ (200.0, 30.0))
    @test nativepole(0.0, -80.0, 200.0, -90.0, 180.0)[1] == 200.0

    # special case 6: θ0=0, δ0=0, φp-φ0=±90° leaves δp undetermined by
    # Eq. (8), and it is LATPOLE, which is 90° if it is not given (Paper II has
    # no default there, and WCSLIB has the default of LATPOLE)
    @test nativepole(0.0, 0.0, 10.0, 0.0, 90.0)[2] == 90.0
    @test nativepole(0.0, 0.0, 10.0, 0.0, 90.0) == nativepole(0.0, 0.0, 10.0, 0.0, 90.0; latpole=90.0)
    @test nativepole(0.0, 0.0, 10.0, 0.0, -90.0)[2] == 90.0
    αp3, δp3 = nativepole(0.0, 0.0, 10.0, 0.0, 90.0; latpole=40.0)
    @test δp3 == 40.0

    # θ0 marginally beyond ±90° (within the 1e-10° tolerance used by
    # WCSLIB's celset) is clamped rather than rejected; well beyond it errors
    @test nativepole(0.0, 90.0 + 1e-11, 45.0, 30.0, 123.0) == (45.0, 30.0)
    @test_throws ErrorException nativepole(0.0, 91.0, 45.0, 30.0, 123.0)

    # Eq. (8)'s argument marginally outside [-1,1] due to a tiny (1e-8°)
    # perturbation is clamped rather than rejected; a genuinely inconsistent
    # geometry still errors
    @test nativepole(0.0, 0.0, 0.0, 90.0, 1e-8) == (0.0, 0.0)
    @test_throws ErrorException nativepole(0.0, 0.0, 0.0, 90.0, 1.0)

    # a Spherical built from nativepole's output must map (φ0,θ0) to
    # (α0,δ0) exactly, and yield a proper (orthogonal, det=1) rotation
    ϕ0, θ0, α0, δ0, ϕp = 0.0, -25.0, 90.0, -25.0, 0.0
    αp4, δp4 = nativepole(ϕ0, θ0, α0, δ0, ϕp)
    sphere = Spherical(ϕ0, θ0, α0, δ0, ϕp, δp4, αp4, δp4)
    R = rotationmatrix(sphere)
    @test R*R' ≈ I atol=1e-12
    @test det(R) ≈ 1.0 atol=1e-12
    fiducial = rotate_inv(sphere)((ϕ=ϕ0, θ=θ0))
    @test fiducial.α ≈ α0 atol=1e-9
    @test fiducial.δ ≈ δ0 atol=1e-9
end

@testset "asunitsphere / asunitsphere_inv" begin
    # Exact closed-form spot checks
    @test asunitsphere((ϕ=0.0, θ=0.0)) == (x=1.0, y=0.0, z=0.0)
    @test asunitsphere((ϕ=90.0, θ=0.0)) == (x=0.0, y=1.0, z=0.0)
    @test asunitsphere((ϕ=0.0, θ=90.0)) == (x=0.0, y=0.0, z=1.0)

    # Round trip at a grid of native-spherical points
    ϕs = [10.0, 30.0, -45.0, 170.0, -160.0]
    θs = [80.0, 60.0, 45.0, 89.0, -30.0]
    for (ϕ, θ) in zip(ϕs, θs)
        xyz = asunitsphere((ϕ=ϕ, θ=θ))
        @test xyz.x^2 + xyz.y^2 + xyz.z^2 ≈ 1.0 atol=1e-12
        back = asunitsphere_inv(xyz)
        @test back.ϕ ≈ ϕ atol=1e-9
        @test back.θ ≈ θ atol=1e-9
    end

    @test inverse(asunitsphere) == asunitsphere_inv
    @test inverse(asunitsphere_inv) == asunitsphere
    @test outputkeys(asunitsphere) == (:x, :y, :z)
    @test outputkeys(asunitsphere_inv) == (:ϕ, :θ)

    # Redundancy check (see Gnomonic's docstring): composing asunitsphere
    # with Gnomonic's *natural* (unscaled-by-rad2deg(1)) deprojection
    # reproduces gwcs's ToDirectionCosines geometry, up to the documented
    # axis relabeling (X,Y,Z) = (-cosb, cosa, cosc) where (cosa,cosb,cosc)
    # are gwcs's own direction cosines of the ray through (x,y,1).
    x, y = 0.3, -0.5
    vabs = sqrt(1 + x^2 + y^2)
    cosa, cosb, cosc = x/vabs, y/vabs, 1/vabs

    native = deproject(Gnomonic())((x=x*rad2deg(1), y=y*rad2deg(1)))
    xyz = asunitsphere(native)
    @test xyz.x ≈ -cosb atol=1e-12
    @test xyz.y ≈ cosa atol=1e-12
    @test xyz.z ≈ cosc atol=1e-12
end

@testset "Rx / Ry / Rz" begin
    # Exact permutation checks at θ=90° (cheap, exact, catches a
    # transposed-sign error immediately)
    @test Rx(90.0)*[0.0, 1.0, 0.0] ≈ [0.0, 0.0, -1.0] atol=1e-12
    @test Rx(90.0)*[0.0, 0.0, 1.0] ≈ [0.0, 1.0, 0.0] atol=1e-12
    @test Ry(90.0)*[1.0, 0.0, 0.0] ≈ [0.0, 0.0, 1.0] atol=1e-12
    @test Ry(90.0)*[0.0, 0.0, 1.0] ≈ [-1.0, 0.0, 0.0] atol=1e-12
    @test Rz(90.0)*[1.0, 0.0, 0.0] ≈ [0.0, -1.0, 0.0] atol=1e-12
    @test Rz(90.0)*[0.0, 1.0, 0.0] ≈ [1.0, 0.0, 0.0] atol=1e-12

    # Orthogonality at a representative non-special angle
    for R in (Rx(37.0), Ry(37.0), Rz(37.0))
        @test R*R' ≈ I atol=1e-12
        @test det(R) ≈ 1.0 atol=1e-12
    end

    # astropy's RotationSequence3D([30.0, 45.0], axes_order='xy') ground
    # truth (generated from the installed astropy, see plan notes): axes
    # applied in listed order, so Rx first (innermost), then Ry.
    R = Ry(45.0)*Rx(30.0)
    @test R*[1.0, 0.0, 0.0] ≈ [0.7071067811865476, 0.0, 0.7071067811865475] atol=1e-12
    @test R*[0.3, 0.4, 0.5] ≈ [0.047367172745376496, 0.5964101615137755, 0.376896895966552] atol=1e-12

    # Composition with asunitsphere/asunitsphere_inv for the
    # spherical-coordinate form (astropy's SphericalRotationSequence,
    # not a separate primitive there either -- see plan notes), cross
    # -checked against astropy's own ground truth.
    xyz = asunitsphere((ϕ=20.0, θ=10.0))
    rotated = R*[xyz.x, xyz.y, xyz.z]
    native = asunitsphere_inv((x=rotated[1], y=rotated[2], z=rotated[3]))
    @test native.ϕ ≈ 29.57061087976998 atol=1e-10
    @test native.θ ≈ 39.912754805511476 atol=1e-10
end
