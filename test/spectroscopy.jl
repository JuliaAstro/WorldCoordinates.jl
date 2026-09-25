@testset "Grating1D" begin
    # gwcs's own spectroscopy.WavelengthFromGratingEquation docstring
    # example: groove_density=20000/m, spectral_order=-1,
    # alpha_in=alpha_out=sin(0.0001deg in radians).
    g = Grating1D(20000.0, -1.0)
    αin = αout = sind(0.0001)
    @test g((αin=αin, αout=αout)).λ ≈ -1.7453292519934437e-10 atol=1e-20
end

@testset "Grating3D" begin
    # gwcs's own spectroscopy.AnglesFromGratingEquation3D docstring example.
    g = Grating3D(20000.0, -1.0)
    αin = βin = sind(0.0001)
    λ = 2e-6
    out = g((λ=λ, αin=αin, βin=βin))
    @test out.αout ≈ 0.04000174532925199 atol=1e-14
    @test out.βout ≈ -1.7453292519934436e-06 atol=1e-20
    @test out.γout ≈ 0.9991996098716049 atol=1e-14
end

@testset "Snell" begin
    s = Snell()

    # n=1: no refraction, identity
    αin, βin = 0.3, 0.2
    γin = sqrt(1 - αin^2 - βin^2)
    id = s((n=1.0, αin=αin, βin=βin, γin=γin))
    @test id.αout ≈ αin atol=1e-14
    @test id.βout ≈ βin atol=1e-14
    @test id.γout ≈ γin atol=1e-14

    # n≠1: still a unit direction vector
    out = s((n=1.5, αin=αin, βin=βin, γin=γin))
    @test out.αout^2 + out.βout^2 + out.γout^2 ≈ 1.0 atol=1e-12
    @test out.αout ≈ αin/1.5 atol=1e-14
    @test out.βout ≈ βin/1.5 atol=1e-14
end

@testset "Sellmeier" begin
    # gwcs's own spectroscopy.SellmeierGlass docstring example. Note the
    # example's "model(2*u.m)" input gets unit-converted by astropy to
    # 2e6 *micron* before evaluation (SellmeierGlass declares
    # input_units=u.um) -- this package's own API takes λ in metres and
    # converts internally the same way, so passing λ=2.0 (metres)
    # reproduces the identical internal computation and printed result.
    B = (0.58339748, 0.46085267, 3.8915394)
    C = (0.00252643, 0.010078333, 1200.556)
    m = Sellmeier(B, C)
    @test m((λ=2.0,)).n ≈ 2.43634758 atol=1e-8
end

@testset "SellmeierZemax" begin
    # At temperature=reftemperature and pressure=refpressure, delta=0 and
    # the D/E-dependent correction terms vanish exactly (an algebraic
    # identity in the ported formula, not a coincidence), so this must
    # reduce to evaluating the same Sellmeier formula on the same
    # (unscaled) wavelength -- cross-checked against the Sellmeier
    # docstring example above, reusing the same B/C coefficients.
    B = (0.58339748, 0.46085267, 3.8915394)
    C = (0.00252643, 0.010078333, 1200.556)
    D = (0.0, 0.0, 0.0)
    E = (0.0, 0.0, 1.0)
    z = SellmeierZemax(280.0, 280.0, 1.0, 1.0, B, C, D, E)
    @test z((λ=2.0,)).n ≈ Sellmeier(B, C)((λ=2.0,)).n atol=1e-10
end
