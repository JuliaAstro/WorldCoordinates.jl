@testset "Frequency <-> VacuumWavelen" begin
    ν = 1.420405752e9
    λ = redefine(Frequency, VacuumWavelen)((ν=ν,)).λ
    @test λ ≈ 0.211061139 atol=1e-8
    @test redefine(VacuumWavelen, Frequency)((λ=λ,)).ν ≈ ν rtol=1e-12
end

@testset "Frequency <-> RadialVelocity" begin
    ν0 = 1.420405752e9
    @test redefine(Frequency, RadialVelocity, ν0)((ν=ν0,)).v ≈ 0.0 atol=1e-6
    @test redefine(RadialVelocity, Frequency, ν0)((v=0.0,)).ν ≈ ν0 rtol=1e-12

    v = 9.12e6
    ν = redefine(RadialVelocity, Frequency, ν0)((v=v,)).ν
    @test redefine(Frequency, RadialVelocity, ν0)((ν=ν,)).v ≈ v rtol=1e-9
end

@testset "VacuumWavelen <-> RadialVelocity" begin
    λ0 = 0.211061139
    @test redefine(VacuumWavelen, RadialVelocity, λ0)((λ=λ0,)).v ≈ 0.0 atol=1e-6
    @test redefine(RadialVelocity, VacuumWavelen, λ0)((v=0.0,)).λ ≈ λ0 rtol=1e-12

    v = 9.12e6
    λ = redefine(RadialVelocity, VacuumWavelen, λ0)((v=v,)).λ
    @test redefine(VacuumWavelen, RadialVelocity, λ0)((λ=λ,)).v ≈ v rtol=1e-9
end

@testset "VacuumWavelen <-> AirWavelen" begin
    λ = 5.5e-7
    λa = redefine(VacuumWavelen, AirWavelen)((λ=λ,)).λₐ
    @test λa < λ
    @test (λ - λa)/λ ≈ 0.00028 atol=1e-4
    # air->vacuum uses the air wavelength itself to evaluate n(), an
    # approximation the paper documents as accurate to about 1 part in 1e9
    @test redefine(AirWavelen, VacuumWavelen)((λₐ=λa,)).λ ≈ λ rtol=1e-7
end

@testset "Frequency <-> AirWavelen" begin
    ν = 5.4e14
    λa = redefine(Frequency, AirWavelen)((ν=ν,)).λₐ
    @test redefine(AirWavelen, Frequency)((λₐ=λa,)).ν ≈ ν rtol=1e-7
end

@testset "RadialVelocity <-> AirWavelen" begin
    λ0 = 0.211061139
    v = 9.12e6
    λa = redefine(RadialVelocity, AirWavelen, λ0)((v=v,)).λₐ
    @test redefine(AirWavelen, RadialVelocity, λ0)((λₐ=λa,)).v ≈ v rtol=1e-9

    # inverse/∘ round trip through the rest-requiring chained pair
    finv = inverse(redefine(RadialVelocity, AirWavelen, λ0))
    @test finv isa redefine{AirWavelen,RadialVelocity}
    @test (finv ∘ redefine(RadialVelocity, AirWavelen, λ0))((v=v,)).v ≈ v rtol=1e-9
end

@testset "redefine functor" begin
    ν = 1.420405752e9
    λ = redefine(Frequency, VacuumWavelen)((ν=ν,)).λ

    fν2λ = redefine(Frequency, VacuumWavelen)
    @test fν2λ((ν=ν,)) == (λ=λ,)
    @test inverse(fν2λ) isa redefine{VacuumWavelen,Frequency}
    @test inverse(fν2λ)((λ=λ,)) == (ν=ν,)
    @test (inverse(fν2λ) ∘ fν2λ)((ν=ν,)) == (ν=ν,)

    ν0 = 1.420405752e9
    v = 9.12e6
    fν2v = redefine(Frequency, RadialVelocity, ν0)
    @test fν2v((ν=ν0,)).v ≈ 0.0 atol=1e-6
    fv2ν = inverse(fν2v)
    @test fv2ν isa redefine{RadialVelocity,Frequency}
    @test fv2ν((v=0.0,)).ν ≈ ν0 rtol=1e-12
    @test (fv2ν ∘ fν2v)((ν=ν,)).ν ≈ ν rtol=1e-9

    # chained composition: Frequency -> VacuumWavelen -> AirWavelen, field
    # names (λ) line up between the two functors with no glue needed
    fλ2λa = redefine(VacuumWavelen, AirWavelen)
    chained = fλ2λa ∘ fν2λ
    @test chained((ν=ν,)) == (λₐ=redefine(VacuumWavelen, AirWavelen)((λ=λ,)).λₐ,)
end

@testset "redefine composed with affine" begin
    # Illustrative pipeline plumbing (not a complete FITS spectral axis:
    # this package's Affine doesn't itself add a CRVAL reference value).
    # affine_inv echoes whatever field name it's called with, so calling it
    # with (ν=..,) lines up directly with redefine(Frequency, ...)'s input.
    a = Affine([0.0], reshape([1.0], 1, 1), [1e5])
    pixeltoλ = redefine(Frequency, VacuumWavelen) ∘ affine_inv(a)

    celest = pixeltoλ((ν=10.0,))
    @test celest.λ ≈ WorldCoordinates.SPEED_OF_LIGHT/(1e5*10.0) rtol=1e-12

    λtopixel = inverse(pixeltoλ)
    @test λtopixel((λ=celest.λ,)).ν ≈ 10.0 atol=1e-6
end

@testset "redefine input validation" begin
    # a zero rest frequency/wavelength is unphysical and rejected at construction
    @test_throws ErrorException redefine(Frequency, RadialVelocity, 0.0)
    @test_throws ErrorException redefine(VacuumWavelen, RadialVelocity, 0.0)

    # ν=0 / λ=0 would divide by zero in λ=c/ν / ν=c/λ: not a valid frequency or wavelength, which is NaN
    @test all(isnan, redefine(Frequency, VacuumWavelen)((ν=0.0,)))
    @test all(isnan, redefine(VacuumWavelen, Frequency)((λ=0.0,)))

    # v = ±c makes √(c²-v²) = 0: not a valid apparent radial velocity, which is NaN
    ν0 = 1.420405752e9
    λ0 = 0.211061139
    @test all(isnan, redefine(RadialVelocity, Frequency, ν0)((v=WorldCoordinates.SPEED_OF_LIGHT,)))
    @test all(isnan, redefine(RadialVelocity, Frequency, ν0)((v=-WorldCoordinates.SPEED_OF_LIGHT,)))
    @test all(isnan, redefine(RadialVelocity, VacuumWavelen, λ0)((v=WorldCoordinates.SPEED_OF_LIGHT,)))
end

"central finite-difference derivative of a redefine functor wrt its input field"
function numderiv(f::redefine{From,To}, x::Real) where {From,To}
    h = abs(x)*1e-6
    insym, outsym = spectralsymbol(From), spectralsymbol(To)
    plus  = getfield(f(NamedTuple{(insym,)}((x + h,))), outsym)
    minus = getfield(f(NamedTuple{(insym,)}((x - h,))), outsym)
    return (plus - minus)/2h
end

@testset "Table 3 derivatives" begin
    λ = 0.211061139
    @test derivative(VacuumWavelen, Frequency, λ) ≈ numderiv(redefine(VacuumWavelen, Frequency), λ) rtol=1e-6

    ν = 1.420405752e9
    @test derivative(Frequency, VacuumWavelen, ν) ≈ numderiv(redefine(Frequency, VacuumWavelen), ν) rtol=1e-6

    ν0 = 1.420405752e9
    v = 9.12e6
    @test derivative(RadialVelocity, Frequency, v, ν0) ≈ numderiv(redefine(RadialVelocity, Frequency, ν0), v) rtol=1e-6
    @test derivative(Frequency, RadialVelocity, ν, ν0) ≈ numderiv(redefine(Frequency, RadialVelocity, ν0), ν) rtol=1e-6

    λ0 = 0.211061139
    @test derivative(RadialVelocity, VacuumWavelen, v, λ0) ≈ numderiv(redefine(RadialVelocity, VacuumWavelen, λ0), v) rtol=1e-6
    @test derivative(VacuumWavelen, RadialVelocity, λ, λ0) ≈ numderiv(redefine(VacuumWavelen, RadialVelocity, λ0), λ) rtol=1e-6

    # Sect. 4, Eq. (66): the AirWavelen<->VacuumWavelen derivative pair
    λa = 5.5e-7
    @test derivative(AirWavelen, VacuumWavelen, λa) ≈ numderiv(redefine(AirWavelen, VacuumWavelen), λa) rtol=1e-6
    @test derivative(VacuumWavelen, AirWavelen, λ) ≈ numderiv(redefine(VacuumWavelen, AirWavelen), λ) rtol=1e-6
end

@testset "RadioVelocity <-> Frequency" begin
    ν0 = 1.420405752e9
    @test redefine(RadioVelocity, Frequency, ν0)((V=0.0,)).ν ≈ ν0
    @test redefine(Frequency, RadioVelocity, ν0)((ν=ν0,)).V ≈ 0.0 atol=1e-6

    V = 26.108e3
    ν = redefine(RadioVelocity, Frequency, ν0)((V=V,)).ν
    @test redefine(Frequency, RadioVelocity, ν0)((ν=ν,)).V ≈ V rtol=1e-9
end

@testset "Energy <-> Frequency" begin
    ν = 1.420405752e9
    E = redefine(Frequency, Energy)((ν=ν,)).E
    @test E ≈ WorldCoordinates.PLANCK_CONSTANT*ν
    @test redefine(Energy, Frequency)((E=E,)).ν ≈ ν rtol=1e-12
end

@testset "Wavenumber <-> Frequency" begin
    ν = 1.420405752e9
    κ = redefine(Frequency, Wavenumber)((ν=ν,)).κ
    @test κ ≈ ν/WorldCoordinates.SPEED_OF_LIGHT
    @test redefine(Wavenumber, Frequency)((κ=κ,)).ν ≈ ν rtol=1e-12
end

@testset "OpticalVelocity <-> VacuumWavelen" begin
    λ0 = 0.211061139
    @test redefine(OpticalVelocity, VacuumWavelen, λ0)((Z=0.0,)).λ ≈ λ0
    @test redefine(VacuumWavelen, OpticalVelocity, λ0)((λ=λ0,)).Z ≈ 0.0 atol=1e-12

    Z = 9.12e6
    λ = redefine(OpticalVelocity, VacuumWavelen, λ0)((Z=Z,)).λ
    @test redefine(VacuumWavelen, OpticalVelocity, λ0)((λ=λ,)).Z ≈ Z rtol=1e-9
end

@testset "Redshift <-> VacuumWavelen" begin
    λ0 = 0.211061139
    @test redefine(Redshift, VacuumWavelen, λ0)((z=0.0,)).λ ≈ λ0
    @test redefine(VacuumWavelen, Redshift, λ0)((λ=λ0,)).z ≈ 0.0 atol=1e-12

    z = 0.03
    λ = redefine(Redshift, VacuumWavelen, λ0)((z=z,)).λ
    @test redefine(VacuumWavelen, Redshift, λ0)((λ=λ,)).z ≈ z rtol=1e-9
end

@testset "Beta <-> RadialVelocity" begin
    v = 9.12e6
    β = redefine(RadialVelocity, Beta)((v=v,)).β
    @test β ≈ v/WorldCoordinates.SPEED_OF_LIGHT
    @test redefine(Beta, RadialVelocity)((β=β,)).v ≈ v rtol=1e-12
end

@testset "Table 4 derivatives" begin
    ν0 = 1.420405752e9
    V = 26.108e3
    @test derivative(RadioVelocity, Frequency, V, ν0) ≈ numderiv(redefine(RadioVelocity, Frequency, ν0), V) rtol=1e-6
    ν = redefine(RadioVelocity, Frequency, ν0)((V=V,)).ν
    @test derivative(Frequency, RadioVelocity, ν, ν0) ≈ numderiv(redefine(Frequency, RadioVelocity, ν0), ν) rtol=1e-6

    E = redefine(Frequency, Energy)((ν=ν0,)).E
    @test derivative(Energy, Frequency, E) ≈ numderiv(redefine(Energy, Frequency), E) rtol=1e-6
    @test derivative(Frequency, Energy, ν0) ≈ numderiv(redefine(Frequency, Energy), ν0) rtol=1e-6

    κ = redefine(Frequency, Wavenumber)((ν=ν0,)).κ
    @test derivative(Wavenumber, Frequency, κ) ≈ numderiv(redefine(Wavenumber, Frequency), κ) rtol=1e-6
    @test derivative(Frequency, Wavenumber, ν0) ≈ numderiv(redefine(Frequency, Wavenumber), ν0) rtol=1e-6

    λ0 = 0.211061139
    Z = 9.12e6
    @test derivative(OpticalVelocity, VacuumWavelen, Z, λ0) ≈ numderiv(redefine(OpticalVelocity, VacuumWavelen, λ0), Z) rtol=1e-6
    λ = redefine(OpticalVelocity, VacuumWavelen, λ0)((Z=Z,)).λ
    @test derivative(VacuumWavelen, OpticalVelocity, λ, λ0) ≈ numderiv(redefine(VacuumWavelen, OpticalVelocity, λ0), λ) rtol=1e-6

    z = 0.03
    @test derivative(Redshift, VacuumWavelen, z, λ0) ≈ numderiv(redefine(Redshift, VacuumWavelen, λ0), z) rtol=1e-6
    λz = redefine(Redshift, VacuumWavelen, λ0)((z=z,)).λ
    @test derivative(VacuumWavelen, Redshift, λz, λ0) ≈ numderiv(redefine(VacuumWavelen, Redshift, λ0), λz) rtol=1e-6

    v = 9.12e6
    β = redefine(RadialVelocity, Beta)((v=v,)).β
    @test derivative(Beta, RadialVelocity, β) ≈ numderiv(redefine(Beta, RadialVelocity), β) rtol=1e-6
    @test derivative(RadialVelocity, Beta, v) ≈ numderiv(redefine(RadialVelocity, Beta), v) rtol=1e-6
end

@testset "n_air" begin
    @test n_air(5.5e-7) ≈ 1.0003 atol=1e-4
end

@testset "Logarithmic algorithm" begin
    Sr = 1.0e9
    f, finv = expS(Sr), logS(Sr)
    @test f((x=0.0,)).S ≈ Sr
    for x in (-1e6, 0.0, 5e5, 3e6)
        coordvalue = f((x=x,)).S
        @test finv((S=coordvalue,)).x ≈ x atol=1e-6
    end
    # first-order behavior at the reference point: S ≈ Sr + x
    @test f((x=1.0,)).S ≈ Sr + 1.0 rtol=1e-6

    @test inverse(f) isa logS
    @test (finv ∘ f)((x=1.0,)).x ≈ 1.0 rtol=1e-6
end
