@testset "PolynomialDistortion, single axis, no auxiliary variables (Sect. 3.1)" begin
    # δ = 2p (Nhat=1, one term: coeff=2, power=1)
    pd = PolynomialDistortion((0.0,), (1.0,), [2.0], [(1.0,)])
    @test pd((3.0,)) ≈ 6.0
    @test pd((0.0,)) ≈ 0.0
    @test pd((p = 3.0,)) == (δ = 6.0,)

    # renormalization (Sect. 2.5.2): p̂ = (p-offset)*scale
    pdr = PolynomialDistortion((1.0,), (2.0,), [1.0], [(1.0,)])
    @test pdr((3.0,)) ≈ (3.0 - 1.0)*2.0   # p̂ = 4, δ = 1*p̂^1 = 4
end

@testset "PolynomialDistortion, auxiliary radial variable (Sect. 3.1, Eq. 11)" begin
    # ρ = √(x²+y²) via auxconst=0, auxouterpower=0.5, auxcoeff=(1,1), auxpower=(2,2);
    # δ = ρ (one term: coeff=1, no var powers, auxpower=1)
    pdr = PolynomialDistortion((0.0,0.0), (1.0,1.0), (0.0,), (0.5,), ((1.0,1.0),), ((2.0,2.0),),
                                [1.0], [(0.0,0.0)], [(1.0,)])
    @test pdr((3.0,4.0)) ≈ 5.0
    @test pdr((0.0,0.0)) ≈ 0.0
    @test pdr((p = (6.0,8.0),)) == (δ = 10.0,)
end

@testset "PolynomialDistortion, zero-factor rule for indeterminate terms (Sect. 3.1)" begin
    # δ = x/ρ (coeff=1, varpower=(1,0), auxpower=(-1,)): indeterminate at the
    # origin (x=ρ=0); the paper specifies the term is taken to be zero there.
    pdx = PolynomialDistortion((0.0,0.0), (1.0,1.0), (0.0,), (0.5,), ((1.0,1.0),), ((2.0,2.0),),
                                [1.0], [(1.0,0.0)], [(-1.0,)])
    @test pdx((0.0,0.0)) == 0.0
    @test pdx((3.0,4.0)) ≈ 3.0/5.0
end

@testset "PolynomialDistortion, axis coupling (Sect. 2.5.1, Fabry-Perot example)" begin
    # δ = 0.001*p1 + 0.002*p2, a stand-in for the paper's Fabry-Perot spectral
    # axis depending on both spatial axes (DP3·NAXES=2, AXIS.1=1, AXIS.2=2)
    pd = PolynomialDistortion((0.0,0.0), (1.0,1.0), [0.001,0.002], [(1.0,0.0),(0.0,1.0)])
    @test pd((100.0,200.0)) ≈ 0.001*100 + 0.002*200
end

@testset "GridDistortion (Sect. 3.4, Eqs. 13,16-18)" begin
    C = [0.0, 1.0, 4.0, 9.0]
    gd = GridDistortion((1.0,), (1.0,), (1.0,), C)
    @test gd((1.0,)) == 0.0
    @test gd((4.0,)) == 9.0
    @test gd((2.5,)) ≈ 2.5   # midway between C[2]=1 and C[3]=4
    @test gd((p = 2.5,)) == (δ = 2.5,)
    # no extrapolation is permitted for distortion functions (Sect. 3.4 point 1)
    @test_throws ErrorException gd((0.0,))
    @test_throws ErrorException gd((4.1,))

    C2 = reshape([0.0,1.0,2.0,10.0,11.0,12.0], 2, 3)
    gd2 = GridDistortion((1.0,1.0), (1.0,1.0), (1.0,1.0), C2)
    @test gd2((1.0,1.0)) == C2[1,1]
    @test gd2((2.0,3.0)) == C2[2,3]
    @test gd2((1.5,1.0)) ≈ (C2[1,1] + C2[2,1])/2
    # matches interpvalue directly, since GridDistortion just wraps it
    @test gd2((1.7,2.3)) ≈ WorldCoordinates.interpvalue(C2, (1.7,2.3))
end

@testset "CubicSplineDistortion / BSplineDistortion (our own convention, Sect. 3.2-3.3 gap)" begin
    # Neither the paper nor WCSLIB defines these; we require only that they
    # interpolate exactly through the grid's own control points.
    C = [0.0, 1.0, 4.0, 9.0, 16.0]
    csd = CubicSplineDistortion((1.0,), (1.0,), (1.0,), C)
    bsd = BSplineDistortion((1.0,), (1.0,), (1.0,), C, 3)
    for i in 1:5
        @test csd((Float64(i),)) ≈ C[i] atol=1e-9
        @test bsd((Float64(i),)) ≈ C[i] atol=1e-9
    end

    C2 = Float64[i + 10j for i in 1:3, j in 1:3]
    csd2 = CubicSplineDistortion((1.0,1.0), (1.0,1.0), (1.0,1.0), C2)
    bsd2 = BSplineDistortion((1.0,1.0), (1.0,1.0), (1.0,1.0), C2, 2)
    for i in 1:3, j in 1:3
        @test csd2((Float64(i), Float64(j))) ≈ C2[i,j] atol=1e-9
        @test bsd2((Float64(i), Float64(j))) ≈ C2[i,j] atol=1e-9
    end

    @test_throws ErrorException csd((0.0,))
end

@testset "Distortions / distort / distort_inv (Sect. 2.1, Eqs. 3-6)" begin
    # axis 1 self-corrected by a simple polynomial, axis 2 passes through unchanged
    pd = PolynomialDistortion((0.0,), (1.0,), [0.01], [(2.0,)])  # δ = 0.01*p1^2
    d = Distortions((pd, nothing), ((1,), nothing))
    f, finv = distort(d), distort_inv(d)

    p = [10.0, 5.0]
    pcorr = f(p)
    @test pcorr ≈ [10.0 + 0.01*100, 5.0]
    @test finv(pcorr) ≈ p atol=1e-8
    @test (finv ∘ f)(p) ≈ p atol=1e-8

    @test inverse(f) isa distort_inv
    @test inverse(finv) isa distort

    nt = f((p1 = 10.0, p2 = 5.0))
    @test nt == (p1 = 11.0, p2 = 5.0)

    # axis coupling: axis 3's correction depends on axes 1 and 2
    pd2 = PolynomialDistortion((0.0,0.0), (1.0,1.0), [0.001,0.002], [(1.0,0.0),(0.0,1.0)])
    d2 = Distortions((nothing, nothing, pd2), (nothing, nothing, (1,2)))
    f2, finv2 = distort(d2), distort_inv(d2)
    p2 = [100.0, 200.0, 5000.0]
    p2corr = f2(p2)
    @test p2corr ≈ [100.0, 200.0, 5000.0 + 0.001*100 + 0.002*200]
    @test finv2(p2corr) ≈ p2 atol=1e-8
end

@testset "distort composed with Affine (prior distortion, Fig. 1)" begin
    # δ = 0.1*p1 applied to axis 1 before the affine transform
    pd = PolynomialDistortion((0.0,), (1.0,), [0.1], [(1.0,)])
    d = Distortions((pd, nothing), ((1,), nothing))
    a = Affine([0.0,0.0], [1.0 0.0; 0.0 1.0], [2.0,2.0])

    chain = affine_inv(a) ∘ distort(d)
    p = (p1 = 10.0, p2 = 5.0)
    w = chain(p)
    @test w == (p1 = 22.0, p2 = 10.0)   # (10+0.1*10)*2=22, 5*2=10

    invchain = inverse(chain)
    @test invchain(w).p1 ≈ p.p1 atol=1e-8
    @test invchain(w).p2 ≈ p.p2 atol=1e-8
end
