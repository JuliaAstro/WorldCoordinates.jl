@testset "TableLookup M=1, with indexing vector" begin
    # Greisen et al. 2006, Sect. 6.1.1-6.1.2, Eq. (88)-(89)
    Ψ = [1.0, 2.0, 3.0, 4.0]
    C = reshape([10.0, 20.0, 40.0, 70.0], 1, 4)
    tbl = TableLookup((Ψ,), C)
    f, finv = lookup(tbl), lookup_inv(tbl)

    # exact grid points
    @test f((ψ=1.0,)).C == 10.0
    @test f((ψ=4.0,)).C == 70.0

    # linear interpolation midway between grid points
    @test f((ψ=1.5,)).C ≈ 15.0
    @test f((ψ=2.5,)).C ≈ 30.0

    # round trip
    for ψ in (1.2, 1.9, 2.3, 3.7)
        C1 = f((ψ=ψ,)).C
        @test finv((C=C1,)).ψ ≈ ψ atol=1e-9
    end

    # inverse/∘ composition
    @test inverse(f) isa lookup_inv
    @test inverse(finv) isa lookup
    @test (finv ∘ f)((ψ=1.7,)).ψ ≈ 1.7 atol=1e-9

    # boundary extrapolation (half the boundary spacing beyond Ψ1/ΨK)
    @test f((ψ=0.6,)).C ≈ 6.0    # extrapolating the [1,2)->[10,20) interval
    @test f((ψ=4.5,)).C ≈ 85.0   # extrapolating the [3,4)->[40,70) interval
    @test_throws ErrorException f((ψ=0.0,))
    @test_throws ErrorException f((ψ=5.0,))
end

@testset "TableLookup M=1, no indexing vector" begin
    C = reshape([100.0, 200.0, 300.0], 1, 3)
    tbl = TableLookup((Float64[],), C)
    f, finv = lookup(tbl), lookup_inv(tbl)

    @test f((ψ=1.0,)).C == 100.0
    @test f((ψ=1.5,)).C ≈ 150.0
    @test finv((C=150.0,)).ψ ≈ 1.5 atol=1e-9
    @test_throws ErrorException f((ψ=0.0,))
end

@testset "TableLookup M=1, K=1 (single cell)" begin
    C = reshape([42.0], 1, 1)
    tbl = TableLookup((Float64[],), C)
    f = lookup(tbl)
    @test f((ψ=1.0,)).C == 42.0
    @test f((ψ=0.6,)).C == 42.0
    @test f((ψ=1.5,)).C == 42.0
    @test_throws ErrorException f((ψ=1.6,))
end

@testset "TableLookup degenerate repeated index" begin
    # Ψ has a repeated value at 2.0; querying exactly there is undefined
    Ψ = [1.0, 2.0, 2.0, 3.0]
    C = reshape([10.0, 20.0, 25.0, 40.0], 1, 4)
    f = lookup(TableLookup((Ψ,), C))

    @test_throws ErrorException f((ψ=2.0,))
    # intervals not touching the degenerate pair are unaffected
    @test f((ψ=1.5,)).C ≈ 15.0
    @test f((ψ=2.5,)).C ≈ 32.5
end

@testset "TableLookup degenerate axis forbidden for M>1" begin
    # Sect. 6.1.1: "degenerate axes are forbidden" when M>1 (unlike M=1,
    # which explicitly allows Kₘ=1, Sect. 6.1.2) — a Kₘ=1 axis would leave
    # the M-dimensional Newton inverse with a structurally singular
    # Jacobian rather than erroring clearly.
    @test_throws ErrorException TableLookup((Float64[], [1.0, 2.0, 3.0]), zeros(2, 1, 3))
end

@testset "TableLookup M=2 joint table" begin
    Ψa = [1.0, 2.0, 3.0]
    Ψb = [1.0, 2.0]
    C = zeros(2, 3, 2)
    for i in 1:3, j in 1:2
        C[1,i,j] = 10*i + j
        C[2,i,j] = 100*i - j
    end
    tbl = TableLookup((Ψa, Ψb), C)
    f, finv = lookup(tbl), lookup_inv(tbl)

    # exact grid point
    out = f((ψ=(2.0, 1.0),))
    @test out.C == (21.0, 199.0)

    # bilinear interpolation at an interior point
    out2 = f((ψ=(2.5, 1.5),))
    @test out2.C[1] ≈ 26.5
    @test out2.C[2] ≈ 248.5

    # round trip via the M>1 Newton solve
    for ψ in ((1.3, 1.2), (2.7, 1.8), (2.0, 1.0))
        c = f((ψ=ψ,)).C
        ψ2 = finv((C=c,)).ψ
        @test collect(ψ2) ≈ collect(ψ) atol=1e-6
    end

    @test inverse(f) isa lookup_inv
    @test inverse(finv) isa lookup
    @test (finv ∘ f)((ψ=(2.3, 1.4),)).ψ |> collect ≈ collect((2.3, 1.4)) atol=1e-6
end
