using Test
using Crystalline

@testset "(Abstract)SymmetryVectors" begin
    brs = bandreps(221) # ::Collection{BandRep{3}}

    # addition of symmetry vectors
    @test brs[1] + brs[2] == SymmetryVector(brs[1]) + SymmetryVector(brs[2])
    @test Vector(brs[1] + brs[2]) == Vector(brs[1]) + Vector(brs[2])

    # multiplication of symmetry vectors
    @test brs[1] + brs[1] == 2brs[1]
    @test -brs[1] == 2brs[1] - 3brs[1]
    @test zero(brs[1]) == 0*brs[1]
    @test brs[3]*7 == 7*brs[3]

    # type-stable summation
    @test sum(brs[1:1]) isa SymmetryVector{3}
    @test sum(brs[1:2]) isa SymmetryVector{3}

    # printing SymmetryVector that have zero-contents
    n = SymmetryVector(brs[1])
    @test n*0 == zero(n)
    @test string(zero(n)) == "[0Γᵢ, 0Rᵢ, 0Mᵢ, 0Xᵢ] (0 bands)"

    # construction from any `AbstractVector` of irrep collections: a `Vector` is used as-is,
    # other `AbstractVector`s are converted to a `Vector`
    lgirsv, multsv = irreps(n), multiplicities(n)
    @test irreps(SymmetryVector(lgirsv, multsv, occupation(n))) === lgirsv
    n′ = SymmetryVector(view(lgirsv, :), multsv, occupation(n))
    @test irreps(n′) isa Vector{Collection{LGIrrep{3}}}
    @test n′ == n
    # ... also for a partial view, e.g., over a subset of k-points
    multsv₁₂ = view(multsv, 1:2)
    n″ = SymmetryVector(view(lgirsv, 1:2), multsv₁₂, occupation(n))
    @test irreps(n″) isa Vector{Collection{LGIrrep{3}}}
    @test n″ == SymmetryVector(lgirsv[1:2], multsv₁₂, occupation(n))
    @test klabels(n″) == klabels(n)[1:2]
end # @testset "(Abstract)SymmetryVectors"

@testset "CompositeBandRep & @composite" begin
    # basic example with `@composite`: agree with `SymmetryVector`
    brs = bandreps(2, Val(3))

    cbr = @composite brs[1] - brs[2] + 2brs[5] - brs[3]*7 - brs[4]*(-8)
    n = brs[1] - brs[2] + 2brs[5] - brs[3]*7 - brs[4]*(-8)

    @test cbr isa CompositeBandRep{3}
    @test cbr == n
    @test SymmetryVector(cbr) == n

    @test size(cbr)        == size(n)
    @test occupation(cbr)  == occupation(n)
    @test irreps(cbr)      == irreps(n)      == irreps(brs)
    @test num(cbr)         == num(n)         == num(brs)
    @test klabels(cbr)     == klabels(n)     == klabels(brs)
    @test irreplabels(cbr) == irreplabels(n) == irreplabels(brs)

    @test cbr - brs[1] == n - brs[1]

    # more challenging examples with `@composite`
    @test (@composite -brs[1]) == -brs[1]
    @test (@composite -brs[end]) == -brs[end]
    @test (@composite -brs[1+end-2]) == -brs[1+end-2]
    @test (@composite brs[1]) == brs[1] == (@composite brs[begin])
    @test ((@composite -brs[1] + brs[2]*3 - brs[7]*(-2) + brs[end] - (-3)*brs[end-2]) == 
           (-brs[1] + brs[2]*3 - brs[7]*(-2) + brs[end] - (-3)*brs[end-2]))
    @test (@composite brs[1] + brs[2] + brs[3] + brs[4]) == # test special parsing rule:
          (brs[1] + brs[2] + brs[3] + brs[4])               # x+y+z ~ +(x,y,z)
    @test (@composite brs[1]+(-2)brs[2]+3brs[3]) == brs[1]+(-2)brs[2]+3brs[3]
end

@testset "`isequal` & `hash` are field-based, like `==`" begin
    brs = bandreps(2, Val(3)) # P-1, where brs[1] + brs[2] == brs[3] + brs[4]
    # same multiplicities, over different irreps
    n  = SymmetryVector(brs[1])
    n′ = SymmetryVector(Collection.(reverse.(irreps(n))), multiplicities(n), occupation(n))
    @test Vector(n) == Vector(n′) && n != n′ && !isequal(n, n′)
    # band representations differing only in time-reversal
    br′ = BandRep(brs[1].siteir, brs[1].n, !brs[1].timereversal)
    @test br′ != brs[1] && !isequal(br′, brs[1])
    # different decompositions of the same symmetry vector
    c₁, c₂ = (@composite brs[1] + brs[2]), (@composite brs[3] + brs[4])
    @test SymmetryVector(c₁) == SymmetryVector(c₂)
    @test c₁ != c₂ && !isequal(c₁, c₂)
end