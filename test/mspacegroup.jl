using Crystalline, Test
@testset "`spacegroup` vs `mspacegroup` agreement" begin
    for sgnum in 1:MAX_SGNUM[3]
        bns_num = Crystalline.SG2MSG_NUMs_D[sgnum]

        sg = spacegroup(sgnum)
        msg = Crystalline.mspacegroup(bns_num[1], bns_num[2])

        sort_sg  = sort(sg,  by=seitz)
        sort_msg = sort(SymOperation.(msg), by=seitz)

        @test sort_sg ≈ sort_msg
    end
end

@testset "`MSymOperation`: equality and hashing see time reversal" begin
    op = S"-y,x,z+1/2"
    mop, mop′ = MSymOperation(op, false), MSymOperation(op, true)
    @test mop != mop′ && !isequal(mop, mop′) && hash(mop) != hash(mop′)
    @test length(unique([mop, mop′, mop])) == 2
end

@testset "`MSymOperation`" begin
    op = S"-y,x,z+1/2"
    mop, mop′ = MSymOperation(op, false), MSymOperation(op, true)

    # constructors from rotation & translation parts
    @test MSymOperation(rotation(op), translation(op), true) == mop′
    @test MSymOperation(rotation(op), true) == MSymOperation(SymOperation(rotation(op)), true)
    @test_throws MethodError MSymOperation(Matrix(rotation(op)), true) # static input only

    # the prime marks time reversal
    @test seitz(mop)  == "{4₀₀₁⁺|0,0,½}"
    @test seitz(mop′) == "{4₀₀₁⁺|0,0,½}′"

    # `pointgroup`: g and g′ remain distinct (BNS 2.5 = P-11′; 2.6 = P-1′; 2.7 = P_S-1)
    @test seitz.(pointgroup(mspacegroup(2, 5))) == ["1", "-1", "1′", "-1′"]
    @test seitz.(pointgroup(mspacegroup(2, 6))) == ["1", "-1′"]
    @test seitz.(pointgroup(mspacegroup(2, 7))) == ["1", "-1", "1′", "-1′"]
end
