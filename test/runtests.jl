using Crystalline, Test

@testset "Crystalline" begin
    # basic symmetry operations
    include("symops.jl")
    include("SquareStaticMatrices.jl")
    include("groups_xyzt_vs_coded.jl")
    include("generators_xyzt_vs_coded.jl")

    # Bravais.jl
    include("niggli.jl")
    include("basisvecs.jl")

    # abstractvecs
    include("kvecs.jl")
    include("wyckoff.jl")
    include("isspecial.jl")

    # JaggedVector type
    include("jaggedvector.jl")

    # symmetry vectors
    include("symmetryvectors.jl")

    # show, notation, and cached info
    include("show.jl")
    include("notation.jl")
    include("orders.jl")

    # group checks
    include("littlegroup_orders.jl")
    include("littlegroups_trim.jl")
    include("pointgroup.jl")

    # loading irreps from .jld files vs parsing of ISOTROPY
    include("parsed_vs_loaded_littlegroup_irreps.jl")

    # our ISOTROPY irreps vs Bilbao's (from a lazy artifact; see `Artifacts.toml`)
    include("bilbao_vs_isotropy.jl")

    # multiplication tables and irreps
    include("irreps_orthogonality.jl")
    include("chartable.jl")
    include("multtable.jl")
    include("irreps_reality.jl")
    include("irreps_physical_reality.jl")
    include("lgirreps_vs_pgirreps_at_Gamma.jl")
    include("irreps_utils.jl")

    # compatibility
    include("compatibility.jl")

    # conjugacy classes and irreps
    include("conjugacy.jl")

    # lattices
    include("fourierlattices.jl")

    # additional k-vectors in Φ-Ω ("special" representation domain vectors)
    include("holosymmetric.jl")

    # band representations & site symmetry groups
    include("classification.jl")  # => does topo classification agree w/ Adrian?
    include("bilbao_bandreps.jl") # => do Bilbao's tabulated k-vectors match ISOTROPY?
    include("bandreps.jl")        # => tests of /src/bandreps.jl
    include("isomorphic_parent_pointgroup.jl") # => do we find the same "parent" point
                                               #    groups as Bilbao?

    # primitivize collections of irreps
    include("primitivize_irreps.jl")

    # analysis of symmetry eigenvalue data (to symmetry vectors)
    include("symeigs_analysis.jl")
    
    # magnetic space groups
    include("mspacegroup.jl")

    # double (spinful) groups
    include("double/groups.jl")
    include("double/lgirreps.jl")
    include("double/pgirreps.jl")
    include("double/siteirreps.jl")
    include("double/irreps_physical_reality.jl")
    include("double/symmetryvectors.jl")
    include("double/show.jl")
    include("double/spinify.jl")

    # group relations (sub- & supergroups)
    include("grouprelations.jl")

    # misc
    include("misc.jl")

    # code quality (method ambiguities, type-piracy, etc.)
    include("aqua.jl")
end