using Crystalline, Test, Aqua
using LinearAlgebra: Factorization, AbstractQ
using Crystalline.Jagged: JaggedVector

@testset "Aqua" begin
    Aqua.test_all(Crystalline;
        # tested separately below, to allow ignoring a specific, known ambiguity
        ambiguities = false,
        # Contour, Meshing, & LayeredLayouts are only used in the package extensions
        stale_deps = (; ignore = [:Contour, :Meshing, :LayeredLayouts]),
        # test dependencies are specified in test/Project.toml, not via [extras]
        deps_compat = (; check_extras = false),
        # slow (precompiles a dummy package depending on Crystalline)
        persistent_tasks = false)

    # `convert(::Type{JaggedVector{T}}, iter)` (untyped `iter`) is ambiguous with LinearAlgebra's
    # `convert(::Type{T}, ::Union{Factorization, AbstractQ}) where T<:AbstractArray`; no one
    # will ever convert a factorization to a `JaggedVector`, so we ignore that ambiguity.
    # (Aqua's `test_ambiguities` can only exclude _all_ methods of a function, so we use
    # `Test.detect_ambiguities` directly instead.)
    function is_ignored_ambiguity((m1, m2))
        ms = (m1, m2)
        all(m -> m.name === :convert, ms) || return false
        any(m -> m.module === Crystalline.Jagged, ms) || return false
        return any(m -> m.sig <: Tuple{Any, Any, Union{Factorization, AbstractQ}}, ms)
    end
    ambs = filter(!is_ignored_ambiguity, Test.detect_ambiguities(Crystalline; recursive=true))
    @test isempty(ambs)
    isempty(ambs) || foreach(((m1, m2),) -> println(m1, "\n  vs. ", m2), ambs)
end
