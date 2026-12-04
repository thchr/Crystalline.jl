# ---------------------------------------------------------------------------------------- #
# LittleGroup data loading
"""
    littlegroups(
        sgnum::Integer,
        D::Union{Val{1}, …, Val{3}, Integer} = Val(3);
        spinful::Union{Val{true}, Val{false}, Bool} = Val(false)
    ) -> Dict{String, LittleGroup{D}} or Dict{String, DLittleGroup{D}}

For given space group number `sgnum` and dimension `D`, return the associated little groups
(`LittleGroups{D}`s) at high-symmetry k-points, lines, and planes (see also
[`lgirreps`](@ref)).

Returns a `Dict` with little group **k**-point labels as keys and vectors of
`LittleGroup{D}`s as values.

If `spinful` is `Val(true)` (or `true`), the double little groups are returned instead, as
`DLittleGroup{D}`s.

## Notes
A conventional crystallographic setting is assumed (as in [`spacegroup`](@ref)).

Unlike `spacegroup`, "centering"-copies of symmetry operations are not included in the
returned `LittleGroup`s; as an example, space group 110 (body-centered, with centering
symbol 'I') has a centering translation `[1/2,1/2,1/2]` in the conventional setting:
the symmetry operations returned by `spacegroup` thus includes e.g. both `{1|0}` and 
`{1|½,½,½}` while the symmetry operations returned by `littlegroups` only include
`{1|0}` (and so on).

## References
The underlying 3D data is sourced from the ISOTROPY dataset: see also [`lgirreps`](@ref).
"""
function littlegroups(
    sgnum::Integer,
    ::Val{D}=Val(3),
    jldfile::JLD2.JLDFile=LGS_JLDFILES[D][];
    spinful::Union{Bool, Val{true}, Val{false}}=Val(false)
) where D
    D ∉ (1,2,3) && _throw_invalid_dim(D)
    S = _to_value(spinful)

    sgops_str, klabs, kstrs, opsidxs = _load_littlegroups_data(sgnum, jldfile)

    sgops = SymOperation{D}.(sgops_str)
    lgs = Dict{String, LittleGroup{D}}()
    @inbounds for (klab, kstr, opsidx) in zip(klabs, kstrs, opsidxs)
        lgs[klab] = LittleGroup{D}(sgnum, KVec{D}(kstr), klab, sgops[opsidx])
    end
    if !S # spinless
        return lgs
    end
    return Dict{String, DLittleGroup{D}}(klab => doublegroup(lg) for (klab, lg) in lgs)
end
# convenience functions without Val(D) usage; avoid internally
littlegroups(sgnum::Integer, D::Integer; kws...) = littlegroups(sgnum, Val(D); kws...)

# ---------------------------------------------------------------------------------------- #
# LGIrrep data loading

"""
    lgirreps(
        sgnum::Integer,
        D::Union{Val{1}, …, Val{3}, Integer} = Val(3);
        spinful = Val(false)
    ) -> Dict{String, Collection{LGIrrep{D}}} or Dict{String, Collection{DLGIrrep{D}}}

For given space group number `sgnum` and dimension `D`, return the associated little group
(or "small") irreps (`LGIrrep{D}`s) at high-symmetry k-points, lines, and planes. 

Returns a `Dict` with little group **k**-point labels as keys and vectors of `LGIrrep{D}`s
as values.

If `spinful` is `Val(true)` (or `true`), the double-valued irreps of the double little
groups are returned instead, as `DLGIrrep{D}`s. Their labels are the CDML labels with an
appended `ˢ` (e.g., `"Γ₆ˢ"`).

## Notes
- The returned irreps are complex in general. Real irreps (as needed in time-reversal
  invariant settings) can subsequently be obtained with the [`realify`](@ref) method.
- The irrep labelling follows CDML conventions.
- Irreps along lines or planes may depend on free parameters `αβγ` that parametrize the
  **k** point. To evaluate the irreps at a particular value of `αβγ` and return the
  associated matrices, use `(lgir::LGIrrep)(αβγ)`. If `αβγ` is an empty tuple in this call,
  the matrices associated with `lgir` will be evaluated assuming `αβγ = [0,0,...]`.

## References
The underlying 3D data is sourced from the ISOTROPY ISO-IR dataset. Please cite the original
reference material associated with ISO-IR:

1. Stokes, Hatch, & Campbell, 
   [ISO-IR, ISOTROPY Software Suite](https://stokes.byu.edu/iso/irtables.php).
2. Stokes, Campbell, & Cordes,
   [Acta Cryst. A. **69**, 388-395 (2013)](https://doi.org/10.1107/S0108767313007538).

The ISO-IR dataset is occasionally missing some **k**-points that lie outside the basic
domain but still resides in the representation domain (i.e. **k**-points with postscripted
'A', 'B', etc. labels, such as 'ZA'). In such cases, the missing irreps may instead have
been manually sourced from the Bilbao Crystallographic Database.

The double-valued irreps are sourced from the Bilbao Crystallographic Server's
[double space group irreps](https://cryst.ehu.es/cgi-bin/cryst/programs/representations.pl?tipogrupo=dbg)
tool:

3. Elcoro, Bradlyn, Wang, Vergniory, Cano, Felser, Bernevig, Orobengoa, de la Flor, &
   Aroyo, [J. Appl. Cryst. **50**, 1457 (2017)](https://doi.org/10.1107/S1600576717011712).

The irreps in 2D and 1D are derived from those of a parent space group (e.g., P6mm for
p6mm), and take their labels from the parent. For double groups, the SU(2) operations are
picked as if the operations of the plane or line group were embedded in 3D (see
[`SU2`](@ref)).
"""
function lgirreps(
    sgnum::Integer,
    Dᵛ::Val{D}=Val(3),
    lgs_jldfile::JLD2.JLDFile=LGS_JLDFILES[D][],
    # NB: a positional default cannot see the `spinful` keyword argument, so the default
    #     irrep file is resolved below rather than here
    irs_jldfile::Union{JLD2.JLDFile, Nothing}=nothing;
    spinful::Union{Bool, Val{true}, Val{false}}=Val(false)
) where D
    D ∉ (1,2,3) && _throw_invalid_dim(D)

    lgs = littlegroups(sgnum, Dᵛ, lgs_jldfile; spinful)
    irs_jldfile′ = something(irs_jldfile, _lgirreps_jldfile(Dᵛ, _to_val(spinful)))

    Ps_list, τs_list, realities_list, cdmls_list = _load_lgirreps_data(sgnum, irs_jldfile′)

    lgirsd = Dict{String, Collection{_lgirrep_type(valtype(lgs))}}()
    for (Ps, τs, realities, cdmls) in zip(Ps_list, τs_list, realities_list, cdmls_list)
        klab = klabel(first(cdmls))
        lg   = lgs[klab]
        lgirsd[klab] = Collection(
            [_lgirrep(cdml, lg, P, τ, Reality(reality))
                             for (P, τ, reality, cdml) in zip(Ps, τs, realities, cdmls)])
    end
    
    return lgirsd
end
lgirreps(sgnum::Integer, D::Integer; kws...) = lgirreps(sgnum, Val(D); kws...)

function _lgirrep(cdml, lg::LittleGroup{D}, P, τ, reality) where D
    return LGIrrep{D}(cdml, lg, P, τ, reality)
end
function _lgirrep(cdml, lg::DLittleGroup{D}, P, τ, reality) where D
    return DLGIrrep{D}(cdml, lg, _doubled_matrices(P), _doubled_translations(τ), reality)
end
_lgirrep_type(::Type{LittleGroup{D}}) where D = LGIrrep{D}
_lgirrep_type(::Type{DLittleGroup{D}}) where D = DLGIrrep{D}

_lgirreps_jldfile(::Val{D}, ::Val{false}) where D = LGIRREPS_JLDFILES[D][]
_lgirreps_jldfile(::Val{D}, #=Val{S}=# ::Val{true}) where D = DLGIRREPS_JLDFILES[D][]


# ===== utility functions (loads raw data from the harddisk) =====
function _load_littlegroups_data(sgnum::Integer, jldfile::JLD2.JLDFile)
    @lock LGS_JLDLOCK begin # reads mutate `jldfile`: see `LGS_JLDLOCK`
        jldgroup = jldfile[string(sgnum)]
        sgops_str::Vector{String}      = jldgroup["sgops"]
        klabs::Vector{String}          = jldgroup["klab_list"]
        kstrs::Vector{String}          = jldgroup["kstr_list"]
        opsidxs::Vector{Vector{Int16}} = jldgroup["opsidx_list"]

        return sgops_str, klabs, kstrs, opsidxs
    end
end

function _load_lgirreps_data(sgnum::Integer, jldfile::JLD2.JLDFile)
    @lock LGIRREPS_JLDLOCK begin # reads mutate `jldfile`: see `LGS_JLDLOCK`
        jldgroup = jldfile[string(sgnum)]
        # ≈ 70% of the time in loading all irreps is spent in getting Ps_list and τs_list
        Ps_list::Vector{Vector{Vector{Matrix{ComplexF64}}}}             = jldgroup["matrices_list"]
        τs_list::Vector{Vector{Union{Nothing,Vector{Vector{Float64}}}}} = jldgroup["translations_list"]
        realities_list::Vector{Vector{Int8}}                            = jldgroup["realities_list"]
        cdmls_list::Vector{Vector{String}}                              = jldgroup["cdml_list"]

        return Ps_list, τs_list, realities_list, cdmls_list
    end
end

# ---------------------------------------------------------------------------------------- #
# Evaluation of LGIrrep at specific `αβγ`
function (lgir::AbstractLGIrrep)(αβγ::Union{AbstractVector{<:Real}, Nothing} = nothing)
    Ps = lgir.matrices
    τs = lgir.translations
    if !iszero(τs)
        k = position(lgir)(αβγ)
        Ps′ = [copy(P) for P in Ps] # copy this way to avoid overwriting nested array..!
        for (i,τ) in enumerate(τs)
            if !iszero(τ) && !iszero(k)
                Ps′[i] .*= cispi(2*dot(k,τ))  # note cis(x) = exp(ix)
                # NOTE/TODO/FIXME:
                # This follows the convention in Eq. (11.37) of Inui as well as the Bilbao
                # server, i.e. has Dᵏ({I|𝐭}) = exp(i𝐤⋅𝐭); but disagrees with several other
                # references (e.g. Herring 1937a and Kovalev's book; and even Bilbao's
                # own _publications_?!).
                # In these other references one has Dᵏ({I|𝐭}) = exp(-i𝐤⋅𝐭), while Inui takes
                # Dᵏ({I|𝐭}) = exp(i𝐤⋅𝐭) [cf. (11.36)]. The former choice, i.e. Dᵏ({I|𝐭}) =
                # exp(-i𝐤⋅𝐭) actually appears more natural, since we usually have symmetry 
                # operations acting _inversely_ on functions of spatial coordinates and
                # Bloch phases exp(i𝐤⋅𝐫).
                # Importantly, the exp(i𝐤⋅τ) is also the convention adopted by Stokes et al.
                # in Eq. (1) of Acta Cryst. A69, 388 (2013), i.e. in ISOTROPY (also
                # explicated at https://iso.byu.edu/irtableshelp.php), so, overall,
                # this is probably the sanest choice for this dataset.
                # This weird state of affairs was also noted explicitly by Chen Fang in
                # https://doi.org/10.1088/1674-1056/28/8/087102 (near Eqs. (11-12)).
                #
                # If we wanted swap the sign here, we'd likely have to swap t₀ in the check
                # for ray-representations in `check_multtable_vs_ir(::MultTable, ::LGIrrep)`
                # to account for this difference. It is not enough just to swap the sign
                # - I checked (⇒ 172 failures in test/multtable.jl) - you would have 
                # to account for the fact that it would be -β⁻¹τ that appears in the 
                # inverse operation, not just τ. Same applies here, if you want to 
                # adopt the other convention, it should probably not just be a swap 
                # to -τ, but to -β⁻¹τ. Probably best to stick with Inui's definition.
            end
        end
        
        return Ps′
    else
        return Ps
    end
    # FIXME: Attempt to flip phase convention. Does not pass tests.
    #=
    lg = group(lgir)
    if !issymmorph(lg)
        k = position(lgir)(αβγ)
        for (i,op) in enumerate(lg)
            Ps[i] .*= cis(-4π*dot(k, translation(op)))
        end
    end
    =#
end

# ---------------------------------------------------------------------------------------- #
# Misc functions with `LGIrrep`

"""
    israyrep(lgir::LGIrrep, αβγ=nothing) -> (::Bool, ::Matrix)

Computes whether a given little group irrep `ir` is a ray representation 
by computing the coefficients αᵢⱼ in DᵢDⱼ=αᵢⱼDₖ; if any αᵢⱼ differ 
from unity, we consider the little group irrep a ray representation
(as opposed to the simpler "vector" representations where DᵢDⱼ=Dₖ).
The function returns a boolean (true => ray representation) and the
coefficient matrix αᵢⱼ.
"""
function israyrep(lgir::AbstractLGIrrep, αβγ::Union{Nothing,Vector{Float64}}=nothing) 
    k = position(lgir)(αβγ)
    lg = group(lgir) # indexing into/iterating over `lg` yields the LittleGroup's operations
    Nₒₚ = length(lg)
    α = Matrix{ComplexF64}(undef, Nₒₚ, Nₒₚ)
    # TODO: Verify that this is OK; not sure if we can just use the primitive basis 
    #       here, given the tricks we then perform subsequently?
    mt = MultTable(primitivize(lg)) 
    for (row, oprow) in enumerate(lg)
        for (col, opcol) in enumerate(lg)
            t₀ = translation(oprow) + rotation(oprow)*translation(opcol) - translation(lg[mt.table[row,col]])
            ϕ  = 2π*dot(k,t₀) # include factor of 2π here due to normalized bases
            α[row,col] = cis(ϕ)
        end
    end
    return any(x->norm(x-1.0)>DEFAULT_ATOL, α), α
end


function ⊕(lgir1::LGIrrep{D}, lgir2::LGIrrep{D}) where D
    if position(lgir1) ≠ position(lgir2) || num(lgir1) ≠ num(lgir2) || order(lgir1) ≠ order(lgir2)
        error("The direct sum of two LGIrreps requires identical little groups")
    end
    if lgir1.translations ≠ lgir2.translations
        error("The provided LGIrreps have different translation-factors and cannot be \
               combined within a single translation factor system")
    end
    
    cdml = label(lgir1)*"⊕"*label(lgir2)
    g   = group(lgir1)
    T   = eltype(eltype(lgir1.matrices))
    z12 = zeros(T, irdim(lgir1), irdim(lgir2))
    z21 = zeros(T, irdim(lgir2), irdim(lgir1))
    matrices = [[m1 z12; z21 m2] for (m1, m2) in zip(lgir1.matrices, lgir2.matrices)]
    translations = lgir1.translations
    reality = UNDEF
    iscorep = lgir1.iscorep || lgir2.iscorep

    return LGIrrep{D}(cdml, g, matrices, translations, reality, iscorep)
end

# ---------------------------------------------------------------------------------------- #
# Cosets of a little group in its space group

"""
    cosets(lg::AbstractLittleGroup{D, O<:AbstractOperation{D}}) --> Vector{O}

Return the left coset representatives of the little group `lg` relative to its associated
space group (reduced by centering translations), i.e., a set of operations ``\\{g\\}`` such
that the set of **k**-vectors `\\{g\\mathbf{k}\\}` equals the star of ``\\mathbf{k} =``
`position(lg)`.

Note that `lg` *must* be given in a conventional setting (as returned by
[`littlegroups`](@ref) and [`lgirreps`](@ref)), since it is compared to the conventional
setting space-group operations.
"""
function cosets(lg::AbstractLittleGroup{D}) where D
    sgnum = num(lg)
    sg = spacegroup(sgnum, Val(D); spinful = Val(isspinful(lg)))
    sg_reduced = reduce_ops(sg, centering(sgnum, D))
    return cosets(sg_reduced, lg)
end