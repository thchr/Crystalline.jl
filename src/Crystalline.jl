module Crystalline

# dependencies
using LinearAlgebra
using StaticArrays
using DelimitedFiles
using JLD2
using PrettyTables
using Combinatorics           # → `find_isomorphic_parent_pointgroup` in pointgroup.jl
using Reexport
using DocStringExtensions
using Statistics: quantile    # →  `filling2isoval` in fourierlattices.jl
import Graphs
using StructEquality: @struct_hash_equal, @struct_hash_equal_isequal
# NB: `@struct_hash_equal` and `@struct_hash_equal_isequal` are macros for automatically
#     defining field-based `==` & `hash` of structs; the latter also defining field-based
#     `isequal`. Usually, `@struct_hash_equal` is enough, since generic `isequal` falls back
#     to `==`; for `AbstractArray`-subtyping types, though, `isequal` falls back to
#     element-wise comparison, ignoring non-element fields, and then disagreeing w/ `hash`;
#     so we use `struct_hash_equal_isequal` for any type that subtypes `AbstractArray`

using Base: OneTo, @propagate_inbounds

import Base: getindex, setindex!,      # → iteration/AbstractArray interface
             IndexStyle, size, copy,   # ⤶
             iterate,
             string, zero,
             show, summary,
             *, +, -, ==, ImmutableDict,
             isone, one,
             convert, parent,
             sort!
import LinearAlgebra: inv


# include submodules
include("SquareStaticMatrices.jl")
using .SquareStaticMatrices # exports `SSqMatrix{D,T}`
                            # used in `SymOperation` struct

include("jaggedvector.jl")
using .Jagged: JaggedVector # exports `JaggedVector` (memory-efficient vector of vectors) 
                            # used in `SymmetryVector` struct

# include vendored SmithNormalForm.jl package from ../.vendor/
include("../.vendor/SmithNormalForm/src/SmithNormalForm.jl")
using .SmithNormalForm: smith, Smith
export smith, Smith # export, so that loading Crystalline also namespaces these

@reexport using Bravais
import Bravais: primitivize, conventionalize, cartesianize, transform, centering
using Bravais: stack, all_centeringtranslations, centeringtranslation,
               centering_volume_fraction

include("surface_unitcell.jl")
export surface_basis # TODO: move to Bravais (but tricky cf. SmithNormalForm dependency)

# included files and exports
include("constants.jl")
export MAX_SGNUM, MAX_SUBGNUM, MAX_MSGNUM, MAX_MSUBGNUM, ENANTIOMORPHIC_PAIRS

include("utils.jl") # misc utility methods

include("types.jl") # defines useful types for space group symmetry analysis
export AbstractSpaceGroup, AbstractPointGroup,   # abstract supertypes, to dispatch on: each
       AbstractLittleGroup, AbstractSiteGroup,   # spans a kind of group or irrep and its
       AbstractLGIrrep, AbstractPGIrrep,         # ordinary, double, magnetic and
       AbstractSiteIrrep                         # subperiodic variants
export SymOperation,                        # types
       DirectBasis, ReciprocalBasis,
       Reality, REAL, PSEUDOREAL, COMPLEX,
       Collection,
       MultTable, LGIrrep, PGIrrep, SiteIrrep,
       KVec, RVec,
       SpaceGroup, PointGroup, LittleGroup,
       CharacterTable,
       # operations on ...
       matrix, xyzt,                        # ::AbstractOperation
       rotation, translation, 
       issymmorph,                          # ::SymOperation
       num, order, operations,              # ::AbstractGroup
       klabel, characters,                  # ::AbstractIrrep
       classcharacters,
       label, reality, group,
       ⊕,
       israyrep,                            # ::LGIrrep
       isspecial,
       irdim,
       dim, parts,                          # ::KVec & RVec
       irreplabels, klabels,                # ::BandRep & ::SymmetryVector
       isspinful

include("types_symmetryvectors.jl")
export SymmetryVector, SymmetryVectors, BandRep, CompositeBandRep
export irreps, multiplicities, occupation
export @composite

include("collection_extensions.jl") # various methods on `Collection{T}` for various `T`

include("notation.jl")
export schoenflies, iuc, centering, seitz, mulliken

include("subperiodic.jl")
export SubperiodicGroup

include("magnetic/notation-data.jl")
include("magnetic/types.jl")
export MSymOperation, MSpaceGroup

include("double/types.jl")
include("double/su2_table.jl")
include("double/su2.jl")
include("double/groups.jl")
include("double/irreps.jl")
include("double/notation.jl")
include("double/show.jl")
include("double/spinify.jl")
export SU2, DSymOperation, isbarred
export DSpaceGroup, DPointGroup, DLittleGroup, DSiteGroup
export doublegroup
export DLGIrrep, DPGIrrep, DSiteIrrep
export spinify

include("tables/rotation_translation.jl")
include("tables/groups/pointgroup.jl")
include("tables/groups/spacegroup.jl")
include("tables/groups/subperiodicgroup.jl")
include("tables/groups/mspacegroup.jl")
include("tables/generators/pointgroup.jl")
include("tables/generators/spacegroup.jl")
include("tables/generators/subperiodicgroup.jl")

include("assembly/groups/pointgroup.jl")
include("assembly/groups/spacegroup.jl")
include("assembly/groups/subperiodicgroup.jl")
include("assembly/groups/mspacegroup.jl")
export pointgroup, spacegroup, subperiodicgroup, mspacegroup

include("assembly/generators/pointgroup.jl")
include("assembly/generators/spacegroup.jl")
include("assembly/generators/subperiodicgroup.jl")
export generate, generators

include("orders.jl")

include("symops.jl") # symmetry operations for space, plane, and line groups
export @S_str, compose,
       issymmorph, littlegroup, orbit,
       reduce_ops,
       issubgroup, isnormal,
       cosets

include("conjugacy.jl") # construction of conjugacy classes
export classes, is_abelian

include("wyckoff.jl") # wyckoff positions and site symmetry groups
export wyckoffs, WyckoffPosition,
       multiplicity,
       SiteGroup, sitegroup, sitegroups,
       cosets,
       findmaximal,
       siteirreps

include("symeigs2irrep.jl") # find irrep multiplicities from symmetry eigenvalue data
export find_representation

include("pointgroup.jl") # symmetry operations for crystallographic point groups
export pgirreps, PG_IUCs, find_isomorphic_parent_pointgroup

include("irreps_reality.jl")
export realify, realify!, calc_reality

include("irreps_physical_reality.jl")
export physical_realify, timereversal_unitary

# Large parts of the functionality in special_representation_domain_kpoints.jl should not be
# in the core module, but belongs in a build file or similar. For now, the main goal of the
# file hasn't been achieved and the other methods are non-essential. So, we skip it.
#= 
# TODO: The `const ΦNOTΩ_KVECS_AND_MAPS = _ΦnotΩ_kvecs_and_maps_imdict()` call takes 15 s
#       precompile. It is a fundamentally awful idea to do it this way.
using CSV                     # → special_representation_domain_kpoints.jl
include("special_representation_domain_kpoints.jl")
export ΦnotΩ_kvecs
=#

include("littlegroup_irreps.jl")
export lgirreps, littlegroups

include("fourierlattices.jl")
export ModulatedFourierLattice,
       getcoefs, getorbits, levelsetlattice,
       modulate, normscale, normscale!,
       isoval2filling, filling2isoval

include("compatibility.jl")
export subduction_count, remap_to_kstar

include("bandreps.jl")
export bandreps

include("tqc_analysis.jl")
export iscompatible, calc_topology, symmetry_indicators
export indicator_group, indicator_group_as_string
export basisdim
export TopologyKind, TRIVIAL, NONTRIVIAL, FRAGILE
public includes_connectivity # unexported, but relied on by downstream packages

include("symeigs_analysis.jl")
export collect_compatible, collect_irrep_annotations

include("grouprelations/grouprelations.jl")
export maximal_subgroups, minimal_supergroups, conjugacy_relations

include("show.jl") # printing of structs from src/[types.jl, types_symmetry_vectors.jl, …]

include("deprecations.jl")
export classification, nontrivial_factors, calc_bandreps

# some functions are extensions of base-owned names; we need to (re)export them in order to 
# get the associated docstrings listed by Documeter.jl
export position, inv, isapprox

# ---------------------------------------------------------------------------------------- #
# EXTENSIONS AND JLD-FILE INITIALIZATION

# define functions we want to extend and have accessible via `Crystalline.(...)` if an
# extension is loaded
function _create_isosurf_plot_data end # implemented on CrystallineMakieExt load
function mesh_3d_levelsetlattice end
function isocaps_3d_levelsetlattice end

## __init__
# - open .jld2 data files, so we don't need to keep opening/closing them

# store the opened jldfiles in `Ref{..}`s for type-stability's sake (need `Ref` since we
# need to mutate them in `__init__` but cannot use `global const` in a function, cf.
# https://github.com/JuliaLang/julia/issues/13817)
const LGIRREPS_JLDFILES = ntuple(_ -> Ref{JLD2.JLDFile{JLD2.MmapIO}}(), Val(3))
const LGS_JLDFILES      = ntuple(_ -> Ref{JLD2.JLDFile{JLD2.MmapIO}}(), Val(3))
const PGIRREPS_JLDFILE  = Ref{JLD2.JLDFile{JLD2.MmapIO}}()
const DLGIRREPS_JLDFILES = ntuple(_ -> Ref{JLD2.JLDFile{JLD2.MmapIO}}(), Val(3))
const DPGIRREPS_JLDFILE = Ref{JLD2.JLDFile{JLD2.MmapIO}}()

# reading a `JLDFile` mutates it (its IO cursor + caches of loaded datasets), and JLD2 does
# not lock reads: so the handles above must not be read from several threads at once. Each
# lock guards the files read by one loader (`_load_lgirreps_data`, `_load_pgirreps_data`,
# `_load_littlegroups_data`), not by one JLD2 file (a loader may cover multiple files)
const LGS_JLDLOCK      = ReentrantLock() # `_load_littlegroups_data`: `LGS_JLDFILES`
const LGIRREPS_JLDLOCK = ReentrantLock() # `_load_lgirreps_data`: `(D)LGIRREPS_JLDFILES`
const PGIRREPS_JLDLOCK = ReentrantLock() # `_load_pgirreps_data`: `(D)PGIRREPS_JLDFILE`

const DATA_DIR = joinpath(dirname(@__DIR__), "data")

function __init__()
    # open `LGIrrep` and `LittleGroup` data files for read access on package load (this
    # saves a lot of time compared to `jldopen`ing each time we call e.g. `lgirreps`,
    # where the time for opening/closing otherwise dominates)
    for D in (1,2,3)
        global LGIRREPS_JLDFILES[D][] =
            JLD2.jldopen(DATA_DIR*"/irreps/lgs/$(D)d/irreps_data.jld2", "r")
        global LGS_JLDFILES[D][] =
            JLD2.jldopen(DATA_DIR*"/irreps/lgs/$(D)d/littlegroups_data.jld2", "r")
        global DLGIRREPS_JLDFILES[D][] =
            JLD2.jldopen(DATA_DIR*"/irreps/lgs/$(D)d/irreps_data_spinful.jld2", "r")
    end
    global PGIRREPS_JLDFILE[] = # only has 3D data; no need for tuple over dimensions
            JLD2.jldopen(DATA_DIR*"/irreps/pgs/3d/irreps_data.jld2", "r")
    global DPGIRREPS_JLDFILE[] = # only has 3D data, as for `PGIRREPS_JLDFILE`
            JLD2.jldopen(DATA_DIR*"/irreps/pgs/3d/irreps_data_spinful.jld2", "r")

    # ensure we close files on exit
    atexit(() -> foreach(jldfile -> close(jldfile[]), LGIRREPS_JLDFILES))
    atexit(() -> foreach(jldfile -> close(jldfile[]), LGS_JLDFILES))
    atexit(() -> close(PGIRREPS_JLDFILE[]))
    atexit(() -> foreach(jldfile -> close(jldfile[]), DLGIRREPS_JLDFILES))
    atexit(() -> close(DPGIRREPS_JLDFILE[]))
end

# precompile statements
include("precompile.jl")

end # module
