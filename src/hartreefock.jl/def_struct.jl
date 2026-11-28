"""
struct `nucleus`
# Fields
- `Z::Int64` proton number of the reference nucleus
- `N::Int64` neutron number of the ref.
- `A::Int64` mass number of the ref.
- `el::String` element (e.g., "He")
- `cnuc::String` string element nameA (e.g., "He8")
- `cZ::Int64` proton number of core nucleus 
- `cN::Int64` neutron number of core
- `corenuc::String` core nucleus (e.g., "He4")
"""  
struct nucleus
    Z::Int64
    N::Int64
    A::Int64
    Aref::Int64
    el::String
    cnuc::String
    cZ::Int64
    cN::Int64
    corenuc::String
end 

"""
struct `chan1b` 
# Fields
- `chs1b::Vector{Dict{Int64,Vector{Int64}}}` dict of single particle states with non-zero contribution (having same l,j) [dict for proton sps, dict for neutron sps]
- `chs1b_redundant::Vector{Dict{Int64,Vector{Int64}}}` redundant version of chs1b (with i>j case)
- `snt2ms::Dict{Int64,Int64}` map from snt idx to modelspace(ms) idx
- `ms2snt::Dict{Int64,Int64}` map from ms idx to snt idx
"""  
struct chan1b 
    chs1b::Vector{Dict{Int64,Vector{Int64}}}
    chs1b_redundant::Vector{Dict{Int64,Vector{Int64}}}
    snt2ms::Dict{Int64,Int64}
    ms2snt::Dict{Int64,Int64}
end

"""
struct `Dict1b` 
# Fields
- `snt2ms::Dict{Int64,Int64}` map from snt idx to modelspace(ms) idx
- `ms2snt::Dict{Int64,Int64}` map from ms idx to snt idxdef_struct.jl
"""
struct Dict1b 
    snt2ms::Dict{Int64,Int64}
    ms2snt::Dict{Int64,Int64}
end

"""
struct `VdictCh`
# Fields
- `Vch::Int64` two-body channel (specified by JPT)
- `Vdict::Dict{Int64,Int64}` dict to get idx from ket, which is used in only `vPandya` function for HFMBPT
"""
struct VdictCh
    Vch::Int64
    Vdict::Dict{Int64,Int64}
end

"""
struct `chan2b`
referred to as "tbc" (two-body channel) in some functions
# Fields
- `Tz::Int64` total tz, -2(pp),0(pn),2(n)
- `prty::Int64` parity
- `J::Int64` total J
- `kets::Vector{Vector{Int64}}` vector of ket (e.g. [1,1], [1,3],...)
"""
struct chan2b
    Tz::Int64
    prty::Int64
    J::Int64
    kets::Vector{NTuple{2,Int64}}    
    nkets::Int64
end

"""
struct `Chan2bD`
# Fields
- `Chan2b::Vector{chan2b}` array of chan2b (ch=1,...,nchan)
- `dict_ch_JPT::Dict{Vector{Int64},VdictCh}` dict to get VdictCh by given key `[J,prty,T]`
- `dict_ch_idx_from_ket::Vector{Dict{UInt64,NTuple{2,Int64}}}` dict to get `(ch,idx)`, having array structure [pnrank(=1/2/3)] and key structure [i_ket,j_ket,J].
- `dict_idx_from_chket::Vector{Dict{Vector{Int64},Int64}}` dict to get idx from ket, having array structure [ch]
"""
struct chan2bD
    Chan2b::Vector{chan2b}
    dict_ch_JPT::Dict{UInt64,VdictCh}
    dict_ch_idx_from_ket::Vector{Dict{UInt64,NTuple{2,Int64}}}
    dict_idx_from_chket::Vector{Dict{Vector{Int64},Int64}}
end

"""
struct `single_util122`, used to make operation related commutator122 matrix manipulation
"""
struct single_util122
    ind1_ia::Vector{Int64}
    ind1_ja::Vector{Int64}
    ind2s::Vector{Int64}
    factor_ia::Matrix{Float64}
    factor_ja::Matrix{Float64}
end

struct PackedTermField{I<:Integer} <: AbstractVector{I}
    terms::Vector{UInt64}
    shift::Int
    mask::UInt64
end
Base.size(v::PackedTermField) = size(v.terms)
Base.IndexStyle(::Type{<:PackedTermField}) = IndexLinear()
Base.@propagate_inbounds Base.getindex(v::PackedTermField{I},i::Int) where I = I((v.terms[i] >> v.shift) & v.mask)

struct PackedWeights <: AbstractVector{Float64}
    terms::Vector{UInt64}
    values::Vector{Float64}
    channel_shift::Int
    weight_shift::Int
    channel_mask::UInt64
    index_mask::UInt64
end
Base.size(v::PackedWeights) = size(v.terms)
Base.IndexStyle(::Type{PackedWeights}) = IndexLinear()
Base.@propagate_inbounds Base.getindex(v::PackedWeights,i::Int) = v.values[v.terms[i] >> v.weight_shift]

# Build packed terms directly, avoiding a simultaneous full Float64 weight
# array. A negative weight_shift marks a lossless fallback to separate arrays.
mutable struct PandyaTermBuilder
    terms::Vector{UInt64}
    values::Vector{Float64}
    lookup::Dict{UInt64,UInt64}
    channel_shift::Int
    weight_shift::Int
    channel_mask::UInt64
    index_mask::UInt64
    fallback::Vector{Float64}
end
Base.length(b::PandyaTermBuilder) = b.weight_shift < 0 ? length(b.fallback) : length(b.terms)
Base.sizehint!(b::PandyaTermBuilder,n::Integer) = (sizehint!(b.terms,n); b)

"""Fixed recoupling indices and coefficients for the inverse Pandya transform.

Two rows per upper-triangular output element hold the direct and exchanged
contractions. The plan belongs to one model space and is read-only in the flow.
Channel, matrix and exact coefficient IDs can share a UInt64 term. The vector
fields then provide read-only views of that storage. Wide or poorly compressing
tables retain separate arrays. Offsets always retain machine width.
The rows are evaluated in `order`, grouped by the Zbar column of their first
term, so that consecutive rows read neighbouring Zbar elements; `values` holds
the row sums of one transform.
"""
struct InversePandyaPlan{C<:AbstractVector{<:Integer},I<:AbstractVector{<:Integer},W<:AbstractVector{Float64}}
    offsets::Vector{Int}
    channels::C
    indices::I
    weights::W
    exchange::Vector{Int8}
    phases::Vector{Float64}
    norms::Vector{Float64}
    order::Vector{Int32}
    values::Vector{Float64}
end

"""Sparse rows of the forward Pandya transform for one coupled channel."""
struct ForwardPandyaPlan{C<:AbstractVector{<:Integer},I<:AbstractVector{<:Integer},W<:AbstractVector{Float64}}
    outputs::Vector{NTuple{2,Int}}
    offsets::Vector{Int}
    channels::C
    indices::I
    weights::W
    normalizations::Vector{Float64}
    occupations::Vector{Float64}
end

"""Utilities for Pandya transformations and scalar commutators."""
struct PandyaObject{P,T}
    numbers::Vector{NTuple{4,Int64}}
    numbers_addinv::Vector{NTuple{4,Int64}}
    Chan2b::Vector{chan2b}
    phkets::Vector{Vector{Int64}}
    copy_1bmat::Vector{Matrix{Float64}}
    vecs_nab::Vector{Vector{Float64}}
    vecs_nab_bar::Vector{Vector{Float64}}
    dict_ich_idx_from_ketcc::Vector{Dict{UInt64,Int64}}
    XYbars::Vector{Vector{Matrix{Float64}}}
    Zbars::Vector{Matrix{Float64}}
    PhaseMats::P
    tMat::Vector{Matrix{Float64}}
    dict_ch2ich::Vector{Int64}
    keys6j::Vector{Vector{Int64}}
    util122::Vector{Vector{single_util122}}
    Mats_hh::Vector{Matrix{Float64}}
    Mats_pp::Vector{Matrix{Float64}}
    Mats_ph::Vector{Matrix{Float64}}
    vec_flat::Vector{Float64}
    idxdict_nth::Dict{UInt64,Int64}
    Pandya3Channels::T
    inverse_plan::Vector{InversePandyaPlan}
    forward_plans::Vector{ForwardPandyaPlan}
end

mutable struct valDictMonopole
    monopole::Vector{Float64}
    vals::Vector{Vector{Int64}}
end
"""
struct `dictTBMEs` contains dictionaries for TBME/monopole
# Fields  
- `dictTBMEs::Vector{Dict{Vector{Int64},Float64}}` one can get pp/pn/nn dict by `dictTBMEs[pnrank]` (`pnrank=1,2,3`)
- `dictMonopole::Vector{Dict{Vector{Int64},valDictMonopole}}` one can get monopole component of two-body interaction by `dictMonopole[pnrank][key]`, `key` to be ket array like `[1,1]`
"""
struct dictSnt
    dictTBMEs::Vector{Dict{Vector{Int64},Vector{Float64}}}
    dictMonopole::Vector{Dict{Vector{Int64},valDictMonopole}}
end


"""
struct `basedat` contains base infomation of the calculation
# Fields
- `nuc::nucleus` information of target/core nucleus 
- `sntf::String` filename/path to input interaction
- `hw::Int64` hbar omega parameter used to define single particle states
- `emax::Int64` emax truncation for the entire calculations
- `ref::String` to specify ref="core" or ref="nucl"
"""
struct basedat
    nuc::nucleus
    sntf::String
    hw::Int64
    emax::Int64
    ref::String 
end

"""
struct `hfdata`, used to calculate multiple nucleus in a single runscript
# Fields
- `nuc::nucleus` information of target/core nucleus
- `data::Vector{Vector{Float64}}` will be experimental data from AME2020 (if available)
- `datatype::Vector{String}` supposed to be ["E"] for now
"""
mutable struct hfdata
    nuc::nucleus
    data::Vector{Vector{Float64}}
    datatype::Vector{String}
end

"""
mutable struct `space_channel`;
dictionaries to get the two-body channels that have kets (specified by pp,ph, etc.)
# Fields
- `pp::Dict{Int64,Vector{Int64}}` particle-particle
- `ph::Dict{Int64,Vector{Int64}}` particle-hole 
- `hh::Dict{Int64,Vector{Int64}}` hole-hole
- `cc::Dict{Int64,Vector{Int64}}` core-core
- `vc::Dict{Int64,Vector{Int64}}` valence-core
- `qc::Dict{Int64,Vector{Int64}}` qspace-core
- `vv::Dict{Int64,Vector{Int64}}` valence-valence
- `qv::Dict{Int64,Vector{Int64}}` qspace-valence
- `qq::Dict{Int64,Vector{Int64}}` qspace-qspace
"""
mutable struct space_channel
    pp::Dict{Int64,Vector{Int64}}
    ph::Dict{Int64,Vector{Int64}}
    hh::Dict{Int64,Vector{Int64}}
    cc::Dict{Int64,Vector{Int64}}
    vc::Dict{Int64,Vector{Int64}}
    qc::Dict{Int64,Vector{Int64}}
    vv::Dict{Int64,Vector{Int64}}
    qv::Dict{Int64,Vector{Int64}}
    qq::Dict{Int64,Vector{Int64}}
end


"""
struct `ModelSpace`
# Fields
- `p_sps::Vector{SingleParticleState}` proton single particle states (only odd integer)
- `n_sps::Vector{SingleParticleState}` neutron single particle states
- `sps::Vector{SingleParticleState}` single particle states (odd number ones=>proton even=>neutron)
- `occ_p::Matrix{Float64}` matrix representing the occupation number of proton (needed for density matrix)
- `occ_n::Matrix{Float64}` matrix representing the occupation number of neutron
- `holes::Vector{Vector{Int64}}` idx list of holes
- `particles::Vector{Vector{Int64}}` idx list of particles
- `spaces::space_channel` space_channel (mutable struct)
"""
struct ModelSpace
    p_sps::Vector{SingleParticleState}
    n_sps::Vector{SingleParticleState}
    sps::Vector{SingleParticleState}  
    occ_p::Matrix{Float64}
    occ_n::Matrix{Float64}
    holes::Vector{Vector{Int64}}
    particles::Vector{Vector{Int64}}
    spaces::space_channel
end

"""
struct `Operator`
# Fields
- `zerobody::Vector{Float64}` zerobody part of the operator
- `onebody::Vector{Matrix{Float64}}` one-body matrix elements ([1]=>proton, [2]=>neutron)
- `twobody::Vector{Matrix{Float64}}` two-body matrix elements, having array structure [ch]
- `hermite::Bool` whether it is hermitian operator or not
- `antihermite::Bool` antihermitian or not
"""
struct Operator
    zerobody::Vector{Float64}
    onebody::Vector{Matrix{Float64}}
    twobody::Vector{Matrix{Float64}}
    hermite::Vector{Bool}
    antihermite::Vector{Bool}
end

"""
struct `HamiltonianNormalOrdered` mainly called `HFobj` in the code.
# Fields
- `H::Operator` Hamiltonian operator
- `E0::Float64` NO0B of H
- `EMP2::Float64` PT2 correction to E0
- `EMP3::Float64` PT3 correction to E0
- `Cp::Matrix{Float64}` eigenvectors of hp, used unitary trans. HO=>HF basis (proton part)
- `Cn::Matrix{Float64}` eigenvectors of hn, unitary trans. HO=>HF basis (neutron part)
- `e1b_p::Vector{Float64}` eigenvalues of hp
- `e1b_n::Vector{Float64}` eigenvalues of hn
- `modelspace::ModelSpace`
"""
struct HamiltonianNormalOrdered
    H::Operator
    E0::Float64
    EMP2::Float64
    EMP3::Float64
    Cp::Matrix{Float64}
    Cn::Matrix{Float64}
    e1b_p::Vector{Float64}
    e1b_n::Vector{Float64}
    modelspace::ModelSpace
    ExpectationValues::Dict{String,Float64}
end

"""
mutable struct `IMSRGobject`
# Fields
- `H0::Operator` Hamiltonian for starting point of BCH product
- `H::Operator` Hamiltonian ``H(s)``
- `s::Vector{Float}` current ``s`` and ``ds``
- `smax::Float` maximum ``s``
- `dsmax::Float` maximum ``ds``
- `maxnormOmega::Float` maximum ||Omega|| for spliting
- `magnusmethod::String` "" or "split" => spliting method, "NS" or "no-split" => w/o spliting
- `eta::Operator` generator of IMSRG flow (antihermite Operator)
- `Omega::Operator` generator of IMSRG flow (antihermite Operator) 
- `eta_criterion::Float` ||eta|| to check convergence
- `denominatorDelta::Float64` parameter for multi-major shell decoupling
- `n_written_omega::Int` # of written Omega by splitting to solve IMSRGflow
- `Ncomm::Vector{Int}` # of commutator evaluated during IMSRG flow
"""
mutable struct IMSRGobject
    H0::Operator
    H::Operator
    s::Vector{Float64}
    smax::Float64
    dsmax::Float64
    maxnormOmega::Float64
    magnusmethod::String
    eta::Operator
    Omega::Operator
    eta_criterion::Float64
    denominatorDelta::Float64
    n_written_omega::Vector{Int64}
    Ncomm::Vector{Int64}
    ExpectationValues::Dict{String,Float64}
end

"""
struct `dWS2n`, Wigner symbols used in PreCalcHOB
# Fields
- `dtri::Dict{Vector{Int64},Float64}` dict for trinomial 
- `dcgm0::Dict{Int64,Float64}` dict for special CG coefficients (l0l'0|L0)
"""
struct dWS2n
    dtri::Dict{Int64,Float64}
    dcgm0::Dict{Int64,Float64}
    dcg_spin::Dict{UInt64,Float64}
    d6j_int::Dict{UInt64,Float64}
    d6j_lj::Dict{UInt64,Float64}    
    d9j_lsj::Dict{Int64,Dict{Int64,Dict{Int64,Float64}}}
    dictHOB::Dict{Int64,Dict{Int64,Dict{Int64,Float64}}}
end 
