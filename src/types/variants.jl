# ==============================================================================
# Variant Types and Data Structures
# ==============================================================================
#
# This module defines core data structures for representing genetic variants
# in rare variant association analysis. Supports SNPs, indels, and structural
# variants with comprehensive annotation and quality information.
#
# Based on: Zeggini & Morris, Chapter 2 - Sequencing Technology and Variant Calling
# ==============================================================================

"""
    AbstractVariant

Abstract supertype for all genetic variant types. All variants must have
a chromosome, position, reference allele, and alternate allele(s).
"""
abstract type AbstractVariant end

"""
    VariantType

Enumeration of variant types for classification purposes.
- `SNP`: Single nucleotide polymorphism
- `INSERTION`: Insertion variant
- `DELETION`: Deletion variant
- `MNP`: Multi-nucleotide polymorphism
- `COMPLEX`: Complex variant
- `SV`: Structural variant
"""
@enum VariantType begin
    SNP_TYPE = 1
    INSERTION = 2
    DELETION = 3
    MNP = 4
    COMPLEX = 5
    SV_TYPE = 6
end

"""
    VariantInfo

Comprehensive information about a single genetic variant including position,
alleles, quality metrics, and annotations.

# Fields
- `id::String`: Variant identifier (e.g., rsID or chr:pos:ref:alt)
- `chromosome::String`: Chromosome name (e.g., "1", "chr1", "X")
- `position::Int64`: 1-based genomic position
- `ref::String`: Reference allele sequence
- `alt::Vector{String}`: Alternate allele sequences (supports multi-allelic)
- `qual::Float64`: Variant quality score (Phred-scaled)
- `filter::Vector{String}`: Filter status (e.g., ["PASS"])
- `info::Dict{String,Any}`: INFO field annotations
- `variant_type::VariantType`: Classification of variant type

# Example
```julia
var = VariantInfo(
    id = "rs12345",
    chromosome = "1",
    position = 100000,
    ref = "A",
    alt = ["G"],
    qual = 99.0,
    filter = ["PASS"],
    info = Dict("AF" => 0.001, "AC" => 5),
    variant_type = SNP_TYPE
)
```
"""
struct VariantInfo <: AbstractVariant
    id::String
    chromosome::String
    position::Int64
    ref::String
    alt::Vector{String}
    qual::Float64
    filter::Vector{String}
    info::Dict{String,Any}
    variant_type::VariantType

    # Inner constructor with validation
    function VariantInfo(id::String, chromosome::String, position::Int64,
                         ref::String, alt::Vector{String}, qual::Float64,
                         filter::Vector{String}, info::Dict{String,Any},
                         variant_type::VariantType)
        # Validate position is positive
        position > 0 || throw(ArgumentError("Position must be positive: $position"))

        # Validate reference allele is not empty
        length(ref) > 0 || throw(ArgumentError("Reference allele cannot be empty"))

        # Validate at least one alternate allele
        length(alt) > 0 || throw(ArgumentError("Must have at least one alternate allele"))

        # Validate quality score is non-negative (or NaN for missing)
        (qual >= 0.0 || isnan(qual)) || throw(ArgumentError("Quality must be non-negative: $qual"))

        new(id, chromosome, position, ref, alt, qual, filter, info, variant_type)
    end
end

"""
    VariantInfo(; kwargs...)

Keyword constructor for VariantInfo with sensible defaults.
"""
function VariantInfo(;
    id::String = ".",
    chromosome::String,
    position::Int64,
    ref::String,
    alt::Union{String, Vector{String}},
    qual::Float64 = NaN,
    filter::Vector{String} = String[],
    info::Dict{String,Any} = Dict{String,Any}(),
    variant_type::Union{VariantType, Nothing} = nothing
)
    # Convert single alt to vector
    alt_vec = alt isa String ? [alt] : alt

    # Auto-detect variant type if not specified
    vtype = if variant_type === nothing
        classify_variant(ref, alt_vec[1])
    else
        variant_type
    end

    VariantInfo(id, chromosome, position, ref, alt_vec, qual, filter, info, vtype)
end

"""
    classify_variant(ref::String, alt::String) -> VariantType

Automatically classify a variant based on reference and alternate alleles.

# Arguments
- `ref`: Reference allele sequence
- `alt`: Alternate allele sequence

# Returns
- `VariantType`: Classification of the variant

# Example
```julia
classify_variant("A", "G")  # Returns SNP_TYPE
classify_variant("AT", "A") # Returns DELETION
classify_variant("A", "ATG") # Returns INSERTION
```
"""
function classify_variant(ref::String, alt::String)::VariantType
    len_ref = length(ref)
    len_alt = length(alt)

    if len_ref == 1 && len_alt == 1
        return SNP_TYPE
    elseif len_ref == len_alt
        return len_ref > 1 ? MNP : SNP_TYPE
    elseif len_ref > len_alt
        return DELETION
    elseif len_alt > len_ref
        return INSERTION
    else
        return COMPLEX
    end
end

"""
    SNP

Specialized type for single nucleotide polymorphisms with optimized storage.

# Fields
- `id::String`: Variant identifier
- `chromosome::String`: Chromosome
- `position::Int64`: Genomic position
- `ref::Char`: Reference nucleotide
- `alt::Char`: Alternate nucleotide
- `maf::Float64`: Minor allele frequency
- `info_score::Float64`: Imputation quality score (INFO/R²)
"""
struct SNP <: AbstractVariant
    id::String
    chromosome::String
    position::Int64
    ref::Char
    alt::Char
    maf::Float64
    info_score::Float64

    function SNP(id, chromosome, position, ref, alt, maf, info_score)
        # Validate nucleotides
        valid_bases = ('A', 'C', 'G', 'T', 'N')
        uppercase(ref) in valid_bases || throw(ArgumentError("Invalid ref base: $ref"))
        uppercase(alt) in valid_bases || throw(ArgumentError("Invalid alt base: $alt"))

        # Validate MAF
        0.0 <= maf <= 0.5 || throw(ArgumentError("MAF must be in [0, 0.5]: $maf"))

        # Validate info score
        0.0 <= info_score <= 1.0 || isnan(info_score) ||
            throw(ArgumentError("Info score must be in [0, 1]: $info_score"))

        new(id, chromosome, position, uppercase(ref), uppercase(alt), maf, info_score)
    end
end

# Convenience constructor
SNP(chromosome::String, position::Int64, ref::Char, alt::Char;
    id::String = "$chromosome:$position:$ref:$alt",
    maf::Float64 = 0.0,
    info_score::Float64 = 1.0) = SNP(id, chromosome, position, ref, alt, maf, info_score)

"""
    Indel

Specialized type for insertion/deletion variants.

# Fields
- `id::String`: Variant identifier
- `chromosome::String`: Chromosome
- `position::Int64`: Genomic position (leftmost position)
- `ref::String`: Reference allele
- `alt::String`: Alternate allele
- `length_change::Int`: Net length change (positive for insertions, negative for deletions)
- `maf::Float64`: Minor allele frequency
"""
struct Indel <: AbstractVariant
    id::String
    chromosome::String
    position::Int64
    ref::String
    alt::String
    length_change::Int
    maf::Float64

    function Indel(id, chromosome, position, ref, alt, length_change, maf)
        length_change == length(alt) - length(ref) ||
            throw(ArgumentError("Length change mismatch"))
        new(id, chromosome, position, ref, alt, length_change, maf)
    end
end

# Convenience constructor
function Indel(chromosome::String, position::Int64, ref::String, alt::String;
               id::String = "$chromosome:$position:$ref:$alt", maf::Float64 = 0.0)
    Indel(id, chromosome, position, ref, alt, length(alt) - length(ref), maf)
end

"""
    SV

Structural variant representation for large genomic alterations.

# Fields
- `id::String`: Variant identifier
- `chromosome::String`: Chromosome
- `position::Int64`: Start position
- `end_position::Int64`: End position
- `sv_type::String`: Type (DEL, DUP, INV, BND, CNV)
- `sv_length::Int`: Length of structural variant
- `info::Dict{String,Any}`: Additional annotations
"""
struct SV <: AbstractVariant
    id::String
    chromosome::String
    position::Int64
    end_position::Int64
    sv_type::String
    sv_length::Int
    info::Dict{String,Any}

    function SV(id, chromosome, position, end_position, sv_type, sv_length, info)
        valid_sv_types = ["DEL", "DUP", "INV", "BND", "CNV", "INS"]
        sv_type in valid_sv_types || throw(ArgumentError("Invalid SV type: $sv_type"))
        end_position >= position || throw(ArgumentError("End must be >= start"))
        new(id, chromosome, position, end_position, sv_type, sv_length, info)
    end
end

# ==============================================================================
# Variant Collections and Utilities
# ==============================================================================

"""
    VariantCollection{V<:AbstractVariant}

A collection of variants with efficient indexing and retrieval.

# Fields
- `variants::Vector{V}`: Vector of variants
- `chr_index::Dict{String,UnitRange{Int}}`: Index by chromosome
- `id_index::Dict{String,Int}`: Index by variant ID
"""
struct VariantCollection{V<:AbstractVariant}
    variants::Vector{V}
    chr_index::Dict{String,UnitRange{Int}}
    id_index::Dict{String,Int}

    function VariantCollection(variants::Vector{V}) where V<:AbstractVariant
        # Build chromosome index
        chr_index = Dict{String,UnitRange{Int}}()
        current_chr = ""
        chr_start = 1

        for (i, var) in enumerate(variants)
            chr = get_chromosome(var)
            if chr != current_chr
                if current_chr != ""
                    chr_index[current_chr] = chr_start:(i-1)
                end
                current_chr = chr
                chr_start = i
            end
        end
        if current_chr != ""
            chr_index[current_chr] = chr_start:length(variants)
        end

        # Build ID index
        id_index = Dict{String,Int}(get_id(var) => i for (i, var) in enumerate(variants))

        new{V}(variants, chr_index, id_index)
    end
end

# ==============================================================================
# Accessor Functions (Generic Interface)
# ==============================================================================

"""
    get_id(variant::AbstractVariant) -> String

Get the variant identifier.
"""
get_id(v::VariantInfo) = v.id
get_id(v::SNP) = v.id
get_id(v::Indel) = v.id
get_id(v::SV) = v.id

"""
    get_chromosome(variant::AbstractVariant) -> String

Get the chromosome for a variant.
"""
get_chromosome(v::VariantInfo) = v.chromosome
get_chromosome(v::SNP) = v.chromosome
get_chromosome(v::Indel) = v.chromosome
get_chromosome(v::SV) = v.chromosome

"""
    get_position(variant::AbstractVariant) -> Int64

Get the genomic position for a variant.
"""
get_position(v::VariantInfo) = v.position
get_position(v::SNP) = v.position
get_position(v::Indel) = v.position
get_position(v::SV) = v.position

"""
    get_ref(variant::AbstractVariant) -> String

Get the reference allele.
"""
get_ref(v::VariantInfo) = v.ref
get_ref(v::SNP) = string(v.ref)
get_ref(v::Indel) = v.ref
get_ref(v::SV) = "N"

"""
    get_alt(variant::AbstractVariant) -> Vector{String}

Get the alternate allele(s).
"""
get_alt(v::VariantInfo) = v.alt
get_alt(v::SNP) = [string(v.alt)]
get_alt(v::Indel) = [v.alt]
get_alt(v::SV) = ["<$(v.sv_type)>"]

"""
    get_maf(variant::AbstractVariant) -> Float64

Get the minor allele frequency.
"""
get_maf(v::VariantInfo) = get(v.info, "MAF", get(v.info, "AF", NaN))
get_maf(v::SNP) = v.maf
get_maf(v::Indel) = v.maf
get_maf(v::SV) = get(v.info, "MAF", NaN)

"""
    is_rare(variant::AbstractVariant; threshold::Float64=0.01) -> Bool

Check if a variant is rare (MAF below threshold).

# Arguments
- `variant`: The variant to check
- `threshold`: MAF threshold for rare variants (default: 0.01 = 1%)

# Returns
- `Bool`: true if MAF < threshold
"""
function is_rare(variant::AbstractVariant; threshold::Float64=0.01)::Bool
    maf = get_maf(variant)
    return !isnan(maf) && maf < threshold
end

"""
    is_singleton(variant::AbstractVariant, n_samples::Int) -> Bool

Check if a variant is a singleton (observed in exactly one chromosome).
"""
function is_singleton(variant::AbstractVariant, n_samples::Int)::Bool
    mac = get_maf(variant) * 2 * n_samples
    return mac < 1.5  # Account for floating point precision
end

"""
    variant_string(variant::AbstractVariant) -> String

Get a string representation of the variant in chr:pos:ref:alt format.
"""
function variant_string(variant::AbstractVariant)::String
    chr = get_chromosome(variant)
    pos = get_position(variant)
    ref = get_ref(variant)
    alt = join(get_alt(variant), ",")
    return "$chr:$pos:$ref:$alt"
end

# ==============================================================================
# Utility Functions
# ==============================================================================

"""
    normalize_chromosome(chr::String) -> String

Normalize chromosome representation (remove 'chr' prefix, handle MT/M).
"""
function normalize_chromosome(chr::String)::String
    # Remove 'chr' prefix if present
    chr_clean = startswith(lowercase(chr), "chr") ? chr[4:end] : chr

    # Normalize mitochondrial chromosome
    if lowercase(chr_clean) in ("m", "mt", "chrm", "chrmt")
        return "MT"
    end

    return uppercase(chr_clean)
end

"""
    chromosome_order(chr::String) -> Int

Get the sort order for a chromosome.
"""
function chromosome_order(chr::String)::Int
    chr_norm = normalize_chromosome(chr)

    # Try to parse as integer (autosomes)
    parsed = tryparse(Int, chr_norm)
    if parsed !== nothing
        return parsed
    end

    # Handle sex and mitochondrial chromosomes
    return if chr_norm == "X"
        23
    elseif chr_norm == "Y"
        24
    elseif chr_norm == "MT"
        25
    else
        26  # Unknown chromosomes sort last
    end
end

"""
    compare_variants(v1::AbstractVariant, v2::AbstractVariant) -> Int

Compare two variants for sorting (by chromosome then position).
Returns negative if v1 < v2, positive if v1 > v2, zero if equal.
"""
function compare_variants(v1::AbstractVariant, v2::AbstractVariant)::Int
    chr1 = chromosome_order(get_chromosome(v1))
    chr2 = chromosome_order(get_chromosome(v2))

    if chr1 != chr2
        return chr1 - chr2
    end

    return get_position(v1) - get_position(v2)
end

"""
    sort_variants!(variants::Vector{<:AbstractVariant})

Sort variants in genomic order (chromosome, then position) in place.
"""
function sort_variants!(variants::Vector{<:AbstractVariant})
    sort!(variants, lt=(v1, v2) -> compare_variants(v1, v2) < 0)
    return variants
end

"""
    sort_variants(variants::Vector{<:AbstractVariant})

Return a sorted copy of variants in genomic order.
"""
function sort_variants(variants::Vector{<:AbstractVariant})
    return sort_variants!(copy(variants))
end

# ==============================================================================
# Base Method Overloads
# ==============================================================================

Base.show(io::IO, v::VariantInfo) = print(io, "Variant($(v.id), $(v.chromosome):$(v.position))")
Base.show(io::IO, v::SNP) = print(io, "SNP($(v.chromosome):$(v.position) $(v.ref)>$(v.alt))")
Base.show(io::IO, v::Indel) = print(io, "Indel($(v.chromosome):$(v.position) $(v.ref)>$(v.alt))")
Base.show(io::IO, v::SV) = print(io, "SV($(v.sv_type), $(v.chromosome):$(v.position)-$(v.end_position))")

Base.length(vc::VariantCollection) = length(vc.variants)
Base.getindex(vc::VariantCollection, i::Int) = vc.variants[i]
Base.getindex(vc::VariantCollection, id::String) = vc.variants[vc.id_index[id]]
Base.iterate(vc::VariantCollection) = iterate(vc.variants)
Base.iterate(vc::VariantCollection, state) = iterate(vc.variants, state)

"""
    ==(v1::AbstractVariant, v2::AbstractVariant) -> Bool

Check equality of two variants based on chromosome, position, and alleles.
"""
function Base.:(==)(v1::AbstractVariant, v2::AbstractVariant)::Bool
    return get_chromosome(v1) == get_chromosome(v2) &&
           get_position(v1) == get_position(v2) &&
           get_ref(v1) == get_ref(v2) &&
           get_alt(v1) == get_alt(v2)
end

Base.hash(v::AbstractVariant, h::UInt) = hash((get_chromosome(v), get_position(v), get_ref(v), get_alt(v)), h)
