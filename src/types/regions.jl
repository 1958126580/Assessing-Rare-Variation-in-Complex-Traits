# ==============================================================================
# Genomic Region Data Structures
# ==============================================================================
#
# This module defines data structures for representing genomic regions
# including genes, regulatory elements, and user-defined variant sets.
#
# Based on: Zeggini & Morris, Chapter 5 - Gene-Based Tests
# ==============================================================================

"""
    AbstractRegion

Abstract supertype for all genomic region types.
"""
abstract type AbstractRegion end

"""
    GenomicRegion

Basic genomic interval with chromosome and coordinates.

# Fields
- `id::String`: Region identifier
- `chromosome::String`: Chromosome name
- `start_pos::Int64`: Start position (1-based, inclusive)
- `end_pos::Int64`: End position (1-based, inclusive)
- `strand::Char`: Strand ('+', '-', or '.')
- `metadata::Dict{String,Any}`: Additional annotations

# Example
```julia
region = GenomicRegion(
    id = "exon1",
    chromosome = "1",
    start_pos = 100000,
    end_pos = 100500,
    strand = '+'
)
```
"""
struct GenomicRegion <: AbstractRegion
    id::String
    chromosome::String
    start_pos::Int64
    end_pos::Int64
    strand::Char
    metadata::Dict{String,Any}

    function GenomicRegion(id, chromosome, start_pos, end_pos, strand, metadata)
        start_pos > 0 || throw(ArgumentError("Start position must be positive"))
        end_pos >= start_pos || throw(ArgumentError("End must be >= start"))
        strand in ('+', '-', '.') || throw(ArgumentError("Strand must be +, -, or ."))
        new(id, chromosome, start_pos, end_pos, strand, metadata)
    end
end

# Convenience constructor
function GenomicRegion(;
    id::String,
    chromosome::String,
    start_pos::Int64,
    end_pos::Int64,
    strand::Char='.',
    metadata::Dict{String,Any}=Dict{String,Any}()
)
    GenomicRegion(id, chromosome, start_pos, end_pos, strand, metadata)
end

# Simple constructor without ID
function GenomicRegion(chromosome::String, start_pos::Int64, end_pos::Int64)
    GenomicRegion("$chromosome:$start_pos-$end_pos", chromosome, start_pos, end_pos, '.', Dict{String,Any}())
end

"""
    GeneRegion

Representation of a gene with exons, introns, and regulatory regions.

# Fields
- `gene_id::String`: Gene identifier (e.g., Ensembl ID)
- `gene_symbol::String`: Gene symbol (e.g., BRCA1)
- `chromosome::String`: Chromosome
- `start_pos::Int64`: Gene start position
- `end_pos::Int64`: Gene end position
- `strand::Char`: Strand orientation
- `exons::Vector{GenomicRegion}`: Exon regions
- `cds::Vector{GenomicRegion}`: Coding sequence regions
- `utr5::Vector{GenomicRegion}`: 5' UTR regions
- `utr3::Vector{GenomicRegion}`: 3' UTR regions
- `biotype::String`: Gene biotype (protein_coding, lncRNA, etc.)
- `metadata::Dict{String,Any}`: Additional annotations

# Example
```julia
gene = GeneRegion(
    gene_id = "ENSG00000012048",
    gene_symbol = "BRCA1",
    chromosome = "17",
    start_pos = 43044295,
    end_pos = 43125483,
    strand = '-',
    exons = exon_regions,
    biotype = "protein_coding"
)
```
"""
struct GeneRegion <: AbstractRegion
    gene_id::String
    gene_symbol::String
    chromosome::String
    start_pos::Int64
    end_pos::Int64
    strand::Char
    exons::Vector{GenomicRegion}
    cds::Vector{GenomicRegion}
    utr5::Vector{GenomicRegion}
    utr3::Vector{GenomicRegion}
    biotype::String
    metadata::Dict{String,Any}

    function GeneRegion(gene_id, gene_symbol, chromosome, start_pos, end_pos, strand,
                        exons, cds, utr5, utr3, biotype, metadata)
        start_pos > 0 || throw(ArgumentError("Start position must be positive"))
        end_pos >= start_pos || throw(ArgumentError("End must be >= start"))
        strand in ('+', '-', '.') || throw(ArgumentError("Invalid strand"))
        new(gene_id, gene_symbol, chromosome, start_pos, end_pos, strand,
            exons, cds, utr5, utr3, biotype, metadata)
    end
end

# Convenience constructor with defaults
function GeneRegion(;
    gene_id::String,
    gene_symbol::String="",
    chromosome::String,
    start_pos::Int64,
    end_pos::Int64,
    strand::Char='.',
    exons::Vector{GenomicRegion}=GenomicRegion[],
    cds::Vector{GenomicRegion}=GenomicRegion[],
    utr5::Vector{GenomicRegion}=GenomicRegion[],
    utr3::Vector{GenomicRegion}=GenomicRegion[],
    biotype::String="",
    metadata::Dict{String,Any}=Dict{String,Any}()
)
    symbol = isempty(gene_symbol) ? gene_id : gene_symbol
    GeneRegion(gene_id, symbol, chromosome, start_pos, end_pos, strand,
               exons, cds, utr5, utr3, biotype, metadata)
end

"""
    VariantSet

A collection of variants grouped for analysis (e.g., variants in a gene).

# Fields
- `id::String`: Set identifier
- `variant_ids::Vector{String}`: IDs of variants in this set
- `region::Union{GenomicRegion, Nothing}`: Optional genomic region
- `weights::Vector{Float64}`: Optional weights for each variant
- `annotation::Dict{String,Any}`: Set-level annotations

# Example
```julia
vset = VariantSet(
    id = "BRCA1_rare",
    variant_ids = ["rs123", "rs456", "rs789"],
    weights = [1.0, 0.8, 1.2]
)
```
"""
struct VariantSet
    id::String
    variant_ids::Vector{String}
    region::Union{GenomicRegion, Nothing}
    weights::Vector{Float64}
    annotation::Dict{String,Any}

    function VariantSet(id, variant_ids, region, weights, annotation)
        if !isempty(weights)
            length(weights) == length(variant_ids) ||
                throw(DimensionMismatch("Weights must match variant count"))
            all(w -> w >= 0, weights) || throw(ArgumentError("Weights must be non-negative"))
        end
        new(id, variant_ids, region, weights, annotation)
    end
end

# Convenience constructor
function VariantSet(;
    id::String,
    variant_ids::Vector{String},
    region::Union{GenomicRegion, Nothing}=nothing,
    weights::Vector{Float64}=Float64[],
    annotation::Dict{String,Any}=Dict{String,Any}()
)
    VariantSet(id, variant_ids, region, weights, annotation)
end

# Simple constructor
function VariantSet(id::String, variant_ids::Vector{String})
    VariantSet(id, variant_ids, nothing, Float64[], Dict{String,Any}())
end

"""
    RegionCollection

Container for multiple genomic regions with efficient retrieval.

# Fields
- `regions::Vector{<:AbstractRegion}`: Vector of regions
- `chr_index::Dict{String,Vector{Int}}`: Index by chromosome
- `id_index::Dict{String,Int}`: Index by region ID
"""
struct RegionCollection{R<:AbstractRegion}
    regions::Vector{R}
    chr_index::Dict{String,Vector{Int}}
    id_index::Dict{String,Int}

    function RegionCollection(regions::Vector{R}) where R<:AbstractRegion
        # Build chromosome index
        chr_index = Dict{String,Vector{Int}}()
        for (i, region) in enumerate(regions)
            chr = get_chromosome(region)
            if !haskey(chr_index, chr)
                chr_index[chr] = Int[]
            end
            push!(chr_index[chr], i)
        end

        # Build ID index
        id_index = Dict{String,Int}(get_id(region) => i for (i, region) in enumerate(regions))

        new{R}(regions, chr_index, id_index)
    end
end

# ==============================================================================
# Accessor Functions
# ==============================================================================

"""
    get_id(region::AbstractRegion) -> String

Get the region identifier.
"""
get_id(r::GenomicRegion) = r.id
get_id(r::GeneRegion) = r.gene_id
get_id(vs::VariantSet) = vs.id

"""
    get_chromosome(region::AbstractRegion) -> String

Get the chromosome for a region.
"""
get_chromosome(r::GenomicRegion) = r.chromosome
get_chromosome(r::GeneRegion) = r.chromosome
get_chromosome(vs::VariantSet) = vs.region === nothing ? "" : vs.region.chromosome

"""
    get_start(region::AbstractRegion) -> Int64

Get the start position of a region.
"""
get_start(r::GenomicRegion) = r.start_pos
get_start(r::GeneRegion) = r.start_pos

"""
    get_end(region::AbstractRegion) -> Int64

Get the end position of a region.
"""
get_end(r::GenomicRegion) = r.end_pos
get_end(r::GeneRegion) = r.end_pos

"""
    get_length(region::AbstractRegion) -> Int64

Get the length of a region in base pairs.
"""
get_length(r::GenomicRegion) = r.end_pos - r.start_pos + 1
get_length(r::GeneRegion) = r.end_pos - r.start_pos + 1

"""
    get_strand(region::AbstractRegion) -> Char

Get the strand of a region.
"""
get_strand(r::GenomicRegion) = r.strand
get_strand(r::GeneRegion) = r.strand

"""
    n_variants(vset::VariantSet) -> Int

Get the number of variants in a variant set.
"""
n_variants(vs::VariantSet) = length(vs.variant_ids)

"""
    get_weights(vset::VariantSet) -> Vector{Float64}

Get variant weights, returning uniform weights if none specified.
"""
function get_weights(vs::VariantSet)::Vector{Float64}
    isempty(vs.weights) ? ones(length(vs.variant_ids)) : vs.weights
end

# ==============================================================================
# Region Operations
# ==============================================================================

"""
    overlaps(region1::AbstractRegion, region2::AbstractRegion) -> Bool

Check if two regions overlap (must be on same chromosome).
"""
function overlaps(r1::AbstractRegion, r2::AbstractRegion)::Bool
    get_chromosome(r1) != get_chromosome(r2) && return false
    return get_start(r1) <= get_end(r2) && get_end(r1) >= get_start(r2)
end

"""
    contains(region::AbstractRegion, position::Int64) -> Bool

Check if a region contains a specific position.
"""
function contains(r::AbstractRegion, position::Int64)::Bool
    return get_start(r) <= position <= get_end(r)
end

"""
    contains(region::AbstractRegion, variant::AbstractVariant) -> Bool

Check if a region contains a variant.
"""
function contains(r::AbstractRegion, variant::AbstractVariant)::Bool
    get_chromosome(r) != get_chromosome(variant) && return false
    return contains(r, get_position(variant))
end

"""
    distance(region1::AbstractRegion, region2::AbstractRegion) -> Int64

Calculate distance between two regions (0 if overlapping, negative not supported).
Returns -1 for different chromosomes.
"""
function distance(r1::AbstractRegion, r2::AbstractRegion)::Int64
    get_chromosome(r1) != get_chromosome(r2) && return -1

    if overlaps(r1, r2)
        return 0
    elseif get_end(r1) < get_start(r2)
        return get_start(r2) - get_end(r1) - 1
    else
        return get_start(r1) - get_end(r2) - 1
    end
end

"""
    merge_regions(regions::Vector{GenomicRegion}) -> Vector{GenomicRegion}

Merge overlapping regions into non-overlapping intervals.
Assumes regions are on the same chromosome.
"""
function merge_regions(regions::Vector{GenomicRegion})::Vector{GenomicRegion}
    isempty(regions) && return GenomicRegion[]

    # Sort by start position
    sorted = sort(regions, by=r -> (r.chromosome, r.start_pos))

    merged = GenomicRegion[]
    current = sorted[1]

    for i in 2:length(sorted)
        next = sorted[i]

        if current.chromosome == next.chromosome && current.end_pos >= next.start_pos - 1
            # Merge overlapping regions
            current = GenomicRegion(
                id = "merged_$(current.id)_$(next.id)",
                chromosome = current.chromosome,
                start_pos = min(current.start_pos, next.start_pos),
                end_pos = max(current.end_pos, next.end_pos),
                strand = current.strand == next.strand ? current.strand : '.'
            )
        else
            push!(merged, current)
            current = next
        end
    end
    push!(merged, current)

    return merged
end

"""
    expand_region(region::GenomicRegion, upstream::Int, downstream::Int) -> GenomicRegion

Expand a region by specified base pairs upstream and downstream.
For + strand: upstream = before start, downstream = after end
For - strand: upstream = after end, downstream = before start
"""
function expand_region(region::GenomicRegion, upstream::Int, downstream::Int)::GenomicRegion
    if region.strand == '-'
        new_start = max(1, region.start_pos - downstream)
        new_end = region.end_pos + upstream
    else
        new_start = max(1, region.start_pos - upstream)
        new_end = region.end_pos + downstream
    end

    GenomicRegion(
        id = region.id,
        chromosome = region.chromosome,
        start_pos = new_start,
        end_pos = new_end,
        strand = region.strand,
        metadata = copy(region.metadata)
    )
end

"""
    expand_region(gene::GeneRegion, upstream::Int, downstream::Int) -> GenomicRegion

Expand a gene region by specified base pairs.
"""
function expand_region(gene::GeneRegion, upstream::Int, downstream::Int)::GenomicRegion
    base_region = GenomicRegion(
        id = gene.gene_id,
        chromosome = gene.chromosome,
        start_pos = gene.start_pos,
        end_pos = gene.end_pos,
        strand = gene.strand
    )
    expand_region(base_region, upstream, downstream)
end

"""
    intersect_regions(r1::GenomicRegion, r2::GenomicRegion) -> Union{GenomicRegion, Nothing}

Return the intersection of two regions, or nothing if they don't overlap.
"""
function intersect_regions(r1::GenomicRegion, r2::GenomicRegion)::Union{GenomicRegion, Nothing}
    !overlaps(r1, r2) && return nothing

    GenomicRegion(
        id = "intersect_$(r1.id)_$(r2.id)",
        chromosome = r1.chromosome,
        start_pos = max(r1.start_pos, r2.start_pos),
        end_pos = min(r1.end_pos, r2.end_pos),
        strand = r1.strand == r2.strand ? r1.strand : '.'
    )
end

# ==============================================================================
# Gene-Specific Functions
# ==============================================================================

"""
    coding_length(gene::GeneRegion) -> Int64

Calculate total coding sequence length for a gene.
"""
function coding_length(gene::GeneRegion)::Int64
    return sum(get_length(cds) for cds in gene.cds; init=0)
end

"""
    exonic_length(gene::GeneRegion) -> Int64

Calculate total exonic length for a gene.
"""
function exonic_length(gene::GeneRegion)::Int64
    return sum(get_length(exon) for exon in gene.exons; init=0)
end

"""
    get_coding_regions(gene::GeneRegion) -> Vector{GenomicRegion}

Get coding sequence regions for a gene.
"""
get_coding_regions(gene::GeneRegion) = gene.cds

"""
    get_exonic_regions(gene::GeneRegion) -> Vector{GenomicRegion}

Get exonic regions for a gene.
"""
get_exonic_regions(gene::GeneRegion) = gene.exons

"""
    is_protein_coding(gene::GeneRegion) -> Bool

Check if a gene is protein-coding.
"""
function is_protein_coding(gene::GeneRegion)::Bool
    return lowercase(gene.biotype) == "protein_coding" && !isempty(gene.cds)
end

"""
    get_upstream_region(gene::GeneRegion, size::Int=2000) -> GenomicRegion

Get the upstream regulatory region for a gene.
"""
function get_upstream_region(gene::GeneRegion, size::Int=2000)::GenomicRegion
    if gene.strand == '-'
        GenomicRegion(
            id = "$(gene.gene_id)_upstream",
            chromosome = gene.chromosome,
            start_pos = gene.end_pos + 1,
            end_pos = gene.end_pos + size,
            strand = gene.strand
        )
    else
        GenomicRegion(
            id = "$(gene.gene_id)_upstream",
            chromosome = gene.chromosome,
            start_pos = max(1, gene.start_pos - size),
            end_pos = gene.start_pos - 1,
            strand = gene.strand
        )
    end
end

"""
    get_downstream_region(gene::GeneRegion, size::Int=1000) -> GenomicRegion

Get the downstream region for a gene.
"""
function get_downstream_region(gene::GeneRegion, size::Int=1000)::GenomicRegion
    if gene.strand == '-'
        GenomicRegion(
            id = "$(gene.gene_id)_downstream",
            chromosome = gene.chromosome,
            start_pos = max(1, gene.start_pos - size),
            end_pos = gene.start_pos - 1,
            strand = gene.strand
        )
    else
        GenomicRegion(
            id = "$(gene.gene_id)_downstream",
            chromosome = gene.chromosome,
            start_pos = gene.end_pos + 1,
            end_pos = gene.end_pos + size,
            strand = gene.strand
        )
    end
end

# ==============================================================================
# Query Functions for Collections
# ==============================================================================

"""
    find_overlapping(collection::RegionCollection, query::GenomicRegion) -> Vector{Int}

Find indices of regions that overlap with the query region.
"""
function find_overlapping(collection::RegionCollection, query::GenomicRegion)::Vector{Int}
    chr = query.chromosome
    !haskey(collection.chr_index, chr) && return Int[]

    result = Int[]
    for idx in collection.chr_index[chr]
        if overlaps(collection.regions[idx], query)
            push!(result, idx)
        end
    end

    return result
end

"""
    find_containing(collection::RegionCollection, chromosome::String, position::Int64) -> Vector{Int}

Find indices of regions that contain the given position.
"""
function find_containing(collection::RegionCollection, chromosome::String, position::Int64)::Vector{Int}
    !haskey(collection.chr_index, chromosome) && return Int[]

    result = Int[]
    for idx in collection.chr_index[chromosome]
        if contains(collection.regions[idx], position)
            push!(result, idx)
        end
    end

    return result
end

"""
    get_region_by_id(collection::RegionCollection, id::String) -> AbstractRegion

Get a region by its ID.
"""
function get_region_by_id(collection::RegionCollection, id::String)
    idx = get(collection.id_index, id, nothing)
    idx === nothing && throw(KeyError("Region not found: $id"))
    return collection.regions[idx]
end

# ==============================================================================
# Base Method Overloads
# ==============================================================================

Base.length(rc::RegionCollection) = length(rc.regions)
Base.getindex(rc::RegionCollection, i::Int) = rc.regions[i]
Base.getindex(rc::RegionCollection, id::String) = get_region_by_id(rc, id)
Base.iterate(rc::RegionCollection) = iterate(rc.regions)
Base.iterate(rc::RegionCollection, state) = iterate(rc.regions, state)

function Base.show(io::IO, r::GenomicRegion)
    print(io, "GenomicRegion($(r.id), $(r.chromosome):$(r.start_pos)-$(r.end_pos))")
end

function Base.show(io::IO, g::GeneRegion)
    print(io, "GeneRegion($(g.gene_symbol), $(g.chromosome):$(g.start_pos)-$(g.end_pos))")
end

function Base.show(io::IO, vs::VariantSet)
    n = length(vs.variant_ids)
    print(io, "VariantSet($(vs.id), $n variants)")
end

function Base.show(io::IO, rc::RegionCollection)
    n = length(rc.regions)
    print(io, "RegionCollection($n regions)")
end
