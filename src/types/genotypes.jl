# ==============================================================================
# Genotype Data Structures
# ==============================================================================
#
# This module defines efficient data structures for storing and manipulating
# genotype data from sequencing studies. Supports both hard-called genotypes
# and dosage/probability data from imputation.
#
# Based on: Zeggini & Morris, Chapter 2 - Data Management and Quality Control
# ==============================================================================

"""
    AbstractGenotypes

Abstract supertype for all genotype storage types.
"""
abstract type AbstractGenotypes end

"""
    GenotypeEncoding

Enumeration of genotype encoding schemes.
- `ADDITIVE`: Count of alternate alleles (0, 1, 2)
- `DOMINANT`: 0 = ref/ref, 1 = at least one alt
- `RECESSIVE`: 0 = ref/ref or het, 1 = alt/alt
- `GENOTYPIC`: Full genotype representation
"""
@enum GenotypeEncoding begin
    ADDITIVE = 1
    DOMINANT = 2
    RECESSIVE = 3
    GENOTYPIC = 4
end

"""
    MissingGenotypeValue

Constant representing missing genotype data.
"""
const MISSING_GENOTYPE = -1
const MISSING_DOSAGE = NaN

"""
    GenotypeMatrix

Dense matrix representation of genotype data. Efficient for moderate-sized
datasets with low missingness.

# Fields
- `data::Matrix{Int8}`: Genotype matrix (variants × samples), values -1,0,1,2
- `sample_ids::Vector{String}`: Sample identifiers
- `variant_ids::Vector{String}`: Variant identifiers
- `encoding::GenotypeEncoding`: Genotype encoding scheme

# Genotype Values
- `-1`: Missing genotype
- `0`: Homozygous reference (0/0)
- `1`: Heterozygous (0/1 or 1/0)
- `2`: Homozygous alternate (1/1)

# Example
```julia
# Create 10 variants × 100 samples genotype matrix
geno = GenotypeMatrix(
    rand(Int8[-1, 0, 1, 2], 10, 100),
    ["sample_\$i" for i in 1:100],
    ["var_\$i" for i in 1:10]
)
```
"""
struct GenotypeMatrix <: AbstractGenotypes
    data::Matrix{Int8}
    sample_ids::Vector{String}
    variant_ids::Vector{String}
    encoding::GenotypeEncoding

    function GenotypeMatrix(data::Matrix{Int8}, sample_ids::Vector{String},
                           variant_ids::Vector{String},
                           encoding::GenotypeEncoding=ADDITIVE)
        nvar, nsamp = size(data)

        # Validate dimensions
        length(sample_ids) == nsamp ||
            throw(DimensionMismatch("Sample IDs ($(length(sample_ids))) must match columns ($nsamp)"))
        length(variant_ids) == nvar ||
            throw(DimensionMismatch("Variant IDs ($(length(variant_ids))) must match rows ($nvar)"))

        # Validate genotype values
        valid_values = Int8[-1, 0, 1, 2]
        all(g in valid_values for g in data) ||
            throw(ArgumentError("Genotype values must be in {-1, 0, 1, 2}"))

        new(data, sample_ids, variant_ids, encoding)
    end
end

# Convenience constructor with automatic ID generation
function GenotypeMatrix(data::Matrix{Int8}; encoding::GenotypeEncoding=ADDITIVE)
    nvar, nsamp = size(data)
    sample_ids = ["sample_$i" for i in 1:nsamp]
    variant_ids = ["variant_$i" for i in 1:nvar]
    GenotypeMatrix(data, sample_ids, variant_ids, encoding)
end

"""
    SparseGenotypes

Sparse representation of genotype data. Memory-efficient for rare variants
where most genotypes are reference homozygous.

# Fields
- `n_samples::Int`: Number of samples
- `n_variants::Int`: Number of variants
- `sample_ids::Vector{String}`: Sample identifiers
- `variant_ids::Vector{String}`: Variant identifiers
- `het_indices::Vector{Vector{Int}}`: Per-variant indices of heterozygous samples
- `hom_alt_indices::Vector{Vector{Int}}`: Per-variant indices of homozygous alt samples
- `missing_indices::Vector{Vector{Int}}`: Per-variant indices of missing samples

# Memory Efficiency
For a rare variant with MAF=0.001 in 100,000 samples:
- Dense: 100,000 bytes
- Sparse: ~200 carrier indices × 4 bytes = 800 bytes

# Example
```julia
sparse_geno = SparseGenotypes(
    100000, 1000,
    sample_ids, variant_ids,
    het_indices, hom_alt_indices, missing_indices
)
```
"""
struct SparseGenotypes <: AbstractGenotypes
    n_samples::Int
    n_variants::Int
    sample_ids::Vector{String}
    variant_ids::Vector{String}
    het_indices::Vector{Vector{Int}}
    hom_alt_indices::Vector{Vector{Int}}
    missing_indices::Vector{Vector{Int}}

    function SparseGenotypes(n_samples, n_variants, sample_ids, variant_ids,
                             het_indices, hom_alt_indices, missing_indices)
        length(sample_ids) == n_samples ||
            throw(DimensionMismatch("Sample IDs must match n_samples"))
        length(variant_ids) == n_variants ||
            throw(DimensionMismatch("Variant IDs must match n_variants"))
        length(het_indices) == n_variants ||
            throw(DimensionMismatch("het_indices must have n_variants entries"))
        length(hom_alt_indices) == n_variants ||
            throw(DimensionMismatch("hom_alt_indices must have n_variants entries"))
        length(missing_indices) == n_variants ||
            throw(DimensionMismatch("missing_indices must have n_variants entries"))

        new(n_samples, n_variants, sample_ids, variant_ids,
            het_indices, hom_alt_indices, missing_indices)
    end
end

"""
    DosageMatrix

Matrix of allele dosages, typically from imputation or genotype likelihoods.
Values range from 0.0 (ref/ref) to 2.0 (alt/alt) with fractional values
representing uncertainty.

# Fields
- `data::Matrix{Float32}`: Dosage matrix (variants × samples), values [0, 2] or NaN
- `sample_ids::Vector{String}`: Sample identifiers
- `variant_ids::Vector{String}`: Variant identifiers
- `info_scores::Vector{Float64}`: Imputation quality scores per variant (R²/INFO)

# Example
```julia
dosage = DosageMatrix(
    dosage_data,
    sample_ids,
    variant_ids,
    info_scores = fill(0.95, n_variants)
)
```
"""
struct DosageMatrix <: AbstractGenotypes
    data::Matrix{Float32}
    sample_ids::Vector{String}
    variant_ids::Vector{String}
    info_scores::Vector{Float64}

    function DosageMatrix(data::Matrix{Float32}, sample_ids::Vector{String},
                         variant_ids::Vector{String};
                         info_scores::Vector{Float64}=Float64[])
        nvar, nsamp = size(data)

        length(sample_ids) == nsamp ||
            throw(DimensionMismatch("Sample IDs must match columns"))
        length(variant_ids) == nvar ||
            throw(DimensionMismatch("Variant IDs must match rows"))

        # Fill info_scores if not provided
        if isempty(info_scores)
            info_scores = fill(NaN, nvar)
        else
            length(info_scores) == nvar ||
                throw(DimensionMismatch("info_scores must match variants"))
        end

        # Validate dosage values
        for g in data
            (0.0 <= g <= 2.0 || isnan(g)) ||
                throw(ArgumentError("Dosage values must be in [0, 2] or NaN: $g"))
        end

        new(data, sample_ids, variant_ids, info_scores)
    end
end

# ==============================================================================
# Conversion Functions
# ==============================================================================

"""
    to_dense(sparse::SparseGenotypes) -> GenotypeMatrix

Convert sparse genotype representation to dense matrix format.
"""
function to_dense(sparse::SparseGenotypes)::GenotypeMatrix
    data = zeros(Int8, sparse.n_variants, sparse.n_samples)

    for v in 1:sparse.n_variants
        # Set heterozygous genotypes
        for i in sparse.het_indices[v]
            data[v, i] = Int8(1)
        end

        # Set homozygous alt genotypes
        for i in sparse.hom_alt_indices[v]
            data[v, i] = Int8(2)
        end

        # Set missing genotypes
        for i in sparse.missing_indices[v]
            data[v, i] = MISSING_GENOTYPE
        end
    end

    GenotypeMatrix(data, sparse.sample_ids, sparse.variant_ids, ADDITIVE)
end

"""
    to_sparse(geno::GenotypeMatrix) -> SparseGenotypes

Convert dense genotype matrix to sparse representation.
"""
function to_sparse(geno::GenotypeMatrix)::SparseGenotypes
    nvar, nsamp = size(geno.data)

    het_indices = Vector{Vector{Int}}(undef, nvar)
    hom_alt_indices = Vector{Vector{Int}}(undef, nvar)
    missing_indices = Vector{Vector{Int}}(undef, nvar)

    for v in 1:nvar
        het_indices[v] = Int[]
        hom_alt_indices[v] = Int[]
        missing_indices[v] = Int[]

        for s in 1:nsamp
            g = geno.data[v, s]
            if g == 1
                push!(het_indices[v], s)
            elseif g == 2
                push!(hom_alt_indices[v], s)
            elseif g == MISSING_GENOTYPE
                push!(missing_indices[v], s)
            end
        end
    end

    SparseGenotypes(nsamp, nvar, geno.sample_ids, geno.variant_ids,
                    het_indices, hom_alt_indices, missing_indices)
end

"""
    to_dosage(geno::GenotypeMatrix) -> DosageMatrix

Convert hard-called genotypes to dosage format.
Missing values are converted to NaN.
"""
function to_dosage(geno::GenotypeMatrix)::DosageMatrix
    data = Float32.(geno.data)
    data[geno.data .== MISSING_GENOTYPE] .= NaN32

    DosageMatrix(data, geno.sample_ids, geno.variant_ids)
end

"""
    round_dosage(dosage::DosageMatrix; threshold::Float64=0.9) -> GenotypeMatrix

Convert dosages to hard-called genotypes.
Genotypes with max probability < threshold are set to missing.
"""
function round_dosage(dosage::DosageMatrix; threshold::Float64=0.9)::GenotypeMatrix
    nvar, nsamp = size(dosage.data)
    data = zeros(Int8, nvar, nsamp)

    for v in 1:nvar
        for s in 1:nsamp
            d = dosage.data[v, s]

            if isnan(d)
                data[v, s] = MISSING_GENOTYPE
            else
                # Calculate genotype probabilities assuming HWE
                p_ref = (1 - d/2)^2 / ((1 - d/2)^2 + d*(1-d/2) + (d/2)^2 + 1e-10)
                p_het = d * (1 - d/2) / ((1 - d/2)^2 + d*(1-d/2) + (d/2)^2 + 1e-10)
                p_alt = (d/2)^2 / ((1 - d/2)^2 + d*(1-d/2) + (d/2)^2 + 1e-10)

                # Simple rounding based on dosage
                rounded = round(Int8, d)

                # Check if confident enough
                max_prob = max(p_ref, p_het, p_alt)
                if max_prob < threshold
                    data[v, s] = MISSING_GENOTYPE
                else
                    data[v, s] = rounded
                end
            end
        end
    end

    GenotypeMatrix(data, dosage.sample_ids, dosage.variant_ids)
end

# ==============================================================================
# Accessor Functions
# ==============================================================================

"""
    n_samples(geno::AbstractGenotypes) -> Int

Get the number of samples in the genotype data.
"""
n_samples(geno::GenotypeMatrix) = size(geno.data, 2)
n_samples(geno::SparseGenotypes) = geno.n_samples
n_samples(geno::DosageMatrix) = size(geno.data, 2)

"""
    n_variants(geno::AbstractGenotypes) -> Int

Get the number of variants in the genotype data.
"""
n_variants(geno::GenotypeMatrix) = size(geno.data, 1)
n_variants(geno::SparseGenotypes) = geno.n_variants
n_variants(geno::DosageMatrix) = size(geno.data, 1)

"""
    get_genotype(geno::AbstractGenotypes, variant_idx::Int, sample_idx::Int) -> Int8

Get a single genotype value.
"""
function get_genotype(geno::GenotypeMatrix, variant_idx::Int, sample_idx::Int)::Int8
    return geno.data[variant_idx, sample_idx]
end

function get_genotype(geno::SparseGenotypes, variant_idx::Int, sample_idx::Int)::Int8
    if sample_idx in geno.missing_indices[variant_idx]
        return MISSING_GENOTYPE
    elseif sample_idx in geno.het_indices[variant_idx]
        return Int8(1)
    elseif sample_idx in geno.hom_alt_indices[variant_idx]
        return Int8(2)
    else
        return Int8(0)
    end
end

function get_genotype(geno::DosageMatrix, variant_idx::Int, sample_idx::Int)::Int8
    d = geno.data[variant_idx, sample_idx]
    return isnan(d) ? MISSING_GENOTYPE : round(Int8, d)
end

"""
    get_dosage(geno::AbstractGenotypes, variant_idx::Int, sample_idx::Int) -> Float64

Get dosage value for a single genotype.
"""
function get_dosage(geno::GenotypeMatrix, variant_idx::Int, sample_idx::Int)::Float64
    g = geno.data[variant_idx, sample_idx]
    return g == MISSING_GENOTYPE ? NaN : Float64(g)
end

function get_dosage(geno::SparseGenotypes, variant_idx::Int, sample_idx::Int)::Float64
    g = get_genotype(geno, variant_idx, sample_idx)
    return g == MISSING_GENOTYPE ? NaN : Float64(g)
end

function get_dosage(geno::DosageMatrix, variant_idx::Int, sample_idx::Int)::Float64
    return Float64(geno.data[variant_idx, sample_idx])
end

"""
    get_variant_genotypes(geno::AbstractGenotypes, variant_idx::Int) -> Vector{Int8}

Get all genotypes for a specific variant.
"""
function get_variant_genotypes(geno::GenotypeMatrix, variant_idx::Int)::Vector{Int8}
    return geno.data[variant_idx, :]
end

function get_variant_genotypes(geno::SparseGenotypes, variant_idx::Int)::Vector{Int8}
    result = zeros(Int8, geno.n_samples)

    for i in geno.het_indices[variant_idx]
        result[i] = Int8(1)
    end
    for i in geno.hom_alt_indices[variant_idx]
        result[i] = Int8(2)
    end
    for i in geno.missing_indices[variant_idx]
        result[i] = MISSING_GENOTYPE
    end

    return result
end

function get_variant_genotypes(geno::DosageMatrix, variant_idx::Int)::Vector{Int8}
    d = geno.data[variant_idx, :]
    result = similar(d, Int8)
    for i in eachindex(d)
        result[i] = isnan(d[i]) ? MISSING_GENOTYPE : round(Int8, d[i])
    end
    return result
end

"""
    get_variant_dosages(geno::AbstractGenotypes, variant_idx::Int) -> Vector{Float64}

Get all dosages for a specific variant.
"""
function get_variant_dosages(geno::GenotypeMatrix, variant_idx::Int)::Vector{Float64}
    g = geno.data[variant_idx, :]
    result = Float64.(g)
    result[g .== MISSING_GENOTYPE] .= NaN
    return result
end

function get_variant_dosages(geno::SparseGenotypes, variant_idx::Int)::Vector{Float64}
    return Float64.(get_variant_genotypes(geno, variant_idx))
end

function get_variant_dosages(geno::DosageMatrix, variant_idx::Int)::Vector{Float64}
    return Float64.(geno.data[variant_idx, :])
end

"""
    get_sample_genotypes(geno::AbstractGenotypes, sample_idx::Int) -> Vector{Int8}

Get all genotypes for a specific sample.
"""
function get_sample_genotypes(geno::GenotypeMatrix, sample_idx::Int)::Vector{Int8}
    return geno.data[:, sample_idx]
end

function get_sample_genotypes(geno::SparseGenotypes, sample_idx::Int)::Vector{Int8}
    result = zeros(Int8, geno.n_variants)

    for v in 1:geno.n_variants
        if sample_idx in geno.missing_indices[v]
            result[v] = MISSING_GENOTYPE
        elseif sample_idx in geno.het_indices[v]
            result[v] = Int8(1)
        elseif sample_idx in geno.hom_alt_indices[v]
            result[v] = Int8(2)
        end
    end

    return result
end

function get_sample_genotypes(geno::DosageMatrix, sample_idx::Int)::Vector{Int8}
    d = geno.data[:, sample_idx]
    result = similar(d, Int8)
    for i in eachindex(d)
        result[i] = isnan(d[i]) ? MISSING_GENOTYPE : round(Int8, d[i])
    end
    return result
end

# ==============================================================================
# Statistics Functions
# ==============================================================================

"""
    compute_maf(geno::AbstractGenotypes, variant_idx::Int) -> Float64

Compute minor allele frequency for a specific variant.
"""
function compute_maf(geno::AbstractGenotypes, variant_idx::Int)::Float64
    dosages = get_variant_dosages(geno, variant_idx)
    valid = filter(!isnan, dosages)

    if isempty(valid)
        return NaN
    end

    af = sum(valid) / (2 * length(valid))
    return min(af, 1.0 - af)  # Return minor allele frequency
end

"""
    compute_mac(geno::AbstractGenotypes, variant_idx::Int) -> Int

Compute minor allele count for a specific variant.
"""
function compute_mac(geno::AbstractGenotypes, variant_idx::Int)::Int
    dosages = get_variant_dosages(geno, variant_idx)
    valid = filter(!isnan, dosages)

    if isempty(valid)
        return 0
    end

    ac = round(Int, sum(valid))
    total = 2 * length(valid)
    return min(ac, total - ac)  # Return minor allele count
end

"""
    compute_call_rate(geno::AbstractGenotypes, variant_idx::Int) -> Float64

Compute genotype call rate for a specific variant.
"""
function compute_call_rate(geno::GenotypeMatrix, variant_idx::Int)::Float64
    g = geno.data[variant_idx, :]
    return sum(g .!= MISSING_GENOTYPE) / length(g)
end

function compute_call_rate(geno::SparseGenotypes, variant_idx::Int)::Float64
    n_missing = length(geno.missing_indices[variant_idx])
    return (geno.n_samples - n_missing) / geno.n_samples
end

function compute_call_rate(geno::DosageMatrix, variant_idx::Int)::Float64
    d = geno.data[variant_idx, :]
    return sum(.!isnan.(d)) / length(d)
end

"""
    compute_het_rate(geno::AbstractGenotypes, variant_idx::Int) -> Float64

Compute heterozygosity rate for a specific variant.
"""
function compute_het_rate(geno::GenotypeMatrix, variant_idx::Int)::Float64
    g = geno.data[variant_idx, :]
    valid = g[g .!= MISSING_GENOTYPE]
    return isempty(valid) ? NaN : sum(valid .== 1) / length(valid)
end

function compute_het_rate(geno::SparseGenotypes, variant_idx::Int)::Float64
    n_called = geno.n_samples - length(geno.missing_indices[variant_idx])
    return n_called == 0 ? NaN : length(geno.het_indices[variant_idx]) / n_called
end

"""
    compute_carrier_count(geno::AbstractGenotypes, variant_idx::Int) -> Int

Count number of samples carrying at least one alternate allele.
"""
function compute_carrier_count(geno::GenotypeMatrix, variant_idx::Int)::Int
    g = geno.data[variant_idx, :]
    return sum((g .== 1) .| (g .== 2))
end

function compute_carrier_count(geno::SparseGenotypes, variant_idx::Int)::Int
    return length(geno.het_indices[variant_idx]) + length(geno.hom_alt_indices[variant_idx])
end

function compute_carrier_count(geno::DosageMatrix, variant_idx::Int)::Int
    d = geno.data[variant_idx, :]
    return sum(d .> 0.5)  # Count samples with dosage > 0.5
end

# ==============================================================================
# Subsetting Functions
# ==============================================================================

"""
    subset_samples(geno::AbstractGenotypes, sample_indices::Vector{Int}) -> AbstractGenotypes

Create a new genotype object with only the specified samples.
"""
function subset_samples(geno::GenotypeMatrix, sample_indices::Vector{Int})::GenotypeMatrix
    GenotypeMatrix(
        geno.data[:, sample_indices],
        geno.sample_ids[sample_indices],
        copy(geno.variant_ids),
        geno.encoding
    )
end

function subset_samples(geno::DosageMatrix, sample_indices::Vector{Int})::DosageMatrix
    DosageMatrix(
        geno.data[:, sample_indices],
        geno.sample_ids[sample_indices],
        copy(geno.variant_ids),
        info_scores=copy(geno.info_scores)
    )
end

"""
    subset_variants(geno::AbstractGenotypes, variant_indices::Vector{Int}) -> AbstractGenotypes

Create a new genotype object with only the specified variants.
"""
function subset_variants(geno::GenotypeMatrix, variant_indices::Vector{Int})::GenotypeMatrix
    GenotypeMatrix(
        geno.data[variant_indices, :],
        copy(geno.sample_ids),
        geno.variant_ids[variant_indices],
        geno.encoding
    )
end

function subset_variants(geno::DosageMatrix, variant_indices::Vector{Int})::DosageMatrix
    DosageMatrix(
        geno.data[variant_indices, :],
        copy(geno.sample_ids),
        geno.variant_ids[variant_indices],
        info_scores=geno.info_scores[variant_indices]
    )
end

# ==============================================================================
# Genotype Encoding Functions
# ==============================================================================

"""
    encode_dominant(geno::GenotypeMatrix) -> GenotypeMatrix

Convert genotypes to dominant encoding (0 = ref/ref, 1 = carrier).
"""
function encode_dominant(geno::GenotypeMatrix)::GenotypeMatrix
    data = copy(geno.data)
    data[data .== 2] .= Int8(1)
    GenotypeMatrix(data, geno.sample_ids, geno.variant_ids, DOMINANT)
end

"""
    encode_recessive(geno::GenotypeMatrix) -> GenotypeMatrix

Convert genotypes to recessive encoding (0 = ref/ref or het, 1 = alt/alt).
"""
function encode_recessive(geno::GenotypeMatrix)::GenotypeMatrix
    data = copy(geno.data)
    data[data .== 1] .= Int8(0)
    data[data .== 2] .= Int8(1)
    GenotypeMatrix(data, geno.sample_ids, geno.variant_ids, RECESSIVE)
end

# ==============================================================================
# Base Method Overloads
# ==============================================================================

Base.size(geno::GenotypeMatrix) = size(geno.data)
Base.size(geno::DosageMatrix) = size(geno.data)
Base.size(geno::SparseGenotypes) = (geno.n_variants, geno.n_samples)

Base.getindex(geno::GenotypeMatrix, i::Int, j::Int) = geno.data[i, j]
Base.getindex(geno::DosageMatrix, i::Int, j::Int) = geno.data[i, j]
Base.getindex(geno::SparseGenotypes, i::Int, j::Int) = get_genotype(geno, i, j)

function Base.show(io::IO, geno::GenotypeMatrix)
    nvar, nsamp = size(geno.data)
    print(io, "GenotypeMatrix($nvar variants × $nsamp samples)")
end

function Base.show(io::IO, geno::SparseGenotypes)
    print(io, "SparseGenotypes($(geno.n_variants) variants × $(geno.n_samples) samples)")
end

function Base.show(io::IO, geno::DosageMatrix)
    nvar, nsamp = size(geno.data)
    print(io, "DosageMatrix($nvar variants × $nsamp samples)")
end
