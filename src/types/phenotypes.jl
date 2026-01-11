# ==============================================================================
# Phenotype Data Structures
# ==============================================================================
#
# This module defines data structures for storing and manipulating phenotype
# data including continuous traits, binary outcomes, and covariates.
#
# Based on: Zeggini & Morris, Chapter 4 - Study Design Considerations
# ==============================================================================

"""
    AbstractPhenotype

Abstract supertype for all phenotype types.
"""
abstract type AbstractPhenotype end

"""
    PhenotypeType

Enumeration of phenotype distribution types.
"""
@enum PhenotypeType begin
    CONTINUOUS = 1
    BINARY = 2
    ORDINAL = 3
    SURVIVAL = 4
    COUNT = 5
end

"""
    Phenotype

General phenotype container for continuous traits.

# Fields
- `name::String`: Phenotype name/identifier
- `values::Vector{Float64}`: Phenotype values (NaN for missing)
- `sample_ids::Vector{String}`: Sample identifiers
- `phenotype_type::PhenotypeType`: Type of phenotype
- `transformed::Bool`: Whether values have been transformed
- `transformation::String`: Description of transformation applied

# Example
```julia
pheno = Phenotype(
    name = "BMI",
    values = [25.3, 28.1, NaN, 22.5, 30.2],
    sample_ids = ["S1", "S2", "S3", "S4", "S5"]
)
```
"""
struct Phenotype <: AbstractPhenotype
    name::String
    values::Vector{Float64}
    sample_ids::Vector{String}
    phenotype_type::PhenotypeType
    transformed::Bool
    transformation::String

    function Phenotype(name, values, sample_ids, phenotype_type, transformed, transformation)
        length(values) == length(sample_ids) ||
            throw(DimensionMismatch("Values and sample_ids must have same length"))
        new(name, values, sample_ids, phenotype_type, transformed, transformation)
    end
end

# Convenience constructor
function Phenotype(;
    name::String,
    values::Vector{<:Real},
    sample_ids::Vector{String},
    phenotype_type::PhenotypeType=CONTINUOUS,
    transformed::Bool=false,
    transformation::String=""
)
    Phenotype(name, Float64.(values), sample_ids, phenotype_type, transformed, transformation)
end

"""
    BinaryPhenotype

Specialized type for case-control phenotypes.

# Fields
- `name::String`: Phenotype name
- `values::Vector{Int8}`: Case (1), Control (0), Missing (-1)
- `sample_ids::Vector{String}`: Sample identifiers
- `n_cases::Int`: Number of cases
- `n_controls::Int`: Number of controls
- `case_definition::String`: Description of case definition

# Example
```julia
binary_pheno = BinaryPhenotype(
    name = "T2D",
    values = Int8[1, 0, 1, 0, -1, 1, 0],
    sample_ids = ["S1", "S2", "S3", "S4", "S5", "S6", "S7"],
    case_definition = "Fasting glucose >= 126 mg/dL"
)
```
"""
struct BinaryPhenotype <: AbstractPhenotype
    name::String
    values::Vector{Int8}
    sample_ids::Vector{String}
    n_cases::Int
    n_controls::Int
    case_definition::String

    function BinaryPhenotype(name, values, sample_ids, case_definition="")
        length(values) == length(sample_ids) ||
            throw(DimensionMismatch("Values and sample_ids must have same length"))

        # Validate binary values
        all(v -> v in (-1, 0, 1), values) ||
            throw(ArgumentError("BinaryPhenotype values must be -1, 0, or 1"))

        n_cases = sum(values .== 1)
        n_controls = sum(values .== 0)

        new(name, values, sample_ids, n_cases, n_controls, case_definition)
    end
end

# Constructor from Bool vector
function BinaryPhenotype(;
    name::String,
    values::Vector{Bool},
    sample_ids::Vector{String},
    case_definition::String=""
)
    int_values = Int8.(values)
    BinaryPhenotype(name, int_values, sample_ids, case_definition)
end

"""
    ContinuousPhenotype

Alias for Phenotype with continuous type for API clarity.
"""
const ContinuousPhenotype = Phenotype

"""
    SurvivalPhenotype

Phenotype for time-to-event (survival) analysis.

# Fields
- `name::String`: Phenotype name
- `time::Vector{Float64}`: Follow-up time
- `event::Vector{Bool}`: Event indicator (true = event occurred)
- `sample_ids::Vector{String}`: Sample identifiers
- `time_unit::String`: Unit of time measurement

# Example
```julia
surv_pheno = SurvivalPhenotype(
    name = "time_to_CHD",
    time = [5.2, 3.1, 8.0, 4.5],
    event = [true, false, true, false],
    sample_ids = ["S1", "S2", "S3", "S4"],
    time_unit = "years"
)
```
"""
struct SurvivalPhenotype <: AbstractPhenotype
    name::String
    time::Vector{Float64}
    event::Vector{Bool}
    sample_ids::Vector{String}
    time_unit::String

    function SurvivalPhenotype(name, time, event, sample_ids, time_unit="years")
        length(time) == length(event) == length(sample_ids) ||
            throw(DimensionMismatch("All vectors must have same length"))
        all(t -> t >= 0 || isnan(t), time) ||
            throw(ArgumentError("Time values must be non-negative"))
        new(name, time, event, sample_ids, time_unit)
    end
end

"""
    Covariates

Container for covariate data used in regression models.

# Fields
- `names::Vector{String}`: Covariate names
- `data::Matrix{Float64}`: Covariate matrix (samples × covariates)
- `sample_ids::Vector{String}`: Sample identifiers
- `categorical::Vector{Bool}`: Indicator for categorical variables
- `reference_levels::Dict{String,Any}`: Reference levels for categorical variables

# Example
```julia
covariates = Covariates(
    names = ["age", "sex", "PC1", "PC2"],
    data = cov_matrix,
    sample_ids = sample_ids,
    categorical = [false, true, false, false],
    reference_levels = Dict("sex" => "female")
)
```
"""
struct Covariates
    names::Vector{String}
    data::Matrix{Float64}
    sample_ids::Vector{String}
    categorical::Vector{Bool}
    reference_levels::Dict{String,Any}

    function Covariates(names, data, sample_ids, categorical=nothing, reference_levels=nothing)
        nsamp, ncov = size(data)

        length(sample_ids) == nsamp ||
            throw(DimensionMismatch("Sample IDs must match rows of data"))
        length(names) == ncov ||
            throw(DimensionMismatch("Names must match columns of data"))

        cat = categorical === nothing ? fill(false, ncov) : categorical
        refs = reference_levels === nothing ? Dict{String,Any}() : reference_levels

        length(cat) == ncov ||
            throw(DimensionMismatch("Categorical indicator must match columns"))

        new(names, data, sample_ids, cat, refs)
    end
end

# Convenience constructor
function Covariates(;
    names::Vector{String},
    data::Matrix{<:Real},
    sample_ids::Vector{String},
    categorical::Union{Vector{Bool}, Nothing}=nothing,
    reference_levels::Union{Dict, Nothing}=nothing
)
    Covariates(names, Float64.(data), sample_ids, categorical, reference_levels)
end

"""
    PhenotypeData

Complete phenotype dataset combining outcome, covariates, and metadata.

# Fields
- `outcome::AbstractPhenotype`: Primary outcome variable
- `covariates::Union{Covariates, Nothing}`: Covariate data
- `sample_ids::Vector{String}`: Sample identifiers
- `metadata::Dict{String,Any}`: Additional metadata
"""
struct PhenotypeData
    outcome::AbstractPhenotype
    covariates::Union{Covariates, Nothing}
    sample_ids::Vector{String}
    metadata::Dict{String,Any}

    function PhenotypeData(outcome, covariates, metadata=Dict{String,Any}())
        sample_ids = get_sample_ids(outcome)

        # Verify covariate sample alignment if covariates provided
        if covariates !== nothing
            sample_ids == covariates.sample_ids ||
                throw(ArgumentError("Sample IDs must match between outcome and covariates"))
        end

        new(outcome, covariates, sample_ids, metadata)
    end
end

# ==============================================================================
# Accessor Functions
# ==============================================================================

"""
    get_sample_ids(pheno::AbstractPhenotype) -> Vector{String}

Get sample identifiers for phenotype data.
"""
get_sample_ids(p::Phenotype) = p.sample_ids
get_sample_ids(p::BinaryPhenotype) = p.sample_ids
get_sample_ids(p::SurvivalPhenotype) = p.sample_ids

"""
    get_values(pheno::AbstractPhenotype) -> Vector{Float64}

Get phenotype values as floating point vector.
"""
get_values(p::Phenotype) = p.values
get_values(p::BinaryPhenotype) = Float64.(p.values)
get_values(p::SurvivalPhenotype) = p.time

"""
    n_samples(pheno::AbstractPhenotype) -> Int

Get number of samples with phenotype data.
"""
n_samples(p::Phenotype) = length(p.values)
n_samples(p::BinaryPhenotype) = length(p.values)
n_samples(p::SurvivalPhenotype) = length(p.time)
n_samples(c::Covariates) = size(c.data, 1)
n_samples(pd::PhenotypeData) = length(pd.sample_ids)

"""
    n_complete(pheno::AbstractPhenotype) -> Int

Get number of samples with non-missing phenotype data.
"""
n_complete(p::Phenotype) = sum(.!isnan.(p.values))
n_complete(p::BinaryPhenotype) = sum(p.values .!= -1)
n_complete(p::SurvivalPhenotype) = sum(.!isnan.(p.time))

"""
    get_complete_indices(pheno::AbstractPhenotype) -> Vector{Int}

Get indices of samples with non-missing phenotype values.
"""
get_complete_indices(p::Phenotype) = findall(.!isnan.(p.values))
get_complete_indices(p::BinaryPhenotype) = findall(p.values .!= -1)
get_complete_indices(p::SurvivalPhenotype) = findall(.!isnan.(p.time))

"""
    is_binary(pheno::AbstractPhenotype) -> Bool

Check if phenotype is binary (case-control).
"""
is_binary(p::Phenotype) = p.phenotype_type == BINARY
is_binary(::BinaryPhenotype) = true
is_binary(::SurvivalPhenotype) = false

"""
    prevalence(pheno::BinaryPhenotype) -> Float64

Calculate case prevalence in binary phenotype.
"""
function prevalence(p::BinaryPhenotype)::Float64
    valid = p.values[p.values .!= -1]
    isempty(valid) ? NaN : sum(valid .== 1) / length(valid)
end

# ==============================================================================
# Transformation Functions
# ==============================================================================

"""
    inverse_normal_transform(pheno::Phenotype) -> Phenotype

Apply inverse normal (rank-based) transformation to phenotype values.
This transformation is commonly used to normalize phenotypes for association testing.

# Implementation
Ranks are converted to quantiles of the standard normal distribution:
`qnorm((rank - offset) / (n + 1 - 2*offset))`

where offset is typically 0.5 (Blom's method) or 0.375 (Bliss method).
"""
function inverse_normal_transform(pheno::Phenotype; offset::Float64=0.5)::Phenotype
    values = copy(pheno.values)
    valid_idx = findall(.!isnan.(values))
    valid_values = values[valid_idx]

    n = length(valid_values)
    if n == 0
        return pheno
    end

    # Compute ranks with average for ties
    ranks = zeros(n)
    sorted_indices = sortperm(valid_values)

    i = 1
    while i <= n
        # Find ties
        j = i
        while j <= n && valid_values[sorted_indices[j]] == valid_values[sorted_indices[i]]
            j += 1
        end

        # Assign average rank
        avg_rank = (i + j - 1) / 2
        for k in i:(j-1)
            ranks[sorted_indices[k]] = avg_rank
        end

        i = j
    end

    # Transform to normal quantiles
    for (idx, rank) in zip(valid_idx, ranks)
        p = (rank - offset) / (n + 1 - 2 * offset)
        values[idx] = quantile(Normal(), p)
    end

    Phenotype(
        pheno.name,
        values,
        pheno.sample_ids,
        CONTINUOUS,
        true,
        "inverse_normal(offset=$offset)"
    )
end

"""
    log_transform(pheno::Phenotype; base::Real=ℯ) -> Phenotype

Apply log transformation to phenotype values.
"""
function log_transform(pheno::Phenotype; base::Real=ℯ)::Phenotype
    values = copy(pheno.values)
    valid_idx = findall(.!isnan.(values) .& (values .> 0))

    for i in valid_idx
        values[i] = log(base, values[i])
    end

    # Set non-positive values to NaN
    values[.!isnan.(pheno.values) .& (pheno.values .<= 0)] .= NaN

    transform_name = base == ℯ ? "ln" : "log$base"

    Phenotype(
        pheno.name,
        values,
        pheno.sample_ids,
        CONTINUOUS,
        true,
        transform_name
    )
end

"""
    standardize(pheno::Phenotype) -> Phenotype

Standardize phenotype to mean=0, sd=1.
"""
function standardize(pheno::Phenotype)::Phenotype
    values = copy(pheno.values)
    valid_idx = findall(.!isnan.(values))
    valid_values = values[valid_idx]

    if length(valid_values) < 2
        return pheno
    end

    μ = mean(valid_values)
    σ = std(valid_values)

    if σ ≈ 0
        @warn "Phenotype has zero variance, cannot standardize"
        return pheno
    end

    for i in valid_idx
        values[i] = (values[i] - μ) / σ
    end

    Phenotype(
        pheno.name,
        values,
        pheno.sample_ids,
        CONTINUOUS,
        true,
        "standardize(mean=$μ, sd=$σ)"
    )
end

"""
    winsorize(pheno::Phenotype; quantile_low::Float64=0.01, quantile_high::Float64=0.99) -> Phenotype

Winsorize phenotype values by capping outliers at specified quantiles.
"""
function winsorize(pheno::Phenotype;
                   quantile_low::Float64=0.01,
                   quantile_high::Float64=0.99)::Phenotype
    values = copy(pheno.values)
    valid_idx = findall(.!isnan.(values))
    valid_values = values[valid_idx]

    if length(valid_values) < 2
        return pheno
    end

    low_cutoff = quantile(valid_values, quantile_low)
    high_cutoff = quantile(valid_values, quantile_high)

    for i in valid_idx
        if values[i] < low_cutoff
            values[i] = low_cutoff
        elseif values[i] > high_cutoff
            values[i] = high_cutoff
        end
    end

    Phenotype(
        pheno.name,
        values,
        pheno.sample_ids,
        pheno.phenotype_type,
        true,
        "winsorize($quantile_low, $quantile_high)"
    )
end

"""
    adjust_for_covariates(pheno::Phenotype, covariates::Covariates) -> Phenotype

Adjust phenotype for covariates by taking residuals from linear regression.
"""
function adjust_for_covariates(pheno::Phenotype, covariates::Covariates)::Phenotype
    # Find complete cases
    valid_pheno = .!isnan.(pheno.values)
    valid_cov = vec(all(.!isnan.(covariates.data), dims=2))
    valid = valid_pheno .& valid_cov

    y = pheno.values[valid]
    X = hcat(ones(sum(valid)), covariates.data[valid, :])

    # Solve least squares
    β = X \ y
    residuals = y - X * β

    # Create output with residuals
    values = fill(NaN, length(pheno.values))
    values[valid] = residuals

    Phenotype(
        pheno.name,
        values,
        pheno.sample_ids,
        CONTINUOUS,
        true,
        "adjusted_for($(join(covariates.names, ",")))"
    )
end

# ==============================================================================
# Subsetting Functions
# ==============================================================================

"""
    subset_samples(pheno::AbstractPhenotype, indices::Vector{Int}) -> AbstractPhenotype

Create a new phenotype with only the specified samples.
"""
function subset_samples(p::Phenotype, indices::Vector{Int})::Phenotype
    Phenotype(
        p.name,
        p.values[indices],
        p.sample_ids[indices],
        p.phenotype_type,
        p.transformed,
        p.transformation
    )
end

function subset_samples(p::BinaryPhenotype, indices::Vector{Int})::BinaryPhenotype
    BinaryPhenotype(p.name, p.values[indices], p.sample_ids[indices], p.case_definition)
end

function subset_samples(p::SurvivalPhenotype, indices::Vector{Int})::SurvivalPhenotype
    SurvivalPhenotype(p.name, p.time[indices], p.event[indices], p.sample_ids[indices], p.time_unit)
end

function subset_samples(c::Covariates, indices::Vector{Int})::Covariates
    Covariates(c.names, c.data[indices, :], c.sample_ids[indices], c.categorical, c.reference_levels)
end

"""
    align_samples(pheno::AbstractPhenotype, sample_ids::Vector{String}) -> AbstractPhenotype

Reorder phenotype to match the given sample order.
Missing samples are filled with missing values.
"""
function align_samples(p::Phenotype, target_ids::Vector{String})::Phenotype
    id_to_idx = Dict(id => i for (i, id) in enumerate(p.sample_ids))

    new_values = fill(NaN, length(target_ids))
    for (i, id) in enumerate(target_ids)
        if haskey(id_to_idx, id)
            new_values[i] = p.values[id_to_idx[id]]
        end
    end

    Phenotype(
        p.name,
        new_values,
        target_ids,
        p.phenotype_type,
        p.transformed,
        p.transformation
    )
end

function align_samples(p::BinaryPhenotype, target_ids::Vector{String})::BinaryPhenotype
    id_to_idx = Dict(id => i for (i, id) in enumerate(p.sample_ids))

    new_values = fill(Int8(-1), length(target_ids))
    for (i, id) in enumerate(target_ids)
        if haskey(id_to_idx, id)
            new_values[i] = p.values[id_to_idx[id]]
        end
    end

    BinaryPhenotype(p.name, new_values, target_ids, p.case_definition)
end

# ==============================================================================
# Summary Statistics
# ==============================================================================

"""
    summarize(pheno::AbstractPhenotype) -> Dict{String,Any}

Compute summary statistics for phenotype data.
"""
function summarize(p::Phenotype)::Dict{String,Any}
    valid = filter(!isnan, p.values)

    Dict{String,Any}(
        "name" => p.name,
        "type" => string(p.phenotype_type),
        "n_total" => length(p.values),
        "n_complete" => length(valid),
        "n_missing" => length(p.values) - length(valid),
        "mean" => isempty(valid) ? NaN : mean(valid),
        "std" => isempty(valid) ? NaN : std(valid),
        "min" => isempty(valid) ? NaN : minimum(valid),
        "max" => isempty(valid) ? NaN : maximum(valid),
        "median" => isempty(valid) ? NaN : median(valid),
        "q25" => isempty(valid) ? NaN : quantile(valid, 0.25),
        "q75" => isempty(valid) ? NaN : quantile(valid, 0.75),
        "transformed" => p.transformed,
        "transformation" => p.transformation
    )
end

function summarize(p::BinaryPhenotype)::Dict{String,Any}
    Dict{String,Any}(
        "name" => p.name,
        "type" => "BINARY",
        "n_total" => length(p.values),
        "n_cases" => p.n_cases,
        "n_controls" => p.n_controls,
        "n_missing" => sum(p.values .== -1),
        "prevalence" => prevalence(p),
        "case_definition" => p.case_definition
    )
end

function summarize(p::SurvivalPhenotype)::Dict{String,Any}
    valid_time = filter(!isnan, p.time)
    n_events = sum(p.event .& .!isnan.(p.time))

    Dict{String,Any}(
        "name" => p.name,
        "type" => "SURVIVAL",
        "n_total" => length(p.time),
        "n_complete" => length(valid_time),
        "n_events" => n_events,
        "n_censored" => length(valid_time) - n_events,
        "event_rate" => isempty(valid_time) ? NaN : n_events / length(valid_time),
        "mean_time" => isempty(valid_time) ? NaN : mean(valid_time),
        "median_time" => isempty(valid_time) ? NaN : median(valid_time),
        "time_unit" => p.time_unit
    )
end

# ==============================================================================
# Base Method Overloads
# ==============================================================================

Base.length(p::Phenotype) = length(p.values)
Base.length(p::BinaryPhenotype) = length(p.values)
Base.length(p::SurvivalPhenotype) = length(p.time)
Base.length(c::Covariates) = size(c.data, 1)

function Base.show(io::IO, p::Phenotype)
    n = length(p.values)
    nc = n_complete(p)
    print(io, "Phenotype($(p.name), n=$n, complete=$nc)")
end

function Base.show(io::IO, p::BinaryPhenotype)
    print(io, "BinaryPhenotype($(p.name), cases=$(p.n_cases), controls=$(p.n_controls))")
end

function Base.show(io::IO, p::SurvivalPhenotype)
    n = length(p.time)
    ne = sum(p.event)
    print(io, "SurvivalPhenotype($(p.name), n=$n, events=$ne)")
end

function Base.show(io::IO, c::Covariates)
    nsamp, ncov = size(c.data)
    print(io, "Covariates($ncov variables × $nsamp samples)")
end

function Base.show(io::IO, pd::PhenotypeData)
    n = length(pd.sample_ids)
    has_cov = pd.covariates !== nothing
    print(io, "PhenotypeData(n=$n, covariates=$has_cov)")
end
