# ==============================================================================
# Sample Quality Control Filters
# ==============================================================================
#
# Methods for filtering samples based on quality metrics, relatedness,
# population stratification, and other criteria.
#
# Based on: Zeggini & Morris, Chapter 3 - Quality Control
# ==============================================================================

"""
    SampleQCResult

Result of sample-level quality control.

# Fields
- `sample_id::String`: Sample identifier
- `passed::Bool`: Whether sample passed QC
- `filters_failed::Vector{String}`: Names of failed filters
- `metrics::Dict{String,Float64}`: QC metrics
"""
struct SampleQCResult
    sample_id::String
    passed::Bool
    filters_failed::Vector{String}
    metrics::Dict{String, Float64}
end

"""
    SampleQCParams

Parameters for sample QC.

# Fields
- `max_missing_rate::Float64`: Maximum missing genotype rate
- `min_het_rate::Float64`: Minimum heterozygosity rate
- `max_het_rate::Float64`: Maximum heterozygosity rate
- `max_relatedness::Float64`: Maximum pairwise relatedness (for unrelated)
- `outlier_sd::Float64`: SD threshold for PC outliers
- `sex_check::Bool`: Perform sex check
"""
struct SampleQCParams
    max_missing_rate::Float64
    min_het_rate::Float64
    max_het_rate::Float64
    max_relatedness::Float64
    outlier_sd::Float64
    sex_check::Bool

    SampleQCParams(; max_missing_rate::Float64=0.05,
                    min_het_rate::Float64=0.0,
                    max_het_rate::Float64=0.5,
                    max_relatedness::Float64=0.125,
                    outlier_sd::Float64=6.0,
                    sex_check::Bool=true) =
        new(max_missing_rate, min_het_rate, max_het_rate,
            max_relatedness, outlier_sd, sex_check)
end

"""
    compute_sample_missing_rate(genotypes::Vector{Float64}) -> Float64

Compute missing genotype rate for a sample.

# Arguments
- `genotypes`: All genotype calls for the sample

# Returns
- Missing rate
"""
function compute_sample_missing_rate(genotypes::Vector{Float64})::Float64
    n = length(genotypes)
    n_missing = count(isnan, genotypes)
    return n_missing / n
end

"""
    compute_heterozygosity(genotypes::Vector{Float64}) -> Float64

Compute heterozygosity rate for a sample.

# Arguments
- `genotypes`: Genotype calls

# Returns
- Proportion of heterozygous calls
"""
function compute_heterozygosity(genotypes::Vector{Float64})::Float64
    valid = filter(!isnan, genotypes)

    if isempty(valid)
        return NaN
    end

    n_het = count(g -> g ≈ 1, valid)
    return n_het / length(valid)
end

"""
    compute_f_statistic(genotypes::Vector{Float64}, expected_het::Float64) -> Float64

Compute inbreeding coefficient (F statistic).

# Arguments
- `genotypes`: Genotype calls
- `expected_het`: Expected heterozygosity based on allele frequencies

# Returns
- F = 1 - observed_het / expected_het
"""
function compute_f_statistic(genotypes::Vector{Float64}, expected_het::Float64)::Float64
    observed_het = compute_heterozygosity(genotypes)

    if isnan(observed_het) || expected_het ≈ 0
        return NaN
    end

    return 1 - observed_het / expected_het
end

"""
    compute_ibs_matrix(G::Matrix{Float64}) -> Matrix{Float64}

Compute identity-by-state (IBS) sharing matrix.

# Arguments
- `G`: Genotype matrix (samples × variants)

# Returns
- IBS sharing matrix (samples × samples)
"""
function compute_ibs_matrix(G::Matrix{Float64})::Matrix{Float64}
    n_samples = size(G, 1)
    ibs = zeros(n_samples, n_samples)

    for i in 1:n_samples
        for j in i:n_samples
            # Count matching genotypes
            gi = G[i, :]
            gj = G[j, :]

            valid = .!isnan.(gi) .& .!isnan.(gj)
            n_valid = sum(valid)

            if n_valid > 0
                # IBS = 2 - |gi - gj| / 2, averaged
                ibs_sum = sum(2 .- abs.(gi[valid] .- gj[valid]) ./ 2)
                ibs[i, j] = ibs_sum / (2 * n_valid)
                ibs[j, i] = ibs[i, j]
            end
        end
    end

    return ibs
end

"""
    compute_kinship_matrix(G::Matrix{Float64}; method::Symbol=:gcta) -> Matrix{Float64}

Compute kinship/relatedness matrix.

# Arguments
- `G`: Genotype matrix (samples × variants)
- `method`: Method (:gcta, :king)

# Returns
- Kinship matrix

# Expected Values
- Monozygotic twins / duplicates: ~0.5
- Parent-offspring / full siblings: ~0.25
- Half-siblings / avuncular: ~0.125
- First cousins: ~0.0625
- Unrelated: ~0
"""
function compute_kinship_matrix(G::Matrix{Float64}; method::Symbol=:gcta)::Matrix{Float64}
    n_samples, n_variants = size(G)

    # Center and scale genotypes
    G_scaled = copy(G)
    scale_factor = 0.0

    for j in 1:n_variants
        col = G_scaled[:, j]
        valid_idx = .!isnan.(col)

        if sum(valid_idx) == 0
            continue
        end

        valid = col[valid_idx]
        μ = mean(valid)
        σ = std(valid)

        if σ > 0
            G_scaled[valid_idx, j] = (valid .- μ) ./ σ
        else
            G_scaled[valid_idx, j] .= 0
        end

        # Replace missing with 0 (mean)
        G_scaled[.!valid_idx, j] .= 0

        scale_factor += 1
    end

    if method == :gcta
        # GCTA-style GRM
        K = (G_scaled * G_scaled') ./ scale_factor
    else
        # KING-style robust kinship
        K = zeros(n_samples, n_samples)
        for i in 1:n_samples
            for j in i:n_samples
                gi = G_scaled[i, :]
                gj = G_scaled[j, :]

                # KING formula
                het_i = count(g -> g ≈ 0, G[i, filter(!isnan, 1:n_variants)])
                het_j = count(g -> g ≈ 0, G[j, filter(!isnan, 1:n_variants)])

                ibs0 = sum(abs.(gi .- gj) .≈ 2)
                K[i, j] = 0.5 - ibs0 / (2 * min(het_i + 1, het_j + 1))
                K[j, i] = K[i, j]
            end
        end
    end

    return K
end

"""
    identify_relatives(kinship::Matrix{Float64}, threshold::Float64=0.125) -> Vector{Tuple{Int,Int,Float64}}

Identify pairs of related individuals.

# Arguments
- `kinship`: Kinship matrix
- `threshold`: Relatedness threshold

# Returns
- Vector of (i, j, kinship_value) for related pairs
"""
function identify_relatives(kinship::Matrix{Float64}, threshold::Float64=0.125)::Vector{Tuple{Int,Int,Float64}}
    n = size(kinship, 1)
    related_pairs = Tuple{Int,Int,Float64}[]

    for i in 1:n
        for j in (i+1):n
            if kinship[i, j] > threshold
                push!(related_pairs, (i, j, kinship[i, j]))
            end
        end
    end

    return related_pairs
end

"""
    select_unrelated(kinship::Matrix{Float64}, threshold::Float64=0.125;
                      priority::Union{Vector{Float64}, Nothing}=nothing) -> Vector{Int}

Select maximally unrelated subset of samples.

# Arguments
- `kinship`: Kinship matrix
- `threshold`: Relatedness threshold
- `priority`: Optional priority scores (higher = keep preferentially)

# Returns
- Indices of unrelated samples
"""
function select_unrelated(kinship::Matrix{Float64}, threshold::Float64=0.125;
                           priority::Union{Vector{Float64}, Nothing}=nothing)::Vector{Int}
    n = size(kinship, 1)

    # Start with all samples
    included = trues(n)

    # Priority scores (default: fewer relatives = higher priority)
    if priority === nothing
        priority = [-sum(kinship[i, :] .> threshold) for i in 1:n]
    end

    # Greedy removal
    while true
        # Find related pairs among included samples
        pairs = Tuple{Int,Int,Float64}[]
        for i in 1:n
            included[i] || continue
            for j in (i+1):n
                included[j] || continue
                if kinship[i, j] > threshold
                    push!(pairs, (i, j, kinship[i, j]))
                end
            end
        end

        if isempty(pairs)
            break
        end

        # Find most related pair
        _, idx = findmax(p -> p[3], pairs)
        i, j, _ = pairs[idx]

        # Remove sample with lower priority
        if priority[i] < priority[j]
            included[i] = false
        else
            included[j] = false
        end
    end

    return findall(included)
end

"""
    pc_outlier_detection(pcs::Matrix{Float64}; n_sd::Float64=6.0) -> Vector{Bool}

Detect population structure outliers using PCA.

# Arguments
- `pcs`: Principal components (samples × n_pcs)
- `n_sd`: Number of standard deviations for outlier threshold

# Returns
- Boolean vector indicating outliers
"""
function pc_outlier_detection(pcs::Matrix{Float64}; n_sd::Float64=6.0)::Vector{Bool}
    n_samples, n_pcs = size(pcs)
    is_outlier = falses(n_samples)

    for k in 1:min(n_pcs, 10)  # Check first 10 PCs
        pc_k = pcs[:, k]
        μ = mean(pc_k)
        σ = std(pc_k)

        if σ > 0
            is_outlier .|= abs.(pc_k .- μ) .> n_sd * σ
        end
    end

    return is_outlier
end

"""
    sex_check(G_x::Matrix{Float64}, reported_sex::Vector{Int}) -> Vector{Bool}

Check consistency of reported sex with X chromosome heterozygosity.

# Arguments
- `G_x`: X chromosome genotypes
- `reported_sex`: Reported sex (1 = male, 2 = female)

# Returns
- Boolean vector indicating sex discordance
"""
function sex_check(G_x::Matrix{Float64}, reported_sex::Vector{Int})::Vector{Bool}
    n_samples = size(G_x, 1)
    discordant = falses(n_samples)

    for i in 1:n_samples
        het_rate = compute_heterozygosity(G_x[i, :])

        if isnan(het_rate)
            continue
        end

        # Males (XY) should have very low X heterozygosity
        # Females (XX) should have normal heterozygosity
        if reported_sex[i] == 1  # Male
            if het_rate > 0.2  # Too high for male
                discordant[i] = true
            end
        elseif reported_sex[i] == 2  # Female
            if het_rate < 0.05  # Too low for female
                discordant[i] = true
            end
        end
    end

    return discordant
end

"""
    filter_sample(G_row::Vector{Float64}, params::SampleQCParams;
                   expected_het::Float64=0.0,
                   sample_id::String="sample") -> SampleQCResult

Apply QC filters to a single sample.

# Arguments
- `G_row`: All genotype calls for the sample
- `params`: QC parameters
- `expected_het`: Expected heterozygosity
- `sample_id`: Sample identifier

# Returns
- `SampleQCResult`: QC result
"""
function filter_sample(G_row::Vector{Float64}, params::SampleQCParams;
                        expected_het::Float64=0.0,
                        sample_id::String="sample")::SampleQCResult
    filters_failed = String[]
    metrics = Dict{String, Float64}()

    # Missing rate
    missing_rate = compute_sample_missing_rate(G_row)
    metrics["missing_rate"] = missing_rate

    if missing_rate > params.max_missing_rate
        push!(filters_failed, "missing_rate")
    end

    # Heterozygosity
    het_rate = compute_heterozygosity(G_row)
    metrics["het_rate"] = het_rate

    if !isnan(het_rate)
        if het_rate < params.min_het_rate
            push!(filters_failed, "min_het_rate")
        end
        if het_rate > params.max_het_rate
            push!(filters_failed, "max_het_rate")
        end
    end

    # F statistic
    if expected_het > 0
        f_stat = compute_f_statistic(G_row, expected_het)
        metrics["f_statistic"] = f_stat
    end

    passed = isempty(filters_failed)

    SampleQCResult(sample_id, passed, filters_failed, metrics)
end

"""
    filter_samples(G::Matrix{Float64}, params::SampleQCParams;
                    sample_ids::Vector{String}=String[]) -> Tuple{Vector{Int}, Vector{SampleQCResult}}

Apply QC filters to all samples.

# Arguments
- `G`: Genotype matrix (samples × variants)
- `params`: QC parameters
- `sample_ids`: Sample identifiers

# Returns
- Tuple of (passing sample indices, all QC results)
"""
function filter_samples(G::Matrix{Float64}, params::SampleQCParams;
                         sample_ids::Vector{String}=String[])::Tuple{Vector{Int}, Vector{SampleQCResult}}
    n_samples, n_variants = size(G)
    results = SampleQCResult[]
    passing_idx = Int[]

    # Compute expected heterozygosity from allele frequencies
    expected_het = 0.0
    for j in 1:n_variants
        maf = compute_maf(G[:, j])
        if !isnan(maf)
            expected_het += 2 * maf * (1 - maf)
        end
    end
    expected_het /= n_variants

    for i in 1:n_samples
        sid = isempty(sample_ids) ? "sample_$i" : sample_ids[i]
        result = filter_sample(G[i, :], params,
                               expected_het=expected_het,
                               sample_id=sid)
        push!(results, result)

        if result.passed
            push!(passing_idx, i)
        end
    end

    return (passing_idx, results)
end

"""
    summarize_sample_qc(results::Vector{SampleQCResult}) -> Dict{String, Any}

Summarize sample QC results.

# Arguments
- `results`: Vector of QC results

# Returns
- Summary statistics
"""
function summarize_sample_qc(results::Vector{SampleQCResult})::Dict{String, Any}
    n_total = length(results)
    n_passed = count(r -> r.passed, results)
    n_failed = n_total - n_passed

    # Count by filter
    filter_counts = Dict{String, Int}()
    for r in results
        for f in r.filters_failed
            filter_counts[f] = get(filter_counts, f, 0) + 1
        end
    end

    # Metric summaries
    missing_rates = [r.metrics["missing_rate"] for r in results if haskey(r.metrics, "missing_rate")]
    het_rates = [r.metrics["het_rate"] for r in results if haskey(r.metrics, "het_rate") && !isnan(r.metrics["het_rate"])]

    Dict{String, Any}(
        "n_total" => n_total,
        "n_passed" => n_passed,
        "n_failed" => n_failed,
        "pass_rate" => n_passed / n_total,
        "filter_counts" => filter_counts,
        "missing_rate_mean" => isempty(missing_rates) ? NaN : mean(missing_rates),
        "missing_rate_max" => isempty(missing_rates) ? NaN : maximum(missing_rates),
        "het_rate_mean" => isempty(het_rates) ? NaN : mean(het_rates),
        "het_rate_sd" => isempty(het_rates) ? NaN : std(het_rates)
    )
end

