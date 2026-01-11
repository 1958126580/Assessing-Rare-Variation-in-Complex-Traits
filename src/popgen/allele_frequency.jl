# ==============================================================================
# Allele Frequency Estimation
# ==============================================================================
#
# Methods for estimating allele frequencies and related population genetics
# statistics for rare variant analysis.
#
# Based on: Population genetics theory and Zeggini & Morris
# ==============================================================================

"""
    AlleleFrequencyResult

Result of allele frequency estimation.

# Fields
- `variant_id::String`: Variant identifier
- `ref_count::Int`: Reference allele count
- `alt_count::Int`: Alternate allele count
- `maf::Float64`: Minor allele frequency
- `mac::Int`: Minor allele count
- `n_called::Int`: Number of called genotypes
- `call_rate::Float64`: Genotype call rate
"""
struct AlleleFrequencyResult
    variant_id::String
    ref_count::Int
    alt_count::Int
    maf::Float64
    mac::Int
    n_called::Int
    call_rate::Float64
end

"""
    estimate_allele_frequency(genotypes::Vector{Float64}) -> AlleleFrequencyResult

Estimate allele frequency from genotype data.

# Arguments
- `genotypes`: Vector of genotypes (0, 1, 2, or NaN)

# Returns
- `AlleleFrequencyResult`: Frequency estimates
"""
function estimate_allele_frequency(genotypes::Vector{Float64})::AlleleFrequencyResult
    n = length(genotypes)
    valid = filter(!isnan, genotypes)
    n_called = length(valid)

    if n_called == 0
        return AlleleFrequencyResult("variant", 0, 0, NaN, 0, 0, 0.0)
    end

    alt_count = round(Int, sum(valid))
    ref_count = 2 * n_called - alt_count

    af = alt_count / (2 * n_called)
    maf = min(af, 1 - af)
    mac = min(alt_count, ref_count)

    call_rate = n_called / n

    AlleleFrequencyResult("variant", ref_count, alt_count, maf, mac, n_called, call_rate)
end

"""
    estimate_frequencies(G::Matrix{Float64}; variant_ids::Vector{String}=String[]) -> Vector{AlleleFrequencyResult}

Estimate allele frequencies for all variants.

# Arguments
- `G`: Genotype matrix (samples × variants)
- `variant_ids`: Optional variant identifiers

# Returns
- Vector of frequency results
"""
function estimate_frequencies(G::Matrix{Float64};
                               variant_ids::Vector{String}=String[])::Vector{AlleleFrequencyResult}
    n_samples, n_variants = size(G)
    results = AlleleFrequencyResult[]

    for j in 1:n_variants
        result = estimate_allele_frequency(G[:, j])
        vid = isempty(variant_ids) ? "var_$j" : variant_ids[j]

        push!(results, AlleleFrequencyResult(
            vid, result.ref_count, result.alt_count,
            result.maf, result.mac, result.n_called, result.call_rate
        ))
    end

    return results
end

"""
    frequency_spectrum(mafs::Vector{Float64}; n_bins::Int=20) -> Dict{String, Any}

Compute the site frequency spectrum.

# Arguments
- `mafs`: Minor allele frequencies
- `n_bins`: Number of frequency bins

# Returns
- Dictionary with spectrum data
"""
function frequency_spectrum(mafs::Vector{Float64}; n_bins::Int=20)::Dict{String, Any}
    valid_mafs = filter(m -> !isnan(m) && m > 0, mafs)

    if isempty(valid_mafs)
        return Dict{String, Any}("n_variants" => 0)
    end

    # Bin edges
    edges = range(0, 0.5, length=n_bins+1)
    counts = zeros(Int, n_bins)

    for maf in valid_mafs
        bin = min(n_bins, ceil(Int, maf / 0.5 * n_bins))
        if bin >= 1
            counts[bin] += 1
        end
    end

    # Compute summary statistics
    n_singletons = count(m -> m < 0.001, valid_mafs)
    n_rare = count(m -> m < 0.01, valid_mafs)
    n_low_freq = count(m -> 0.01 <= m < 0.05, valid_mafs)
    n_common = count(m -> m >= 0.05, valid_mafs)

    Dict{String, Any}(
        "n_variants" => length(valid_mafs),
        "bin_edges" => collect(edges),
        "bin_counts" => counts,
        "n_singletons" => n_singletons,
        "n_rare" => n_rare,
        "n_low_frequency" => n_low_freq,
        "n_common" => n_common,
        "mean_maf" => mean(valid_mafs),
        "median_maf" => median(valid_mafs)
    )
end

"""
    compare_frequencies(maf1::Vector{Float64}, maf2::Vector{Float64};
                         paired::Bool=true) -> Dict{String, Any}

Compare allele frequencies between two groups.

# Arguments
- `maf1`: MAFs in group 1
- `maf2`: MAFs in group 2
- `paired`: Whether comparisons are paired (same variants)

# Returns
- Comparison statistics
"""
function compare_frequencies(maf1::Vector{Float64}, maf2::Vector{Float64};
                              paired::Bool=true)::Dict{String, Any}
    if paired && length(maf1) != length(maf2)
        error("For paired comparison, vectors must be same length")
    end

    if paired
        # Paired comparison
        valid_idx = .!isnan.(maf1) .& .!isnan.(maf2)
        m1 = maf1[valid_idx]
        m2 = maf2[valid_idx]

        if isempty(m1)
            return Dict{String, Any}("error" => "No valid pairs")
        end

        diff = m1 .- m2

        # Wilcoxon signed-rank test (approximation)
        abs_diff = abs.(diff)
        ranks = sortperm(sortperm(abs_diff))
        signed_ranks = sign.(diff) .* ranks

        W = sum(signed_ranks[signed_ranks .> 0])
        n = length(diff)
        mean_W = n * (n + 1) / 4
        var_W = n * (n + 1) * (2 * n + 1) / 24

        z = (W - mean_W) / sqrt(var_W)
        pvalue = 2 * (1 - cdf(Normal(), abs(z)))

        return Dict{String, Any}(
            "n_pairs" => n,
            "mean_diff" => mean(diff),
            "median_diff" => median(diff),
            "wilcoxon_statistic" => W,
            "z_score" => z,
            "pvalue" => pvalue,
            "correlation" => cor(m1, m2)
        )
    else
        # Unpaired comparison
        valid1 = filter(!isnan, maf1)
        valid2 = filter(!isnan, maf2)

        if isempty(valid1) || isempty(valid2)
            return Dict{String, Any}("error" => "No valid data")
        end

        # Mann-Whitney U test (approximation)
        n1, n2 = length(valid1), length(valid2)

        return Dict{String, Any}(
            "n1" => n1,
            "n2" => n2,
            "mean1" => mean(valid1),
            "mean2" => mean(valid2),
            "median1" => median(valid1),
            "median2" => median(valid2)
        )
    end
end

"""
    pool_frequencies(freqs_list::Vector{Vector{Float64}},
                      sample_sizes::Vector{Int}) -> Vector{Float64}

Pool allele frequencies across cohorts.

# Arguments
- `freqs_list`: Vector of frequency vectors (one per cohort)
- `sample_sizes`: Sample size per cohort

# Returns
- Pooled frequencies
"""
function pool_frequencies(freqs_list::Vector{Vector{Float64}},
                           sample_sizes::Vector{Int})::Vector{Float64}
    if isempty(freqs_list)
        return Float64[]
    end

    n_variants = length(freqs_list[1])
    n_cohorts = length(freqs_list)

    if n_cohorts != length(sample_sizes)
        error("Number of cohorts must match number of sample sizes")
    end

    pooled = zeros(n_variants)
    weights = zeros(n_variants)

    for (c, freqs) in enumerate(freqs_list)
        if length(freqs) != n_variants
            continue
        end

        for j in 1:n_variants
            if !isnan(freqs[j])
                pooled[j] += freqs[j] * sample_sizes[c]
                weights[j] += sample_sizes[c]
            end
        end
    end

    for j in 1:n_variants
        if weights[j] > 0
            pooled[j] /= weights[j]
        else
            pooled[j] = NaN
        end
    end

    return pooled
end

"""
    effective_sample_size(mafs::Vector{Float64}, n_samples::Int) -> Float64

Compute effective sample size for rare variant analysis.

# Arguments
- `mafs`: Minor allele frequencies
- `n_samples`: Actual sample size

# Returns
- Effective sample size
"""
function effective_sample_size(mafs::Vector{Float64}, n_samples::Int)::Float64
    valid_mafs = filter(m -> !isnan(m) && m > 0, mafs)

    if isempty(valid_mafs)
        return 0.0
    end

    # Effective sample size based on cumulative MAC
    cumulative_mac = sum(2 * n_samples * mafs for maf in valid_mafs)

    # Scale by number of variants
    n_eff = cumulative_mac / length(valid_mafs)

    return n_eff
end

"""
    singleton_rate(G::Matrix{Float64}) -> Float64

Compute singleton rate (proportion of singletons among rare variants).

# Arguments
- `G`: Genotype matrix

# Returns
- Singleton rate
"""
function singleton_rate(G::Matrix{Float64})::Float64
    n_samples, n_variants = size(G)

    n_singletons = 0
    n_rare = 0

    for j in 1:n_variants
        result = estimate_allele_frequency(G[:, j])

        if result.mac == 1
            n_singletons += 1
        end

        if result.maf < 0.01
            n_rare += 1
        end
    end

    if n_rare == 0
        return NaN
    end

    return n_singletons / n_rare
end

"""
    theta_watterson(n_samples::Int, n_segregating::Int) -> Float64

Estimate Watterson's theta (population mutation rate).

# Arguments
- `n_samples`: Number of chromosomes sampled
- `n_segregating`: Number of segregating sites

# Returns
- θ_W estimate
"""
function theta_watterson(n_samples::Int, n_segregating::Int)::Float64
    if n_samples <= 1
        return NaN
    end

    # Harmonic number
    a_n = sum(1.0 / i for i in 1:(n_samples-1))

    return n_segregating / a_n
end

"""
    theta_pi(mafs::Vector{Float64}, n_samples::Int) -> Float64

Estimate nucleotide diversity (π).

# Arguments
- `mafs`: Minor allele frequencies
- `n_samples`: Number of individuals

# Returns
- π estimate
"""
function theta_pi(mafs::Vector{Float64}, n_samples::Int)::Float64
    valid_mafs = filter(!isnan, mafs)

    if isempty(valid_mafs) || n_samples <= 1
        return NaN
    end

    n = 2 * n_samples  # Number of chromosomes

    # π = Σ 2p(1-p) × n/(n-1)
    correction = n / (n - 1)
    pi = sum(2 * p * (1 - p) for p in valid_mafs) * correction

    return pi
end

"""
    tajimas_d(mafs::Vector{Float64}, n_samples::Int) -> Float64

Compute Tajima's D statistic.

# Arguments
- `mafs`: Minor allele frequencies
- `n_samples`: Number of individuals

# Returns
- Tajima's D

# Notes
D < 0 suggests population expansion or purifying selection
D > 0 suggests population contraction or balancing selection
"""
function tajimas_d(mafs::Vector{Float64}, n_samples::Int)::Float64
    valid_mafs = filter(!isnan, mafs)
    S = length(valid_mafs)

    if S == 0 || n_samples <= 1
        return NaN
    end

    n = n_samples

    # Calculate π and θ_W
    pi = theta_pi(valid_mafs, n_samples)
    theta_w = theta_watterson(2 * n_samples, S)

    if isnan(pi) || isnan(theta_w)
        return NaN
    end

    # Calculate variance coefficients
    a1 = sum(1.0 / i for i in 1:(n-1))
    a2 = sum(1.0 / i^2 for i in 1:(n-1))

    b1 = (n + 1) / (3 * (n - 1))
    b2 = 2 * (n^2 + n + 3) / (9 * n * (n - 1))

    c1 = b1 - 1 / a1
    c2 = b2 - (n + 2) / (a1 * n) + a2 / a1^2

    e1 = c1 / a1
    e2 = c2 / (a1^2 + a2)

    # Tajima's D
    d = pi - theta_w
    var_d = e1 * S + e2 * S * (S - 1)

    if var_d <= 0
        return NaN
    end

    D = d / sqrt(var_d)

    return D
end

