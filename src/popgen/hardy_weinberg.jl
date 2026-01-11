# ==============================================================================
# Hardy-Weinberg Equilibrium Testing
# ==============================================================================
#
# Methods for testing Hardy-Weinberg equilibrium in genetic data.
#
# Based on: Zeggini & Morris, Chapter 3 - Quality Control
# ==============================================================================

"""
    HWEResult

Result of Hardy-Weinberg equilibrium test.

# Fields
- `chisq::Float64`: Chi-squared statistic
- `pvalue::Float64`: P-value
- `exact_pvalue::Float64`: Exact test p-value
- `obs_hom_ref::Int`: Observed homozygous reference count
- `obs_het::Int`: Observed heterozygous count
- `obs_hom_alt::Int`: Observed homozygous alternate count
- `exp_hom_ref::Float64`: Expected homozygous reference count
- `exp_het::Float64`: Expected heterozygous count
- `exp_hom_alt::Float64`: Expected homozygous alternate count
- `f_statistic::Float64`: Inbreeding coefficient
"""
struct HWEResult
    chisq::Float64
    pvalue::Float64
    exact_pvalue::Float64
    obs_hom_ref::Int
    obs_het::Int
    obs_hom_alt::Int
    exp_hom_ref::Float64
    exp_het::Float64
    exp_hom_alt::Float64
    f_statistic::Float64
end

"""
    hardy_weinberg_test(genotypes::Vector{Float64}) -> HWEResult

Test for Hardy-Weinberg equilibrium using chi-squared and exact tests.

# Arguments
- `genotypes`: Genotype calls (0, 1, 2)

# Returns
- HWEResult with test statistics

# Method
Chi-squared test compares observed vs expected genotype counts under HWE.
Exact test computes probability of observed heterozygote count or more extreme.
"""
function hardy_weinberg_test(genotypes::Vector{Float64})::HWEResult
    # Filter valid genotypes
    valid = filter(!isnan, genotypes)
    n = length(valid)

    if n == 0
        return HWEResult(NaN, NaN, NaN, 0, 0, 0, NaN, NaN, NaN, NaN)
    end

    # Count genotypes
    n_hom_ref = count(g -> g ≈ 0, valid)
    n_het = count(g -> g ≈ 1, valid)
    n_hom_alt = count(g -> g ≈ 2, valid)

    # Check counts sum to n
    @assert n_hom_ref + n_het + n_hom_alt == n

    # Allele frequencies
    p = (2 * n_hom_ref + n_het) / (2 * n)  # Reference allele frequency
    q = 1 - p  # Alternate allele frequency

    # Expected counts under HWE
    exp_hom_ref = n * p^2
    exp_het = n * 2 * p * q
    exp_hom_alt = n * q^2

    # Chi-squared statistic
    if exp_hom_ref > 0 && exp_het > 0 && exp_hom_alt > 0
        chisq = (n_hom_ref - exp_hom_ref)^2 / exp_hom_ref +
                (n_het - exp_het)^2 / exp_het +
                (n_hom_alt - exp_hom_alt)^2 / exp_hom_alt
        pvalue = 1.0 - cdf(Chisq(1), chisq)
    else
        chisq = NaN
        pvalue = NaN
    end

    # Exact test
    exact_p = hwe_exact_test(n_hom_ref, n_het, n_hom_alt)

    # Inbreeding coefficient F
    obs_het_freq = n_het / n
    exp_het_freq = 2 * p * q
    if exp_het_freq > 0
        f_stat = 1 - obs_het_freq / exp_het_freq
    else
        f_stat = NaN
    end

    return HWEResult(
        chisq, pvalue, exact_p,
        n_hom_ref, n_het, n_hom_alt,
        exp_hom_ref, exp_het, exp_hom_alt,
        f_stat
    )
end

"""
    hwe_exact_test(n_hom_ref::Int, n_het::Int, n_hom_alt::Int) -> Float64

Exact test for Hardy-Weinberg equilibrium.

# Arguments
- `n_hom_ref`: Number of homozygous reference
- `n_het`: Number of heterozygotes
- `n_hom_alt`: Number of homozygous alternate

# Returns
- Exact p-value (two-sided)

# Method
Computes probability of observing the given heterozygote count or more extreme
given the allele counts, using exact enumeration.
"""
function hwe_exact_test(n_hom_ref::Int, n_het::Int, n_hom_alt::Int)::Float64
    n = n_hom_ref + n_het + n_hom_alt
    n_ref = 2 * n_hom_ref + n_het
    n_alt = 2 * n_hom_alt + n_het

    # Handle edge cases
    if n == 0 || n_ref == 0 || n_alt == 0
        return 1.0
    end

    # Compute probability for each possible heterozygote count
    # Het count must have same parity as min(n_ref, n_alt)
    min_allele = min(n_ref, n_alt)
    max_het = min_allele

    # Start parity
    if min_allele % 2 == 0
        het_start = 0
    else
        het_start = 1
    end

    # Compute probabilities using recurrence
    probs = Float64[]
    het_counts = Int[]

    for n_h in het_start:2:max_het
        # Given n_het = n_h, compute n_hom_ref and n_hom_alt
        n_aa = (n_ref - n_h) ÷ 2
        n_bb = (n_alt - n_h) ÷ 2

        if n_aa >= 0 && n_bb >= 0 && n_aa + n_h + n_bb == n
            # Log probability (proportional)
            log_p = lgamma(n + 1) - lgamma(n_aa + 1) - lgamma(n_h + 1) - lgamma(n_bb + 1) +
                    n_h * log(2)
            push!(probs, exp(log_p))
            push!(het_counts, n_h)
        end
    end

    # Normalize
    total = sum(probs)
    if total > 0
        probs ./= total
    end

    # Find observed probability
    obs_idx = findfirst(==(n_het), het_counts)
    if obs_idx === nothing
        return 1.0
    end
    obs_prob = probs[obs_idx]

    # Sum probabilities <= observed (two-sided)
    pvalue = sum(p for p in probs if p <= obs_prob + 1e-10)

    return clamp(pvalue, 0.0, 1.0)
end

"""
    hwe_filter(genotypes::Matrix{Float64}; threshold::Float64=1e-6) -> Vector{Bool}

Filter variants failing HWE test.

# Arguments
- `genotypes`: Genotype matrix (samples × variants)
- `threshold`: P-value threshold

# Returns
- Boolean vector indicating variants passing HWE filter
"""
function hwe_filter(genotypes::Matrix{Float64}; threshold::Float64=1e-6)::Vector{Bool}
    n_variants = size(genotypes, 2)
    passed = trues(n_variants)

    for j in 1:n_variants
        result = hardy_weinberg_test(genotypes[:, j])
        if !isnan(result.exact_pvalue) && result.exact_pvalue < threshold
            passed[j] = false
        end
    end

    return passed
end

"""
    hwe_by_group(genotypes::Vector{Float64}, groups::Vector{Int}) -> Dict{Int, HWEResult}

Test HWE separately by group (e.g., case/control).

# Arguments
- `genotypes`: Genotype vector
- `groups`: Group assignments

# Returns
- Dictionary mapping group to HWE result
"""
function hwe_by_group(genotypes::Vector{Float64}, groups::Vector{Int})::Dict{Int, HWEResult}
    results = Dict{Int, HWEResult}()

    for g in unique(groups)
        idx = groups .== g
        results[g] = hardy_weinberg_test(genotypes[idx])
    end

    return results
end

"""
    hwe_trend_test(genotypes::Vector{Float64}, phenotype::Vector{Float64}) -> NamedTuple

Test for HWE departure related to phenotype (potential genotyping error).

# Arguments
- `genotypes`: Genotype vector
- `phenotype`: Binary phenotype (0/1)

# Returns
- NamedTuple with test results for cases and controls
"""
function hwe_trend_test(genotypes::Vector{Float64}, phenotype::Vector{Float64})
    # Test in cases
    case_idx = phenotype .≈ 1.0
    control_idx = phenotype .≈ 0.0

    valid_case = .!isnan.(genotypes) .& case_idx
    valid_control = .!isnan.(genotypes) .& control_idx

    case_result = hardy_weinberg_test(genotypes[valid_case])
    control_result = hardy_weinberg_test(genotypes[valid_control])

    # Typically test HWE only in controls
    return (
        case_hwe = case_result,
        control_hwe = control_result,
        control_pvalue = control_result.exact_pvalue,
        case_pvalue = case_result.exact_pvalue
    )
end

"""
    inbreeding_coefficient(genotypes::Vector{Float64}) -> Float64

Compute inbreeding coefficient from genotypes.

# Arguments
- `genotypes`: Genotype vector

# Returns
- Inbreeding coefficient F

# Method
F = 1 - H_obs / H_exp
where H_obs is observed heterozygosity and H_exp is expected under HWE.
"""
function inbreeding_coefficient(genotypes::Vector{Float64})::Float64
    result = hardy_weinberg_test(genotypes)
    return result.f_statistic
end

"""
    population_inbreeding(G::Matrix{Float64}) -> Float64

Compute population-level inbreeding coefficient.

# Arguments
- `G`: Genotype matrix (samples × variants)

# Returns
- Mean inbreeding coefficient across variants
"""
function population_inbreeding(G::Matrix{Float64})::Float64
    n_variants = size(G, 2)
    f_values = Float64[]

    for j in 1:n_variants
        f = inbreeding_coefficient(G[:, j])
        if !isnan(f)
            push!(f_values, f)
        end
    end

    return isempty(f_values) ? NaN : mean(f_values)
end

"""
    excess_heterozygosity_test(genotypes::Vector{Float64}) -> NamedTuple

Test for excess heterozygosity (potential contamination or mismapping).

# Arguments
- `genotypes`: Genotype vector

# Returns
- NamedTuple with test result
"""
function excess_heterozygosity_test(genotypes::Vector{Float64})
    result = hardy_weinberg_test(genotypes)

    # Negative F indicates excess heterozygosity
    excess = result.f_statistic < -0.1

    # One-sided test for excess heterozygosity
    if result.obs_het > result.exp_het
        # Use chi-squared test but only for excess direction
        deviation = (result.obs_het - result.exp_het)^2 / result.exp_het
        excess_pvalue = 1.0 - cdf(Chisq(1), deviation)
    else
        excess_pvalue = 1.0
    end

    return (
        f_statistic = result.f_statistic,
        has_excess = excess,
        pvalue = excess_pvalue,
        obs_het = result.obs_het,
        exp_het = result.exp_het
    )
end

"""
    deficiency_heterozygosity_test(genotypes::Vector{Float64}) -> NamedTuple

Test for heterozygote deficiency (potential inbreeding or null alleles).

# Arguments
- `genotypes`: Genotype vector

# Returns
- NamedTuple with test result
"""
function deficiency_heterozygosity_test(genotypes::Vector{Float64})
    result = hardy_weinberg_test(genotypes)

    # Positive F indicates heterozygote deficiency
    deficiency = result.f_statistic > 0.1

    # One-sided test for deficiency
    if result.obs_het < result.exp_het
        deviation = (result.exp_het - result.obs_het)^2 / result.exp_het
        deficiency_pvalue = 1.0 - cdf(Chisq(1), deviation)
    else
        deficiency_pvalue = 1.0
    end

    return (
        f_statistic = result.f_statistic,
        has_deficiency = deficiency,
        pvalue = deficiency_pvalue,
        obs_het = result.obs_het,
        exp_het = result.exp_het
    )
end

"""
    summarize_hwe_tests(G::Matrix{Float64}) -> Dict{String, Any}

Summarize HWE test results across all variants.

# Arguments
- `G`: Genotype matrix (samples × variants)

# Returns
- Summary statistics
"""
function summarize_hwe_tests(G::Matrix{Float64})::Dict{String, Any}
    n_variants = size(G, 2)

    pvalues = Float64[]
    f_stats = Float64[]

    for j in 1:n_variants
        result = hardy_weinberg_test(G[:, j])
        if !isnan(result.exact_pvalue)
            push!(pvalues, result.exact_pvalue)
        end
        if !isnan(result.f_statistic)
            push!(f_stats, result.f_statistic)
        end
    end

    n_failing_1e6 = count(p -> p < 1e-6, pvalues)
    n_failing_1e4 = count(p -> p < 1e-4, pvalues)
    n_failing_0_05 = count(p -> p < 0.05, pvalues)

    return Dict{String, Any}(
        "n_variants_tested" => length(pvalues),
        "n_failing_1e-6" => n_failing_1e6,
        "n_failing_1e-4" => n_failing_1e4,
        "n_failing_0.05" => n_failing_0_05,
        "median_pvalue" => isempty(pvalues) ? NaN : median(pvalues),
        "mean_f_statistic" => isempty(f_stats) ? NaN : mean(f_stats),
        "excess_het_variants" => count(f -> f < -0.1, f_stats),
        "deficient_het_variants" => count(f -> f > 0.1, f_stats)
    )
end

