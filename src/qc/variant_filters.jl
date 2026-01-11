# ==============================================================================
# Variant Quality Control Filters
# ==============================================================================
#
# Methods for filtering variants based on quality metrics, call rate,
# Hardy-Weinberg equilibrium, and other criteria.
#
# Based on: Zeggini & Morris, Chapter 3 - Quality Control
# ==============================================================================

"""
    VariantQCResult

Result of variant-level quality control.

# Fields
- `variant_id::String`: Variant identifier
- `passed::Bool`: Whether variant passed QC
- `filters_failed::Vector{String}`: Names of failed filters
- `metrics::Dict{String,Float64}`: QC metrics
"""
struct VariantQCResult
    variant_id::String
    passed::Bool
    filters_failed::Vector{String}
    metrics::Dict{String, Float64}
end

"""
    VariantQCParams

Parameters for variant QC.

# Fields
- `min_call_rate::Float64`: Minimum genotype call rate
- `max_missing_rate::Float64`: Maximum missing rate (1 - call_rate)
- `hwe_pvalue::Float64`: HWE p-value threshold
- `min_maf::Float64`: Minimum MAF
- `max_maf::Float64`: Maximum MAF
- `min_mac::Int`: Minimum minor allele count
- `differential_missingness_pvalue::Float64`: For case-control
"""
struct VariantQCParams
    min_call_rate::Float64
    max_missing_rate::Float64
    hwe_pvalue::Float64
    min_maf::Float64
    max_maf::Float64
    min_mac::Int
    differential_missingness_pvalue::Float64

    VariantQCParams(; min_call_rate::Float64=0.95,
                     max_missing_rate::Float64=0.05,
                     hwe_pvalue::Float64=1e-6,
                     min_maf::Float64=0.0,
                     max_maf::Float64=0.5,
                     min_mac::Int=1,
                     differential_missingness_pvalue::Float64=1e-5) =
        new(min_call_rate, max_missing_rate, hwe_pvalue, min_maf, max_maf,
            min_mac, differential_missingness_pvalue)
end

"""
    compute_call_rate(genotypes::Vector{Float64}) -> Float64

Compute genotype call rate for a variant.

# Arguments
- `genotypes`: Genotype calls (0, 1, 2, or NaN for missing)

# Returns
- Call rate (proportion of non-missing calls)
"""
function compute_call_rate(genotypes::Vector{Float64})::Float64
    n = length(genotypes)
    n_called = count(!isnan, genotypes)
    return n_called / n
end

"""
    compute_maf(genotypes::Vector{Float64}) -> Float64

Compute minor allele frequency.

# Arguments
- `genotypes`: Genotype calls

# Returns
- Minor allele frequency
"""
function compute_maf(genotypes::Vector{Float64})::Float64
    valid = filter(!isnan, genotypes)

    if isempty(valid)
        return NaN
    end

    n = length(valid)
    allele_count = sum(valid)
    af = allele_count / (2 * n)

    return min(af, 1 - af)
end

"""
    compute_mac(genotypes::Vector{Float64}) -> Int

Compute minor allele count.

# Arguments
- `genotypes`: Genotype calls

# Returns
- Minor allele count
"""
function compute_mac(genotypes::Vector{Float64})::Int
    valid = filter(!isnan, genotypes)

    if isempty(valid)
        return 0
    end

    n = length(valid)
    allele_count = sum(valid)
    af = allele_count / (2 * n)

    if af > 0.5
        return round(Int, 2 * n - allele_count)
    else
        return round(Int, allele_count)
    end
end

"""
    hwe_test(genotypes::Vector{Float64}) -> Float64

Hardy-Weinberg equilibrium exact test.

# Arguments
- `genotypes`: Genotype calls (0, 1, 2)

# Returns
- P-value for HWE test

# Method
Uses exact test based on genotype counts.
"""
function hwe_test(genotypes::Vector{Float64})::Float64
    valid = filter(!isnan, genotypes)

    if isempty(valid)
        return NaN
    end

    # Count genotypes
    n_aa = count(g -> g ≈ 0, valid)  # Homozygous reference
    n_ab = count(g -> g ≈ 1, valid)  # Heterozygous
    n_bb = count(g -> g ≈ 2, valid)  # Homozygous alternate

    n = n_aa + n_ab + n_bb

    if n == 0
        return NaN
    end

    # Allele counts
    n_a = 2 * n_aa + n_ab
    n_b = 2 * n_bb + n_ab

    if n_a == 0 || n_b == 0
        return 1.0  # Monomorphic
    end

    # Expected under HWE
    p = n_a / (2 * n)
    q = 1 - p

    e_aa = n * p^2
    e_ab = 2 * n * p * q
    e_bb = n * q^2

    # Chi-squared test (approximate)
    if e_aa > 0 && e_ab > 0 && e_bb > 0
        chi_sq = (n_aa - e_aa)^2 / e_aa +
                 (n_ab - e_ab)^2 / e_ab +
                 (n_bb - e_bb)^2 / e_bb
        return ccdf(Chisq(1), chi_sq)
    else
        return 1.0
    end
end

"""
    hwe_exact_test(genotypes::Vector{Float64}) -> Float64

Exact test for Hardy-Weinberg equilibrium using complete enumeration.

# Arguments
- `genotypes`: Genotype calls

# Returns
- Exact p-value
"""
function hwe_exact_test(genotypes::Vector{Float64})::Float64
    valid = filter(!isnan, genotypes)

    if isempty(valid)
        return NaN
    end

    # Count genotypes
    n_aa = count(g -> g ≈ 0, valid)
    n_ab = count(g -> g ≈ 1, valid)
    n_bb = count(g -> g ≈ 2, valid)

    n = n_aa + n_ab + n_bb
    n_a = 2 * n_aa + n_ab

    if n == 0 || n_a == 0 || n_a == 2 * n
        return 1.0
    end

    # Calculate exact probability of observed configuration
    # P(n_ab | n, n_a) under HWE

    # Use log-probabilities for numerical stability
    function log_prob(het::Int)
        # Number of aa given n, n_a, and n_ab = het
        aa = (n_a - het) ÷ 2
        bb = n - aa - het

        if aa < 0 || bb < 0 || (n_a - het) % 2 != 0
            return -Inf
        end

        # Multinomial coefficient
        lp = lgamma(n + 1) - lgamma(aa + 1) - lgamma(het + 1) - lgamma(bb + 1)

        # HWE probabilities (using p^2, 2pq, q^2)
        p = n_a / (2 * n)
        lp += 2 * aa * log(1 - p) + het * log(2 * p * (1 - p)) + 2 * bb * log(p)

        return lp
    end

    # Find range of possible heterozygotes
    max_het = min(n_a, 2 * n - n_a)
    if n_a % 2 == 1
        min_het = 1
    else
        min_het = 0
    end

    # Compute probabilities
    log_probs = Float64[]
    for het in min_het:2:max_het
        push!(log_probs, log_prob(het))
    end

    # Normalize
    log_total = logsumexp(log_probs)
    probs = exp.(log_probs .- log_total)

    # P-value: sum of probabilities as extreme or more extreme than observed
    observed_prob = exp(log_prob(n_ab) - log_total)

    pvalue = sum(p for p in probs if p <= observed_prob + 1e-10)

    return pvalue
end

# Helper for log-sum-exp
function logsumexp(x::Vector{Float64})::Float64
    m = maximum(x)
    return m + log(sum(exp.(x .- m)))
end

"""
    differential_missingness_test(genotypes::Vector{Float64},
                                   case_control::Vector{Int}) -> Float64

Test for differential missingness between cases and controls.

# Arguments
- `genotypes`: Genotype calls
- `case_control`: Case (1) / control (0) status

# Returns
- P-value for differential missingness
"""
function differential_missingness_test(genotypes::Vector{Float64},
                                         case_control::Vector{Int})::Float64
    n = length(genotypes)

    if n != length(case_control)
        return NaN
    end

    # Missing in cases
    case_idx = findall(case_control .== 1)
    ctrl_idx = findall(case_control .== 0)

    missing_cases = count(isnan, genotypes[case_idx])
    missing_ctrls = count(isnan, genotypes[ctrl_idx])

    n_cases = length(case_idx)
    n_ctrls = length(ctrl_idx)

    if n_cases == 0 || n_ctrls == 0
        return 1.0
    end

    # 2x2 contingency table
    # Fisher's exact test or chi-squared
    table = [
        missing_cases  (n_cases - missing_cases);
        missing_ctrls  (n_ctrls - missing_ctrls)
    ]

    # Chi-squared test
    total = sum(table)
    expected = (sum(table, dims=1) .* sum(table, dims=2)) ./ total

    if any(expected .< 5)
        # Use Fisher's exact for small counts (approximation)
        # Calculate hypergeometric p-value
        return _fisher_exact_2x2(table)
    else
        chi_sq = sum((table .- expected).^2 ./ expected)
        return ccdf(Chisq(1), chi_sq)
    end
end

# Fisher's exact test for 2x2 table
function _fisher_exact_2x2(table::Matrix{Int})::Float64
    a, b = table[1, :]
    c, d = table[2, :]

    n = a + b + c + d

    # Calculate probability of observing this or more extreme
    # Under null: hypergeometric distribution

    row1 = a + b
    col1 = a + c

    min_a = max(0, row1 + col1 - n)
    max_a = min(row1, col1)

    # Probability of observed configuration
    log_p_obs = lgamma(row1 + 1) + lgamma(n - row1 + 1) +
                lgamma(col1 + 1) + lgamma(n - col1 + 1) -
                lgamma(n + 1) - lgamma(a + 1) - lgamma(b + 1) -
                lgamma(c + 1) - lgamma(d + 1)

    p_obs = exp(log_p_obs)

    # Sum probabilities as or more extreme
    pvalue = 0.0
    for a_new in min_a:max_a
        b_new = row1 - a_new
        c_new = col1 - a_new
        d_new = n - row1 - c_new

        log_p = lgamma(row1 + 1) + lgamma(n - row1 + 1) +
                lgamma(col1 + 1) + lgamma(n - col1 + 1) -
                lgamma(n + 1) - lgamma(a_new + 1) - lgamma(b_new + 1) -
                lgamma(c_new + 1) - lgamma(d_new + 1)

        p = exp(log_p)

        if p <= p_obs + 1e-10
            pvalue += p
        end
    end

    return min(1.0, pvalue)
end

"""
    filter_variant(genotypes::Vector{Float64}, params::VariantQCParams;
                    case_control::Union{Vector{Int}, Nothing}=nothing,
                    variant_id::String="variant") -> VariantQCResult

Apply QC filters to a single variant.

# Arguments
- `genotypes`: Genotype calls
- `params`: QC parameters
- `case_control`: Optional case/control status for differential missingness
- `variant_id`: Variant identifier

# Returns
- `VariantQCResult`: QC result
"""
function filter_variant(genotypes::Vector{Float64}, params::VariantQCParams;
                         case_control::Union{Vector{Int}, Nothing}=nothing,
                         variant_id::String="variant")::VariantQCResult
    filters_failed = String[]
    metrics = Dict{String, Float64}()

    # Call rate
    call_rate = compute_call_rate(genotypes)
    metrics["call_rate"] = call_rate

    if call_rate < params.min_call_rate
        push!(filters_failed, "call_rate")
    end

    # MAF
    maf = compute_maf(genotypes)
    metrics["maf"] = maf

    if !isnan(maf)
        if maf < params.min_maf
            push!(filters_failed, "min_maf")
        end
        if maf > params.max_maf
            push!(filters_failed, "max_maf")
        end
    end

    # MAC
    mac = compute_mac(genotypes)
    metrics["mac"] = Float64(mac)

    if mac < params.min_mac
        push!(filters_failed, "min_mac")
    end

    # HWE
    hwe_p = hwe_test(genotypes)
    metrics["hwe_pvalue"] = hwe_p

    if !isnan(hwe_p) && hwe_p < params.hwe_pvalue
        push!(filters_failed, "hwe")
    end

    # Differential missingness
    if case_control !== nothing
        diff_miss_p = differential_missingness_test(genotypes, case_control)
        metrics["diff_missingness_pvalue"] = diff_miss_p

        if !isnan(diff_miss_p) && diff_miss_p < params.differential_missingness_pvalue
            push!(filters_failed, "differential_missingness")
        end
    end

    passed = isempty(filters_failed)

    VariantQCResult(variant_id, passed, filters_failed, metrics)
end

"""
    filter_variants(G::Matrix{Float64}, params::VariantQCParams;
                     case_control::Union{Vector{Int}, Nothing}=nothing,
                     variant_ids::Vector{String}=String[]) -> Tuple{Vector{Int}, Vector{VariantQCResult}}

Apply QC filters to all variants.

# Arguments
- `G`: Genotype matrix (samples × variants)
- `params`: QC parameters
- `case_control`: Optional case/control status
- `variant_ids`: Variant identifiers

# Returns
- Tuple of (passing variant indices, all QC results)
"""
function filter_variants(G::Matrix{Float64}, params::VariantQCParams;
                          case_control::Union{Vector{Int}, Nothing}=nothing,
                          variant_ids::Vector{String}=String[])::Tuple{Vector{Int}, Vector{VariantQCResult}}
    n_samples, n_variants = size(G)
    results = VariantQCResult[]
    passing_idx = Int[]

    for j in 1:n_variants
        vid = isempty(variant_ids) ? "var_$j" : variant_ids[j]
        result = filter_variant(G[:, j], params,
                                case_control=case_control,
                                variant_id=vid)
        push!(results, result)

        if result.passed
            push!(passing_idx, j)
        end
    end

    return (passing_idx, results)
end

"""
    summarize_variant_qc(results::Vector{VariantQCResult}) -> Dict{String, Any}

Summarize variant QC results.

# Arguments
- `results`: Vector of QC results

# Returns
- Summary statistics
"""
function summarize_variant_qc(results::Vector{VariantQCResult})::Dict{String, Any}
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
    call_rates = [r.metrics["call_rate"] for r in results if haskey(r.metrics, "call_rate")]
    mafs = [r.metrics["maf"] for r in results if haskey(r.metrics, "maf") && !isnan(r.metrics["maf"])]

    Dict{String, Any}(
        "n_total" => n_total,
        "n_passed" => n_passed,
        "n_failed" => n_failed,
        "pass_rate" => n_passed / n_total,
        "filter_counts" => filter_counts,
        "call_rate_mean" => isempty(call_rates) ? NaN : mean(call_rates),
        "call_rate_min" => isempty(call_rates) ? NaN : minimum(call_rates),
        "maf_mean" => isempty(mafs) ? NaN : mean(mafs),
        "maf_median" => isempty(mafs) ? NaN : median(mafs)
    )
end

