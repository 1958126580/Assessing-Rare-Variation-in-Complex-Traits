# ==============================================================================
# Genotype-Level Quality Control
# ==============================================================================
#
# Methods for quality control at the genotype level (individual calls).
#
# Based on: Zeggini & Morris, Chapter 3 - Quality Control
# ==============================================================================

"""
    GenotypeQCParams

Parameters for genotype-level QC.

# Fields
- `min_gq::Int`: Minimum genotype quality score
- `min_dp::Int`: Minimum read depth
- `max_dp::Int`: Maximum read depth (to filter duplications)
- `min_ad_ratio::Float64`: Minimum allelic depth ratio for het calls
- `max_ad_ratio::Float64`: Maximum allelic depth ratio for het calls
"""
struct GenotypeQCParams
    min_gq::Int
    min_dp::Int
    max_dp::Int
    min_ad_ratio::Float64
    max_ad_ratio::Float64

    GenotypeQCParams(; min_gq::Int=20,
                      min_dp::Int=10,
                      max_dp::Int=500,
                      min_ad_ratio::Float64=0.2,
                      max_ad_ratio::Float64=0.8) =
        new(min_gq, min_dp, max_dp, min_ad_ratio, max_ad_ratio)
end

"""
    GenotypeCallMetrics

Metrics for a single genotype call.

# Fields
- `genotype::Float64`: Called genotype (0, 1, 2, or NaN)
- `gq::Int`: Genotype quality
- `dp::Int`: Read depth
- `ad_ref::Int`: Allelic depth for reference
- `ad_alt::Int`: Allelic depth for alternate
- `passed::Bool`: Whether call passed QC
- `filter_reason::String`: Reason for filtering (if failed)
"""
struct GenotypeCallMetrics
    genotype::Float64
    gq::Int
    dp::Int
    ad_ref::Int
    ad_alt::Int
    passed::Bool
    filter_reason::String
end

"""
    filter_genotype_call(genotype::Float64, gq::Int, dp::Int,
                         ad_ref::Int, ad_alt::Int,
                         params::GenotypeQCParams) -> GenotypeCallMetrics

Apply QC filters to a single genotype call.

# Arguments
- `genotype`: Called genotype (0, 1, 2)
- `gq`: Genotype quality score
- `dp`: Read depth
- `ad_ref`: Reference allele depth
- `ad_alt`: Alternate allele depth
- `params`: QC parameters

# Returns
- GenotypeCallMetrics with pass/fail status
"""
function filter_genotype_call(genotype::Float64, gq::Int, dp::Int,
                              ad_ref::Int, ad_alt::Int,
                              params::GenotypeQCParams)::GenotypeCallMetrics
    filter_reason = ""

    # Check genotype quality
    if gq < params.min_gq
        filter_reason = "low_gq"
        return GenotypeCallMetrics(NaN, gq, dp, ad_ref, ad_alt, false, filter_reason)
    end

    # Check depth
    if dp < params.min_dp
        filter_reason = "low_dp"
        return GenotypeCallMetrics(NaN, gq, dp, ad_ref, ad_alt, false, filter_reason)
    end

    if dp > params.max_dp
        filter_reason = "high_dp"
        return GenotypeCallMetrics(NaN, gq, dp, ad_ref, ad_alt, false, filter_reason)
    end

    # Check allelic balance for heterozygous calls
    if genotype ≈ 1.0 && (ad_ref + ad_alt) > 0
        ad_ratio = ad_alt / (ad_ref + ad_alt)
        if ad_ratio < params.min_ad_ratio || ad_ratio > params.max_ad_ratio
            filter_reason = "allelic_imbalance"
            return GenotypeCallMetrics(NaN, gq, dp, ad_ref, ad_alt, false, filter_reason)
        end
    end

    return GenotypeCallMetrics(genotype, gq, dp, ad_ref, ad_alt, true, "")
end

"""
    genotype_qc(G::Matrix{Float64}, GQ::Matrix{Int}, DP::Matrix{Int},
                AD_ref::Matrix{Int}, AD_alt::Matrix{Int},
                params::GenotypeQCParams) -> Tuple{Matrix{Float64}, Matrix{Bool}}

Apply QC to full genotype matrix.

# Arguments
- `G`: Genotype matrix (samples × variants)
- `GQ`: Genotype quality matrix
- `DP`: Depth matrix
- `AD_ref`: Reference allele depth matrix
- `AD_alt`: Alternate allele depth matrix
- `params`: QC parameters

# Returns
- Tuple of (filtered genotypes with NaN for failed, pass/fail matrix)
"""
function genotype_qc(G::Matrix{Float64}, GQ::Matrix{Int}, DP::Matrix{Int},
                     AD_ref::Matrix{Int}, AD_alt::Matrix{Int},
                     params::GenotypeQCParams)::Tuple{Matrix{Float64}, Matrix{Bool}}
    n_samples, n_variants = size(G)
    G_filtered = copy(G)
    passed = trues(n_samples, n_variants)

    for i in 1:n_samples
        for j in 1:n_variants
            result = filter_genotype_call(G[i, j], GQ[i, j], DP[i, j],
                                          AD_ref[i, j], AD_alt[i, j], params)
            G_filtered[i, j] = result.genotype
            passed[i, j] = result.passed
        end
    end

    return (G_filtered, passed)
end

"""
    compute_genotype_concordance(G1::Matrix{Float64}, G2::Matrix{Float64}) -> Float64

Compute concordance between two genotype matrices (e.g., for replicates).

# Arguments
- `G1`: First genotype matrix
- `G2`: Second genotype matrix

# Returns
- Proportion of matching genotypes (among non-missing in both)
"""
function compute_genotype_concordance(G1::Matrix{Float64}, G2::Matrix{Float64})::Float64
    n_total = 0
    n_concordant = 0

    for i in eachindex(G1)
        if !isnan(G1[i]) && !isnan(G2[i])
            n_total += 1
            if G1[i] ≈ G2[i]
                n_concordant += 1
            end
        end
    end

    return n_total > 0 ? n_concordant / n_total : NaN
end

"""
    compute_mendelian_errors(child::Vector{Float64}, father::Vector{Float64},
                             mother::Vector{Float64}) -> Int

Count Mendelian errors in a trio.

# Arguments
- `child`: Child genotypes
- `father`: Father genotypes
- `mother`: Mother genotypes

# Returns
- Number of Mendelian errors
"""
function compute_mendelian_errors(child::Vector{Float64}, father::Vector{Float64},
                                  mother::Vector{Float64})::Int
    n_errors = 0

    for i in eachindex(child)
        if isnan(child[i]) || isnan(father[i]) || isnan(mother[i])
            continue
        end

        gc = Int(round(child[i]))
        gf = Int(round(father[i]))
        gm = Int(round(mother[i]))

        # Check if child genotype is consistent with Mendelian inheritance
        if !is_mendelian_consistent(gc, gf, gm)
            n_errors += 1
        end
    end

    return n_errors
end

"""
    is_mendelian_consistent(child::Int, father::Int, mother::Int) -> Bool

Check if child genotype is consistent with parental genotypes.

# Arguments
- `child`: Child genotype (0, 1, 2)
- `father`: Father genotype
- `mother`: Mother genotype

# Returns
- Whether consistent with Mendelian inheritance
"""
function is_mendelian_consistent(child::Int, father::Int, mother::Int)::Bool
    # Possible alleles from each parent
    father_alleles = father == 0 ? [0] : (father == 2 ? [1] : [0, 1])
    mother_alleles = mother == 0 ? [0] : (mother == 2 ? [1] : [0, 1])

    # Check all possible combinations
    for fa in father_alleles
        for ma in mother_alleles
            if fa + ma == child
                return true
            end
        end
    end

    return false
end

"""
    identify_sample_swaps(G::Matrix{Float64}, expected_ibs::Matrix{Float64};
                          threshold::Float64=0.8) -> Vector{Tuple{Int, Int}}

Identify potential sample swaps based on IBS discordance.

# Arguments
- `G`: Observed genotype matrix
- `expected_ibs`: Expected IBS matrix (from pedigree)
- `threshold`: IBS threshold for swap detection

# Returns
- Vector of (sample_i, sample_j) pairs that may be swapped
"""
function identify_sample_swaps(G::Matrix{Float64}, expected_ibs::Matrix{Float64};
                               threshold::Float64=0.8)::Vector{Tuple{Int, Int}}
    n_samples = size(G, 1)
    observed_ibs = compute_ibs_matrix_internal(G)
    potential_swaps = Tuple{Int, Int}[]

    for i in 1:n_samples
        for j in (i+1):n_samples
            # Check if observed IBS is much lower than expected
            if expected_ibs[i, j] > 0.5 && observed_ibs[i, j] < threshold
                push!(potential_swaps, (i, j))
            end
        end
    end

    return potential_swaps
end

"""
    compute_ibs_matrix_internal(G::Matrix{Float64}) -> Matrix{Float64}

Internal helper to compute IBS matrix.
"""
function compute_ibs_matrix_internal(G::Matrix{Float64})::Matrix{Float64}
    n_samples = size(G, 1)
    ibs = zeros(n_samples, n_samples)

    for i in 1:n_samples
        for j in i:n_samples
            ibs_sum = 0.0
            n_valid = 0

            for l in axes(G, 2)
                if !isnan(G[i, l]) && !isnan(G[j, l])
                    ibs_sum += 1.0 - abs(G[i, l] - G[j, l]) / 2
                    n_valid += 1
                end
            end

            ibs[i, j] = n_valid > 0 ? ibs_sum / n_valid : 0.0
            ibs[j, i] = ibs[i, j]
        end
    end

    return ibs
end

"""
    batch_effect_detection(G::Matrix{Float64}, batches::Vector{Int}) -> Dict{String, Any}

Detect potential batch effects in genotype data.

# Arguments
- `G`: Genotype matrix
- `batches`: Batch assignment for each sample

# Returns
- Dictionary with batch effect statistics
"""
function batch_effect_detection(G::Matrix{Float64}, batches::Vector{Int})::Dict{String, Any}
    unique_batches = unique(batches)
    n_batches = length(unique_batches)
    n_variants = size(G, 2)

    # Compute MAF per batch
    maf_by_batch = Dict{Int, Vector{Float64}}()

    for b in unique_batches
        idx = batches .== b
        G_batch = G[idx, :]
        mafs = Float64[]

        for j in 1:n_variants
            col = G_batch[:, j]
            valid = filter(!isnan, col)
            if !isempty(valid)
                push!(mafs, sum(valid) / (2 * length(valid)))
            else
                push!(mafs, NaN)
            end
        end

        maf_by_batch[b] = mafs
    end

    # Compute MAF correlation between batches
    correlations = Float64[]
    for (i, b1) in enumerate(unique_batches)
        for b2 in unique_batches[(i+1):end]
            maf1 = maf_by_batch[b1]
            maf2 = maf_by_batch[b2]
            valid = .!isnan.(maf1) .& .!isnan.(maf2)
            if sum(valid) > 10
                push!(correlations, cor(maf1[valid], maf2[valid]))
            end
        end
    end

    return Dict{String, Any}(
        "n_batches" => n_batches,
        "maf_correlations" => correlations,
        "mean_correlation" => isempty(correlations) ? NaN : mean(correlations),
        "batch_effect_detected" => !isempty(correlations) && minimum(correlations) < 0.9
    )
end

"""
    compute_ti_tv_ratio(ref_alleles::Vector{String}, alt_alleles::Vector{String}) -> Float64

Compute transition/transversion ratio.

# Arguments
- `ref_alleles`: Reference alleles
- `alt_alleles`: Alternate alleles

# Returns
- Ti/Tv ratio
"""
function compute_ti_tv_ratio(ref_alleles::Vector{String}, alt_alleles::Vector{String})::Float64
    n_ti = 0
    n_tv = 0

    transitions = Set([("A", "G"), ("G", "A"), ("C", "T"), ("T", "C")])

    for (ref, alt) in zip(ref_alleles, alt_alleles)
        if length(ref) == 1 && length(alt) == 1  # SNPs only
            if (ref, alt) in transitions
                n_ti += 1
            else
                n_tv += 1
            end
        end
    end

    return n_tv > 0 ? n_ti / n_tv : NaN
end

"""
    summarize_genotype_qc(G::Matrix{Float64}, passed::Matrix{Bool}) -> Dict{String, Any}

Summarize genotype-level QC results.

# Arguments
- `G`: Filtered genotype matrix
- `passed`: Pass/fail matrix

# Returns
- Summary statistics
"""
function summarize_genotype_qc(G::Matrix{Float64}, passed::Matrix{Bool})::Dict{String, Any}
    n_samples, n_variants = size(G)
    n_total = n_samples * n_variants

    n_passed = sum(passed)
    n_failed = n_total - n_passed
    n_missing_original = count(isnan, G)

    # Per-sample statistics
    sample_pass_rates = [sum(passed[i, :]) / n_variants for i in 1:n_samples]

    # Per-variant statistics
    variant_pass_rates = [sum(passed[:, j]) / n_samples for j in 1:n_variants]

    return Dict{String, Any}(
        "n_total_calls" => n_total,
        "n_passed" => n_passed,
        "n_failed" => n_failed,
        "overall_pass_rate" => n_passed / n_total,
        "mean_sample_pass_rate" => mean(sample_pass_rates),
        "min_sample_pass_rate" => minimum(sample_pass_rates),
        "mean_variant_pass_rate" => mean(variant_pass_rates),
        "min_variant_pass_rate" => minimum(variant_pass_rates)
    )
end

