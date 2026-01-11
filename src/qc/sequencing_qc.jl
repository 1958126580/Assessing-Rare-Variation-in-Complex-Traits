# ==============================================================================
# Sequencing Quality Control
# ==============================================================================
#
# Methods for quality control of sequencing data at the variant and sample level.
#
# Based on: Zeggini & Morris, Chapter 3 - Quality Control for Sequence Data
# ==============================================================================

"""
    SequencingQCMetrics

Quality metrics for a sequencing sample.

# Fields
- `sample_id::String`: Sample identifier
- `mean_coverage::Float64`: Mean sequencing depth
- `median_coverage::Float64`: Median sequencing depth
- `pct_target_covered::Float64`: Percentage of target bases covered
- `pct_bases_q30::Float64`: Percentage of bases with quality ≥30
- `ti_tv_ratio::Float64`: Transition/transversion ratio
- `contamination::Float64`: Estimated contamination fraction
- `passed::Bool`: Whether sample passed QC
"""
struct SequencingQCMetrics
    sample_id::String
    mean_coverage::Float64
    median_coverage::Float64
    pct_target_covered::Float64
    pct_bases_q30::Float64
    ti_tv_ratio::Float64
    contamination::Float64
    passed::Bool
end

"""
    SequencingQCParams

Parameters for sequencing QC.

# Fields
- `min_mean_coverage::Float64`: Minimum mean coverage
- `min_target_coverage::Float64`: Minimum percentage of target covered
- `min_q30::Float64`: Minimum percentage of bases Q30
- `min_ti_tv::Float64`: Minimum Ti/Tv ratio
- `max_ti_tv::Float64`: Maximum Ti/Tv ratio
- `max_contamination::Float64`: Maximum contamination fraction
"""
struct SequencingQCParams
    min_mean_coverage::Float64
    min_target_coverage::Float64
    min_q30::Float64
    min_ti_tv::Float64
    max_ti_tv::Float64
    max_contamination::Float64

    SequencingQCParams(; min_mean_coverage::Float64=20.0,
                        min_target_coverage::Float64=0.95,
                        min_q30::Float64=0.80,
                        min_ti_tv::Float64=2.0,
                        max_ti_tv::Float64=3.5,
                        max_contamination::Float64=0.03) =
        new(min_mean_coverage, min_target_coverage, min_q30,
            min_ti_tv, max_ti_tv, max_contamination)
end

"""
    compute_coverage_statistics(depths::Vector{Int}) -> NamedTuple

Compute coverage statistics from depth values.

# Arguments
- `depths`: Vector of read depths at positions

# Returns
- NamedTuple with coverage statistics
"""
function compute_coverage_statistics(depths::Vector{Int})
    n = length(depths)

    if n == 0
        return (mean=NaN, median=NaN, sd=NaN, pct_covered=NaN,
                pct_10x=NaN, pct_20x=NaN, pct_30x=NaN)
    end

    mean_cov = mean(depths)
    median_cov = median(depths)
    sd_cov = std(depths)

    pct_covered = count(d -> d > 0, depths) / n
    pct_10x = count(d -> d >= 10, depths) / n
    pct_20x = count(d -> d >= 20, depths) / n
    pct_30x = count(d -> d >= 30, depths) / n

    return (mean=mean_cov, median=median_cov, sd=sd_cov,
            pct_covered=pct_covered, pct_10x=pct_10x, pct_20x=pct_20x, pct_30x=pct_30x)
end

"""
    estimate_contamination(G::Matrix{Float64}, mafs::Vector{Float64}) -> Float64

Estimate sample contamination from genotype patterns.

# Arguments
- `G`: Genotype matrix for single sample (1 × n_variants)
- `mafs`: Population allele frequencies

# Returns
- Estimated contamination fraction

# Method
Uses deviation of observed heterozygosity from expected to estimate contamination.
Contaminated samples show excess heterozygosity at low-frequency variants.
"""
function estimate_contamination(G::Vector{Float64}, mafs::Vector{Float64})::Float64
    n_variants = length(G)

    # Focus on rare variants (more informative for contamination)
    rare_idx = mafs .< 0.01
    n_rare = sum(rare_idx)

    if n_rare < 100
        return NaN  # Not enough rare variants
    end

    G_rare = G[rare_idx]
    mafs_rare = mafs[rare_idx]

    # Expected and observed heterozygosity for rare variants
    expected_het = sum(2 .* mafs_rare .* (1 .- mafs_rare))

    valid = .!isnan.(G_rare)
    observed_het = count(g -> g ≈ 1.0, G_rare[valid])

    if expected_het ≈ 0
        return 0.0
    end

    # Excess heterozygosity suggests contamination
    het_ratio = observed_het / (expected_het * sum(valid))

    # Simple contamination estimate
    contamination = max(0.0, (het_ratio - 1) / 2)

    return min(contamination, 1.0)
end

"""
    variant_quality_score_recalibration(qual_scores::Vector{Float64},
                                        known_variants::Vector{Bool}) -> Vector{Float64}

Recalibrate variant quality scores using known variants.

# Arguments
- `qual_scores`: Original quality scores
- `known_variants`: Boolean indicating known (validated) variants

# Returns
- Recalibrated quality scores
"""
function variant_quality_score_recalibration(qual_scores::Vector{Float64},
                                             known_variants::Vector{Bool})::Vector{Float64}
    n = length(qual_scores)
    recal_scores = copy(qual_scores)

    # Compute calibration curve from known variants
    known_quals = qual_scores[known_variants]
    novel_quals = qual_scores[.!known_variants]

    if length(known_quals) < 100
        return recal_scores  # Not enough data for recalibration
    end

    # Bin by quality score
    n_bins = 20
    qual_range = range(minimum(qual_scores), maximum(qual_scores), length=n_bins+1)

    for i in 1:n_bins
        lo = qual_range[i]
        hi = qual_range[i+1]

        in_bin_known = known_quals .>= lo .& known_quals .< hi
        in_bin_novel = novel_quals .>= lo .& novel_quals .< hi

        n_known = sum(in_bin_known)
        n_novel = sum(in_bin_novel)

        if n_known + n_novel > 0
            # Empirical Ti/Tv or validation rate
            calibration_factor = n_known / (n_known + n_novel)

            # Apply to all variants in bin
            in_bin = qual_scores .>= lo .& qual_scores .< hi
            recal_scores[in_bin] .*= calibration_factor * 2  # Scale factor
        end
    end

    return recal_scores
end

"""
    filter_by_depth_percentile(depths::Matrix{Int};
                               lower_pct::Float64=0.02,
                               upper_pct::Float64=0.98) -> Matrix{Bool}

Filter genotypes by depth percentile to remove outliers.

# Arguments
- `depths`: Depth matrix (samples × variants)
- `lower_pct`: Lower percentile threshold
- `upper_pct`: Upper percentile threshold

# Returns
- Boolean matrix indicating passing genotypes
"""
function filter_by_depth_percentile(depths::Matrix{Int};
                                    lower_pct::Float64=0.02,
                                    upper_pct::Float64=0.98)::Matrix{Bool}
    n_samples, n_variants = size(depths)
    passed = trues(n_samples, n_variants)

    # Compute per-variant depth percentiles
    for j in 1:n_variants
        col = depths[:, j]
        valid = col .> 0

        if sum(valid) > 10
            lower_thresh = quantile(col[valid], lower_pct)
            upper_thresh = quantile(col[valid], upper_pct)

            for i in 1:n_samples
                if col[i] < lower_thresh || col[i] > upper_thresh
                    passed[i, j] = false
                end
            end
        end
    end

    return passed
end

"""
    detect_alignment_artifacts(G::Matrix{Float64}, positions::Vector{Int};
                               window::Int=100) -> Vector{Bool}

Detect potential alignment artifacts based on clustering of variants.

# Arguments
- `G`: Genotype matrix
- `positions`: Variant positions
- `window`: Window size for clustering

# Returns
- Boolean vector indicating potential artifacts
"""
function detect_alignment_artifacts(G::Matrix{Float64}, positions::Vector{Int};
                                    window::Int=100)::Vector{Bool}
    n_variants = length(positions)
    is_artifact = falses(n_variants)

    # Sort by position
    sort_idx = sortperm(positions)
    sorted_pos = positions[sort_idx]

    # Find clustered variants
    for i in 1:n_variants
        # Count variants in window
        left = searchsortedfirst(sorted_pos, sorted_pos[i] - window)
        right = searchsortedlast(sorted_pos, sorted_pos[i] + window)
        n_in_window = right - left + 1

        # Flag if too many variants clustered
        if n_in_window > 5
            is_artifact[sort_idx[i]] = true
        end
    end

    return is_artifact
end

"""
    strand_bias_filter(ref_forward::Vector{Int}, ref_reverse::Vector{Int},
                       alt_forward::Vector{Int}, alt_reverse::Vector{Int};
                       threshold::Float64=0.01) -> Vector{Bool}

Filter variants by strand bias.

# Arguments
- `ref_forward`: Reference reads on forward strand
- `ref_reverse`: Reference reads on reverse strand
- `alt_forward`: Alt reads on forward strand
- `alt_reverse`: Alt reads on reverse strand
- `threshold`: P-value threshold for Fisher's exact test

# Returns
- Boolean vector indicating passing variants
"""
function strand_bias_filter(ref_forward::Vector{Int}, ref_reverse::Vector{Int},
                            alt_forward::Vector{Int}, alt_reverse::Vector{Int};
                            threshold::Float64=0.01)::Vector{Bool}
    n = length(ref_forward)
    passed = trues(n)

    for i in 1:n
        # 2x2 table: (ref_fwd, ref_rev) x (alt_fwd, alt_rev)
        a = ref_forward[i]
        b = ref_reverse[i]
        c = alt_forward[i]
        d = alt_reverse[i]

        # Fisher's exact test p-value (using approximation)
        total = a + b + c + d
        if total > 0
            # Strand bias odds ratio
            or = (a * d + 0.5) / (b * c + 0.5)
            # Chi-squared approximation
            expected_a = (a + b) * (a + c) / total
            chi_sq = (abs(a - expected_a) - 0.5)^2 / expected_a

            if chi_sq > quantile(Chisq(1), 1 - threshold)
                passed[i] = false
            end
        end
    end

    return passed
end

"""
    mapping_quality_filter(mapping_qualities::Vector{Float64};
                           min_mq::Float64=40.0,
                           min_mq_rank_sum::Float64=-12.5) -> Vector{Bool}

Filter variants by mapping quality metrics.

# Arguments
- `mapping_qualities`: Mean mapping quality per variant
- `min_mq`: Minimum mapping quality
- `min_mq_rank_sum`: Minimum MQ rank sum test value

# Returns
- Boolean vector indicating passing variants
"""
function mapping_quality_filter(mapping_qualities::Vector{Float64};
                                min_mq::Float64=40.0)::Vector{Bool}
    return mapping_qualities .>= min_mq
end

"""
    base_quality_rank_sum_filter(bq_rank_sum::Vector{Float64};
                                 threshold::Float64=-8.0) -> Vector{Bool}

Filter by base quality rank sum test.

# Arguments
- `bq_rank_sum`: Base quality rank sum values
- `threshold`: Minimum acceptable value

# Returns
- Boolean vector indicating passing variants
"""
function base_quality_rank_sum_filter(bq_rank_sum::Vector{Float64};
                                      threshold::Float64=-8.0)::Vector{Bool}
    return bq_rank_sum .>= threshold
end

"""
    sequencing_qc_summary(metrics::Vector{SequencingQCMetrics}) -> Dict{String, Any}

Summarize sequencing QC results across samples.

# Arguments
- `metrics`: Vector of per-sample QC metrics

# Returns
- Summary statistics
"""
function sequencing_qc_summary(metrics::Vector{SequencingQCMetrics})::Dict{String, Any}
    n_total = length(metrics)
    n_passed = count(m -> m.passed, metrics)

    coverages = [m.mean_coverage for m in metrics]
    ti_tv_ratios = [m.ti_tv_ratio for m in metrics if !isnan(m.ti_tv_ratio)]
    contaminations = [m.contamination for m in metrics if !isnan(m.contamination)]

    return Dict{String, Any}(
        "n_total" => n_total,
        "n_passed" => n_passed,
        "pass_rate" => n_passed / n_total,
        "mean_coverage" => mean(coverages),
        "median_coverage" => median(coverages),
        "mean_ti_tv" => isempty(ti_tv_ratios) ? NaN : mean(ti_tv_ratios),
        "mean_contamination" => isempty(contaminations) ? NaN : mean(contaminations),
        "max_contamination" => isempty(contaminations) ? NaN : maximum(contaminations)
    )
end

"""
    apply_sequencing_qc(sample_id::String, mean_cov::Float64, median_cov::Float64,
                        pct_target::Float64, pct_q30::Float64, ti_tv::Float64,
                        contamination::Float64, params::SequencingQCParams) -> SequencingQCMetrics

Apply sequencing QC filters to a sample.

# Arguments
- `sample_id`: Sample identifier
- `mean_cov`: Mean coverage
- `median_cov`: Median coverage
- `pct_target`: Percentage of target covered
- `pct_q30`: Percentage of bases Q30
- `ti_tv`: Ti/Tv ratio
- `contamination`: Estimated contamination
- `params`: QC parameters

# Returns
- SequencingQCMetrics with pass/fail status
"""
function apply_sequencing_qc(sample_id::String, mean_cov::Float64, median_cov::Float64,
                             pct_target::Float64, pct_q30::Float64, ti_tv::Float64,
                             contamination::Float64, params::SequencingQCParams)::SequencingQCMetrics
    passed = true

    if mean_cov < params.min_mean_coverage
        passed = false
    end

    if pct_target < params.min_target_coverage
        passed = false
    end

    if pct_q30 < params.min_q30
        passed = false
    end

    if ti_tv < params.min_ti_tv || ti_tv > params.max_ti_tv
        passed = false
    end

    if contamination > params.max_contamination
        passed = false
    end

    return SequencingQCMetrics(sample_id, mean_cov, median_cov, pct_target,
                               pct_q30, ti_tv, contamination, passed)
end

