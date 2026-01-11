# ==============================================================================
# QQ Plot Generation
# ==============================================================================
#
# Methods for generating QQ plot data from association results.
#
# Based on: Zeggini & Morris, Chapter 11 - Results Presentation
# ==============================================================================

"""
    QQPlotData

Data for generating a QQ plot.

# Fields
- `observed::Vector{Float64}`: Observed -log10(p-values), sorted
- `expected::Vector{Float64}`: Expected -log10(p-values) under null
- `ci_lower::Vector{Float64}`: Lower 95% confidence interval
- `ci_upper::Vector{Float64}`: Upper 95% confidence interval
- `lambda_gc::Float64`: Genomic control inflation factor
"""
struct QQPlotData
    observed::Vector{Float64}
    expected::Vector{Float64}
    ci_lower::Vector{Float64}
    ci_upper::Vector{Float64}
    lambda_gc::Float64
end

"""
    qq_plot_data(pvalues::Vector{Float64}; thin::Bool=true,
                 max_points::Int=10000) -> QQPlotData

Generate QQ plot data from p-values.

# Arguments
- `pvalues`: Vector of p-values
- `thin`: Whether to thin points for plotting
- `max_points`: Maximum points if thinning

# Returns
- QQPlotData for plotting
"""
function qq_plot_data(pvalues::Vector{Float64}; thin::Bool=true,
                      max_points::Int=10000)::QQPlotData
    # Filter valid p-values
    valid = filter(p -> !isnan(p) && p > 0 && p <= 1, pvalues)
    n = length(valid)

    if n == 0
        return QQPlotData(Float64[], Float64[], Float64[], Float64[], NaN)
    end

    # Sort p-values
    sorted_p = sort(valid)

    # Expected p-values under null (uniform)
    expected_p = [(i - 0.5) / n for i in 1:n]

    # Transform to -log10 scale
    observed = -log10.(sorted_p)
    expected = -log10.(expected_p)

    # Confidence intervals (based on order statistics of uniform)
    ci_lower = Float64[]
    ci_upper = Float64[]

    for i in 1:n
        # Beta distribution for ith order statistic
        beta_dist = Beta(i, n - i + 1)
        push!(ci_lower, -log10(quantile(beta_dist, 0.975)))
        push!(ci_upper, -log10(quantile(beta_dist, 0.025)))
    end

    # Genomic control lambda
    chi_sq = [quantile(Chisq(1), 1 - p) for p in valid]
    lambda_gc = median(chi_sq) / 0.4549

    # Thin if requested
    if thin && n > max_points
        # Always include extreme points
        include_idx = Int[]

        # Include top hits
        n_top = min(1000, n)
        append!(include_idx, (n - n_top + 1):n)

        # Sample remaining
        remaining = max_points - n_top
        other_idx = 1:(n - n_top)
        sample_idx = other_idx[randperm(length(other_idx))[1:min(remaining, length(other_idx))]]
        append!(include_idx, sample_idx)

        include_idx = sort(unique(include_idx))

        observed = observed[include_idx]
        expected = expected[include_idx]
        ci_lower = ci_lower[include_idx]
        ci_upper = ci_upper[include_idx]
    end

    return QQPlotData(observed, expected, ci_lower, ci_upper, lambda_gc)
end

"""
    qq_plot_data(results::Vector{<:NamedTuple}; thin::Bool=true) -> QQPlotData

Generate QQ plot data from association results.

# Arguments
- `results`: Vector of result tuples with pvalue field
- `thin`: Whether to thin points

# Returns
- QQPlotData
"""
function qq_plot_data(results::Vector{<:NamedTuple}; thin::Bool=true)::QQPlotData
    pvalues = Float64[]
    for r in results
        p = get(r, :pvalue, get(r, :p, NaN))
        push!(pvalues, p)
    end
    return qq_plot_data(pvalues, thin=thin)
end

"""
    qq_by_maf(pvalues::Vector{Float64}, mafs::Vector{Float64};
              bins::Vector{Tuple{Float64, Float64}}=[(0, 0.01), (0.01, 0.05), (0.05, 0.5)]) -> Dict{String, QQPlotData}

Generate QQ plots stratified by MAF.

# Arguments
- `pvalues`: P-values
- `mafs`: Minor allele frequencies
- `bins`: MAF bin boundaries

# Returns
- Dictionary mapping bin name to QQPlotData
"""
function qq_by_maf(pvalues::Vector{Float64}, mafs::Vector{Float64};
                   bins::Vector{Tuple{Float64, Float64}}=[(0.0, 0.01), (0.01, 0.05), (0.05, 0.5)])::Dict{String, QQPlotData}
    result = Dict{String, QQPlotData}()

    for (lo, hi) in bins
        idx = (mafs .>= lo) .& (mafs .< hi)
        bin_pvalues = pvalues[idx]

        if !isempty(bin_pvalues)
            bin_name = @sprintf("MAF %.0f%%-%.0f%%", lo*100, hi*100)
            result[bin_name] = qq_plot_data(bin_pvalues)
        end
    end

    return result
end

"""
    export_qq_json(data::QQPlotData, filename::String)

Export QQ plot data to JSON.

# Arguments
- `data`: QQ plot data
- `filename`: Output filename
"""
function export_qq_json(data::QQPlotData, filename::String)
    points = []
    for i in eachindex(data.observed)
        push!(points, Dict(
            "expected" => data.expected[i],
            "observed" => data.observed[i],
            "ci_lower" => data.ci_lower[i],
            "ci_upper" => data.ci_upper[i]
        ))
    end

    result = Dict(
        "points" => points,
        "lambda_gc" => data.lambda_gc,
        "n_points" => length(data.observed)
    )

    open(filename, "w") do f
        JSON.print(f, result, 2)
    end
end

"""
    export_qq_tsv(data::QQPlotData, filename::String)

Export QQ plot data to TSV.

# Arguments
- `data`: QQ plot data
- `filename`: Output filename
"""
function export_qq_tsv(data::QQPlotData, filename::String)
    open(filename, "w") do f
        println(f, "expected_neglog10p\tobserved_neglog10p\tci_lower\tci_upper")

        for i in eachindex(data.observed)
            println(f, "$(data.expected[i])\t$(data.observed[i])\t$(data.ci_lower[i])\t$(data.ci_upper[i])")
        end
    end
end

"""
    compute_lambda_gc(pvalues::Vector{Float64}) -> Float64

Compute genomic control inflation factor.

# Arguments
- `pvalues`: Vector of p-values

# Returns
- Lambda GC value
"""
function compute_lambda_gc(pvalues::Vector{Float64})::Float64
    valid = filter(p -> !isnan(p) && p > 0 && p < 1, pvalues)

    if isempty(valid)
        return NaN
    end

    chi_sq = [quantile(Chisq(1), 1 - p) for p in valid]
    return median(chi_sq) / 0.4549
end

"""
    check_qq_inflation(data::QQPlotData) -> NamedTuple

Check for inflation/deflation in QQ plot.

# Arguments
- `data`: QQ plot data

# Returns
- NamedTuple with inflation assessment
"""
function check_qq_inflation(data::QQPlotData)
    lambda = data.lambda_gc

    status = if isnan(lambda)
        "unknown"
    elseif lambda < 0.95
        "deflated"
    elseif lambda > 1.1
        "inflated"
    else
        "well_calibrated"
    end

    # Count points outside CI
    n_outside = 0
    for i in eachindex(data.observed)
        if data.observed[i] < data.ci_lower[i] || data.observed[i] > data.ci_upper[i]
            n_outside += 1
        end
    end

    return (
        lambda_gc = lambda,
        status = status,
        n_outside_ci = n_outside,
        pct_outside_ci = 100 * n_outside / length(data.observed),
        is_inflated = lambda > 1.1,
        is_deflated = lambda < 0.95
    )
end

"""
    qq_plot_comparison(pvalues1::Vector{Float64}, pvalues2::Vector{Float64},
                       labels::Tuple{String, String}) -> Dict{String, QQPlotData}

Generate QQ plot data for comparing two analyses.

# Arguments
- `pvalues1`: P-values from first analysis
- `pvalues2`: P-values from second analysis
- `labels`: Labels for each analysis

# Returns
- Dictionary with QQ data for each analysis
"""
function qq_plot_comparison(pvalues1::Vector{Float64}, pvalues2::Vector{Float64},
                            labels::Tuple{String, String})::Dict{String, QQPlotData}
    return Dict(
        labels[1] => qq_plot_data(pvalues1),
        labels[2] => qq_plot_data(pvalues2)
    )
end

"""
    detect_qq_deviation(data::QQPlotData; threshold::Float64=1.0) -> Vector{Int}

Detect points showing significant deviation from expectation.

# Arguments
- `data`: QQ plot data
- `threshold`: -log10(p) threshold for highlighting

# Returns
- Indices of deviating points
"""
function detect_qq_deviation(data::QQPlotData; threshold::Float64=1.0)::Vector{Int}
    deviating = Int[]

    for i in eachindex(data.observed)
        deviation = data.observed[i] - data.expected[i]
        if deviation > threshold
            push!(deviating, i)
        end
    end

    return deviating
end

"""
    qq_summary(data::QQPlotData) -> Dict{String, Any}

Summarize QQ plot data.

# Arguments
- `data`: QQ plot data

# Returns
- Summary statistics
"""
function qq_summary(data::QQPlotData)::Dict{String, Any}
    inflation_check = check_qq_inflation(data)

    max_observed = isempty(data.observed) ? NaN : maximum(data.observed)
    max_expected = isempty(data.expected) ? NaN : maximum(data.expected)

    return Dict{String, Any}(
        "n_points" => length(data.observed),
        "lambda_gc" => data.lambda_gc,
        "status" => inflation_check.status,
        "pct_outside_ci" => inflation_check.pct_outside_ci,
        "max_observed" => max_observed,
        "max_expected" => max_expected,
        "max_deviation" => max_observed - max_expected,
        "recommendation" => if inflation_check.is_inflated
            "Consider genomic control correction or additional covariates"
        elseif inflation_check.is_deflated
            "Test may be conservative; check for confounders"
        else
            "Results appear well-calibrated"
        end
    )
end

