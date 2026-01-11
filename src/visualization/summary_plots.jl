# ==============================================================================
# Summary Plots and Visualization Utilities
# ==============================================================================
#
# Methods for generating various summary plots for rare variant analyses.
#
# Based on: Zeggini & Morris, Chapter 11 - Results Presentation
# ==============================================================================

"""
    PowerCurvePlotData

Data for power curve visualization.

# Fields
- `sample_sizes::Vector{Int}`: Sample sizes
- `powers::Vector{Float64}`: Power values
- `effect_sizes::Vector{Float64}`: Effect sizes (for legend)
- `alpha::Float64`: Significance level used
- `test_type::String`: Type of test
"""
struct PowerCurvePlotData
    sample_sizes::Vector{Int}
    powers::Matrix{Float64}  # n_sample_sizes × n_effect_sizes
    effect_sizes::Vector{Float64}
    alpha::Float64
    test_type::String
end

"""
    power_curve_data(effect_sizes::Vector{Float64};
                     sample_range::UnitRange=100:100:5000,
                     alpha::Float64=5e-8,
                     test::Symbol=:burden) -> PowerCurvePlotData

Generate power curve data.

# Arguments
- `effect_sizes`: Vector of effect sizes to plot
- `sample_range`: Range of sample sizes
- `alpha`: Significance level
- `test`: Test type

# Returns
- PowerCurvePlotData
"""
function power_curve_data(effect_sizes::Vector{Float64};
                          sample_range::UnitRange=100:100:5000,
                          alpha::Float64=5e-8,
                          test::Symbol=:burden)::PowerCurvePlotData
    sample_sizes = collect(sample_range)
    n_samples = length(sample_sizes)
    n_effects = length(effect_sizes)

    powers = zeros(n_samples, n_effects)

    for (j, effect) in enumerate(effect_sizes)
        for (i, n) in enumerate(sample_sizes)
            # Simplified power calculation
            z_alpha = quantile(Normal(), 1 - alpha/2)
            ncp = effect * sqrt(n)  # Non-centrality parameter
            powers[i, j] = 1 - cdf(Normal(), z_alpha - ncp) + cdf(Normal(), -z_alpha - ncp)
        end
    end

    return PowerCurvePlotData(sample_sizes, powers, effect_sizes, alpha, string(test))
end

"""
    export_power_curve_json(data::PowerCurvePlotData, filename::String)

Export power curve data to JSON.
"""
function export_power_curve_json(data::PowerCurvePlotData, filename::String)
    curves = []
    for (j, effect) in enumerate(data.effect_sizes)
        points = []
        for (i, n) in enumerate(data.sample_sizes)
            push!(points, Dict("n" => n, "power" => data.powers[i, j]))
        end
        push!(curves, Dict("effect_size" => effect, "points" => points))
    end

    result = Dict(
        "curves" => curves,
        "alpha" => data.alpha,
        "test_type" => data.test_type
    )

    open(filename, "w") do f
        JSON.print(f, result, 2)
    end
end

"""
    VariantEffectPlotData

Data for variant effect visualization.

# Fields
- `variant_ids::Vector{String}`: Variant identifiers
- `effects::Vector{Float64}`: Effect sizes
- `lower_ci::Vector{Float64}`: Lower CI
- `upper_ci::Vector{Float64}`: Upper CI
- `mafs::Vector{Float64}`: Minor allele frequencies
- `consequence::Vector{String}`: Functional consequences
"""
struct VariantEffectPlotData
    variant_ids::Vector{String}
    effects::Vector{Float64}
    lower_ci::Vector{Float64}
    upper_ci::Vector{Float64}
    mafs::Vector{Float64}
    consequence::Vector{String}
end

"""
    variant_effect_plot_data(variants::Vector{NamedTuple}) -> VariantEffectPlotData

Generate variant effect plot data.

# Arguments
- `variants`: Vector of variant results

# Returns
- VariantEffectPlotData
"""
function variant_effect_plot_data(variants::Vector{NamedTuple})::VariantEffectPlotData
    ids = String[]
    effects = Float64[]
    lower = Float64[]
    upper = Float64[]
    mafs = Float64[]
    consequences = String[]

    for v in variants
        push!(ids, string(get(v, :id, get(v, :variant_id, ""))))
        push!(effects, get(v, :effect, get(v, :beta, NaN)))

        se = get(v, :se, NaN)
        e = effects[end]
        push!(lower, isnan(se) ? NaN : e - 1.96 * se)
        push!(upper, isnan(se) ? NaN : e + 1.96 * se)

        push!(mafs, get(v, :maf, NaN))
        push!(consequences, string(get(v, :consequence, "")))
    end

    return VariantEffectPlotData(ids, effects, lower, upper, mafs, consequences)
end

"""
    export_variant_effect_json(data::VariantEffectPlotData, filename::String)

Export variant effect data to JSON.
"""
function export_variant_effect_json(data::VariantEffectPlotData, filename::String)
    variants = []
    for i in eachindex(data.variant_ids)
        push!(variants, Dict(
            "id" => data.variant_ids[i],
            "effect" => data.effects[i],
            "lower_ci" => data.lower_ci[i],
            "upper_ci" => data.upper_ci[i],
            "maf" => data.mafs[i],
            "consequence" => data.consequence[i]
        ))
    end

    open(filename, "w") do f
        JSON.print(f, Dict("variants" => variants), 2)
    end
end

"""
    MAFDistributionPlotData

Data for MAF distribution visualization.

# Fields
- `maf_bins::Vector{Float64}`: Bin centers
- `counts::Vector{Int}`: Variant counts per bin
- `cumulative::Vector{Float64}`: Cumulative proportion
"""
struct MAFDistributionPlotData
    maf_bins::Vector{Float64}
    counts::Vector{Int}
    cumulative::Vector{Float64}
end

"""
    maf_distribution_data(mafs::Vector{Float64}; n_bins::Int=50) -> MAFDistributionPlotData

Generate MAF distribution data.

# Arguments
- `mafs`: Minor allele frequencies
- `n_bins`: Number of bins

# Returns
- MAFDistributionPlotData
"""
function maf_distribution_data(mafs::Vector{Float64}; n_bins::Int=50)::MAFDistributionPlotData
    valid = filter(m -> !isnan(m) && m > 0 && m < 0.5, mafs)

    if isempty(valid)
        return MAFDistributionPlotData(Float64[], Int[], Float64[])
    end

    # Log-scale bins for rare variants
    bin_edges = 10.0 .^ range(log10(minimum(valid)), log10(0.5), length=n_bins+1)

    counts = zeros(Int, n_bins)
    for m in valid
        bin = searchsortedfirst(bin_edges, m) - 1
        if bin >= 1 && bin <= n_bins
            counts[bin] += 1
        end
    end

    # Bin centers (geometric mean)
    bin_centers = sqrt.(bin_edges[1:end-1] .* bin_edges[2:end])

    # Cumulative
    cumulative = cumsum(counts) ./ sum(counts)

    return MAFDistributionPlotData(bin_centers, counts, cumulative)
end

"""
    QCMetricsPlotData

Data for QC metrics visualization.

# Fields
- `metric_names::Vector{String}`: Metric names
- `values::Matrix{Float64}`: Values (samples × metrics)
- `thresholds::Vector{Float64}`: Threshold values
- `passed::Matrix{Bool}`: Pass/fail for each sample/metric
"""
struct QCMetricsPlotData
    metric_names::Vector{String}
    values::Matrix{Float64}
    thresholds::Vector{Float64}
    passed::Matrix{Bool}
end

"""
    qc_metrics_plot_data(qc_results::Vector{<:NamedTuple};
                         metrics::Vector{String}=["call_rate", "het_rate", "contamination"]) -> QCMetricsPlotData

Generate QC metrics plot data.

# Arguments
- `qc_results`: Vector of QC results
- `metrics`: Metrics to include

# Returns
- QCMetricsPlotData
"""
function qc_metrics_plot_data(qc_results::Vector{<:NamedTuple};
                              metrics::Vector{String}=["call_rate", "het_rate"])::QCMetricsPlotData
    n_samples = length(qc_results)
    n_metrics = length(metrics)

    values = zeros(n_samples, n_metrics)
    passed = trues(n_samples, n_metrics)

    for (i, result) in enumerate(qc_results)
        for (j, metric) in enumerate(metrics)
            val = get(result, Symbol(metric), NaN)
            values[i, j] = val
        end
    end

    # Default thresholds
    thresholds = Float64[]
    for metric in metrics
        if metric == "call_rate"
            push!(thresholds, 0.95)
        elseif metric == "het_rate"
            push!(thresholds, 0.3)
        else
            push!(thresholds, NaN)
        end
    end

    return QCMetricsPlotData(metrics, values, thresholds, passed)
end

"""
    export_plot_data(data::Union{ManhattanPlotData, QQPlotData, ForestPlotData,
                                  RegionalPlotData, PowerCurvePlotData},
                     filename::String)

Generic export function for plot data.

# Arguments
- `data`: Any plot data type
- `filename`: Output filename (extension determines format)
"""
function export_plot_data(data, filename::String)
    if endswith(filename, ".json")
        # Use type-specific JSON export
        if data isa ManhattanPlotData
            export_manhattan_json(data, filename)
        elseif data isa QQPlotData
            export_qq_json(data, filename)
        elseif data isa ForestPlotData
            export_forest_json(data, filename)
        elseif data isa RegionalPlotData
            export_regional_json(data, filename)
        elseif data isa PowerCurvePlotData
            export_power_curve_json(data, filename)
        else
            # Generic JSON export
            open(filename, "w") do f
                JSON.print(f, data, 2)
            end
        end
    elseif endswith(filename, ".tsv")
        if data isa ManhattanPlotData
            export_manhattan_tsv(data, filename)
        elseif data isa QQPlotData
            export_qq_tsv(data, filename)
        elseif data isa ForestPlotData
            export_forest_tsv(data, filename)
        elseif data isa RegionalPlotData
            export_regional_tsv(data, filename)
        else
            error("TSV export not implemented for this type")
        end
    else
        error("Unknown file format: $filename")
    end
end

"""
    create_results_report(results::Vector{<:NamedTuple};
                          output_dir::String="results",
                          prefix::String="analysis") -> Vector{String}

Create comprehensive results report with multiple visualizations.

# Arguments
- `results`: Analysis results
- `output_dir`: Output directory
- `prefix`: File prefix

# Returns
- Vector of created filenames
"""
function create_results_report(results::Vector{<:NamedTuple};
                               output_dir::String="results",
                               prefix::String="analysis")::Vector{String}
    mkpath(output_dir)
    files = String[]

    # Extract p-values
    pvalues = [get(r, :pvalue, NaN) for r in results]

    # Manhattan plot
    manhattan = manhattan_plot_data(results)
    manhattan_file = joinpath(output_dir, "$(prefix)_manhattan.json")
    export_manhattan_json(manhattan, manhattan_file)
    push!(files, manhattan_file)

    # QQ plot
    qq = qq_plot_data(pvalues)
    qq_file = joinpath(output_dir, "$(prefix)_qq.json")
    export_qq_json(qq, qq_file)
    push!(files, qq_file)

    # Summary TSV
    summary_file = joinpath(output_dir, "$(prefix)_summary.tsv")
    open(summary_file, "w") do f
        println(f, "metric\tvalue")
        println(f, "n_tests\t$(length(results))")
        println(f, "lambda_gc\t$(qq.lambda_gc)")
        println(f, "n_significant\t$(count(p -> !isnan(p) && p < 5e-8, pvalues))")
        println(f, "min_pvalue\t$(minimum(filter(!isnan, pvalues)))")
    end
    push!(files, summary_file)

    return files
end

"""
    comparison_plot_data(results1::Vector{<:NamedTuple},
                         results2::Vector{<:NamedTuple};
                         labels::Tuple{String, String}=("Analysis 1", "Analysis 2")) -> NamedTuple

Generate data for comparing two analyses.

# Arguments
- `results1`: First analysis results
- `results2`: Second analysis results
- `labels`: Labels for each analysis

# Returns
- NamedTuple with comparison data
"""
function comparison_plot_data(results1::Vector{<:NamedTuple},
                              results2::Vector{<:NamedTuple};
                              labels::Tuple{String, String}=("Analysis 1", "Analysis 2"))
    pvalues1 = [get(r, :pvalue, NaN) for r in results1]
    pvalues2 = [get(r, :pvalue, NaN) for r in results2]

    # QQ comparison
    qq1 = qq_plot_data(pvalues1)
    qq2 = qq_plot_data(pvalues2)

    # P-value correlation (if same variants)
    n = min(length(pvalues1), length(pvalues2))
    valid = .!isnan.(pvalues1[1:n]) .& .!isnan.(pvalues2[1:n])

    correlation = if sum(valid) > 10
        cor(-log10.(pvalues1[1:n][valid]), -log10.(pvalues2[1:n][valid]))
    else
        NaN
    end

    return (
        qq_data = Dict(labels[1] => qq1, labels[2] => qq2),
        lambda1 = qq1.lambda_gc,
        lambda2 = qq2.lambda_gc,
        correlation = correlation,
        n_sig1 = count(p -> !isnan(p) && p < 5e-8, pvalues1),
        n_sig2 = count(p -> !isnan(p) && p < 5e-8, pvalues2)
    )
end

