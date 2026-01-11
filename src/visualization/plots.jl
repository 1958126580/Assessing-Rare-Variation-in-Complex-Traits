# ==============================================================================
# Visualization Functions for Rare Variant Analysis
# ==============================================================================
#
# Functions for generating publication-quality plots for rare variant
# association studies.
#
# Based on: Standard GWAS/rare variant visualization conventions
# ==============================================================================

"""
    PlotData

Container for plot data that can be exported to various formats.

# Fields
- `plot_type::String`: Type of plot
- `data::Dict{String,Any}`: Plot data
- `title::String`: Plot title
- `xlabel::String`: X-axis label
- `ylabel::String`: Y-axis label
"""
struct PlotData
    plot_type::String
    data::Dict{String, Any}
    title::String
    xlabel::String
    ylabel::String
end

"""
    manhattan_plot_data(results::AnalysisResults;
                         genes::Union{Vector{GeneRegion}, Nothing}=nothing,
                         significance_threshold::Float64=5e-8,
                         suggestive_threshold::Float64=1e-5) -> PlotData

Prepare data for Manhattan plot.

# Arguments
- `results`: Analysis results
- `genes`: Gene information for coordinates
- `significance_threshold`: Genome-wide significance
- `suggestive_threshold`: Suggestive significance

# Returns
- `PlotData`: Data for Manhattan plot
"""
function manhattan_plot_data(results::AnalysisResults;
                              genes::Union{Vector{GeneRegion}, Nothing}=nothing,
                              significance_threshold::Float64=5e-8,
                              suggestive_threshold::Float64=1e-5)::PlotData
    # Create gene lookup
    gene_coords = Dict{String, Tuple{Int,Int}}()
    if genes !== nothing
        for g in genes
            chr_num = try
                parse(Int, replace(g.chromosome, "chr" => ""))
            catch
                g.chromosome == "X" ? 23 : (g.chromosome == "Y" ? 24 : 25)
            end
            gene_coords[g.gene_symbol] = (chr_num, div(g.start_pos + g.end_pos, 2))
        end
    end

    # Extract data
    chromosomes = Int[]
    positions = Int[]
    pvalues = Float64[]
    labels = String[]
    significant = Bool[]

    for r in results.results
        region_id = get_region_id(r)
        pval = get_pvalue(r)

        if isnan(pval) || pval <= 0
            continue
        end

        if haskey(gene_coords, region_id)
            chr, pos = gene_coords[region_id]
        else
            # Try to parse from region_id
            parts = split(region_id, ':')
            if length(parts) >= 2
                chr = try
                    parse(Int, replace(parts[1], "chr" => ""))
                catch
                    0
                end
                pos = try
                    parse(Int, parts[2])
                catch
                    0
                end
            else
                chr, pos = 0, length(pvalues) * 1000  # Spread out unknowns
            end
        end

        push!(chromosomes, chr)
        push!(positions, pos)
        push!(pvalues, pval)
        push!(labels, region_id)
        push!(significant, pval < significance_threshold)
    end

    # Compute cumulative positions for plot
    chr_lengths = Dict{Int, Int}()
    for (chr, pos) in zip(chromosomes, positions)
        chr_lengths[chr] = max(get(chr_lengths, chr, 0), pos)
    end

    chr_offsets = Dict{Int, Int}()
    offset = 0
    for chr in sort(collect(keys(chr_lengths)))
        chr_offsets[chr] = offset
        offset += chr_lengths[chr] + 10_000_000  # Gap between chromosomes
    end

    x_positions = [chr_offsets[chr] + pos for (chr, pos) in zip(chromosomes, positions)]
    y_values = [-log10(p) for p in pvalues]

    PlotData(
        "manhattan",
        Dict{String, Any}(
            "x" => x_positions,
            "y" => y_values,
            "chromosome" => chromosomes,
            "position" => positions,
            "pvalue" => pvalues,
            "label" => labels,
            "significant" => significant,
            "chr_offsets" => chr_offsets,
            "significance_line" => -log10(significance_threshold),
            "suggestive_line" => -log10(suggestive_threshold)
        ),
        "Manhattan Plot",
        "Genomic Position",
        "-log₁₀(P)"
    )
end

"""
    qq_plot_data(results::AnalysisResults) -> PlotData

Prepare data for QQ plot.

# Arguments
- `results`: Analysis results

# Returns
- `PlotData`: Data for QQ plot
"""
function qq_plot_data(results::AnalysisResults)::PlotData
    pvalues = [get_pvalue(r) for r in results.results]
    valid_pvalues = filter(p -> !isnan(p) && p > 0 && p <= 1, pvalues)
    sort!(valid_pvalues)

    n = length(valid_pvalues)

    if n == 0
        return PlotData("qq", Dict{String,Any}(), "QQ Plot", "", "")
    end

    # Expected p-values under null
    expected = [(i - 0.5) / n for i in 1:n]

    # Compute genomic inflation factor
    chi_sq_obs = [quantile(Chisq(1), 1 - p) for p in valid_pvalues]
    lambda_gc = median(chi_sq_obs) / quantile(Chisq(1), 0.5)

    # Confidence interval (under null)
    # For rank i, expected p follows Beta(i, n-i+1)
    ci_lower = Float64[]
    ci_upper = Float64[]
    for i in 1:n
        push!(ci_lower, quantile(Beta(i, n - i + 1), 0.025))
        push!(ci_upper, quantile(Beta(i, n - i + 1), 0.975))
    end

    PlotData(
        "qq",
        Dict{String, Any}(
            "expected" => [-log10(p) for p in expected],
            "observed" => [-log10(p) for p in valid_pvalues],
            "ci_lower" => [-log10(p) for p in ci_lower],
            "ci_upper" => [-log10(p) for p in ci_upper],
            "lambda_gc" => lambda_gc,
            "n_tests" => n
        ),
        "QQ Plot (λ = $(round(lambda_gc, digits=3)))",
        "Expected -log₁₀(P)",
        "Observed -log₁₀(P)"
    )
end

"""
    regional_plot_data(results::Vector{<:Union{BurdenResult, SKATResult}},
                        region::GeneRegion;
                        variants::Vector{VariantInfo}=VariantInfo[]) -> PlotData

Prepare data for regional association plot.

# Arguments
- `results`: Results for variants in region
- `region`: Gene region
- `variants`: Variant information

# Returns
- `PlotData`: Data for regional plot
"""
function regional_plot_data(results::Vector{<:Union{BurdenResult, SKATResult}},
                             region::GeneRegion;
                             variants::Vector{VariantInfo}=VariantInfo[])::PlotData
    positions = Int[]
    pvalues = Float64[]
    labels = String[]

    for r in results
        if r isa BurdenResult
            pval = r.pvalue
            vid = r.region_id
        else
            pval = r.pvalue
            vid = r.region_id
        end

        if isnan(pval) || pval <= 0
            continue
        end

        # Try to get position from variant ID
        parts = split(vid, ':')
        pos = if length(parts) >= 2
            tryparse(Int, parts[2])
        else
            nothing
        end

        if pos !== nothing
            push!(positions, pos)
            push!(pvalues, pval)
            push!(labels, vid)
        end
    end

    PlotData(
        "regional",
        Dict{String, Any}(
            "position" => positions,
            "pvalue" => [-log10(p) for p in pvalues],
            "label" => labels,
            "gene_start" => region.start_pos,
            "gene_end" => region.end_pos,
            "gene_name" => region.gene_symbol
        ),
        "Regional Plot: $(region.gene_symbol)",
        "Position (bp)",
        "-log₁₀(P)"
    )
end

"""
    forest_plot_data(meta_result::MetaAnalysisResult;
                      study_names::Vector{String}=String[]) -> PlotData

Prepare data for forest plot.

# Arguments
- `meta_result`: Meta-analysis result
- `study_names`: Names for individual studies

# Returns
- `PlotData`: Data for forest plot
"""
function forest_plot_data(meta_result::MetaAnalysisResult;
                           study_names::Vector{String}=String[])::PlotData
    n_studies = length(meta_result.study_betas)

    if n_studies == 0
        return PlotData("forest", Dict{String,Any}(), "Forest Plot", "", "")
    end

    # Study-level data
    betas = meta_result.study_betas
    ses = meta_result.study_ses

    # Confidence intervals
    ci_lower = betas .- 1.96 .* ses
    ci_upper = betas .+ 1.96 .* ses

    # Weights (inverse variance)
    weights = 1.0 ./ (ses.^2)
    weights_normalized = weights ./ sum(weights) .* 100

    # Names
    names = if isempty(study_names)
        ["Study $i" for i in 1:n_studies]
    else
        study_names
    end

    PlotData(
        "forest",
        Dict{String, Any}(
            "study_names" => names,
            "effect" => betas,
            "se" => ses,
            "ci_lower" => ci_lower,
            "ci_upper" => ci_upper,
            "weight" => weights_normalized,
            "combined_effect" => meta_result.beta_meta,
            "combined_se" => meta_result.se_meta,
            "combined_ci_lower" => meta_result.beta_meta - 1.96 * meta_result.se_meta,
            "combined_ci_upper" => meta_result.beta_meta + 1.96 * meta_result.se_meta,
            "i_squared" => meta_result.i_squared,
            "pvalue" => meta_result.pvalue
        ),
        "Forest Plot",
        "Effect Size (95% CI)",
        ""
    )
end

"""
    power_curve_plot_data(power_results::Vector{PowerResult}) -> PlotData

Prepare data for power curve plot.

# Arguments
- `power_results`: Power calculation results

# Returns
- `PlotData`: Data for power curve
"""
function power_curve_plot_data(power_results::Vector{PowerResult})::PlotData
    sample_sizes = [r.n_samples for r in power_results]
    powers = [r.power for r in power_results]
    test_type = isempty(power_results) ? "" : power_results[1].test_type

    PlotData(
        "power_curve",
        Dict{String, Any}(
            "sample_size" => sample_sizes,
            "power" => powers,
            "test_type" => test_type,
            "target_power" => 0.8
        ),
        "Power Curve: $test_type",
        "Sample Size",
        "Power"
    )
end

"""
    maf_spectrum_plot_data(mafs::Vector{Float64}) -> PlotData

Prepare data for MAF spectrum plot.

# Arguments
- `mafs`: Minor allele frequencies

# Returns
- `PlotData`: Data for MAF spectrum
"""
function maf_spectrum_plot_data(mafs::Vector{Float64})::PlotData
    valid_mafs = filter(m -> !isnan(m) && m > 0, mafs)

    if isempty(valid_mafs)
        return PlotData("maf_spectrum", Dict{String,Any}(), "", "", "")
    end

    # Histogram bins
    edges = [0.0, 0.001, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5]
    counts = zeros(Int, length(edges) - 1)

    for maf in valid_mafs
        for i in 1:(length(edges)-1)
            if edges[i] <= maf < edges[i+1]
                counts[i] += 1
                break
            end
        end
    end

    bin_labels = ["<0.1%", "0.1-0.5%", "0.5-1%", "1-2%", "2-5%", "5-10%", "10-20%", "20-50%"]

    PlotData(
        "maf_spectrum",
        Dict{String, Any}(
            "edges" => edges,
            "counts" => counts,
            "labels" => bin_labels,
            "n_variants" => length(valid_mafs)
        ),
        "MAF Spectrum",
        "Minor Allele Frequency",
        "Number of Variants"
    )
end

"""
    export_plot_data(plot::PlotData, filename::String; format::Symbol=:json)

Export plot data to file.

# Arguments
- `plot`: Plot data
- `filename`: Output file path
- `format`: Output format (:json, :tsv)
"""
function export_plot_data(plot::PlotData, filename::String; format::Symbol=:json)
    if format == :json
        output = Dict{String, Any}(
            "plot_type" => plot.plot_type,
            "title" => plot.title,
            "xlabel" => plot.xlabel,
            "ylabel" => plot.ylabel,
            "data" => plot.data
        )

        open(filename, "w") do io
            JSON.print(io, output, 2)
        end
    elseif format == :tsv
        # Export as tab-separated for easy import to R/Python
        open(filename, "w") do io
            # Header
            keys_order = sort(collect(keys(plot.data)))
            numeric_keys = filter(k -> plot.data[k] isa Vector, keys_order)

            if !isempty(numeric_keys)
                println(io, join(numeric_keys, '\t'))

                # Data rows
                n = length(plot.data[numeric_keys[1]])
                for i in 1:n
                    row = [string(plot.data[k][i]) for k in numeric_keys]
                    println(io, join(row, '\t'))
                end
            end
        end
    end
end

"""
    generate_all_plots(results::AnalysisResults, output_dir::String;
                        prefix::String="analysis",
                        genes::Union{Vector{GeneRegion}, Nothing}=nothing)

Generate all standard plots for an analysis.

# Arguments
- `results`: Analysis results
- `output_dir`: Output directory
- `prefix`: File prefix
- `genes`: Optional gene annotations
"""
function generate_all_plots(results::AnalysisResults, output_dir::String;
                             prefix::String="analysis",
                             genes::Union{Vector{GeneRegion}, Nothing}=nothing)
    mkpath(output_dir)

    # Manhattan plot
    manhattan = manhattan_plot_data(results, genes=genes)
    export_plot_data(manhattan, joinpath(output_dir, "$(prefix)_manhattan.json"))

    # QQ plot
    qq = qq_plot_data(results)
    export_plot_data(qq, joinpath(output_dir, "$(prefix)_qq.json"))

    @info "Generated plot data in $output_dir"
end

