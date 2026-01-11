# ==============================================================================
# Results Export Functions
# ==============================================================================
#
# This module provides functions for exporting analysis results to various
# formats including TSV, CSV, JSON, and R-compatible formats.
#
# Based on: Standard bioinformatics output formats
# ==============================================================================

"""
    export_results(results::AnalysisResults, filename::String; format::Symbol=:auto)

Export analysis results to file.

# Arguments
- `results`: AnalysisResults object
- `filename`: Output file path
- `format`: Output format (:tsv, :csv, :json, :rdata, :auto)

# Example
```julia
export_results(skat_results, "results.tsv")
export_results(meta_results, "results.json", format=:json)
```
"""
function export_results(results::AnalysisResults, filename::String;
                        format::Symbol=:auto)

    # Auto-detect format
    if format == :auto
        ext = lowercase(splitext(filename)[2])
        format = if ext == ".tsv"
            :tsv
        elseif ext == ".csv"
            :csv
        elseif ext == ".json"
            :json
        else
            :tsv
        end
    end

    if format == :tsv
        export_results_tsv(results, filename)
    elseif format == :csv
        export_results_csv(results, filename)
    elseif format == :json
        export_results_json(results, filename)
    else
        throw(ArgumentError("Unknown format: $format"))
    end
end

"""
    export_results_tsv(results::AnalysisResults, filename::String)

Export results to tab-separated file.
"""
function export_results_tsv(results::AnalysisResults, filename::String)
    open(filename, "w") do io
        # Determine columns based on result type
        if isempty(results.results)
            return
        end

        first_result = results.results[1]

        if first_result isa BurdenResult
            export_burden_results_tsv(io, results)
        elseif first_result isa SKATResult
            export_skat_results_tsv(io, results)
        elseif first_result isa MetaAnalysisResult
            export_meta_results_tsv(io, results)
        elseif first_result isa ACATResult
            export_acat_results_tsv(io, results)
        else
            export_generic_results_tsv(io, results)
        end
    end
end

function export_burden_results_tsv(io::IO, results::AnalysisResults)
    # Header
    println(io, join([
        "region_id", "test_name", "statistic", "pvalue", "beta", "se",
        "n_variants", "n_carriers", "n_samples", "maf_burden"
    ], '\t'))

    for r in results.results
        r isa BurdenResult || continue

        println(io, join([
            r.region_id,
            r.test_name,
            format_number(r.statistic),
            format_pvalue(r.pvalue),
            format_number(r.beta),
            format_number(r.se),
            r.n_variants,
            r.n_carriers,
            r.n_samples,
            format_number(r.maf_burden)
        ], '\t'))
    end
end

function export_skat_results_tsv(io::IO, results::AnalysisResults)
    # Header
    println(io, join([
        "region_id", "test_name", "Q_statistic", "pvalue", "rho",
        "pvalue_burden", "pvalue_skat", "n_variants", "n_samples", "kernel", "method"
    ], '\t'))

    for r in results.results
        r isa SKATResult || continue

        println(io, join([
            r.region_id,
            r.test_name,
            format_number(r.Q_statistic),
            format_pvalue(r.pvalue),
            format_number(r.rho),
            format_pvalue(r.pvalue_burden),
            format_pvalue(r.pvalue_skat),
            r.n_variants,
            r.n_samples,
            r.kernel,
            r.method
        ], '\t'))
    end
end

function export_meta_results_tsv(io::IO, results::AnalysisResults)
    # Header
    println(io, join([
        "region_id", "test_name", "statistic", "pvalue", "beta_meta", "se_meta",
        "n_studies", "n_variants", "n_samples_total", "i_squared", "q_pvalue"
    ], '\t'))

    for r in results.results
        r isa MetaAnalysisResult || continue

        println(io, join([
            r.region_id,
            r.test_name,
            format_number(r.statistic),
            format_pvalue(r.pvalue),
            format_number(r.beta_meta),
            format_number(r.se_meta),
            r.n_studies,
            r.n_variants,
            r.n_samples_total,
            format_number(r.i_squared),
            format_pvalue(r.q_pvalue)
        ], '\t'))
    end
end

function export_acat_results_tsv(io::IO, results::AnalysisResults)
    # Header
    println(io, join([
        "region_id", "test_name", "statistic", "pvalue",
        "n_components", "component_names", "component_pvalues"
    ], '\t'))

    for r in results.results
        r isa ACATResult || continue

        println(io, join([
            r.region_id,
            r.test_name,
            format_number(r.statistic),
            format_pvalue(r.pvalue),
            length(r.component_pvalues),
            join(r.component_names, ","),
            join([format_pvalue(p) for p in r.component_pvalues], ",")
        ], '\t'))
    end
end

function export_generic_results_tsv(io::IO, results::AnalysisResults)
    # Header
    println(io, join([
        "region_id", "test_name", "statistic", "pvalue", "n_variants", "n_samples"
    ], '\t'))

    for r in results.results
        println(io, join([
            get_region_id(r),
            get_test_name(r),
            format_number(get_statistic(r)),
            format_pvalue(get_pvalue(r)),
            r isa TestResult ? r.n_variants : 0,
            r isa TestResult ? r.n_samples : 0
        ], '\t'))
    end
end

"""
    export_results_csv(results::AnalysisResults, filename::String)

Export results to comma-separated file.
"""
function export_results_csv(results::AnalysisResults, filename::String)
    df = to_dataframe(results)
    CSV.write(filename, df)
end

"""
    export_results_json(results::AnalysisResults, filename::String)

Export results to JSON format.
"""
function export_results_json(results::AnalysisResults, filename::String)
    output = Dict{String,Any}(
        "analysis_name" => results.analysis_name,
        "timestamp" => string(results.timestamp),
        "summary" => results.summary,
        "parameters" => results.parameters,
        "results" => [result_to_dict(r) for r in results.results]
    )

    open(filename, "w") do io
        JSON.print(io, output, 2)
    end
end

"""
    result_to_dict(result::AbstractResult) -> Dict{String,Any}

Convert a result object to dictionary for JSON export.
"""
function result_to_dict(r::TestResult)::Dict{String,Any}
    Dict{String,Any}(
        "type" => "TestResult",
        "test_name" => r.test_name,
        "region_id" => r.region_id,
        "statistic" => r.statistic,
        "pvalue" => r.pvalue,
        "n_variants" => r.n_variants,
        "n_samples" => r.n_samples,
        "parameters" => r.parameters,
        "diagnostics" => r.diagnostics
    )
end

function result_to_dict(r::BurdenResult)::Dict{String,Any}
    Dict{String,Any}(
        "type" => "BurdenResult",
        "test_name" => r.test_name,
        "region_id" => r.region_id,
        "statistic" => r.statistic,
        "pvalue" => r.pvalue,
        "beta" => r.beta,
        "se" => r.se,
        "n_variants" => r.n_variants,
        "n_carriers" => r.n_carriers,
        "n_samples" => r.n_samples,
        "maf_burden" => r.maf_burden,
        "parameters" => r.parameters
    )
end

function result_to_dict(r::SKATResult)::Dict{String,Any}
    Dict{String,Any}(
        "type" => "SKATResult",
        "test_name" => r.test_name,
        "region_id" => r.region_id,
        "Q_statistic" => r.Q_statistic,
        "pvalue" => r.pvalue,
        "rho" => r.rho,
        "pvalue_burden" => r.pvalue_burden,
        "pvalue_skat" => r.pvalue_skat,
        "n_variants" => r.n_variants,
        "n_samples" => r.n_samples,
        "kernel" => r.kernel,
        "method" => r.method,
        "parameters" => r.parameters
    )
end

function result_to_dict(r::MetaAnalysisResult)::Dict{String,Any}
    Dict{String,Any}(
        "type" => "MetaAnalysisResult",
        "test_name" => r.test_name,
        "region_id" => r.region_id,
        "statistic" => r.statistic,
        "pvalue" => r.pvalue,
        "beta_meta" => r.beta_meta,
        "se_meta" => r.se_meta,
        "n_studies" => r.n_studies,
        "n_variants" => r.n_variants,
        "n_samples_total" => r.n_samples_total,
        "i_squared" => r.i_squared,
        "q_statistic" => r.q_statistic,
        "q_pvalue" => r.q_pvalue,
        "parameters" => r.parameters
    )
end

function result_to_dict(r::ACATResult)::Dict{String,Any}
    Dict{String,Any}(
        "type" => "ACATResult",
        "test_name" => r.test_name,
        "region_id" => r.region_id,
        "statistic" => r.statistic,
        "pvalue" => r.pvalue,
        "component_pvalues" => r.component_pvalues,
        "component_weights" => r.component_weights,
        "component_names" => r.component_names,
        "parameters" => r.parameters
    )
end

"""
    export_summary(results::AnalysisResults, filename::String)

Export analysis summary to text file.
"""
function export_summary(results::AnalysisResults, filename::String)
    open(filename, "w") do io
        summary(io, results)
    end
end

"""
    export_for_manhattan(results::AnalysisResults, filename::String;
                         genes::Union{Vector{GeneRegion}, Nothing}=nothing)

Export results in format suitable for Manhattan plot.

# Output Columns
- CHR: Chromosome number
- BP: Base pair position
- SNP/GENE: Identifier
- P: P-value
"""
function export_for_manhattan(results::AnalysisResults, filename::String;
                               genes::Union{Vector{GeneRegion}, Nothing}=nothing)
    # Create gene lookup if provided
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

    open(filename, "w") do io
        println(io, "CHR\tBP\tSNP\tP")

        for r in results.results
            region_id = get_region_id(r)
            pval = get_pvalue(r)

            if haskey(gene_coords, region_id)
                chr, pos = gene_coords[region_id]
            else
                # Try to parse from region_id if it looks like chr:pos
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
                    chr, pos = 0, 0
                end
            end

            println(io, "$chr\t$pos\t$region_id\t$(format_pvalue(pval))")
        end
    end
end

"""
    export_for_qq(results::AnalysisResults, filename::String)

Export p-values for QQ plot.
"""
function export_for_qq(results::AnalysisResults, filename::String)
    pvalues = [get_pvalue(r) for r in results.results]
    valid_pvalues = filter(p -> !isnan(p) && p > 0, pvalues)
    sort!(valid_pvalues)

    n = length(valid_pvalues)
    expected = [(i - 0.5) / n for i in 1:n]

    open(filename, "w") do io
        println(io, "expected\tobserved")
        for (exp, obs) in zip(expected, valid_pvalues)
            println(io, "$exp\t$obs")
        end
    end
end

# ==============================================================================
# Formatting Utilities
# ==============================================================================

"""
    format_number(x::Float64; digits::Int=6) -> String

Format a number for output, handling NaN and special values.
"""
function format_number(x::Float64; digits::Int=6)::String
    isnan(x) && return "NA"
    isinf(x) && return x > 0 ? "Inf" : "-Inf"
    return string(round(x, digits=digits))
end

"""
    format_pvalue(p::Float64) -> String

Format a p-value for output.
"""
function format_pvalue(p::Float64)::String
    isnan(p) && return "NA"
    p < 0 && return "NA"
    p > 1 && return "NA"

    if p < 1e-300
        return "< 1e-300"
    elseif p < 1e-10
        return @sprintf("%.2e", p)
    elseif p < 0.001
        return @sprintf("%.4e", p)
    else
        return @sprintf("%.6f", p)
    end
end

"""
    create_results_report(results::AnalysisResults;
                          output_dir::String="results",
                          prefix::String="analysis") -> Vector{String}

Generate a complete results report package.

# Returns
- Vector of generated file paths
"""
function create_results_report(results::AnalysisResults;
                                output_dir::String="results",
                                prefix::String="analysis")::Vector{String}

    # Create output directory
    mkpath(output_dir)

    generated_files = String[]

    # Main results file
    main_file = joinpath(output_dir, "$(prefix)_results.tsv")
    export_results(results, main_file)
    push!(generated_files, main_file)

    # JSON format
    json_file = joinpath(output_dir, "$(prefix)_results.json")
    export_results_json(results, json_file)
    push!(generated_files, json_file)

    # Summary
    summary_file = joinpath(output_dir, "$(prefix)_summary.txt")
    export_summary(results, summary_file)
    push!(generated_files, summary_file)

    # Manhattan plot data
    manhattan_file = joinpath(output_dir, "$(prefix)_manhattan.tsv")
    export_for_manhattan(results, manhattan_file)
    push!(generated_files, manhattan_file)

    # QQ plot data
    qq_file = joinpath(output_dir, "$(prefix)_qq.tsv")
    export_for_qq(results, qq_file)
    push!(generated_files, qq_file)

    # Top hits
    top_file = joinpath(output_dir, "$(prefix)_top_hits.tsv")
    top_hits = top_results(results, 100)
    if !isempty(top_hits)
        top_results_obj = AnalysisResults(
            analysis_name = "$(results.analysis_name)_top100",
            results = top_hits,
            parameters = results.parameters
        )
        export_results(top_results_obj, top_file)
        push!(generated_files, top_file)
    end

    @info "Generated $(length(generated_files)) result files in $output_dir"

    return generated_files
end
