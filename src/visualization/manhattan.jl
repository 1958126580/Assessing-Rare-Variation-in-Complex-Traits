# ==============================================================================
# Manhattan Plot Generation
# ==============================================================================
#
# Methods for generating Manhattan plot data from association results.
#
# Based on: Zeggini & Morris, Chapter 11 - Results Presentation
# ==============================================================================

"""
    ManhattanPlotData

Data for generating a Manhattan plot.

# Fields
- `chromosomes::Vector{String}`: Chromosome labels
- `positions::Vector{Int}`: Genomic positions
- `pvalues::Vector{Float64}`: -log10 p-values
- `gene_names::Vector{String}`: Gene names (if available)
- `colors::Vector{Int}`: Color index per point
- `significance_threshold::Float64`: Significance threshold (-log10)
- `suggestive_threshold::Float64`: Suggestive threshold (-log10)
"""
struct ManhattanPlotData
    chromosomes::Vector{String}
    positions::Vector{Int}
    pvalues::Vector{Float64}
    gene_names::Vector{String}
    colors::Vector{Int}
    significance_threshold::Float64
    suggestive_threshold::Float64
end

"""
    manhattan_plot_data(results::Vector{<:NamedTuple};
                        significance::Float64=5e-8,
                        suggestive::Float64=1e-5) -> ManhattanPlotData

Prepare Manhattan plot data from association results.

# Arguments
- `results`: Vector of result tuples with chr, pos, pvalue fields
- `significance`: Genome-wide significance threshold
- `suggestive`: Suggestive significance threshold

# Returns
- ManhattanPlotData for plotting
"""
function manhattan_plot_data(results::Vector{<:NamedTuple};
                             significance::Float64=5e-8,
                             suggestive::Float64=1e-5)::ManhattanPlotData
    n = length(results)

    chromosomes = String[]
    positions = Int[]
    pvalues = Float64[]
    gene_names = String[]
    colors = Int[]

    chr_order = ["1", "2", "3", "4", "5", "6", "7", "8", "9", "10",
                 "11", "12", "13", "14", "15", "16", "17", "18", "19",
                 "20", "21", "22", "X", "Y"]

    for r in results
        chr = string(get(r, :chr, get(r, :chromosome, "1")))
        chr = replace(chr, "chr" => "")

        pos = get(r, :pos, get(r, :position, 0))
        pval = get(r, :pvalue, get(r, :p, NaN))
        gene = get(r, :gene, get(r, :gene_name, ""))

        if !isnan(pval) && pval > 0
            push!(chromosomes, chr)
            push!(positions, pos)
            push!(pvalues, -log10(pval))
            push!(gene_names, string(gene))

            # Alternate colors by chromosome
            chr_idx = findfirst(==(chr), chr_order)
            color = chr_idx === nothing ? 1 : (chr_idx % 2) + 1
            push!(colors, color)
        end
    end

    sig_threshold = -log10(significance)
    sug_threshold = -log10(suggestive)

    return ManhattanPlotData(chromosomes, positions, pvalues, gene_names,
                            colors, sig_threshold, sug_threshold)
end

"""
    manhattan_plot_data(chrs::Vector{String}, positions::Vector{Int},
                        pvalues::Vector{Float64};
                        gene_names::Vector{String}=String[],
                        significance::Float64=5e-8,
                        suggestive::Float64=1e-5) -> ManhattanPlotData

Create Manhattan plot data from arrays.

# Arguments
- `chrs`: Chromosome labels
- `positions`: Positions
- `pvalues`: P-values (not log-transformed)
- `gene_names`: Optional gene names
- `significance`: Significance threshold
- `suggestive`: Suggestive threshold

# Returns
- ManhattanPlotData
"""
function manhattan_plot_data(chrs::Vector{String}, positions::Vector{Int},
                             pvalues::Vector{Float64};
                             gene_names::Vector{String}=String[],
                             significance::Float64=5e-8,
                             suggestive::Float64=1e-5)::ManhattanPlotData
    n = length(pvalues)

    if isempty(gene_names)
        gene_names = fill("", n)
    end

    # Transform p-values
    log_pvalues = Float64[]
    for p in pvalues
        if !isnan(p) && p > 0
            push!(log_pvalues, -log10(p))
        else
            push!(log_pvalues, NaN)
        end
    end

    # Assign colors by chromosome
    chr_order = ["1", "2", "3", "4", "5", "6", "7", "8", "9", "10",
                 "11", "12", "13", "14", "15", "16", "17", "18", "19",
                 "20", "21", "22", "X", "Y"]

    colors = Int[]
    for chr in chrs
        chr_clean = replace(chr, "chr" => "")
        idx = findfirst(==(chr_clean), chr_order)
        push!(colors, idx === nothing ? 1 : (idx % 2) + 1)
    end

    return ManhattanPlotData(
        chrs, positions, log_pvalues, gene_names, colors,
        -log10(significance), -log10(suggestive)
    )
end

"""
    compute_cumulative_positions(data::ManhattanPlotData) -> Vector{Float64}

Compute cumulative positions for Manhattan plot x-axis.

# Arguments
- `data`: Manhattan plot data

# Returns
- Cumulative positions across all chromosomes
"""
function compute_cumulative_positions(data::ManhattanPlotData)::Vector{Float64}
    chr_order = ["1", "2", "3", "4", "5", "6", "7", "8", "9", "10",
                 "11", "12", "13", "14", "15", "16", "17", "18", "19",
                 "20", "21", "22", "X", "Y"]

    # Compute chromosome lengths (approximate from data)
    chr_max = Dict{String, Int}()
    for (chr, pos) in zip(data.chromosomes, data.positions)
        chr_clean = replace(chr, "chr" => "")
        chr_max[chr_clean] = max(get(chr_max, chr_clean, 0), pos)
    end

    # Cumulative offset per chromosome
    chr_offset = Dict{String, Float64}()
    cumulative = 0.0
    gap = 1e7  # Gap between chromosomes

    for chr in chr_order
        chr_offset[chr] = cumulative
        if haskey(chr_max, chr)
            cumulative += chr_max[chr] + gap
        end
    end

    # Compute cumulative positions
    cum_positions = Float64[]
    for (chr, pos) in zip(data.chromosomes, data.positions)
        chr_clean = replace(chr, "chr" => "")
        offset = get(chr_offset, chr_clean, 0.0)
        push!(cum_positions, offset + pos)
    end

    return cum_positions
end

"""
    get_significant_hits(data::ManhattanPlotData;
                         threshold::Float64=0.0) -> Vector{NamedTuple}

Extract significant hits from Manhattan plot data.

# Arguments
- `data`: Manhattan plot data
- `threshold`: -log10(p) threshold (default: use significance threshold)

# Returns
- Vector of significant hits
"""
function get_significant_hits(data::ManhattanPlotData;
                              threshold::Float64=0.0)::Vector{NamedTuple}
    if threshold == 0.0
        threshold = data.significance_threshold
    end

    hits = NamedTuple[]

    for i in eachindex(data.pvalues)
        if !isnan(data.pvalues[i]) && data.pvalues[i] >= threshold
            push!(hits, (
                chromosome = data.chromosomes[i],
                position = data.positions[i],
                neglog10p = data.pvalues[i],
                pvalue = 10^(-data.pvalues[i]),
                gene = data.gene_names[i]
            ))
        end
    end

    # Sort by significance
    sort!(hits, by=x -> x.neglog10p, rev=true)

    return hits
end

"""
    export_manhattan_json(data::ManhattanPlotData, filename::String)

Export Manhattan plot data to JSON for web visualization.

# Arguments
- `data`: Manhattan plot data
- `filename`: Output filename
"""
function export_manhattan_json(data::ManhattanPlotData, filename::String)
    cum_pos = compute_cumulative_positions(data)

    points = []
    for i in eachindex(data.pvalues)
        if !isnan(data.pvalues[i])
            push!(points, Dict(
                "chr" => data.chromosomes[i],
                "pos" => data.positions[i],
                "x" => cum_pos[i],
                "y" => data.pvalues[i],
                "gene" => data.gene_names[i],
                "color" => data.colors[i]
            ))
        end
    end

    result = Dict(
        "points" => points,
        "significance_threshold" => data.significance_threshold,
        "suggestive_threshold" => data.suggestive_threshold,
        "significant_hits" => get_significant_hits(data)
    )

    open(filename, "w") do f
        JSON.print(f, result, 2)
    end
end

"""
    export_manhattan_tsv(data::ManhattanPlotData, filename::String)

Export Manhattan plot data to TSV format.

# Arguments
- `data`: Manhattan plot data
- `filename`: Output filename
"""
function export_manhattan_tsv(data::ManhattanPlotData, filename::String)
    cum_pos = compute_cumulative_positions(data)

    open(filename, "w") do f
        println(f, "chromosome\tposition\tcumulative_position\tneglog10_pvalue\tgene")

        for i in eachindex(data.pvalues)
            if !isnan(data.pvalues[i])
                println(f, "$(data.chromosomes[i])\t$(data.positions[i])\t$(cum_pos[i])\t$(data.pvalues[i])\t$(data.gene_names[i])")
            end
        end
    end
end

"""
    thin_manhattan_data(data::ManhattanPlotData; max_points::Int=50000) -> ManhattanPlotData

Thin Manhattan plot data for visualization.

# Arguments
- `data`: Full Manhattan plot data
- `max_points`: Maximum number of points to retain

# Returns
- Thinned ManhattanPlotData
"""
function thin_manhattan_data(data::ManhattanPlotData; max_points::Int=50000)::ManhattanPlotData
    n = length(data.pvalues)

    if n <= max_points
        return data
    end

    # Always keep significant and suggestive hits
    keep = falses(n)
    for i in 1:n
        if !isnan(data.pvalues[i]) && data.pvalues[i] >= data.suggestive_threshold
            keep[i] = true
        end
    end

    # Sample remaining points
    n_remaining = max_points - sum(keep)
    non_sig_idx = findall(.!keep .& .!isnan.(data.pvalues))

    if n_remaining > 0 && !isempty(non_sig_idx)
        sample_idx = non_sig_idx[randperm(length(non_sig_idx))[1:min(n_remaining, length(non_sig_idx))]]
        keep[sample_idx] .= true
    end

    idx = findall(keep)

    return ManhattanPlotData(
        data.chromosomes[idx],
        data.positions[idx],
        data.pvalues[idx],
        data.gene_names[idx],
        data.colors[idx],
        data.significance_threshold,
        data.suggestive_threshold
    )
end

"""
    manhattan_summary(data::ManhattanPlotData) -> Dict{String, Any}

Summarize Manhattan plot data.

# Arguments
- `data`: Manhattan plot data

# Returns
- Summary statistics
"""
function manhattan_summary(data::ManhattanPlotData)::Dict{String, Any}
    valid_pvalues = filter(!isnan, data.pvalues)

    n_significant = count(p -> p >= data.significance_threshold, valid_pvalues)
    n_suggestive = count(p -> p >= data.suggestive_threshold && p < data.significance_threshold, valid_pvalues)

    top_hit = isempty(valid_pvalues) ? NaN : maximum(valid_pvalues)
    top_idx = argmax(data.pvalues)

    return Dict{String, Any}(
        "n_variants" => length(valid_pvalues),
        "n_significant" => n_significant,
        "n_suggestive" => n_suggestive,
        "top_neglog10p" => top_hit,
        "top_pvalue" => isnan(top_hit) ? NaN : 10^(-top_hit),
        "top_chromosome" => isnan(top_hit) ? "" : data.chromosomes[top_idx],
        "top_position" => isnan(top_hit) ? 0 : data.positions[top_idx],
        "top_gene" => isnan(top_hit) ? "" : data.gene_names[top_idx],
        "chromosomes_with_hits" => unique(data.chromosomes[data.pvalues .>= data.significance_threshold])
    )
end

