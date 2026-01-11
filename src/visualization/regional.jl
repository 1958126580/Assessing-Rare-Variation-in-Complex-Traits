# ==============================================================================
# Regional Association Plots
# ==============================================================================
#
# Methods for generating regional (LocusZoom-style) plot data.
#
# Based on: Zeggini & Morris, Chapter 11 - Results Presentation
# ==============================================================================

"""
    RegionalPlotData

Data for generating a regional association plot.

# Fields
- `positions::Vector{Int}`: Variant positions
- `pvalues::Vector{Float64}`: -log10 p-values
- `ld_colors::Vector{Float64}`: LD (r²) with lead variant
- `variant_ids::Vector{String}`: Variant identifiers
- `gene_tracks::Vector{NamedTuple}`: Gene annotation tracks
- `lead_position::Int`: Position of lead variant
- `region_start::Int`: Region start position
- `region_end::Int`: Region end position
- `chromosome::String`: Chromosome
"""
struct RegionalPlotData
    positions::Vector{Int}
    pvalues::Vector{Float64}
    ld_colors::Vector{Float64}
    variant_ids::Vector{String}
    gene_tracks::Vector{NamedTuple}
    lead_position::Int
    region_start::Int
    region_end::Int
    chromosome::String
end

"""
    regional_plot_data(chr::String, start::Int, stop::Int,
                       positions::Vector{Int}, pvalues::Vector{Float64};
                       ld_matrix::Matrix{Float64}=Matrix{Float64}(undef, 0, 0),
                       variant_ids::Vector{String}=String[],
                       genes::Vector{NamedTuple}=NamedTuple[]) -> RegionalPlotData

Generate regional plot data.

# Arguments
- `chr`: Chromosome
- `start`: Region start
- `stop`: Region end
- `positions`: Variant positions
- `pvalues`: P-values (not log-transformed)
- `ld_matrix`: LD matrix (optional)
- `variant_ids`: Variant identifiers
- `genes`: Gene annotations

# Returns
- RegionalPlotData
"""
function regional_plot_data(chr::String, start::Int, stop::Int,
                            positions::Vector{Int}, pvalues::Vector{Float64};
                            ld_matrix::Matrix{Float64}=Matrix{Float64}(undef, 0, 0),
                            variant_ids::Vector{String}=String[],
                            genes::Vector{NamedTuple}=NamedTuple[])::RegionalPlotData
    # Filter to region
    in_region = (positions .>= start) .& (positions .<= stop)
    reg_positions = positions[in_region]
    reg_pvalues = pvalues[in_region]

    if isempty(variant_ids)
        reg_variant_ids = ["var_$i" for i in 1:sum(in_region)]
    else
        reg_variant_ids = variant_ids[in_region]
    end

    # Transform p-values
    log_pvalues = Float64[]
    for p in reg_pvalues
        if !isnan(p) && p > 0
            push!(log_pvalues, -log10(p))
        else
            push!(log_pvalues, NaN)
        end
    end

    # Find lead variant
    valid_idx = findall(!isnan, log_pvalues)
    if isempty(valid_idx)
        lead_idx = 1
    else
        lead_idx = valid_idx[argmax(log_pvalues[valid_idx])]
    end
    lead_position = reg_positions[lead_idx]

    # LD colors
    n_variants = length(reg_positions)
    ld_colors = fill(0.0, n_variants)

    if !isempty(ld_matrix) && size(ld_matrix, 1) == sum(in_region)
        ld_with_lead = ld_matrix[lead_idx, :]
        ld_colors = abs.(ld_with_lead)  # r² values
    end

    # Filter gene tracks to region
    gene_tracks = NamedTuple[]
    for gene in genes
        gene_start = get(gene, :start, 0)
        gene_end = get(gene, :stop, get(gene, :end, 0))

        if gene_end >= start && gene_start <= stop
            push!(gene_tracks, gene)
        end
    end

    return RegionalPlotData(
        reg_positions, log_pvalues, ld_colors, reg_variant_ids,
        gene_tracks, lead_position, start, stop, chr
    )
end

"""
    compute_ld_matrix(G::Matrix{Float64}) -> Matrix{Float64}

Compute LD (r²) matrix from genotype data.

# Arguments
- `G`: Genotype matrix (samples × variants)

# Returns
- LD matrix (variants × variants)
"""
function compute_ld_matrix(G::Matrix{Float64})::Matrix{Float64}
    n_samples, n_variants = size(G)
    ld = zeros(n_variants, n_variants)

    # Impute missing and standardize
    G_std = copy(G)
    for j in 1:n_variants
        col = G_std[:, j]
        valid = .!isnan.(col)
        if any(valid)
            μ = mean(col[valid])
            σ = std(col[valid])
            G_std[.!valid, j] .= μ
            if σ > 0
                G_std[:, j] = (G_std[:, j] .- μ) ./ σ
            else
                G_std[:, j] .= 0
            end
        else
            G_std[:, j] .= 0
        end
    end

    # Correlation matrix = LD
    ld = (G_std' * G_std) / n_samples

    return ld .^ 2  # r² values
end

"""
    expand_region(chr::String, position::Int; flank::Int=500000) -> Tuple{Int, Int}

Expand a position to a region for plotting.

# Arguments
- `chr`: Chromosome
- `position`: Center position
- `flank`: Flanking distance in bp

# Returns
- Tuple of (start, end) positions
"""
function expand_region(chr::String, position::Int; flank::Int=500000)::Tuple{Int, Int}
    start = max(1, position - flank)
    stop = position + flank
    return (start, stop)
end

"""
    export_regional_json(data::RegionalPlotData, filename::String)

Export regional plot data to JSON.

# Arguments
- `data`: Regional plot data
- `filename`: Output filename
"""
function export_regional_json(data::RegionalPlotData, filename::String)
    variants = []
    for i in eachindex(data.positions)
        if !isnan(data.pvalues[i])
            push!(variants, Dict(
                "position" => data.positions[i],
                "neglog10p" => data.pvalues[i],
                "ld" => data.ld_colors[i],
                "id" => data.variant_ids[i]
            ))
        end
    end

    genes = []
    for gene in data.gene_tracks
        push!(genes, Dict(
            "name" => get(gene, :name, ""),
            "start" => get(gene, :start, 0),
            "end" => get(gene, :stop, get(gene, :end, 0)),
            "strand" => get(gene, :strand, "+")
        ))
    end

    result = Dict(
        "chromosome" => data.chromosome,
        "region_start" => data.region_start,
        "region_end" => data.region_end,
        "lead_position" => data.lead_position,
        "variants" => variants,
        "genes" => genes
    )

    open(filename, "w") do f
        JSON.print(f, result, 2)
    end
end

"""
    export_regional_tsv(data::RegionalPlotData, filename::String)

Export regional plot data to TSV.

# Arguments
- `data`: Regional plot data
- `filename`: Output filename
"""
function export_regional_tsv(data::RegionalPlotData, filename::String)
    open(filename, "w") do f
        println(f, "variant_id\tposition\tneglog10_pvalue\tld_r2")

        for i in eachindex(data.positions)
            if !isnan(data.pvalues[i])
                println(f, "$(data.variant_ids[i])\t$(data.positions[i])\t$(data.pvalues[i])\t$(data.ld_colors[i])")
            end
        end
    end
end

"""
    get_ld_category(r2::Float64) -> String

Get LD category for color coding.

# Arguments
- `r2`: LD r² value

# Returns
- Category string for coloring
"""
function get_ld_category(r2::Float64)::String
    if isnan(r2)
        return "unknown"
    elseif r2 >= 0.8
        return "high"  # Red
    elseif r2 >= 0.6
        return "medium_high"  # Orange
    elseif r2 >= 0.4
        return "medium"  # Yellow
    elseif r2 >= 0.2
        return "low"  # Light blue
    else
        return "very_low"  # Dark blue
    end
end

"""
    identify_independent_signals(data::RegionalPlotData;
                                 threshold::Float64=5e-8,
                                 ld_threshold::Float64=0.1) -> Vector{Int}

Identify independent association signals in a region.

# Arguments
- `data`: Regional plot data
- `threshold`: Significance threshold
- `ld_threshold`: LD threshold for independence

# Returns
- Indices of independent signals
"""
function identify_independent_signals(data::RegionalPlotData;
                                      threshold::Float64=5e-8,
                                      ld_threshold::Float64=0.1)::Vector{Int}
    log_threshold = -log10(threshold)

    # Find significant variants
    significant = findall(p -> !isnan(p) && p >= log_threshold, data.pvalues)

    if isempty(significant)
        return Int[]
    end

    # Greedily select independent signals
    selected = Int[]

    # Sort by significance
    sorted_sig = sort(significant, by=i -> data.pvalues[i], rev=true)

    for idx in sorted_sig
        # Check if independent from already selected
        is_independent = true
        for sel_idx in selected
            if data.ld_colors[idx] > ld_threshold  # Assumes LD to lead; simplified
                is_independent = false
                break
            end
        end

        if is_independent
            push!(selected, idx)
        end
    end

    return selected
end

"""
    regional_summary(data::RegionalPlotData) -> Dict{String, Any}

Summarize regional plot data.

# Arguments
- `data`: Regional plot data

# Returns
- Summary statistics
"""
function regional_summary(data::RegionalPlotData)::Dict{String, Any}
    valid_pvalues = filter(!isnan, data.pvalues)

    n_significant = count(p -> p >= 7.3, valid_pvalues)  # -log10(5e-8)
    n_suggestive = count(p -> p >= 5 && p < 7.3, valid_pvalues)

    top_pvalue = isempty(valid_pvalues) ? NaN : maximum(valid_pvalues)

    return Dict{String, Any}(
        "chromosome" => data.chromosome,
        "region" => "$(data.region_start)-$(data.region_end)",
        "region_size" => data.region_end - data.region_start,
        "n_variants" => length(valid_pvalues),
        "n_significant" => n_significant,
        "n_suggestive" => n_suggestive,
        "lead_position" => data.lead_position,
        "top_neglog10p" => top_pvalue,
        "n_genes" => length(data.gene_tracks)
    )
end

"""
    create_regional_plots_for_hits(hits::Vector{NamedTuple},
                                    genotypes::Matrix{Float64},
                                    positions::Vector{Int},
                                    pvalues::Vector{Float64};
                                    flank::Int=500000) -> Vector{RegionalPlotData}

Create regional plots for all significant hits.

# Arguments
- `hits`: Significant hit positions
- `genotypes`: Full genotype matrix
- `positions`: All variant positions
- `pvalues`: All p-values
- `flank`: Flanking region size

# Returns
- Vector of RegionalPlotData
"""
function create_regional_plots_for_hits(hits::Vector{NamedTuple},
                                        genotypes::Matrix{Float64},
                                        positions::Vector{Int},
                                        pvalues::Vector{Float64};
                                        flank::Int=500000)::Vector{RegionalPlotData}
    plots = RegionalPlotData[]

    for hit in hits
        chr = string(get(hit, :chromosome, "1"))
        pos = get(hit, :position, 0)

        start, stop = expand_region(chr, pos, flank=flank)

        # Get variants in region
        in_region = (positions .>= start) .& (positions .<= stop)
        G_region = genotypes[:, in_region]

        # Compute LD matrix
        ld = compute_ld_matrix(G_region)

        plot_data = regional_plot_data(chr, start, stop,
                                       positions, pvalues,
                                       ld_matrix=ld)
        push!(plots, plot_data)
    end

    return plots
end

