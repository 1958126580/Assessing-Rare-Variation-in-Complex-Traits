# ==============================================================================
# Region File I/O
# ==============================================================================
#
# This module provides functions for reading genomic region definitions
# from BED, GFF/GTF, and gene annotation files.
#
# Based on: Zeggini & Morris, Chapter 5 - Gene-Based Testing
# ==============================================================================

"""
    load_bed_regions(filename::String; header::Bool=false) -> Vector{GenomicRegion}

Load genomic regions from a BED file.

# Arguments
- `filename`: Path to BED file (3-12 columns supported)
- `header`: Whether file has a header line (default: false)

# BED Format
- Column 1: Chromosome
- Column 2: Start position (0-based)
- Column 3: End position
- Column 4: Name (optional)
- Column 5: Score (optional)
- Column 6: Strand (optional)

# Returns
- Vector of GenomicRegion objects

# Example
```julia
regions = load_bed_regions("exons.bed")
```
"""
function load_bed_regions(filename::String; header::Bool=false)::Vector{GenomicRegion}
    regions = GenomicRegion[]

    open(filename, "r") do io
        line_num = 0

        for line in eachline(io)
            line_num += 1

            # Skip header
            if line_num == 1 && header
                continue
            end

            # Skip browser/track lines
            startswith(line, "browser") && continue
            startswith(line, "track") && continue
            startswith(line, "#") && continue
            isempty(strip(line)) && continue

            fields = split(line, '\t')
            length(fields) >= 3 || continue

            # Parse required fields
            chr = String(fields[1])
            start_pos = parse(Int64, fields[2]) + 1  # Convert 0-based to 1-based
            end_pos = parse(Int64, fields[3])

            # Parse optional fields
            name = length(fields) >= 4 ? String(fields[4]) : "$chr:$start_pos-$end_pos"
            strand = length(fields) >= 6 ? first(String(fields[6])) : '.'

            # Additional metadata
            metadata = Dict{String,Any}()
            if length(fields) >= 5
                score = tryparse(Float64, fields[5])
                if score !== nothing
                    metadata["score"] = score
                end
            end

            region = GenomicRegion(
                id = name,
                chromosome = chr,
                start_pos = start_pos,
                end_pos = end_pos,
                strand = strand,
                metadata = metadata
            )

            push!(regions, region)
        end
    end

    return regions
end

"""
    write_bed_regions(filename::String, regions::Vector{GenomicRegion})

Write genomic regions to a BED file.

# Arguments
- `filename`: Output file path
- `regions`: Vector of GenomicRegion objects
"""
function write_bed_regions(filename::String, regions::Vector{GenomicRegion})
    open(filename, "w") do io
        for region in regions
            # Convert to 0-based coordinates
            start_0 = region.start_pos - 1

            score = get(region.metadata, "score", 0)

            println(io, join([
                region.chromosome,
                start_0,
                region.end_pos,
                region.id,
                score,
                region.strand
            ], '\t'))
        end
    end
end

"""
    load_gene_annotations(filename::String; format::Symbol=:auto) -> Vector{GeneRegion}

Load gene annotations from GTF/GFF file.

# Arguments
- `filename`: Path to annotation file
- `format`: File format (:gtf, :gff3, or :auto)

# Returns
- Vector of GeneRegion objects with exon/CDS/UTR structures

# Example
```julia
genes = load_gene_annotations("gencode.v38.gtf")
```
"""
function load_gene_annotations(filename::String; format::Symbol=:auto)::Vector{GeneRegion}
    # Auto-detect format
    if format == :auto
        if endswith(lowercase(filename), ".gtf") || endswith(lowercase(filename), ".gtf.gz")
            format = :gtf
        elseif endswith(lowercase(filename), ".gff") || endswith(lowercase(filename), ".gff3") ||
               endswith(lowercase(filename), ".gff.gz") || endswith(lowercase(filename), ".gff3.gz")
            format = :gff3
        else
            format = :gtf  # Default
        end
    end

    # Collect features by gene
    gene_features = Dict{String, Dict{String, Any}}()

    is_gz = endswith(lowercase(filename), ".gz")
    io = is_gz ? GzipDecompressorStream(open(filename, "r")) : open(filename, "r")

    try
        for line in eachline(io)
            # Skip comments and empty lines
            startswith(line, '#') && continue
            isempty(strip(line)) && continue

            fields = split(line, '\t')
            length(fields) >= 9 || continue

            chr = String(fields[1])
            feature_type = String(fields[3])
            start_pos = parse(Int64, fields[4])
            end_pos = parse(Int64, fields[5])
            strand = first(String(fields[7]))

            # Parse attributes
            attrs = if format == :gtf
                parse_gtf_attributes(String(fields[9]))
            else
                parse_gff_attributes(String(fields[9]))
            end

            # Get gene ID and name
            gene_id = get(attrs, "gene_id", get(attrs, "ID", ""))
            gene_name = get(attrs, "gene_name", get(attrs, "Name", gene_id))
            biotype = get(attrs, "gene_biotype", get(attrs, "gene_type", ""))

            isempty(gene_id) && continue

            # Initialize gene entry
            if !haskey(gene_features, gene_id)
                gene_features[gene_id] = Dict{String, Any}(
                    "gene_id" => gene_id,
                    "gene_name" => gene_name,
                    "chromosome" => chr,
                    "strand" => strand,
                    "biotype" => biotype,
                    "start" => typemax(Int64),
                    "end" => 0,
                    "exons" => GenomicRegion[],
                    "cds" => GenomicRegion[],
                    "utr5" => GenomicRegion[],
                    "utr3" => GenomicRegion[]
                )
            end

            gf = gene_features[gene_id]

            # Update bounds
            gf["start"] = min(gf["start"], start_pos)
            gf["end"] = max(gf["end"], end_pos)

            # Create region for feature
            region = GenomicRegion(
                id = "$(gene_id)_$(feature_type)_$start_pos",
                chromosome = chr,
                start_pos = start_pos,
                end_pos = end_pos,
                strand = strand
            )

            # Add to appropriate list
            if feature_type == "gene"
                gf["biotype"] = biotype
            elseif feature_type == "exon"
                push!(gf["exons"], region)
            elseif feature_type == "CDS"
                push!(gf["cds"], region)
            elseif feature_type == "five_prime_UTR" || feature_type == "5UTR"
                push!(gf["utr5"], region)
            elseif feature_type == "three_prime_UTR" || feature_type == "3UTR"
                push!(gf["utr3"], region)
            end
        end
    finally
        close(io)
    end

    # Convert to GeneRegion objects
    genes = GeneRegion[]
    for (gene_id, gf) in gene_features
        gf["start"] == typemax(Int64) && continue

        gene = GeneRegion(
            gene_id = gf["gene_id"],
            gene_symbol = gf["gene_name"],
            chromosome = gf["chromosome"],
            start_pos = gf["start"],
            end_pos = gf["end"],
            strand = gf["strand"],
            exons = gf["exons"],
            cds = gf["cds"],
            utr5 = gf["utr5"],
            utr3 = gf["utr3"],
            biotype = gf["biotype"]
        )

        push!(genes, gene)
    end

    # Sort by chromosome and position
    sort!(genes, by=g -> (chromosome_order(g.chromosome), g.start_pos))

    return genes
end

"""
    parse_gtf_attributes(attr_str::String) -> Dict{String,String}

Parse GTF attribute string (key "value"; key "value";).
"""
function parse_gtf_attributes(attr_str::String)::Dict{String,String}
    attrs = Dict{String,String}()

    for pair in split(attr_str, ';')
        pair = strip(pair)
        isempty(pair) && continue

        # Find key and value
        space_idx = findfirst(' ', pair)
        space_idx === nothing && continue

        key = pair[1:space_idx-1]
        value = strip(pair[space_idx+1:end], [' ', '"'])

        attrs[key] = value
    end

    return attrs
end

"""
    parse_gff_attributes(attr_str::String) -> Dict{String,String}

Parse GFF3 attribute string (key=value;key=value;).
"""
function parse_gff_attributes(attr_str::String)::Dict{String,String}
    attrs = Dict{String,String}()

    for pair in split(attr_str, ';')
        pair = strip(pair)
        isempty(pair) && continue

        eq_idx = findfirst('=', pair)
        eq_idx === nothing && continue

        key = pair[1:eq_idx-1]
        value = pair[eq_idx+1:end]

        # URL decode
        value = replace(value, "%3B" => ";")
        value = replace(value, "%2C" => ",")
        value = replace(value, "%3D" => "=")

        attrs[key] = value
    end

    return attrs
end

"""
    load_gene_list(filename::String) -> Vector{String}

Load a simple list of gene names/IDs from a text file.

# Arguments
- `filename`: Path to text file with one gene per line

# Returns
- Vector of gene identifiers
"""
function load_gene_list(filename::String)::Vector{String}
    genes = String[]

    open(filename, "r") do io
        for line in eachline(io)
            gene = strip(line)
            !isempty(gene) && !startswith(gene, '#') && push!(genes, gene)
        end
    end

    return genes
end

"""
    load_variant_sets(filename::String; format::Symbol=:setid) -> Vector{VariantSet}

Load variant set definitions from file.

# Arguments
- `filename`: Path to set definition file
- `format`: File format (:setid, :snpset)

# SETID Format (EPACTS-style)
```
GENE1    var1 var2 var3
GENE2    var4 var5
```

# Returns
- Vector of VariantSet objects
"""
function load_variant_sets(filename::String; format::Symbol=:setid)::Vector{VariantSet}
    sets = VariantSet[]

    open(filename, "r") do io
        for line in eachline(io)
            isempty(strip(line)) && continue
            startswith(line, '#') && continue

            if format == :setid
                parts = split(line)
                length(parts) >= 2 || continue

                set_id = String(parts[1])
                variant_ids = String.(parts[2:end])

                push!(sets, VariantSet(set_id, variant_ids))
            elseif format == :snpset
                # Tab-separated: variant_id set_id
                parts = split(line, '\t')
                length(parts) >= 2 || continue

                # Group by set_id
                var_id = String(parts[1])
                set_id = String(parts[2])

                # Find or create set
                idx = findfirst(s -> s.id == set_id, sets)
                if idx === nothing
                    push!(sets, VariantSet(set_id, [var_id]))
                else
                    push!(sets[idx].variant_ids, var_id)
                end
            end
        end
    end

    return sets
end

"""
    write_variant_sets(filename::String, sets::Vector{VariantSet}; format::Symbol=:setid)

Write variant sets to file.
"""
function write_variant_sets(filename::String, sets::Vector{VariantSet};
                            format::Symbol=:setid)
    open(filename, "w") do io
        if format == :setid
            for vset in sets
                println(io, vset.id, '\t', join(vset.variant_ids, '\t'))
            end
        elseif format == :snpset
            for vset in sets
                for var_id in vset.variant_ids
                    println(io, var_id, '\t', vset.id)
                end
            end
        end
    end
end

"""
    create_gene_variant_sets(genes::Vector{GeneRegion},
                              variants::Vector{VariantInfo};
                              region_type::Symbol=:gene) -> Vector{VariantSet}

Create variant sets by mapping variants to genes.

# Arguments
- `genes`: Gene annotations
- `variants`: Variant list
- `region_type`: Which region to use (:gene, :exonic, :coding)

# Returns
- Vector of VariantSet objects, one per gene with variants
"""
function create_gene_variant_sets(genes::Vector{GeneRegion},
                                   variants::Vector{VariantInfo};
                                   region_type::Symbol=:gene)::Vector{VariantSet}
    # Build variant index by chromosome
    var_by_chr = Dict{String, Vector{Tuple{Int64, Int, VariantInfo}}}()

    for (i, var) in enumerate(variants)
        chr = var.chromosome
        if !haskey(var_by_chr, chr)
            var_by_chr[chr] = Tuple{Int64, Int, VariantInfo}[]
        end
        push!(var_by_chr[chr], (var.position, i, var))
    end

    # Sort by position
    for chr in keys(var_by_chr)
        sort!(var_by_chr[chr], by=x -> x[1])
    end

    sets = VariantSet[]

    for gene in genes
        chr = gene.chromosome
        !haskey(var_by_chr, chr) && continue

        # Get regions to check
        regions = if region_type == :exonic
            gene.exons
        elseif region_type == :coding
            gene.cds
        else
            [GenomicRegion(gene.gene_id, chr, gene.start_pos, gene.end_pos, gene.strand,
                          Dict{String,Any}())]
        end

        # Find overlapping variants
        variant_ids = String[]
        for var_tuple in var_by_chr[chr]
            pos, idx, var = var_tuple

            for region in regions
                if region.start_pos <= pos <= region.end_pos
                    push!(variant_ids, var.id)
                    break
                end
            end
        end

        # Create set if variants found
        if !isempty(variant_ids)
            push!(sets, VariantSet(
                id = gene.gene_symbol,
                variant_ids = unique(variant_ids),
                region = GenomicRegion(gene.gene_id, chr, gene.start_pos, gene.end_pos,
                                       gene.strand, Dict{String,Any}("biotype" => gene.biotype))
            ))
        end
    end

    return sets
end

"""
    filter_genes_by_biotype(genes::Vector{GeneRegion}, biotypes::Vector{String}) -> Vector{GeneRegion}

Filter genes by biotype.

# Arguments
- `genes`: Vector of GeneRegion objects
- `biotypes`: List of biotypes to include (e.g., ["protein_coding"])

# Example
```julia
coding_genes = filter_genes_by_biotype(genes, ["protein_coding"])
```
"""
function filter_genes_by_biotype(genes::Vector{GeneRegion},
                                  biotypes::Vector{String})::Vector{GeneRegion}
    biotype_set = Set(lowercase.(biotypes))
    return filter(g -> lowercase(g.biotype) in biotype_set, genes)
end

"""
    get_genes_in_region(genes::Vector{GeneRegion}, region::GenomicRegion) -> Vector{GeneRegion}

Get genes overlapping a genomic region.
"""
function get_genes_in_region(genes::Vector{GeneRegion},
                              region::GenomicRegion)::Vector{GeneRegion}
    return filter(g -> g.chromosome == region.chromosome &&
                      g.start_pos <= region.end_pos &&
                      g.end_pos >= region.start_pos, genes)
end

# Import for gzip
using CodecZlib: GzipDecompressorStream
