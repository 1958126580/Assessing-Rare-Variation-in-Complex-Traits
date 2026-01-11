# ==============================================================================
# VCF File Input/Output
# ==============================================================================
#
# This module provides functions for reading and writing VCF (Variant Call Format)
# files, the standard format for storing sequence variation data.
#
# Supports VCF 4.2 and later, including bgzipped files.
#
# Based on: VCF specification and Zeggini & Morris Chapter 2
# ==============================================================================

"""
    VCFHeader

Parsed VCF header information.

# Fields
- `fileformat::String`: VCF version
- `info_fields::Dict{String,Dict{String,String}}`: INFO field definitions
- `format_fields::Dict{String,Dict{String,String}}`: FORMAT field definitions
- `filter_fields::Dict{String,String}`: FILTER definitions
- `contigs::Dict{String,Dict{String,Any}}`: Contig information
- `sample_ids::Vector{String}`: Sample identifiers
- `raw_meta::Vector{String}`: Raw meta-information lines
"""
struct VCFHeader
    fileformat::String
    info_fields::Dict{String,Dict{String,String}}
    format_fields::Dict{String,Dict{String,String}}
    filter_fields::Dict{String,String}
    contigs::Dict{String,Dict{String,Any}}
    sample_ids::Vector{String}
    raw_meta::Vector{String}
end

"""
    VCFReader

Streaming reader for VCF files.

# Fields
- `io::IO`: Input stream
- `header::VCFHeader`: Parsed header
- `filename::String`: Source filename
- `compressed::Bool`: Whether input is gzip compressed
"""
mutable struct VCFReader
    io::IO
    header::VCFHeader
    filename::String
    compressed::Bool
    current_line::Int
end

"""
    VCFRecord

Single VCF record (data line).

# Fields
- `chrom::String`: Chromosome
- `pos::Int64`: Position
- `id::String`: Variant ID
- `ref::String`: Reference allele
- `alt::Vector{String}`: Alternate alleles
- `qual::Float64`: Quality score
- `filter::Vector{String}`: Filter status
- `info::Dict{String,Any}`: INFO field values
- `format::Vector{String}`: FORMAT field order
- `genotypes::Vector{String}`: Raw genotype strings
"""
struct VCFRecord
    chrom::String
    pos::Int64
    id::String
    ref::String
    alt::Vector{String}
    qual::Float64
    filter::Vector{String}
    info::Dict{String,Any}
    format::Vector{String}
    genotypes::Vector{String}
end

# ==============================================================================
# Header Parsing
# ==============================================================================

"""
    parse_vcf_meta(line::String) -> Tuple{String, Dict{String,String}}

Parse a VCF meta-information line (##KEY=<...>).
"""
function parse_vcf_meta(line::String)::Tuple{String, Dict{String,String}}
    # Remove ## prefix
    content = line[3:end]

    # Find the key
    eq_pos = findfirst('=', content)
    eq_pos === nothing && return (content, Dict{String,String}())

    key = content[1:eq_pos-1]
    value = content[eq_pos+1:end]

    # Parse structured values (<...>)
    if startswith(value, "<") && endswith(value, ">")
        inner = value[2:end-1]
        fields = Dict{String,String}()

        # Parse key=value pairs (handling quoted strings)
        i = 1
        while i <= length(inner)
            # Find key
            eq = findnext('=', inner, i)
            eq === nothing && break

            field_key = inner[i:eq-1]

            # Find value (may be quoted)
            if eq < length(inner) && inner[eq+1] == '"'
                # Quoted value
                end_quote = findnext('"', inner, eq+2)
                end_quote === nothing && break
                fields[field_key] = inner[eq+2:end_quote-1]
                i = end_quote + 2  # Skip quote and comma
            else
                # Unquoted value
                comma = findnext(',', inner, eq+1)
                if comma === nothing
                    fields[field_key] = inner[eq+1:end]
                    break
                else
                    fields[field_key] = inner[eq+1:comma-1]
                    i = comma + 1
                end
            end
        end

        return (key, fields)
    else
        return (key, Dict("Value" => value))
    end
end

"""
    parse_vcf_header(io::IO) -> VCFHeader

Parse VCF header from an input stream.
"""
function parse_vcf_header(io::IO)::VCFHeader
    fileformat = ""
    info_fields = Dict{String,Dict{String,String}}()
    format_fields = Dict{String,Dict{String,String}}()
    filter_fields = Dict{String,String}()
    contigs = Dict{String,Dict{String,Any}}()
    sample_ids = String[]
    raw_meta = String[]

    for line in eachline(io)
        if startswith(line, "##")
            push!(raw_meta, line)

            key, fields = parse_vcf_meta(line)

            if key == "fileformat"
                fileformat = get(fields, "Value", "")
            elseif key == "INFO"
                id = get(fields, "ID", "")
                if !isempty(id)
                    info_fields[id] = fields
                end
            elseif key == "FORMAT"
                id = get(fields, "ID", "")
                if !isempty(id)
                    format_fields[id] = fields
                end
            elseif key == "FILTER"
                id = get(fields, "ID", "")
                if !isempty(id)
                    filter_fields[id] = get(fields, "Description", "")
                end
            elseif key == "contig"
                id = get(fields, "ID", "")
                if !isempty(id)
                    contigs[id] = Dict{String,Any}(
                        "length" => parse(Int, get(fields, "length", "0"))
                    )
                end
            end

        elseif startswith(line, "#CHROM")
            # Parse sample IDs from header line
            parts = split(line, '\t')
            if length(parts) > 9
                sample_ids = String.(parts[10:end])
            end
            break
        end
    end

    VCFHeader(fileformat, info_fields, format_fields, filter_fields,
              contigs, sample_ids, raw_meta)
end

# ==============================================================================
# Record Parsing
# ==============================================================================

"""
    parse_vcf_info(info_str::String) -> Dict{String,Any}

Parse VCF INFO field string into dictionary.
"""
function parse_vcf_info(info_str::String)::Dict{String,Any}
    info_str == "." && return Dict{String,Any}()

    result = Dict{String,Any}()

    for field in split(info_str, ';')
        eq_pos = findfirst('=', field)

        if eq_pos === nothing
            # Flag field (no value)
            result[field] = true
        else
            key = field[1:eq_pos-1]
            value_str = field[eq_pos+1:end]

            # Try to parse as number
            if occursin(',', value_str)
                # Multiple values
                parts = split(value_str, ',')
                values = []
                for part in parts
                    parsed = tryparse(Float64, part)
                    push!(values, parsed === nothing ? part : parsed)
                end
                result[key] = values
            else
                parsed = tryparse(Float64, value_str)
                result[key] = parsed === nothing ? value_str : parsed
            end
        end
    end

    return result
end

"""
    parse_vcf_record(line::String) -> VCFRecord

Parse a single VCF data line into a VCFRecord.
"""
function parse_vcf_record(line::String)::VCFRecord
    parts = split(line, '\t')
    length(parts) >= 8 || throw(ArgumentError("Invalid VCF line: too few fields"))

    chrom = parts[1]
    pos = parse(Int64, parts[2])
    id = parts[3]
    ref = parts[4]
    alt = parts[5] == "." ? String[] : String.(split(parts[5], ','))
    qual = parts[6] == "." ? NaN : parse(Float64, parts[6])
    filter = parts[7] == "." ? String[] : String.(split(parts[7], ';'))
    info = parse_vcf_info(parts[8])

    format = length(parts) >= 9 ? String.(split(parts[9], ':')) : String[]
    genotypes = length(parts) >= 10 ? String.(parts[10:end]) : String[]

    VCFRecord(chrom, pos, id, ref, alt, qual, filter, info, format, genotypes)
end

"""
    parse_genotype(gt_str::String, format::Vector{String}) -> Dict{String,Any}

Parse a single sample's genotype string.
"""
function parse_genotype(gt_str::String, format::Vector{String})::Dict{String,Any}
    result = Dict{String,Any}()
    parts = split(gt_str, ':')

    for (i, field) in enumerate(format)
        if i <= length(parts)
            result[field] = parts[i]
        else
            result[field] = "."
        end
    end

    return result
end

"""
    decode_gt(gt_str::String) -> Int8

Decode genotype string to numeric value.
Returns -1 for missing, 0 for ref/ref, 1 for het, 2 for alt/alt.
"""
function decode_gt(gt_str::String)::Int8
    # Handle missing
    (gt_str == "." || gt_str == "./." || gt_str == ".|.") && return Int8(-1)

    # Parse alleles
    delimiter = occursin('|', gt_str) ? '|' : '/'
    alleles = split(gt_str, delimiter)

    length(alleles) >= 2 || return Int8(-1)

    a1 = tryparse(Int, alleles[1])
    a2 = tryparse(Int, alleles[2])

    (a1 === nothing || a2 === nothing) && return Int8(-1)

    # Count alternate alleles (assuming first alt is index 1)
    return Int8(min((a1 > 0 ? 1 : 0) + (a2 > 0 ? 1 : 0), 2))
end

"""
    decode_dosage(gt_data::Dict{String,Any}) -> Float64

Extract dosage from genotype data, preferring DS field if available.
"""
function decode_dosage(gt_data::Dict{String,Any})::Float64
    # Try DS field first (imputation dosage)
    if haskey(gt_data, "DS")
        ds = gt_data["DS"]
        ds == "." && return NaN
        return parse(Float64, ds)
    end

    # Fall back to GT field
    if haskey(gt_data, "GT")
        gt = decode_gt(gt_data["GT"])
        return gt == -1 ? NaN : Float64(gt)
    end

    return NaN
end

# ==============================================================================
# File Reading Functions
# ==============================================================================

"""
    open_vcf(filename::String) -> VCFReader

Open a VCF file for reading. Automatically handles gzip compression.

# Arguments
- `filename`: Path to VCF file (.vcf or .vcf.gz)

# Returns
- `VCFReader`: Reader object for streaming access

# Example
```julia
reader = open_vcf("data.vcf.gz")
for record in reader
    println(record.chrom, ":", record.pos)
end
close(reader)
```
"""
function open_vcf(filename::String)::VCFReader
    compressed = endswith(lowercase(filename), ".gz")

    io = if compressed
        open(filename, "r") |> GzipDecompressorStream
    else
        open(filename, "r")
    end

    header = parse_vcf_header(io)

    VCFReader(io, header, filename, compressed, 0)
end

"""
    close(reader::VCFReader)

Close a VCF reader and its underlying stream.
"""
function Base.close(reader::VCFReader)
    close(reader.io)
end

"""
    iterate(reader::VCFReader)

Iterate over VCF records.
"""
function Base.iterate(reader::VCFReader, state=nothing)
    line = readline(reader.io)

    if isempty(line) || eof(reader.io) && isempty(line)
        return nothing
    end

    reader.current_line += 1
    record = parse_vcf_record(line)

    return (record, nothing)
end

Base.IteratorSize(::Type{VCFReader}) = Base.SizeUnknown()
Base.eltype(::Type{VCFReader}) = VCFRecord

"""
    load_vcf(filename::String; kwargs...) -> Tuple{GenotypeMatrix, Vector{VariantInfo}}

Load a complete VCF file into memory.

# Arguments
- `filename`: Path to VCF file
- `region`: Optional genomic region to load (chr:start-end)
- `samples`: Optional list of sample IDs to include
- `maf_filter`: Minimum MAF threshold (default: 0.0)
- `max_missing`: Maximum missing rate (default: 1.0)
- `info_score_filter`: Minimum INFO/R² score (default: 0.0)
- `pass_only`: Only include PASS variants (default: false)

# Returns
- `GenotypeMatrix`: Genotype data
- `Vector{VariantInfo}`: Variant information

# Example
```julia
geno, variants = load_vcf("study.vcf.gz", maf_filter=0.001, pass_only=true)
```
"""
function load_vcf(filename::String;
                  region::Union{String, Nothing}=nothing,
                  samples::Union{Vector{String}, Nothing}=nothing,
                  maf_filter::Float64=0.0,
                  max_missing::Float64=1.0,
                  info_score_filter::Float64=0.0,
                  pass_only::Bool=false)::Tuple{GenotypeMatrix, Vector{VariantInfo}}

    reader = open_vcf(filename)

    # Determine sample indices
    sample_indices = if samples === nothing
        1:length(reader.header.sample_ids)
    else
        [findfirst(==(s), reader.header.sample_ids) for s in samples]
    end

    selected_samples = reader.header.sample_ids[sample_indices]
    n_samples = length(selected_samples)

    # Parse region if specified
    region_chr, region_start, region_end = if region !== nothing
        parse_region(region)
    else
        (nothing, 0, typemax(Int64))
    end

    # Collect variants and genotypes
    genotypes = Vector{Vector{Int8}}()
    variants = VariantInfo[]

    for record in reader
        # Region filter
        if region_chr !== nothing
            record.chrom != region_chr && continue
            record.pos < region_start && continue
            record.pos > region_end && break
        end

        # PASS filter
        if pass_only && !("PASS" in record.filter) && !isempty(record.filter)
            continue
        end

        # Parse genotypes for selected samples
        gt_vec = Int8[]
        for idx in sample_indices
            if idx <= length(record.genotypes)
                gt_data = parse_genotype(record.genotypes[idx], record.format)
                gt = haskey(gt_data, "GT") ? decode_gt(gt_data["GT"]) : Int8(-1)
                push!(gt_vec, gt)
            else
                push!(gt_vec, Int8(-1))
            end
        end

        # Calculate MAF and missing rate
        valid_gt = filter(g -> g >= 0, gt_vec)
        if isempty(valid_gt)
            continue
        end

        missing_rate = 1.0 - length(valid_gt) / n_samples
        if missing_rate > max_missing
            continue
        end

        maf = sum(valid_gt) / (2 * length(valid_gt))
        maf = min(maf, 1.0 - maf)

        if maf < maf_filter
            continue
        end

        # INFO score filter
        info_score = get(record.info, "INFO", get(record.info, "R2", 1.0))
        if info_score isa Number && info_score < info_score_filter
            continue
        end

        # Create variant info
        var_info = VariantInfo(
            id = record.id == "." ? "$(record.chrom):$(record.pos):$(record.ref):$(join(record.alt, ","))" : record.id,
            chromosome = record.chrom,
            position = record.pos,
            ref = record.ref,
            alt = record.alt,
            qual = record.qual,
            filter = record.filter,
            info = merge(record.info, Dict{String,Any}("MAF" => maf))
        )

        push!(variants, var_info)
        push!(genotypes, gt_vec)
    end

    close(reader)

    # Convert to matrix
    if isempty(genotypes)
        geno_matrix = zeros(Int8, 0, n_samples)
    else
        geno_matrix = reduce(hcat, genotypes)'
    end

    variant_ids = [v.id for v in variants]

    geno = GenotypeMatrix(
        Matrix{Int8}(geno_matrix),
        selected_samples,
        variant_ids
    )

    return (geno, variants)
end

"""
    load_vcf_region(filename::String, region::String; kwargs...) -> Tuple{GenotypeMatrix, Vector{VariantInfo}}

Load variants from a specific genomic region.
Convenience wrapper around load_vcf with region parameter.

# Arguments
- `filename`: Path to VCF file
- `region`: Genomic region in format chr:start-end

# Example
```julia
geno, variants = load_vcf_region("data.vcf.gz", "1:1000000-2000000")
```
"""
function load_vcf_region(filename::String, region::String; kwargs...)
    return load_vcf(filename; region=region, kwargs...)
end

"""
    parse_region(region::String) -> Tuple{String, Int64, Int64}

Parse a region string in format chr:start-end.
"""
function parse_region(region::String)::Tuple{String, Int64, Int64}
    parts = split(region, ':')
    length(parts) == 2 || throw(ArgumentError("Invalid region format: $region"))

    chr = parts[1]
    pos_parts = split(parts[2], '-')
    length(pos_parts) == 2 || throw(ArgumentError("Invalid region format: $region"))

    start_pos = parse(Int64, pos_parts[1])
    end_pos = parse(Int64, pos_parts[2])

    return (chr, start_pos, end_pos)
end

# ==============================================================================
# File Writing Functions
# ==============================================================================

"""
    write_vcf(filename::String, genotypes::GenotypeMatrix,
              variants::Vector{VariantInfo}; kwargs...)

Write genotype data to a VCF file.

# Arguments
- `filename`: Output file path
- `genotypes`: Genotype data
- `variants`: Variant information
- `compress`: Whether to gzip compress (default: false)
- `reference`: Reference genome name (default: "GRCh38")

# Example
```julia
write_vcf("output.vcf", genotypes, variants)
```
"""
function write_vcf(filename::String, genotypes::GenotypeMatrix,
                   variants::Vector{VariantInfo};
                   compress::Bool=false,
                   reference::String="GRCh38")

    io = compress ? GzipCompressorStream(open(filename, "w")) : open(filename, "w")

    try
        # Write header
        println(io, "##fileformat=VCFv4.2")
        println(io, "##fileDate=$(Dates.format(now(), "yyyymmdd"))")
        println(io, "##source=RareVariantAnalysis.jl")
        println(io, "##reference=$reference")

        # INFO fields
        println(io, "##INFO=<ID=AF,Number=A,Type=Float,Description=\"Allele Frequency\">")
        println(io, "##INFO=<ID=AC,Number=A,Type=Integer,Description=\"Allele Count\">")
        println(io, "##INFO=<ID=AN,Number=1,Type=Integer,Description=\"Total Allele Count\">")
        println(io, "##INFO=<ID=MAF,Number=1,Type=Float,Description=\"Minor Allele Frequency\">")

        # FORMAT fields
        println(io, "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">")

        # Column header
        header_cols = ["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT"]
        append!(header_cols, genotypes.sample_ids)
        println(io, join(header_cols, '\t'))

        # Write variants
        for (i, var) in enumerate(variants)
            # Calculate allele counts
            gt_vec = genotypes.data[i, :]
            valid_gt = filter(g -> g >= 0, gt_vec)
            ac = sum(valid_gt)
            an = 2 * length(valid_gt)
            af = an > 0 ? ac / an : 0.0
            maf = min(af, 1.0 - af)

            # Build INFO string
            info_str = "AF=$(round(af, digits=6));AC=$ac;AN=$an;MAF=$(round(maf, digits=6))"

            # Build genotype strings
            gt_strs = String[]
            for gt in gt_vec
                gt_str = if gt == -1
                    "./."
                elseif gt == 0
                    "0/0"
                elseif gt == 1
                    "0/1"
                else
                    "1/1"
                end
                push!(gt_strs, gt_str)
            end

            # Write line
            cols = [
                var.chromosome,
                string(var.position),
                var.id,
                var.ref,
                join(var.alt, ","),
                isnan(var.qual) ? "." : string(round(Int, var.qual)),
                isempty(var.filter) ? "PASS" : join(var.filter, ";"),
                info_str,
                "GT"
            ]
            append!(cols, gt_strs)

            println(io, join(cols, '\t'))
        end
    finally
        close(io)
    end
end

# ==============================================================================
# Utility Functions
# ==============================================================================

"""
    count_variants(filename::String) -> Int

Count the number of variant records in a VCF file.
"""
function count_variants(filename::String)::Int
    reader = open_vcf(filename)
    count = 0

    for _ in reader
        count += 1
    end

    close(reader)
    return count
end

"""
    get_vcf_samples(filename::String) -> Vector{String}

Get sample IDs from a VCF file without loading genotypes.
"""
function get_vcf_samples(filename::String)::Vector{String}
    reader = open_vcf(filename)
    samples = copy(reader.header.sample_ids)
    close(reader)
    return samples
end

"""
    get_vcf_header(filename::String) -> VCFHeader

Get header information from a VCF file.
"""
function get_vcf_header(filename::String)::VCFHeader
    reader = open_vcf(filename)
    header = reader.header
    close(reader)
    return header
end

# Import GZip streams for compressed file handling
using CodecZlib: GzipDecompressorStream, GzipCompressorStream
