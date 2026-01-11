# ==============================================================================
# Annotation File I/O
# ==============================================================================
#
# This module provides functions for reading variant annotation files from
# sources like ANNOVAR, VEP, and dbNSFP.
#
# Based on: Zeggini & Morris, Chapter 6 - Functional Annotation
# ==============================================================================

"""
    AnnotationSource

Enumeration of annotation sources.
"""
@enum AnnotationSource begin
    ANNOVAR_SOURCE = 1
    VEP_SOURCE = 2
    DBNSFP_SOURCE = 3
    CADD_SOURCE = 4
    CUSTOM_SOURCE = 5
end

"""
    VariantAnnotation

Comprehensive annotation for a single variant.

# Fields
- `variant_id::String`: Variant identifier
- `gene::String`: Gene symbol
- `transcript::String`: Transcript ID
- `consequence::String`: Variant consequence (e.g., missense, synonymous)
- `impact::String`: Impact level (HIGH, MODERATE, LOW, MODIFIER)
- `cadd_phred::Float64`: CADD Phred score
- `polyphen::String`: PolyPhen-2 prediction
- `polyphen_score::Float64`: PolyPhen-2 score
- `sift::String`: SIFT prediction
- `sift_score::Float64`: SIFT score
- `gerp::Float64`: GERP++ score
- `phylop::Float64`: PhyloP conservation score
- `maf_gnomad::Float64`: gnomAD allele frequency
- `maf_1kg::Float64`: 1000 Genomes allele frequency
- `clinvar::String`: ClinVar significance
- `extra::Dict{String,Any}`: Additional annotations
"""
struct VariantAnnotation
    variant_id::String
    gene::String
    transcript::String
    consequence::String
    impact::String
    cadd_phred::Float64
    polyphen::String
    polyphen_score::Float64
    sift::String
    sift_score::Float64
    gerp::Float64
    phylop::Float64
    maf_gnomad::Float64
    maf_1kg::Float64
    clinvar::String
    extra::Dict{String,Any}
end

# Default constructor with missing values
function VariantAnnotation(;
    variant_id::String,
    gene::String="",
    transcript::String="",
    consequence::String="",
    impact::String="",
    cadd_phred::Float64=NaN,
    polyphen::String="",
    polyphen_score::Float64=NaN,
    sift::String="",
    sift_score::Float64=NaN,
    gerp::Float64=NaN,
    phylop::Float64=NaN,
    maf_gnomad::Float64=NaN,
    maf_1kg::Float64=NaN,
    clinvar::String="",
    extra::Dict{String,Any}=Dict{String,Any}()
)
    VariantAnnotation(variant_id, gene, transcript, consequence, impact,
                      cadd_phred, polyphen, polyphen_score, sift, sift_score,
                      gerp, phylop, maf_gnomad, maf_1kg, clinvar, extra)
end

"""
    AnnotationDatabase

Container for variant annotations with efficient lookup.

# Fields
- `annotations::Dict{String, Vector{VariantAnnotation}}`: Annotations indexed by variant ID
- `source::AnnotationSource`: Data source
- `version::String`: Database version
"""
struct AnnotationDatabase
    annotations::Dict{String, Vector{VariantAnnotation}}
    source::AnnotationSource
    version::String
    gene_index::Dict{String, Vector{String}}  # Gene -> variant IDs

    function AnnotationDatabase(annotations, source, version)
        # Build gene index
        gene_index = Dict{String, Vector{String}}()
        for (var_id, annots) in annotations
            for annot in annots
                gene = annot.gene
                if !isempty(gene)
                    if !haskey(gene_index, gene)
                        gene_index[gene] = String[]
                    end
                    if !(var_id in gene_index[gene])
                        push!(gene_index[gene], var_id)
                    end
                end
            end
        end
        new(annotations, source, version, gene_index)
    end
end

# ==============================================================================
# VEP (Variant Effect Predictor) Format
# ==============================================================================

"""
    read_vep_annotations(filename::String) -> AnnotationDatabase

Read VEP annotation file (tab-separated format).

# Arguments
- `filename`: Path to VEP output file

# VEP Format Columns
Standard VEP output includes: Uploaded_variation, Location, Allele, Gene,
Feature, Feature_type, Consequence, cDNA_position, CDS_position, Protein_position,
Amino_acids, Codons, Existing_variation, Extra
"""
function read_vep_annotations(filename::String)::AnnotationDatabase
    annotations = Dict{String, Vector{VariantAnnotation}}()
    header = String[]

    open(filename, "r") do io
        for line in eachline(io)
            # Skip comment lines
            startswith(line, "##") && continue

            # Parse header
            if startswith(line, "#")
                header = String.(split(line[2:end], '\t'))
                continue
            end

            fields = split(line, '\t')
            length(fields) < 14 && continue

            # Create column index
            col = Dict(h => i for (i, h) in enumerate(header))

            # Parse variant ID
            var_id = get_field(fields, col, "Uploaded_variation", ".")
            var_id == "." && continue

            # Parse consequence
            consequence = get_field(fields, col, "Consequence", "")

            # Parse gene
            gene = get_field(fields, col, "SYMBOL", get_field(fields, col, "Gene", ""))

            # Parse extra field for additional annotations
            extra_str = get_field(fields, col, "Extra", "")
            extra = parse_vep_extra(extra_str)

            # Determine impact
            impact = consequence_to_impact(consequence)

            # Extract scores from extra
            cadd = parse_float(get(extra, "CADD_PHRED", ""))
            polyphen_str = get(extra, "PolyPhen", "")
            polyphen_score = extract_score_from_prediction(polyphen_str)
            sift_str = get(extra, "SIFT", "")
            sift_score = extract_score_from_prediction(sift_str)

            annot = VariantAnnotation(
                variant_id = var_id,
                gene = gene,
                transcript = get_field(fields, col, "Feature", ""),
                consequence = consequence,
                impact = impact,
                cadd_phred = cadd,
                polyphen = polyphen_str,
                polyphen_score = polyphen_score,
                sift = sift_str,
                sift_score = sift_score,
                gerp = parse_float(get(extra, "GERP++_RS", "")),
                phylop = parse_float(get(extra, "phyloP", "")),
                maf_gnomad = parse_float(get(extra, "gnomAD_AF", "")),
                maf_1kg = parse_float(get(extra, "AF", "")),
                clinvar = get(extra, "CLIN_SIG", ""),
                extra = extra
            )

            if !haskey(annotations, var_id)
                annotations[var_id] = VariantAnnotation[]
            end
            push!(annotations[var_id], annot)
        end
    end

    AnnotationDatabase(annotations, VEP_SOURCE, "VEP")
end

"""
    parse_vep_extra(extra_str::String) -> Dict{String,String}

Parse VEP Extra column (semicolon-separated key=value pairs).
"""
function parse_vep_extra(extra_str::String)::Dict{String,String}
    result = Dict{String,String}()
    isempty(extra_str) && return result

    for pair in split(extra_str, ';')
        eq = findfirst('=', pair)
        if eq !== nothing
            key = pair[1:eq-1]
            value = pair[eq+1:end]
            result[key] = value
        else
            result[pair] = "true"
        end
    end

    return result
end

# ==============================================================================
# ANNOVAR Format
# ==============================================================================

"""
    read_annovar_annotations(filename::String) -> AnnotationDatabase

Read ANNOVAR multianno annotation file.

# Arguments
- `filename`: Path to ANNOVAR .txt output file
"""
function read_annovar_annotations(filename::String)::AnnotationDatabase
    annotations = Dict{String, Vector{VariantAnnotation}}()
    header = String[]

    open(filename, "r") do io
        first_line = readline(io)
        header = String.(split(first_line, '\t'))

        col = Dict(h => i for (i, h) in enumerate(header))

        for line in eachline(io)
            fields = split(line, '\t')
            length(fields) < 5 && continue

            # Build variant ID
            chr = get_field(fields, col, "Chr", "")
            pos = get_field(fields, col, "Start", "")
            ref = get_field(fields, col, "Ref", "")
            alt = get_field(fields, col, "Alt", "")

            var_id = "$chr:$pos:$ref:$alt"

            # Parse functional annotation
            func = get_field(fields, col, "Func.refGene", "")
            gene = get_field(fields, col, "Gene.refGene", "")
            exonic_func = get_field(fields, col, "ExonicFunc.refGene", "")

            consequence = isempty(exonic_func) ? func : exonic_func
            impact = annovar_func_to_impact(func, exonic_func)

            annot = VariantAnnotation(
                variant_id = var_id,
                gene = gene,
                transcript = get_field(fields, col, "AAChange.refGene", ""),
                consequence = consequence,
                impact = impact,
                cadd_phred = parse_float(get_field(fields, col, "CADD_phred", "")),
                polyphen = get_field(fields, col, "Polyphen2_HDIV_pred", ""),
                polyphen_score = parse_float(get_field(fields, col, "Polyphen2_HDIV_score", "")),
                sift = get_field(fields, col, "SIFT_pred", ""),
                sift_score = parse_float(get_field(fields, col, "SIFT_score", "")),
                gerp = parse_float(get_field(fields, col, "GERP++_RS", "")),
                phylop = parse_float(get_field(fields, col, "phyloP100way_vertebrate", "")),
                maf_gnomad = parse_float(get_field(fields, col, "gnomAD_exome_ALL", "")),
                maf_1kg = parse_float(get_field(fields, col, "1000g2015aug_all", "")),
                clinvar = get_field(fields, col, "CLNSIG", "")
            )

            if !haskey(annotations, var_id)
                annotations[var_id] = VariantAnnotation[]
            end
            push!(annotations[var_id], annot)
        end
    end

    AnnotationDatabase(annotations, ANNOVAR_SOURCE, "ANNOVAR")
end

# ==============================================================================
# dbNSFP Format
# ==============================================================================

"""
    read_dbnsfp_annotations(filename::String; variants::Vector{String}=String[]) -> AnnotationDatabase

Read dbNSFP annotation file.

# Arguments
- `filename`: Path to dbNSFP file
- `variants`: Optional list of variant IDs to load (for large files)
"""
function read_dbnsfp_annotations(filename::String;
                                  variants::Vector{String}=String[])::AnnotationDatabase
    annotations = Dict{String, Vector{VariantAnnotation}}()
    variant_set = isempty(variants) ? nothing : Set(variants)

    # Determine if gzipped
    is_gz = endswith(lowercase(filename), ".gz")

    io = is_gz ? GzipDecompressorStream(open(filename, "r")) : open(filename, "r")

    try
        header = String.(split(readline(io), '\t'))
        col = Dict(h => i for (i, h) in enumerate(header))

        for line in eachline(io)
            fields = split(line, '\t')

            # Build variant ID
            chr = get_field(fields, col, "#chr", get_field(fields, col, "chr", ""))
            pos = get_field(fields, col, "pos(1-based)", get_field(fields, col, "pos", ""))
            ref = get_field(fields, col, "ref", "")
            alt = get_field(fields, col, "alt", "")

            var_id = "$chr:$pos:$ref:$alt"

            # Skip if not in variant set
            if variant_set !== nothing && !(var_id in variant_set)
                continue
            end

            annot = VariantAnnotation(
                variant_id = var_id,
                gene = get_field(fields, col, "genename", ""),
                transcript = get_field(fields, col, "Ensembl_transcriptid", ""),
                consequence = get_field(fields, col, "HGVSc_VEP", ""),
                impact = "",
                cadd_phred = parse_float(get_field(fields, col, "CADD_phred", "")),
                polyphen = get_field(fields, col, "Polyphen2_HDIV_pred", ""),
                polyphen_score = parse_float(get_field(fields, col, "Polyphen2_HDIV_score", "")),
                sift = get_field(fields, col, "SIFT_pred", ""),
                sift_score = parse_float(get_field(fields, col, "SIFT_score", "")),
                gerp = parse_float(get_field(fields, col, "GERP++_RS", "")),
                phylop = parse_float(get_field(fields, col, "phyloP100way_vertebrate", "")),
                maf_gnomad = parse_float(get_field(fields, col, "gnomAD_exomes_AF", "")),
                maf_1kg = parse_float(get_field(fields, col, "1000Gp3_AF", "")),
                clinvar = get_field(fields, col, "clinvar_clnsig", "")
            )

            if !haskey(annotations, var_id)
                annotations[var_id] = VariantAnnotation[]
            end
            push!(annotations[var_id], annot)
        end
    finally
        close(io)
    end

    AnnotationDatabase(annotations, DBNSFP_SOURCE, "dbNSFP")
end

# ==============================================================================
# CADD Format
# ==============================================================================

"""
    read_cadd_scores(filename::String) -> Dict{String, Float64}

Read CADD scores from TSV file.

# Arguments
- `filename`: Path to CADD TSV file (typically .tsv.gz)

# Returns
- Dictionary mapping variant IDs to CADD Phred scores
"""
function read_cadd_scores(filename::String)::Dict{String, Float64}
    scores = Dict{String, Float64}()

    is_gz = endswith(lowercase(filename), ".gz")
    io = is_gz ? GzipDecompressorStream(open(filename, "r")) : open(filename, "r")

    try
        for line in eachline(io)
            # Skip header/comment lines
            startswith(line, '#') && continue

            fields = split(line, '\t')
            length(fields) >= 6 || continue

            chr = fields[1]
            pos = fields[2]
            ref = fields[3]
            alt = fields[4]
            phred = tryparse(Float64, fields[6])

            if phred !== nothing
                var_id = "$chr:$pos:$ref:$alt"
                scores[var_id] = phred
            end
        end
    finally
        close(io)
    end

    return scores
end

# ==============================================================================
# Utility Functions
# ==============================================================================

"""
    get_field(fields::Vector{<:AbstractString}, col::Dict, name::String, default::String) -> String

Safely get a field from parsed line.
"""
function get_field(fields::Vector{<:AbstractString}, col::Dict{String,Int},
                   name::String, default::String)::String
    idx = get(col, name, 0)
    if idx > 0 && idx <= length(fields)
        val = String(fields[idx])
        return val == "." ? default : val
    end
    return default
end

"""
    parse_float(s::String) -> Float64

Parse string to Float64, returning NaN for invalid/missing values.
"""
function parse_float(s::String)::Float64
    isempty(s) && return NaN
    s == "." && return NaN
    parsed = tryparse(Float64, s)
    return parsed === nothing ? NaN : parsed
end

"""
    extract_score_from_prediction(pred::String) -> Float64

Extract numeric score from prediction string like "damaging(0.95)".
"""
function extract_score_from_prediction(pred::String)::Float64
    isempty(pred) && return NaN

    # Look for number in parentheses
    m = match(r"\(([\d.]+)\)", pred)
    if m !== nothing
        return parse(Float64, m.captures[1])
    end

    return NaN
end

"""
    consequence_to_impact(consequence::String) -> String

Map VEP consequence to impact level.
"""
function consequence_to_impact(consequence::String)::String
    consequence = lowercase(consequence)

    high_impact = ["transcript_ablation", "splice_acceptor_variant", "splice_donor_variant",
                   "stop_gained", "frameshift_variant", "stop_lost", "start_lost"]

    moderate_impact = ["inframe_insertion", "inframe_deletion", "missense_variant",
                       "protein_altering_variant"]

    low_impact = ["splice_region_variant", "incomplete_terminal_codon_variant",
                  "start_retained_variant", "stop_retained_variant", "synonymous_variant"]

    if any(c -> occursin(c, consequence), high_impact)
        return "HIGH"
    elseif any(c -> occursin(c, consequence), moderate_impact)
        return "MODERATE"
    elseif any(c -> occursin(c, consequence), low_impact)
        return "LOW"
    else
        return "MODIFIER"
    end
end

"""
    annovar_func_to_impact(func::String, exonic_func::String) -> String

Map ANNOVAR function annotation to impact level.
"""
function annovar_func_to_impact(func::String, exonic_func::String)::String
    func = lowercase(func)
    exonic_func = lowercase(exonic_func)

    if occursin("splicing", func) || occursin("frameshift", exonic_func) ||
       occursin("stopgain", exonic_func) || occursin("stoploss", exonic_func)
        return "HIGH"
    elseif occursin("nonsynonymous", exonic_func) || occursin("nonframeshift", exonic_func)
        return "MODERATE"
    elseif occursin("synonymous", exonic_func)
        return "LOW"
    elseif occursin("exonic", func)
        return "MODERATE"
    else
        return "MODIFIER"
    end
end

"""
    annotate_variants(variants::Vector{VariantInfo}, db::AnnotationDatabase) -> Vector{VariantInfo}

Add annotations from database to variant info objects.
"""
function annotate_variants(variants::Vector{VariantInfo},
                           db::AnnotationDatabase)::Vector{VariantInfo}
    annotated = VariantInfo[]

    for var in variants
        var_id = var.id
        alt_id = "$(var.chromosome):$(var.position):$(var.ref):$(join(var.alt, ","))"

        # Look up annotation
        annots = get(db.annotations, var_id, get(db.annotations, alt_id, nothing))

        new_info = copy(var.info)

        if annots !== nothing && !isempty(annots)
            # Use first annotation (could be refined for multiple transcripts)
            annot = annots[1]

            new_info["GENE"] = annot.gene
            new_info["CONSEQUENCE"] = annot.consequence
            new_info["IMPACT"] = annot.impact

            if !isnan(annot.cadd_phred)
                new_info["CADD_PHRED"] = annot.cadd_phred
            end
            if !isnan(annot.polyphen_score)
                new_info["POLYPHEN_SCORE"] = annot.polyphen_score
            end
            if !isnan(annot.sift_score)
                new_info["SIFT_SCORE"] = annot.sift_score
            end
        end

        new_var = VariantInfo(
            var.id, var.chromosome, var.position, var.ref, var.alt,
            var.qual, var.filter, new_info, var.variant_type
        )

        push!(annotated, new_var)
    end

    return annotated
end

"""
    get_annotations_for_gene(db::AnnotationDatabase, gene::String) -> Vector{VariantAnnotation}

Get all variant annotations for a gene.
"""
function get_annotations_for_gene(db::AnnotationDatabase,
                                   gene::String)::Vector{VariantAnnotation}
    if !haskey(db.gene_index, gene)
        return VariantAnnotation[]
    end

    result = VariantAnnotation[]
    for var_id in db.gene_index[gene]
        if haskey(db.annotations, var_id)
            append!(result, db.annotations[var_id])
        end
    end

    return result
end

# Import for gzip support
using CodecZlib: GzipDecompressorStream
