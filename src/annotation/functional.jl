# ==============================================================================
# Functional Annotation for Rare Variants
# ==============================================================================
#
# Methods for incorporating functional annotations into rare variant analysis,
# including prediction of variant effects and annotation-based weighting.
#
# Based on: Zeggini & Morris, Chapter 6 - Variant Weighting and Annotation
# ==============================================================================

"""
    FunctionalAnnotation

Functional annotation for a variant.

# Fields
- `variant_id::String`: Variant identifier
- `consequence::String`: Predicted consequence
- `impact::Symbol`: Impact level (:high, :moderate, :low, :modifier)
- `gene::String`: Gene symbol
- `transcript::String`: Transcript ID
- `protein_position::Int`: Position in protein
- `amino_acid_change::String`: Amino acid change
- `scores::Dict{String,Float64}`: Prediction scores
"""
struct FunctionalAnnotation
    variant_id::String
    consequence::String
    impact::Symbol
    gene::String
    transcript::String
    protein_position::Int
    amino_acid_change::String
    scores::Dict{String, Float64}
end

"""
    consequence_impact(consequence::String) -> Symbol

Map variant consequence to impact level.

# Arguments
- `consequence`: VEP-style consequence term

# Returns
- Impact level symbol
"""
function consequence_impact(consequence::String)::Symbol
    high_impact = [
        "transcript_ablation", "splice_acceptor_variant", "splice_donor_variant",
        "stop_gained", "frameshift_variant", "stop_lost", "start_lost",
        "transcript_amplification"
    ]

    moderate_impact = [
        "inframe_insertion", "inframe_deletion", "missense_variant",
        "protein_altering_variant"
    ]

    low_impact = [
        "splice_region_variant", "synonymous_variant", "start_retained_variant",
        "stop_retained_variant", "incomplete_terminal_codon_variant"
    ]

    if any(c -> occursin(c, lowercase(consequence)), high_impact)
        return :high
    elseif any(c -> occursin(c, lowercase(consequence)), moderate_impact)
        return :moderate
    elseif any(c -> occursin(c, lowercase(consequence)), low_impact)
        return :low
    else
        return :modifier
    end
end

"""
    functional_weight(annotation::FunctionalAnnotation;
                       method::Symbol=:combined) -> Float64

Compute functional weight for a variant based on annotation.

# Arguments
- `annotation`: Functional annotation
- `method`: Weighting method

# Returns
- Weight (higher = more likely deleterious)

# Methods
- `:impact`: Weight by impact level only
- `:sift`: Use SIFT score
- `:polyphen`: Use PolyPhen-2 score
- `:cadd`: Use CADD score
- `:combined`: Combine multiple scores
"""
function functional_weight(annotation::FunctionalAnnotation;
                            method::Symbol=:combined)::Float64
    if method == :impact
        return impact_weight(annotation.impact)
    elseif method == :sift
        sift = get(annotation.scores, "sift", NaN)
        if isnan(sift)
            return impact_weight(annotation.impact)
        end
        # SIFT: lower = more deleterious
        return 1 - sift
    elseif method == :polyphen
        pp = get(annotation.scores, "polyphen", NaN)
        if isnan(pp)
            return impact_weight(annotation.impact)
        end
        # PolyPhen: higher = more deleterious
        return pp
    elseif method == :cadd
        cadd = get(annotation.scores, "cadd_phred", NaN)
        if isnan(cadd)
            return impact_weight(annotation.impact)
        end
        # CADD: higher = more deleterious, typical range 0-40+
        return min(1.0, cadd / 40)
    elseif method == :combined
        return combined_functional_weight(annotation)
    else
        return impact_weight(annotation.impact)
    end
end

"""
    impact_weight(impact::Symbol) -> Float64

Weight by impact level.

# Arguments
- `impact`: Impact level

# Returns
- Weight
"""
function impact_weight(impact::Symbol)::Float64
    if impact == :high
        return 1.0
    elseif impact == :moderate
        return 0.75
    elseif impact == :low
        return 0.25
    else
        return 0.1
    end
end

"""
    combined_functional_weight(annotation::FunctionalAnnotation) -> Float64

Compute combined functional weight using multiple scores.

Combines:
- Impact level
- SIFT
- PolyPhen-2
- CADD
- Conservation (if available)
"""
function combined_functional_weight(annotation::FunctionalAnnotation)::Float64
    weights = Float64[]
    weights_sum = Float64[]

    # Impact-based weight
    push!(weights, impact_weight(annotation.impact))
    push!(weights_sum, 1.0)

    # SIFT
    sift = get(annotation.scores, "sift", NaN)
    if !isnan(sift)
        push!(weights, 1 - sift)
        push!(weights_sum, 1.0)
    end

    # PolyPhen
    pp = get(annotation.scores, "polyphen", NaN)
    if !isnan(pp)
        push!(weights, pp)
        push!(weights_sum, 1.0)
    end

    # CADD
    cadd = get(annotation.scores, "cadd_phred", NaN)
    if !isnan(cadd)
        push!(weights, min(1.0, cadd / 30))
        push!(weights_sum, 1.5)  # Give CADD more weight
    end

    # REVEL (meta-predictor)
    revel = get(annotation.scores, "revel", NaN)
    if !isnan(revel)
        push!(weights, revel)
        push!(weights_sum, 1.5)
    end

    # Conservation (phyloP, GERP)
    phylop = get(annotation.scores, "phylop", NaN)
    if !isnan(phylop)
        # phyloP typically -20 to +10, positive = conserved
        push!(weights, min(1.0, max(0.0, (phylop + 5) / 15)))
        push!(weights_sum, 0.5)
    end

    gerp = get(annotation.scores, "gerp", NaN)
    if !isnan(gerp)
        # GERP typically -12 to +6, positive = conserved
        push!(weights, min(1.0, max(0.0, (gerp + 3) / 9)))
        push!(weights_sum, 0.5)
    end

    if isempty(weights)
        return 0.5
    end

    # Weighted average
    return sum(weights .* weights_sum) / sum(weights_sum)
end

"""
    compute_variant_weights(annotations::Vector{FunctionalAnnotation},
                             mafs::Vector{Float64};
                             method::Symbol=:combined,
                             maf_weight::Symbol=:beta) -> Vector{Float64}

Compute weights for variants combining functional and MAF-based weights.

# Arguments
- `annotations`: Functional annotations
- `mafs`: Minor allele frequencies
- `method`: Functional weighting method
- `maf_weight`: MAF weighting method (:beta, :madsen_browning, :none)

# Returns
- Vector of weights
"""
function compute_variant_weights(annotations::Vector{FunctionalAnnotation},
                                  mafs::Vector{Float64};
                                  method::Symbol=:combined,
                                  maf_weight::Symbol=:beta)::Vector{Float64}
    n = length(annotations)

    if n != length(mafs)
        error("Number of annotations must match number of MAFs")
    end

    # Functional weights
    func_weights = [functional_weight(a, method=method) for a in annotations]

    # MAF weights
    maf_weights = if maf_weight == :beta
        beta_weights(mafs)
    elseif maf_weight == :madsen_browning
        madsen_browning_weights(mafs)
    else
        ones(n)
    end

    # Combine (multiply)
    return func_weights .* maf_weights
end

"""
    annotate_with_weights(variants::Vector{VariantInfo},
                           annotations::Dict{String, FunctionalAnnotation};
                           method::Symbol=:combined) -> Vector{Float64}

Annotate variants and compute weights.

# Arguments
- `variants`: Variant information
- `annotations`: Dictionary of annotations by variant ID
- `method`: Weighting method

# Returns
- Vector of weights
"""
function annotate_with_weights(variants::Vector{VariantInfo},
                                annotations::Dict{String, FunctionalAnnotation};
                                method::Symbol=:combined)::Vector{Float64}
    weights = Float64[]

    for v in variants
        if haskey(annotations, v.id)
            w = functional_weight(annotations[v.id], method=method)
        else
            # Default weight for unannotated variants
            w = 0.5
        end
        push!(weights, w)
    end

    return weights
end

"""
    load_vep_annotations(filename::String) -> Vector{FunctionalAnnotation}

Load annotations from VEP output file.

# Arguments
- `filename`: Path to VEP output

# Returns
- Vector of annotations
"""
function load_vep_annotations(filename::String)::Vector{FunctionalAnnotation}
    annotations = FunctionalAnnotation[]

    open(filename, "r") do io
        for line in eachline(io)
            startswith(line, "#") && continue
            isempty(strip(line)) && continue

            fields = split(line, '\t')

            if length(fields) < 10
                continue
            end

            variant_id = fields[1]
            consequence = fields[7]
            gene = fields[4]
            transcript = fields[5]

            # Parse extra field for scores
            scores = Dict{String, Float64}()
            if length(fields) >= 14
                extra = fields[14]
                for part in split(extra, ';')
                    kv = split(part, '=')
                    if length(kv) == 2
                        key = kv[1]
                        val = tryparse(Float64, kv[2])
                        if val !== nothing
                            scores[lowercase(key)] = val
                        end
                    end
                end
            end

            # Parse protein position
            protein_pos = 0
            if length(fields) >= 10
                pos_str = fields[10]
                pos = tryparse(Int, split(pos_str, '-')[1])
                if pos !== nothing
                    protein_pos = pos
                end
            end

            # Amino acid change
            aa_change = length(fields) >= 11 ? fields[11] : ""

            push!(annotations, FunctionalAnnotation(
                variant_id, consequence, consequence_impact(consequence),
                gene, transcript, protein_pos, aa_change, scores
            ))
        end
    end

    return annotations
end

"""
    load_cadd_scores(filename::String) -> Dict{String, Float64}

Load CADD scores from file.

# Arguments
- `filename`: Path to CADD scores file

# Returns
- Dictionary of variant ID to CADD PHRED score
"""
function load_cadd_scores(filename::String)::Dict{String, Float64}
    scores = Dict{String, Float64}()

    open(filename, "r") do io
        for line in eachline(io)
            startswith(line, "#") && continue
            isempty(strip(line)) && continue

            fields = split(line, '\t')

            if length(fields) >= 6
                chr = fields[1]
                pos = fields[2]
                ref = fields[3]
                alt = fields[4]
                phred = tryparse(Float64, fields[6])

                if phred !== nothing
                    variant_id = "$chr:$pos:$ref:$alt"
                    scores[variant_id] = phred
                end
            end
        end
    end

    return scores
end

"""
    summarize_annotations(annotations::Vector{FunctionalAnnotation}) -> Dict{String, Any}

Summarize functional annotations.

# Arguments
- `annotations`: Vector of annotations

# Returns
- Summary statistics
"""
function summarize_annotations(annotations::Vector{FunctionalAnnotation})::Dict{String, Any}
    n = length(annotations)

    if n == 0
        return Dict{String, Any}("n_variants" => 0)
    end

    # Count by impact
    impact_counts = Dict{Symbol, Int}()
    for a in annotations
        impact_counts[a.impact] = get(impact_counts, a.impact, 0) + 1
    end

    # Count by consequence
    consequence_counts = Dict{String, Int}()
    for a in annotations
        consequence_counts[a.consequence] = get(consequence_counts, a.consequence, 0) + 1
    end

    # Score statistics
    cadd_scores = [get(a.scores, "cadd_phred", NaN) for a in annotations]
    valid_cadd = filter(!isnan, cadd_scores)

    sift_scores = [get(a.scores, "sift", NaN) for a in annotations]
    valid_sift = filter(!isnan, sift_scores)

    Dict{String, Any}(
        "n_variants" => n,
        "impact_counts" => impact_counts,
        "consequence_counts" => consequence_counts,
        "n_high_impact" => get(impact_counts, :high, 0),
        "n_moderate_impact" => get(impact_counts, :moderate, 0),
        "cadd_mean" => isempty(valid_cadd) ? NaN : mean(valid_cadd),
        "cadd_median" => isempty(valid_cadd) ? NaN : median(valid_cadd),
        "sift_mean" => isempty(valid_sift) ? NaN : mean(valid_sift),
        "n_deleterious_sift" => count(s -> s < 0.05, valid_sift)
    )
end

