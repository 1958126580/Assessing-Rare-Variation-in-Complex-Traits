# ==============================================================================
# Pathogenicity Prediction Integration
# ==============================================================================
#
# Methods for integrating pathogenicity predictions for variant prioritization.
#
# Based on: Zeggini & Morris, Chapter 5 - Functional Annotation
# ==============================================================================

"""
    PathogenicityPrediction

Pathogenicity predictions for a variant.

# Fields
- `cadd::Float64`: CADD Phred score
- `revel::Float64`: REVEL score
- `dann::Float64`: DANN score
- `sift::Float64`: SIFT score
- `polyphen::Float64`: PolyPhen-2 score
- `mutation_assessor::Float64`: MutationAssessor score
- `clinvar::String`: ClinVar clinical significance
"""
struct PathogenicityPrediction
    cadd::Float64
    revel::Float64
    dann::Float64
    sift::Float64
    polyphen::Float64
    mutation_assessor::Float64
    clinvar::String

    PathogenicityPrediction(; cadd::Float64=NaN, revel::Float64=NaN,
                             dann::Float64=NaN, sift::Float64=NaN,
                             polyphen::Float64=NaN, mutation_assessor::Float64=NaN,
                             clinvar::String="") =
        new(cadd, revel, dann, sift, polyphen, mutation_assessor, clinvar)
end

"""
    load_cadd_scores(filename::String) -> Dict{String, Float64}

Load CADD scores from file.

# Arguments
- `filename`: Path to CADD annotation file

# Returns
- Dictionary mapping "chr:pos:ref:alt" to CADD Phred score
"""
function load_cadd_scores(filename::String)::Dict{String, Float64}
    scores = Dict{String, Float64}()

    open(filename) do f
        for line in eachline(f)
            startswith(line, '#') && continue
            parts = split(line, '\t')

            if length(parts) >= 6
                chr = parts[1]
                pos = parts[2]
                ref = parts[3]
                alt = parts[4]
                # Raw score in column 5, Phred score in column 6
                phred = tryparse(Float64, parts[6])

                if phred !== nothing
                    key = "$chr:$pos:$ref:$alt"
                    scores[key] = phred
                end
            end
        end
    end

    return scores
end

"""
    load_revel_scores(filename::String) -> Dict{String, Float64}

Load REVEL ensemble scores.

# Arguments
- `filename`: Path to REVEL score file

# Returns
- Dictionary mapping variant to REVEL score
"""
function load_revel_scores(filename::String)::Dict{String, Float64}
    scores = Dict{String, Float64}()

    open(filename) do f
        for line in eachline(f)
            startswith(line, '#') && continue
            startswith(line, "chr") && continue  # Header

            parts = split(line, ',')
            if length(parts) >= 7
                chr = parts[1]
                pos = parts[3]
                ref = parts[4]
                alt = parts[5]
                score = tryparse(Float64, parts[7])

                if score !== nothing
                    key = "$chr:$pos:$ref:$alt"
                    scores[key] = score
                end
            end
        end
    end

    return scores
end

"""
    cadd_pathogenicity(score::Float64) -> String

Interpret CADD score for pathogenicity.

# Arguments
- `score`: CADD Phred score

# Returns
- Interpretation string

# Thresholds (Kircher et al. 2014)
- CADD >= 20: Top 1% most deleterious
- CADD >= 15: Suggested deleterious threshold
- CADD >= 10: Top 10% most deleterious
"""
function cadd_pathogenicity(score::Float64)::String
    if isnan(score)
        return "unknown"
    elseif score >= 30
        return "likely_pathogenic"
    elseif score >= 20
        return "possibly_pathogenic"
    elseif score >= 15
        return "uncertain"
    elseif score >= 10
        return "possibly_benign"
    else
        return "likely_benign"
    end
end

"""
    revel_pathogenicity(score::Float64) -> String

Interpret REVEL score for pathogenicity.

# Arguments
- `score`: REVEL score (0-1)

# Returns
- Interpretation string

# Thresholds (Ioannidis et al. 2016)
- REVEL >= 0.75: Likely pathogenic
- REVEL >= 0.5: Possibly pathogenic
- REVEL < 0.25: Likely benign
"""
function revel_pathogenicity(score::Float64)::String
    if isnan(score)
        return "unknown"
    elseif score >= 0.75
        return "likely_pathogenic"
    elseif score >= 0.5
        return "possibly_pathogenic"
    elseif score >= 0.25
        return "uncertain"
    else
        return "likely_benign"
    end
end

"""
    sift_pathogenicity(score::Float64) -> String

Interpret SIFT score for pathogenicity.

# Arguments
- `score`: SIFT score (0-1, lower = more deleterious)

# Returns
- Interpretation string
"""
function sift_pathogenicity(score::Float64)::String
    if isnan(score)
        return "unknown"
    elseif score < 0.05
        return "deleterious"
    else
        return "tolerated"
    end
end

"""
    polyphen_pathogenicity(score::Float64) -> String

Interpret PolyPhen-2 score for pathogenicity.

# Arguments
- `score`: PolyPhen-2 score (0-1, higher = more damaging)

# Returns
- Interpretation string
"""
function polyphen_pathogenicity(score::Float64)::String
    if isnan(score)
        return "unknown"
    elseif score > 0.908
        return "probably_damaging"
    elseif score > 0.446
        return "possibly_damaging"
    else
        return "benign"
    end
end

"""
    combined_pathogenicity_score(pred::PathogenicityPrediction;
                                 method::Symbol=:weighted_mean) -> Float64

Combine multiple pathogenicity predictions into single score.

# Arguments
- `pred`: Pathogenicity predictions
- `method`: Combination method (:weighted_mean, :max, :voting)

# Returns
- Combined score (0-1, higher = more pathogenic)
"""
function combined_pathogenicity_score(pred::PathogenicityPrediction;
                                      method::Symbol=:weighted_mean)::Float64
    # Normalize all scores to 0-1 scale (higher = more pathogenic)
    scores = Float64[]
    weights = Float64[]

    # CADD (Phred scale, typically 0-40)
    if !isnan(pred.cadd)
        push!(scores, clamp(pred.cadd / 40, 0.0, 1.0))
        push!(weights, 0.3)  # Higher weight for CADD
    end

    # REVEL (already 0-1)
    if !isnan(pred.revel)
        push!(scores, pred.revel)
        push!(weights, 0.3)
    end

    # DANN (already 0-1)
    if !isnan(pred.dann)
        push!(scores, pred.dann)
        push!(weights, 0.15)
    end

    # SIFT (0-1, invert so higher = more pathogenic)
    if !isnan(pred.sift)
        push!(scores, 1.0 - pred.sift)
        push!(weights, 0.125)
    end

    # PolyPhen (already 0-1, higher = more damaging)
    if !isnan(pred.polyphen)
        push!(scores, pred.polyphen)
        push!(weights, 0.125)
    end

    if isempty(scores)
        return NaN
    end

    if method == :weighted_mean
        return sum(scores .* weights) / sum(weights)
    elseif method == :max
        return maximum(scores)
    elseif method == :voting
        # Majority voting (>0.5 is pathogenic)
        return mean(scores .> 0.5)
    else
        return mean(scores)
    end
end

"""
    classify_pathogenicity(pred::PathogenicityPrediction) -> String

Classify variant pathogenicity using ACMG-style categories.

# Arguments
- `pred`: Pathogenicity predictions

# Returns
- Classification: "pathogenic", "likely_pathogenic", "uncertain",
                  "likely_benign", "benign"
"""
function classify_pathogenicity(pred::PathogenicityPrediction)::String
    score = combined_pathogenicity_score(pred)

    # ClinVar takes precedence if available
    clinvar_lower = lowercase(pred.clinvar)
    if occursin("pathogenic", clinvar_lower) && !occursin("likely", clinvar_lower)
        return "pathogenic"
    elseif occursin("likely pathogenic", clinvar_lower)
        return "likely_pathogenic"
    elseif occursin("benign", clinvar_lower) && !occursin("likely", clinvar_lower)
        return "benign"
    elseif occursin("likely benign", clinvar_lower)
        return "likely_benign"
    end

    # Fall back to computational predictions
    if isnan(score)
        return "uncertain"
    elseif score >= 0.8
        return "likely_pathogenic"
    elseif score >= 0.6
        return "uncertain"
    elseif score >= 0.3
        return "likely_benign"
    else
        return "benign"
    end
end

"""
    pathogenicity_weight(pred::PathogenicityPrediction) -> Float64

Convert pathogenicity prediction to analysis weight.

# Arguments
- `pred`: Pathogenicity predictions

# Returns
- Weight for variant analysis (0-1)
"""
function pathogenicity_weight(pred::PathogenicityPrediction)::Float64
    classification = classify_pathogenicity(pred)

    weights = Dict(
        "pathogenic" => 1.0,
        "likely_pathogenic" => 0.9,
        "uncertain" => 0.5,
        "likely_benign" => 0.2,
        "benign" => 0.1
    )

    return get(weights, classification, 0.5)
end

"""
    filter_by_pathogenicity(predictions::Vector{PathogenicityPrediction};
                            min_score::Float64=0.5) -> Vector{Bool}

Filter variants by pathogenicity score.

# Arguments
- `predictions`: Vector of pathogenicity predictions
- `min_score`: Minimum combined score

# Returns
- Boolean vector indicating variants passing filter
"""
function filter_by_pathogenicity(predictions::Vector{PathogenicityPrediction};
                                 min_score::Float64=0.5)::Vector{Bool}
    passed = Bool[]

    for pred in predictions
        score = combined_pathogenicity_score(pred)
        push!(passed, !isnan(score) && score >= min_score)
    end

    return passed
end

"""
    prioritize_variants(predictions::Vector{PathogenicityPrediction},
                        variant_ids::Vector{String}) -> Vector{Tuple{String, Float64, String}}

Prioritize variants by pathogenicity.

# Arguments
- `predictions`: Pathogenicity predictions
- `variant_ids`: Variant identifiers

# Returns
- Vector of (variant_id, score, classification) sorted by score
"""
function prioritize_variants(predictions::Vector{PathogenicityPrediction},
                             variant_ids::Vector{String})::Vector{Tuple{String, Float64, String}}
    results = Tuple{String, Float64, String}[]

    for (id, pred) in zip(variant_ids, predictions)
        score = combined_pathogenicity_score(pred)
        class = classify_pathogenicity(pred)
        push!(results, (id, score, class))
    end

    # Sort by score descending
    sort!(results, by=x -> isnan(x[2]) ? -Inf : x[2], rev=true)

    return results
end

"""
    pathogenicity_summary(predictions::Vector{PathogenicityPrediction}) -> Dict{String, Any}

Summarize pathogenicity predictions.

# Arguments
- `predictions`: Vector of predictions

# Returns
- Summary statistics
"""
function pathogenicity_summary(predictions::Vector{PathogenicityPrediction})::Dict{String, Any}
    n = length(predictions)

    scores = [combined_pathogenicity_score(p) for p in predictions]
    valid_scores = filter(!isnan, scores)

    classifications = [classify_pathogenicity(p) for p in predictions]
    class_counts = Dict{String, Int}()
    for c in classifications
        class_counts[c] = get(class_counts, c, 0) + 1
    end

    return Dict{String, Any}(
        "n_total" => n,
        "n_with_scores" => length(valid_scores),
        "mean_score" => isempty(valid_scores) ? NaN : mean(valid_scores),
        "max_score" => isempty(valid_scores) ? NaN : maximum(valid_scores),
        "classifications" => class_counts,
        "pct_pathogenic" => get(class_counts, "pathogenic", 0) / n * 100,
        "pct_likely_pathogenic" => get(class_counts, "likely_pathogenic", 0) / n * 100
    )
end

"""
    clinvar_significance_to_score(significance::String) -> Float64

Convert ClinVar clinical significance to numeric score.

# Arguments
- `significance`: ClinVar significance string

# Returns
- Numeric score (0-1)
"""
function clinvar_significance_to_score(significance::String)::Float64
    sig_lower = lowercase(significance)

    if occursin("pathogenic", sig_lower)
        if occursin("likely", sig_lower)
            return 0.85
        else
            return 1.0
        end
    elseif occursin("benign", sig_lower)
        if occursin("likely", sig_lower)
            return 0.15
        else
            return 0.0
        end
    elseif occursin("uncertain", sig_lower) || occursin("vus", sig_lower)
        return 0.5
    elseif occursin("conflicting", sig_lower)
        return 0.5
    else
        return NaN
    end
end

