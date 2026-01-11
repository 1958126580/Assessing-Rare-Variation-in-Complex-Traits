# ==============================================================================
# Conservation Score Integration
# ==============================================================================
#
# Methods for integrating evolutionary conservation scores for variant weighting.
#
# Based on: Zeggini & Morris, Chapter 5 - Functional Annotation
# ==============================================================================

"""
    ConservationScore

Conservation score for a variant.

# Fields
- `phylop::Float64`: PhyloP score
- `phastcons::Float64`: PhastCons score
- `gerp::Float64`: GERP++ score
- `siphy::Float64`: SiPhy score
"""
struct ConservationScore
    phylop::Float64
    phastcons::Float64
    gerp::Float64
    siphy::Float64

    ConservationScore(; phylop::Float64=NaN, phastcons::Float64=NaN,
                       gerp::Float64=NaN, siphy::Float64=NaN) =
        new(phylop, phastcons, gerp, siphy)
end

"""
    load_phylop_scores(filename::String) -> Dict{String, Float64}

Load PhyloP conservation scores from file.

# Arguments
- `filename`: Path to PhyloP score file (bigWig or tab-delimited)

# Returns
- Dictionary mapping "chr:pos" to PhyloP score
"""
function load_phylop_scores(filename::String)::Dict{String, Float64}
    scores = Dict{String, Float64}()

    open(filename) do f
        for line in eachline(f)
            startswith(line, '#') && continue
            parts = split(line, '\t')

            if length(parts) >= 3
                chr = parts[1]
                pos = parts[2]
                score = tryparse(Float64, parts[3])

                if score !== nothing
                    key = "$chr:$pos"
                    scores[key] = score
                end
            end
        end
    end

    return scores
end

"""
    load_phastcons_scores(filename::String) -> Dict{String, Float64}

Load PhastCons conservation scores.

# Arguments
- `filename`: Path to PhastCons score file

# Returns
- Dictionary mapping "chr:pos" to PhastCons score
"""
function load_phastcons_scores(filename::String)::Dict{String, Float64}
    scores = Dict{String, Float64}()

    open(filename) do f
        for line in eachline(f)
            startswith(line, '#') && continue
            parts = split(line, '\t')

            if length(parts) >= 3
                chr = parts[1]
                pos = parts[2]
                score = tryparse(Float64, parts[3])

                if score !== nothing
                    key = "$chr:$pos"
                    scores[key] = score
                end
            end
        end
    end

    return scores
end

"""
    load_gerp_scores(filename::String) -> Dict{String, Float64}

Load GERP++ rejected substitution scores.

# Arguments
- `filename`: Path to GERP score file

# Returns
- Dictionary mapping "chr:pos" to GERP RS score
"""
function load_gerp_scores(filename::String)::Dict{String, Float64}
    scores = Dict{String, Float64}()

    open(filename) do f
        for line in eachline(f)
            startswith(line, '#') && continue
            parts = split(line, '\t')

            if length(parts) >= 4
                chr = parts[1]
                pos = parts[2]
                # GERP files may have neutral rate and RS score
                score = tryparse(Float64, parts[end])

                if score !== nothing
                    key = "$chr:$pos"
                    scores[key] = score
                end
            end
        end
    end

    return scores
end

"""
    phylop_weight(score::Float64; scale::Symbol=:linear) -> Float64

Convert PhyloP score to weight.

# Arguments
- `score`: PhyloP score
- `scale`: Scaling method (:linear, :exponential)

# Returns
- Weight in [0, 1]

# Details
PhyloP scores:
- Positive: conserved (slower evolution than neutral)
- Negative: accelerated evolution
- Higher positive values = more conserved
"""
function phylop_weight(score::Float64; scale::Symbol=:linear)::Float64
    if isnan(score)
        return 0.5  # Default weight for missing
    end

    if scale == :linear
        # Map [-20, 20] to [0, 1]
        return clamp((score + 20) / 40, 0.0, 1.0)
    else  # exponential
        # Emphasize highly conserved sites
        return 1.0 / (1.0 + exp(-score / 2))
    end
end

"""
    phastcons_weight(score::Float64) -> Float64

Convert PhastCons score to weight.

# Arguments
- `score`: PhastCons probability (0-1)

# Returns
- Weight (same as input for PhastCons)

# Details
PhastCons scores are already probabilities of conservation [0, 1].
"""
function phastcons_weight(score::Float64)::Float64
    if isnan(score)
        return 0.5
    end
    return clamp(score, 0.0, 1.0)
end

"""
    gerp_weight(score::Float64; threshold::Float64=2.0) -> Float64

Convert GERP++ RS score to weight.

# Arguments
- `score`: GERP rejected substitution score
- `threshold`: RS score threshold for "conserved"

# Returns
- Weight in [0, 1]

# Details
GERP RS scores:
- RS > 0: Fewer substitutions than expected (conserved)
- RS > 2: Conventionally considered "constrained"
- Higher values = more conserved
"""
function gerp_weight(score::Float64; threshold::Float64=2.0)::Float64
    if isnan(score)
        return 0.5
    end

    # Sigmoid transformation centered at threshold
    return 1.0 / (1.0 + exp(-(score - threshold)))
end

"""
    combined_conservation_weight(cons::ConservationScore;
                                 method::Symbol=:mean,
                                 weights::Vector{Float64}=Float64[]) -> Float64

Combine multiple conservation scores into single weight.

# Arguments
- `cons`: Conservation scores
- `method`: Combination method (:mean, :max, :weighted)
- `weights`: Weights for each score type (for :weighted method)

# Returns
- Combined conservation weight
"""
function combined_conservation_weight(cons::ConservationScore;
                                      method::Symbol=:mean,
                                      weights::Vector{Float64}=Float64[])::Float64
    # Convert to weights
    w_phylop = phylop_weight(cons.phylop)
    w_phastcons = phastcons_weight(cons.phastcons)
    w_gerp = gerp_weight(cons.gerp)
    w_siphy = isnan(cons.siphy) ? 0.5 : clamp(cons.siphy / 20, 0.0, 1.0)

    all_weights = [w_phylop, w_phastcons, w_gerp, w_siphy]
    valid = .!isnan.(all_weights)

    if !any(valid)
        return 0.5
    end

    if method == :mean
        return mean(all_weights[valid])
    elseif method == :max
        return maximum(all_weights[valid])
    elseif method == :weighted
        if isempty(weights)
            weights = [0.25, 0.25, 0.25, 0.25]
        end
        return sum(all_weights .* weights) / sum(weights[valid])
    else
        return mean(all_weights[valid])
    end
end

"""
    identify_constrained_elements(scores::Vector{Float64}, positions::Vector{Int};
                                  threshold::Float64=2.0,
                                  min_length::Int=10) -> Vector{Tuple{Int, Int}}

Identify contiguous constrained elements from conservation scores.

# Arguments
- `scores`: Conservation scores (e.g., PhyloP or GERP)
- `positions`: Genomic positions
- `threshold`: Score threshold for constraint
- `min_length`: Minimum element length in bp

# Returns
- Vector of (start, end) positions for constrained elements
"""
function identify_constrained_elements(scores::Vector{Float64}, positions::Vector{Int};
                                       threshold::Float64=2.0,
                                       min_length::Int=10)::Vector{Tuple{Int, Int}}
    elements = Tuple{Int, Int}[]

    # Sort by position
    order = sortperm(positions)
    sorted_pos = positions[order]
    sorted_scores = scores[order]

    n = length(positions)
    i = 1

    while i <= n
        # Skip until we find a constrained position
        while i <= n && (isnan(sorted_scores[i]) || sorted_scores[i] < threshold)
            i += 1
        end

        if i > n
            break
        end

        # Start of element
        start_pos = sorted_pos[i]
        end_pos = start_pos

        # Extend element
        while i <= n && !isnan(sorted_scores[i]) && sorted_scores[i] >= threshold
            end_pos = sorted_pos[i]
            i += 1
        end

        # Check minimum length
        if end_pos - start_pos + 1 >= min_length
            push!(elements, (start_pos, end_pos))
        end
    end

    return elements
end

"""
    conservation_percentile(score::Float64, distribution::Vector{Float64}) -> Float64

Compute percentile of conservation score relative to genome-wide distribution.

# Arguments
- `score`: Conservation score
- `distribution`: Background distribution of scores

# Returns
- Percentile (0-100)
"""
function conservation_percentile(score::Float64, distribution::Vector{Float64})::Float64
    if isnan(score)
        return NaN
    end

    valid = filter(!isnan, distribution)
    if isempty(valid)
        return NaN
    end

    return 100.0 * count(x -> x <= score, valid) / length(valid)
end

"""
    load_conservation_scores(chr::String, start::Int, stop::Int;
                             phylop_file::String="",
                             phastcons_file::String="",
                             gerp_file::String="") -> Vector{ConservationScore}

Load conservation scores for a genomic region.

# Arguments
- `chr`: Chromosome
- `start`: Start position
- `stop`: End position
- `phylop_file`: PhyloP score file
- `phastcons_file`: PhastCons score file
- `gerp_file`: GERP score file

# Returns
- Vector of conservation scores for each position
"""
function load_conservation_scores(chr::String, start::Int, stop::Int;
                                  phylop_file::String="",
                                  phastcons_file::String="",
                                  gerp_file::String="")::Vector{ConservationScore}
    n_positions = stop - start + 1
    scores = [ConservationScore() for _ in 1:n_positions]

    # Load each score type if file provided
    if !isempty(phylop_file) && isfile(phylop_file)
        phylop = load_phylop_scores(phylop_file)
        for i in 1:n_positions
            pos = start + i - 1
            key = "$chr:$pos"
            if haskey(phylop, key)
                scores[i] = ConservationScore(phylop=phylop[key],
                                              phastcons=scores[i].phastcons,
                                              gerp=scores[i].gerp,
                                              siphy=scores[i].siphy)
            end
        end
    end

    if !isempty(phastcons_file) && isfile(phastcons_file)
        phastcons = load_phastcons_scores(phastcons_file)
        for i in 1:n_positions
            pos = start + i - 1
            key = "$chr:$pos"
            if haskey(phastcons, key)
                scores[i] = ConservationScore(phylop=scores[i].phylop,
                                              phastcons=phastcons[key],
                                              gerp=scores[i].gerp,
                                              siphy=scores[i].siphy)
            end
        end
    end

    if !isempty(gerp_file) && isfile(gerp_file)
        gerp = load_gerp_scores(gerp_file)
        for i in 1:n_positions
            pos = start + i - 1
            key = "$chr:$pos"
            if haskey(gerp, key)
                scores[i] = ConservationScore(phylop=scores[i].phylop,
                                              phastcons=scores[i].phastcons,
                                              gerp=gerp[key],
                                              siphy=scores[i].siphy)
            end
        end
    end

    return scores
end

"""
    conservation_summary(scores::Vector{ConservationScore}) -> Dict{String, Float64}

Summarize conservation scores for a region.

# Arguments
- `scores`: Vector of conservation scores

# Returns
- Summary statistics
"""
function conservation_summary(scores::Vector{ConservationScore})::Dict{String, Float64}
    phylop_scores = [s.phylop for s in scores if !isnan(s.phylop)]
    phastcons_scores = [s.phastcons for s in scores if !isnan(s.phastcons)]
    gerp_scores = [s.gerp for s in scores if !isnan(s.gerp)]

    return Dict{String, Float64}(
        "mean_phylop" => isempty(phylop_scores) ? NaN : mean(phylop_scores),
        "max_phylop" => isempty(phylop_scores) ? NaN : maximum(phylop_scores),
        "mean_phastcons" => isempty(phastcons_scores) ? NaN : mean(phastcons_scores),
        "max_phastcons" => isempty(phastcons_scores) ? NaN : maximum(phastcons_scores),
        "mean_gerp" => isempty(gerp_scores) ? NaN : mean(gerp_scores),
        "max_gerp" => isempty(gerp_scores) ? NaN : maximum(gerp_scores),
        "pct_constrained" => isempty(gerp_scores) ? NaN : count(g -> g > 2, gerp_scores) / length(gerp_scores)
    )
end

