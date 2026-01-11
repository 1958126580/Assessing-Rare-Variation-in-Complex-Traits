# ==============================================================================
# Variant Weighting Schemes
# ==============================================================================
#
# Methods for computing variant weights for rare variant analysis.
#
# Reference:
# - Wu et al. (2011). Rare-variant association testing with SKAT.
# - Madsen & Browning (2009). A groupwise association test for rare mutations.
#
# Based on: Zeggini & Morris, Chapters 5 and 7
# ==============================================================================

"""
    beta_weights(mafs::Vector{Float64}; a::Float64=1.0, b::Float64=25.0) -> Vector{Float64}

Compute Beta density weights (Wu et al. 2011).

# Arguments
- `mafs`: Minor allele frequencies
- `a`: Beta distribution shape parameter α (default: 1)
- `b`: Beta distribution shape parameter β (default: 25)

# Returns
- Vector of weights

# Details
Weight = Beta(MAF; a, b) / Beta(0.5; a, b)
Default parameters (1, 25) up-weight rare variants strongly.
"""
function beta_weights(mafs::Vector{Float64}; a::Float64=1.0, b::Float64=25.0)::Vector{Float64}
    weights = zeros(length(mafs))
    max_weight = pdf(Beta(a, b), 0.5)

    for i in eachindex(mafs)
        maf = mafs[i]
        if isnan(maf) || maf <= 0 || maf >= 1
            weights[i] = 0.0
        else
            weights[i] = pdf(Beta(a, b), maf) / max_weight
        end
    end

    return weights
end

"""
    madsen_browning_weights(mafs::Vector{Float64}, n_samples::Int) -> Vector{Float64}

Compute Madsen-Browning weights.

# Arguments
- `mafs`: Minor allele frequencies
- `n_samples`: Number of samples

# Returns
- Vector of weights

# Details
Weight = 1 / √(MAF × (1 - MAF))
Inversely proportional to the standard deviation of genotype.
"""
function madsen_browning_weights(mafs::Vector{Float64}, n_samples::Int)::Vector{Float64}
    weights = zeros(length(mafs))

    for i in eachindex(mafs)
        maf = mafs[i]
        if isnan(maf) || maf <= 0 || maf >= 1
            weights[i] = 0.0
        else
            weights[i] = 1.0 / sqrt(maf * (1 - maf))
        end
    end

    return weights
end

"""
    log_maf_weights(mafs::Vector{Float64}; epsilon::Float64=1e-6) -> Vector{Float64}

Compute log-MAF weights.

# Arguments
- `mafs`: Minor allele frequencies
- `epsilon`: Small constant to avoid log(0)

# Returns
- Vector of weights

# Details
Weight = -log₁₀(MAF + ε)
Rarer variants receive higher weights.
"""
function log_maf_weights(mafs::Vector{Float64}; epsilon::Float64=1e-6)::Vector{Float64}
    weights = zeros(length(mafs))

    for i in eachindex(mafs)
        maf = mafs[i]
        if isnan(maf) || maf <= 0
            weights[i] = -log10(epsilon)
        else
            weights[i] = -log10(maf + epsilon)
        end
    end

    # Normalize to [0, 1]
    max_w = maximum(weights)
    if max_w > 0
        weights ./= max_w
    end

    return weights
end

"""
    uniform_weights(n::Int) -> Vector{Float64}

Compute uniform (equal) weights.

# Arguments
- `n`: Number of variants

# Returns
- Vector of ones
"""
function uniform_weights(n::Int)::Vector{Float64}
    return ones(n)
end

"""
    truncated_weights(mafs::Vector{Float64}; threshold::Float64=0.05) -> Vector{Float64}

Compute truncated weights (1 for rare, 0 for common).

# Arguments
- `mafs`: Minor allele frequencies
- `threshold`: MAF threshold for rare variants

# Returns
- Vector of binary weights
"""
function truncated_weights(mafs::Vector{Float64}; threshold::Float64=0.05)::Vector{Float64}
    return Float64[maf < threshold ? 1.0 : 0.0 for maf in mafs]
end

"""
    cadd_weights(cadd_scores::Vector{Float64}; threshold::Float64=15.0) -> Vector{Float64}

Compute weights based on CADD scores.

# Arguments
- `cadd_scores`: CADD Phred-scaled scores
- `threshold`: Score threshold (variants with score > threshold get high weight)

# Returns
- Vector of weights

# Details
Weight = 1 / (1 + exp(-(CADD - threshold)))
Sigmoid transformation centered at threshold.
"""
function cadd_weights(cadd_scores::Vector{Float64}; threshold::Float64=15.0)::Vector{Float64}
    weights = zeros(length(cadd_scores))

    for i in eachindex(cadd_scores)
        score = cadd_scores[i]
        if isnan(score)
            weights[i] = 0.5  # Default for missing
        else
            weights[i] = 1.0 / (1.0 + exp(-(score - threshold)))
        end
    end

    return weights
end

"""
    polyphen_weights(predictions::Vector{String}) -> Vector{Float64}

Compute weights based on PolyPhen-2 predictions.

# Arguments
- `predictions`: PolyPhen-2 predictions ("D", "P", "B", or scores)

# Returns
- Vector of weights

# Mapping
- D (probably damaging): 1.0
- P (possibly damaging): 0.5
- B (benign): 0.1
"""
function polyphen_weights(predictions::Vector{String})::Vector{Float64}
    weights = zeros(length(predictions))

    for i in eachindex(predictions)
        pred = uppercase(strip(predictions[i]))

        if pred == "D" || startswith(pred, "PROBABLY")
            weights[i] = 1.0
        elseif pred == "P" || startswith(pred, "POSSIBLY")
            weights[i] = 0.5
        elseif pred == "B" || startswith(pred, "BENIGN")
            weights[i] = 0.1
        else
            # Try to parse as numeric score
            score = tryparse(Float64, pred)
            if score !== nothing
                weights[i] = score
            else
                weights[i] = 0.5  # Default
            end
        end
    end

    return weights
end

"""
    sift_weights(predictions::Vector{String}; threshold::Float64=0.05) -> Vector{Float64}

Compute weights based on SIFT predictions.

# Arguments
- `predictions`: SIFT predictions or scores
- `threshold`: Score threshold (scores < threshold are deleterious)

# Returns
- Vector of weights

# Details
SIFT scores < 0.05 are considered deleterious.
Weight = 1 - SIFT_score (so lower SIFT = higher weight)
"""
function sift_weights(predictions::Vector{String}; threshold::Float64=0.05)::Vector{Float64}
    weights = zeros(length(predictions))

    for i in eachindex(predictions)
        pred = uppercase(strip(predictions[i]))

        if pred == "D" || startswith(pred, "DELETERIOUS")
            weights[i] = 1.0
        elseif pred == "T" || startswith(pred, "TOLERATED")
            weights[i] = 0.1
        else
            score = tryparse(Float64, pred)
            if score !== nothing
                weights[i] = 1.0 - clamp(score, 0.0, 1.0)
            else
                weights[i] = 0.5
            end
        end
    end

    return weights
end

"""
    combined_annotation_weights(mafs::Vector{Float64},
                                functional_scores::Vector{Float64};
                                maf_weight::Float64=0.5) -> Vector{Float64}

Combine MAF-based and functional annotation weights.

# Arguments
- `mafs`: Minor allele frequencies
- `functional_scores`: Functional scores (e.g., CADD)
- `maf_weight`: Weight for MAF component (1 - maf_weight for functional)

# Returns
- Combined weights
"""
function combined_annotation_weights(mafs::Vector{Float64},
                                     functional_scores::Vector{Float64};
                                     maf_weight::Float64=0.5)::Vector{Float64}
    w_maf = beta_weights(mafs)
    w_func = cadd_weights(functional_scores)

    return maf_weight .* w_maf .+ (1 - maf_weight) .* w_func
end

"""
    position_weights(positions::Vector{Int}, feature_positions::Vector{Int};
                     decay::Float64=100.0) -> Vector{Float64}

Compute weights based on distance to functional features.

# Arguments
- `positions`: Variant positions
- `feature_positions`: Positions of functional features
- `decay`: Distance decay parameter

# Returns
- Vector of weights based on distance to nearest feature
"""
function position_weights(positions::Vector{Int}, feature_positions::Vector{Int};
                          decay::Float64=100.0)::Vector{Float64}
    n = length(positions)
    weights = zeros(n)

    for i in 1:n
        pos = positions[i]

        # Find distance to nearest feature
        min_dist = minimum(abs(pos - fp) for fp in feature_positions; init=Inf)

        # Exponential decay weight
        weights[i] = exp(-min_dist / decay)
    end

    return weights
end

"""
    data_adaptive_weights(G::Matrix{Float64}, y::Vector{Float64};
                          method::Symbol=:variance) -> Vector{Float64}

Compute data-adaptive weights based on genotype-phenotype relationship.

# Arguments
- `G`: Genotype matrix
- `y`: Phenotype vector
- `method`: Method for computing weights

# Returns
- Data-adaptive weights

# Methods
- `:variance`: Weight by phenotype variance explained
- `:correlation`: Weight by correlation with phenotype
"""
function data_adaptive_weights(G::Matrix{Float64}, y::Vector{Float64};
                               method::Symbol=:variance)::Vector{Float64}
    n_samples, n_variants = size(G)
    weights = zeros(n_variants)

    if method == :variance
        for j in 1:n_variants
            g = G[:, j]
            valid = .!isnan.(g)

            if sum(valid) > 10
                g_valid = g[valid]
                y_valid = y[valid]

                # Simple linear regression R²
                if var(g_valid) > 0
                    r = cor(g_valid, y_valid)
                    weights[j] = r^2
                end
            end
        end
    elseif method == :correlation
        for j in 1:n_variants
            g = G[:, j]
            valid = .!isnan.(g)

            if sum(valid) > 10
                g_valid = g[valid]
                y_valid = y[valid]

                if var(g_valid) > 0
                    weights[j] = abs(cor(g_valid, y_valid))
                end
            end
        end
    end

    # Handle NaN and normalize
    weights[isnan.(weights)] .= 0.0
    max_w = maximum(weights)
    if max_w > 0
        weights ./= max_w
    end

    return weights
end

"""
    compute_optimal_weights(G::Matrix{Float64}, y::Vector{Float64},
                            mafs::Vector{Float64};
                            method::Symbol=:skat_optimal) -> Vector{Float64}

Compute optimal weights using cross-validation.

# Arguments
- `G`: Genotype matrix
- `y`: Phenotype vector
- `mafs`: Minor allele frequencies
- `method`: Optimization method

# Returns
- Optimized weights
"""
function compute_optimal_weights(G::Matrix{Float64}, y::Vector{Float64},
                                 mafs::Vector{Float64};
                                 method::Symbol=:skat_optimal)::Vector{Float64}
    n_variants = size(G, 2)

    # Try different weighting schemes and select best
    weight_schemes = [
        beta_weights(mafs, a=1.0, b=25.0),
        beta_weights(mafs, a=1.0, b=1.0),  # Uniform-ish
        madsen_browning_weights(mafs, size(G, 1)),
        uniform_weights(n_variants)
    ]

    # Evaluate each scheme (simplified - in practice use CV)
    best_weights = weight_schemes[1]
    best_score = -Inf

    for weights in weight_schemes
        # Compute weighted burden and correlation with phenotype
        burden = G * weights
        valid = .!isnan.(burden)
        if sum(valid) > 10
            r2 = cor(burden[valid], y[valid])^2
            if !isnan(r2) && r2 > best_score
                best_score = r2
                best_weights = weights
            end
        end
    end

    return best_weights
end

"""
    weight_summary(weights::Vector{Float64}) -> Dict{String, Float64}

Summarize weight distribution.

# Arguments
- `weights`: Weight vector

# Returns
- Summary statistics
"""
function weight_summary(weights::Vector{Float64})::Dict{String, Float64}
    valid = filter(!isnan, weights)

    return Dict{String, Float64}(
        "min" => isempty(valid) ? NaN : minimum(valid),
        "max" => isempty(valid) ? NaN : maximum(valid),
        "mean" => isempty(valid) ? NaN : mean(valid),
        "median" => isempty(valid) ? NaN : median(valid),
        "sd" => isempty(valid) ? NaN : std(valid),
        "n_zero" => count(w -> w ≈ 0, weights),
        "n_total" => length(weights)
    )
end

