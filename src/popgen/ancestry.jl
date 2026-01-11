# ==============================================================================
# Ancestry Analysis
# ==============================================================================
#
# Methods for ancestry estimation and admixture analysis.
#
# Based on: Zeggini & Morris, Chapter 4 - Population Stratification
# ==============================================================================

"""
    AncestryResult

Result of ancestry estimation.

# Fields
- `sample_ids::Vector{String}`: Sample identifiers
- `proportions::Matrix{Float64}`: Ancestry proportions (samples × populations)
- `populations::Vector{String}`: Population names
- `assignments::Vector{String}`: Primary ancestry assignment
- `confidence::Vector{Float64}`: Confidence in assignment
"""
struct AncestryResult
    sample_ids::Vector{String}
    proportions::Matrix{Float64}
    populations::Vector{String}
    assignments::Vector{String}
    confidence::Vector{Float64}
end

"""
    estimate_ancestry(G::Matrix{Float64}, reference_G::Matrix{Float64},
                      reference_pops::Vector{String};
                      sample_ids::Vector{String}=String[],
                      method::Symbol=:supervised) -> AncestryResult

Estimate ancestry proportions.

# Arguments
- `G`: Genotype matrix for samples (samples × variants)
- `reference_G`: Reference panel genotypes
- `reference_pops`: Population labels for reference
- `sample_ids`: Sample identifiers
- `method`: Estimation method (:supervised, :unsupervised)

# Returns
- AncestryResult
"""
function estimate_ancestry(G::Matrix{Float64}, reference_G::Matrix{Float64},
                           reference_pops::Vector{String};
                           sample_ids::Vector{String}=String[],
                           method::Symbol=:supervised)::AncestryResult
    n_samples, n_variants = size(G)
    unique_pops = unique(reference_pops)
    n_pops = length(unique_pops)

    if isempty(sample_ids)
        sample_ids = ["sample_$i" for i in 1:n_samples]
    end

    # Compute reference population allele frequencies
    pop_freqs = Dict{String, Vector{Float64}}()
    for pop in unique_pops
        idx = reference_pops .== pop
        freqs = Float64[]
        for j in 1:n_variants
            valid = filter(!isnan, reference_G[idx, j])
            push!(freqs, isempty(valid) ? 0.5 : mean(valid) / 2)
        end
        pop_freqs[pop] = freqs
    end

    # Estimate ancestry proportions using likelihood
    proportions = zeros(n_samples, n_pops)

    for i in 1:n_samples
        g = G[i, :]

        # Log-likelihood for each population
        log_likes = zeros(n_pops)
        for (k, pop) in enumerate(unique_pops)
            freqs = pop_freqs[pop]
            ll = 0.0
            for j in 1:n_variants
                if !isnan(g[j])
                    p = clamp(freqs[j], 0.001, 0.999)
                    gj = Int(round(g[j]))
                    # Binomial likelihood
                    ll += logpdf(Binomial(2, p), gj)
                end
            end
            log_likes[k] = ll
        end

        # Convert to proportions via softmax
        log_likes .-= maximum(log_likes)  # Stability
        props = exp.(log_likes)
        props ./= sum(props)
        proportions[i, :] = props
    end

    # Primary assignment and confidence
    assignments = String[]
    confidence = Float64[]

    for i in 1:n_samples
        max_idx = argmax(proportions[i, :])
        push!(assignments, unique_pops[max_idx])
        push!(confidence, proportions[i, max_idx])
    end

    return AncestryResult(sample_ids, proportions, unique_pops, assignments, confidence)
end

"""
    admixture_analysis(G::Matrix{Float64}; K::Int=3, n_iter::Int=100,
                       sample_ids::Vector{String}=String[]) -> AncestryResult

Unsupervised admixture analysis (simplified ADMIXTURE/STRUCTURE).

# Arguments
- `G`: Genotype matrix (samples × variants)
- `K`: Number of ancestral populations
- `n_iter`: Number of EM iterations
- `sample_ids`: Sample identifiers

# Returns
- AncestryResult with estimated proportions
"""
function admixture_analysis(G::Matrix{Float64}; K::Int=3, n_iter::Int=100,
                            sample_ids::Vector{String}=String[])::AncestryResult
    n_samples, n_variants = size(G)

    if isempty(sample_ids)
        sample_ids = ["sample_$i" for i in 1:n_samples]
    end

    # Initialize ancestry proportions randomly
    Q = rand(n_samples, K)
    for i in 1:n_samples
        Q[i, :] ./= sum(Q[i, :])
    end

    # Initialize population allele frequencies
    P = rand(n_variants, K) .* 0.5 .+ 0.25  # Initialize between 0.25 and 0.75

    # Handle missing data
    G_clean = copy(G)
    for j in 1:n_variants
        valid = .!isnan.(G_clean[:, j])
        if any(valid)
            μ = mean(G_clean[valid, j])
            G_clean[.!valid, j] .= μ
        else
            G_clean[:, j] .= 1.0
        end
    end

    # EM algorithm
    for iter in 1:n_iter
        # E-step: Update Q given P
        for i in 1:n_samples
            for k in 1:K
                log_like = 0.0
                for j in 1:n_variants
                    p = clamp(P[j, k], 0.001, 0.999)
                    g = Int(round(G_clean[i, j]))
                    log_like += logpdf(Binomial(2, p), g)
                end
                Q[i, k] = exp(log_like)
            end
            Q[i, :] ./= sum(Q[i, :])
        end

        # M-step: Update P given Q
        for j in 1:n_variants
            for k in 1:K
                num = 0.0
                denom = 0.0
                for i in 1:n_samples
                    num += Q[i, k] * G_clean[i, j]
                    denom += Q[i, k] * 2
                end
                P[j, k] = denom > 0 ? clamp(num / denom, 0.001, 0.999) : 0.5
            end
        end
    end

    # Determine assignments
    populations = ["Pop$k" for k in 1:K]
    assignments = String[]
    confidence = Float64[]

    for i in 1:n_samples
        max_idx = argmax(Q[i, :])
        push!(assignments, populations[max_idx])
        push!(confidence, Q[i, max_idx])
    end

    return AncestryResult(sample_ids, Q, populations, assignments, confidence)
end

"""
    local_ancestry(G::Matrix{Float64}, reference_G::Matrix{Float64},
                   reference_pops::Vector{String}, positions::Vector{Int};
                   window_size::Int=100) -> Matrix{String}

Estimate local ancestry along chromosomes.

# Arguments
- `G`: Genotype matrix
- `reference_G`: Reference panel
- `reference_pops`: Reference population labels
- `positions`: Variant positions
- `window_size`: Number of variants per window

# Returns
- Matrix of local ancestry (samples × windows)
"""
function local_ancestry(G::Matrix{Float64}, reference_G::Matrix{Float64},
                        reference_pops::Vector{String}, positions::Vector{Int};
                        window_size::Int=100)::Matrix{String}
    n_samples, n_variants = size(G)
    n_windows = ceil(Int, n_variants / window_size)
    unique_pops = unique(reference_pops)

    local_anc = Matrix{String}(undef, n_samples, n_windows)

    for w in 1:n_windows
        start_idx = (w - 1) * window_size + 1
        end_idx = min(w * window_size, n_variants)

        G_window = G[:, start_idx:end_idx]
        ref_window = reference_G[:, start_idx:end_idx]

        # Estimate ancestry for this window
        result = estimate_ancestry(G_window, ref_window, reference_pops)

        for i in 1:n_samples
            local_anc[i, w] = result.assignments[i]
        end
    end

    return local_anc
end

"""
    ancestry_informative_markers(G::Matrix{Float64}, populations::Vector{String};
                                 n_markers::Int=1000) -> Vector{Int}

Select ancestry informative markers (AIMs).

# Arguments
- `G`: Genotype matrix with population labels
- `populations`: Population assignment per sample
- `n_markers`: Number of markers to select

# Returns
- Indices of selected AIMs
"""
function ancestry_informative_markers(G::Matrix{Float64}, populations::Vector{String};
                                      n_markers::Int=1000)::Vector{Int}
    n_samples, n_variants = size(G)
    unique_pops = unique(populations)
    n_pops = length(unique_pops)

    if n_pops < 2
        return collect(1:min(n_markers, n_variants))
    end

    # Compute informativeness (delta) for each variant
    delta_scores = Float64[]

    for j in 1:n_variants
        # Allele frequency in each population
        freqs = Float64[]
        for pop in unique_pops
            idx = populations .== pop
            valid = filter(!isnan, G[idx, j])
            push!(freqs, isempty(valid) ? 0.5 : mean(valid) / 2)
        end

        # Maximum pairwise frequency difference
        max_delta = 0.0
        for i in 1:n_pops
            for k in (i+1):n_pops
                max_delta = max(max_delta, abs(freqs[i] - freqs[k]))
            end
        end
        push!(delta_scores, max_delta)
    end

    # Select top markers by delta score
    sorted_idx = sortperm(delta_scores, rev=true)
    return sorted_idx[1:min(n_markers, n_variants)]
end

"""
    global_ancestry_pca(G::Matrix{Float64}; n_pcs::Int=2) -> NamedTuple

Global ancestry visualization using PCA.

# Arguments
- `G`: Genotype matrix
- `n_pcs`: Number of PCs for visualization

# Returns
- NamedTuple with PC coordinates
"""
function global_ancestry_pca(G::Matrix{Float64}; n_pcs::Int=2)
    pca_result = genotype_pca(G, n_pcs=n_pcs)

    return (
        pc1 = pca_result.pcs[:, 1],
        pc2 = n_pcs >= 2 ? pca_result.pcs[:, 2] : zeros(size(G, 1)),
        pc3 = n_pcs >= 3 ? pca_result.pcs[:, 3] : zeros(size(G, 1)),
        variance_explained = pca_result.variance_explained
    )
end

"""
    ancestry_outlier_detection(ancestry_result::AncestryResult;
                               threshold::Float64=0.1) -> Vector{Bool}

Identify samples with unusual ancestry patterns.

# Arguments
- `ancestry_result`: Ancestry estimation result
- `threshold`: Minimum proportion to be considered "pure" ancestry

# Returns
- Boolean vector indicating outliers (highly admixed)
"""
function ancestry_outlier_detection(ancestry_result::AncestryResult;
                                    threshold::Float64=0.1)::Vector{Bool}
    n_samples = size(ancestry_result.proportions, 1)
    is_outlier = falses(n_samples)

    for i in 1:n_samples
        props = ancestry_result.proportions[i, :]
        max_prop = maximum(props)

        # Outlier if no dominant ancestry
        if max_prop < 0.5
            is_outlier[i] = true
        end

        # Or if many populations contribute
        n_contributing = count(p -> p > threshold, props)
        if n_contributing > 2
            is_outlier[i] = true
        end
    end

    return is_outlier
end

"""
    cross_validation_k(G::Matrix{Float64}; k_range::UnitRange=2:6) -> Int

Select optimal K for admixture analysis using cross-validation.

# Arguments
- `G`: Genotype matrix
- `k_range`: Range of K values to test

# Returns
- Optimal K value
"""
function cross_validation_k(G::Matrix{Float64}; k_range::UnitRange=2:6)::Int
    n_samples = size(G, 1)
    cv_errors = Float64[]

    for K in k_range
        # Simple CV: hold out 10% of data
        holdout_idx = rand(1:n_samples, n_samples ÷ 10)
        train_idx = setdiff(1:n_samples, holdout_idx)

        # Run admixture on training
        result = admixture_analysis(G[train_idx, :], K=K, n_iter=50)

        # Predict holdout (simplified - just use training result)
        # In practice, would project holdout onto estimated P
        cv_error = 1.0 - mean(result.confidence)
        push!(cv_errors, cv_error)
    end

    # Return K with minimum CV error
    best_idx = argmin(cv_errors)
    return k_range[best_idx]
end

"""
    ancestry_summary(result::AncestryResult) -> Dict{String, Any}

Summarize ancestry estimation results.

# Arguments
- `result`: Ancestry result

# Returns
- Summary statistics
"""
function ancestry_summary(result::AncestryResult)::Dict{String, Any}
    n_samples = length(result.sample_ids)

    # Count by primary assignment
    assignment_counts = Dict{String, Int}()
    for a in result.assignments
        assignment_counts[a] = get(assignment_counts, a, 0) + 1
    end

    # Mean proportions
    mean_props = Dict{String, Float64}()
    for (i, pop) in enumerate(result.populations)
        mean_props[pop] = mean(result.proportions[:, i])
    end

    return Dict{String, Any}(
        "n_samples" => n_samples,
        "n_populations" => length(result.populations),
        "populations" => result.populations,
        "assignment_counts" => assignment_counts,
        "mean_proportions" => mean_props,
        "mean_confidence" => mean(result.confidence),
        "n_admixed" => count(c -> c < 0.9, result.confidence)
    )
end

