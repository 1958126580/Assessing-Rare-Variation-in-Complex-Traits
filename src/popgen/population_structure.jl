# ==============================================================================
# Population Structure Analysis
# ==============================================================================
#
# Methods for analyzing population structure and controlling for stratification.
#
# Based on: Zeggini & Morris, Chapter 4 - Population Stratification
# ==============================================================================

"""
    PCAResult

Result of principal component analysis on genotype data.

# Fields
- `pcs::Matrix{Float64}`: Principal components (samples × n_pcs)
- `eigenvalues::Vector{Float64}`: Eigenvalues
- `variance_explained::Vector{Float64}`: Proportion of variance explained
- `loadings::Matrix{Float64}`: Variant loadings
- `n_samples::Int`: Number of samples
- `n_variants::Int`: Number of variants used
"""
struct PCAResult
    pcs::Matrix{Float64}
    eigenvalues::Vector{Float64}
    variance_explained::Vector{Float64}
    loadings::Matrix{Float64}
    n_samples::Int
    n_variants::Int
end

"""
    genotype_pca(G::Matrix{Float64}; n_pcs::Int=10,
                 maf_threshold::Float64=0.01) -> PCAResult

Perform PCA on genotype matrix for population structure.

# Arguments
- `G`: Genotype matrix (samples × variants)
- `n_pcs`: Number of principal components to retain
- `maf_threshold`: Minimum MAF for variants to include

# Returns
- PCAResult
"""
function genotype_pca(G::Matrix{Float64}; n_pcs::Int=10,
                      maf_threshold::Float64=0.01)::PCAResult
    n_samples, n_variants = size(G)

    # Filter variants by MAF
    mafs = Float64[]
    for j in 1:n_variants
        valid = filter(!isnan, G[:, j])
        if !isempty(valid)
            push!(mafs, mean(valid) / 2)
        else
            push!(mafs, 0.0)
        end
    end

    keep = (mafs .>= maf_threshold) .& (mafs .<= 1 - maf_threshold)
    G_filtered = G[:, keep]
    n_var_used = sum(keep)

    if n_var_used == 0
        return PCAResult(
            zeros(n_samples, n_pcs),
            zeros(n_pcs),
            zeros(n_pcs),
            zeros(0, n_pcs),
            n_samples,
            0
        )
    end

    # Impute and standardize
    G_std = copy(G_filtered)
    for j in 1:n_var_used
        col = G_std[:, j]
        valid = .!isnan.(col)
        μ = mean(col[valid])
        σ = std(col[valid])

        G_std[.!valid, j] .= μ
        if σ > 0
            G_std[:, j] = (G_std[:, j] .- μ) ./ σ
        else
            G_std[:, j] .= 0
        end
    end

    # Compute covariance matrix and eigendecomposition
    # For large datasets, use G*G'/m approach
    cov_mat = (G_std * G_std') / n_var_used

    # Eigendecomposition
    eigen_result = eigen(Symmetric(cov_mat))
    idx = sortperm(eigen_result.values, rev=true)
    eigenvalues = eigen_result.values[idx]
    eigenvectors = eigen_result.vectors[:, idx]

    # Select top PCs
    n_pcs_actual = min(n_pcs, length(eigenvalues))
    pcs = eigenvectors[:, 1:n_pcs_actual]
    eig_vals = eigenvalues[1:n_pcs_actual]

    # Variance explained
    total_var = sum(eigenvalues[eigenvalues .> 0])
    var_explained = eig_vals / total_var

    # Variant loadings (project variants onto PCs)
    loadings = (G_std' * pcs) / sqrt(n_samples)

    return PCAResult(pcs, eig_vals, var_explained, loadings, n_samples, n_var_used)
end

"""
    select_n_pcs(pca_result::PCAResult; method::Symbol=:tracy_widom) -> Int

Select optimal number of PCs to include as covariates.

# Arguments
- `pca_result`: PCA result
- `method`: Selection method (:tracy_widom, :elbow, :variance_threshold)

# Returns
- Recommended number of PCs
"""
function select_n_pcs(pca_result::PCAResult; method::Symbol=:tracy_widom)::Int
    eigenvalues = pca_result.eigenvalues
    n = length(eigenvalues)

    if method == :tracy_widom
        # Tracy-Widom test for significant eigenvalues
        n_sig = 0
        for i in 1:n
            # Simplified Tracy-Widom test
            # Eigenvalue should be > (1 + √p/n)² under null
            threshold = (1 + sqrt(pca_result.n_variants / pca_result.n_samples))^2
            if eigenvalues[i] > threshold * mean(eigenvalues)
                n_sig += 1
            else
                break
            end
        end
        return max(1, n_sig)

    elseif method == :elbow
        # Find elbow point
        var_explained = pca_result.variance_explained
        curvature = diff(diff(var_explained))
        elbow_idx = argmax(curvature) + 1
        return elbow_idx

    elseif method == :variance_threshold
        # Select PCs explaining > 80% variance
        cumvar = cumsum(pca_result.variance_explained)
        return findfirst(v -> v >= 0.8, cumvar)

    else
        return 10
    end
end

"""
    genomic_control(test_statistics::Vector{Float64}) -> Float64

Compute genomic control inflation factor λ.

# Arguments
- `test_statistics`: Vector of chi-squared (df=1) test statistics

# Returns
- Genomic control λ (inflation factor)
"""
function genomic_control(test_statistics::Vector{Float64})::Float64
    # Filter valid statistics
    valid = filter(t -> !isnan(t) && t > 0, test_statistics)

    if isempty(valid)
        return NaN
    end

    # λ = median(χ²) / 0.4549 (median of χ²(1))
    expected_median = 0.4549
    observed_median = median(valid)

    return observed_median / expected_median
end

"""
    genomic_control_correction(pvalues::Vector{Float64}, lambda::Float64) -> Vector{Float64}

Apply genomic control correction to p-values.

# Arguments
- `pvalues`: Original p-values
- `lambda`: Genomic control factor

# Returns
- Corrected p-values
"""
function genomic_control_correction(pvalues::Vector{Float64}, lambda::Float64)::Vector{Float64}
    corrected = similar(pvalues)

    for i in eachindex(pvalues)
        if isnan(pvalues[i]) || isnan(lambda) || lambda <= 0
            corrected[i] = pvalues[i]
        else
            # Convert p-value to chi-squared, divide by λ, convert back
            chi_sq = quantile(Chisq(1), 1 - pvalues[i])
            chi_sq_corrected = chi_sq / lambda
            corrected[i] = 1 - cdf(Chisq(1), chi_sq_corrected)
        end
    end

    return corrected
end

"""
    fst(G::Matrix{Float64}, populations::Vector{Int}) -> Float64

Compute Weir-Cockerham Fst between populations.

# Arguments
- `G`: Genotype matrix (samples × variants)
- `populations`: Population assignment for each sample

# Returns
- Mean Fst across variants
"""
function fst(G::Matrix{Float64}, populations::Vector{Int})::Float64
    n_samples, n_variants = size(G)
    unique_pops = unique(populations)
    n_pops = length(unique_pops)

    if n_pops < 2
        return 0.0
    end

    fst_values = Float64[]

    for j in 1:n_variants
        col = G[:, j]

        # Compute allele frequencies per population
        p_pops = Float64[]
        n_pops_list = Int[]

        for pop in unique_pops
            idx = populations .== pop
            valid = .!isnan.(col[idx])

            if sum(valid) > 0
                p = mean(col[idx][valid]) / 2
                push!(p_pops, p)
                push!(n_pops_list, sum(valid))
            end
        end

        if length(p_pops) < 2
            continue
        end

        # Mean allele frequency
        p_bar = mean(p_pops)

        if p_bar > 0 && p_bar < 1
            # Variance among populations
            var_p = var(p_pops)

            # Fst = var(p) / (p_bar * (1 - p_bar))
            fst_j = var_p / (p_bar * (1 - p_bar))
            push!(fst_values, clamp(fst_j, 0.0, 1.0))
        end
    end

    return isempty(fst_values) ? 0.0 : mean(fst_values)
end

"""
    assign_ancestry(G::Matrix{Float64}, reference_pcs::Matrix{Float64},
                    reference_pops::Vector{String};
                    n_pcs::Int=10) -> Vector{String}

Assign ancestry based on proximity to reference populations in PC space.

# Arguments
- `G`: Genotype matrix for samples to classify
- `reference_pcs`: PCs for reference samples
- `reference_pops`: Population labels for reference samples
- `n_pcs`: Number of PCs to use

# Returns
- Predicted ancestry for each sample
"""
function assign_ancestry(G::Matrix{Float64}, reference_pcs::Matrix{Float64},
                         reference_pops::Vector{String};
                         n_pcs::Int=10)::Vector{String}
    n_samples = size(G, 1)

    # Project samples onto same PC space (simplified - assumes same variants)
    pca_result = genotype_pca(G, n_pcs=n_pcs)
    sample_pcs = pca_result.pcs

    # Use k-NN for classification
    unique_pops = unique(reference_pops)
    assignments = String[]

    for i in 1:n_samples
        # Compute distance to all reference samples
        distances = Float64[]
        for j in axes(reference_pcs, 1)
            pc_diff = sample_pcs[i, :] .- reference_pcs[j, 1:min(n_pcs, size(reference_pcs, 2))]
            push!(distances, sqrt(sum(pc_diff.^2)))
        end

        # Find k nearest neighbors
        k = 10
        nearest_idx = partialsortperm(distances, 1:min(k, length(distances)))
        nearest_pops = reference_pops[nearest_idx]

        # Majority vote
        pop_counts = Dict{String, Int}()
        for p in nearest_pops
            pop_counts[p] = get(pop_counts, p, 0) + 1
        end

        best_pop = argmax(pop_counts)
        push!(assignments, best_pop)
    end

    return assignments
end

"""
    stratification_test(pvalues::Vector{Float64}, expected_lambda::Float64=1.0) -> NamedTuple

Test for evidence of population stratification.

# Arguments
- `pvalues`: Vector of association p-values
- `expected_lambda`: Expected λ under null (usually 1.0)

# Returns
- NamedTuple with stratification test results
"""
function stratification_test(pvalues::Vector{Float64}; expected_lambda::Float64=1.0)
    # Convert to chi-squared statistics
    valid_pvalues = filter(p -> !isnan(p) && p > 0 && p < 1, pvalues)

    if isempty(valid_pvalues)
        return (lambda=NaN, pvalue=NaN, has_stratification=false)
    end

    chisq = [quantile(Chisq(1), 1 - p) for p in valid_pvalues]
    lambda = genomic_control(chisq)

    # Test if λ significantly > 1
    # Under null, λ follows scaled χ² distribution
    n = length(chisq)
    se_lambda = sqrt(2 / n)  # Approximate SE
    z = (lambda - expected_lambda) / se_lambda
    pvalue = 1 - cdf(Normal(), z)

    return (
        lambda = lambda,
        pvalue = pvalue,
        has_stratification = lambda > 1.1 && pvalue < 0.05
    )
end

"""
    pc_air(G::Matrix{Float64}, kinship::Matrix{Float64};
           n_pcs::Int=10, kinship_threshold::Float64=0.0625) -> PCAResult

PC-AiR: PCA accounting for relatedness.

# Arguments
- `G`: Genotype matrix
- `kinship`: Kinship matrix
- `n_pcs`: Number of PCs
- `kinship_threshold`: Threshold for defining unrelated

# Returns
- PCAResult with ancestry PCs

# Reference
Conomos et al. (2015). Robust Inference of Population Structure
for Ancestry Estimation and Association Studies.
"""
function pc_air(G::Matrix{Float64}, kinship::Matrix{Float64};
                n_pcs::Int=10, kinship_threshold::Float64=0.0625)::PCAResult
    n_samples = size(G, 1)

    # Identify set of unrelated samples
    unrelated = select_unrelated_internal(kinship, kinship_threshold)

    if length(unrelated) < n_pcs * 2
        # Fall back to standard PCA if too few unrelated
        return genotype_pca(G, n_pcs=n_pcs)
    end

    # Run PCA on unrelated subset
    G_unrelated = G[unrelated, :]
    pca_unrelated = genotype_pca(G_unrelated, n_pcs=n_pcs)

    # Project all samples onto PCs defined by unrelated
    # Simplified projection
    n_variants = size(G, 2)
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

    # Project using loadings from unrelated PCA
    n_pcs_actual = min(n_pcs, size(pca_unrelated.loadings, 2))
    projected_pcs = G_std * pca_unrelated.loadings[:, 1:n_pcs_actual] / sqrt(n_variants)

    return PCAResult(
        projected_pcs,
        pca_unrelated.eigenvalues[1:n_pcs_actual],
        pca_unrelated.variance_explained[1:n_pcs_actual],
        pca_unrelated.loadings[:, 1:n_pcs_actual],
        n_samples,
        n_variants
    )
end

"""
    select_unrelated_internal(kinship::Matrix{Float64}, threshold::Float64) -> Vector{Int}

Select maximally unrelated subset.
"""
function select_unrelated_internal(kinship::Matrix{Float64}, threshold::Float64)::Vector{Int}
    n = size(kinship, 1)
    included = trues(n)

    while true
        # Find pairs above threshold
        pairs = Tuple{Int, Int, Float64}[]
        for i in 1:n
            included[i] || continue
            for j in (i+1):n
                included[j] || continue
                if kinship[i, j] > threshold
                    push!(pairs, (i, j, kinship[i, j]))
                end
            end
        end

        if isempty(pairs)
            break
        end

        # Remove sample in most related pairs
        counts = zeros(Int, n)
        for (i, j, _) in pairs
            counts[i] += 1
            counts[j] += 1
        end

        # Find sample with most relationships among included
        max_count = 0
        max_idx = 0
        for i in 1:n
            if included[i] && counts[i] > max_count
                max_count = counts[i]
                max_idx = i
            end
        end

        if max_idx > 0
            included[max_idx] = false
        else
            break
        end
    end

    return findall(included)
end

