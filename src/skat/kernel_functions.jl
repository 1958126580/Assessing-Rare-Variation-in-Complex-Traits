# ==============================================================================
# SKAT Kernel Functions
# ==============================================================================
#
# Implementation of various kernel functions for SKAT analysis.
#
# Reference: Wu MC et al. (2011). Rare-variant association testing for sequencing
# data with the sequence kernel association test. Am J Hum Genet.
#
# Based on: Zeggini & Morris, Chapter 7
# ==============================================================================

"""
    linear_kernel(G::Matrix{Float64}; weights::Vector{Float64}=Float64[]) -> Matrix{Float64}

Compute linear (weighted) kernel matrix K = G * W * G'.

# Arguments
- `G`: Genotype matrix (n_samples × n_variants)
- `weights`: Optional variant weights

# Returns
- Kernel matrix (n_samples × n_samples)

# Details
The linear kernel is the default for SKAT. With weights w_j, the kernel is:
K = G * diag(w²) * G'

This kernel captures linear effects of variants on the phenotype.
"""
function linear_kernel(G::Matrix{Float64}; weights::Vector{Float64}=Float64[])::Matrix{Float64}
    n_samples, n_variants = size(G)

    # Handle missing values by imputation to mean
    G_clean = copy(G)
    for j in 1:n_variants
        col = G_clean[:, j]
        valid = .!isnan.(col)
        if any(valid)
            μ = mean(col[valid])
            G_clean[.!valid, j] .= μ
        else
            G_clean[:, j] .= 0.0
        end
    end

    # Apply weights
    if isempty(weights)
        K = G_clean * G_clean'
    else
        # Weight matrix W = diag(w²)
        W = Diagonal(weights .^ 2)
        K = G_clean * W * G_clean'
    end

    return K
end

"""
    ibs_kernel(G::Matrix{Float64}; scale::Bool=true) -> Matrix{Float64}

Compute Identity-by-State (IBS) kernel.

# Arguments
- `G`: Genotype matrix (n_samples × n_variants)
- `scale`: Whether to scale to [0,1]

# Returns
- IBS kernel matrix (n_samples × n_samples)

# Details
The IBS kernel measures genotype sharing between individuals:
K_ij = (1/m) * Σ_l (2 - |g_il - g_jl|) / 2

where m is the number of variants and g_il is the genotype of individual i at locus l.
"""
function ibs_kernel(G::Matrix{Float64}; scale::Bool=true)::Matrix{Float64}
    n_samples, n_variants = size(G)
    K = zeros(n_samples, n_samples)

    for i in 1:n_samples
        for j in i:n_samples
            ibs_sum = 0.0
            n_valid = 0

            for l in 1:n_variants
                gi = G[i, l]
                gj = G[j, l]

                if !isnan(gi) && !isnan(gj)
                    # IBS = 2 - |g_i - g_j|
                    ibs_sum += 2.0 - abs(gi - gj)
                    n_valid += 1
                end
            end

            if n_valid > 0
                K[i, j] = ibs_sum / (2 * n_valid)
                K[j, i] = K[i, j]
            end
        end
    end

    return K
end

"""
    quadratic_kernel(G::Matrix{Float64}; c::Float64=1.0, weights::Vector{Float64}=Float64[]) -> Matrix{Float64}

Compute quadratic polynomial kernel K = (c + G*W*G')².

# Arguments
- `G`: Genotype matrix (n_samples × n_variants)
- `c`: Constant term (default: 1.0)
- `weights`: Optional variant weights

# Returns
- Quadratic kernel matrix (n_samples × n_samples)

# Details
The quadratic kernel captures pairwise interactions between variants:
K = (c + G*W*G')²

This allows for modeling epistatic effects.
"""
function quadratic_kernel(G::Matrix{Float64}; c::Float64=1.0,
                          weights::Vector{Float64}=Float64[])::Matrix{Float64}
    K_linear = linear_kernel(G, weights=weights)
    K = (c .+ K_linear) .^ 2
    return K
end

"""
    polynomial_kernel(G::Matrix{Float64}; degree::Int=2, c::Float64=1.0,
                      weights::Vector{Float64}=Float64[]) -> Matrix{Float64}

Compute polynomial kernel K = (c + G*W*G')^d.

# Arguments
- `G`: Genotype matrix (n_samples × n_variants)
- `degree`: Polynomial degree (default: 2)
- `c`: Constant term (default: 1.0)
- `weights`: Optional variant weights

# Returns
- Polynomial kernel matrix (n_samples × n_samples)
"""
function polynomial_kernel(G::Matrix{Float64}; degree::Int=2, c::Float64=1.0,
                           weights::Vector{Float64}=Float64[])::Matrix{Float64}
    K_linear = linear_kernel(G, weights=weights)
    K = (c .+ K_linear) .^ degree
    return K
end

"""
    gaussian_kernel(G::Matrix{Float64}; sigma::Float64=1.0) -> Matrix{Float64}

Compute Gaussian (RBF) kernel K_ij = exp(-||g_i - g_j||² / (2σ²)).

# Arguments
- `G`: Genotype matrix (n_samples × n_variants)
- `sigma`: Bandwidth parameter (default: 1.0)

# Returns
- Gaussian kernel matrix (n_samples × n_samples)

# Details
The Gaussian kernel can capture complex nonlinear relationships:
K_ij = exp(-||g_i - g_j||² / (2σ²))

The bandwidth σ controls the smoothness of the kernel.
"""
function gaussian_kernel(G::Matrix{Float64}; sigma::Float64=1.0)::Matrix{Float64}
    n_samples = size(G, 1)
    K = zeros(n_samples, n_samples)

    # Handle missing values
    G_clean = copy(G)
    for j in 1:size(G, 2)
        col = G_clean[:, j]
        valid = .!isnan.(col)
        if any(valid)
            μ = mean(col[valid])
            G_clean[.!valid, j] .= μ
        else
            G_clean[:, j] .= 0.0
        end
    end

    for i in 1:n_samples
        for j in i:n_samples
            diff = G_clean[i, :] .- G_clean[j, :]
            dist_sq = sum(diff .^ 2)
            K[i, j] = exp(-dist_sq / (2 * sigma^2))
            K[j, i] = K[i, j]
        end
    end

    return K
end

"""
    weighted_linear_kernel(G::Matrix{Float64}, mafs::Vector{Float64};
                           weight_type::Symbol=:beta) -> Matrix{Float64}

Compute weighted linear kernel with MAF-based weights.

# Arguments
- `G`: Genotype matrix (n_samples × n_variants)
- `mafs`: Minor allele frequencies
- `weight_type`: Type of weight (:beta, :madsen_browning, :flat)

# Returns
- Weighted kernel matrix (n_samples × n_samples)

# Weight Types
- `:beta`: Beta(1, 25) density weights (Wu et al. 2011)
- `:madsen_browning`: 1/√(p*(1-p)) weights (Madsen & Browning 2009)
- `:flat`: Equal weights
"""
function weighted_linear_kernel(G::Matrix{Float64}, mafs::Vector{Float64};
                                weight_type::Symbol=:beta)::Matrix{Float64}
    n_variants = length(mafs)
    weights = zeros(n_variants)

    for j in 1:n_variants
        maf = mafs[j]

        if weight_type == :beta
            # Beta(1, 25) density weights
            if maf > 0 && maf < 1
                weights[j] = pdf(Beta(1, 25), maf)
            else
                weights[j] = 0.0
            end
        elseif weight_type == :madsen_browning
            # Madsen-Browning weights
            if maf > 0 && maf < 1
                weights[j] = 1.0 / sqrt(maf * (1 - maf))
            else
                weights[j] = 0.0
            end
        else  # :flat
            weights[j] = 1.0
        end
    end

    return linear_kernel(G, weights=weights)
end

"""
    compute_kernel(G::Matrix{Float64}, kernel_type::Symbol;
                   weights::Vector{Float64}=Float64[],
                   mafs::Vector{Float64}=Float64[],
                   kwargs...) -> Matrix{Float64}

Compute kernel matrix with specified kernel type.

# Arguments
- `G`: Genotype matrix (n_samples × n_variants)
- `kernel_type`: Type of kernel (:linear, :ibs, :quadratic, :polynomial, :gaussian)
- `weights`: Optional variant weights
- `mafs`: MAFs for weighted kernels
- `kwargs`: Additional kernel-specific parameters

# Returns
- Kernel matrix (n_samples × n_samples)
"""
function compute_kernel(G::Matrix{Float64}, kernel_type::Symbol;
                        weights::Vector{Float64}=Float64[],
                        mafs::Vector{Float64}=Float64[],
                        kwargs...)::Matrix{Float64}
    if kernel_type == :linear
        return linear_kernel(G, weights=weights)
    elseif kernel_type == :ibs
        return ibs_kernel(G; kwargs...)
    elseif kernel_type == :quadratic
        c = get(kwargs, :c, 1.0)
        return quadratic_kernel(G; c=c, weights=weights)
    elseif kernel_type == :polynomial
        degree = get(kwargs, :degree, 2)
        c = get(kwargs, :c, 1.0)
        return polynomial_kernel(G; degree=degree, c=c, weights=weights)
    elseif kernel_type == :gaussian
        sigma = get(kwargs, :sigma, 1.0)
        return gaussian_kernel(G; sigma=sigma)
    elseif kernel_type == :weighted_beta
        return weighted_linear_kernel(G, mafs, weight_type=:beta)
    elseif kernel_type == :weighted_mb
        return weighted_linear_kernel(G, mafs, weight_type=:madsen_browning)
    else
        error("Unknown kernel type: $kernel_type")
    end
end

"""
    position_kernel(positions::Vector{Int}; bandwidth::Float64=1000.0) -> Matrix{Float64}

Compute position-based kernel for variant weighting based on genomic position.

# Arguments
- `positions`: Genomic positions of variants
- `bandwidth`: Bandwidth in base pairs (default: 1000)

# Returns
- Position kernel matrix (n_variants × n_variants)

# Details
This kernel weights variants by their proximity:
K_lm = exp(-|pos_l - pos_m|² / (2 * bandwidth²))

Nearby variants receive higher weights when combined.
"""
function position_kernel(positions::Vector{Int}; bandwidth::Float64=1000.0)::Matrix{Float64}
    n = length(positions)
    K = zeros(n, n)

    for i in 1:n
        for j in i:n
            diff = abs(positions[i] - positions[j])
            K[i, j] = exp(-diff^2 / (2 * bandwidth^2))
            K[j, i] = K[i, j]
        end
    end

    return K
end

"""
    combined_kernel(G::Matrix{Float64};
                    kernels::Vector{Symbol}=[:linear, :ibs],
                    weights::Vector{Float64}=Float64[],
                    kernel_weights::Vector{Float64}=Float64[]) -> Matrix{Float64}

Compute combined kernel as weighted sum of multiple kernels.

# Arguments
- `G`: Genotype matrix (n_samples × n_variants)
- `kernels`: Vector of kernel types to combine
- `weights`: Variant weights
- `kernel_weights`: Weights for each kernel type (default: equal)

# Returns
- Combined kernel matrix (n_samples × n_samples)

# Details
The combined kernel is:
K = Σ_k w_k * K_k

where w_k are the kernel weights and K_k are the individual kernels.
"""
function combined_kernel(G::Matrix{Float64};
                         kernels::Vector{Symbol}=[:linear, :ibs],
                         weights::Vector{Float64}=Float64[],
                         kernel_weights::Vector{Float64}=Float64[])::Matrix{Float64}
    n_kernels = length(kernels)

    # Default to equal weights
    if isempty(kernel_weights)
        kernel_weights = fill(1.0 / n_kernels, n_kernels)
    end

    # Compute individual kernels
    K_list = [compute_kernel(G, k, weights=weights) for k in kernels]

    # Weighted combination
    K = zeros(size(K_list[1]))
    for (k, w) in zip(K_list, kernel_weights)
        K .+= w .* k
    end

    return K
end

"""
    estimate_optimal_bandwidth(G::Matrix{Float64}) -> Float64

Estimate optimal bandwidth for Gaussian kernel using median heuristic.

# Arguments
- `G`: Genotype matrix (n_samples × n_variants)

# Returns
- Estimated optimal bandwidth σ

# Details
Uses the median heuristic: σ = median(||g_i - g_j||) for all pairs i < j.
"""
function estimate_optimal_bandwidth(G::Matrix{Float64})::Float64
    n_samples = size(G, 1)

    # Handle missing values
    G_clean = copy(G)
    for j in 1:size(G, 2)
        col = G_clean[:, j]
        valid = .!isnan.(col)
        if any(valid)
            μ = mean(col[valid])
            G_clean[.!valid, j] .= μ
        else
            G_clean[:, j] .= 0.0
        end
    end

    # Compute pairwise distances
    distances = Float64[]
    for i in 1:n_samples
        for j in (i+1):n_samples
            diff = G_clean[i, :] .- G_clean[j, :]
            push!(distances, sqrt(sum(diff .^ 2)))
        end
    end

    return isempty(distances) ? 1.0 : median(distances)
end

