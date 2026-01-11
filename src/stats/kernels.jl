# ==============================================================================
# Kernel Functions for SKAT
# ==============================================================================
#
# This module implements kernel functions used in the Sequence Kernel
# Association Test (SKAT) and related variance-component tests.
#
# Based on: Wu et al. (2011), Lee et al. (2012)
# Reference: Zeggini & Morris, Chapter 7 - Variance Component Tests
# ==============================================================================

"""
    KernelType

Abstract type for kernel functions.
"""
abstract type KernelType end

"""
    LinearKernel

Linear (IBS-like) kernel: K = GWW'G'
This is the default kernel in SKAT.
"""
struct LinearKernel <: KernelType end

"""
    QuadraticKernel

Quadratic kernel: K = (1 + GWW'G')²
Captures pairwise interactions.
"""
struct QuadraticKernel <: KernelType end

"""
    IBSKernel

Identity-by-state kernel.
"""
struct IBSKernel <: KernelType end

"""
    PolynomialKernel

Polynomial kernel: K = (c + γ·GWW'G')^d
"""
struct PolynomialKernel <: KernelType
    degree::Int
    gamma::Float64
    coef::Float64

    PolynomialKernel(; degree::Int=2, gamma::Float64=1.0, coef::Float64=1.0) =
        new(degree, gamma, coef)
end

"""
    GaussianKernel

Gaussian (RBF) kernel.
"""
struct GaussianKernel <: KernelType
    sigma::Float64

    GaussianKernel(; sigma::Float64=1.0) = new(sigma)
end

# ==============================================================================
# Kernel Computation Functions
# ==============================================================================

"""
    compute_kernel(G::Matrix{Float64}, kernel::KernelType;
                   weights::Vector{Float64}=Float64[]) -> Matrix{Float64}

Compute kernel matrix from genotype matrix.

# Arguments
- `G`: Genotype matrix (n_samples × n_variants), missing values as NaN
- `kernel`: Kernel type
- `weights`: Optional variant weights

# Returns
- K: Kernel matrix (n_samples × n_samples)

# Example
```julia
K = compute_kernel(genotypes, LinearKernel(), weights=beta_weights)
```
"""
function compute_kernel(G::Matrix{Float64}, kernel::KernelType;
                         weights::Vector{Float64}=Float64[])::Matrix{Float64}
    n, p = size(G)

    # Handle missing values by imputation with mean
    G_imputed = copy(G)
    for j in 1:p
        col = G_imputed[:, j]
        valid = filter(!isnan, col)
        μ = isempty(valid) ? 0.0 : mean(valid)
        for i in 1:n
            if isnan(G_imputed[i, j])
                G_imputed[i, j] = μ
            end
        end
    end

    # Apply weights
    if isempty(weights)
        W = ones(p)
    else
        W = sqrt.(weights)  # Square root for symmetric weighting
    end

    # Weighted genotype matrix
    GW = G_imputed .* W'

    return compute_kernel_from_weighted(GW, kernel)
end

"""
    compute_kernel_from_weighted(GW::Matrix{Float64}, kernel::KernelType) -> Matrix{Float64}

Compute kernel from pre-weighted genotype matrix.
"""
function compute_kernel_from_weighted(GW::Matrix{Float64}, ::LinearKernel)::Matrix{Float64}
    # Linear kernel: K = GW * GW'
    return GW * GW'
end

function compute_kernel_from_weighted(GW::Matrix{Float64}, kernel::QuadraticKernel)::Matrix{Float64}
    # Quadratic kernel: K = (1 + GW * GW')²
    linear_K = GW * GW'
    return (1.0 .+ linear_K).^2
end

function compute_kernel_from_weighted(GW::Matrix{Float64}, kernel::PolynomialKernel)::Matrix{Float64}
    # Polynomial kernel
    linear_K = GW * GW'
    return (kernel.coef .+ kernel.gamma .* linear_K).^kernel.degree
end

function compute_kernel_from_weighted(GW::Matrix{Float64}, kernel::GaussianKernel)::Matrix{Float64}
    # Gaussian (RBF) kernel
    n = size(GW, 1)
    K = zeros(n, n)

    for i in 1:n
        for j in i:n
            diff = GW[i, :] - GW[j, :]
            sq_dist = sum(diff.^2)
            K[i, j] = exp(-sq_dist / (2 * kernel.sigma^2))
            K[j, i] = K[i, j]
        end
    end

    return K
end

function compute_kernel_from_weighted(GW::Matrix{Float64}, ::IBSKernel)::Matrix{Float64}
    # IBS kernel (for genotype data)
    n, p = size(GW)
    K = zeros(n, n)

    for i in 1:n
        K[i, i] = 1.0
        for j in (i+1):n
            # IBS similarity
            shared = sum(GW[i, :] .== GW[j, :])
            K[i, j] = shared / p
            K[j, i] = K[i, j]
        end
    end

    return K
end

"""
    linear_kernel(G::Matrix{Float64}; weights::Vector{Float64}=Float64[]) -> Matrix{Float64}

Convenience function for linear kernel.
"""
function linear_kernel(G::Matrix{Float64}; weights::Vector{Float64}=Float64[])::Matrix{Float64}
    compute_kernel(G, LinearKernel(); weights=weights)
end

"""
    ibs_kernel(G::Matrix{Float64}) -> Matrix{Float64}

Convenience function for IBS kernel.
"""
function ibs_kernel(G::Matrix{Float64})::Matrix{Float64}
    compute_kernel(G, IBSKernel())
end

"""
    quadratic_kernel(G::Matrix{Float64}; weights::Vector{Float64}=Float64[]) -> Matrix{Float64}

Convenience function for quadratic kernel.
"""
function quadratic_kernel(G::Matrix{Float64}; weights::Vector{Float64}=Float64[])::Matrix{Float64}
    compute_kernel(G, QuadraticKernel(); weights=weights)
end

# ==============================================================================
# Beta-Based Variant Weights
# ==============================================================================

"""
    beta_weights(maf::Vector{Float64}; a::Float64=1.0, b::Float64=25.0) -> Vector{Float64}

Compute variant weights based on beta density (Wu et al. 2011).

The weight for variant j is: w_j = Beta(MAF_j; a, b)

Default parameters (1, 25) up-weight rare variants.

# Arguments
- `maf`: Vector of minor allele frequencies
- `a`: First shape parameter (default: 1.0)
- `b`: Second shape parameter (default: 25.0)

# Returns
- Vector of weights

# Example
```julia
weights = beta_weights(mafs)  # Default: up-weight rare variants
weights = beta_weights(mafs, a=0.5, b=0.5)  # Equal weighting
```
"""
function beta_weights(maf::Vector{Float64}; a::Float64=1.0, b::Float64=25.0)::Vector{Float64}
    weights = Float64[]

    for m in maf
        if isnan(m) || m <= 0 || m >= 0.5
            push!(weights, 0.0)
        else
            # Beta density at MAF
            w = pdf(Beta(a, b), m)
            push!(weights, w)
        end
    end

    return weights
end

"""
    madsen_browning_weights(maf::Vector{Float64}, n_samples::Int) -> Vector{Float64}

Compute Madsen-Browning weights.

Weight = 1 / sqrt(MAF * (1 - MAF) * n)

These weights up-weight rare variants based on sampling variance.

# Reference
Madsen BE, Browning SR (2009). A groupwise association test for rare mutations
using a weighted sum statistic.
"""
function madsen_browning_weights(maf::Vector{Float64}, n_samples::Int)::Vector{Float64}
    weights = Float64[]

    for m in maf
        if isnan(m) || m <= 0 || m >= 1
            push!(weights, 0.0)
        else
            # Standard error of allele frequency estimate
            se = sqrt(m * (1 - m) / (2 * n_samples))
            push!(weights, 1.0 / max(se, 1e-6))
        end
    end

    return weights
end

"""
    constant_weights(n_variants::Int) -> Vector{Float64}

Return constant (equal) weights.
"""
function constant_weights(n_variants::Int)::Vector{Float64}
    return ones(n_variants)
end

"""
    functional_weights(variants::Vector{VariantInfo};
                        cadd_weight::Float64=1.0,
                        polyphen_weight::Float64=0.5) -> Vector{Float64}

Compute weights based on functional annotations.

Combines CADD scores, PolyPhen predictions, and other annotations.
"""
function functional_weights(variants::Vector{VariantInfo};
                             cadd_weight::Float64=1.0,
                             polyphen_weight::Float64=0.5)::Vector{Float64}
    weights = Float64[]

    for var in variants
        w = 1.0

        # CADD score (typically 0-40, scaled to 0-1)
        cadd = get(var.info, "CADD_PHRED", NaN)
        if !isnan(cadd) && cadd > 0
            w += cadd_weight * (cadd / 40.0)
        end

        # PolyPhen score (0-1)
        polyphen = get(var.info, "POLYPHEN_SCORE", NaN)
        if !isnan(polyphen)
            w += polyphen_weight * polyphen
        end

        push!(weights, w)
    end

    # Normalize
    max_w = maximum(weights)
    return max_w > 0 ? weights ./ max_w : weights
end

# ==============================================================================
# SKAT-O Rho Grid
# ==============================================================================

"""
    skat_o_rho_grid(; n_rho::Int=11) -> Vector{Float64}

Generate rho grid for SKAT-O optimization.

Default grid: [0, 0.1, 0.2, ..., 0.9, 1]
- rho = 0: Pure SKAT (variance component)
- rho = 1: Pure Burden test
"""
function skat_o_rho_grid(; n_rho::Int=11)::Vector{Float64}
    return collect(range(0.0, 1.0, length=n_rho))
end

"""
    combined_kernel(K_skat::Matrix{Float64}, K_burden::Matrix{Float64},
                    rho::Float64) -> Matrix{Float64}

Compute combined SKAT-O kernel:
K(ρ) = (1 - ρ) * K_SKAT + ρ * K_burden

# Arguments
- `K_skat`: SKAT kernel matrix
- `K_burden`: Burden kernel matrix (G * 1 * 1' * G')
- `rho`: Mixing parameter in [0, 1]

# Returns
- Combined kernel matrix
"""
function combined_kernel(K_skat::Matrix{Float64}, K_burden::Matrix{Float64},
                          rho::Float64)::Matrix{Float64}
    return (1 - rho) * K_skat + rho * K_burden
end

"""
    burden_kernel(G::Matrix{Float64}; weights::Vector{Float64}=Float64[]) -> Matrix{Float64}

Compute burden-style kernel matrix.

K_burden = G * W * 1 * 1' * W * G'

where W is diagonal weight matrix.
"""
function burden_kernel(G::Matrix{Float64}; weights::Vector{Float64}=Float64[])::Matrix{Float64}
    n, p = size(G)

    # Handle missing values
    G_imputed = copy(G)
    for j in 1:p
        col = G_imputed[:, j]
        valid = filter(!isnan, col)
        μ = isempty(valid) ? 0.0 : mean(valid)
        for i in 1:n
            if isnan(G_imputed[i, j])
                G_imputed[i, j] = μ
            end
        end
    end

    # Apply weights
    W = isempty(weights) ? ones(p) : weights

    # Weighted sum (burden score)
    burden_scores = G_imputed * W

    # Outer product
    return burden_scores * burden_scores'
end

# ==============================================================================
# Kernel Eigendecomposition
# ==============================================================================

"""
    kernel_eigenvalues(K::Matrix{Float64}; tol::Float64=1e-10) -> Vector{Float64}

Compute positive eigenvalues of kernel matrix.

# Arguments
- `K`: Kernel matrix (symmetric positive semi-definite)
- `tol`: Tolerance for considering eigenvalues as positive

# Returns
- Vector of positive eigenvalues in descending order
"""
function kernel_eigenvalues(K::Matrix{Float64}; tol::Float64=1e-10)::Vector{Float64}
    # Ensure symmetry
    K_sym = (K + K') / 2

    # Eigendecomposition
    eigen_result = eigen(Symmetric(K_sym))

    # Filter positive eigenvalues
    λ = filter(x -> x > tol, eigen_result.values)

    return sort(λ, rev=true)
end

"""
    project_kernel(K::Matrix{Float64}, P::Matrix{Float64}) -> Matrix{Float64}

Project kernel onto residual space (for covariate adjustment).

K_adj = P' * K * P

where P is the projection matrix onto residual space.
"""
function project_kernel(K::Matrix{Float64}, P::Matrix{Float64})::Matrix{Float64}
    return P' * K * P
end

"""
    compute_projection_matrix(X::Matrix{Float64}) -> Matrix{Float64}

Compute projection matrix onto residual space of covariates.

P = I - X * (X'X)^(-1) * X'
"""
function compute_projection_matrix(X::Matrix{Float64})::Matrix{Float64}
    n = size(X, 1)
    XtX_inv = pinv(X' * X)
    return Matrix{Float64}(I, n, n) - X * XtX_inv * X'
end
