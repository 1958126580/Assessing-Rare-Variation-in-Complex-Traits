# ==============================================================================
# Eigendecomposition Utilities
# ==============================================================================
#
# This module provides efficient eigendecomposition routines for kernel matrices
# used in variance-component testing.
#
# Based on: Wu et al. (2011), numerical methods for SKAT
# ==============================================================================

"""
    EigenResult

Result of eigendecomposition with filtering.

# Fields
- `values::Vector{Float64}`: Positive eigenvalues
- `vectors::Matrix{Float64}`: Corresponding eigenvectors
- `n_components::Int`: Number of retained components
- `total_variance::Float64`: Sum of all eigenvalues
- `retained_variance::Float64`: Sum of retained eigenvalues
"""
struct EigenResult
    values::Vector{Float64}
    vectors::Matrix{Float64}
    n_components::Int
    total_variance::Float64
    retained_variance::Float64
end

"""
    eigen_decompose(K::Matrix{Float64}; tol::Float64=1e-10) -> EigenResult

Compute eigendecomposition of symmetric positive semi-definite matrix.

# Arguments
- `K`: Kernel matrix (symmetric, PSD)
- `tol`: Tolerance for considering eigenvalues as positive

# Returns
- `EigenResult`: Eigenvalues and eigenvectors with statistics
"""
function eigen_decompose(K::Matrix{Float64}; tol::Float64=1e-10)::EigenResult
    n = size(K, 1)

    # Ensure symmetry
    K_sym = (K + K') / 2

    # Compute full eigendecomposition
    F = eigen(Symmetric(K_sym))

    # Sort by eigenvalue (descending)
    idx = sortperm(F.values, rev=true)
    all_values = F.values[idx]
    all_vectors = F.vectors[:, idx]

    # Filter positive eigenvalues
    pos_idx = findall(x -> x > tol, all_values)

    if isempty(pos_idx)
        return EigenResult(
            Float64[], zeros(n, 0), 0, 0.0, 0.0
        )
    end

    values = all_values[pos_idx]
    vectors = all_vectors[:, pos_idx]

    total_var = sum(max.(all_values, 0))
    retained_var = sum(values)

    EigenResult(values, vectors, length(values), total_var, retained_var)
end

"""
    truncated_eigen(K::Matrix{Float64}; n_components::Int=0,
                    variance_threshold::Float64=0.99) -> EigenResult

Compute truncated eigendecomposition for dimensionality reduction.

# Arguments
- `K`: Kernel matrix
- `n_components`: Number of components to retain (0 = auto)
- `variance_threshold`: Retain components explaining this fraction of variance

# Returns
- `EigenResult`: Truncated eigendecomposition
"""
function truncated_eigen(K::Matrix{Float64}; n_components::Int=0,
                          variance_threshold::Float64=0.99)::EigenResult
    full = eigen_decompose(K)

    if isempty(full.values)
        return full
    end

    # Determine number of components
    if n_components > 0
        n_keep = min(n_components, length(full.values))
    else
        # Keep components until variance threshold reached
        cumvar = cumsum(full.values) / full.total_variance
        n_keep = findfirst(x -> x >= variance_threshold, cumvar)
        n_keep = n_keep === nothing ? length(full.values) : n_keep
    end

    values = full.values[1:n_keep]
    vectors = full.vectors[:, 1:n_keep]
    retained_var = sum(values)

    EigenResult(values, vectors, n_keep, full.total_variance, retained_var)
end

"""
    regularized_eigen(K::Matrix{Float64}; lambda::Float64=1e-6) -> EigenResult

Compute eigendecomposition with ridge regularization.

K_reg = K + λI

This ensures numerical stability for ill-conditioned matrices.
"""
function regularized_eigen(K::Matrix{Float64}; lambda::Float64=1e-6)::EigenResult
    n = size(K, 1)
    K_reg = K + lambda * I
    return eigen_decompose(K_reg)
end

"""
    compute_skat_eigenvalues(K::Matrix{Float64}, P::Matrix{Float64};
                              tol::Float64=1e-10) -> Vector{Float64}

Compute eigenvalues for SKAT statistic after projection.

These are eigenvalues of P' * K * P / 2 which determine the
distribution of the Q statistic.

# Arguments
- `K`: Kernel matrix
- `P`: Projection matrix (I - X(X'X)^(-1)X')
- `tol`: Tolerance for positive eigenvalues

# Returns
- Vector of positive eigenvalues
"""
function compute_skat_eigenvalues(K::Matrix{Float64}, P::Matrix{Float64};
                                   tol::Float64=1e-10)::Vector{Float64}
    # K_adj = P' * K * P (or equivalently P * K * P for symmetric P)
    K_adj = P * K * P

    # Eigenvalues of K_adj / 2 give the mixture weights
    F = eigen(Symmetric((K_adj + K_adj') / 4))

    # Filter positive eigenvalues
    return filter(x -> x > tol, F.values)
end

"""
    compute_skat_eigenvalues_logistic(K::Matrix{Float64}, X::Matrix{Float64},
                                       W::Vector{Float64};
                                       tol::Float64=1e-10) -> Vector{Float64}

Compute eigenvalues for SKAT under logistic model.

The eigenvalues are from: W^(1/2) * (I - X(X'WX)^(-1)X'W) * K * (I - WX(X'WX)^(-1)X') * W^(1/2) / 2

# Arguments
- `K`: Kernel matrix
- `X`: Covariate matrix
- `W`: Weight vector (p(1-p) from logistic model)
- `tol`: Tolerance

# Returns
- Vector of positive eigenvalues
"""
function compute_skat_eigenvalues_logistic(K::Matrix{Float64}, X::Matrix{Float64},
                                            W::Vector{Float64};
                                            tol::Float64=1e-10)::Vector{Float64}
    n = length(W)
    W_sqrt = Diagonal(sqrt.(W))
    W_mat = Diagonal(W)

    # Projection matrix under weighted model
    XtWX_inv = pinv(X' * W_mat * X)
    P = Matrix{Float64}(I, n, n) - X * XtWX_inv * X' * W_mat

    # Weighted projected kernel
    K_adj = W_sqrt * P * K * P' * W_sqrt / 2

    # Eigenvalues
    F = eigen(Symmetric((K_adj + K_adj') / 2))

    return filter(x -> x > tol, F.values)
end

"""
    low_rank_approximation(K::Matrix{Float64}, rank::Int) -> Matrix{Float64}

Compute low-rank approximation of kernel matrix.

K_approx = U * Λ * U' where only top 'rank' eigenvalue/vector pairs are used.
"""
function low_rank_approximation(K::Matrix{Float64}, rank::Int)::Matrix{Float64}
    result = truncated_eigen(K, n_components=rank)

    if result.n_components == 0
        return zeros(size(K))
    end

    # K_approx = V * Λ * V'
    return result.vectors * Diagonal(result.values) * result.vectors'
end

"""
    matrix_sqrt(K::Matrix{Float64}; tol::Float64=1e-10) -> Matrix{Float64}

Compute matrix square root K^(1/2) such that K^(1/2) * K^(1/2) = K.
"""
function matrix_sqrt(K::Matrix{Float64}; tol::Float64=1e-10)::Matrix{Float64}
    result = eigen_decompose(K, tol=tol)

    if result.n_components == 0
        return zeros(size(K))
    end

    # K^(1/2) = V * Λ^(1/2) * V'
    sqrt_λ = sqrt.(result.values)
    return result.vectors * Diagonal(sqrt_λ) * result.vectors'
end

"""
    matrix_inv_sqrt(K::Matrix{Float64}; tol::Float64=1e-10) -> Matrix{Float64}

Compute matrix inverse square root K^(-1/2).
"""
function matrix_inv_sqrt(K::Matrix{Float64}; tol::Float64=1e-10)::Matrix{Float64}
    result = eigen_decompose(K, tol=tol)

    if result.n_components == 0
        return zeros(size(K))
    end

    # K^(-1/2) = V * Λ^(-1/2) * V'
    inv_sqrt_λ = 1.0 ./ sqrt.(result.values)
    return result.vectors * Diagonal(inv_sqrt_λ) * result.vectors'
end

"""
    condition_number(K::Matrix{Float64}) -> Float64

Compute condition number of matrix (ratio of largest to smallest eigenvalue).
"""
function condition_number(K::Matrix{Float64})::Float64
    result = eigen_decompose(K)

    if result.n_components == 0
        return Inf
    end

    return result.values[1] / result.values[end]
end

"""
    effective_rank(K::Matrix{Float64}; threshold::Float64=0.01) -> Int

Compute effective rank (number of eigenvalues > threshold * max eigenvalue).
"""
function effective_rank(K::Matrix{Float64}; threshold::Float64=0.01)::Int
    result = eigen_decompose(K)

    if result.n_components == 0
        return 0
    end

    max_λ = result.values[1]
    return count(λ -> λ > threshold * max_λ, result.values)
end

# ==============================================================================
# Sparse Eigendecomposition
# ==============================================================================

"""
    sparse_eigen_top_k(K::SparseMatrixCSC{Float64}, k::Int) -> EigenResult

Compute top k eigenvalues and eigenvectors of sparse matrix.
Uses iterative methods suitable for large sparse matrices.
"""
function sparse_eigen_top_k(K::SparseMatrixCSC{Float64}, k::Int)::EigenResult
    n = size(K, 1)
    k = min(k, n - 1)

    # Power iteration with deflation
    values = Float64[]
    vectors = zeros(n, k)

    K_working = copy(K)

    for i in 1:k
        # Power iteration for largest eigenvalue
        v = randn(n)
        v = v / norm(v)

        for _ in 1:100
            v_new = K_working * v
            λ = v' * v_new

            if norm(v_new) < 1e-10
                break
            end

            v_new = v_new / norm(v_new)

            if norm(v_new - v) < 1e-8
                break
            end

            v = v_new
        end

        λ = v' * K_working * v

        if λ < 1e-10
            break
        end

        push!(values, λ)
        vectors[:, i] = v

        # Deflate
        K_working = K_working - λ * sparse(v * v')
    end

    n_comp = length(values)
    total_var = tr(Matrix(K))

    EigenResult(values, vectors[:, 1:n_comp], n_comp, total_var, sum(values))
end
