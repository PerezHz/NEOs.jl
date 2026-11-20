"""
    lscovariance(V, x [, idxs [, P]]; kwargs...)

Return the covariance matrix of the parameters `x[idxs]` (default: `idxs = eachindex(x)`)
of a least squares fit evaluated at `x`, given the vector of normalized (whitened)
residuals `V` and an optional penalty term `P`, such that the target function is
`Q = (V ⋅ V) / N + P` with `N = length(V)`. Return a tuple `(Γ, covtype, λ)`, where
`Γ` is the covariance matrix, `covtype` the type of covariance matrix that was computed
and `λ` the curvature eigenvalues (see below).

The full Hessian, i.e. the observed information matrix, of the target function is

    H = (N / 2) ∇²Q = BᵀB + S,

where `B = ∂V/∂x` is the design matrix, `BᵀB` the Gauss-Newton normal matrix and
`S = Σₖ Vₖ ∇²Vₖ + (N / 2) ∇²P` the curvature term; all the derivatives are computed
via jet transport. To avoid the loss of precision of factorizing `H` (whose condition
number is the square of that of `B`), the computation is carried out in square-root
form:

1. compute the singular value decomposition `B = U Σ Rᵀ` and the whitening matrix
    `M = R Σ⁻¹`, so that the Gauss-Newton normal matrix in the whitened parameters
    `y = M⁻¹ x` is the identity, i.e. `Mᵀ (BᵀB) M = I`,
2. compute the whitened curvature term `S̃ = Mᵀ S M` (term by term) and its
    eigenvalues `λ`, the curvature eigenvalues,
3. the whitened Hessian is `H̃ = Mᵀ H M = I + S̃`, so the inverse of the full Hessian
    is `H⁻¹ = M (I + S̃)⁻¹ Mᵀ`, while the inverse of the Gauss-Newton normal matrix is
    `(BᵀB)⁻¹ = M Mᵀ`.

The curvature eigenvalues measure, in each whitened direction, the relative contribution
of the curvature term to the information: if `|λ| ≪ 1` the Hessian and Gauss-Newton
covariance matrices coincide, while if `λ ≤ -1` the full Hessian is not positive
definite, i.e. `x` is not a minimum of the target function.

!!! note
    The square-root form avoids squaring the condition number of `B` in the computation
    of `Γ`, which is accurate even when `cond(B)² > 1 / eps`. However, the condition
    number of `Γ` itself is `≈ cond(B)²`; in that case, its smallest eigenvalues are lost
    to roundoff and `Γ` is only positive semi-definite in floating point arithmetic,
    although its diagonal (the variances) is always positive.

The possible values of `covtype` are:
- `:hessian`: inverse of the full Hessian,
- `:gaussnewton`: inverse of the Gauss-Newton normal matrix,
- `:indefinite`: the full Hessian is not positive definite (`Γ` is filled with `NaN`s),
- `:singular`: the design matrix is rank deficient (`Γ` and `λ` are filled with `NaN`s).

# Keyword arguments

- `covtype::Symbol`: type of covariance matrix to compute: `:hessian`, `:gaussnewton` or
    `:auto`, i.e. `:hessian` if the full Hessian is positive definite and `:gaussnewton`
    otherwise (default: `:auto`).
- `rtol::Real`: relative tolerance for the singular values of `B` and threshold for the
    eigenvalues of the whitened Hessian `I + S̃` (default: `1E-12`).

!!! reference
    See section 5.2 of:
    - https://doi.org/10.1017/CBO9781139175371
"""
function lscovariance(
        V::AbstractVector{TaylorN{T}}, x::AbstractVector{T},
        idxs::AbstractVector{Int} = eachindex(x),
        P::Union{Nothing, TaylorN{T}} = nothing;
        covtype::Symbol = :auto, rtol::Real = 1E-12
    ) where {T <: Real}
    # Consistency checks
    covtype in (:auto, :hessian, :gaussnewton) || throw(ArgumentError("`covtype` must \
        be one of `:auto`, `:hessian` or `:gaussnewton`"))
    # Number of parameters and residuals
    n, N = length(idxs), length(V)
    nanΓ, nanλ = fill(T(NaN), n, n), fill(T(NaN), n)
    (n == 0 || N < n) && return nanΓ, :singular, nanλ
    # Normalized residuals, their gradients and the design matrix at x
    z = Vector{T}(undef, N)
    G = Matrix{TaylorN{T}}(undef, N, n)
    B = Matrix{T}(undef, N, n)
    for (k, v) in enumerate(V)
        z[k] = v(x)
        for (j, l) in enumerate(idxs)
            G[k, j] = TS.differentiate(v, l)
            B[k, j] = G[k, j](x)
        end
    end
    # Singular value decomposition of the design matrix
    F = svd(B)
    s = F.S
    (!(s[1] > 0) || !(s[end] > rtol * s[1])) && return nanΓ, :singular, nanλ
    # Whitening matrix
    M = F.V * Diagonal(inv.(s))
    # Gauss-Newton covariance matrix
    Γ_GN = _symmetrize(M * M')
    # Whitened curvature term
    S̃ = zeros(T, n, n)
    Hk = Matrix{T}(undef, n, n)
    for k in eachindex(z)
        for j in 1:n, i in 1:n
            Hk[i, j] = TS.differentiate(G[k, j], idxs[i])(x)
        end
        S̃ .+= z[k] .* (M' * Hk * M)
    end
    if !isnothing(P)
        for j in 1:n, i in 1:n
            Hk[i, j] = TS.differentiate(TS.differentiate(P, idxs[j]), idxs[i])(x)
        end
        S̃ .+= (N / 2) .* (M' * Hk * M)
    end
    # Curvature eigenvalues
    E = eigen(Symmetric(_symmetrize(S̃)))
    λ = E.values
    covtype == :gaussnewton && return Γ_GN, :gaussnewton, λ
    # Full Hessian covariance matrix
    if all(l -> 1 + l > rtol, λ)
        Γ_H = M * E.vectors * Diagonal(inv.(1 .+ λ)) * E.vectors' * M'
        return _symmetrize(Γ_H), :hessian, λ
    end
    covtype == :auto && return Γ_GN, :gaussnewton, λ
    return nanΓ, :indefinite, λ
end

lscovariance(res::AbstractResidualSet{T, TaylorN{T}}, x::AbstractVector{T},
             idxs::AbstractVector{Int} = eachindex(x),
             P::Union{Nothing, TaylorN{T}} = nothing; kwargs...) where {T <: Real} =
    lscovariance(normalized_residuals(res), x, idxs, P; kwargs...)

lscovariance(ls::AbstractLeastSquaresMethod{T}, x::AbstractVector{T},
             idxs::AbstractVector{Int} = eachindex(x); kwargs...) where {T <: Real} =
    lscovariance(ls.V, x, idxs, ls.P; kwargs...)

_symmetrize(A::AbstractMatrix) = (A + A') / 2
