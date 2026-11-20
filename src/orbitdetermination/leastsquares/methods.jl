"""
    AbstractLeastSquares{T <: Real}

Supertype for the least squares interface.
"""
abstract type AbstractLeastSquares{T <: Real} end

numtype(::AbstractLeastSquares{T}) where {T} = T

"""
    AbstractLeastSquaresCache{T} <: AbstractLeastSquares{T}

Supertype for the least squares caches interface.
"""
abstract type AbstractLeastSquaresCache{T} <: AbstractLeastSquares{T} end

struct LeastSquaresCache{T} <: AbstractLeastSquaresCache{T}
    x0::Vector{T}
    xs::Matrix{T}
    Qs::Vector{T}
    idxs::Vector{Int}
    maxiter::Int
end

"""
    LeastSquaresCache(x0 [, idxs]; kwargs...)

Return a cache for [`leastsquares!`](@ref) with initial guess `x0`. If `idxs`
(default: `eachindex(x0)`) is given, perform the minimization over a subset
of the parameters.

# Keyword argument

- `maxiter::Int`: maximum number of iterations (default: `25`)
"""
function LeastSquaresCache(x0::AbstractVector{T}, idxs::AbstractVector{Int} = eachindex(x0),
    maxiter::Int = 25) where {T <: Real}
    xs = Matrix{T}(undef, length(x0), maxiter + 1)
    Qs = Vector{T}(undef, maxiter + 1)
    return LeastSquaresCache{T}(x0, xs, Qs, idxs, maxiter)
end

"""
    AbstractLeastSquaresMethod{T} <: AbstractLeastSquares{T}

Supertype for the least squares methods interface.

Every least squares `method`:
- is a mutable subtype of `AbstractLeastSquaresMethod{T}`,
- has a `method(res, x0 [, idxs])` constructor,
- defines `getid`, `lsstep`, `normalmatrix` and `update`,
- has the fields `V::Vector{TaylorN{T}}` (normalized residuals) and `P::TaylorN{T}`
    (penalty term), used to compute the covariance matrix (see [`lscovariance`](@ref)).

`lsstep(method, x)` returns a step `Δx` and a flag that is `false` if the step could
not be computed; methods that may reject steps (i.e. return a null step that should
not be considered for convergence) must also override `isrejected(method, Δx)`.
`normalmatrix(method, x)` returns the Gauss-Newton normal matrix, which defines the
Mahalanobis distance used in the convergence test of [`leastsquares!`](@ref).
"""
abstract type AbstractLeastSquaresMethod{T} <: AbstractLeastSquares{T} end

isrejected(::AbstractLeastSquaresMethod, Δx) = false

"""
    leastsquares!(ls, cache; kwargs...)

Minimize the target function in `ls` via least squares, using the
containers in `cache` to save intermediate results.

# Keyword arguments

- `Qtol::Real`: target function absolute tolerance (default: `1E-3`).
- `Mtol::Real`: Mahalanobis distance tolerance (default: `1E-3`).
- `covtype::Symbol`: type of covariance matrix (default: `:auto`).
- `covrtol::Real`: relative tolerance for the covariance matrix (default: `1E-12`).
- `covariance::Bool`: whether to compute the covariance matrix (default: `true`).

See also [`lscovariance`](@ref).
"""
function leastsquares!(ls::AbstractLeastSquaresMethod{T}, cache::LeastSquaresCache{T};
                       Qtol::T = 1E-3, Mtol::T = 1E-3, covtype::Symbol = :auto,
                       covrtol::Real = 1E-12, covariance::Bool = true) where {T <: Real}
    # Allocate memory for least squares fit
    fit = LeastSquaresFit(T, typeof(ls))
    # Unfold
    @unpack x0, xs, Qs, idxs, maxiter = cache
    # Initial conditions
    for j in axes(xs, 2)
        xs[:, j] .= x0
    end
    Qs[1] = evaluate(ls.Q, x0)
    Qs[1] < 0 && return fit
    Qs[2:end] .= T(Inf)
    # Main loop
    for i in 1:maxiter
        # Least squares step
        Δx, flag = lsstep(ls, xs[:, i])
        !flag && return fit
        # Update rule
        xs[idxs, i+1] .= xs[idxs, i] + Δx
        Qs[i+1] = evaluate(ls.Q, xs[:, i+1])
        Qs[i+1] < 0 && return fit
        # Convergence condition
        if !isrejected(ls, Δx)
            C = normalmatrix(ls, xs[:, i])
            M = dot(Δx, C, Δx) / length(idxs)
            if abs(Qs[i+1] - Qs[i]) < Qtol || (M > 0 && sqrt(M) < Mtol)
                break
            end
        end
    end
    # Choose best iteration
    i = argmin(Qs)
    # Skip the covariance matrix
    if !covariance
        return LeastSquaresFit(true, xs[:, i], Matrix{T}(undef, 0, 0), typeof(ls), :none,
                               Vector{T}(undef, 0))
    end
    # Covariance matrix
    Γ, kind, curvature = lscovariance(ls, xs[:, i], idxs; covtype, rtol = covrtol)
    if kind != :singular
        fit = LeastSquaresFit(true, xs[:, i], Γ, typeof(ls), kind, curvature)
    end
    return fit
end

"""
    leastsquares(method, res, x0 [, idxs]; kwargs...)

Use least squares `method` to minimize the normalized mean square of a
set of O-C residuals `res`, starting from initial guess `x0`. If `idxs`
(default: `eachindex(x0)`) is given, perform the minimization over a
subset of the parameters.

# Keyword arguments

- `penalty::Union{Nothing, TaylorN{<:Real}}`: penalty term for target
    function (default: `nothing`).
- `maxiter::Int`: maximum number of iterations (default: `25`).
- `Qtol::Real`: target function absolute tolerance (default: `1E-3`).
- `Mtol::Real`: Mahalanobis distance tolerance (default: `1E-3`).
- `covtype::Symbol`: type of covariance matrix (default: `:auto`).
- `covrtol::Real`: relative tolerance for the covariance matrix (default: `1E-12`).

See also [`lscovariance`](@ref).
"""
function leastsquares(
        method::Type{<:AbstractLeastSquaresMethod{T}},
        res::AbstractResidualSet{T, TaylorN{T}},
        x0::AbstractVector{T},
        idxs::AbstractVector{Int} = eachindex(x0);
        penalty::Union{Nothing, TaylorN{T}} = nothing,
        maxiter::Int = 25, Qtol::T = 1E-3, Mtol::T = 1E-3,
        covtype::Symbol = :auto, covrtol::Real = 1E-12
    ) where {T <: Real}
    # Consistency checks
    @assert length(idxs) ≤ length(x0) == get_numvars()
    # Initialize least squares method and cache
    ls = method(res, x0, idxs; penalty)
    cache = LeastSquaresCache(x0, idxs, maxiter)
    # Main loop
    fit = leastsquares!(ls, cache; Qtol, Mtol, covtype, covrtol)
    return fit
end

# Square-root factor R of the Gauss-Newton normal matrix BᵀB = RᵀR at x, where B is the
# design matrix of the normalized residuals V with respect to x[idxs]. R = Σ Vᵀ is
# computed from the singular value decomposition B = U Σ Vᵀ; singular values below
# rtol times the largest one are raised to that threshold, so R is always invertible
function gnfactor(V::AbstractVector{TaylorN{T}}, x::AbstractVector{T},
                  idxs::AbstractVector{Int}; rtol::Real = 1E-12) where {T <: Real}
    n, N = length(idxs), length(V)
    B = zeros(T, max(N, n), n)
    for (k, v) in enumerate(V), (j, l) in enumerate(idxs)
        B[k, j] = TS.differentiate(v, l)(x)
    end
    F = svd(B)
    s = F.S
    smax = maximum(s; init = zero(T))
    s = iszero(smax) ? ones(T, n) : max.(s, rtol * smax)
    return Diagonal(s) * F.Vt
end

# Gradient and full Hessian of the target function Q in the whitened parameters
# y = R x, scaled by N/2 so that the Gauss-Newton part of the whitened Hessian is
# the identity
function whitenedmodel(dQ::AbstractVector{T}, d2Q::AbstractMatrix{T},
                       Rinv::AbstractMatrix{T}, nobs::Int) where {T <: Real}
    g̃ = (nobs / 2) * (Rinv' * dQ)
    H̃ = (nobs / 2) * (Rinv' * d2Q * Rinv)
    return g̃, (H̃ + H̃') / 2
end

"""
    trsubproblem(H̃, g̃, Δ)
    trsubproblem(E::Eigen, g̃, Δ)

Return the step `p` that minimizes the quadratic model `m(p) = g̃ᵀ p + pᵀ H̃ p / 2`
subject to `‖p‖ ≤ Δ`, where `H̃` is a symmetric (possibly indefinite) matrix with
eigen decomposition `E`. If `H̃` is positive definite and the Newton step `-H̃⁻¹ g̃`
lies inside the trust region, return the Newton step; otherwise, return
`p(μ) = -(H̃ + μ I)⁻¹ g̃` with `μ ≥ max(0, -λ_min(H̃))` such that `‖p(μ)‖ = Δ`,
including the so-called hard case.

!!! reference
    See section 4.3 of:
    - https://doi.org/10.1007/978-0-387-40065-5
"""
trsubproblem(H̃::AbstractMatrix, g̃::AbstractVector, Δ::Real) =
    trsubproblem(eigen(Symmetric(Matrix(H̃))), g̃, Δ)

function trsubproblem(E::Eigen, g̃::AbstractVector{T}, Δ::Real) where {T <: Real}
    λ, Ev = E.values, E.vectors
    # Components of the gradient in the eigenbasis
    a = Ev' * g̃
    iszero(norm(a)) && !(λ[1] < 0) && return zeros(T, length(g̃))
    # Norm of p(μ)
    φ(μ) = sqrt(sum(i -> (a[i] / (λ[i] + μ))^2, eachindex(a)))
    # Newton step
    if λ[1] > 0 && φ(zero(T)) ≤ Δ
        return -(Ev * (a ./ λ))
    end
    # Lower bound of μ
    μlo = max(zero(T), -λ[1])
    # Hard case: the gradient has (almost) no component along the eigenvectors of
    # the smallest eigenvalue, so ‖p(μ)‖ < Δ for all admissible μ
    δ = sqrt(eps(T)) * max(one(T), abs(λ[1]))
    hard = map(l -> l + μlo ≤ δ, λ)
    if any(hard) && all(i -> !hard[i] || abs(a[i]) ≤ δ * norm(a), eachindex(a))
        b = [hard[i] ? zero(T) : a[i] / (λ[i] + μlo) for i in eachindex(a)]
        if norm(b) ≤ Δ
            p = -(Ev * b)
            τ = sqrt(max(zero(T), Δ^2 - norm(b)^2))
            return p + τ * Ev[:, 1]
        end
    end
    # Find μ such that ‖p(μ)‖ = Δ by bisection; φ is decreasing for μ > μlo
    lo = μlo
    hi = μlo + norm(a) / Δ + δ
    while φ(hi) > Δ
        hi = 2 * hi + δ
    end
    for _ in 1:200
        mid = (lo + hi) / 2
        if φ(mid) > Δ
            lo = mid
        else
            hi = mid
        end
        (hi - lo) ≤ eps(T) * max(one(T), hi) && break
    end
    return -(Ev * (a ./ (λ .+ hi)))
end

"""
    Newton(res, x0 [, idxs]; kwargs...)

Newton method for minimizing the normalized mean square of a set of
O-C residuals `res`, starting from initial guess `x0`. If `idxs`
(default: `eachindex(x0)`) is given, perform the minimization
over a subset of the parameters.

Each step uses the full Hessian of the target function, computed via jet
transport, and is globalized with a trust region in the parameters whitened
by the Gauss-Newton normal matrix at `x0` (see [`trsubproblem`](@ref)). If the
Hessian is positive definite and the Newton step lies inside the trust region,
the classical Newton step is taken; otherwise, the step minimizes the quadratic
model within the trust region, which handles indefinite Hessians (e.g. far from
the minimum). Steps that do not decrease the target function are rejected and
the trust region is shrunk.

See also [`leastsquares`](@ref).

# Keyword arguments

- `penalty::Union{Nothing, TaylorN{<:Real}}`: penalty term for target
    function (default: `nothing`).

!!! reference
    See sections 5.2 and 5.3 of:
    - https://doi.org/10.1017/CBO9781139175371
    See chapter 4 of:
    - https://doi.org/10.1007/978-0-387-40065-5
"""
mutable struct Newton{T} <: AbstractLeastSquaresMethod{T}
    nobs::Int
    npar::Int
    idxs::Vector{Int}
    Q::TaylorN{T}
    GQ::Vector{TaylorN{T}}
    HQ::Matrix{TaylorN{T}}
    dQ::Vector{T}
    d2Q::Matrix{T}
    V::Vector{TaylorN{T}}
    P::TaylorN{T}
    R::Matrix{T}
    Rinv::Matrix{T}
    Δ::T
    rejected::Bool
end

getid(::Newton) = "Newton"
targetfunction(x::Newton) = x.Q
isrejected(ls::Newton, Δx) = ls.rejected

function Newton(
        res::AbstractResidualSet{T, TaylorN{T}},
        x0::AbstractVector{T},
        idxs::AbstractVector{Int} = eachindex(x0);
        penalty::Union{Nothing, TaylorN{T}} = nothing
    ) where {T <: Real}
    # Number of observations and degrees of freedom
    nobs, npar = notoutobs(res), length(idxs)
    # Mean square residual
    Q = nms(res)
    if !isnothing(penalty)
        Q += penalty
    end
    # Gradient and Hessian
    GQ = Vector{TaylorN{T}}(undef, npar)
    HQ = Matrix{TaylorN{T}}(undef, npar, npar)
    for j in eachindex(idxs)
        GQ[j] = TaylorSeries.differentiate(Q, idxs[j])
        for i in eachindex(idxs)
            HQ[i, j] = TS.differentiate(GQ[j], idxs[i])
        end
    end
    # Evaluate gradient and hessian
    dQ = evaluate(GQ, x0)
    d2Q = evaluate(HQ, x0)
    # Normalized residuals and penalty term
    V = normalized_residuals(res)
    P = isnothing(penalty) ? zero(Q) : penalty
    # Square-root factor of the Gauss-Newton normal matrix
    R = gnfactor(V, x0, idxs)
    Rinv = inv(R)

    return Newton{T}(nobs, npar, collect(idxs), Q, GQ, HQ, dQ, d2Q, V, P, R, Rinv,
                     T(Inf), false)
end

function lsstep(ls::Newton{T}, x::AbstractVector) where {T <: Real}
    # Unpack
    @unpack GQ, dQ, HQ, d2Q, nobs, idxs, Q, Rinv = ls
    # Evaluate gradient and hessian
    evaluate!(GQ, x, dQ)
    evaluate!(HQ, x, d2Q)
    # Whitened gradient and Hessian
    g̃, H̃ = whitenedmodel(dQ, d2Q, Rinv, nobs)
    # Initial trust region radius: unbounded if the Hessian is positive definite,
    # one Gauss-Newton sigma otherwise
    E = eigen(Symmetric(H̃))
    if !isfinite(ls.Δ) && !(E.values[1] > 0)
        ls.Δ = one(T)
    end
    # Trust region step
    p̃ = trsubproblem(E, g̃, ls.Δ)
    Δx = Rinv * p̃
    any(isnan, Δx) && return empty(x), false
    # Predicted and actual reductions of the target function
    pred = -(dot(dQ, Δx) + dot(Δx, d2Q, Δx) / 2)
    y = collect(x)
    y[idxs] .+= Δx
    actual = Q(x) - Q(y)
    # Converged: null step
    if iszero(norm(p̃))
        ls.rejected = false
        return Δx, true
    end
    ρ = pred > 0 ? actual / pred : -one(T)
    # Update trust region radius
    np̃ = norm(p̃)
    if ρ < 1 / 4
        ls.Δ = np̃ / 4
    elseif ρ > 3 / 4 && isfinite(ls.Δ) && np̃ ≥ 0.99 * ls.Δ
        ls.Δ = 2 * ls.Δ
    end
    # Accept or reject the step; rejected steps always shrink the trust region
    ls.rejected = !(ρ > 1E-4 && Q(y) > 0)
    if ls.rejected
        ls.Δ = min(ls.Δ, np̃ / 4)
        Δx .= zero(T)
    end
    return Δx, true
end

# Gauss-Newton normal matrix (at the initial guess)
normalmatrix(ls::Newton, x::AbstractVector) = ls.R' * ls.R

function update!(
        ls::Newton{T}, res::AbstractResidualSet{T, TaylorN{T}},
        x0::AbstractVector{T}, idxs::AbstractVector{Int};
        penalty::Union{Nothing, TaylorN{T}} = nothing
    ) where {T <: Real}
    # Number of observations and degrees of freedom
    ls.nobs, ls.npar = notoutobs(res), length(idxs)
    ls.idxs = collect(idxs)
    # Mean square residual
    ls.Q = nms(res)
    if !isnothing(penalty)
        ls.Q += penalty
    end
    # Normalized residuals and penalty term
    ls.V = normalized_residuals(res)
    ls.P = isnothing(penalty) ? zero(ls.Q) : penalty
    # Gradient and Hessian
    TS.zero!.(ls.GQ)
    TS.zero!.(ls.HQ)
    for j in eachindex(idxs)
        ls.GQ[j] = TaylorSeries.differentiate(ls.Q, idxs[j])
        for i in eachindex(idxs)
            ls.HQ[i, j] = TS.differentiate(ls.GQ[j], idxs[i])
        end
    end
    # Evaluate gradient and hessian
    evaluate!(ls.GQ, x0, ls.dQ)
    evaluate!(ls.HQ, x0, ls.d2Q)
    # Square-root factor of the Gauss-Newton normal matrix
    ls.R = gnfactor(ls.V, x0, idxs)
    ls.Rinv = inv(ls.R)
    # Reset the trust region
    ls.Δ = T(Inf)
    ls.rejected = false

    return nothing
end

"""
    DifferentialCorrections(res, x0 [, idxs]; kwargs...)

Differential corrections method for minimizing the normalized mean
square of a set of O-C residuals `res`, starting from initial guess
`x0`. If `idxs` (default: `eachindex(x0)`) is given, perform the
minimization over a subset of the parameters.

See also [`leastsquares`](@ref).

# Keyword arguments

- `penalty::Union{Nothing, TaylorN{<:Real}}`: penalty term for target
    function (default: `nothing`).

!!! reference
    See sections 5.2 and 5.3 of:
    - https://doi.org/10.1017/CBO9781139175371
"""
mutable struct DifferentialCorrections{T} <: AbstractLeastSquaresMethod{T}
    nobs::Int
    npar::Int
    Q::TaylorN{T}
    D::Vector{TaylorN{T}}
    C::Matrix{TaylorN{T}}
    Dx::Vector{T}
    Cx::Matrix{T}
    V::Vector{TaylorN{T}}
    P::TaylorN{T}
end

getid(::DifferentialCorrections) = "Differential Corrections"
targetfunction(x::DifferentialCorrections) = x.Q

function DifferentialCorrections(
        res::AbstractResidualSet{T, TaylorN{T}},
        x0::AbstractVector{T},
        idxs::AbstractVector{Int} = eachindex(x0);
        penalty::Union{Nothing, TaylorN{T}} = nothing
    ) where {T <: Real}
    # Number of observations and degrees of freedom
    nobs, npar = notoutobs(res), length(idxs)
    # Mean square residual and its gradient
    Q = nms(res)
    if !isnothing(penalty)
        Q += penalty
    end
    # D matrix, normal matrix C and normalized residuals V
    D, C, V, _ = DCVB(res, idxs)
    # Deprecated term
    # C -> C + ξTH(res, V, B, idxs)
    # Evaluate D and C matrices
    Dx = evaluate(D, x0)
    Cx = evaluate(C, x0)
    # Penalty term
    P = isnothing(penalty) ? zero(Q) : penalty

    return DifferentialCorrections{T}(nobs, npar, Q, D, C, Dx, Cx, V, P)
end

function lsstep(ls::DifferentialCorrections, x::AbstractVector)
    # Unpack
    @unpack D, Dx, C, Cx, npar = ls
    # Evaluate D and C matrices
    evaluate!(D, x, Dx)
    evaluate!(C, x, Cx)
    # Invert C matrix
    luCx = lu!(Cx; check = false)
    !issuccess(luCx) && return empty(x), false
    invCx = inv!(luCx)
    # Differential corrections update rule
    Δx = -invCx * Dx
    # Squared Mahalanobis distance
    M = dot(Δx, Cx, Δx) / npar
    return Δx, M > 0
end

function normalmatrix(ls::DifferentialCorrections, x::AbstractVector)
    @unpack C, Cx = ls
    evaluate!(C, x, Cx)
    return Cx
end

function update!(
        ls::DifferentialCorrections{T}, res::AbstractResidualSet{T, TaylorN{T}},
        x0::AbstractVector{T}, idxs::AbstractVector{Int};
        penalty::Union{Nothing, TaylorN{T}} = nothing
    ) where {T <: Real}
    # Number of observations and degrees of freedom
    ls.nobs, ls.npar = notoutobs(res), length(idxs)
    # Mean square residual and its gradient
    ls.Q = nms(res)
    if !isnothing(penalty)
        ls.Q += penalty
    end
    # D matrix, normal matrix C and normalized residuals V
    ls.D, ls.C, ls.V, _ = DCVB(res, idxs)
    # Penalty term
    ls.P = isnothing(penalty) ? zero(ls.Q) : penalty
    # Deprecated term
    # C -> C + ξTH(res, V, B, idxs)
    # Evaluate D and C matrices
    evaluate!(ls.D, x0, ls.Dx)
    evaluate!(ls.C, x0, ls.Cx)

    return nothing
end

# D matrix and normal matrix C
# See sections 5.2 and 5.3 of https://doi.org/10.1017/CBO9781139175371
function DCVB(res::AbstractResidualSet{T, TaylorN{T}},
              idxs::AbstractVector{Int}) where {T <: Real}
    # Number of observations and degrees of freedom
    nobs, npar = notoutobs(res), length(idxs)
    # Vector of normalized residuals
    V = normalized_residuals(res)
    # Allocate memory
    D = Vector{TaylorN{T}}(undef, npar)
    B = Matrix{TaylorN{T}}(undef, nobs, npar)
    C = Matrix{TaylorN{T}}(undef, npar, npar)
    BT = Matrix{TaylorN{T}}(undef, npar, nobs)
    # Transpose of the normalized design matrix B
    for j in eachindex(V)
        # Gradient of the j-th normalized residual with respect to
        # to the initial conditions x_0[idxs]
        for i in eachindex(idxs)
            BT[i, j] = TS.differentiate(V[j], idxs[i])
        end
    end
    # D matrix: transpose(B) * W * ξ
    mul!(D, BT, V)
    # Normal matrix C
    transpose!(B, BT)
    mul!(C, BT, B)

    return D, C, V, B
end

# Deprecated term in differential corrections
# This function is not used, but it is included here for completeness
# See sections 5.2 and 5.3 of https://doi.org/10.1017/CBO9781139175371
function ξTH(res::AbstractResidualSet{T, TaylorN{T}}, V::AbstractVector{TaylorN{T}},
             B::AbstractMatrix{TaylorN{T}}, idxs::AbstractVector{Int}) where {T <: Real}
    # Number of observations and degrees of freedom
    nobs, npar = notoutobs(res), length(idxs)
    # Allocate memory
    ξTHv = Array{T}(undef, npar, npar)
    H = Array{TaylorN{T}}(undef, nobs, npar, npar)
    # H matrix
    for i in axes(B, 1)
        for j in axes(B, 2)
            # Gradient of the (i, j)-th element of B with respect to the initial
            # conditions x_0[idxs]
            for k in eachindex(idxs)
                H[i, j, k] = TS.differentiate(B[i, j], idxs[k])
            end
        end
    end
    # Deprecated term ξTH
    for j in 1:npar
        for i in 1:npar
            # transpose(ξ) * H matrix
            @views ξTHv[i, j] = dot(V, H[:, i, j])
        end
    end

    return ξTHv, H
end

"""
    LevenbergMarquardt(res, x0 [, idxs]; kwargs...)

Levenberg-Marquardt method for minimizing the normalized mean square
of a set of O-C residuals `res`, starting from initial guess `x0`. If
`idxs` (default: `eachindex(x0)`) is given, perform the minimization
over a subset of the parameters.

Each step solves `(H̃ + μ I) p̃ = -g̃`, where `g̃` and `H̃` are the gradient and full
Hessian of the target function (computed via jet transport) in the parameters
whitened by the Gauss-Newton normal matrix at `x0`, so the identity plays the role
of Marquardt's diagonal scaling. The damping is `μ = λ + 2 max(0, -λ_min(H̃))`, where
`λ` is the damping factor and `λ_min(H̃)` the smallest eigenvalue of `H̃`; hence, the
eigenvalues of the shifted Hessian are at least `λ + |λ_min(H̃)|`, i.e. negative curvature
directions are treated as positive ones with the same magnitude, and every step is a
descent direction even if the Hessian is indefinite. If the Hessian is positive
definite, this is the classical Levenberg-Marquardt step. The damping factor is
decreased (increased) tenfold after successful (rejected) steps.

See also [`leastsquares`](@ref).

# Keyword arguments

- `penalty::Union{Nothing, TaylorN{<:Real}}`: penalty term for target
    function (default: `nothing`).

!!! reference
    See section 15.5.2 of:
    - https://numerical.recipes
    See section 10.3 of:
    - https://doi.org/10.1007/978-0-387-40065-5
"""
mutable struct LevenbergMarquardt{T} <: AbstractLeastSquaresMethod{T}
    nobs::Int
    npar::Int
    idxs::Vector{Int}
    λ::T
    Q::TaylorN{T}
    GQ::Vector{TaylorN{T}}
    HQ::Matrix{TaylorN{T}}
    dQ::Vector{T}
    d2Q::Matrix{T}
    V::Vector{TaylorN{T}}
    P::TaylorN{T}
    R::Matrix{T}
    Rinv::Matrix{T}
    rejected::Bool
end

getid(::LevenbergMarquardt) = "Levenberg-Marquardt"
targetfunction(x::LevenbergMarquardt) = x.Q
isrejected(ls::LevenbergMarquardt, Δx) = ls.rejected

function LevenbergMarquardt(
        res::AbstractResidualSet{T, TaylorN{T}},
        x0::AbstractVector{T},
        idxs::AbstractVector{Int} = eachindex(x0);
        penalty::Union{Nothing, TaylorN{T}} = nothing
    ) where {T <: Real}
    # Number of observations and degrees of freedom
    nobs, npar = notoutobs(res), length(idxs)
    # Damping factor
    λ = T(0.001)
    # Mean square residual
    Q = nms(res)
    if !isnothing(penalty)
        Q += penalty
    end
    # Gradient and Hessian
    GQ = Vector{TaylorN{T}}(undef, npar)
    HQ = Matrix{TaylorN{T}}(undef, npar, npar)
    for j in eachindex(idxs)
        GQ[j] = TaylorSeries.differentiate(Q, idxs[j])
        for i in eachindex(idxs)
            HQ[i, j] = TS.differentiate(GQ[j], idxs[i])
        end
    end
    # Evaluate gradient and hessian
    dQ = evaluate(GQ, x0)
    d2Q = evaluate(HQ, x0)
    # Normalized residuals and penalty term
    V = normalized_residuals(res)
    P = isnothing(penalty) ? zero(Q) : penalty
    # Square-root factor of the Gauss-Newton normal matrix
    R = gnfactor(V, x0, idxs)
    Rinv = inv(R)

    return LevenbergMarquardt{T}(nobs, npar, collect(idxs), λ, Q, GQ, HQ, dQ, d2Q, V, P,
                                 R, Rinv, false)
end

function lsstep(ls::LevenbergMarquardt{T}, x::AbstractVector) where {T <: Real}
    # Unpack
    @unpack GQ, dQ, HQ, d2Q, λ, idxs, Q, nobs, Rinv = ls
    # Evaluate gradient and hessian
    evaluate!(GQ, x, dQ)
    evaluate!(HQ, x, d2Q)
    # Whitened gradient and Hessian
    g̃, H̃ = whitenedmodel(dQ, d2Q, Rinv, nobs)
    # Damping: λ plus twice the magnitude of the most negative eigenvalue, so the
    # shifted Hessian is positive definite
    E = eigen(Symmetric(H̃))
    μ = λ + 2 * max(zero(T), -E.values[1])
    # Levenberg-Marquardt step
    p̃ = -(E.vectors * ((E.vectors' * g̃) ./ (E.values .+ μ)))
    Δx = Rinv * p̃
    any(isnan, Δx) && return empty(x), false
    y = collect(x)
    y[idxs] .+= Δx
    # Update λ
    if 0 < Q(y) < Q(x)
        ls.λ /= 10
        ls.rejected = false
    elseif iszero(norm(p̃))
        ls.rejected = false
    else
        ls.λ *= 10
        ls.rejected = true
        Δx .= zero(T)
    end
    return Δx, true
end

# Gauss-Newton normal matrix (at the initial guess)
normalmatrix(ls::LevenbergMarquardt, x::AbstractVector) = ls.R' * ls.R

function update!(
        ls::LevenbergMarquardt{T}, res::AbstractResidualSet{T, TaylorN{T}},
        x0::AbstractVector{T}, idxs::AbstractVector{Int};
        penalty::Union{Nothing, TaylorN{T}} = nothing
    ) where {T <: Real}
    # Number of observations and degrees of freedom
    ls.nobs, ls.npar = notoutobs(res), length(idxs)
    ls.idxs = collect(idxs)
    # Damping factor
    ls.λ = T(0.001)
    # Mean square residual
    ls.Q = nms(res)
    if !isnothing(penalty)
        ls.Q += penalty
    end
    # Normalized residuals and penalty term
    ls.V = normalized_residuals(res)
    ls.P = isnothing(penalty) ? zero(ls.Q) : penalty
    # Gradient and Hessian
    TS.zero!.(ls.GQ)
    TS.zero!.(ls.HQ)
    for j in eachindex(idxs)
        ls.GQ[j] = TaylorSeries.differentiate(ls.Q, idxs[j])
        for i in eachindex(idxs)
            ls.HQ[i, j] = TS.differentiate(ls.GQ[j], idxs[i])
        end
    end
    # Evaluate gradient and hessian
    evaluate!(ls.GQ, x0, ls.dQ)
    evaluate!(ls.HQ, x0, ls.d2Q)
    # Square-root factor of the Gauss-Newton normal matrix
    ls.R = gnfactor(ls.V, x0, idxs)
    ls.Rinv = inv(ls.R)
    ls.rejected = false

    return nothing
end

# Default methods for tryls
function _lsmethods(
        res::AbstractResidualSet{T, TaylorN{T}},
        x0::AbstractVector{T},
        idxs::AbstractVector{Int} = eachindex(x0);
        penalty::Union{Nothing, TaylorN{T}} = nothing
    ) where {T <: Real}
    return (
        Newton(res, x0, idxs; penalty),
        DifferentialCorrections(res, x0, idxs; penalty),
        LevenbergMarquardt(res, x0, idxs; penalty)
    )
end

# Base case: we ran out of methods
_tryls(fit, res, x0, cache, methods::Tuple{}; kwargs...) = fit

# Recursive step
function _tryls(fit, res, x0, cache, methods::Tuple; penalty, kwargs...)
    method = first(methods)
    update!(method, res, x0, cache.idxs; penalty)
    newfit = leastsquares!(method, cache; kwargs...)
    if issuccess(newfit) && 0 < targetfunction(method, newfit) < targetfunction(method, fit)
        fit = newfit
    end
    return _tryls(fit, res, x0, cache, Base.tail(methods); penalty, kwargs...)
end

# Main entry point
# Note: the covariance matrix is computed only once, for the best fit
function tryls(res::AbstractResidualSet, x0::AbstractVector,
               cache::LeastSquaresCache, methods::Tuple; covtype::Symbol = :auto,
               covrtol::Real = 1E-12, kwargs...)
    T = eltype(x0)
    fit = zero(LeastSquaresFit{T})
    fit = _tryls(fit, res, x0, cache, methods; covariance = false, kwargs...)
    !issuccess(fit) && return fit
    # Covariance matrix of the best fit
    for method in methods
        typeof(method) == fit.routine || continue
        Γ, kind, curvature = lscovariance(method, fit.x, cache.idxs; covtype,
                                          rtol = covrtol)
        kind == :singular && return LeastSquaresFit(T, fit.routine)
        return LeastSquaresFit(true, fit.x, Γ, fit.routine, kind, curvature)
    end
    return LeastSquaresFit(T, fit.routine)
end

"""
    tryls(res, x0 [, idxs]; kwargs...)

Try the least squares minimization of the normalized mean square of a
set of O-C residuals `res`, starting from initial guess `x0`. If `idxs`
(default: `eachindex(x0)`) is given, perform the minimization over a
subset of the parameters.

See also [`LeastSquaresCache`](@ref), [`AbstractLeastSquaresMethod`](@ref),
[`_lsmethods`](@ref) and [`leastsquares!`](@ref).

# Keyword arguments

- `penalty::Union{Nothing, TaylorN{<:Real}}`: penalty term for target
    function (default: `nothing`).
- `maxiter::Int`: maximum number of iterations (default: `25`).
- `Qtol::Real`: target function absolute tolerance (default: `1E-3`).
- `Mtol::Real`: Mahalanobis distance tolerance (default: `1E-3`).
- `covtype::Symbol`: type of covariance matrix (default: `:auto`).
- `covrtol::Real`: relative tolerance for the covariance matrix (default: `1E-12`).

See also [`lscovariance`](@ref).
"""
function tryls(
        res::AbstractResidualSet{T, TaylorN{T}},
        x0::AbstractVector{T},
        idxs::AbstractVector{Int} = eachindex(x0);
        penalty::Union{Nothing, TaylorN{T}} = nothing,
        maxiter::Int = 25, Qtol::T = 1E-3, Mtol::T = 1E-3,
        covtype::Symbol = :auto, covrtol::Real = 1E-12
    ) where {T <: Real}
    cache = LeastSquaresCache(x0, idxs, maxiter)
    methods = _lsmethods(res, x0, idxs; penalty)
    return tryls(res, x0, cache, methods; penalty, Qtol, Mtol, covtype, covrtol)
end