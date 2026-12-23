"""
    LeastSquaresFit{T} <: AbstractLeastSquares{T}

A least squares fit.

# Fields

- `success::Bool`: whether the routine converged or not.
- `x::Vector{T}`: deltas that minimize the objective function.
- `Γ::Matrix{T}`: covariance matrix.
- `routine::Type{<:AbstractLeastSquaresMethod}`: minimization routine.
"""
@auto_hash_equals struct LeastSquaresFit{T} <: AbstractLeastSquares{T}
    success::Bool
    x::Vector{T}
    Γ::Matrix{T}
    routine::Type{<:AbstractLeastSquaresMethod}
end

# Outer constructor
LeastSquaresFit(::Type{T}, method::Type{<:AbstractLeastSquaresMethod}) where {T <: Real} =
    LeastSquaresFit(false, Vector{T}(undef, 0), Matrix{T}(undef, 0, 0), method)

# Definition of zero LeastSquaresFit{T}
zero(::Type{LeastSquaresFit{T}}) where {T <: Real} = LeastSquaresFit(false,
    Vector{T}(undef, 0), Matrix{T}(undef, 0, 0), AbstractLeastSquaresMethod)
iszero(x::LeastSquaresFit{T}) where {T} = x == zero(LeastSquaresFit{T})

issuccess(x::LeastSquaresFit) = x.success

# Inverting the normal matrix may introduce small differences between the
# two triangles. Use the symmetric part, which determines projected variances.
isposdefcov(Γ::Matrix{<:Real}) = all(isfinite, Γ) && isapprox(Γ, Γ') &&
    isposdef!(Symmetric(Γ ./ 2 .+ Γ' ./ 2))

# Print method for LeastSquaresFit
function show(io::IO, x::LeastSquaresFit)
    success_s = issuccess(x) ? "Succesful" : "Unsuccesful"
    routine_s = iszero(x) ? "fit" : string(x.routine)
    print(io, success_s, " ", routine_s)
end

targetfunction(x::AbstractLeastSquaresMethod{T}, fit::LeastSquaresFit{T}) where {T} =
    !issuccess(fit) ? T(Inf) : evaluate(targetfunction(x), fit.x)

# project(::AbstractVector{T}, Γ::AbstractMatrix{T}) where {T <: Real} =
#    fill(T(NaN), size(Γ))

function project(y::AbstractVector{TaylorN{T}}, Γ::AbstractMatrix) where {T <: Real}
    # The default Taylor variables may have changed since the fit.
    J = Matrix{TaylorN{T}}(undef, size(Γ, 1), length(y))
    for i in eachindex(y)
        J[:, i] = TS.gradient(y[i])
    end
    return (J') * Γ * J
end

function project(y::AbstractVector{TaylorN{T}}, x::AbstractVector{T},
                 Γ::AbstractMatrix{T}) where {T <: Real}
    J = Matrix{T}(undef, size(Γ, 1), length(y))
    for i in eachindex(y)
        J[:, i] = TS.gradient(y[i])(x)
    end
    return (J') * Γ * J
end

"""
    project(y, fit)

Project the covariance matrix of a least squares `fit` into a vector `y`.
"""
project(y::Vector{TaylorN{T}}, fit::LeastSquaresFit{T}) where {T <: Real} =
    project(y, fit.x, fit.Γ)

"""
    skyplanecovariance(prediction, x, Γ)
    skyplanecovariance(prediction, fit)

Project the covariance matrix `Γ` at `x` into east and north position
offsets [arcsec] and rates [arcsec/sec], in that order. The four Taylor
series in `prediction` are those returned by [`optical_astrometry`](@ref)
for a jet transport propagation in the same variables as `Γ`.
"""
function skyplanecovariance(prediction::NTuple{4, TaylorN{T}}, x::AbstractVector{T},
                            Γ::AbstractMatrix{T}) where {T <: Real}
    α, δ, vα, vδ = prediction
    s, c = sincos(arcsec2rad(δ(x)))
    # Project position offsets at the nominal declination. For the eastward
    # rate, the change in cos(δ) also contributes to the differential.
    east = c * vα - (arcsec2rad(vα(x)) * s) * δ
    return project([c * α, δ, east, vδ], x, Γ)
end

skyplanecovariance(prediction::NTuple{4, TaylorN{T}}, fit::LeastSquaresFit{T}) where {T} =
    skyplanecovariance(prediction, fit.x, fit.Γ)

# Target functions
chi2(res::AbstractResidualVector, fit::LeastSquaresFit) = chi2(res(fit.x))
chi2(res::Tuple{O, R}, fit::LeastSquaresFit) where {O, R} = chi2(res[1], fit) + chi2(res[2], fit)
nms(x::AbstractResidualSet, fit::LeastSquaresFit) = chi2(x, fit) / notoutobs(x)
nrms(x::AbstractResidualSet, fit::LeastSquaresFit) = sqrt(nms(x, fit))

# Chi-square critical value
function critical_value(res::AbstractVector{OpticalResidual{T, TaylorN{T}}},
                        fit::LeastSquaresFit{T}) where {T <: Real}
    # Evaluate residuals
    _res_ = res(fit.x)
    # Chi square distribution with N degrees of freedom
    N = 2 * notout(_res_)
    χ2 = N * nms(_res_)
    d = Chisq(N)
    # Evaluate cumulative probability at χ2
    return cdf(d, χ2)
end

# NMS threshold
function nms_threshold(N::Int, significance::Real)
    # Chi-square distribution
    dist = Chisq(N)
    # Find Q for which cdf(dist, Q) == significance
    return find_zeros(t -> cdf(dist, t) - significance, 0, 1e6)[1] / N
end
