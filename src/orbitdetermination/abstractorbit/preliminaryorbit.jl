"""
    AbstractPreliminaryOrbit{D, T, U} <: AbstractOrbit{D, T, U}

Supertype for the preliminary orbits interface.

Every preliminary orbit has:
- a dynamical function of type `D`,
- a vector of variables of type `Vector{Int}`,
- a nongravitational model of type [`MarsdenModel{T}`](@ref),
- a vector of optical astrometry of type `O <: AbstractOpticalVector{T}`,
- a vector of optical tracklets of type `TrackletVector{T}`,
- a backward and a forward integration, both of type `DensePropagation2{T, U}`,
- a vector of optical residuals of type `Vector{OpticalResidual{T, U}}`,
- a covariance matrix of type `Matrix{T}`,
"""
abstract type AbstractPreliminaryOrbit{D, T, U} <: AbstractOrbit{D, T, U} end

# AbstractOrbit interface
hasradar(x::AbstractPreliminaryOrbit) = false

covariance(x::AbstractPreliminaryOrbit) = x.covariance

variances(x::AbstractPreliminaryOrbit) = diag(covariance(x))

init_optical_residuals(::Type{U}, od::ODProblem,
    ::AbstractPreliminaryOrbit) where {U <: Number} = init_optical_residuals(U, od)

init_radar_residuals(::Type{U}, od::ODProblem,
    ::AbstractPreliminaryOrbit) where {U <: Number} = init_radar_residuals(U, od)

"""
    GaussOrbit{D, T, U,
               O <: AbstractOpticalVector{T}
               } <: AbstractPreliminaryOrbit{D, T, U}

A preliminary orbit computed by Gauss method.

# Fields

- `dynamics::D`: dynamical model.
- `variables::Vector{Int}`: vector of variables.
- `marsden::MarsdenModel{T}`: nongravitational model.
- `optical::O`: vector of optical astrometry.
- `tracklets::TrackletVector{T}`: vector of optical tracklets.
- `bwd/fwd::DensePropagation2{T, U}`: backward (forward) integration.
- `ores::Vector{OpticalResidual{T, U}}`: vector of optical residuals.
- `covariance::Matrix{T}`: covariance matrix.
- `τ_1/τ_3::T`: time between first (third) and second observations.
- `ρ_vec::Matrix{U}`: topocentric line-of-sight unit vectors.
- `R_vec::Matrix{T}`: observer's heliocentric positions.
- `D_0::U`: D scalar.
- `D_mat::Matrix{U}`: D matrix.
- `a/b/c::U`: lagrange polynomial coefficients.
- `r_2::U`: lagrange polynomial root.
- `r_vec::Matrix{U}`: heliocentric state vectors of the object.
- `ρ::Vector{U}`: topocentric slant ranges.
"""
@auto_hash_equals struct GaussOrbit{D, T, U,
                                    O <: AbstractOpticalVector{T}
                                    } <: AbstractPreliminaryOrbit{D, T, U}
    dynamics::D
    variables::Vector{Int}
    marsden::MarsdenModel{T}
    optical::O
    tracklets::TrackletVector{T}
    bwd::DensePropagation2{T, U}
    fwd::DensePropagation2{T, U}
    ores::Vector{OpticalResidual{T, U}}
    covariance::Matrix{T}
    τ_1::T
    τ_3::T
    ρ_vec::Matrix{U}
    R_vec::Matrix{T}
    D_0::U
    D_mat::Matrix{U}
    a::U
    b::U
    c::U
    r_2::U
    r_vec::Matrix{U}
    ρ::Vector{U}
    # Inner constructor
    function GaussOrbit{D, T, U, O}(
            dynamics::D, variables::Vector{Int}, marsden::MarsdenModel{T}, optical::O,
            tracklets::TrackletVector{T}, bwd::DensePropagation2{T, U},
            fwd::DensePropagation2{T, U}, ores::Vector{OpticalResidual{T, U}},
            covariance::Matrix{T}, τ_1::T, τ_3::T, ρ_vec::Matrix{U}, R_vec::Matrix{T},
            D_0::U, D_mat::Matrix{U}, a::U, b::U, c::U, r_2::U, r_vec::Matrix{U},
            ρ::Vector{U}
        ) where {D, T <: Real, U <: Number, O <: AbstractOpticalVector{T}}
        @assert firsttime(bwd) == firsttime(fwd) "Backward and forward integration initial \
            times must match"
        @assert length(optical) == length(ores) "Number of observations must \
            match number of residuals"
        _bwd_ = TaylorSolution(bwd.t, collect(bwd.p))
        _fwd_ = TaylorSolution(fwd.t, collect(fwd.p))
        return new{D, T, U, O}(dynamics, variables, marsden, optical, tracklets, _bwd_,
            _fwd_, ores, covariance, τ_1, τ_3, ρ_vec, R_vec, D_0, D_mat, a, b, c,
            r_2, r_vec, ρ)
    end
end

# Outer constructor
function GaussOrbit(
    dynamics::D, variables::Vector{Int}, marsden::MarsdenModel{T}, optical::O,
    tracklets::TrackletVector{T}, bwd::DensePropagation2{T, U},
    fwd::DensePropagation2{T, U}, ores::Vector{OpticalResidual{T, U}},
    covariance::Matrix{T}, τ_1::T, τ_3::T, ρ_vec::Matrix{U}, R_vec::Matrix{T},
    D_0::U, D_mat::Matrix{U}, a::U, b::U, c::U, r_2::U, r_vec::Matrix{U},
    ρ::Vector{U}
) where {D, T <: Real, U <: Number, O <: AbstractOpticalVector{T}}
    return GaussOrbit{D, T, U, O}(dynamics, variables, marsden, optical, tracklets, bwd,
        fwd, ores, covariance, τ_1, τ_3, ρ_vec, R_vec, D_0, D_mat, a, b, c, r_2,
        r_vec, ρ)
end

# Print method for GaussOrbit
show(io::IO, x::GaussOrbit) = print(io, "Gauss preliminary orbit with ", nobs(x),
                                    " residuals")

# Definition of zero GaussOrbit
function zero(::Type{GaussOrbit{D, T, U, O}}) where {D, T, U, O}
    dynamics = D.instance
    variables = Vector{Int}(undef, 0)
    marsden = zero(MarsdenModel{T})
    optical = O()
    tracklets = TrackletVector{T}()
    bwd = zero(DensePropagation2{T, U})
    fwd = zero(DensePropagation2{T, U})
    ores = Vector{OpticalResidual{T, U}}(undef, 0)
    covariance = Matrix{T}(undef, 0, 0)
    τ_1, τ_3 = zero(T), zero(T)
    ρ_vec = Matrix{U}(undef, 0, 0)
    R_vec = Matrix{T}(undef, 0, 0)
    D_0 = zero(U)
    D_mat = Matrix{U}(undef, 0, 0)
    a, b, c = zero(U), zero(U), zero(U)
    r_2 = zero(U)
    r_vec = Matrix{U}(undef, 0, 0)
    ρ = Vector{U}(undef, 0)

    return GaussOrbit(dynamics, variables, marsden, optical, tracklets, bwd, fwd, ores,
        covariance, τ_1, τ_3, ρ_vec, R_vec, D_0, D_mat, a, b, c, r_2,
        r_vec, ρ)
end

# Gauss solutions are kept only if propagation returned residuals.
iszero(x::GaussOrbit) = isempty(x.ores)

# Check topocentric slant ranges are positive
isphysical(x::GaussOrbit) = iszero(x) ? false : all(x.ρ .> 0)

# Check heliocentric energy is negative
#=
function isclosed(x::GaussOrbit)
    iszero(x) && return false
    # Heliocentric state vector [au, au/day]
    r = x.r_vec[:, 2]
    # Heliocentric energy per unit mass
    kinetic = 0.5 * (r[4]^2 + r[5]^2 + r[6]^2)
    potential = k_gauss^2 / sqrt(r[1]^2 + r[2]^2 + r[3]^2)
    E  = kinetic - potential

    return E <= 0
end
=#

# Evaluate TaylorN's in deltas
function evaldeltas(orbit::GaussOrbit{D, T, TaylorN{T}, O},
                    δs::Vector{T} = zeros(T, get_numvars())) where {D, T, O}
    # Evaluate integrations
    new_bwd_p = evaluate.(orbit.bwd.p, Ref(δs))
    new_bwd = TaylorSolution(orbit.bwd.t, new_bwd_p)
    new_fwd_p = evaluate.(orbit.fwd.p, Ref(δs))
    new_fwd = TaylorSolution(orbit.fwd.t, new_fwd_p)
    # Evaluate residuals
    new_ores = orbit.ores(δs)
    # Evaluate Gauss method objects
    new_ρ_vec = orbit.ρ_vec(δs)
    new_D_0 = orbit.D_0(δs)
    new_D_mat = orbit.D_mat(δs)
    new_a, new_b, new_c = orbit.a(δs), orbit.b(δs), orbit.c(δs)
    new_r_2 = orbit.r_2(δs)
    new_r_vec = orbit.r_vec(δs)
    new_ρ = orbit.ρ(δs)

    return GaussOrbit(
        orbit.dynamics, orbit.variables, orbit.marsden, orbit.optical, orbit.tracklets,
        new_bwd, new_fwd, new_ores, orbit.covariance, orbit.τ_1, orbit.τ_3, new_ρ_vec,
        orbit.R_vec, new_D_0, new_D_mat, new_a, new_b, new_c, new_r_2, new_r_vec, new_ρ
    )
end

"""
    MMOVOrbit{D, T, U,
              O <: AbstractOpticalVector{T}
              } <: AbstractPreliminaryOrbit{D, T, U}

A preliminary orbit computed by the minimization over the MOV method.

# Fields

- `dynamics::D`: dynamical model.
- `variables::Vector{Int}`: vector of variables.
- `marsden::MarsdenModel{T}`: nongravitational model.
- `optical::O`: vector of optical astrometry.
- `tracklets::TrackletVector{T}`: vector of optical tracklets.
- `bwd/fwd::DensePropagation2{T, U}`: backward (forward) integration.
- `ores::Vector{OpticalResidual{T, U}}`: vector of optical residuals.
- `covariance::Matrix{T}`: covariance matrix.
- `aes::Matrix{T}`: history of attributable elements.
- `Qs::Vector{T}`: history of the target function.
"""
@auto_hash_equals struct MMOVOrbit{D, T, U,
                                   O <: AbstractOpticalVector{T}
                                   } <: AbstractPreliminaryOrbit{D, T, U}
    dynamics::D
    variables::Vector{Int}
    marsden::MarsdenModel{T}
    optical::O
    tracklets::TrackletVector{T}
    bwd::DensePropagation2{T, U}
    fwd::DensePropagation2{T, U}
    ores::Vector{OpticalResidual{T, U}}
    covariance::Matrix{T}
    aes::Matrix{T}
    Qs::Vector{T}
    # Inner constructor
    function MMOVOrbit{D, T, U, O}(
            dynamics::D, variables::Vector{Int}, marsden::MarsdenModel{T}, optical::O,
            tracklets::TrackletVector{T}, bwd::DensePropagation2{T, U},
            fwd::DensePropagation2{T, U}, ores::Vector{OpticalResidual{T, U}},
            covariance::Matrix{T}, aes::Matrix{T}, Qs::Vector{T}
        ) where {D, T <: Real, U <: Number, O <: AbstractOpticalVector{T}}
        @assert firsttime(bwd) == firsttime(fwd) "Backward and forward integration initial \
            times must match"
        @assert length(optical) == length(ores) "Number of observations must \
            match number of residuals"
        # @assert size(aes, 1) == 6
        # @assert size(aes, 2) == length(Qs)
        _bwd_ = TaylorSolution(bwd.t, collect(view(bwd.p, :, variables)))
        _fwd_ = TaylorSolution(fwd.t, collect(view(fwd.p, :, variables)))
        return new{D, T, U, O}(dynamics, variables, marsden, optical, tracklets, _bwd_,
                               _fwd_, ores, covariance, aes, Qs)
    end
end

# Outer constructor
function MMOVOrbit(
        dynamics::D, variables::Vector{Int}, marsden::MarsdenModel{T}, optical::O,
        tracklets::TrackletVector{T}, bwd::DensePropagation2{T, U},
        fwd::DensePropagation2{T, U}, ores::Vector{OpticalResidual{T, U}},
        covariance::Matrix{T}, aes::Matrix{T}, Qs::Vector{T}
    ) where {D, T <: Real, U <: Number, O <: AbstractOpticalVector{T}}
    return MMOVOrbit{D, T, U, O}(dynamics, variables, marsden, optical, tracklets, bwd,
                                 fwd, ores, covariance, aes, Qs)
end

# Print method for MMOVOrbit
show(io::IO, x::MMOVOrbit) = print(io, "Minimization over the MOV preliminary orbit ",
                                   "with ", nobs(x), " residuals")

# Definition of zero MMOVOrbit
function zero(::Type{MMOVOrbit{D, T, U, O}}) where {D, T, U, O}
    dynamics = D.instance
    variables = Vector{Int}(undef, 0)
    marsden = zero(MarsdenModel{T})
    optical = O()
    tracklets = TrackletVector{T}()
    bwd = zero(DensePropagation2{T, U})
    fwd = zero(DensePropagation2{T, U})
    ores = Vector{OpticalResidual{T, U}}(undef, 0)
    covariance = Matrix{T}(undef, 0, 0)
    aes = Matrix{T}(undef, 0, 0)
    Qs = Vector{T}(undef, 0)

    return MMOVOrbit(dynamics, variables, marsden, optical, tracklets, bwd, fwd,
                     ores, covariance, aes, Qs)
end

iszero(x::MMOVOrbit) = x == zero(typeof(x))

# Evaluate integrations and residuals in deltas
function evaldeltas(orbit::MMOVOrbit{D, T, TaylorN{T}, O},
                    δs::Vector{T} = zeros(T, get_numvars())) where {D, T, O}
    # Evaluate integrations
    new_bwd_p = evaluate.(orbit.bwd.p, Ref(δs))
    new_bwd = TaylorSolution(orbit.bwd.t, new_bwd_p)
    new_fwd_p = evaluate.(orbit.fwd.p, Ref(δs))
    new_fwd = TaylorSolution(orbit.fwd.t, new_fwd_p)
    # Evaluate residuals
    new_ores = orbit.ores(δs)

    return MMOVOrbit(
        orbit.dynamics, orbit.variables, orbit.marsden, orbit.optical, orbit.tracklets,
        new_bwd, new_fwd, new_ores, orbit.covariance, orbit.aes, orbit.Qs
    )
end
