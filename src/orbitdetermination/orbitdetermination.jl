include("curvature.jl")
include("magnitude.jl")
include("odproblem.jl")
include("propres.jl")
include("osculating/abstractosculatingelements.jl")
include("osculating/keplerian.jl")
include("osculating/equinoctial.jl")
include("osculating/attributable.jl")
include("osculating/yarkovsky.jl")
include("admissible/admissibleregion.jl")
include("admissible/boundary.jl")
include("admissible/projection.jl")
include("leastsquares/methods.jl")
include("leastsquares/outlierrejection.jl")
include("leastsquares/fit.jl")
include("abstractorbit/marsdenmodel.jl")
include("abstractorbit/abstractorbit.jl")
include("abstractorbit/preliminaryorbit.jl")
include("abstractorbit/leastsquaresorbit.jl")
include("preliminary/mmov.jl")
include("preliminary/gauss.jl")
include("preliminary/bernsteinkhushalani.jl")
include("jtls.jl")
include("shortarc/solution.jl")
include("shortarc/classification.jl")
include("shortarc/geometry.jl")
include("shortarc/posterior.jl")
include("shortarc/population.jl")
include("shortarc/metropolis.jl")
include("shortarc/fit.jl")
include("shortarc/prediction.jl")
include("shortarc/selection.jl")
include("shortarc/contours.jl")
include("shortarc/mov.jl")
include("shortarc/systematicranging.jl")
include("shortarc/statisticalranging.jl")
include("shortarc/mcmcranging.jl")
include("shortarc/attributablemcmc.jl")
include("shortarc/profileranging.jl")
include("shortarc/ranging.jl")
include("shortarc/automatic.jl")

# Default naive initial conditions for iod
function iodinitcond(A::AdmissibleRegion{T}) where {T}
    iszero(A) && return Tuple{T, T, Symbol}[]
    v_ρ = sum(A.v_ρ_domain) / 2
    return [
        (A.ρ_domain[1], v_ρ, :log),
        (10^(sum(log10, A.ρ_domain) / 2), v_ρ, :log),
        (sum(A.ρ_domain) / 2, v_ρ, :log),
        (A.ρ_domain[2], v_ρ, :log),
    ]
end

"""
    eccentricitypenalty(::Number)

Penalty term corresponding to the natural logarithm of the
Rayleigh distribution of the eccentricities of all asteroids
recognized by the MPC by September 2, 2026.
"""
eccentricitypenalty(e::Number) = e^2 / (2ECCENTRICITY_RAYLEIGH_SIGMA^2) - log(e)

#=
"""
    issinglearc(::AbstractOpticalVector, arc::Day)

Check whether a (sorted) vector of optical astrometry is a single observational
arc, i.e. no two consecutive observations are more than `arc` days apart.
"""
issinglearc(x::AbstractOpticalVector, arc::Day = Day(30)) = all(diff(date.(x)) .< arc)
=#

"""An initial orbit determination method, used by [`initialorbitdetermination`](@ref)."""
abstract type AbstractIODMethod end

"""Initial orbit determination by [`gaussiod`](@ref)."""
struct Gauss <: AbstractIODMethod end

"""Initial orbit determination by [`bkmethod`](@ref) for distant objects."""
struct BernsteinKhushalani <: AbstractIODMethod end

"""Initial orbit determination by [`tsaiod`](@ref)."""
struct TooShortArc <: AbstractIODMethod end

initialorbitdetermination(od::OpticalODProblem, params::Parameters, ::Gauss;
                          initcond = iodinitcond) = gaussiod(od, params)

initialorbitdetermination(od::OpticalODProblem, params::Parameters, ::TooShortArc;
                          initcond = iodinitcond) = tsaiod(od, params; initcond)

function initialorbitdetermination(od::OpticalODProblem, params::Parameters,
                                   ::BernsteinKhushalani; initcond = iodinitcond)
    dof(od) == 6 || return nothing
    seed = bklinear(od, params)
    # The reflex motion alone does not distinguish a distant object from a
    # nearby object at its stationary point. Require measured parallax.
    γmax = 1 / 10  # Inverse distance at 10 au
    (isnothing(seed) || seed.slope || seed.abg[3] > γmax) && return nothing
    orbit = bkmethod(od, params, seed)
    (isnothing(orbit) || orbit.regime == :slope || orbit.abg[3] > γmax) && return nothing
    critical_value(orbit) < params.significance || return nothing
    params.verbose && println("* Bernstein-Khushalani fit (", orbit.regime, "):\n\n", summary(orbit))
    return orbit
end

"""
    initialorbitdetermination(od, params; methods, initcond)

Try each initial orbit determination method in order. Stop at the first
satisfactory fit. Return a [`LeastSquaresOrbit`](@ref) for Gauss and the too
short arc method, or a [`BKOrbit`](@ref) for Bernstein and Khushalani. If no
method returns an orbit, return a zero least squares orbit.

# Keyword arguments

- `methods`: tuple of initial orbit determination methods (default:
    `(Gauss(), BernsteinKhushalani(), TooShortArc())`). The Bernstein-Khushalani
    fallback requires a measured distance of at least 10 au. To fit an arc
    with only a measurement of the apparent motion, use [`bkmethod`](@ref).
- `initcond`: initial conditions function for [`tsaiod`](@ref). It takes an
    `AdmissibleRegion` and returns a vector of tuples `(ρ, v_ρ, scale)`
    (default: `iodinitcond`).

!!! warning
    This function may change the (global) `TaylorSeries` variables.

!!! reference
    See:
    - https://doi.org/10.1007/s10569-025-10246-2
    - https://doi.org/10.1086/316868
"""
function initialorbitdetermination(od::OpticalODProblem{D, T, O}, params::Parameters{T};
                                   methods::Tuple{Vararg{AbstractIODMethod}} =
                                       (Gauss(), BernsteinKhushalani(), TooShortArc()),
                                   initcond::I = iodinitcond) where {D, I, T <: Real,
                                   O <: AbstractOpticalVector{T}}
    orbit = zerolsorbit(od)
    isempty(od.optical) && return orbit
    all(i -> outliers(od)[i] || hascoord(observatory(od.optical[i])), opticalindices(od)) ||
        return orbit
    for method in methods
        candidate = initialorbitdetermination(od, params, method; initcond)
        isnothing(candidate) && continue
        orbit = updateorbit(orbit, candidate, od.optical)
        critical_value(orbit) < params.significance && break
    end
    return orbit
end

"""
    orbitdetermination(od, orbit, params)

Given an orbit determination problem `od`, refine an a-priori `orbit`
via the Jet Transport Least Squares method. For a list of parameters,
see [`Parameters`](@ref).

For a [`BKOrbit`](@ref), first check which velocities are determined by
the current optical observations. Return a constrained `BKOrbit` if needed.
Otherwise refine the six-parameter solution by Jet Transport Least Squares.

!!! warning
    This function may change the (global) `TaylorSeries` variables.

!!! reference
    See:
    - https://doi.org/10.1007/s10569-025-10246-2
"""
function orbitdetermination(od::OpticalODProblem{D, T, O}, orbit::BKOrbit,
                            params::Parameters{T}) where {D, T <: Real,
                            O <: AbstractOpticalVector{T}}
    count(!, outliers(od)) >= 2 || return zerolsorbit(od)
    # Reuse the fitted coordinates only if the first observation still
    # defines the same frame. A recovery may determine the radial velocity.
    i = findfirst(!, outliers(od))
    j = findfirst(!isoutlier, orbit.ores)
    seed = od.optical[i] == orbit.optical[j] ? orbit : bklinear(od, params)
    fitted = bkmethod(od, params, seed)
    isnothing(fitted) && return zerolsorbit(od)
    fitted.regime == :full || return fitted

    p = bkparams(od, params, fitted.abg[3])
    isnothing(p) && return zerolsorbit(od)
    return jtls(od, fitted, p, true)
end

function orbitdetermination(od::OpticalODProblem{D, T, O}, orbit::AbstractOrbit,
                            params::Parameters{T}) where {D, T <: Real,
                            O <: AbstractOpticalVector{T}}
    # Unpack parameters
    @unpack significance, verbose = params
    @unpack tracklets, optical = od
    # Set jet transport variables
    set_od_order(params)
    # Jet Transport Least Squares
    orbit1 = jtls(od, orbit, params, true)
    # Termination condition
    if (nobs(orbit1) == nobs(od) && critical_value(orbit1) < significance)
        N2 = length(orbit1.Qs)
        verbose && println(
            "* Jet Transport Least Squares converged in $N2 iterations to: \n\n",
            summary(orbit1)
        )
        return orbit1
    end
    # Number of degrees of freedom
    Ndof = dof(Val(od.dynamics))
    Ndof > 6 && return orbit1
    # Refine via minimization over the MOV
    j = closest_tracklet(epoch(orbit), tracklets, optical)
    for scale in (:log, :linear)
        porbit = mmov(od, orbit, j, params; scale)
        iszero(porbit) && continue
        # Jet Transport Least Squares
        orbit2 = jtls(od, porbit, params, true)
        # Update orbit
        orbit1 = updateorbit(orbit1, orbit2, optical)
        # Termination condition
        if (nobs(orbit1) == nobs(od) && critical_value(orbit1) < significance)
            N1, N2 = length(porbit.Qs), length(orbit1.Qs)
            verbose && println(
                "* Refinement of LeastSquaresOrbit via MMOV converged in \
                $N1 iterations to:\n\n",
                summary(porbit), "\n",
                "* Jet Transport Least Squares converged in $N2 iterations to: \n\n",
                summary(orbit1)
            )
            return orbit1
        end
    end
    # Unsuccessful orbit determination
    verbose && @warn("Orbit determination did not converge within \
        the given parameters or could not fit all the astrometry")

    return orbit1
end

function orbitdetermination(od::MixedODProblem{D, T, O, R}, orbit::AbstractOrbit,
                            params::Parameters{T}) where {D, T <: Real,
                            O <: AbstractOpticalVector{T}, R <: AbstractRadarVector{T}}
    # Unpack parameters
    @unpack significance, verbose = params
    @unpack tracklets, optical = od
    # Set jet transport variables
    set_od_order(params)
    # Jet Transport Least Squares
    orbit1 = jtls(od, orbit, params)
    # Termination condition
    if (nobs(orbit1) == nobs(od) && critical_value(orbit1) < significance)
        N2 = length(orbit1.Qs)
        verbose && println(
            "* Jet Transport Least Squares converged in $N2 iterations to: \n\n",
            summary(orbit1)
        )
        return orbit1
    end
    # Unsuccessful orbit determination
    verbose && @warn("Orbit determination did not converge within \
        the given parameters or could not fit all the astrometry")

    return orbit1
end
