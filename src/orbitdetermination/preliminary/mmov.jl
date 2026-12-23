zerommovorbit(od::ODProblem{D, T}) where {D, T} =
    zero(MMOVOrbit{D, T, T, Vector{opticaltype(od)}})

"""
    mmov(od, A, ρ, v_ρ, params; kwargs...)

Given an orbit determination problem `od`, find a preliminary orbit via
the Minimization over the MOV method, starting from point `[ρ, v_ρ]` on
the admissible region `A`. Return a zero `MMOVOrbit` if the region is empty.
For a list of parameters, see the `Minimization
over the MOV` section of [`Parameters`](@ref).

# Keyword arguments

- `i::Int`: if `params.mmovmode` is `false`, perform the minimization over the
    `i`-th tracklet in `od` (default: `1`).
- `scale::Symbol`: horizontal scale, either `:log` (default) or `:linear`.
- `η::Real`: learning rate (default: `25.0`).
- `μ::Real`: first moment (default: `0.75`).
- `ν::Real`: second moment (default: `0.9`).
- `ϵ::Real`: numerical stability constant (default: `1e-8`).

!!! reference
    See Section 4 of:
    - https://doi.org/10.1007/s10569-025-10246-2
"""
function mmov(
        od::OpticalODProblem{D, T, O}, A::AdmissibleRegion{T}, ρ::T, v_ρ::T,
        params::Parameters{T}; i::Int = 1, scale::Symbol = :log, η::T = 25.0,
        μ::T = 0.75, ν::T = 0.9, ϵ::T = 1e-8
    ) where {D, T <: Real, O <: AbstractOpticalVector{T}}
    iszero(A) && return zerommovorbit(od)
    # Unpack
    Qtol, Mtol = params.lsQtol, params.lsMtol
    @unpack eph_su, mmoviter, mmovorder, mmovmode, mmovQtol, lspenalty, mmovproject,
            significance = params
    @unpack dynamics = od
    Ndof = dof(od)
    variables = collect(1:6)
    # Initial time of integration [julian days TDB]
    _jd0_ = dtutc2jdtdb(A.date)
    # Pre-allocate memory
    aes = Matrix{T}(undef, 6, mmoviter+1)
    Qs = fill(T(Inf), mmoviter+1)
    # Initial attributable elements
    aes[:, 1] .= ra(A), dec(A), vra(A), vdec(A), ρ, v_ρ
    # Scaling factors
    scalings = Vector{T}(undef, 6)
    @. scalings[1:4] = abs(aes[1:4, 1]) / 1e6
    if scale == :linear
        scalings[5] = (A.ρ_domain[2] - A.ρ_domain[1]) / 1_000
    elseif scale == :log
        scalings[5] = log10(A.ρ_domain[2] / A.ρ_domain[1]) / 1_000
    end
    scalings[6] = (A.v_ρ_domain[2] - A.v_ρ_domain[1]) / 1_000
    # Jet transport variables and initial condition
    dae = [scalings[i] * TaylorN(i, order = mmovorder) for i in 1:6]
    AE = aes[:, 1] .+ dae
    # Subset of optical astrometry to be included in the calculation
    tracklets = mmovmode ? od.tracklets : od.tracklets[i:i]
    idxs = opticalindices(tracklets)
    optical = od.optical[idxs]
    orbits = [zero(MMOVOrbit{D, T, T, typeof(optical)}) for _ in 1:mmoviter]
    # Initialize buffer and set of residuals
    buffer = PropresBuffer(od, AE, _jd0_, idxs, params)
    res = init_optical_residuals(TaylorN{T}, od, idxs)
    # Origin
    x0, x1 = zeros(T, 6), zeros(T, 6)
    # Least squares cache and methods
    lscache = LeastSquaresCache(x0, 1:4, 5)
    lsmethods = _lsmethods(res, x0, 1:4)
    penalty = lspenalty > 0 ? zero(TaylorN{T}) : nothing
    # Gradient of objective function wrt (ρ, v_ρ)
    g_t = zeros(T, 2)
    # First and second momentum
    m, _m_ = zeros(T, 2), zeros(T, 2)
    n, _n_ = zeros(T, 2), zeros(T, 2)
    # Detect sawtooth efect (see https://arxiv.org/abs/2410.10056#)
    Qthreshold = nms_threshold(2*length(res), significance)
    Nsawtooth = 0
    # Gradient descent
    for t in 1:mmoviter
        # Current attributable elements (plain)
        ae = view(aes, :, t)
        # Attributable elements (JT)
        @. AE[1:4] = ae[1:4] + dae[1:4]
        if scale == :linear
            AE[5] = ae[5] + dae[5]
        elseif scale == :log
            AE[5] = 10^(log10(ae[5]) + dae[5])
        end
        AE[6] = ae[6] + dae[6]
        # Barycentric state vector
        q = initialcondition(attr2bary(A, AE), variables, Ndof, params)
        # Propagation and residuals
        # TO DO: `ρ::TaylorN` is too slow for `mmov` due to evaluations
        # within the dynamical model
        jd0 = _jd0_ - ae[5]/c_au_per_day
        bwd, fwd = propres!(res, od, q, jd0, params; buffer, idxs)
        isempty(res) && break
        # Least squares fit
        if lspenalty > 0
            _q0_ = equatorial2ecliptic(q - eph_su(jd0 - PE.J2000))
            e = eccentricity(_q0_..., μ_S, zero(T))
            penalty = (lspenalty / notout(res)) * eccentricitypenalty(e)
        end
        fit = tryls(res, x0, lscache, lsmethods; penalty, Qtol, Mtol)
        !issuccess(fit) && break
        x1 .= fit.x
        # Current Q
        Q = nms(res)
        Q(x1) < 0 && break
        Qs[t] = Q(x1)
        # Covariance matrix
        nobs = 2 * notout(res)
        C = (nobs/2) * TS.hessian(Q, x1)
        Γ = project(q, x1, inv(C))
        # Update orbit
        orbits[t] = evaldeltas(MMOVOrbit(
            dynamics, variables, MarsdenModel(params, variables), optical, tracklets,
            bwd, fwd, res, Γ, aes[:, 1:t], Qs[1:t]
        ), x1)
        # Convergence conditions
        if t > 1
            (Qs[t-1] < Qthreshold < Qs[t]) && (Nsawtooth += 1)
            Nsawtooth == 2 && break
            abs(Qs[t] - Qs[t-1]) / Qs[t] < mmovQtol && break
        end
        # Gradient of objective function wrt (ρ, v_ρ)
        g_t[1] = differentiate(Q, 5)(x1)
        g_t[2] = differentiate(Q, 6)(x1)
        # First momentum
        @. m = μ * m + (1 - μ) * g_t
        @. _m_ = m / (1 - μ^t)
        # Second momentum
        @. n = ν * n + (1 - ν) * g_t ^ 2
        @. _n_ = n / (1 - ν^t)
        # Step
        @. x1[5:6] = x1[5:6] - η * _m_ / (sqrt(_n_) + ϵ)
        # Update attributable elements
        aes[:, t+1] .= AE(x1)
        # Projection
        if mmovproject
            aes[5:6, t+1] .= boundary_projection(A, aes[5, t+1], aes[6, t+1])
        end
    end
    # Find orbit with smallest Q
    _, t = findmin(nms, orbits)

    return orbits[t]
end

"""
    mmov(od, orbit, i, params; kwargs...)

Given an orbit determination problem `od`, refine `orbit` via the
Minimization over the MOV method, restricted to the admissible
region of the `i`-th tracklet in `od`. For a list of parameters,
see the `Minimization over the MOV` section of [`Parameters`](@ref).

# Keyword arguments

- `scale::Symbol`: horizontal scale, either `:log` (default) or `:linear`.
"""
function mmov(od::ODProblem, orbit::AbstractOrbit, i::Int, params::Parameters;
              scale::Symbol = :log)
    # Admissible region
    A = AdmissibleRegion(od.tracklets[i], params)
    iszero(A) && return zerommovorbit(od)
    # Epoch [days since J2000]
    At0 = dtutc2days(A.date)
    # Barycentric cartesian initial condition
    q0 = orbit(At0)
    # Range and range rate
    ρ, v_ρ = bary2topo(A, q0)
    # Boundary projection
    if params.mmovproject
        ρ, v_ρ = boundary_projection(A, ρ, v_ρ)
    end
    # Minimization over the MOV
    orbit1 = mmov(od, A, ρ, v_ρ, params; i, scale)

    return orbit1
end

"""
    tsaiod(od, params; kwargs...)

Given an orbit determination problem `od`, compute a `LeastSquaresOrbit`
via Minimization over the MOV followed by Jet Transport Least Squares.
For a list of parameters, see the `Minimization over the MOV` and `Least
Squares` sections of [`Parameters`](@ref).

See also [`mmov`](@ref).

# Keyword arguments

- `initcond`: naive initial conditions function; takes as input an
    `AdmissibleRegion{T}` and outputs a `Vector{Tuple{T, T, Symbol}}`,
    where each element has the form `(ρ, v_ρ, scale)` (default: `iodinitcond`).

!!! warning
    This function may change the (global) `TaylorSeries` variables.

!!! reference
    See section 4 of:
    - https://doi.org/10.1007/s10569-025-10246-2
"""
function tsaiod(od::OpticalODProblem{D, T, O}, params::Parameters{T};
                initcond::I = iodinitcond) where {D, I, T <: Real,
                O <: AbstractOpticalVector{T}}
    # Unpack
    @unpack mmovmode, significance, verbose = params
    @unpack optical, tracklets = od
    # Set jet transport variables
    Npar = numvars(Val(od.dynamics), params)
    @assert Npar == 6 "Minimization over the MOV is not defined for dynamical models with \
        more than 6 degrees of freedom"
    set_od_order(params, Npar)
    # Pre-allocate orbit
    orbit = zerolsorbit(od)
    # Iterate tracklets
    for i in eachindex(tracklets)
        # Minimization over the MOV requires a minimum of 2 observations
        nobs(tracklets[i]) < 2 && continue
        # Admissible region
        A = AdmissibleRegion(tracklets[i], params)
        iszero(A) && continue
        # List of naive initial conditions
        I0 = initcond(A)
        # Iterate naive initial conditions
        for j in eachindex(I0)
            # Minimization over the MOV
            ρ, v_ρ, scale = I0[j]
            porbit = mmov(od, A, ρ, v_ρ, params; i, scale)
            # Failed to converge
            iszero(porbit) && continue
            # Jet Transport Least Squares
            _orbit_ = jtls(od, porbit, params, mmovmode)
            # Update orbit
            orbit = updateorbit(orbit, _orbit_, optical)
            # Termination condition
            if critical_value(orbit) < significance
                N1, N2 = length(porbit.Qs), length(orbit.Qs)
                verbose && println(
                    "* Minimization over the MOV converged in $N1 iterations to:\n\n",
                    summary(porbit), "\n",
                    "* Jet Transport Least Squares converged in $N2 iterations to: \n\n",
                    summary(orbit)
                )
                return orbit
            end
        end
        # Global MMOV should be independent of starting tracklet
        mmovmode && break
    end
    # Unsuccessful orbit determination
    verbose && @warn("Orbit determination did not converge within \
        the given parameters or could not fit all the astrometry")

    return orbit
end
