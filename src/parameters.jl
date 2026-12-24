"""
    LightTimeTolerance(; atol = 1e-10, miniter = 2, maxiter = 5)

Stop correcting the light time when the absolute correction to the nominal
delay is at most `atol` seconds or the spacing of the floating-point values
at that delay. Apply at least `miniter` corrections and at most `maxiter`.
The default minimum allows a second correction for the derivatives even
when the nominal delay already agrees.

Use with `opticaliter` or `radariter` in [`Parameters`](@ref), or with `niter`
in the astrometry functions. For radar the criterion applies independently
to each leg. Pass an integer instead for a fixed number of corrections.
"""
@with_kw struct LightTimeTolerance
    atol::Float64 = 1e-10
    miniter::Int = 2
    maxiter::Int = 5
    @assert isfinite(atol) && atol > 0 "Light-time tolerance must be finite and positive"
    @assert 1 <= miniter <= maxiter "Expected 1 <= miniter <= maxiter"
end

const LightTimeCriterion = Union{Int, LightTimeTolerance}

"""
    AbsoluteDeflection()

Apply the solar gravitational deflection of light from the asteroid at
its finite distance. This is the default for optical astrometry.
"""
struct AbsoluteDeflection end

"""
    DifferentialDeflection()

Apply the solar deflection of the asteroid minus that of a source at
infinity in the same direction. Use for positions reduced by subtracting
the deflection of the background stars.
"""
struct DifferentialDeflection end

"""
    NoDeflection()

Omit solar deflection of the optical direction, retaining the light-time
correction, including the gravitational delay.
"""
struct NoDeflection end

const OpticalDeflection = Union{AbsoluteDeflection, DifferentialDeflection, NoDeflection}

@doc raw"""
    Parameters([::Parameters{T};] kwargs...) where {T <: Real}

A collection of the most important parameters in `NEOs.jl` functions.

# Common

-  `verbose::Bool`: whether to print output or not (default: `true`).

# Propagation

- `maxsteps::Int`: maximum number of steps for the integration (default: `500`).
- `order::Int`: order of Taylor expansions wrt time (default: 25).
- `abstol::T`: absolute tolerance used to compute propagation timestep
    (default: `1e-20`).
- `parse_eqs::Bool`: whether to use the specialized method of `jetcoeffs` or not
    (default: `true`).
- `threads::Bool`: whether to use multi-threading inside the dynamical models or not;
    it only takes effect if Julia runs with more than one thread (default: `true`).
    `threads = false` is recommended for plain floating point integrations, and
    `threads = true` for heavy (jet transport) single-use integrations.
- `bwdoffset/fwdoffset::T`: days to propagate beyond first (bwd) / last (fwd) observation
    (default: `0.5`).
- `coeffstol::T`: maximum size of the coefficients (default: `10.0`).

The following parameters are only used when propagating the Marsden et al. (1973)
nongravitational accelerations model:

- `marsden_coeffs::NTuple{3, T}`: Yarkovsky effect (A2), solar radiation pressure (A1),
    and normal component (A3) coefficients (default: `(0.0, 0.0, 0.0)`).
- `marsden_scalings::NTuple{3, T}`: scaling factors for the jet transport perturbation
    to the coefficients above (default: `(0.0, 0.0, 0.0)`).
- `marsden_radial::NTuple{5, T}`: radial function constants; i.e. coefficient
    `α`, normalizing distance `r₀` [au], and exponents `m`, `n` and `k` (default:
    `(1.0, 1.0, 2.0, 0.0, 0.0)`)

Every orbit stores the nongravitational model it was computed with (see `marsden`),
which replaces the parameters above whenever the orbit is evaluated or propagated.

# Astrometry

- `opticaliter`: light-time criterion or fixed number of corrections in
    `compute_radec` (default: [`LightTimeTolerance()`](@ref LightTimeTolerance)).
- `deflection`: solar light deflection for optical astrometry. Choose
    [`AbsoluteDeflection`](@ref) (default), [`DifferentialDeflection`](@ref)
    or [`NoDeflection`](@ref).
- `radariter`: light-time criterion or fixed number of corrections per leg in
    `compute_delay` (default: [`LightTimeTolerance()`](@ref LightTimeTolerance)).
- `radarord::Int`: order of Taylor expansions wrt time in `compute_delay`
    (default: `10`).

# Gauss Method

- `gaussorder::Int`: order of the jet transport perturbation (default: `2`).
- `safegauss::Bool`: if true, use the tracklets to search for Gauss triplets;
    otherwise, use the observations directly (default: `true`).
- `gaussntrip::Int`: number of Gauss triplets to try (default: `1`).
- `gaussτmin::T`: minimum desired total time span for `gaussmetric`
    in days (default: `1`).
- `gaussτmax::T`: maximum desired total time span for `gaussmetric`
    in days (default: `30`).
- `refscale::Symbol`: horizontal scale for ADAM refinement of Gauss preliminary
    orbit (default: `:log`).

# Minimization over the MOV

- `H_max::T`: maximum absolute magnitude (default: `34.5`).
- `a_max::T`: maximum semimajor axis (default: `100.0`).
- `mmoviter::Int`: maximum number of iterations for MMOV (default: `200`).
- `mmovorder::Int`: order of the jet transport perturbation (default: `2`).
- `mmovQtol::T`: target function relative tolerance (default: `0.001`).
- `mmovmode::Bool`: whether to use all observations in MMOV iterations
    (default: `true`).
- `mmovproject::Bool`: whether to project the orbits onto the admissible region
    (default: `true`).

# Least Squares

- `lspenalty::T`: scaling parameter for the eccentricity penalty (default: `0`).
- `lsiter::Int`: maximum number of iterations for `leastsquares` (default: `10`).
- `lsQtol::T`: target function absolute tolerance (default: `1E-3`).
- `lsMtol::T`: Mahalanobis distance tolerance (default: `1E-3`).

# Jet Transport Least Squares

- `jtlsiter::Int`: maximum number of iterations for `jtls` (default: `5`).
- `jtlsorder::Int`: order of the jet transport perturbation in `jtls` (default: `2`).
- `significance::T`: chi-square significance level (default: `0.99`).
- `jtlsmask::Bool`: whether to use `isjtlsfit` to skip bad-conditioned
    preliminary orbits in `jtls` (default: `true`).
- `jtlsproject::Bool`: whether to project the orbits onto the admissible region
    (default: `false`).

# Outlier Rejection

- `outrej::Bool`: whether to perform outlier rejection during least squares
    iterations (default: `false`).
- `χ2_rec::T`: recovery threshold (default: `7.0`).
- `χ2_rej::T`: rejection threshold (default: `8.0`).
- `fudge::T`: rejection fudge term coefficient (default: `400.0`).
- `max_per::T`: maximum allowed rejection percentage (default: `10.0`).

# Physical properties

- `slope::T`: slope parameter (default: `0.15`).
- `albedo::T`: albedo (default: `0.14`).
- `density::T`: density in kg/m³ (default: `2_600.0`).
"""
@with_kw struct Parameters{T <: Real}
    # Common
    verbose::Bool = true
    # Propagation
    maxsteps::Int = 500
    order::Int = 25
    abstol::T = 1e-20
    parse_eqs::Bool = true
    threads::Bool = true
    bwdoffset::T = 0.5
    fwdoffset::T = 0.5
    coeffstol::T = 10.0
    marsden_coeffs::NTuple{3, T} = (0.0, 0.0, 0.0)
    marsden_scalings::NTuple{3, T} = (0.0, 0.0, 0.0)
    marsden_radial::NTuple{5, T} = (1.0, 1.0, 2.0, 0.0, 0.0)
    # Sun (earth) ephemeris
    eph_su::DensePropagation2{T, T} = selecteph(sseph, su)
    eph_ea::DensePropagation2{T, T} = selecteph(sseph, ea)
    # Astrometry
    opticaliter::LightTimeCriterion = LightTimeTolerance()
    deflection::OpticalDeflection = AbsoluteDeflection()
    radariter::LightTimeCriterion = LightTimeTolerance()
    radarord::Int = 10
    # Gauss' Method
    gaussorder::Int = 2
    safegauss::Bool = true
    gaussntrip::Int = 1
    gaussτmin::T = 1.0
    gaussτmax::T = 30.0
    refscale::Symbol = :log
    # Minimization over the MOV
    H_max::T = 34.5
    a_max::T = 100.0
    mmoviter::Int = 200
    mmovorder::Int = 2
    mmovQtol::T = 0.001
    mmovmode::Bool = true
    mmovproject::Bool = true
    # Least Squares
    lspenalty::T = 0.0
    lsiter::Int = 10
    lsQtol::T = 1E-3
    lsMtol::T = 1E-3
    # Jet Transport Least Squares
    jtlsiter::Int = 5
    jtlsorder::Int = 2
    significance::T = 0.99
    jtlsmask::Bool = true
    jtlsproject::Bool = false
    # Outlier Rejection
    outrej::Bool = false
    χ2_rec::T = 7.0
    χ2_rej::T = 8.0
    fudge::T = 400.0
    max_per::T = 10.0
    # Physical properties
    slope::T = 0.15
    albedo::T = 0.14
    density::T = 2_600.0
end
