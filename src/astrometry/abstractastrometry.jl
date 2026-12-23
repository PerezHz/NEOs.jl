"""
    AbstractAstrometry

Supertye for the minor bodies astrometry interface.
"""
abstract type AbstractAstrometry end

"""
    AbstractAstrometryCatalogue <: AbstractAstrometry

Supertype for the reference star catalogues interface.
"""
abstract type AbstractAstrometryCatalogue <: AbstractAstrometry end

"""
    AbstractAstrometryObservatory{T <: Real} <: AbstractAstrometry

Supertye for the observatories interface.
"""
abstract type AbstractAstrometryObservatory{T <: Real} <: AbstractAstrometry end

"""
    AbstractAstrometryMagnitudeBand{T <: Real} <: AbstractAstrometry

Supertye for the visual magnitude bands interface.
"""
abstract type AbstractAstrometryMagnitudeBand{T <: Real} <: AbstractAstrometry end

"""
    AbstractAstrometryTime <: AbstractAstrometry

Supertye for the observing time interface.
"""
abstract type AbstractAstrometryTime <: AbstractAstrometry end

"""
    AbstractAstrometrySource <: AbstractAstrometry

Supertye for the astrometry sources interface.
"""
abstract type AbstractAstrometrySource <: AbstractAstrometry end

"""Supertype for the formats used to read and write astrometry."""
abstract type AbstractAstrometryFormat <: AbstractAstrometry end

"""Supertype for the representations of the Astrometry Data Exchange Standard (ADES)."""
abstract type AbstractADESFormat <: AbstractAstrometryFormat end

"""ADES observations in XML format."""
struct ADESXMLFormat <: AbstractADESFormat end

"""ADES observations in pipe-separated value (PSV) format."""
struct ADESPSVFormat <: AbstractADESFormat end

"""Observations in the Minor Planet Center 80-column format."""
struct MPC80Format <: AbstractAstrometryFormat end

"""
    AbstractAstrometryObservation{T <: Real} <: AbstractAstrometry

Supertye for the astrometric observations interface.

Every astrometric observation `x` has a:
- `date(x)`: date of observation.
- `measure(x)`: measurement.
- `observatory(x)`: observing station.
- `rms(x)`: a-priori formal RMS.
- `debias(x)`: debiasing factor.
"""
abstract type AbstractAstrometryObservation{T <: Real} <: AbstractAstrometry end

const AbstractObservationVector{T} = AbstractVector{<:AbstractAstrometryObservation{T}} where {T}

numtype(::AbstractAstrometryObservation{T}) where {T} = T

# Order in AbstractAstrometryObservation is given by date
function isless(a::AbstractAstrometryObservation, b::AbstractAstrometryObservation)
    da, db = date(a), date(b)
    oa, ob = observatorycode(a), observatorycode(b)
    return da != db ? da < db : oa < ob
end

dtutc2tt(x::AbstractAstrometryObservation) = dtutc2tt(date(x))
dtutc2et(x::AbstractAstrometryObservation) = dtutc2et(date(x))
dtutc2days(x::AbstractAstrometryObservation) = dtutc2days(date(x))
datetime2julian(x::AbstractAstrometryObservation) = datetime2julian(date(x))
observatorycode(x::AbstractAstrometryObservation) = observatory(x).code

"""
    daysbetween(::DateTime, ::DateTime)

Return the time between two timestamps in days.
"""
daysbetween(x::DateTime, y::DateTime) = (y - x).value / daymillisec
daysbetween(x::DateTime, y::AbstractAstrometryObservation) = daysbetween(x, date(y))
daysbetween(x::AbstractAstrometryObservation, y::DateTime) = daysbetween(date(x), y)
daysbetween(x::AbstractAstrometryObservation, y::AbstractAstrometryObservation) =
    daysbetween(date(x), date(y))

"""
    numberofdays(::AbstractVector)

Return the timespan of a vector of dates in days.
"""
function numberofdays(dates::AbstractVector{DateTime})
    t0, tf = extrema(dates)
    return daysbetween(t0, tf)
end

function numberofdays(x::AbstractObservationVector)
    t0, tf = extrema(date, x)
    return daysbetween(t0, tf)
end

function numberofdays(x::AbstractObservationVector, y::AbstractObservationVector)
    init = (typemax(DateTime), typemin(DateTime))
    t0x, tfx = extrema(date, x; init)
    t0y, tfy = extrema(date, y; init)
    t0, tf = min(t0x, t0y), max(tfx, tfy)
    return daysbetween(t0, tf)
end

minmaxdates(x::AbstractObservationVector) = extrema(date, x)

# Methods to convert an AbstractObservationVector to a DataFrame
istable(::Type{<:AbstractObservationVector{<:Real}}) = true
rowaccess(::Type{<:AbstractObservationVector{<:Real}}) = true
rows(x::AbstractObservationVector{<:Real}) = x
schema(::AbstractVector{O}) where {O <: AbstractAstrometryObservation{<:Real}} =
    Schema(fieldnames(O), Tuple{fieldtypes(O)...})

"""
    AbstractOpticalAstrometry{T} <: AbstractAstrometryObservation{T}

Supertye for the optical astrometry interface.

Every optical observation `x` has a:
- `date(x)`: date of observation.
- `ra(x)`: right ascension [rad].
- `dec(x)`: declination [rad].
- `mag(x)`: apparent magnitude.
- `band(x)`: photometric band.
- `observatory(x)`: observing station.
- `catalogue(x)`: reference star catalogue.
- `rms(x)`: a-priori formal RMS [arcsec].
- `debias(x)`: debiasing factor [arcsec].
- `corr(x)`: correlation.
- `poscov(x)`: covariance matrix of the observer's ICRF position [km²], or `nothing`
    if not available (default).
- `isdeprecated(x)`: whether the observation is deprecated (default: `false`).
"""
abstract type AbstractOpticalAstrometry{T} <: AbstractAstrometryObservation{T} end

const AbstractOpticalVector{T} = AbstractVector{<:AbstractOpticalAstrometry{T}} where {T}

measure(x::AbstractOpticalAstrometry) = (ra(x), dec(x))
poscov(::AbstractOpticalAstrometry) = nothing
isdeprecated(::AbstractOpticalAstrometry) = false
ra(x::AbstractOpticalAstrometry) = x.ra
dec(x::AbstractOpticalAstrometry) = x.dec
mag(x::AbstractOpticalAstrometry) = x.mag
cataloguecode(x::AbstractOpticalAstrometry) = catalogue(x).code
vconversion(x::AbstractOpticalAstrometry) = band(x).v_conversion
timeofday(x::AbstractOpticalAstrometry) = x.timeofday

"""
    AbstractRadarAstrometry{T} <: AbstractAstrometryObservation{T}

Supertye for the radar astrometry interface.

Every radar observation `x` has a:
- `date(x)`: date of observation.
- `measure(x)`: time-delay [us] or Doppler shift [Hz].
- `frequency(x)`: transmitter frequency [MHz].
- `observatory(x)`: observing station.
- `rms(x)`: a-priori formal RMS [same units as `measure(x)`].
- `debias(x)`: debiasing factor [same units as `measure(x)`].
"""
abstract type AbstractRadarAstrometry{T} <: AbstractAstrometryObservation{T} end

const AbstractRadarVector{T} = AbstractVector{<:AbstractRadarAstrometry{T}} where {T}

"""
    AbstractAstrometryErrorModel{T <: Real} <: AbstractAstrometry

Supertye for the optical astrometry error models interface.
"""
abstract type AbstractAstrometryErrorModel{T <: Real} <: AbstractAstrometry end

"""
    AbstractAstrometryResidual{T <: Real, U <: Number} <: AbstractAstrometry

Supertye for the astrometric observed minus computed residuals interface.

Every astrometric residual `x` has a:
- `residual(x)`: debiased observed minus computed residual(s) [arcsec for optical
    astrometry and same units as measure for radar astrometry].
- `weight(x)`: statistical weight, i.e. the inverse of the covariance matrix
    (variance) of `residual(x)` [same units as `residual(x)`⁻²].
- `debias(x)`: debiasing factor [same units as `residual(x)`].
- `normalized_residual(x)`: normalized (whitened) residual(s), i.e. with uncorrelated
    unit-variance components [adimensional].
- `chi2(x)`: contribution to the chi-square, i.e. the squared norm of
    `normalized_residual(x)` (zero for outliers) [adimensional].
"""
abstract type AbstractAstrometryResidual{T <: Real, U <: Number} <: AbstractAstrometry end

const AbstractResidualVector{T, U} = AbstractVector{<:AbstractAstrometryResidual{T, U}} where {T, U}

const AbstractResidualSet{T, U} = Union{AbstractResidualVector{T, U},
        Tuple{AbstractResidualVector{T, U}, AbstractResidualVector{T, U}}} where {T, U}

isoutlier(x::AbstractAstrometryResidual) = x.outlier

nout(x::AbstractResidualVector) = count(isoutlier, x)
nout(x::Tuple{O, R}) where {O, R} = nout(x[1]) + nout(x[2])

notout(x::AbstractResidualVector) = count(!isoutlier, x)
notout(x::Tuple{O, R}) where {O, R} = notout(x[1]) + notout(x[2])

notoutobs(x::AbstractResidualVector) = dof(eltype(x)) * notout(x)
notoutobs(x::Tuple{O, R}) where {O, R} = notoutobs(x[1]) + notoutobs(x[2])

chi2(x::AbstractResidualVector) = sum(chi2, x)
chi2(x::Tuple{O, R}) where {O, R} = chi2(x[1]) + chi2(x[2])

nms(x::AbstractResidualSet) = chi2(x) / notoutobs(x)
nrms(x::AbstractResidualSet) = sqrt(nms(x))

normalized_residuals(x::Tuple{O, R}) where {O, R} =
    vcat(normalized_residuals(x[1]), normalized_residuals(x[2]))

"""
    AbstractOpticalResidual{T, U} <: AbstractAstrometryResidual{T, U}

Supertye for the optical observed minus computed residuals interface.
"""
abstract type AbstractOpticalResidual{T, U} <: AbstractAstrometryResidual{T, U} end

"""
    AbstractRadarResidual{T, U} <: AbstractAstrometryResidual{T, U}

Supertye for the radar observed minus computed residuals interface.
"""
abstract type AbstractRadarResidual{T, U} <: AbstractAstrometryResidual{T, U} end
