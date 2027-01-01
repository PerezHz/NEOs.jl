# Common interface
include("abstractastrometry.jl")
include("designations.jl")
include("mpec.jl")
include("cataloguempc.jl")
include("observatorympc.jl")
include("magnitudeband.jl")
include("topocentric.jl")
include("sources.jl")
include("gaia.jl")
include("lighttime.jl")

# Optical astrometry
include("opticalmpc80.jl")
include("neocpobject.jl")
include("opticalrwo.jl")
include("opticalades.jl")
include("opticaltracklet.jl")
include("apparition.jl")
include("computeradec.jl")
include("weightingscheme.jl")
include("debiasingscheme.jl")
include("opticalresidual.jl")

"""
    read_optical_astrometry(filename; format = :auto)

Read optical astrometry from `filename`. By default, detect the format from the
contents of the file. Use `:ades` for either ADES representation, or specify
`:xml`, `:psv` or `:mpc80` (also `:obs80`). The corresponding format objects
`ADESXMLFormat()`, `ADESPSVFormat()` and `MPC80Format()` are also accepted.
"""
function read_optical_astrometry(filename::AbstractString; format = :auto)
    return _read_optical_astrometry(_optical_format(format, filename), filename)
end

_read_optical_astrometry(fmt::AbstractADESFormat, filename::AbstractString) =
    read_optical_ades(filename; format = fmt)

_read_optical_astrometry(::MPC80Format, filename::AbstractString) =
    read_optical_mpc80(filename)

"""
    fetch_optical_astrometry(input; format = :auto)

Fetch optical astrometry for small-body `input` in the specified format.
Supported formats are `:auto`, `:ades`, `:mpc80`, and `:obs80`.
"""
function fetch_optical_astrometry(input::AbstractString; format = :auto)
    return _fetch_optical_astrometry(_optical_format(format), input)
end

_fetch_optical_astrometry(::ADESXMLFormat, input::AbstractString) =
    fetch_optical_ades(input, MPC)

_fetch_optical_astrometry(::ADESPSVFormat, input::AbstractString) =
    throw(ArgumentError("PSV is supported for local files only. Use :ades to fetch observations."))

_fetch_optical_astrometry(::MPC80Format, input::AbstractString) =
    fetch_optical_mpc80(input, MPC)

"""
    load_optical_astrometry(input; format = :auto)

Load optical astrometry from `input` in the specified format.
Argument `input` can be either a file or a designation.
See [`read_optical_astrometry`](@ref) and [`fetch_optical_astrometry`](@ref).
Both ADES representations return the format name `"ades"`.
"""
function load_optical_astrometry(input::AbstractString; format = :auto)
    if isfile(input)
        optical = read_optical_astrometry(input; format)
    else
        optical = fetch_optical_astrometry(input; format)
    end
    return optical, astrometry_format(optical)
end

astrometry_format(::AbstractVector{<:OpticalADES}) = "ades"
astrometry_format(::AbstractVector{<:OpticalMPC80}) = "mpc80"

function _normalize_optical_astrometry_format(format)
    fmt = lowercase(strip(String(format)))
    if fmt in ("auto", "ades", "xml", "psv")
        return Symbol(fmt)
    elseif fmt in ("mpc80", "obs80")
        return :mpc80
    else
        throw(ArgumentError(
            "Unknown input format: $format. Use auto, ades, xml, psv, mpc80, or obs80."
        ))
    end
end

# For designations the MPC provides ADES as XML. For local files, inspect the
# first non-empty line rather than relying on a particular filename extension.
function _optical_format(format, filename = nothing)
    format isa AbstractAstrometryFormat && return format
    fmt = _normalize_optical_astrometry_format(format)
    fmt === :mpc80 && return MPC80Format()
    fmt === :psv && return ADESPSVFormat()
    (fmt === :xml || isnothing(filename)) && return ADESXMLFormat()
    detected = open(_detect_optical_astrometry_format, filename)
    if fmt === :ades && !(detected isa AbstractADESFormat)
        throw(ArgumentError("Expected ADES XML or PSV in $filename"))
    end
    return detected
end

function _detect_optical_astrometry_format(io::IO)
    for line in eachline(io)
        s = strip(chopprefix(line, "\ufeff"))
        isempty(s) && continue
        startswith(s, '<') && return ADESXMLFormat()
        if startswith(s, '#') || startswith(s, '!') || _is_psv_header(eachsplit(s, '|'))
            return ADESPSVFormat()
        end
        return MPC80Format()
    end
    throw(ArgumentError("Cannot detect astrometry format from empty input"))
end

# Radar astrometry
include("radarjpl.jl")
include("radarrwo.jl")
include("computeradar.jl")
include("radarresidual.jl")

"""
    observables(x::AbstractOpticalAstrometry, buffer::OpticalBuffer; kwargs...)
    observables(x::AbstractRadarAstrometry, buffer::RadarBuffer; kwargs...)

Compute the observables at the date and observatory of `x` for use in the
residuals. Return right ascension and declination [arcsec] for optical
astrometry, or time-delay [us] and Doppler shift [Hz] for radar astrometry.

Use the buffer constructed for `x`. Taylor series in the result may be
overwritten by subsequent calls with the same buffer.

See also [`compute_radec`](@ref) and [`radar_astrometry`](@ref).
"""
observables(x::AbstractOpticalAstrometry, buffer::OpticalBuffer; kwargs...) =
    compute_radec(x, buffer; kwargs...)

observables(x::AbstractRadarAstrometry, buffer::RadarBuffer; kwargs...) =
    radar_astrometry(x, buffer; kwargs...)
