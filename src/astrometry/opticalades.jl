"""
    OpticalADES{T} <: AbstractOpticalAstrometry{T}

An optical astrometric observation in the Minor Planet Center ADES format.

# Fields

- `permid::String`: IAU permanent designation.
- `provid::String`: MPC unpacked provisional designation.
- `trksub::String`: observer-assigned tracklet identifier.
- `obsid::String`: globally unique observation identifier.
- `trkid::String`: globally unique tracklet identifier.
- `mode::String`: mode of instrumentation.
- `stn::ObservatoryMPC{T}`: observing station.
- `sys::String`: coordinate frame for the observatory position.
- `ctr::Int`: origin of the reference frame given by `sys`.
- `pos1/pos2/pos3::T`: position of the observer. Interpretation depends on the
    value of `sys` (see the Extended help of `ObservatoryMPC`).
- `vel1/vel2/vel3::T`: ICRF velocity of space-based observer.
- `poscov11/poscov12/poscov13/poscov22/poscov23/poscov33::T`: Upper triangular
    part of the `(pos1, pos2, po3)` covariance matrix [same units of position
    coordinates].
- `prog::String`: program code assigned by the MPC.
- `obstime::DateTime`: UTC date and time of the observation.
- `rmstime::T`: random uncertainty in `obstime` [sec].
- `ra::T`: observed right ascension [rad].
- `dec::T`: observed declination [rad].
- `rastar/decstar::T`: for occultation observations, the right ascension and
    declination of the occulted star [rad].
- `deltara/deltadec::T`: measured shift in right ascension and declination for
    occultation observations with respect to the star specified by `raStar` and
    `decStar` [rad].
- `rmsra/rmsdec::T`: for `ra`/`dec` and `deltara/deltadec` observations, the random
    component of the uncertainty [arcsec].
- `rmscorr::T`: correlation between `ra` and `dec`.
- `astcat::CatalogueMPC`: star catalog used for the astrometric reduction.
- `mag::T`: apparent magnitude.
- `rmsmag::T`: 1-sigma uncertainty of `mag`.
- `band::MagnitudeBandMPC{T}`: visual magnitude band.
- `photcat::CatalogueMPC`: star catalog used for the photometric reduction.
- `ref::String`: standard reference field used for citations.
- `disc::String`: discovery flag.
- `subfmt::String`: submission format.
- `prectime::Int`: precision of the reported observation time [millionths of a day].
- `precra/precdec::T`: reported precision for archival astrometry [rad].
- `unctime::T`: estimated systematic time error [sec].
- `notes::String`: a set of one-character note flags to communicate observing
    circumstances.
- `remarks::String`: a comment provided by the observer.
- `deprecated::String`: deprecation flag.
- `source::String`: original XML record or PSV row with its block header.

!!! reference
    The Minor Planet Center ADES format is described at:
    - https://github.com/IAU-ADES/ADES-Master/blob/master/ADES_Description.pdf
"""
@auto_hash_equals fields = (obstime, ra, dec, stn) struct OpticalADES{T} <: AbstractOpticalAstrometry{T}
    # Identification Group Elements
    permid::String
    provid::String
    trksub::String
    obsid::String
    trkid::String
    mode::String
    stn::ObservatoryMPC{T}
    # Location Group Elements
    sys::String
    ctr::Int
    pos1::T
    pos2::T
    pos3::T
    vel1::T
    vel2::T
    vel3::T
    poscov11::T
    poscov12::T
    poscov13::T
    poscov22::T
    poscov23::T
    poscov33::T
    prog::String
    obstime::DateTime
    rmstime::T
    # Observation Group Elements
    ra::T
    dec::T
    rastar::T
    decstar::T
    deltara::T
    deltadec::T
    rmsra::T
    rmsdec::T
    rmscorr::T
    astcat::CatalogueMPC
    # Photometry Group Elements
    mag::T
    rmsmag::T
    band::MagnitudeBandMPC{T}
    photcat::CatalogueMPC
    ref::String
    disc::String
    subfmt::String
    # Precision Group Elements
    prectime::Int
    precra::T
    precdec::T
    unctime::T
    notes::String
    remarks::String
    deprecated::String
    source::String
    # Internal
    timeofday::TimeOfDay
end

# AbstractAstrometryObservation interface
date(x::OpticalADES) = x.obstime
band(x::OpticalADES) = x.band
observatory(x::OpticalADES) = x.stn
catalogue(x::OpticalADES) = x.astcat
function rms(x::OpticalADES{T}) where {T <: Real}
    return (isnan(x.rmsra) ? one(T) : x.rmsra, isnan(x.rmsdec) ? one(T) : x.rmsdec)
end
debias(x::OpticalADES{T}) where {T <: Real} = (zero(T), zero(T))
corr(x::OpticalADES{T}) where {T <: Real} = isnan(x.rmscorr) ? zero(T) : x.rmscorr

# Covariance matrix of the observer's ICRF position [km²]; only the `ICRF_KM` and
# `ICRF_AU` frames are currently supported
function poscov(x::OpticalADES{T}) where {T <: Real}
    c = (x.poscov11, x.poscov12, x.poscov13, x.poscov22, x.poscov23, x.poscov33)
    any(isnan, c) && return nothing
    frame = observatory(x).frame
    if frame == "ICRF_KM"
        k = one(T)
    elseif frame == "ICRF_AU"
        k = T(au)^2
    else
        return nothing
    end
    c11, c12, c13, c22, c23, c33 = k .* c
    return SMatrix{3, 3, T, 9}(c11, c12, c13, c12, c22, c23, c13, c23, c33)
end

trackletid(x::OpticalADES) = x.trkid

isdiscovery(x::OpticalADES) = !isempty(x.disc)

isdeprecated(x::OpticalADES) = !isempty(x.deprecated)
isoutlier(x::OpticalADES) = isdeprecated(x) || abs(corr(x)) ≥ 1

function designation(x::OpticalADES)
    # If there is no number, use temporary designation
    if !isempty(x.permid)
        des = x.permid
    elseif !isempty(x.provid)
        des = x.provid
    else
        des = x.trksub
    end
    return des
end

# Print method for OpticalADES
function show(io::IO, o::OpticalADES)
    # If there is no number, use temporary designation
    if !isempty(o.permid)
        id_str = o.permid
    elseif !isempty(o.provid)
        id_str = o.provid
    else
        id_str = o.trksub
    end

    print(io, id_str, " α: ", @sprintf("%.5f", rad2deg(o.ra)), "° δ: ", @sprintf("%.5f",
        rad2deg(o.dec)), "° t: ", o.obstime, " obs: ", o.stn.name)
end

# Parsing

adesparse(_, ::Type{String}, x) = String(x)
function adesparse(_, ::Type{CatalogueMPC}, x)
    if isempty(x) || !(x in keys(CATALOGUE_MPC_NAMES_TO_CODES))
        return unknowncat()
    else
        return search_catalogue_code(CATALOGUE_MPC_NAMES_TO_CODES[x])
    end
end
adesparse(_, ::Type{ObservatoryMPC{T}}, x) where {T <: Real} = search_observatory_code(x)
adesparse(_, ::Type{MagnitudeBandMPC{T}}, x) where {T <: Real} = search_magnitude_band(x)
adesparse(_, ::Type{Int}, x) = isa(x, Number) ? round(Int, x) : parse(Int, x)

function adesparse(_, ::Type{DateTime}, x)
    date = DateTime(view(x, 1:19))
    fraction = length(x) > 20 ? parse(Float64, view(x, 20:length(x)-1)) : zero(Float64)
    return date + Microsecond( round( Int, fraction * 1e6 ) )
end

function adesparse(name, ::Type{T}, x) where {T <: Real}
    isempty(x) && return T(NaN)
    y = parse(T, x)
    if name in (:ra, :dec, :rastar, :decstar)
        return deg2rad(y)
    elseif name in (:deltara, :deltadec, :precra, :precdec)
        return arcsec2rad(y)
    else # name in (:rmsra, :rmsdec, etc.)
        return y
    end
end

# Both representations supply pairs of field names and values. Use the same
# defaults, units and observing circumstances for each optical observation.
@eval function _ades_observation(fields, source, eop)
    $([:(
        $(name) = astrometrydefault($(fieldtype(OpticalADES{Float64}, name)))
    ) for name in fieldnames(OpticalADES{Float64}) if name ∉ (:timeofday, :source)
    ]...)
    for (name, value) in fields
        isnothing(value) && continue
        x = strip(value)
        isempty(x) && continue
        $(
            let
                fields = [n for n in fieldnames(OpticalADES{Float64}) if n ∉ (:timeofday, :source)]
                expr = :(nothing)
                for name in reverse(fields)
                    T = fieldtype(OpticalADES{Float64}, name)
                    sname = string(name)
                    qname = QuoteNode(name)
                    expr = :(
                        if name == $sname
                            $(name) = adesparse($qname, $T, x)
                        else
                            $expr
                        end
                    )
                end
                expr
            end
        )
    end
    # Satellite observatories
    if istwoliner(stn)
        frame = isempty(sys) ? stn.frame : sys
        coords = SVector{3, Float64}(pos1, pos2, pos3)
        velocity = SVector{3, Float64}(vel1, vel2, vel3)
        # ADES reports velocities in km/sec or au/day, depending on sys.
        if frame in ("ICRF_KM", "ICRF_AU") && ctr in (0, 399) && all(isfinite, velocity)
            frame == "ICRF_AU" && (velocity *= au / daysec)
            stn = ObservatoryMPC(stn; frame, coords, velocity)
        else
            stn = ObservatoryMPC(stn; frame, coords)
        end
    end
    # Occultation observations
    if mode == "OCC"
        dec = decstar + deltadec
        ra = rastar + deltara / cos(dec)
    end
    # Time of day
    timeofday = TimeOfDay(stn, obstime; eop)
    # Assemble observation
    return OpticalADES{Float64}($(
        [name for name in fieldnames(OpticalADES{Float64})]...
    ))
end

function parse_optical_ades(text::AbstractString; eop::EOPIAU = EOP_IAU2000A)
    fmt = _detect_optical_astrometry_format(IOBuffer(text))
    fmt isa AbstractADESFormat || throw(ArgumentError("Expected ADES XML or PSV"))
    return parse_optical_ades(fmt, text; eop)
end

function parse_optical_ades(fmt::AbstractADESFormat, text::AbstractString;
                            eop::EOPIAU = EOP_IAU2000A)
    optical = OpticalADES{Float64}[]
    _parse_optical_ades!(optical, fmt, chopprefix(text, "\ufeff"), eop)
    # Eliminate repeated entries across all observation blocks and sort by date.
    return sort!(unique!(optical))
end

function _parse_optical_ades!(optical, fmt::ADESXMLFormat, text::AbstractString, eop)
    node = parse(LazyNode, text)
    root = only(filter(n -> XML.nodetype(n) == XML.Element, children(node)))
    _parse_optical_ades!(optical, fmt, root, eop)
end

function _parse_optical_ades!(optical, fmt::ADESXMLFormat, parent::LazyNode, eop)
    for line in children(parent)
        XML.nodetype(line) == XML.Element || continue
        if tag(line) in ("obsBlock", "obsData")
            _parse_optical_ades!(optical, fmt, line, eop)
        elseif tag(line) in ("optical", "occultation")
            # XML.jl 0.4 preserves whitespace between elements as text nodes.
            fields = ((lowercase(tag(c)), XML.value(v)) for c in children(line)
                      if XML.nodetype(c) == XML.Element for v in Iterators.take(children(c), 1))
            push!(optical, _ades_observation(fields, XML.write(line), eop))
        end
    end
end

# The version is declared once per file, even when it contains several blocks.
const ADES_PSV_VERSION = r"^#\h*version\h*=\h*(\S+)\h*(?:\n|$)"

function _psv_version(source)
    m = match(ADES_PSV_VERSION, source)
    return isnothing(m) ? "" : m[1]
end

# A separator alone is not enough: '|' can also be an MPC80 program code.
function _is_psv_header(values)
    return any(x -> strip(x) == "obsTime", values) &&
           all(x -> !isempty(strip(x)) && isletter(first(strip(x))), values)
end

function _parse_optical_ades!(optical, ::ADESPSVFormat, text::AbstractString, eop)
    version = ""
    context = String[]
    columns = String[]
    required = Int[]
    header = ""
    for (i, line) in enumerate(eachline(IOBuffer(text)))
        s = strip(line)
        isempty(s) && continue
        if startswith(s, '#') || startswith(s, '!')
            # A new observation block can have different columns and context.
            empty!(columns)
            if !isempty(_psv_version(s))
                version = string(s, '\n')
            else
                push!(context, line)
            end
            continue
        end

        values = split(line, '|'; keepempty = true)
        if _is_psv_header(values)
            columns = lowercase.(strip.(values))
            if !allunique(columns) || !("stn" in columns) ||
               !(("ra" in columns && "dec" in columns) ||
                 all(in(columns), ("rastar", "decstar", "deltara", "deltadec")))
                throw(ArgumentError("Invalid optical ADES PSV header on line $i"))
            end
            required = findall(in(("stn", "obstime")), columns)
            # Keep enough of the original block to write sorted or selected rows.
            header = string(version, join(context, '\n'), isempty(context) ? "" : "\n", line)
            # The context belongs only to this header, not to a later standalone header.
            empty!(context)
            continue
        end
        isempty(columns) && throw(ArgumentError("Missing ADES PSV header before line $i"))
        # Trailing optional fields can be omitted. zip leaves them at their
        # defaults, just as for empty fields between separators.
        length(values) <= length(columns) || throw(ArgumentError(
            "Expected at most $(length(columns)) ADES PSV fields on line $i, got $(length(values))"))
        any(j -> j > length(values) || isempty(strip(values[j])), required) &&
            throw(ArgumentError("Missing ADES PSV station or observation time on line $i"))
        try
            obs = _ades_observation(zip(columns, values), string(header, '\n', line), eop)
            isfinite(obs.ra) && isfinite(obs.dec) || throw(ArgumentError("Missing optical position"))
            push!(optical, obs)
        catch err
            err isa Union{ArgumentError, BoundsError, InexactError} || rethrow()
            throw(ArgumentError("Invalid ADES PSV observation on line $i: $(sprint(showerror, err))"))
        end
    end
    isempty(header) && throw(ArgumentError("Missing optical ADES PSV header"))
end

"""
    fetch_optical_ades(id, source; kwargs...)

Return the optical astrometry of minor body `id` in the Minor Planet Center
ADES format. The `source` of the observations can be either `MPC` or `NEOCP`.

# Keyword arguments

- `eop::EOPIAU`: Earth Orientation Parameters (default: `EOP_IAU2000A`).

!!! reference
    The Minor Planet Center observations APIs are described at:
    - https://docs.minorplanetcenter.net/mpc-ops-docs/apis/get-obs/
    - https://docs.minorplanetcenter.net/mpc-ops-docs/apis/get-obs-neocp/
"""
function fetch_optical_ades(id::AbstractString, ::Type{MPC};
                            eop::EOPIAU = EOP_IAU2000A)
    # Get and parse HTTP response
    text = fetch_http_text(MPC; mode = 2, id = id, format = "XML")
    # Parse JSON
    dict = JSON.parse(text)
    # Parse observations
    optical = parse_optical_ades(dict[1]["XML"]; eop)

    return optical
end

function fetch_optical_ades(id::AbstractString, ::Type{NEOCP};
                            eop::EOPIAU = EOP_IAU2000A)
    # Get and parse HTTP response
    text = fetch_http_text(NEOCP; mode = 1, id = id, format = "XML")
    # Parse JSON
    dict = JSON.parse(text)
    # Parse observations
    optical = parse_optical_ades(dict[1]["XML"]; eop)

    return optical
end

"""
    read_optical_ades(filename; format = :auto, eop = EOP_IAU2000A)

Read optical observations in ADES XML or PSV format from `filename`.
Both representations return a vector of `OpticalADES` observations.

# Keyword arguments

- `format`: detect the format from the file (default), or specify `:xml` or `:psv`.
- `eop::EOPIAU`: Earth Orientation Parameters (default: `EOP_IAU2000A`).
"""
function read_optical_ades(filename::AbstractString; format = :auto, eop::EOPIAU = EOP_IAU2000A)
    fmt = _optical_format(format, filename)
    fmt isa AbstractADESFormat || throw(ArgumentError("Expected ADES XML or PSV in $filename"))
    return parse_optical_ades(fmt, read(filename, String); eop)
end

"""
    write_optical_ades(obs, filename)

Write `obs` to `filename` in their original ADES representation (XML or PSV).
All observations must have the same representation. This does not convert
between XML and PSV.
"""
function write_optical_ades(obs::AbstractVector{OpticalADES{T}},
                           filename::AbstractString) where {T <: Real}
    ext = lowercase(splitext(filename)[2])
    xml = isempty(obs) || startswith(first(obs).source, '<')
    all(x -> startswith(x.source, '<') == xml, obs) ||
        throw(ArgumentError("Cannot write XML and PSV observations to the same file"))
    if (xml && ext == ".psv") || (!xml && ext == ".xml")
        throw(ArgumentError("Output filename does not match the original ADES format"))
    end
    if !xml
        version = _psv_version(first(obs).source)
        all(x -> _psv_version(x.source) == version, obs) ||
            throw(ArgumentError("Cannot combine observations from different ADES PSV versions"))
    end
    fmt = xml ? ADESXMLFormat() : ADESPSVFormat()
    open(filename, "w") do file
        _write_optical_ades(file, fmt, obs)
    end
end

function _write_optical_ades(file, ::ADESXMLFormat, obs)
    write(file, "<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n")
    write(file, "<ades version=\"2017\">\n")
    for x in obs
        for s in eachsplit(x.source, '\n')
            write(file, "  ", s, "\n")
        end
    end
    write(file, "</ades>")
end

function _write_optical_ades(file, ::ADESPSVFormat, obs)
    previous = ""
    for x in obs
        header, row = rsplit(x.source, '\n'; limit = 2)
        # Sorting can interleave observations from different blocks. Repeat
        # the context and column names when they change, but not the version.
        if header != previous
            block = isempty(previous) ? header : replace(header, ADES_PSV_VERSION => "")
            println(file, block)
            previous = header
        end
        println(file, row)
    end
end
