struct MPC80FileReader
    optical::Vector{SubString}
end

function is_mpc80_two_liner(line::AbstractString)
    line[15] == 'S' && return true
    obscode = view(line, 78:80)
    return obscode == "247" || obscode == "270"
end

function MPC80FileReader(text::AbstractString)
    # Parse optical observations
    if Sys.iswindows()
        # Windows uses \r\n as newline instead of \n
        text = replace(text, "\r\n" => '\n')
    end
    text = replace(text, "\ufeff" => "", "\u200b" => "")
    isempty(text) || endswith(text, "\n") || (text = string(text, '\n'))
    N = count(==('\n'), text)
    L = length(text)
    optical = Vector{SubString{String}}(undef, N)
    a = 1
    for i in eachindex(optical)
        b = findnext('\n', text, a)
        optical[i] = view(text, a:b)
        if is_mpc80_two_liner(optical[i])
            c = findnext('\n', text, b+1)
            optical[i] = view(text, a:c)
            a = c + 1
        else
            a = b + 1
        end
        if a > L
            i < N && deleteat!(optical, i+1:N)
            break
        end
    end

    return MPC80FileReader(optical)
end

"""
    OpticalMPC80{T} <: AbstractOpticalAstrometry{T}

An optical astrometric observation in Minor Planet Center 80-column format.

# Fields

- `number::String`: packed minor body number.
- `desig::String`: packed provisional or temporary designation.
- `discovery::Char`: discovery asterisk.
- `note1::Char`: publishable note or a program code.
- `note2::Char`: J2000.0 conversion or observation technique flag.
- `date::DateTime`: date of observation.
- `ra::T`: observed right ascension [rad].
- `dec::T`: observed declination [rad].
- `info1::String`: additional information.
- `mag::T`: observed magnitude.
- `band::MagnitudeBandMPC{T}`: visual magnitude band.
- `catalogue::CatalogueMPC`: reference star catalogue.
- `info2::String`: additional information.
- `observatory::ObservatoryMPC{T}`: observatory.
- `source::String`: original record.

!!! reference
    The Minor Planet Center 80-column format is described at:
    - https://docs.minorplanetcenter.net/mpc-ops-docs/observations/mpc1992-format/
    and discussed thoroughly in pages 158-181 of:
    - https://doi.org/10.1016/j.icarus.2010.06.003
"""
@auto_hash_equals fields = (date, ra, dec, observatory) struct OpticalMPC80{T} <: AbstractOpticalAstrometry{T}
    number::String
    desig::String
    discovery::Char
    note1::Char
    note2::Char
    date::DateTime
    ra::T
    dec::T
    info1::String
    mag::T
    band::MagnitudeBandMPC{T}
    catalogue::CatalogueMPC
    info2::String
    observatory::ObservatoryMPC{T}
    source::String
    # Internal
    timeofday::TimeOfDay
end

# AbstractAstrometryObservation interface
date(x::OpticalMPC80) = x.date
band(x::OpticalMPC80) = x.band
observatory(x::OpticalMPC80) = x.observatory
catalogue(x::OpticalMPC80) = x.catalogue
rms(::OpticalMPC80{T}) where {T <: Real} = (one(T), one(T))
debias(::OpticalMPC80{T}) where {T <: Real} = (zero(T), zero(T))
corr(::OpticalMPC80{T}) where {T <: Real} = zero(T)

trackletid(x::OpticalMPC80) = ""

isdiscovery(x::OpticalMPC80) = x.discovery == '*'

isdeprecated(x::OpticalMPC80) = x.note2 in ('X', 'x')
isoutlier(x::OpticalMPC80) = isdeprecated(x)

function designation(x::OpticalMPC80)
    if isempty(x.number)
        des = 'I' ≤ x.desig[1] ≤ 'K' ? unpackdesig(x.desig) : x.desig
    elseif length(x.number) == 1 && isletter(first(x.number))
        # An unnumbered comet stores its orbit type in the number field.
        des = string(x.number, '/', unpackdesig(x.desig))
    else
        des = unpacknum(x.number)
    end
    return des
end

# Print method for OpticalMPC80
function show(io::IO, o::OpticalMPC80)
    id_str = designation(o)

    print(io, id_str, " α: ", @sprintf("%.5f", rad2deg(o.ra)), "° δ: ", @sprintf("%.5f",
        rad2deg(o.dec)), "° t: ", o.date, " obs: ", o.observatory.name)
end

# Parsing

mpc80parse(_, ::Type{String}, x) = String(x)
mpc80parse(_, ::Type{Char}, x) = isempty(x) ? ' ' : first(x)
mpc80parse(_, ::Type{CatalogueMPC}, x) = isempty(x) ? unknowncat() : search_catalogue_code(first(x))
mpc80parse(_, ::Type{ObservatoryMPC{T}}, x) where {T} = search_observatory_code(x)
mpc80parse(_, ::Type{MagnitudeBandMPC{T}}, x) where {T} = search_magnitude_band(x)

function mpc80parse(_, ::Type{DateTime}, x)
    date = DateTime(view(x, 1:10), "yyyy mm dd")
    fraction = parse(Float64, view(x, 11:length(x)))
    return date + Microsecond(round(Int, fraction * 8.64e10))
end

function mpc80parse(name, ::Type{T}, x) where {T <: Real}
    if name == :ra
        return hms2rad(x)
    elseif name == :dec
        return dms2rad(x)
    else
        return isempty(x) ? T(NaN) : parse(T, x)
    end
end

@eval begin
    function parse_optical_mpc80(text::AbstractString; eop::EOPIAU = EOP_IAU2000A)
        # File reader
        reader = MPC80FileReader(text)
        isempty(reader.optical) && return OpticalMPC80{Float64}[]
        # Main parse loop
        optical = Vector{OpticalMPC80{Float64}}(undef, length(reader.optical))
        for (i, line) in enumerate(reader.optical)
            $([:(
                $(name) = mpc80parse(
                    $(QuoteNode(name)),
                    $(fieldtype(OpticalMPC80{Float64}, name)),
                    strip(view(line, $idxs))
                )
            ) for (name, idxs) in zip(fieldnames(OpticalMPC80{Float64}), MPC80_OPTICAL_COLUMNS)
            if name ∉ (:source, :timeofday)]...)
            # Two line observations (skip observations with a 'x' note, e.g. 2010 BO127)
            if istwoliner(observatory) && note2 != 'x'
                subline = view(line, 82:162)
                I1, I2, I3 = isroving(observatory) ? (35:44, 46:55, 57:61) :
                    (35:45, 47:57, 59:69)
                if isoccultation(observatory) || issatellite(observatory)
                    frame = subline[33] == '1' ? "ICRF_KM" : "ICRF_AU"
                else
                    frame = observatory.frame
                end
                coords = SVector{3, Float64}(
                    parse(Float64, replace(view(subline, I1), " " => "")),
                    parse(Float64, replace(view(subline, I2), " " => "")),
                    parse(Float64, replace(view(subline, I3), " " => ""))
                )
                observatory = ObservatoryMPC(observatory; frame, coords)
            end
            # Source string
            source = string(line)
            # Time of day
            timeofday = TimeOfDay(observatory, date; eop)
            # Assemble observation
            optical[i] = OpticalMPC80{Float64}($(
                    [name for name in fieldnames(OpticalMPC80{Float64})]...
            ))
        end
        # Eliminate repeated entries
        unique!(optical)
        # Sort by date
        sort!(optical)

        return optical
    end
end

"""
    fetch_optical_mpc80(id, source; kwargs...)

Return the optical astrometry of minor body `id` in the Minor Planet Center
80-column format. The `source` of the observations can be either `MPC` or
`NEOCP`.

# Keyword arguments

- `eop::EOPIAU`: Earth Orientation Parameters (default: `EOP_IAU2000A`).

!!! reference
    The Minor Planet Center observations APIs are described at:
    - https://docs.minorplanetcenter.net/mpc-ops-docs/apis/get-obs/
    - https://docs.minorplanetcenter.net/mpc-ops-docs/apis/get-obs-neocp/
"""
function fetch_optical_mpc80(id::AbstractString, ::Type{MPC};
                             eop::EOPIAU = EOP_IAU2000A)
    # Get and parse HTTP response
    text = fetch_http_text(MPC; mode = 2, id = id, format = "OBS80")
    # Parse JSON
    dict = JSON.parse(text)
    # Parse observations
    optical = parse_optical_mpc80(dict[1]["OBS80"]; eop)

    return optical
end

function fetch_optical_mpc80(id::AbstractString, ::Type{NEOCP};
                             eop::EOPIAU = EOP_IAU2000A)
    # Get and parse HTTP response
    text = fetch_http_text(NEOCP; mode = 1, id = id, format = "OBS80")
    # Parse JSON
    dict = JSON.parse(text)
    # Parse observations
    optical = parse_optical_mpc80(dict[1]["OBS80"]; eop)

    return optical
end

# Read / write

"""
    read_optical_mpc80(filename; kwargs...)

Read from `filename` a vector of optical astrometry in the Minor Planet
Center 80-column format.

# Keyword arguments

- `eop::EOPIAU`: Earth Orientation Parameters (default: `EOP_IAU2000A`).
"""
function read_optical_mpc80(filename::AbstractString; eop::EOPIAU = EOP_IAU2000A)
    # Read file
    text = read(filename, String)
    # Parse observations
    optical = parse_optical_mpc80(text; eop)

    return optical
end

"""
    write_optical_mpc80(obs, filename)

Write `obs` to `filename` in the Minor Planet Center 80-column format.
"""
function write_optical_mpc80(obs::AbstractVector{OpticalMPC80{T}},
                             filename::AbstractString) where {T <: Real}
    open(filename, "w") do file
        for i in eachindex(obs)
            write(file, obs[i].source)
        end
    end
end
