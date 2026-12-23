"""
    NEOCPObject{T} <: AbstractOpticalAstrometry{T}

An object listed in the Minor Planet Center NEO Confirmation Page.

# Fields

- `desig::String`: temporary designation.
- `score::T`: NEO desirability score.
- `date::DateTime`: discovery date.
- `ra::T`: right ascension [rad].
- `dec::T`: declination [rad].
- `V::T`: rough current magnitude.
- `updated::String`: last update.
- `nobs::Int`: number of observations.
- `arc::T`: arc length [days].
- `H::T`: nominal absolute magnitude.
- `notseen::T`: days since last observation.
- `source::String`: original record.

!!! reference
    The Minor Planet Center Confirmation Page is available at:
    - https://www.minorplanetcenter.net/iau/NEO/toconfirm_tabular.html
"""
@auto_hash_equals fields = (date, ra, dec) struct NEOCPObject{T} <: AbstractOpticalAstrometry{T}
    desig::String
    score::T
    date::DateTime
    ra::T
    dec::T
    V::T
    updated::String
    nobs::Int
    arc::T
    H::T
    notseen::T
    source::String
end

# AbstractAstrometryObservation interface
date(x::NEOCPObject) = x.date
observatory(::NEOCPObject{T}) where {T} = unknownobs(T)
catalogue(::NEOCPObject) = unknowncat()
mag(x::NEOCPObject) = x.V
band(x::NEOCPObject) = ' '
rms(::NEOCPObject{T}) where {T <: Real} = (T(NaN), T(NaN))
debias(::NEOCPObject{T}) where {T <: Real} = (T(NaN), T(NaN))
corr(::NEOCPObject{T}) where {T <: Real} = T(NaN)

trackletid(x::NEOCPObject) = ""

# Print method for NEOCPObject
function show(io::IO, x::NEOCPObject)
    print(io, x.desig, " α: ", @sprintf("%.5f", rad2deg(x.ra)), "° δ: ",
        @sprintf("%.5f", rad2deg(x.dec)), "° t: ", x.date)
end

# Parsing

neocpparse(_, ::Type{String}, x) = String(x)

neocpparse(_, ::Type{Int}, x) = parse(Int, x)

function neocpparse(_, ::Type{DateTime}, x)
    date = DateTime(view(x, 1:10), "yyyy mm dd")
    fraction = parse(Float64, view(x, 11:length(x)))
    return date + Microsecond(round(Int, fraction * 8.64e10))
end

function neocpparse(name, ::Type{T}, x) where {T <: Real}
    y = isempty(x) ? T(NaN) : parse(T, x)
    if name == :ra
        y = deg2rad(y * 15)
    elseif name == :dec
        y = deg2rad(y)
    end
    return y
end

@eval begin
    function parse_neocp_objects(text::AbstractString)
        # Parse lines
        lines = split(replace(text, "\r\n" => "\n"), '\n', keepempty = false)
        cols = copy(NEOCP_OBJECT_COLUMNS)
        width = last(cols[end])
        date_start = first(cols[3])
        arc_cols, H_cols = cols[end-2], cols[end-1]
        filter!(x -> length(x) >= width && isdigit(x[date_start]), lines)
        isempty(lines) && return NEOCPObject{Float64}[]
        # Main parse loop
        objects = Vector{NEOCPObject{Float64}}(undef, length(lines))
        for (i, line) in enumerate(lines)
            # Only digits extending the arc shift H. The last field can also
            # be wider than usual, or the record may have trailing spaces.
            extra = 0
            while extra < length(line) - width && isdigit(line[last(arc_cols) + extra + 1])
                extra += 1
            end
            cols[end-2] = first(arc_cols):(last(arc_cols) + extra)
            cols[end-1] = H_cols .+ extra
            cols[end] = (last(H_cols) + extra + 1):lastindex(line)
            $([:(
                $(name) = neocpparse(
                    $(QuoteNode(name)),
                    $(fieldtype(NEOCPObject{Float64}, name)),
                    strip(view(line, cols[$j]))
                )
            ) for (j, name) in enumerate(fieldnames(NEOCPObject{Float64}))
            if name != :source]...)
            # Source string
            source = string(line)
            # Assemble object
            objects[i] = NEOCPObject{Float64}($(
                [name for name in fieldnames(NEOCPObject{Float64})]...
            ))
        end
        # Eliminate repeated entries
        unique!(objects)
        # Sort by date
        sort!(objects)

        return objects
    end
end

"""
    fetch_neocp_objects()

Return the current objects listed in the Minor Planet Center
NEO Confirmation Page.

!!! reference
    The Minor Planet Center Confirmation Page is available at:
    - https://www.minorplanetcenter.net/iau/NEO/toconfirm_tabular.html
"""
function fetch_neocp_objects()
    # Get and parse HTTP response
    text = fetch_http_text(NEOCP; mode = 0)
    # Parse objects
    objects = parse_neocp_objects(text)

    return objects
end

# Read / write

"""
    read_neocp_objects(filename)

Read from `filename` a vector of objects listed in the Minor
Planet Center NEO Confirmation Page.
"""
function read_neocp_objects(filename::AbstractString)
    # Read file
    text = read(filename, String)
    # Parse observations
    objects = parse_neocp_objects(text)

    return objects
end

"""
    write_neocp_objects(objs, filename)

Write a vector of objects listed in the Minor Planet Center
NEO Confirmation Page `objs` to `filename`.
"""
function write_neocp_objects(obs::AbstractVector{NEOCPObject{T}},
                             filename::AbstractString) where {T <: Real}
    open(filename, "w") do file
        for i in eachindex(obs)
            write(file, obs[i].source, '\n')
        end
    end
end
