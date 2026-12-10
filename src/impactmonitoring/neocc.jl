using AutoHashEquals, DataFrames
using NEOs: AbstractVirtualImpactor
import NEOs: date, sigma, semiwidth, stretching, impact_probability, impactenergy,
       palermoscale, torinoscale, isoutlov

const NEOCC_RISK_HEADER = """
    date             MJD        sigma   sigimp   dist +/- width  stretch     p_RE      Imp. en.    PS    TS
YYYY/MM/DD.ddd                                       (RE)          (RE)      (RE)        (MT)
------------------------------------------------------------------------------------------------------------
"""

const NEOCC_RISK_COLUMNS = [
    1:16, 17:29, 30:38, 39:47, 48:54, 59:64, 65:73,
    74:85, 86:94, 95:104, 105:108
]

struct RiskFileReader
    object::SubString
    impactors::Vector{SubString}
    notes::SubString
end

function RiskFileReader(text::AbstractString)
    if Sys.iswindows()
        # Windows uses \r\n as newline instead of \n
        text = replace(text, "\r\n" => '\n')
    end
    # Split file
    i1 = last(findfirst(r"-{108}", text))
    i2 = first(findfirst(r"Based on", text))
    header = view(text, 1:i1)
    body = view(text, i1+1:i2-1)
    notes = view(text, i2:length(text))
    # Parse object
    object = first(match(r"Object: (?<object>\w+)[\d\w\s]*\n", header))
    # Parse impactors
    impactors = split(body, '\n', keepempty = false)

    return RiskFileReader(object, impactors, notes)
end

"""
    NEOCCVirtualImpactor{T} <: AbstractVirtualImpactor{T}

An impacting condition in the NEOCC risk format.

# Fields

- `date::DateTime`: calendar date at which the impact take place [UTC].
- `mjd::T`: modified julian date at which the impact take place [UTC].
- `sigma::T`: approximate location of the VI representative along the LOV.
- `sigimp::T`: approximate location of the VI representative along the direction
    orthogonal to the LOV.
- `dist::T`: distance between the center of the Earth and the VI representative
    projected on the corresponding target plane [Earth radii].
- `width::T`: 1σ semi-width of the LOV, i.e. it indicates how thick is the LOV
    [Earth radii].
- `stretch::T`: 1σ semi-length of the LOV on the target plane [Earth radii].
- `ip::String`: impact probability.
- `energy::T`: kinetic energy released at the impact [MT of TNT equivalent].
- `ps::T`: palermo scale.
- `ts::Int`: torino scale.
- `source::String`: original record.
- `object::String`: asteroid designation.
- `notes::String`: additional information.

!!! reference
    The NEOCC risk format is described at:
    - https://neo.ssa.esa.int/objects/help
"""
@auto_hash_equals struct NEOCCVirtualImpactor{T} <: AbstractVirtualImpactor{T}
    date::DateTime
    mjd::T
    sigma::T
    sigimp::T
    dist::T
    width::T
    stretch::T
    ip::T
    energy::T
    ps::T
    ts::Int
    source::String
    object::String
    notes::String
end

date(x::NEOCCVirtualImpactor) = x.date
sigma(x::NEOCCVirtualImpactor) = x.sigma
semiwidth(x::NEOCCVirtualImpactor) = x.width
stretching(x::NEOCCVirtualImpactor) = x.stretch
impact_probability(x::NEOCCVirtualImpactor) = x.ip
impactenergy(x::NEOCCVirtualImpactor) = x.energy
palermoscale(x::NEOCCVirtualImpactor) = x.ps
torinoscale(x::NEOCCVirtualImpactor) = x.ts

isoutlov(x::NEOCCVirtualImpactor) = x.sigimp > 0

# Parsing

riskdefault(::Type{Int}) = 0
riskdefault(::Type{String}) = ""
riskdefault(::Type{DateTime}) = DateTime(2000, 1, 1)
riskdefault(::Type{T}) where {T <: Real} = T(NaN)

riskparse(_, ::Type{String}, x) = String(x)
function riskparse(_, ::Type{Int}, x)
    if occursin("n/a", x)
        return 0
    else
        parse(Int, x)
    end
end
function riskparse(_, ::Type{T}, x) where {T <: Real}
    if occursin("n/a", x)
        return T(NaN)
    else
        parse(T, x)
    end
end

function riskparse(_, ::Type{DateTime}, x)
    date = DateTime(view(x, 1:10), "yyyy-mm-dd")
    fraction = parse(Float64, view(x, 11:length(x)))
    return date + Microsecond(round(Int, fraction * 8.64e10))
end

NEOCCVirtualImpactor(r::DataFrameRow) = NEOCCVirtualImpactor{Float64}(
    r.date, r.mjd, r.sigma, r.sigimp, r.dist, r.width, r.stretch,
    r.ip, r.energy, r.ps, r.ts, r.source, r.object, r.notes
)

function parse_neocc_impactors(text::AbstractString)
    # File reader
    reader = RiskFileReader(text)
    L = length(reader.impactors)
    # Construct DataFrame
    R = NEOCCVirtualImpactor{Float64}
    names, types = fieldnames(R), fieldtypes(R)
    df = DataFrame([fill(riskdefault(fieldtype(R, name)), L) for name in names],
        collect(names))
    for (i, line) in enumerate(reader.impactors)
        xs = split(line, r"\s{3}", keepempty = false)
        splice!(xs, 5, split(xs[5], "+/-"))
        for (name, type, x) in zip(names, types, xs)
            df[i, name] = riskparse(name, type, strip(x))
        end
    end
    # Source string
    df.source = reader.impactors
    # Object and notes
    df.object .= reader.object
    df.notes .= reader.notes
    # Parse virtual impactors
    VIs = NEOCCVirtualImpactor.(eachrow(df))
    # Eliminate repeated entries
    unique!(VIs)
    # Sort by date
    sort!(VIs, by = date)

    return VIs
end

"""
    fetch_neocc_impactors(id, source)

Return the virtual impactors of minor body `id` in the risk format.
The `source` of the impactors can only be `NEOCC`.

!!! reference
    The NEOCC possible impacts API is described at:
    - https://neo.ssa.esa.int/computer-access
"""
function fetch_neocc_impactors(id::AbstractString, ::Type{NEOCC})
    # Get and parse HTTP response
    text = fetch_http_text(NEOCC; id = replace(id, " " => ""), format = "risk")
    # Parse virtual impactors
    VIs = parse_neocc_impactors(text)

    return VIs
end

# Read / write

"""
    read_neocc_impactors(filename)

Read from `filename` a vector of virtual impactors in the risk format.
"""
function read_neocc_impactors(filename::AbstractString)
    # Read file
    text = read(filename, String)
    # Parse virtual impactors
    VIs = parse_neocc_impactors(text)

    return VIs
end

"""
    write_neocc_impactors(VIs, filename)

Write `VIs` to `filename` in the risk format.
"""
function write_neocc_impactors(VIs::AbstractVector{NEOCCVirtualImpactor{T}},
                               filename::AbstractString) where {T <: Real}
    open(filename, "w") do file
        # File Header
        write(file, "Object: ", VIs[1].object, "\n\n")
        write(file, NEOCC_RISK_HEADER)
        # Virtual impactors
        for i in eachindex(VIs)
            write(file, VIs[i].source, '\n')
        end
        # Notes
        write(file, '\n', VIs[1].notes)
    end
end