# The Gaia Archive returns positional rows in SELECT order. Keep the network
# request separate so the same field can be used for several plots.
struct GaiaDR3 <: AbstractAstrometrySource end

function get_http_response(::Type{GaiaDR3}; adql, connect_timeout = 30,
                           read_idle_timeout = 60, kwargs...)
    query = Dict("REQUEST" => "doQuery", "LANG" => "ADQL", "FORMAT" => "json",
                 "QUERY" => adql)
    return HTTP.get("https://gea.esac.esa.int/tap-server/tap/sync";
                    query, connect_timeout, read_idle_timeout, kwargs...)
end

function gaiafield(rows, center, radius, year)
    stars = @NamedTuple{source_id::Int64, ra::Float64, dec::Float64, mag::Float64,
                        has_motion::Bool}[]
    for (source_id, α, δ, pmra, pmdec, mag, ref_epoch) in rows
        v = skyunit(α, δ)
        has_motion = !isnothing(pmra) && !isnothing(pmdec)
        if has_motion
            # Gaia pmra is already mu_alpha * cos(delta) in mas/year.
            east = SVector(-sind(α), cosd(α), 0.)
            v = normalize(v + deg2rad((year - ref_epoch) / 3.6e6) *
                          (pmra * east + pmdec * cross(v, east)))
        end
        skyangle(v, center) <= deg2rad(radius) || continue
        ra = mod(atand(v[2], v[1]), 360)
        dec = atand(v[3], hypot(v[1], v[2]))
        push!(stars, (; source_id, ra, dec, mag, has_motion))
    end
    return stars
end

"""
    gaiastars(sky, [i]; radius = nothing, maglimit = 21, maxstars = 10000)
    gaiastars(ra, dec, radius, time; maglimit = 21, maxstars = 10000)

Query the Gaia DR3 archive at UTC `time` or at column `i` of a [`predictsky`](@ref)
result. Angles are in degrees. For sky predictions use a cone enclosing the
positive-mass samples, at least one arcminute in radius. For large fields
choose a smaller cone explicitly. The maximum radius is two degrees.

Return stars with `source_id`, `ra`, `dec`, G magnitude `mag` and `has_motion`.
Apply linear proper motion when available, otherwise retain the catalogue
position. The search allows 12 arcsec/year of motion from J2016.0. Parallax
and perspective acceleration are not included. Plotting makes no requests.
"""
function gaiastars(ra::Real, dec::Real, radius::Real, time::DateTime;
                   maglimit::Real = 21, maxstars::Int = 10000, kwargs...)
    isfinite(ra) && -90 <= dec <= 90 && 0 < radius <= 2 ||
        throw(ArgumentError("Invalid Gaia field; use a radius up to two degrees"))
    isfinite(maglimit) && 0 < maxstars <= 100000 ||
        throw(ArgumentError("Invalid Gaia query limits"))
    α, δ = mod(Float64(ra), 360), Float64(dec)
    year = 2000 + (datetime2julian(time) - JD_J2000) / 365.25
    r = Float64(radius) + 12 * abs(year - 2016) / 3600
    adql = """SELECT TOP $(maxstars+1) source_id, ra, dec, pmra, pmdec, phot_g_mean_mag, ref_epoch
              FROM gaiadr3.gaia_source WHERE phot_g_mean_mag <= $(Float64(maglimit))
              AND 1 = CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', $α, $δ, $r))"""
    rows = JSON.parse(fetch_http_text(GaiaDR3; adql, kwargs...))["data"]
    length(rows) <= maxstars ||
        throw(ArgumentError("Too many Gaia sources; reduce radius or magnitude limit"))
    return gaiafield(rows, skyunit(α, δ), radius, year)
end

function gaiastars(sky, i::Int = only(eachindex(sky.times)); radius = nothing, kwargs...)
    points = view(sky.data, :, i)
    idx = isnothing(sky.masses) ? eachindex(points) : findall(>(0), sky.masses)
    isempty(idx) && throw(ArgumentError("Empty field"))
    any(ismissing, view(points, idx)) && throw(ArgumentError("Incomplete sky prediction"))
    dirs = [skyunit(points[j].ra, points[j].dec) for j in idx]
    center = normalize(sum(dirs))
    if isnothing(radius)
        radius = max(1/60, maximum(v -> rad2deg(skyangle(center, v)), dirs))
    end
    return gaiastars(atand(center[2], center[1]), asind(clamp(center[3], -1, 1)),
                     radius, sky.times[i]; kwargs...)
end
