# Run from the repository root with julia --project=. See README.md.
using Dates, HTTP, JSON, NEOs, SHA

const SCOUT = "https://ssd-api.jpl.nasa.gov/scout.api"
const AGENT = "NEOs.jl-ScoutValidation/0.1 (+https://github.com/PerezHz/NEOs.jl/issues)"

function requestscout(query)
    for attempt in 1:3
        r = HTTP.get(SCOUT, ["User-Agent"=>AGENT]; query, retry=false,
                     status_exception=false, connect_timeout=15, read_idle_timeout=90)
        r.status == 200 && return String(r.body)
        r.status in (429, 502, 503, 504) && attempt < 3 ||
            error("Scout returned HTTP $(r.status)")
        sleep(max(10attempt, something(tryparse(Int, HTTP.header(r, "Retry-After", "")), 0)))
    end
end

function payload(text)
    d = JSON.parse(text)
    haskey(d, "error") && error("Scout: $(d.error)")
    d.signature.version == "1.3" || error("Unrecognized Scout API version")
    return d
end

digest(text) = bytes2hex(sha256(text))

# Sort whole records, not individual lines. Preserve duplicates and continuation lines.
function fingerprint(text)
    records = NEOs.MPC80FileReader(replace(text, "\r\n"=>"\n")).optical
    isempty(records) && error("No optical observations")
    return digest(join(sort(string.(records)), '\n'))
end

function revision(text, id)
    d = payload(text)
    d.objectName == id && !isempty(d.lastRun) || error("Wrong object or missing run")
    obs = NEOs.parse_optical_mpc80(d.fileMPC)
    length(obs) == parse(Int, string(d.nObs)) > 0 || error("Incomplete or repeated observations")
    fingerprint(join(x.source for x in obs)) == fingerprint(d.fileMPC) ||
        error("Observation round trip failed")
    return (; id, run=d.lastRun, n=length(obs), arc=get(d, "arc", nothing),
             hash=fingerprint(d.fileMPC),
             start=round(maximum(date, obs), Second))
end

function sampleids(cols, rows, required, count)
    all(in(cols), required) || error("Incomplete fields")
    0 < count == length(rows) <= 1000 && all(row -> length(row) == length(cols), rows) ||
        error("Incomplete sample table")
    length(unique(cols)) == length(cols) || error("Ambiguous table fields")
    j = findfirst(==("idx"), cols)
    values = Set{Int}()
    for i in findall(in(required), cols), row in rows
        x = tryparse(Float64, string(row[i]))
        !isnothing(x) && isfinite(x) || error("Invalid value for $(cols[i])")
        if i == j
            isinteger(x) || error("Invalid sample ID")
            push!(values, x)
        end
    end
    length(values) == count || error("Invalid sample IDs")
    return values
end

orbitids(o) = sampleids(o.fields, o.data, ("idx","qr","ec","inc","epoch","tp","om","w"),
                        parse(Int, string(o.count)))

function checkproduct(text, rev)
    d = payload(text)
    o = d.object
    (o.objectName, o.lastRun, parse(Int,string(o.nObs))) == (rev.id, rev.run, rev.n) ||
        error("Scout run changed during capture")
    get(o, "arc", rev.arc) == rev.arc || error("Scout arc changed during capture")
    skyfields = d["data-fields"]
    indices = orbitids(d.orbits)
    count = parse(Int,string(d["orbit-count"]))
    count == length(indices) || error("Inconsistent sample counts")
    times = DateTime[]
    for e in d.eph
        sampleids(skyfields, e.data, ("idx","ra","dec","rate","pa","neo","re","rs"), count) == indices ||
            error("Unmatched ephemeris samples")
        for x in (e.median.ra, e.median.dec, e["sigma-pos"])
            isfinite(parse(Float64, string(x))) || error("Invalid sky summary")
        end
        push!(times, DateTime(replace(e.time, ' '=>'T')))
    end
    times == [rev.start + Hour(h) for h in 1:24] || error("Unexpected forecast epochs")
    return d
end

function capture(root, id, distant; expected=nothing, fetch=requestscout)
    occursin(r"^[a-zA-Z0-9_-]+$", id) || throw(ArgumentError("Invalid designation"))
    occursin(r"^[a-zA-Z0-9]{3}$", distant) || throw(ArgumentError("Invalid site"))
    query = Dict("tdes"=>id, "file"=>"mpc")
    before = fetch(query)
    rev = revision(before, id)
    expected === nothing || rev.hash == fingerprint(expected) ||
        error("Scout does not match the requested MPC80 revision")
    source = payload(before).fileMPC
    site = observatory(first(NEOs.parse_optical_mpc80(source))).code
    occursin(r"^[a-zA-Z0-9]{3}$", site) || error("Invalid discovery station")
    sites = ["500", site, distant]
    length(unique(sites)) == 3 || error("Select a distinct comparison station")
    base = mkpath(joinpath(root, id))
    path = joinpath(base, replace(rev.run, r"[^0-9]"=>"") * "-" * rev.hash)
    if isdir(path)
        haskey(replay(path).products, distant) || error("Revision already captured for another site")
        return path
    end
    tmp = mktempdir(base; prefix="pending-", cleanup=false)
    write(joinpath(tmp, "before.json"), before)
    write(joinpath(tmp, "observations.obs"), source)
    queries = Dict{String,Any}()
    for station in sites
        q = Dict("tdes"=>id, "obs-code"=>station, "ranges"=>"1", "orbits"=>"1",
                 "n-orbits"=>"1000", "eph-step"=>"1h", "eph-start"=>string(rev.start+Hour(1)),
                 "eph-stop"=>string(rev.start+Hour(24)))
        bytes = fetch(q)
        queries[station] = q
        write(joinpath(tmp, "$station.json"), bytes)
        checkproduct(bytes, rev)
    end
    after = fetch(query)
    write(joinpath(tmp, "after.json"), after)
    revision(after, id) == rev || error("Scout input changed during capture")
    hashes = Dict(f=>digest(read(joinpath(tmp,f))) for f in readdir(tmp))
    write(joinpath(tmp, "manifest.json"), JSON.json((; rev..., sites, queries, hashes,
          api=SCOUT, version="1.3", retrieved=now(UTC), source="NASA/JPL CNEOS Scout")))
    # Only complete snapshots are published, and never over an earlier snapshot.
    mv(tmp, path)
    return path
end

function replay(path)
    m = JSON.parsefile(joinpath(path, "manifest.json"))
    length(unique(m.sites)) == length(m.sites) == 3 && first(m.sites) == "500" ||
        error("Invalid site list")
    for name in ("before.json", "after.json", "observations.obs", (s*".json" for s in m.sites)...)
        basename(name) == name || error("Invalid snapshot file")
        digest(read(joinpath(path,name))) == m.hashes[name] || error("Checksum failed: $name")
    end
    rev = revision(read(joinpath(path,"before.json"), String), m.id)
    rev == revision(read(joinpath(path,"after.json"), String), m.id) ||
        error("Mismatched snapshots")
    obs = read(joinpath(path,"observations.obs"), String)
    rev.hash == m.hash == fingerprint(obs) && rev.run == m.run && rev.n == m.n &&
        rev.start == DateTime(m.start) || error("Wrong revision")
    optical = NEOs.parse_optical_mpc80(obs)
    observatory(first(optical)).code == m.sites[2] || error("Incorrect discovery site")
    products = Dict(site=>checkproduct(read(joinpath(path,"$site.json"),String),rev)
                    for site in m.sites)
    return (; optical, products, rev)
end

if abspath(PROGRAM_FILE) == @__FILE__
    if length(ARGS) == 2 && first(ARGS) == "replay"
        println(replay(ARGS[2]).rev)
    elseif length(ARGS) == 4 && first(ARGS) == "capture"
        println(capture(ARGS[2:end]...))
    elseif ARGS == ["summary"]
        println(requestscout(Dict{String,String}()))
    else
        error("Use summary, capture DIR DESIGNATION DISTANT_SITE, or replay SNAPSHOT")
    end
end
