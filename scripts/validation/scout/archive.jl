# One pass per invocation. Run under a separate flock for each source.
include("capture.jl")

function archiveproduct(root, id, key, files, meta)
    base = mkpath(joinpath(root, id))
    path = joinpath(base, key)
    isdir(path) && return path
    mktempdir(base; prefix="pending-") do tmp
        hashes = Dict{String,String}()
        for (name, bytes) in files
            open(pipeline(`gzip -n -c`, stdout=joinpath(tmp, name * ".gz")), "w") do io
                write(io, bytes)
            end
            hashes[name] = digest(bytes)
        end
        write(joinpath(tmp, "manifest.json"), JSON.json((; meta..., hashes, retrieved=now(UTC))))
        mv(tmp, path)
    end
    return path
end

function scoutproduct(root, entry; fetch=requestscout)
    id = entry.objectName
    occursin(r"^[a-zA-Z0-9_-]+$", id) || error("Invalid designation")
    identity(o) = (o.lastRun, string(o.nObs), string(o.arc))
    key = digest(JSON.json(identity(entry)))
    for dir in ("matched", "review")
        path = joinpath(root, dir, id, key)
        isfile(joinpath(path, "manifest.json")) && return path
    end
    query = Dict("tdes"=>id, "file"=>"mpc", "orbits"=>"1", "n-orbits"=>"1000")
    bytes = fetch(query)
    d = payload(bytes)
    identity(entry) == identity(d) || error("Scout revision changed")
    d.objectName == id || error("Scout designation changed")
    count = length(orbitids(d.orbits))
    obs = NEOs.parse_optical_mpc80(d.fileMPC)
    hours = Dates.value(maximum(date, obs) - minimum(date, obs)) / 3600000
    matched = length(obs) == parse(Int,string(d.nObs)) &&
              abs(hours - parse(Float64, string(d.arc))) <= 0.011
    rev = matched ? revision(bytes, id) :
          (; id, run=d.lastRun, n=length(obs), arc=d.arc, hash=fingerprint(d.fileMPC))
    files = Dict("scout.json"=>bytes, "observations.obs"=>d.fileMPC)
    meta = (; rev..., query, api=SCOUT, version=d.signature.version, count, matched,
            reported=d.nObs, hours,
            orbit_hash=digest(JSON.json(d.orbits)))
    return archiveproduct(joinpath(root, matched ? "matched" : "review"), id, key, files, meta)
end

function pollscout(root; fetch=requestscout, onlyid=nothing)
    summary = payload(fetch(Dict{String,String}()))
    parse(Int, string(summary.count)) == length(summary.data) || error("Incomplete summary")
    paths = String[]
    failed = 0
    for entry in summary.data
        isnothing(onlyid) || entry.objectName == onlyid || continue
        try
            push!(paths, scoutproduct(root, entry; fetch))
        catch e
            e isa InterruptException && rethrow()
            # Stop the pass on transport failures rather than retrying for every object.
            (e isa HTTP.Exceptions.HTTPError ||
             e isa ErrorException && startswith(e.msg, "Scout returned HTTP")) && rethrow()
            @warn "Scout snapshot not published" object=entry.objectName reason=typeof(e)
            failed += 1
        end
    end
    failed == 0 || error("Failed to archive $failed Scout products")
    return paths
end

function legacyproduct(root, id, orbits, trkids; fetch=NEOs.fetch_http_text)
    occursin(r"^[a-zA-Z0-9_-]+$", id) || error("Invalid designation")
    isempty(strip(orbits)) && error("Empty legacy orbit product")
    tags = sort!(unique(split(strip(trkids), r"[,;:|_+\s-]+")))
    all(t -> occursin(r"^[a-zA-Z0-9]{10,12}$", t), tags) || error("Invalid tracklet IDs")
    files = Dict("orbits.neocp"=>orbits, "trkids.txt"=>trkids)
    for fmt in ("XML", "OBS80")
        text = fetch(NEOs.NEOCP; mode=1, id, format=fmt)
        files[fmt == "XML" ? "observations.xml" : "observations.obs"] =
            only(JSON.parse(text))[fmt]
    end
    # The public readers remove duplicate observations. Check multiplicity
    # before comparing the two representations of this revision.
    xml = NEOs.OpticalADES{Float64}[]
    source = chopprefix(files["observations.xml"], '\ufeff')
    NEOs._parse_optical_ades!(xml, NEOs.ADESXMLFormat(), source,
                             NEOs.EOP_IAU2000A)
    sort!(xml)
    obs = NEOs.parse_optical_mpc80(files["observations.obs"])
    isempty(xml) && error("Missing ADES observations")
    # A legacy run may predate one of the two independent observation requests.
    direction(o) = NEOs.skyunit(rad2deg(NEOs.ra(o)), rad2deg(NEOs.dec(o)))
    hash = fingerprint(files["observations.obs"])
    matched = Set(NEOs.trackletid.(xml)) == Set(tags) && length(xml) == length(obs) &&
              allunique(xml) && fingerprint(join(x.source for x in obs)) == hash &&
              all(zip(xml,obs)) do (a,b)
                  observatory(a).code == observatory(b).code &&
                  abs(date(a)-date(b)) <= Second(1) &&
                  NEOs.skyangle(direction(a),direction(b)) < deg2rad(1/3600)
              end
    key = digest(JSON.json([digest(files[f]) for f in sort!(collect(keys(files)))]))
    meta = (; id, matched, hash, n=length(obs), tags, orbit_hash=digest(orbits))
    return archiveproduct(joinpath(root, matched ? "matched" : "review"), id, key, files, meta)
end

if abspath(PROGRAM_FILE) == @__FILE__
    if length(ARGS) in (2,3) && first(ARGS) == "scout"
        println(length(pollscout(ARGS[2]; onlyid=get(ARGS,3,nothing))), " Scout products")
    elseif length(ARGS) == 5 && first(ARGS) == "legacy"
        println(legacyproduct(ARGS[2], ARGS[3], read(ARGS[4],String), ARGS[5]))
    else
        error("Use scout DIR [DESIGNATION] or legacy DIR DESIGNATION FILE.neocp TRKIDS")
    end
end
