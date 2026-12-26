using ArgParse, Distributed, Dates, Printf
using HTTP, JSON, DataFrames, CSV
@everywhere using NEOs
using NEOs: JD_J2000, μ_S, equatorial2ecliptic, KeplerianElements, meananomaly,
            argperi, longascnode, inclination, eccentricity, meanmotion, semimajoraxis

const NEOCP_ORBITS_HEADER = "Object   H     G    Epoch    M         Peri.      \
      Node       Incl.        e           n         a                     NObs \
      NOpp   Arc    r.m.s.       Orbit ID"

function parse_commandline(argv = ARGS)
    s = ArgParseSettings(add_version = true, version = "0.4")
    s.prog = "samplemov.jl"
    s.description = "Sample the manifold of variations (MOV) of a NEOCP object."
    s.epilog = "Example: julia -p 2 --project samplemov.jl -i P22hRXJ --refine --minimum"

    @add_arg_table! s begin
        # General parameters
        "--input", "-i"
            help = "Local ADES or MPC80 file / NEOCP designation"
            arg_type = String
        "--output", "-o"
            help = "Output file"
            arg_type = String
        "--trkids", "-t"
            help = "ADES tracklet IDs to include"
            arg_type = String
            nargs = '+'
        "--weights"
            help = "Optical weights: veres17 or source (reported with Veres17 fallback)"
            default = "veres17"
        # Manifold of variations parameters
        "--scale", "-s"
            help = "Horizontal scale (log / linear)"
            arg_type = String
            default = "log"
        "--Nx"
            help = "Number of points in x"
            arg_type = Int
            default = 100
        "--Ny"
            help = "Number of points in y"
            arg_type = Int
            default = 100
        "--maxchi"
            help = "χ value threshold"
            arg_type = Float64
            default = 5.0
        "--refine"
            help = "Refine the first grid"
            action = :store_true
        "--adaptive"
            help = "Refine along narrow range and range-rate correlations (implies --refine)"
            action = :store_true
        # Nominal orbits parameters
        "--minimum"
            help = "Find the orbit that minimizes the target function"
            action = :store_true
        "--penalty"
            help = "Find the orbit that minimizes the penalized target function"
            action = :store_true
        "--median"
            help = "Find the member nearest the weighted sky median one day after the anchor"
            action = :store_true
        # Third-party results parameters
        "--scout"
            help = "Fetch JPL Scout data and save it into a .csv file"
            action = :store_true
        "--neoscan"
            help = "Fetch NEODyS NEOScan data and save it into a .mov_sample file"
            action = :store_true
        "--neocp"
            help = "Fetch MPC NEOCP data and save it into a .orb file"
            action = :store_true
    end

    return parse_args(argv, s)
end

function fetch_scout_orbits(desig::AbstractString, write_output::Bool)
    uri = HTTP.URI(
        scheme = "https",
        host   = "ssd-api.jpl.nasa.gov",
        path   = "/scout.api",
        query  = "tdes=$desig&orbits=1"
    )
    response_scout = HTTP.get(string(uri))
    text_scout = String(response_scout.body)
    dict_scout = JSON.parse(text_scout)
    orbits_data = dict_scout["orbits"]["data"]
    rows = [collect(row) for row in orbits_data]
    orbits_fields = dict_scout["orbits"]["fields"]
    mat = vcat([permutedims(r) for r in rows]...)  # or hcat(rows...)' as another option
    df = DataFrame(mat, orbits_fields)
    println("• Fetched Scout data")
    if write_output
        CSV.write("$desig.csv", df)
        println("• Scout data saved to: $desig.csv")
        return ""
    else
        io = IOBuffer()
        CSV.write(io, df)
        return String(take!(io))
    end
end

function fetch_neoscan_orbits(desig::AbstractString, write_output::Bool)
    uri = HTTP.URI(
        scheme = "https",
        host   = "newton.spacedys.com",
        path   = "/neodys/NEOScan/scan_neocp/$desig/$desig.mov_sample"
    )
    response_neoscan = HTTP.get(string(uri))
    println("• Fetched NEOScan data")
    if write_output
        write("$desig.mov_sample", response_neoscan.body)
        println("• NEOScan data saved to: $(desig).mov_sample")
        return ""
    else
        return String(response_neoscan.body)
    end
end

function fetch_neocp_orbits(desig::AbstractString, write_output::Bool)
    url_neocp = "https://cgi.minorplanetcenter.net/cgi-bin/showobsorbs.cgi"
    data = Dict("Obj" => desig, "orb" => "y")
    response_neocp = HTTP.post(url_neocp, [], data)
    text = String(response_neocp.body)
    lines = split(text, '\n')[2:end-2]
    text = join(lines, '\n')
    println("• Fetched NEOCP data")
    if write_output
        write("$desig.orb", text)
        println("• NEOCP data saved to: $(desig).orb")
        return ""
    else
        return text
    end
end

"""
    samplemov(od, method [, params]; minimum, median, penalty, distributed)

Return the short-arc solution and the requested nominal selections.
Use `MOVSurface()` for the weighted sky median.
"""
function samplemov(od::ODProblem, method::ManifoldOfVariations, params = Parameters(method);
               minimum = false, median = false, penalty = false, distributed = nprocs() > 1)
    sol = distributed ? shortarcod(od, params, method; nchunks = nworkers(), mapchunks = pmap) :
                        shortarcod(od, params, method)
    info = diagnostics(sol)
    isempty(orbits(sol)) && error("No admissible fits: $(info.failures)")
    println("• Retained $(length(orbits(sol))) orbits at $(epoch(sol)) JD TDB")
    info.status == :partial && @warn "Partial MOV solution" info.failures info.warning info.missed_minimum

    choices = Pair{String,NEOs.NominalSelection}[]
    if minimum
        push!(choices, "NEOCPMinim" => selectnominal(sol, MinimumChiSquare()))
    end
    if penalty
        # Score the separate refit on the same observations as the grid.
        A = sol.payload.region
        p = Parameters(params; lspenalty = 0.05, bwdoffset = info.bwdoffset)
        NEOs.set_od_order(p)
        seed = argmin(x -> x.orbit.chi2, sol.payload.nodes)
        fit = mmov(od, A, seed.z[5], seed.z[6], p; scale = method.grid.scale)
        iszero(fit) && error("Penalized MMOV refit failed")
        state = collect(fit(epoch(sol) - JD_J2000))
        ctx = NEOs.ShortArcContext(od, p)
        _, _, res = propres(od, state, epoch(sol), p; idxs = info.mask)
        l = NEOs.loglikelihood(info.likelihood, res, ctx)
        isfinite(l) || error("Invalid penalized MMOV refit")
        sample = ShortArcOrbit(0, state, chi2(res), l)
        push!(choices, "NEOCPPenal" => NEOs.derivedselection(sol, sample; rule = :penalty))
    end
    if median
        anchor = info.anchor
        ctx = SelectionContext(params, observatory(anchor), date(anchor) + Day(1))
        choice = selectnominal(sol, NearestSkyMedian(), ctx)
        choice.status == :success || error("Sky median unavailable: $(choice.status)")
        push!(choices, "NEOCPMedia" => choice)
    end
    return sol, choices
end

function neocp_orbits_format(desig, optical, sol, choices, params)
    # Only the output copy is sorted. Keep a label for each requested decision,
    # even when two selectors choose the same member.
    samples = eltype(orbits(sol))[nominalorbit(choice) for (_, choice) in choices]
    ids = first.(choices)
    selected = Set(x.id for x in samples)
    variants = filter(x -> !(x.id in selected), orbits(sol))
    sort!(variants; by = x -> (x.chi2, x.id))
    append!(samples, variants)
    append!(ids, ["NEOCPV" * lpad(i, 4, '0') for i in eachindex(variants)])

    obs = view(optical, diagnostics(sol).mask)
    nobs = length(obs)
    arc = floor(Int, numberofdays(obs))
    jd = epoch(sol)
    T = typeof(jd)
    t = jd - JD_J2000
    sun = params.eph_su(t)
    G = params.slope
    t0, tf, _, bwdyears, fwdyears = NEOs._proprestimes(obs, jd, params)
    tlim = (t0 - params.bwdoffset, tf + params.fwdoffset) .- JD_J2000
    buffer = NEOs.PropagationBuffer(sol.dynamics, collect(first(samples).state), jd, tlim, params)
    covariance = fill(T(NaN), 6, 6)
    orbits_lines = Vector{String}(undef, length(samples) + 1)
    orbits_lines[1] = NEOCP_ORBITS_HEADER
    for (j, sample) in enumerate(samples)
        # Compute H at the observation times, with the same model as the fit.
        q = collect(sample.state)
        bwd = NEOs._propagate(sol.dynamics, q, jd, bwdyears, buffer, params)
        fwd = NEOs._propagate(sol.dynamics, q, jd, fwdyears, buffer, params)
        H, _ = absolutemagnitude(x -> bwdfwdeph(x, bwd, fwd, false, false), obs, params)
        elements = cartesian2keplerian(equatorial2ecliptic(q - sun), t + MJD2000)
        kep = KeplerianElements{T,T}(μ_S, t + MJD2000, :ecliptic, elements, covariance)
        M = meananomaly(kep)
        ω = mod(argperi(kep), 360)
        Ω = mod(longascnode(kep), 360)
        i = inclination(kep)
        e = eccentricity(kep)
        n = meanmotion(kep)
        a = semimajoraxis(kep)
        Q = sqrt(sample.chi2 / (2nobs))
        # Assemble line
        orbits_lines[j + 1] = string(
            rpad(desig, 8),
            rpad(@sprintf("%.1f", H), 6),
            rpad(@sprintf("%.2f", G), 6),
            ' ' ^ 6, # Epoch
            rpad(@sprintf("%9.5f", M), 11),
            rpad(@sprintf("%9.5f", ω), 11),
            rpad(@sprintf("%9.5f", Ω), 11),
            rpad(@sprintf("%9.5f", i), 11),
            rpad(@sprintf("%9.7f", e), 11),
            rpad(@sprintf("%10.8f", n), 11),
            rpad(@sprintf("%11.7f", a), 11),
            lpad(nobs, 19),
            "   1 ", # Number of oppositions
            lpad(string(arc, " days "), 10),
            rpad(@sprintf("%.2f", Q), 13),
            ids[j]
        )
    end
    return join(orbits_lines, '\n')
end

function samplemov(dict::AbstractDict; write_output::Bool = true, allow_files::Bool = true,
                   fetch = fetch_optical_ades)
    args = merge(parse_commandline(String[]), dict)
    input = args["input"]
    isnothing(input) && throw(ArgumentError("Expected an astrometry file or NEOCP designation"))
    localfile = allow_files && isfile(input)
    optical = localfile ? read_optical_astrometry(input) : fetch(input, NEOCP)
    isempty(optical) && throw(ArgumentError("No observations for $input"))
    # A follow-up tracklet can have a different trkSub from the NEOCP designation.
    desig = localfile ? designation(last(optical)) : input
    trkids = args["trkids"]
    isempty(trkids) || filter!(x -> trackletid(x) in trkids, optical)
    isempty(optical) && throw(ArgumentError("No observations match the requested tracklets"))
    println("• Input designation: $desig ($(length(optical)) observations)")

    weights = lowercase(args["weights"])
    weights in ("veres17", "source") || throw(ArgumentError("Unknown weights: $weights"))
    od = ODProblem(newtonian!, optical; weights = weights == "source" ? SourceWeights : Veres17)
    grid = MOVGrid(size = (args["Nx"], args["Ny"]), scale = Symbol(args["scale"]),
                   refine = args["refine"] || args["adaptive"], adaptive = args["adaptive"])
    measure = args["median"] ? MOVSurface() : ConfidenceSet()
    method = ManifoldOfVariations(; grid, measure, chi = args["maxchi"])
    params = Parameters(method)
    sol, choices = samplemov(od, method, params; minimum = args["minimum"],
                         penalty = args["penalty"], median = args["median"])
    result = neocp_orbits_format(desig, optical, sol, choices, params)
    if write_output
        output = something(args["output"], desig * ".neos")
        write(output, result)
        println("• Orbits saved to: ", output)
    end

    scout = args["scout"] ? fetch_scout_orbits(desig, write_output) : ""
    neoscan = args["neoscan"] ? fetch_neoscan_orbits(desig, write_output) : ""
    neocp = args["neocp"] ? fetch_neocp_orbits(desig, write_output) : ""
    return result, scout, neoscan, neocp
end

main(dict::AbstractDict = parse_commandline(); write_output::Bool = true) =
    samplemov(dict; write_output)

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
