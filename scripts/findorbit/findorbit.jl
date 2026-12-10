using ArgParse
using NEOs, PlanetaryEphemeris, JLD2, Dates, LinearAlgebra, Statistics, Printf
using NEOs: AbstractOpticalAstrometry, AbstractOpticalVector, AbstractApparitionVector,
            OpticalADES, OpticalMPC80, AbstractOrbit, log10chi, opticalindices

function parse_commandline(args = ARGS)
    s = ArgParseSettings()

    # Program name (for usage & help screen)
    s.prog = "findorbit.jl"
    # Desciption (for help screen)
    s.description = "Find an orbit from a set of optical astrometry"

    s.epilog = """
        Example:\n
        \n
        julia -t 5 --project findorbit.jl -i 2024YR4\n
        julia -t 5 --project findorbit.jl -i obs.obs -o obs.jld2\n
        \n
    """

    @add_arg_table! s begin
        "--input", "-i"
            help = "local astrometry file or designation/NEOCP identifiers joined by = (quote combinations)"
            arg_type = String
        "--output", "-o"
            help = "output .jld2 file"
            arg_type = String
        "--save-obs"
            help = "save combined observations before fitting, without overwriting; .xml selects ADES and .obs selects MPC80 when fetching with --format auto"
            arg_type = String
        "--format", "-f"
            help = "input/fetch format: auto, ades, mpc80, or obs80; saved observations use the same format"
            arg_type = String
            default = "auto"
        "--obs-sigma"
            help = "override an observatory's base astrometric 1-sigma uncertainty in arcsec, e.g. X05=0.1; may be repeated"
            arg_type = String
            action = :append_arg
            default = String[]
        "--epoch", "-e"
            help = "solution epoch as a Julian Date in the TDB time scale"
            arg_type = Float64
        "--gap-days", "-g"
            help = "maximum gap in days used to split observations into apparitions"
            arg_type = Int
            default = 15
        "--nongravs"
            help = "use nongravs! with A2 for the final refinement"
            action = :store_true
        "--srp-nongravs"
            help = "use nongravs! with A1 (solar radiation pressure) for the final refinement"
            action = :store_true
        "--cometary-nongravs"
            help = "use nongravs! with A1, A2 and A3 plus the standard Marsden water-ice radial law for the final refinement"
            action = :store_true
        "--exclude-fit", "-x"
            help = "comma-separated 1-based input file line numbers/ranges to exclude from the fit but keep in the saved orbit residuals, e.g. 1,4,10-12"
            arg_type = String
            default = ""
        "--no-mags-res"
            help = "do not print magnitude residuals in the final residual table"
            action = :store_true
        "--no-track-res"
            help = "do not print along-track and cross-track residuals in the final residual table"
            action = :store_true
        "--force-all-fit"
            help = "keep the final refinement that fits every non-manually-excluded observation, even if its RMS is worse than the linked seed"
            action = :store_true
        "--max-rej-perc"
            help = "maximum percentage of observations that automatic outlier rejection may reject (0 to 100)"
            arg_type = Float64
            default = 33.3
        "--all-seeds"
            help = "try seeds from every apparition instead of stopping after a satisfactory reference-arc fit has tested the remaining data"
            action = :store_true
        "--max-tracklet-rms-factor"
            help = "allowed reference-tracklet RMS factor; also limits changes in mean residuals"
            arg_type = Float64
            default = 1.5
        "--max-tracklet-shift-arcsec"
            help = "additional allowance in arcsec for reference-tracklet RMS and mean-residual changes"
            arg_type = Float64
            default = 0.2
        "--max-rms-jump-factor"
            help = "maximum allowed RMS increase factor when accepting a linked/refined orbit"
            arg_type = Float64
            default = 1.5
        "--max-rms-jump-arcsec"
            help = "minimum candidate RMS in arcsec before the RMS jump guard rejects a linked/refined orbit"
            arg_type = Float64
            default = 0.5
        "--ephem-days"
            help = "post-fit ephemeris horizon in days after the latest observation; 0 disables it"
            arg_type = Float64
            default = 0.0
        "--ephem-step"
            help = "post-fit ephemeris step in days"
            arg_type = Float64
            default = 1.0
        "--ephem-obscode"
            help = "MPC observatory code for the post-fit ephemeris"
            arg_type = String
            default = "500"
    end

    return parse_args(args, s)
end

const SingleApparitionOrbit{O <: AbstractOpticalVector{Float64}} =
    LeastSquaresOrbit{typeof(newtonian!), Float64, Float64, O, Nothing, Nothing}

const MultipleApparitionOrbit{O <: AbstractOpticalVector{Float64}} =
    LeastSquaresOrbit{typeof(gravityonly!), Float64, Float64, O, Nothing, Nothing}

const A2_NONGRAV_SCALINGS = (1E-14, 0.0, 0.0)
const SRP_NONGRAV_SCALINGS = (0.0, 1E-8, 0.0)
const COMETARY_NONGRAV_SCALINGS = (1E-8, 1E-8, 1E-8)
const COMETARY_MARSDEN_RADIAL = (0.111262, 2.808, 2.15, 5.093, 4.6142)
const JUPITER_SEMIMAJOR_AXIS_AU = 5.20336301
const C3_AUDAY2_TO_KMSEC2 = (au / daysec)^2
const MAX_RMS_REGRESSION_FACTOR = 1.5
const MAX_RMS_REGRESSION_ARCSEC = 0.5
const MAX_ACCEPTABLE_NRMS = 10.0
const MOON_EPH = NEOs.selecteph(NEOs.sseph, NEOs.mo)

"""
    loadorbitastrometry(input; format="auto", save_obs=nothing, exclude_fit="")

Read one local file, or fetch designations and current NEOCP identifiers supplied
as a vector or a string joined by `=`. Resolve designations with the MPC identifier
API and check unmatched identifiers against the current NEOCP list. Fetch aliases
of the same object only once. Keep each input's observations for reporting, then
combine, remove repeated observations and sort using the package's usual rules.

With `format="auto"`, remote data use ADES unless `save_obs` ends in `.obs`,
`.obs80` or `.mpc80`. Local files are detected by their contents. Save the combined
data before fitting, in the same format, without overwriting an existing file.
No format conversion is performed. File-line exclusions require a local MPC80 file.
"""
function loadorbitastrometry(input::Union{AbstractString, AbstractVector{<:AbstractString}};
        format::AbstractString = "auto", save_obs::Union{Nothing, AbstractString} = nothing,
        exclude_fit::AbstractString = "")
    fmt = NEOs._normalize_optical_astrometry_format(format)
    local_input = input isa AbstractString && isfile(input)
    if !local_input && !isempty(strip(exclude_fit))
        throw(ArgumentError("--exclude-fit requires a local MPC80 file; fetch with " *
                            "--save-obs combined.obs first, then rerun -i combined.obs -x ..."))
    end
    saved_fmt = :auto
    if !isnothing(save_obs)
        isempty(strip(save_obs)) && throw(ArgumentError("--save-obs needs a filename"))
        (ispath(save_obs) || islink(save_obs)) && throw(ArgumentError(
            "Observation output already exists: $save_obs"))
        isdir(dirname(abspath(save_obs))) || throw(ArgumentError(
            "Observation output directory does not exist: $(dirname(abspath(save_obs)))"))
        ext = lowercase(splitext(save_obs)[2])
        saved_fmt = ext == ".xml" ? :ades : ext in (".obs", ".obs80", ".mpc80") ? :mpc80 : :auto
        fmt == :auto && saved_fmt == :auto && throw(ArgumentError(
            "Use .xml or .obs for --save-obs, or select --format explicitly"))
        fmt != :auto && saved_fmt != :auto && fmt != saved_fmt && throw(ArgumentError(
            "--format $format conflicts with observation output filename $save_obs"))
    end
    if local_input
        optical = read_optical_astrometry(input; format = fmt)
        fmt = Symbol(NEOs.astrometry_format(optical))
        sources = [String(input) => copy(optical)]
    else
        # Check a literal filename before splitting so existing names may contain = or +.
        ids = input isa AbstractString ? String.(strip.(split(input, '='; keepempty = true))) :
                                        String.(strip.(input))
        !isempty(ids) && all(!isempty, ids) || throw(ArgumentError(
            "At least one non-empty input identifier is required"))
        for id in ids
            # A missing file must not silently become an MPC designation query.
            if ispath(id) || any(prefix -> startswith(id, prefix), ("/", "./", "../", "~/")) ||
               lowercase(splitext(id)[2]) in (".obs", ".obs80", ".mpc80", ".xml", ".txt", ".ades", ".psv")
                throw(ArgumentError("Input astrometry file not found or not supplied alone: $id"))
            end
            occursin('+', id) && throw(ArgumentError("Use =, not +, to combine input identifiers"))
        end
        unique!(ids)
        fmt = fmt == :auto ? (saved_fmt == :auto ? :ades : saved_fmt) : fmt
        optical = fmt == :ades ? OpticalADES{Float64}[] : OpticalMPC80{Float64}[]
        sources = Pair{String, typeof(optical)}[]
        println("• Resolving input identifiers: ", join(ids, ", "))
        information = Dict{String, Any}()
        for batch in Iterators.partition(ids, 100)
            merge!(information, fetch_designation_information(collect(batch)))
        end
        neocp_ids = nothing
        fetched = Dict{Tuple{DataType, String}, typeof(optical)}()
        for id in ids
            info = get(information, id, nothing)
            found = info isa AbstractDict ? get(info, "found", nothing) : nothing
            found isa Integer && found >= 0 || error("Invalid MPC identifier response for $id")
            found > 1 && throw(ArgumentError("Ambiguous MPC identifier: $id; use an exact designation"))
            if found == 1
                source = MPC
                canonical = get(info, "iau_designation", nothing)
                canonical isa AbstractString && !isempty(strip(canonical)) ||
                    error("MPC identifier response has no designation for $id")
            else
                if isnothing(neocp_ids)
                    neocp_ids = Set(obj.desig for obj in fetch_neocp_objects())
                end
                id in neocp_ids || throw(ArgumentError(
                    "No MPC designation or current NEOCP object found for $id"))
                source, canonical = NEOCP, id
            end
            key = (source, String(canonical))
            if haskey(fetched, key)
                println("• ", id, " resolves to ", canonical, "; reusing fetched observations")
            else
                println("• Fetching ", id, " from ", source, " (", canonical, ")")
                obs = fmt == :ades ? fetch_optical_ades(canonical, source) :
                                    fetch_optical_mpc80(canonical, source)
                isempty(obs) && throw(ArgumentError("No optical observations returned for $id from $source"))
                fetched[key] = obs
                append!(optical, obs)
            end
            push!(sources, id => fetched[key])
            println("• ", id, ": ", length(fetched[key]), " observations loaded")
        end
    end
    saved_fmt != :auto && fmt != saved_fmt && throw(ArgumentError(
        "Input observations are $fmt, but $save_obs requests $saved_fmt; format conversion is not supported"))
    fmt != :mpc80 && !isempty(strip(exclude_fit)) && throw(ArgumentError(
        "--exclude-fit file line numbers are supported for local MPC80/OBS80 files only"))
    nloaded = length(optical)
    sort!(unique!(optical))
    length(optical) < nloaded && println("• Removed ", nloaded - length(optical), " repeated observations")
    isempty(optical) && throw(ArgumentError("No optical observations loaded"))
    if !isnothing(save_obs)
        # Publish a complete file only after every input loaded successfully.
        # A file created at the destination in the meantime must not be overwritten.
        mktemp(dirname(abspath(save_obs))) do path, io
            close(io)
            fmt == :ades ? write_optical_ades(optical, path) : write_optical_mpc80(optical, path)
            mv(path, save_obs; force = false)
        end
        println("• Observations saved to: ", save_obs)
    end
    return (; optical, format = String(fmt), sources)
end

function parseexcludedindices(spec::AbstractString, n::Int;
                              unit::AbstractString = "indices")
    idxs = Int[]
    for rawtoken in split(strip(spec), ',')
        token = replace(strip(rawtoken), ':' => '-')
        isempty(token) && continue
        bounds = split(token, '-')
        if length(bounds) == 1
            push!(idxs, parse(Int, strip(only(bounds))))
        elseif length(bounds) == 2
            firstidx, lastidx = parse.(Int, strip.(bounds))
            firstidx <= lastidx || throw(ArgumentError(
                "Invalid --exclude-fit range: $token"
            ))
            append!(idxs, firstidx:lastidx)
        else
            throw(ArgumentError("Invalid --exclude-fit token: $token"))
        end
    end
    sort!(unique!(idxs))
    if any(i -> i < 1 || i > n, idxs)
        throw(ArgumentError("--exclude-fit $unit must be between 1 and $n"))
    elseif length(idxs) == n && n > 0
        throw(ArgumentError("--exclude-fit cannot exclude every observation"))
    end
    return idxs
end

function ismpc80twolinerline(line::AbstractString)
    length(line) >= 15 && line[15] == 'S' && return true
    length(line) >= 80 || return false
    obscode = view(line, 78:80)
    return obscode == "247" || obscode == "270"
end

function mpc80filerecords(filename::AbstractString)
    lines = readlines(filename)
    records = Dict{Int, String}()
    i = 1
    while i <= length(lines)
        line = lines[i]
        if isempty(strip(line))
            i += 1
        elseif ismpc80twolinerline(line)
            i < length(lines) || throw(ArgumentError(string(
                "MPC80 two-line observation starts at input file line $i, ",
                "but the second line is missing"
            )))
            record = string(line, '\n', lines[i+1], '\n')
            records[i] = record
            records[i+1] = record
            i += 2
        else
            records[i] = string(line, '\n')
            i += 1
        end
    end
    return records, length(lines)
end

function parsempc80record(record::AbstractString, linenumber::Int)
    optical = NEOs.parse_optical_mpc80(record)
    length(optical) == 1 || throw(ArgumentError(
        "Input file line $linenumber does not map to exactly one MPC80 observation"
    ))
    return only(optical)
end

function lineexcludedindices(spec::AbstractString, input::AbstractString,
                             optical::AbstractOpticalVector, format::AbstractString)
    isempty(strip(spec)) && return Int[]
    isfile(input) || throw(ArgumentError(
        "--exclude-fit uses input file line numbers and requires a local astrometry file"
    ))
    format == "mpc80" || throw(ArgumentError(
        "--exclude-fit file line numbers are currently supported for MPC80/OBS80 files only"
    ))
    records, nlines = mpc80filerecords(input)
    linenumbers = parseexcludedindices(spec, nlines; unit = "file line numbers")
    badlines = [line for line in linenumbers if !haskey(records, line)]
    isempty(badlines) || throw(ArgumentError(string(
        "--exclude-fit line(s) do not contain MPC80 optical astrometry: ",
        join(badlines, ",")
    )))
    requested = [line => parsempc80record(records[line], line) for line in linenumbers]
    excluded = Int[]
    ignored = Int[]
    for (line, obs) in requested
        idx = findfirst(==(obs), optical)
        if isnothing(idx)
            push!(ignored, line)
        else
            push!(excluded, idx)
        end
    end
    sort!(unique!(excluded))
    if length(excluded) == length(optical) && !isempty(optical)
        throw(ArgumentError("--exclude-fit cannot exclude every observation"))
    elseif !isempty(ignored)
        println("• Ignored ", length(ignored), " --exclude-fit file line(s) that ",
                "are not present after parsing/filtering: ", join(ignored, ","))
    end
    return excluded
end

function includedindices(n::Int, excluded::AbstractVector{Int})
    excludedset = Set(excluded)
    return [i for i in 1:n if !(i in excludedset)]
end

function parseobssigmas(specs::AbstractVector{<:AbstractString})
    overrides = Dict{String, Float64}()
    for spec in specs, rawtoken in split(spec, ',')
        token = strip(rawtoken)
        isempty(token) && continue
        parts = split(token, '='; limit = 2)
        length(parts) == 2 || throw(ArgumentError(
            "Invalid --obs-sigma value '$token'; expected CODE=ARCSEC"
        ))
        code = uppercase(strip(first(parts)))
        ncodeunits(code) == 3 || throw(ArgumentError(
            "Invalid --obs-sigma observatory code '$code'; expected three characters"
        ))
        sigma = tryparse(Float64, strip(last(parts)))
        isnothing(sigma) && throw(ArgumentError(
            "Invalid --obs-sigma uncertainty in '$token'"
        ))
        isfinite(sigma) && sigma > 0 || throw(ArgumentError(
            "--obs-sigma uncertainties must be finite and positive"
        ))
        haskey(overrides, code) && throw(ArgumentError(
            "Duplicate --obs-sigma override for observatory $code"
        ))
        overrides[code] = sigma
    end
    return overrides
end

function applyobssigmas!(od::ODProblem, overrides::Dict{String, Float64})
    isempty(overrides) && return od
    optical = NEOs.optical(od)
    relaxation = NEOs.rexveres17(optical)
    for i in eachindex(optical)
        code = observatory(optical[i]).code
        haskey(overrides, code) || continue
        sigma = overrides[code] * relaxation[i]
        od.weights.weights[i] = (inv(sigma), inv(sigma))
    end
    return od
end

function overriddenod(dynamics, optical, overrides::Dict{String, Float64})
    od = ODProblem(dynamics, optical, weights = Veres17, debias = Eggl20)
    return applyobssigmas!(od, overrides)
end

function updateoverriddenod!(od::ODProblem, optical,
                             overrides::Dict{String, Float64})
    NEOs.update!(od, optical)
    return applyobssigmas!(od, overrides)
end

apparitionrank(x) = (noptical(x) >= 5, noptical(x), numberofdays(x))

computationtime(x::DateTime, y::DateTime) = @sprintf("%.2f", (y - x).value / 60_000)

printitle(s::AbstractString, d::AbstractString) = println(d ^ length(s),
          '\n', s, '\n', d ^ length(s))

isodvalid(od::ODProblem, orbit::LeastSquaresOrbit, params::Parameters) =
        noptical(od) == noptical(orbit) && critical_value(orbit) < params.significance &&
        all(!isnan, sigmas(orbit))

"""
    hasvalidcovariance(orbit)

Check that an orbit has a finite, positive-definite covariance matrix. Finite
individual uncertainties alone do not ensure valid uncertainties after propagation.
"""
function hasvalidcovariance(orbit::LeastSquaresOrbit)
    covariance = NEOs.covariance(orbit)
    return !isempty(covariance) && all(isfinite, covariance) &&
           isposdef(Symmetric(covariance))
end

function isrmsregression(previous::LeastSquaresOrbit, candidate::LeastSquaresOrbit;
                         max_factor::Real = MAX_RMS_REGRESSION_FACTOR,
                         max_arcsec::Real = MAX_RMS_REGRESSION_ARCSEC)
    previous_rms, candidate_rms = NEOs.opticalrms(previous), NEOs.opticalrms(candidate)
    return isfinite(previous_rms) && isfinite(candidate_rms) &&
           candidate_rms > max_arcsec &&
           candidate_rms > max_factor * previous_rms
end

function printrmsregression(label::AbstractString, previous::LeastSquaresOrbit,
                            candidate::LeastSquaresOrbit)
    @printf("• %s rejected: RMS would increase from %.6f to %.6f arcsec\n",
            label, NEOs.opticalrms(previous), NEOs.opticalrms(candidate))
    return nothing
end

"""
    istrackletregression(reference, candidate; max_factor=1.5, max_arcsec=0.2,
                        full_arc=false, χ2_rej=9.21)

Check whether a candidate worsens the reference orbit's fitted tracklets. Compare
unweighted RMS and the change in mean RA/Dec residuals on the same observations,
including those the candidate flags as outliers. Missing or non-finite residuals
fail the check. The RMS allowance is `max_factor * reference_rms + max_arcsec`;
the mean-residual shift allowance is `(max_factor - 1) * reference_rms + max_arcsec`.
For a validated full-arc fit, a mean shift may exceed this allowance when all
protected observations remain fitted and both their normalized residuals and
residual changes have RMS at most one. This uses their assigned uncertainties,
not the scatter of a short-arc fit, and does not relax the unweighted RMS limit.
For singleton tracklets only, the full-arc normalized allowance is instead
`sqrt(χ2_rej / 2)`, using the observation rejection threshold for both residuals
and their changes. A singleton does not provide a measure of tracklet scatter.
This checks acceptance of a fit without changing observation weights.
"""
function istrackletregression(reference::LeastSquaresOrbit, candidate::LeastSquaresOrbit;
                              max_factor::Real = 1.5, max_arcsec::Real = 0.2,
                              full_arc::Bool = false, χ2_rej::Real = 9.21)
    indices = indexin(reference.optical, candidate.optical)
    # A partial JTLS orbit can retain tracklet indices from its larger ODProblem.
    # Group the fitted vector so indices refer to the residuals being compared.
    for trk in reduce_tracklets(reference.optical)
        idxs = filter(i -> !isoutlier(reference.ores[i]), opticalindices(trk))
        isempty(idxs) && continue
        if any(i -> isnothing(indices[i]), idxs)
            println("• Reference tracklet missing from candidate: ", date(trk),
                    " ", observatory(trk).code)
            return true
        end
        before = residualarcsec.(reference.ores[idxs])
        after = [residualarcsec(candidate.ores[indices[i]]) for i in idxs]
        rms_before = sqrt(sum(x^2 + y^2 for (x, y) in before) / (2length(idxs)))
        rms_after = sqrt(sum(x^2 + y^2 for (x, y) in after) / (2length(idxs)))
        shift = hypot(mean(first, after) - mean(first, before),
                      mean(last, after) - mean(last, before))
        shifted = shift > (max_factor - 1) * rms_before + max_arcsec
        if shifted && full_arc
            # A small seed scatter need not imply equally small absolute errors.
            # Include every protected residual, even if the candidate rejects it.
            residuals = [candidate.ores[indices[i]] for i in idxs]
            normalized_rms = sqrt(sum(ra(res)^2 + dec(res)^2 for res in residuals) /
                                  (2length(idxs)))
            normalized_change = sqrt(sum(
                ((after[k][1] - before[k][1]) * wra(residuals[k]))^2 +
                ((after[k][2] - before[k][2]) * wdec(residuals[k]))^2
                for k in eachindex(idxs)) / (2length(idxs)))
            # Only an actual singleton gets the observation-level allowance;
            # rejecting other measurements must not turn a tracklet into one.
            allowance = nobs(trk) == 1 ? sqrt(χ2_rej / 2) : 1
            shifted = !(all(!isoutlier, residuals) && normalized_rms <= allowance &&
                        normalized_change <= allowance)
        end
        if !isfinite(rms_before) || !isfinite(rms_after) || !isfinite(shift) ||
           rms_after > max_factor * rms_before + max_arcsec ||
           shifted
            @printf("• Reference tracklet worsened: %s %s, RMS %.4f -> %.4f arcsec, mean shift %.4f arcsec\n",
                    string(date(trk)), observatory(trk).code, rms_before, rms_after, shift)
            return true
        end
    end
    return false
end

function insignificanthyperbolictransition(previous::LeastSquaresOrbit,
                                           candidate::LeastSquaresOrbit,
                                           params::Parameters)
    previous_kep, candidate_kep = try
        keplerian(previous, params), keplerian(candidate, params)
    catch
        return false
    end
    iselliptic(previous_kep) && ishyperbolic(candidate_kep) || return false
    σe = sigmas(candidate_kep)[2]
    return isfinite(σe) && σe > 0 && eccentricity(candidate_kep) - 1 <= σe
end

# Naive initial conditions for iod
function initcond(A::AdmissibleRegion)
    # These four guesses are for the first component only.
    ρlo, ρhi = NEOs.rangedomain(A)
    v_ρ = mean(NEOs.rangeratedomain(A))
    return [
        (ρlo, v_ρ, :log),
        (10^((log10(ρlo) + log10(ρhi)) / 2), v_ρ, :log),
        ((ρlo + ρhi) / 2, v_ρ, :linear),
        (ρhi, v_ρ, :linear),
    ]
end

function fullarctracklet(optical::AbstractOpticalVector)
    length(optical) >= 3 || return nothing
    stations = observatory.(optical)
    all(==(first(stations)), stations) || return nothing
    return NEOs.OpticalTracklet((
        date = date.(optical), ra = ra.(optical), dec = dec.(optical),
        observatory = stations, mag = mag.(optical),
        timeofday = NEOs.timeofday.(optical), indices = eachindex(optical),
    ))
end

"""
    profileseeds(A::AdmissibleRegion)

Return trial ranges and range-rates for each range interval of `A`, together
with the limits of the interval. An isolated boundary point has no interval to sample.
"""
function profileseeds(A::AdmissibleRegion{T}) where {T}
    limits = NEOs.rangedomain(A)
    fractions = ((0.5, 0.5), (0.6, 0.7), (0.4, 0.3),
                 (0.25, 0.5), (0.75, 0.5), (0.1, 0.5), (0.9, 0.5))
    seeds = NTuple{4,T}[]
    for i in 1:2:length(limits)-1
        ρlo, ρhi = limits[i], limits[i+1]
        for (ρfraction, vfraction) in fractions
            ρ = ρlo + ρfraction * (ρhi - ρlo)
            rates = NEOs.rangerates(A, ρ)
            length(rates) == 2 || continue
            push!(seeds, (ρlo, ρhi, ρ, rates[1] + vfraction * (rates[2] - rates[1])))
        end
    end
    return seeds
end

"""
    geocentrictrial(optical)

Look for an Earth-bound starting orbit on a short, fast-moving arc. Estimate the
direction and angular rate from a same-site pair near the middle of the arc.
Compare trial ranges and range rates using Earth-only motion at up to twelve
observing times. The result is only a starting state, not the fitted orbit.
"""
function geocentrictrial(optical::AbstractOpticalVector)
    length(optical) >= 6 && 0.1 <= numberofdays(optical) <= 14 || return nothing
    ts = NEOs.dtutc2days.(optical)
    mid = (first(ts) + last(ts)) / 2
    trks = reduce_tracklets(optical)
    length(trks) >= 2 || return nothing
    # Keep the trial inexpensive on ordinary asteroid arcs. A high angular rate
    # is a reason to try a geocentric orbit, not a reason to accept one.
    pair, nearest = (0, 0), Inf
    for trk in trks
        site = observatory(trk)
        site.frame == "MPC" && NEOs.hascoord(site) || continue
        idx = opticalindices(trk)
        times = view(ts, idx)
        for i in idx
            lo = searchsortedfirst(times, ts[i] + 2/1440)
            hi = searchsortedlast(times, ts[i] + 12/1440)
            lo > hi && continue
            j0 = searchsortedfirst(times, 2mid - ts[i])
            for l in (clamp(j0-1, lo, hi), clamp(j0, lo, hi))
                j = idx[l]
                distance = abs((ts[i] + ts[j])/2 - mid)
                distance < nearest || continue
                rate = norm(NEOs.topounit(optical[j]) - NEOs.topounit(optical[i])) / (ts[j] - ts[i])
                rad2deg(rate) < 4 && continue  # 10 arcsec/min
                pair, nearest = (i, j), distance
            end
        end
    end
    isfinite(nearest) || return nothing
    i, j = pair
    site = observatory(optical[i])
    t = (ts[i] + ts[j]) / 2
    utc = (NEOs.datetime2julian(optical[i]) + NEOs.datetime2julian(optical[j])) / 2
    observer = NEOs.obsposvelECI(site, utc)
    ui, uj = NEOs.topounit(optical[i]), NEOs.topounit(optical[j])
    u = normalize(ui + uj)
    du = (uj - ui) / ((ts[j] - ts[i]) * NEOs.daysec)
    idx = round.(Int, range(1, length(optical); length=min(12, length(optical))))
    lines = NEOs.topounit.(view(optical, idx))
    sites = NEOs.obsposvelECI.(view(optical, idx))
    dt = (ts[idx] .- t) .* NEOs.daysec
    μ = NEOs.μ_E * NEOs.au^3 / NEOs.daysec^2  # km^3/s^2
    radius = NEOs.PLANET_RADII[NEOs.ea] * NEOs.au

    # Score only bound, non-impacting ellipses. The radial speed is expressed
    # as a fraction of the local escape speed.
    function trial(ρ, f)
        r = observer[1:3] + ρ*u
        v = observer[4:6] + ρ*du + f*sqrt(2μ/norm(r))*u
        h = cross(r, v)
        e = norm(cross(v, h)/μ - r/norm(r))
        e < 1 && dot(h,h) > μ*radius*(1+e) || return Inf, nothing
        q = vcat(r, v)
        err = 0.0
        for k in eachindex(dt)
            x = NEOs.prop2b(μ, q, dt[k])
            direction = normalize(view(x,1:3) - sites[k][1:3])
            err += sum(abs2, direction - lines[k])
        end
        return err, q
    end
    # Search out to the Earth's approximate Hill radius at 1 au.
    ranges = range(log(radius/4), log(cbrt(NEOs.μ_E / (3 * NEOs.μ_S)) * NEOs.au); length=100)
    rates = range(-1, 1; length=29)
    best, state, logr, frac = Inf, nothing, 0.0, 0.0
    for lr in ranges, f in rates
        err, q = trial(exp(lr), f)
        if err < best
            best, state, logr, frac = err, q, lr, f
        end
    end
    isnothing(state) && return nothing
    dr, df = step(ranges), step(rates)
    for _ in 1:12
        ls, fs = logr .+ (-dr, 0., dr), frac .+ (-df, 0., df)
        for lr in ls, f in fs
            err, q = trial(exp(lr), f)
            if err < best
                best, state, logr, frac = err, q, lr, f
            end
        end
        dr *= 0.65
        df *= 0.65
    end
    sqrt(best / length(dt)) < deg2rad(1) || return nothing
    return (; state = NEOs.kmsec2auday(state), t)
end

"""
    geocentricseed(trial, dynamics, optical, params, obs_sigmas)

Fit a geocentric starting state with the requested dynamics and weights.
Try all observations first. A trial that does not converge, or whose covariance
does not distinguish a bound orbit from an unbound one, is not a preliminary orbit.
"""
function geocentricseed(trial, dynamics, optical, params, obs_sigmas)
    od = overriddenod(dynamics, optical, obs_sigmas)
    p = Parameters(params; jtlsproject=false, outrej=false)
    q = collect(p.eph_ea(trial.t)) + trial.state
    dynamics === nongravs! && append!(q, p.marsden_coeffs)
    seed = LeastSquaresOrbit(od, q, trial.t + PE.J2000, p)
    candidate = jtls(od, seed, p)
    iszero(candidate) && return nothing
    nfitoptical(candidate) == length(optical) && hasvalidcovariance(candidate) || return nothing
    attr = attributable(candidate, p)
    geocentricc3(attr) + 3geocentricc3sigma(attr) < 0 || return nothing
    if !(nrms(candidate) < MAX_ACCEPTABLE_NRMS)
        # A bound orbit can describe the motion even if some positions do not fit.
        # Try the user's normal rejection settings before giving up on this seed.
        params.outrej && params.max_per > 0 || return nothing
        candidate = jtls(od, candidate, Parameters(p; outrej=true))
        iszero(candidate) && return nothing
        hasvalidcovariance(candidate) && nrms(candidate) < MAX_ACCEPTABLE_NRMS || return nothing
        length(reduce_tracklets(notoutoptical(candidate))) >= 2 || return nothing
        attr = attributable(candidate, p)
        geocentricc3(attr) + 3geocentricc3sigma(attr) < 0 || return nothing
    end
    println("• Earth-bound starting orbit: ", nfitoptical(candidate), " of ",
            length(optical), " observations fitted")
    return candidate
end

function admissibleregionfallbackseed(od::ODProblem, params::Parameters)
    tracklet = fullarctracklet(NEOs.optical(od))
    seed_tracklets = isnothing(tracklet) ? collect(enumerate(od.tracklets)) : [(1, tracklet)]
    profile_params = Parameters(params; mmoviter = 1, mmovmode = true)
    best, best_tracklet, best_domain = nothing, 0, (0.0, 0.0)
    NEOs.set_od_order(params, 6)
    for (i, candidate_tracklet) in seed_tracklets
        A = AdmissibleRegion(candidate_tracklet, params)
        iszero(A) && continue
        for (ρlo, ρhi, ρ, vρ) in profileseeds(A)
            porbit = mmov(od, A, ρ, vρ, profile_params; i, scale = :linear)
            iszero(porbit) && continue
            candidate = try
                LeastSquaresOrbit(od, porbit(), epoch(porbit) + PE.J2000, params)
            catch
                continue
            end
            isodvalid(od, candidate, params) || continue
            kep = try
                keplerian(candidate, params)
            catch
                continue
            end
            iselliptic(kep) || continue
            if isnothing(best) || NEOs.opticalrms(candidate) < NEOs.opticalrms(best)
                best, best_tracklet, best_domain = candidate, i, (ρlo, ρhi)
            end
        end
    end
    if !isnothing(best)
        @printf("* Bound admissible-region profile fit converged from %.3f-%.3f au using tracklet %d\n",
                best_domain..., best_tracklet)
        return best
    end
    for (i, candidate_tracklet) in seed_tracklets
        A = AdmissibleRegion(candidate_tracklet, params)
        iszero(A) && continue
        for (ρlo, ρhi, ρ, vρ) in profileseeds(A)
            porbit = mmov(od, A, ρ, vρ, params; i, scale = :linear)
            iszero(porbit) && continue
            candidate = try
                LeastSquaresOrbit(od, porbit(), epoch(porbit) + PE.J2000, params)
            catch
                continue
            end
            isodvalid(od, candidate, params) || continue
            @printf("* Admissible-region fallback converged from %.3f-%.3f au using tracklet %d\n",
                    ρlo, ρhi, i)
            return candidate
        end
    end
    return nothing
end

"""
    singleapparitionseed(od, params)

Compute one apparition's preliminary orbit using the existing Gauss, TSA and
admissible-region fallback methods. Return the last attempted orbit if none is valid.
"""
function singleapparitionseed(od::ODProblem, params::Parameters)
    orbit = gaussiod(od, params)
    if !isodvalid(od, orbit, params)
        orbit = tsaiod(od, params; initcond)
    end
    if !isodvalid(od, orbit, params)
        fallback = admissibleregionfallbackseed(od, params)
        !isnothing(fallback) && (orbit = fallback)
    end
    return orbit
end

function singleapparitionseeds(apps::AbstractApparitionVector, params::Parameters,
                               obs_sigmas::Dict{String, Float64})
    # Single apparition orbit determination
    seeds = SingleApparitionOrbit[]
    sort!(apps, by = apparitionrank, rev = true)
    od = overriddenod(newtonian!, NEOs.optical(apps[1]), obs_sigmas)
    for app in apps
        updateoverriddenod!(od, NEOs.optical(app), obs_sigmas)
        orbitSA = singleapparitionseed(od, params)
        isodvalid(od, orbitSA, params) && push!(seeds, orbitSA)
    end
    return seeds
end

function singleapparition(apps::AbstractApparitionVector, params::Parameters,
                          obs_sigmas::Dict{String, Float64})
    optical = NEOs.optical(first(apps))
    seeds = singleapparitionseeds(apps, params, obs_sigmas)
    isempty(seeds) && return zero(SingleApparitionOrbit{typeof(optical)})
    orbitSA = first(seeds)
    return orbitSA
end

"""
    trackletholdoutseed(optical, params, obs_sigmas)

After a failed single-apparition fit, try Gauss with one tracklet left out at a
time. Return a seed only if exactly one omission fits every remaining position
and every omitted position disagrees with its prediction, including uncertainty.
"""
function trackletholdoutseed(optical::AbstractOpticalVector, params::Parameters, obs_sigmas)
    tracklets = reduce_tracklets(optical)
    # Keep at least three tracklets for Gauss and bound the number of retries.
    4 <= length(tracklets) <= 8 || return nothing
    max_drop = round(Int, params.max_per * length(optical) / 100)
    trial = Parameters(params; outrej = false, verbose = false)
    candidate = nothing
    held = Int[]
    nvalid = 0
    for trk in tracklets
        idxs = opticalindices(trk)
        length(idxs) <= max_drop || continue
        keep = includedindices(length(optical), idxs)
        od = overriddenod(newtonian!, optical[keep], obs_sigmas)
        count(t -> nobs(t) >= 2, od.tracklets) >= 3 || continue
        seed = gaussiod(od, trial)
        valid = isodvalid(od, seed, trial) && hasvalidcovariance(seed) &&
                nfitoptical(seed) == length(keep) && nrms(seed) < MAX_ACCEPTABLE_NRMS
        println("• Gauss without ", observatory(trk).code, " at ", date(trk), ": ",
                valid ? "fits all $(length(keep)) remaining observations" : "no accepted fit")
        valid || continue
        nvalid += 1
        candidate, held = seed, idxs
    end
    nvalid > 1 && println("• More than one tracklet omission fits; not selecting an orbit")
    nvalid == 1 || return nothing

    od = overriddenod(newtonian!, optical, obs_sigmas)
    q0 = postfitinitialcondition(candidate, params; jet = true)
    _, _, res = propres(od, q0, epoch(candidate) + PE.J2000, params; idxs = held)
    length(res) == length(held) || return nothing
    x0 = zeros(length(NEOs.variables(candidate)))
    scores = [predictionchi2(r, x0, NEOs.covariance(candidate)) for r in res]
    cutoff = params.χ2_rej + NEOs.carpino_smoothing(nfitoptical(candidate), params.fudge)
    all(s -> isfinite(s) && s > cutoff, scores) || return nothing
    @printf("• Omitting %s tracklet: minimum held-out χ² %.2f (threshold %.2f)\n",
            observatory(optical[first(held)]).code, minimum(scores), cutoff)
    return candidate
end

"""
    reusefit(f, fits, orbit, optical, params; kwargs...)

Reuse a completed fit only for the same starting orbit, observations, parameters
and options. `fits` belongs to one linkage search and is shared by its retries;
it is not kept between calls to `findorbit`. Starting orbits must not be modified.
Compare observation records in full, including their catalogue and uncertainties.
Different starting orbits are fitted independently, even if their residuals agree.
"""
function reusefit(f, fits, orbit, optical, params; kwargs...)
    options = (; kwargs...)
    for fit in fits
        if fit.orbit === orbit && fit.params === params && isequal(fit.options, options) &&
           length(fit.optical) == length(optical) &&
           all(a === b for (a, b) in zip(fit.optical, optical))
            println("• Reusing completed ", options.stage, " fit")
            return fit.result
        end
    end
    result = f()
    push!(fits, (; orbit, optical = copy(optical), params, options, result))
    return result
end

"""
    bridge(apps, orbitSA, params, obs_sigmas; kwargs...)

Link another apparition to a single-apparition orbit. If the ordinary linkage
does not converge, refine the seed with gravity-only dynamics and retry once at
its epoch.
Then try weighted-mean refinement with automatic outlier rejection, keeping the
valid seed-epoch fit if refinement fails. Both attempts use the same fit checks
and the per-run cache of completed fits.
"""
function bridge(apps::AbstractApparitionVector, orbitSA::SingleApparitionOrbit,
                params::Parameters, obs_sigmas::Dict{String, Float64};
                bridge_exclusions::AbstractApparitionVector = eltype(apps)[],
                fits::Vector{Any} = Any[],
                max_rms_jump_factor::Real = MAX_RMS_REGRESSION_FACTOR,
                max_rms_jump_arcsec::Real = MAX_RMS_REGRESSION_ARCSEC)
    # Bridge between single and multiple apparitions
    OD = overriddenod(gravityonly!, NEOs.optical(apps), obs_sigmas)
    _, _, res = propres(OD, orbitSA(), epoch(orbitSA) + PE.J2000, params)
    length(res) == length(OD.optical) || return orbitSA
    mags = Vector{Float64}(undef, length(apps))
    for (i, app) in enumerate(apps)
        if issubset(NEOs.optical(app), orbitSA.optical)
            mags[i] = zero(Float64)
        else
            mags[i] = maximum(log10chi, view(res, opticalindices(app)))
        end
    end
    perm = sortperm(mags)
    permute!(mags, perm)
    permute!(apps, perm)
    # Step #1: Linkage with newtonian!
    # These exclusions only change the starting linkage, not the full-arc data.
    idxs = findall(app -> !(app in bridge_exclusions), apps)
    i = findfirst(j -> mags[j] > 0, idxs)
    !isnothing(i) && resize!(idxs, i)
    length(idxs) >= 2 || return orbitSA
    od = overriddenod(newtonian!, NEOs.optical(view(apps, idxs)), obs_sigmas)
    orbit = reusefit(fits, orbitSA, od.optical, params;
                   stage = "bridge", obs_sigmas = copy(obs_sigmas),
                   max_rms_jump_factor, max_rms_jump_arcsec) do
        fitparams = Parameters(params; outrej = false)
        orbitMID = linkage(od, orbitSA, fitparams)
        iszero(orbitMID) && return nothing
        if isfitloss(orbitSA, orbitMID)
            printfitloss("Initial apparition linkage", orbitSA, orbitMID)
            return orbitSA
        end
        # Step #2: JTLS with gravityonly!
        # Judge the linkage against the seed only after the full dynamics have been
        # tried: a Newtonian fit across years can have much larger residuals.
        updateoverriddenod!(OD, od.optical, obs_sigmas)
        orbitMA = jtls(OD, orbitMID, fitparams)
        candidate = iszero(orbitMA) ? orbitMID : orbitMA
        if isrmsregression(orbitSA, candidate; max_factor = max_rms_jump_factor,
                           max_arcsec = max_rms_jump_arcsec)
            printrmsregression("Initial gravity-only refinement", orbitSA, candidate)
            return orbitSA
        elseif isfitloss(orbitMID, candidate)
            printfitloss("Initial gravity-only refinement", orbitMID, candidate)
            return orbitSA
        end
        iszero(orbitMA) && return orbitMID
        # Step #3: Outlier rejection
        fitparams = Parameters(fitparams; outrej = true, χ2_rec = 8.21, χ2_rej = 9.21,
                               fudge = 100.0)
        orbitRJ = jtls(OD, orbitMA, fitparams)
        return iszero(orbitRJ) ? orbitMA : orbitRJ
    end
    # A converged fit rejected by the guards must not trigger another fit.
    isnothing(orbit) || return orbit
    return reusefit(fits, orbitSA, od.optical, params;
                   stage = "seed-epoch bridge", obs_sigmas = copy(obs_sigmas),
                   max_rms_jump_factor, max_rms_jump_arcsec) do
        println("• Retrying gravity-only linkage at the seed epoch")
        fitparams = Parameters(params; outrej = false)
        seed = finalrefinement(gravityonly!, orbitSA, orbitSA.optical, fitparams, obs_sigmas;
                               max_rms_jump_factor, max_rms_jump_arcsec)
        seed === orbitSA && return orbitSA
        updateoverriddenod!(OD, od.optical, obs_sigmas)
        candidate = linkage(OD, seed, fitparams; jd0 = epoch(seed) + PE.J2000, maxiter = 20)
        iszero(candidate) && return orbitSA
        isodvalid(OD, candidate, params) && hasvalidcovariance(candidate) || return orbitSA
        if isrmsregression(orbitSA, candidate; max_factor = max_rms_jump_factor,
                           max_arcsec = max_rms_jump_arcsec)
            printrmsregression("Seed-epoch apparition linkage", orbitSA, candidate)
            return orbitSA
        elseif isfitloss(orbitSA, candidate)
            printfitloss("Seed-epoch apparition linkage", orbitSA, candidate)
            return orbitSA
        end
        # A valid seed-epoch fit remains available if weighted-mean refinement fails.
        refined = finalrefinement(gravityonly!, candidate, od.optical, params, obs_sigmas;
                                  max_rms_jump_factor, max_rms_jump_arcsec)
        if isrmsregression(orbitSA, refined; max_factor = max_rms_jump_factor,
                           max_arcsec = max_rms_jump_arcsec)
            printrmsregression("Seed-epoch final refinement", orbitSA, refined)
            return candidate
        end
        return refined
    end
end

"""
    multipleapparition(apps, orbitMA, params, obs_sigmas; reference=orbitMA, ...)

Extend a linkage to two observing nights outside the seed apparition, then fit
the full arc with rejection active. These nights may belong to one or two apparitions.
Count only tracklets with at least two fitted observations, as in `preferorbit`.
The caller supplies the seed apparition as the fixed residual reference; added
apparitions remain provisional. If the full-arc fit fails, try replacing either
of the first two bridge apparitions, or both, using the same seed. Only then test
remaining tracklets individually. Internal retries use `fallback=false` so they
cannot start further retries. Valid two-apparition fits remain candidates even
when they do not trigger a full-arc fit. `bridge_exclusions` never excludes full-arc data.
Completed bridge and full-arc fits are shared through `fits` within these retries
so identical fitting problems are not solved again.
When cometary nongravs are requested, a full-arc gravity fit rejected by the
reference guard may be refined with cometary forces before it is discarded.
"""
function multipleapparition(apps::AbstractApparitionVector, orbitMA::MultipleApparitionOrbit,
                            params::Parameters, obs_sigmas::Dict{String, Float64};
                            reference::LeastSquaresOrbit = orbitMA,
                            bridge_exclusions::AbstractApparitionVector = eltype(apps)[],
                            fallback::Bool = true,
                            cometary_nongravs::Bool = false,
                            fits::Vector{Any} = Any[],
                            max_tracklet_rms_factor::Real = 1.5,
                            max_tracklet_shift_arcsec::Real = 0.2,
                            max_rms_jump_factor::Real = MAX_RMS_REGRESSION_FACTOR,
                            max_rms_jump_arcsec::Real = MAX_RMS_REGRESSION_ARCSEC)
    # Multiple apparition orbit determination
    OD = overriddenod(gravityonly!, NEOs.optical(apps), obs_sigmas)
    _, _, res = propres(OD, orbitMA(), epoch(orbitMA) + PE.J2000, params)
    length(res) == length(OD.optical) ||
        return (; orbit = orbitMA, reference = nothing, screened = false)
    mags = Vector{Float64}(undef, length(apps))
    for (i, app) in enumerate(apps)
        if issubset(NEOs.optical(app), orbitMA.optical)
            mags[i] = zero(Float64)
        else
            mags[i] = maximum(log10chi, view(res, opticalindices(app)))
        end
    end
    perm = sortperm(mags)
    permute!(mags, perm)
    permute!(apps, perm)
    accepted = filter(app -> issubset(NEOs.optical(app), orbitMA.optical), apps)
    # Two additional observing nights constrain the linkage, but only the seed's
    # residuals remain fixed for comparison. A bridge may be rejected or recovered.
    ready = false
    guard = (; max_factor = max_tracklet_rms_factor,
               max_arcsec = max_tracklet_shift_arcsec)
    linkage_params = Parameters(params; outrej = true)
    for i in 1:(length(mags) + 1)
        fitted = Set(notoutoptical(orbitMA))
        nights = Set(Date(date(trk)) for app in accepted
                     if !issubset(NEOs.optical(app), reference.optical) &&
                        count(in(fitted), NEOs.optical(app)) >= 2
                     for trk in reduce_tracklets(filter(in(fitted), NEOs.optical(app)))
                     if nobs(trk) >= 2)
        if length(nights) >= 2 &&
           nrms(orbitMA) <= 1 && critical_value(orbitMA) < params.significance &&
           isposdef(Symmetric(NEOs.covariance(orbitMA)))
            ready = true
            break
        end
        i > length(mags) && break
        if !iszero(mags[i]) && !(apps[i] in bridge_exclusions)
            trial_apps = push!(copy(accepted), apps[i])
            updateoverriddenod!(OD, NEOs.optical(trial_apps), obs_sigmas)
            orbit = linkage(OD, orbitMA, linkage_params)
            iszero(orbit) && continue
            if isrmsregression(orbitMA, orbit; max_factor = max_rms_jump_factor,
                               max_arcsec = max_rms_jump_arcsec)
                printrmsregression("Apparition linkage", orbitMA, orbit)
                continue
            elseif istrackletregression(reference, orbit; guard...)
                continue
            end
            push!(accepted, apps[i])
            orbitMA = orbit
        end
    end
    if ready
        println("• Two additional observing nights linked; trying the full arc with provisional bridges")
        optical = NEOs.optical(apps)
        full = reusefit(fits, orbitMA, optical, params;
                       stage = "full-arc", reference, obs_sigmas = copy(obs_sigmas),
                       cometary_nongravs,
                       max_tracklet_rms_factor, max_tracklet_shift_arcsec,
                       max_rms_jump_factor, max_rms_jump_arcsec) do
            finalrefinement(gravityonly!, orbitMA, optical, params, obs_sigmas;
                            reference, max_tracklet_rms_factor, max_tracklet_shift_arcsec,
                            max_rms_jump_factor, max_rms_jump_arcsec, full_arc = true,
                            cometary_nongravs)
        end
        if full !== orbitMA && noptical(full) == noptical(apps) &&
           preferorbit(full, orbitMA, apps) === full
            return (; orbit = full, reference, screened = true)
        end
    end
    # Keeping a valid linkage does not require the additional-night coverage.
    # That condition only triggers the full-arc attempt, not candidate comparison.
    fitted = Set(notoutoptical(orbitMA))
    supported = count(app -> count(in(fitted), NEOs.optical(app)) >= 2, apps) >= 2 &&
                nrms(orbitMA) <= 1 && critical_value(orbitMA) < params.significance &&
                hasvalidcovariance(orbitMA) && !istrackletregression(reference, orbitMA; guard...)
    if !fallback
        return (; orbit = orbitMA, reference = supported ? reference : nothing, screened = false)
    end

    # Retry at most three bridge choices before computing another preliminary
    # orbit. Full-arc fits still see every apparition, including replaced bridges.
    if reference isa SingleApparitionOrbit
        bridges = filter(app -> !issubset(NEOs.optical(app), reference.optical), accepted)
        resize!(bridges, min(length(bridges), 2))
        alternatives = [[app] for app in bridges]
        length(bridges) == 2 && push!(alternatives, bridges)
        for excluded in alternatives
            length(apps) - length(excluded) >= 2 || continue
            println("• Retrying linkage without provisional bridge(s): ",
                    join((string(date(first(app.optical))) for app in excluded), ", "))
            trialapps = copy(apps)
            seed = bridge(trialapps, reference, params, obs_sigmas;
                          fits, bridge_exclusions = excluded, max_rms_jump_factor, max_rms_jump_arcsec)
            seed isa MultipleApparitionOrbit || continue
            trial = multipleapparition(trialapps, seed, params, obs_sigmas;
                        reference, fits, bridge_exclusions = excluded, fallback = false,
                        cometary_nongravs,
                        max_tracklet_rms_factor, max_tracklet_shift_arcsec,
                        max_rms_jump_factor, max_rms_jump_arcsec)
            if trial.screened && (!ready || preferorbit(trial.orbit, orbitMA, apps) === trial.orbit)
                return trial
            end
            if !isnothing(trial.reference) &&
               !istrackletregression(reference, trial.orbit; guard...)
                println("• Retaining alternative linkage for comparison: ",
                        length(notoutoptical(trial.orbit)), " fitted observations; RMS ",
                        NEOs.opticalrms(trial.orbit), " arcsec")
                orbitMA = preferorbit(trial.orbit, orbitMA, apps)
                orbitMA === trial.orbit && (supported = true)
            end
        end
    end
    ready || return (; orbit = orbitMA, reference = supported ? reference : nothing, screened = false)

    println("• Full-arc fits did not pass; testing remaining tracklets against the seed reference")
    updateoverriddenod!(OD, NEOs.optical(apps), obs_sigmas)
    pending = setdiff(OD.tracklets, orbitMA.tracklets)
    # Reconsider unsuccessful additions once if the first pass improves the orbit.
    # Both passes use the same reference, and neither can loop indefinitely.
    for pass in 1:2
        isempty(pending) && break
        _, _, res = propres(OD, orbitMA(), epoch(orbitMA) + PE.J2000, params)
        length(res) == length(OD.optical) ||
            return (; orbit = orbitMA, reference, screened = false)
        sort!(pending, by = trk -> maximum(log10chi, view(res, opticalindices(trk))))
        remaining = eltype(pending)[]
        added = false
        for trk in pending
            optical = sort!(vcat(orbitMA.optical, OD.optical[opticalindices(trk)]))
            od = overriddenod(gravityonly!, optical, obs_sigmas)
            candidate = linkage(od, orbitMA, linkage_params)
            if iszero(candidate) || !isfinite(nrms(candidate)) ||
               nrms(candidate) >= MAX_ACCEPTABLE_NRMS ||
               isrmsregression(orbitMA, candidate; max_factor = max_rms_jump_factor,
                                max_arcsec = max_rms_jump_arcsec) ||
               istrackletregression(reference, candidate; guard...) ||
               preferorbit(candidate, orbitMA, apps) !== candidate
                push!(remaining, trk)
                continue
            end
            orbitMA = candidate
            added = true
        end
        pending = remaining
        added || break
    end
    return (; orbit = orbitMA, reference, screened = true)
end

function finalrefinement(dynamics, orbit::LeastSquaresOrbit,
                         optical::AbstractOpticalVector, params::Parameters,
                         obs_sigmas::Dict{String, Float64};
                         marsden_scalings = params.marsden_scalings,
                         force_all_fit::Bool = false,
                         full_arc::Bool = false,
                         cometary_nongravs::Bool = false,
                         reference::Union{Nothing, LeastSquaresOrbit} = nothing,
                         max_tracklet_rms_factor::Real = 1.5,
                         max_tracklet_shift_arcsec::Real = 0.2,
                         max_rms_jump_factor::Real = MAX_RMS_REGRESSION_FACTOR,
                         max_rms_jump_arcsec::Real = MAX_RMS_REGRESSION_ARCSEC)
    label = dynamics === nongravs! ? "Non-gravitational" : "Gravity-only"
    scalings = dynamics === nongravs! ? marsden_scalings : params.marsden_scalings
    # Keep automatic rejections as the starting selection, not permanent exclusions:
    # JTLS can recover observations as the orbit improves. Only the explicit
    # force-all-fit option starts again with every fitted observation included.
    paramsFR = Parameters(params; marsden_scalings = scalings,
                          jtlsproject = false, outrej = params.outrej && !force_all_fit)
    od = overriddenod(dynamics, optical, obs_sigmas)
    seed = force_all_fit ? withoutoutliers(orbit) : orbit
    # Keep the seed's exclusions, but delay new rejections while linkage scales
    # the added observations' weights. Refine with rejection at full weight below.
    orbitFR = noptical(seed) < length(optical) ?
              linkage(od, seed, Parameters(paramsFR; outrej = false); maxiter = 20) :
              jtls(od, seed, paramsFR)
    if iszero(orbitFR)
        println("• $label final refinement failed; keeping previous orbit")
        return orbit
    elseif noptical(orbitFR) < noptical(orbit)
        println("• $label final refinement fit fewer observations than the seed; keeping previous orbit")
        return orbit
    end
    candidate = orbitFR
    paramsFR = Parameters(paramsFR; outrej = params.outrej)
    orbitFR = jtls(od, orbitFR, paramsFR)
    if !iszero(orbitFR) && isfinite(nrms(orbitFR)) &&
       hasvalidcovariance(orbitFR) && noptical(orbitFR) >= noptical(orbit) &&
       (!hasvalidcovariance(candidate) || noptical(orbitFR) > noptical(candidate) ||
        (noptical(orbitFR) == noptical(candidate) && nrms(orbitFR) < nrms(candidate)))
        candidate = orbitFR
    end
    if !hasvalidcovariance(candidate)
        println("• $label final refinement has invalid covariance; keeping previous orbit")
        return orbit
    elseif !isfinite(nrms(candidate)) || nrms(candidate) >= MAX_ACCEPTABLE_NRMS
        println("• $label final refinement failed fit-quality check; keeping previous orbit")
        return orbit
    end
    if !force_all_fit && !isnothing(reference) &&
       istrackletregression(reference, candidate; max_factor = max_tracklet_rms_factor,
                            max_arcsec = max_tracklet_shift_arcsec,
                            χ2_rej = params.χ2_rej,
                            full_arc = full_arc && noptical(candidate) == length(optical) &&
                                nrms(candidate) <= 1 && critical_value(candidate) < params.significance)
        if cometary_nongravs && dynamics === gravityonly! && full_arc &&
           noptical(candidate) == length(optical)
            println("• Full-arc gravity fit worsens the reference; trying requested cometary nongravs")
            cometary = finalrefinement(nongravs!, candidate, optical, params, obs_sigmas;
                marsden_scalings = COMETARY_NONGRAV_SCALINGS,
                reference, full_arc, max_tracklet_rms_factor, max_tracklet_shift_arcsec,
                max_rms_jump_factor, max_rms_jump_arcsec)
            # The cometary fit must also pass the RMS guard against the original
            # seed, not only against the rejected full-arc gravity candidate.
            if cometary !== candidate &&
               !isrmsregression(orbit, cometary; max_factor = max_rms_jump_factor,
                                max_arcsec = max_rms_jump_arcsec)
                return cometary
            end
        end
        println("• $label final refinement worsens the reference; keeping previous orbit")
        return orbit
    end
    if isrmsregression(orbit, candidate; max_factor = max_rms_jump_factor,
                       max_arcsec = max_rms_jump_arcsec) &&
       !(force_all_fit && noptical(candidate) == length(optical))
        printrmsregression("$label final refinement", orbit, candidate)
        return orbit
    end
    if dynamics === gravityonly! &&
       insignificanthyperbolictransition(seed, candidate, paramsFR)
        bound = try
            bound_params = Parameters(paramsFR; outrej = false)
            LeastSquaresOrbit(od, seed(), epoch(seed) + PE.J2000, bound_params)
        catch
            nothing
        end
        if !isnothing(bound) && isodvalid(od, bound, paramsFR)
            bound_kep = try
                keplerian(bound, paramsFR)
            catch
                nothing
            end
            if !isnothing(bound_kep) && iselliptic(bound_kep)
                println("• Gravity-only refinement crossed to a statistically insignificant ",
                        "hyperbolic solution; keeping the bound admissible-region fit")
                return bound
            end
        end
    end
    if noptical(candidate) == length(optical)
        println("• $label final refinement accepted")
    else
        println("• $label final refinement accepted with ", noptical(candidate),
                " of ", length(optical), " observations")
    end
    return candidate
end

function withoutlier(res::NEOs.OpticalResidual{T, U}, outlier::Bool) where {T, U}
    return NEOs.OpticalResidual{T, U}(
        ra(res), dec(res), wra(res), wdec(res), dra(res), ddec(res), corr(res), outlier
    )
end

function withoutoutliers(orbit::LeastSquaresOrbit)
    return LeastSquaresOrbit(
        orbit.dynamics, orbit.variables, orbit.optical, orbit.tracklets, orbit.radar,
        orbit.bwd, orbit.fwd, [withoutlier(res, false) for res in orbit.ores],
        orbit.rres, orbit.fit, orbit.qs, orbit.Qs
    )
end

function fitoutlierflags(orbit::LeastSquaresOrbit, optical::AbstractOpticalVector)
    flags = trues(length(optical))
    used = falses(length(orbit.optical))
    for i in eachindex(optical)
        j = findfirst(eachindex(orbit.optical)) do k
            return !used[k] && optical[i] == orbit.optical[k]
        end
        if !isnothing(j)
            used[j] = true
            flags[i] = isoutlier(orbit.ores[j])
        end
    end
    return flags
end

function nfitoptical(orbit::LeastSquaresOrbit)
    return count(!isoutlier, orbit.ores)
end

function retainedfitoptical(previous::LeastSquaresOrbit, candidate::LeastSquaresOrbit)
    flags = fitoutlierflags(candidate, previous.optical)
    return count(eachindex(previous.optical)) do i
        !isoutlier(previous.ores[i]) && !flags[i]
    end
end

function isfitloss(previous::LeastSquaresOrbit, candidate::LeastSquaresOrbit)
    return retainedfitoptical(previous, candidate) < nfitoptical(previous)
end

function printfitloss(label::AbstractString, previous::LeastSquaresOrbit,
                      candidate::LeastSquaresOrbit)
    lost = nfitoptical(previous) - retainedfitoptical(previous, candidate)
    println("• $label rejected: would discard $lost previously fitted observation(s)")
    return nothing
end

function missingopticalindices(orbit::LeastSquaresOrbit, optical::AbstractOpticalVector)
    used = falses(length(orbit.optical))
    missing = Int[]
    for i in eachindex(optical)
        j = findfirst(eachindex(orbit.optical)) do k
            return !used[k] && optical[i] == orbit.optical[k]
        end
        if isnothing(j)
            push!(missing, i)
        else
            used[j] = true
        end
    end
    return missing
end

function attachfullresiduals(orbit::LeastSquaresOrbit, optical::AbstractOpticalVector,
                             excluded::AbstractVector{Int}, params::Parameters,
                             obs_sigmas::Dict{String, Float64})
    od = overriddenod(orbit.dynamics, optical, obs_sigmas)
    q0 = NEOs.initialcondition(orbit, epoch(orbit) + PE.J2000, NEOs.dof(od), params)
    bwd, fwd, ores = propres(od, q0, epoch(orbit) + PE.J2000, params)
    length(ores) == length(optical) || error("Could not compute residuals for full input arc")
    flags = fitoutlierflags(orbit, optical)
    flags[excluded] .= true
    for i in eachindex(ores)
        ores[i] = withoutlier(ores[i], flags[i])
    end
    return LeastSquaresOrbit(
        orbit.dynamics, orbit.variables, optical, reduce_tracklets(optical), orbit.radar,
        bwd, fwd, ores, orbit.rres, orbit.fit, orbit.qs, orbit.Qs
    )
end

function residualchi(res::NEOs.OpticalResidual)
    ρ = corr(res)
    abs(ρ) >= 1 && return NaN
    ξα, ξδ = ra(res), dec(res)
    return sqrt((ξα^2 + ξδ^2 - 2ρ * ξα * ξδ) / (1 - ρ^2))
end

# A held-out observation is independent of the fit: add the prediction
# covariance to the measurement covariance in the same normalized RA/Dec units.
function predictionchi2(res::NEOs.OpticalResidual, x0, covariance)
    ρ = corr(res)
    abs(ρ) < 1 || return NaN
    tangent = [ra(res), dec(res)]
    Γ = Symmetric(NEOs.project(tangent, x0, covariance) + [1 ρ; ρ 1])
    all(isfinite, Γ) && isposdef(Γ) || return NaN
    ξ = NEOs.cte.(tangent)
    return dot(ξ, Γ \ ξ)
end

function printexcludedresiduals(optical::AbstractOpticalVector,
                                ores::AbstractVector{<:NEOs.OpticalResidual},
                                excluded::AbstractVector{Int})
    isempty(excluded) && return nothing
    printitle("Held-out residuals", "*")
    println(rpad("idx", 8), rpad("date", 28), rpad("RA", 16),
            rpad("Dec", 16), "chi")
    for i in excluded
        α, δ = residualarcsec(ores[i])
        @printf("%-8d%-28s%+15.5f %+15.5f %12.5f\n",
                i, string(date(optical[i])), α, δ, residualchi(ores[i]))
    end
    println("")
    return nothing
end

function residualarcsec(res::NEOs.OpticalResidual)
    return ra(res) / wra(res), dec(res) / wdec(res)
end

dot3(x::AbstractVector, y::AbstractVector) = x[1]*y[1] + x[2]*y[2] + x[3]*y[3]
norm3(x::AbstractVector) = sqrt(dot3(x, x))

function densepropagationstate(sol, t::NEOs.Taylor1)
    t0 = NEOs.cte(t)
    i, δt = NEOs.TaylorIntegration.timeindex(sol, t0)
    state = sol(t0)
    rate = [NEOs.TaylorSeries.differentiate(sol.p[i, j])(δt)
            for j in axes(sol.p, 2)]
    return [NEOs.Taylor1([state[j], rate[j] * t[1]], 1) for j in eachindex(state)]
end

densepropagationstate(sol, t) = sol(t)

function asteroidstatekmsec(orbit::LeastSquaresOrbit, et)
    t = et / PlanetaryEphemeris.daysec
    sol = NEOs.cte(t) <= epoch(orbit) ? orbit.bwd : orbit.fwd
    return PlanetaryEphemeris.auday2kmsec(densepropagationstate(sol, t))
end

denseephstatekmsec(eph, et) =
    PlanetaryEphemeris.auday2kmsec(
        densepropagationstate(eph, et / PlanetaryEphemeris.daysec)
    )

# Differentiate the topocentric light-time RA/Dec model with respect to receive ET.
# Returned rates are arcsec/sec; only their direction is used for along/cross residuals.
function computedradecrate(x::AbstractOpticalAstrometry, orbit::LeastSquaresOrbit,
                           params::Parameters; niter::Int = 5)
    xva = et -> asteroidstatekmsec(orbit, et)
    return computedradecrate(observatory(x), date(x), xva, params; niter)
end

function computedradecrate(obs, date::DateTime, xva, params::Parameters;
                           niter::Int = 5)
    et0 = dtutc2et(date)
    et_r_secs = NEOs.Taylor1([et0, one(et0)], 1)
    jd_r_utc = NEOs.Taylor1([
        datetime2julian(date), inv(PlanetaryEphemeris.daysec)
    ], 1)

    rv_s_t_r = denseephstatekmsec(params.eph_su, et_r_secs)
    r_s_t_r = rv_s_t_r[1:3]
    rv_e_t_r = denseephstatekmsec(params.eph_ea, et_r_secs)
    r_e_t_r = rv_e_t_r[1:3]
    rv_a_t_r = xva(et_r_secs)
    r_a_t_r = rv_a_t_r[1:3]
    RV_r = obsposvelECI(obs, jd_r_utc)
    R_r = RV_r[1:3]
    r_r_t_r = r_e_t_r + R_r

    ρ_vec_r = r_a_t_r - r_r_t_r
    ρ_r = norm3(ρ_vec_r)
    τ_D = ρ_r / NEOs.clightkms
    et_b_secs = et_r_secs - τ_D
    e_D_vec = r_r_t_r - r_s_t_r
    e_D = norm3(e_D_vec)

    local r_a_t_b, r_s_t_b
    for _ in 1:niter
        rv_a_t_b = xva(et_b_secs)
        r_a_t_b = rv_a_t_b[1:3]
        v_a_t_b = rv_a_t_b[4:6]
        ρ_vec_r = r_a_t_b - r_r_t_r
        ρ_r = norm3(ρ_vec_r)
        rv_s_t_b = denseephstatekmsec(params.eph_su, et_b_secs)
        r_s_t_b = rv_s_t_b[1:3]
        p_D_vec = r_a_t_b - r_s_t_b
        p_D = norm3(p_D_vec)
        Δτ_rel_D = NEOs.shapiro_delay(e_D, p_D, ρ_r)
        p_dot_23 = dot3(ρ_vec_r, v_a_t_b) / ρ_r
        Δt_2 = (τ_D - ρ_r / NEOs.clightkms - Δτ_rel_D) /
               (1.0 - p_dot_23 / NEOs.clightkms)
        τ_D -= Δt_2
        et_b_secs = et_r_secs - τ_D
    end

    rv_a_t_b = xva(et_b_secs)
    r_a_t_b = rv_a_t_b[1:3]
    ρ_vec_r = r_a_t_b - r_r_t_r
    ρ_r = norm3(ρ_vec_r)
    rv_s_t_b = denseephstatekmsec(params.eph_su, et_b_secs)
    r_s_t_b = rv_s_t_b[1:3]

    E_H_vec = r_r_t_r - r_s_t_r
    U_vec = ρ_vec_r
    U_norm = ρ_r
    u_vec = U_vec / U_norm
    Q_vec = r_a_t_b - r_s_t_b
    q_vec = Q_vec / norm3(Q_vec)
    E_H = norm3(E_H_vec)
    e_vec = E_H_vec / E_H
    g1 = NEOs.g1coeff / (E_H / PlanetaryEphemeris.au)
    g2 = 1 + dot3(q_vec, e_vec)
    u1_vec = U_norm * (u_vec + (g1 / g2) *
        (dot3(u_vec, q_vec) * e_vec - dot3(e_vec, u_vec) * q_vec))
    u1_norm = norm3(u1_vec)

    αdot_rad = (u1_vec[1][0] * u1_vec[2][1] - u1_vec[2][0] * u1_vec[1][1]) /
               (u1_vec[1][0]^2 + u1_vec[2][0]^2)
    δ_rad = asin(u1_vec[3] / u1_norm)
    return rad2arcsec(αdot_rad), rad2arcsec(δ_rad[1])
end

function alongcrossresidualarcsec(x::AbstractOpticalAstrometry, res::NEOs.OpticalResidual,
                                  orbit::LeastSquaresOrbit, params::Parameters)
    α, δ = residualarcsec(res)
    αdot, δdot = computedradecrate(x, orbit, params)
    vα = αdot * cos(dec(x))
    vδ = δdot
    speed = hypot(vα, vδ)
    isfinite(speed) && !iszero(speed) || return NaN, NaN
    uα, uδ = vα / speed, vδ / speed
    return α * uα + δ * uδ, -α * uδ + δ * uα
end

function computedradecarcsec(x::AbstractOpticalAstrometry, orbit::LeastSquaresOrbit,
                             params::Parameters)
    return computedradecarcsec(observatory(x), date(x), orbit, params)
end

function computedradecarcsec(obs, date::DateTime, orbit::LeastSquaresOrbit,
                             params::Parameters)
    return compute_radec(obs, date;
        xvs = et -> denseephstatekmsec(params.eph_su, et),
        xve = et -> denseephstatekmsec(params.eph_ea, et),
        xva = et -> asteroidstatekmsec(orbit, et)
    )
end

function tangentoffsetsarcsec(α::AbstractVector{<:Real}, δ::AbstractVector{<:Real},
                              δref::Real)
    ξ = [NEOs.anglediff(a, first(α)) * cos(δref) for a in α]
    η = [d - first(δ) for d in δ]
    return ξ, η
end

function linearslope(x::AbstractVector{<:Real}, y::AbstractVector{<:Real})
    length(x) >= 2 || return NaN
    x̄, ȳ = mean(x), mean(y)
    dx = x .- x̄
    denom = sum(abs2, dx)
    iszero(denom) && return NaN
    return sum(dx .* (y .- ȳ)) / denom
end

function positionangledeg(vα::Real, vδ::Real)
    speed = hypot(vα, vδ)
    isfinite(speed) && !iszero(speed) || return NaN
    return mod(rad2deg(atan(vα, vδ)), 360)
end

function elevationdeg(obs, date::DateTime, orbit::LeastSquaresOrbit, params::Parameters)
    αas, δas = computedradecarcsec(obs, date, orbit, params)
    return elevationdeg(obs, date, αas, δas)
end

function elevationdeg(obs, date::DateTime, αas::Real, δas::Real)
    α, δ = arcsec2rad(αas), arcsec2rad(δas)
    lineofsight = [cos(δ) * cos(α), cos(δ) * sin(α), sin(δ)]
    zenith = obsposvelECI(obs, datetime2julian(date))[1:3]
    z_norm = norm3(zenith)
    isfinite(z_norm) && !iszero(z_norm) || return NaN
    sin_elevation = clamp(dot3(lineofsight, zenith) / z_norm, -1, 1)
    return rad2deg(asin(sin_elevation))
end

function vectorangledeg(x::AbstractVector, y::AbstractVector)
    nx, ny = norm3(x), norm3(y)
    all(isfinite, (nx, ny)) && !iszero(nx) && !iszero(ny) || return NaN
    return rad2deg(acos(clamp(dot3(x, y) / (nx * ny), -1, 1)))
end

function ephemerisgeometry(t::Real, orbit::LeastSquaresOrbit, params::Parameters)
    return ephemerisgeometry(t, orbit(t)[1:3], params)
end

function ephemerisgeometry(t::Real, xa::AbstractVector, params::Parameters)
    xe = params.eph_ea(t)[1:3]
    xs = params.eph_su(t)[1:3]
    xm = MOON_EPH(t)[1:3]
    geocentric = xa - xe
    heliocentric = xa - xs
    return (
        solar_elongation = vectorangledeg(geocentric, xs - xe),
        lunar_elongation = vectorangledeg(geocentric, xm - xe),
        geocentric_distance = norm3(geocentric),
        heliocentric_distance = norm3(heliocentric),
        phase_angle = vectorangledeg(-geocentric, -heliocentric),
    )
end

function postfitinitialcondition(orbit::LeastSquaresOrbit, params::Parameters; jet::Bool)
    variables = NEOs.variables(orbit)
    Ndof = NEOs.dof(orbit)
    q0 = NEOs.initialcondition(orbit, epoch(orbit) + PE.J2000, Ndof, params)
    if jet
        T = eltype(q0)
        NEOs.set_od_order(T, 1, length(variables))
        q0 += NEOs.jtperturbation(ones(T, Ndof), variables, Ndof, 1, params)
    end
    return q0
end

function postfitpropagation(orbit::LeastSquaresOrbit, tmin::Real, tmax::Real,
                            params::Parameters; jet::Bool = false)
    t0 = epoch(orbit)
    q0 = postfitinitialcondition(orbit, params; jet)
    margin = 0.1
    tlo = min(tmin, t0) - margin
    thi = max(tmax, t0) + margin
    bwd = NEOs.propagate(NEOs.dynamicalmodel(orbit), q0, t0 + PE.J2000,
                         (tlo - t0) / PlanetaryEphemeris.yr, params)
    fwd = NEOs.propagate(NEOs.dynamicalmodel(orbit), q0, t0 + PE.J2000,
                         (thi - t0) / PlanetaryEphemeris.yr, params)
    return (; epoch = t0, bwd, fwd)
end

function postfitstate(eph, t)
    sol = NEOs.cte(t) <= eph.epoch ? eph.bwd : eph.fwd
    return densepropagationstate(sol, t)
end

postfitstatekmsec(eph, et) =
    PlanetaryEphemeris.auday2kmsec(postfitstate(eph, et / PlanetaryEphemeris.daysec))

function skyplaneuncertainty(obs, date::DateTime, eph, orbit::LeastSquaresOrbit,
                             params::Parameters)
    αas, δas = compute_radec(obs, date;
        xvs = et -> denseephstatekmsec(params.eph_su, et),
        xve = et -> denseephstatekmsec(params.eph_ea, et),
        xva = et -> postfitstatekmsec(eph, et),
    )
    δ0 = NEOs.cte(δas)
    tangent = [αas * cos(arcsec2rad(δ0)), δas]
    x0 = zeros(length(NEOs.variables(orbit)))
    Γ = Matrix(NEOs.project(tangent, x0, NEOs.covariance(orbit)))
    eig = eigen(Symmetric(Γ))
    order = sortperm(eig.values; rev = true)
    major_index, minor_index = order[1], order[2]
    major = sqrt(max(eig.values[major_index], 0.0))
    minor = sqrt(max(eig.values[minor_index], 0.0))
    major_axis = eig.vectors[:, major_index]
    pa = mod(rad2deg(atan(major_axis[1], major_axis[2])), 180)
    return major, minor, pa
end

function formathms(αas::Real)
    total_ms = mod(round(Int, αas * 1_000 / 15), 86_400_000)
    h, rem_ms = divrem(total_ms, 3_600_000)
    m, rem_ms = divrem(rem_ms, 60_000)
    return @sprintf("%02d:%02d:%06.3f", h, m, rem_ms / 1_000)
end

function formatdms(δas::Real)
    sign = signbit(δas) ? '-' : '+'
    total_ms = round(Int, abs(δas) * 1_000)
    d, rem_ms = divrem(total_ms, 3_600_000)
    m, rem_ms = divrem(rem_ms, 60_000)
    return @sprintf("%c%02d:%02d:%05.2f", sign, d, m, rem_ms / 1_000)
end

function ephemerisnumber(x::Real, width::Int, digits::Int)
    isfinite(x) || return " " ^ width
    value = @sprintf("%.*f", digits, x)
    length(value) <= width && return lpad(value, width)
    return lpad(@sprintf("%.2e", x), width)
end

function ephemerisoffsets(days::Real, step::Real)
    offsets = collect(0.0:step:days)
    isempty(offsets) && push!(offsets, 0.0)
    if days - last(offsets) > 10eps(Float64) * max(1.0, abs(days))
        push!(offsets, Float64(days))
    end
    return offsets
end

function printpostfitephemeris(orbit::LeastSquaresOrbit, params::Parameters, H::Real,
                               days::Real, step::Real, obs)
    days > 0 || return nothing
    _, start = minmaxdates(orbit)
    dates = [start + Millisecond(round(Int, offset * PlanetaryEphemeris.daysec * 1_000))
             for offset in ephemerisoffsets(days, step)]
    times = dtutc2days.(dates)
    scalar_eph = postfitpropagation(orbit, minimum(times), maximum(times), params)
    jet_eph = postfitpropagation(orbit, minimum(times), maximum(times), params; jet = true)
    xva = et -> postfitstatekmsec(scalar_eph, et)

    printitle("Post-fit ephemeris", "*")
    println("Observatory: ", obs.code, " (", obs.name, ")",
            "; times are UTC; RA/Dec are astrometric J2000.")
    println("Rate is arcsec/min; elevation, elongations and PA are degrees; distances are au.")
    println("SigMaj/SigMin are formal linearized 1-sigma sky-plane axes in arcsec; SigPA is east of north.")
    println(
        rpad("Date UTC", 20), "  ", rpad("RA", 12), "  ", rpad("Dec", 12), "  ",
        lpad("Elev", 6), "  ", lpad("Rate", 8), "  ", lpad("PA", 6), "  ",
        lpad("SolEl", 6), "  ", lpad("LunEl", 6), "  ", lpad("GeoDist", 9), "  ",
        lpad("r", 8), "  ", lpad("V", 6), "  ", lpad("SigMaj", 10), "  ",
        lpad("SigMin", 10), "  ", lpad("SigPA", 6),
    )
    for (date, t) in zip(dates, times)
        αas, δas = compute_radec(obs, date;
            xvs = et -> denseephstatekmsec(params.eph_su, et),
            xve = et -> denseephstatekmsec(params.eph_ea, et),
            xva,
        )
        αdot, δdot = computedradecrate(obs, date, xva, params)
        vα = 60 * αdot * cos(arcsec2rad(δas))
        vδ = 60 * δdot
        rate = motionspeed(vα, vδ)
        pa = positionangledeg(vα, vδ)
        geometry = ephemerisgeometry(t, postfitstate(scalar_eph, t)[1:3], params)
        elevation = elevationdeg(obs, date, αas, δas)
        phase = deg2rad(geometry.phase_angle)
        Φ = NEOs.phase_integral(phase; slope = params.slope)
        V = H + 5 * log10(geometry.geocentric_distance * geometry.heliocentric_distance) -
            2.5 * log10(Φ)
        σmajor, σminor, σpa = skyplaneuncertainty(obs, date, jet_eph, orbit, params)
        println(
            rpad(Dates.format(date, "yyyy-mm-ddTHH:MM:SS"), 20), "  ",
            rpad(formathms(αas), 12), "  ", rpad(formatdms(δas), 12), "  ",
            ephemerisnumber(elevation, 6, 1), "  ", ephemerisnumber(rate, 8, 2), "  ",
            ephemerisnumber(pa, 6, 1), "  ",
            ephemerisnumber(geometry.solar_elongation, 6, 1), "  ",
            ephemerisnumber(geometry.lunar_elongation, 6, 1), "  ",
            ephemerisnumber(geometry.geocentric_distance, 9, 6), "  ",
            ephemerisnumber(geometry.heliocentric_distance, 8, 4), "  ",
            ephemerisnumber(V, 6, 2), "  ",
            ephemerisnumber(σmajor, 10, 3), "  ",
            ephemerisnumber(σminor, 10, 3), "  ",
            ephemerisnumber(σpa, 6, 1),
        )
    end
    println("")
    return nothing
end

function alongcrossrate(vαobs::Real, vδobs::Real, vαeph::Real, vδeph::Real)
    all(isfinite, (vαobs, vδobs, vαeph, vδeph)) || return NaN, NaN
    speed = hypot(vαeph, vδeph)
    iszero(speed) && return NaN, NaN
    uα, uδ = vαeph / speed, vδeph / speed
    dvα, dvδ = vαobs - vαeph, vδobs - vδeph
    return dvα * uα + dvδ * uδ, -dvα * uδ + dvδ * uα
end

motionspeed(vα::Real, vδ::Real) = all(isfinite, (vα, vδ)) ? hypot(vα, vδ) : NaN

function motionratevalue(x::Real, width::Int = 11)
    isfinite(x) || return " " ^ width
    return lpad(@sprintf("%+.2f", x), width)
end

function motionanglevalue(x::Real, width::Int = 7)
    isfinite(x) || return " " ^ width
    return lpad(@sprintf("%.1f", x), width)
end

function motionelevationvalue(x::Real, width::Int = 7)
    isfinite(x) || return " " ^ width
    return lpad(@sprintf("%+.1f", x), width)
end

function motiondistancevalue(x::Real, width::Int = 9)
    isfinite(x) || return " " ^ width
    return lpad(@sprintf("%.5f", x), width)
end

function motionarcvalue(x::Real, width::Int = 9)
    isfinite(x) || return " " ^ width
    return lpad(@sprintf("%.2f", x), width)
end

motiontrackletindices(orbit::LeastSquaresOrbit) = opticalindices.(orbit.tracklets)

"""
    trackletrms(idxs, orbit)

Return the unweighted, per-coordinate positional RMS [arcsec] for the observations
at `idxs`, including outliers. Return `NaN` if no observations or finite residuals
are available for the complete tracklet.
"""
function trackletrms(idxs::AbstractVector{Int}, orbit::LeastSquaresOrbit)
    isempty(idxs) && return NaN
    offsets = residualarcsec.(orbit.ores[idxs])
    all(offset -> all(isfinite, offset), offsets) || return NaN
    return sqrt(sum(α^2 + δ^2 for (α, δ) in offsets) / (2length(offsets)))
end

function trackletmotion(idxs::AbstractVector{Int}, orbit::LeastSquaresOrbit,
                        params::Parameters)
    idxs = sort(collect(idxs), by = i -> date(orbit.optical[i]))
    optical = orbit.optical[idxs]
    dates = date.(optical)
    jds = dtutc2jdtdb.(dates)
    t0 = mean(jds)
    tmin = @. (jds - t0) * 1_440
    span = (maximum(dates) - minimum(dates)).value / 60_000
    magnitudes = filter(isfinite, mag.(optical))
    δref = mean(dec.(optical))

    αobs = rad2arcsec.(ra.(optical))
    δobs = rad2arcsec.(dec.(optical))
    ξobs, ηobs = tangentoffsetsarcsec(αobs, δobs, δref)
    vαobs = linearslope(tmin, ξobs)
    vδobs = linearslope(tmin, ηobs)

    if length(optical) == 1
        αdot, δdot = computedradecrate(only(optical), orbit, params)
        vαeph, vδeph = 60 * αdot * cos(dec(only(optical))), 60 * δdot
    else
        eph = [computedradecarcsec(x, orbit, params) for x in optical]
        αeph = first.(eph)
        δeph = last.(eph)
        ξeph, ηeph = tangentoffsetsarcsec(αeph, δeph, δref)
        vαeph = linearslope(tmin, ξeph)
        vδeph = linearslope(tmin, ηeph)
    end

    dAT, dCT = alongcrossrate(vαobs, vδobs, vαeph, vδeph)
    geometry = ephemerisgeometry(t0 - PE.J2000, orbit, params)
    return (
        date = jdtdb2dtutc(t0),
        observatory = observatorycode(first(optical)),
        nobs = length(idxs),
        nout = count(isoutlier, orbit.ores[idxs]),
        span = span,
        rms = trackletrms(idxs, orbit),
        mag = isempty(magnitudes) ? NaN : mean(magnitudes),
        elevation = elevationdeg(observatory(first(optical)), jdtdb2dtutc(t0),
                                 orbit, params),
        solar_elongation = geometry.solar_elongation,
        lunar_elongation = geometry.lunar_elongation,
        geocentric_distance = geometry.geocentric_distance,
        arcobs = motionspeed(vαobs, vδobs) * span,
        arceph = motionspeed(vαeph, vδeph) * span,
        vαobs = vαobs,
        vδobs = vδobs,
        speedobs = motionspeed(vαobs, vδobs),
        vαeph = vαeph,
        vδeph = vδeph,
        speedeph = motionspeed(vαeph, vδeph),
        dAT = dAT,
        dCT = dCT,
        PAobs = positionangledeg(vαobs, vδobs),
        PAeph = positionangledeg(vαeph, vδeph),
    )
end

function printmotionbytracklet(orbit::LeastSquaresOrbit, params::Parameters)
    printitle("Motion by tracklet", "*")
    println("Rates and dAT/dCT are arcsec/min; RMS and POS arclengths are arcsec; elevation, elongations and PA are degrees; GeoDist is au.")
    println("RAcosD is dRA*cosDec; dAT/dCT are observed-minus-ephemeris rates.")
    println("RMS is the per-coordinate positional RMS over all observations in the tracklet, including outliers; Span is minutes; Mag is the mean reported magnitude, without band conversion.")
    header = string(
        rpad("Date", 6), "  ", rpad("Obs", 3), "  ", lpad("N", 3), "  ",
        lpad("Out", 3), "  ", lpad("Span", 8), "  ", lpad("RMS", 8), "  ",
        lpad("Mag", 6), "  ", lpad("Elev", 7), "  ",
        lpad("SolEl", 7), "  ", lpad("LunEl", 7), "  ", lpad("GeoDist", 9), "  ",
        lpad("Arc obs", 9), "  ",
        lpad("RAcosD obs", 11), "  ", lpad("Dec obs", 9), "  ", lpad("Rate obs", 9), "  ",
        lpad("Rate eph", 9), "  ", lpad("PAobs", 7), "  ", lpad("PAeph", 7), "  ",
        lpad("dAT", 9), "  ", lpad("dCT", 9)
    )
    println(header)
    for idxs in motiontrackletindices(orbit)
        m = trackletmotion(idxs, orbit, params)
        @printf("%-6s  %-3s  %3d  %3d  %8.1f  %s  %s  %s  %s  %s  %s  %s  %s  %s  %s  %s  %s  %s  %s  %s\n",
                Dates.format(m.date, dateformat"yymmdd"), m.observatory, m.nobs, m.nout,
                m.span, motionarcvalue(m.rms, 8), motionarcvalue(m.mag, 6),
                motionelevationvalue(m.elevation),
                motionanglevalue(m.solar_elongation), motionanglevalue(m.lunar_elongation),
                motiondistancevalue(m.geocentric_distance), motionarcvalue(m.arcobs),
                motionratevalue(m.vαobs), motionratevalue(m.vδobs, 9),
                motionratevalue(m.speedobs, 9), motionratevalue(m.speedeph, 9),
                motionanglevalue(m.PAobs), motionanglevalue(m.PAeph),
                motionratevalue(m.dAT, 9), motionratevalue(m.dCT, 9))
    end
    println("")
    return nothing
end

residualsignchar(x::Real, ax::Real) = iszero(ax) ? ' ' : x > 0 ? '+' : x < 0 ? '-' : ' '

function mpeclikeresidualvalue(x::Real)
    if !isfinite(x)
        return "  NaN"
    end
    ax = abs(x)
    if ax < 60
        rounded = round(ax; digits = 1)
        return @sprintf("%4.1f%c", rounded, residualsignchar(x, rounded))
    else
        rounded = round(ax / 3600; digits = 2)
        return rounded < 10 ? @sprintf("%4.2f%c", rounded, residualsignchar(x, rounded)) :
                              @sprintf("%5.2f%c", rounded, residualsignchar(x, rounded))
    end
end

function magnituderesiduals(orbit::LeastSquaresOrbit, H::Real, params::Parameters)
    res = fill(NaN, length(orbit.optical))
    isfinite(H) || return res
    for i in eachindex(orbit.optical)
        optical = orbit.optical[i]
        observed_v = mag(optical) + vconversion(optical)
        isfinite(observed_v) || continue
        t = dtutc2days(optical)
        xa = orbit(t)[1:3]
        xe = params.eph_ea(t)[1:3]
        xs = params.eph_su(t)[1:3]
        d_BS = norm(xa - xs)
        d_OS = norm(xe - xs)
        d_BO = norm(xa - xe)
        phase = acos(clamp((d_BO^2 + d_BS^2 - d_OS^2) / (2 * d_BO * d_BS), -1, 1))
        phase_integral = NEOs.phase_integral(phase; slope = params.slope)
        isfinite(phase_integral) && phase_integral > 0 || continue
        computed_v = H + 5 * log10(d_BS * d_BO) - 2.5 * log10(phase_integral)
        res[i] = observed_v - computed_v
    end
    return res
end

function mpeclikemagresidualvalue(x::Real)
    isfinite(x) || return "      "
    signchar = x < 0 ? '-' : '+'
    return lpad(@sprintf("%c%.2f", signchar, abs(x)), 6)
end

function mpeclikedatecode(x::AbstractOpticalAstrometry)
    return Dates.format(date(x), dateformat"yymmdd")
end

function mpeclikeresidualheader(include_track::Bool, include_mags::Bool)
    parts = String[lpad("RA", 5), lpad("Dec", 5)]
    if include_track
        append!(parts, (lpad("AT", 5), lpad("CT", 5)))
    end
    if include_mags
        push!(parts, lpad("Mag", 6))
    end
    return string(rpad("Date", 6), "  ", rpad("Obs", 3), "  ", join(parts, "  "))
end

function mpeclikeresidualentry(x::AbstractOpticalAstrometry, res::NEOs.OpticalResidual,
                               radec::Tuple{<:Real, <:Real},
                               atct::Union{Nothing, Tuple{<:Real, <:Real}} = nothing,
                               magres::Union{Nothing, Real} = nothing)
    αs, δs = mpeclikeresidualvalue.(radec)
    parts = String[αs, δs]
    if !isnothing(atct)
        ats, cts = mpeclikeresidualvalue.(atct)
        append!(parts, (ats, cts))
    end
    if !isnothing(magres)
        push!(parts, mpeclikemagresidualvalue(magres))
    end
    values = join(parts, "  ")
    values = isoutlier(res) ? "($values)" : " $values "
    return string(rpad(mpeclikedatecode(x), 6), "  ",
                  rpad(string(observatorycode(x)), 3), " ", values)
end

function printmpeclikeresiduals(orbit::LeastSquaresOrbit, H::Real, params::Parameters;
                                include_mags::Bool = true,
                                include_track::Bool = true)
    title = if include_track
        include_mags ? "Residuals in seconds of arc (RA, Dec, AT, CT) and magnitudes" :
                       "Residuals in seconds of arc (RA, Dec, AT, CT)"
    else
        include_mags ? "Residuals in seconds of arc and magnitudes" :
                       "Residuals in seconds of arc"
    end
    printitle(title, "*")
    perm = sortperm(collect(eachindex(orbit.optical)), by = i -> date(orbit.optical[i]))
    magres = include_mags ? magnituderesiduals(orbit, H, params) : nothing
    radec = [residualarcsec(orbit.ores[i]) for i in perm]
    atct = include_track ?
        [alongcrossresidualarcsec(orbit.optical[i], orbit.ores[i], orbit, params) for i in perm] :
        nothing
    entries = [mpeclikeresidualentry(orbit.optical[i], orbit.ores[i], radec[j],
                                     include_track ? atct[j] : nothing,
                                     include_mags ? magres[i] : nothing)
               for (j, i) in enumerate(perm)]
    if isempty(entries)
        println("")
        return nothing
    end
    entry_width = include_mags ? (include_track ? 54 : 40) : (include_track ? 45 : 31)
    nrows = ceil(Int, length(entries) / 3)
    ncols = ceil(Int, length(entries) / nrows)
    header = mpeclikeresidualheader(include_track, include_mags)
    println(join(rpad.(fill(header, ncols), entry_width)))
    for i in 1:nrows
        row = String[]
        for j in i:nrows:length(entries)
            push!(row, entries[j])
        end
        println(join(rpad.(row, entry_width)))
    end
    println("")
    return nothing
end

function pystringliteral(s::AbstractString)
    return string('"', replace(s, "\\" => "\\\\", "\"" => "\\\""), '"')
end

function pyele220arg(x::AbstractString)
    return pystringliteral(x)
end

function pyele220arg(x::Integer)
    return string(x)
end

function pyele220arg(x::Real)
    isfinite(x) && return @sprintf("%.15g", x)
    isnan(x) && return "float(\"nan\")"
    return x > 0 ? "float(\"inf\")" : "float(\"-inf\")"
end

function ele220inputname(input::AbstractString, format::AbstractString,
                         fallback::AbstractString)
    if isfile(input) && format == "mpc80"
        line = rpad(readline(input), 12)
        return strip(line[6:12])
    end
    return fallback
end

function notoutoptical(orbit::LeastSquaresOrbit)
    return [orbit.optical[i] for i in eachindex(orbit.optical) if !isoutlier(orbit.ores[i])]
end

function ele220argumentlist(name::AbstractString, orbit::LeastSquaresOrbit, kep, H::Real,
                            params::Parameters, gap_days::Int)
    optical = notoutoptical(orbit)
    isempty(optical) && throw(ArgumentError("Cannot build ele220 arguments with zero fitted observations"))
    tbegin, tend = extrema(date.(optical))
    args = Any[
        name,
        timeperipass(kep) + 2_400_000.5,
        mod(meananomaly(kep), 360),
        mod(argperi(kep), 360),
        mod(longascnode(kep), 360),
        inclination(kep),
        pericenter(kep),
        eccentricity(kep),
        H,
        NEOs.opticalrms(orbit),
        length(optical),
        length(apparitions(collect(optical), Day(gap_days))),
        dtutc2jdtdb(tbegin),
        dtutc2jdtdb(tend),
        epoch(kep) + 2_400_000.5,
        ishyperbolic(kep) ? 9 : uncertaintyparameter(orbit, params),
    ]
    return join(pyele220arg.(args), ", ")
end

function printele220arguments(name::AbstractString, orbit::LeastSquaresOrbit, kep, H::Real,
                              params::Parameters, gap_days::Int)
    printitle("MPC ele220 arguments", "*")
    println(ele220argumentlist(name, orbit, kep, H, params, gap_days))
    println("")
    return nothing
end

function propagatedsigma(kep, gradient::AbstractVector{<:Real})
    variance = dot(gradient, NEOs.covariance(kep) * gradient)
    if variance < 0
        return abs(variance) <= 100 * eps(typeof(float(variance))) ? 0.0 : NaN
    end
    return sqrt(variance)
end

function pericentersigma(kep)
    gradient = zeros(length(elements(kep)))
    if iselliptic(kep)
        a, e = semimajoraxis(kep), eccentricity(kep)
        gradient[1] = 1 - e
        gradient[2] = -a
    else
        gradient[1] = 1
    end
    return propagatedsigma(kep, gradient)
end

function timeperipasssigma(kep)
    gradient = zeros(length(elements(kep)))
    if iselliptic(kep)
        a, M, n = semimajoraxis(kep), meananomaly(kep), meanmotion(kep)
        gradient[1] = -3 * M / (2 * a * n)
        gradient[6] = -1 / n
    else
        gradient[6] = 1
    end
    return propagatedsigma(kep, gradient)
end

function tisserandjupiter(kep; a_jupiter::Real = JUPITER_SEMIMAJOR_AXIS_AU)
    a, e, inc = semimajoraxis(kep), eccentricity(kep), inclination(kep)
    radicand = (a / a_jupiter) * (1 - e^2)
    radicand < 0 && return NaN
    return a_jupiter / a + 2 * cosd(inc) * sqrt(radicand)
end

function tisserandjupitersigma(kep; a_jupiter::Real = JUPITER_SEMIMAJOR_AXIS_AU)
    a, e, inc = semimajoraxis(kep), eccentricity(kep), inclination(kep)
    radicand = (a / a_jupiter) * (1 - e^2)
    radicand <= 0 && return NaN
    root = sqrt(radicand)
    dT_da = -a_jupiter / a^2 + cosd(inc) * (1 - e^2) / (a_jupiter * root)
    dT_de = -2 * a * e * cosd(inc) / (a_jupiter * root)
    dT_di = -2 * root * sind(inc) * (pi / 180)
    gradient = zeros(length(elements(kep)))
    if iselliptic(kep)
        gradient[1] = dT_da
        gradient[2] = dT_de
    else
        q = pericenter(kep)
        da_dq = 1 / (1 - e)
        da_de = q / (1 - e)^2
        gradient[1] = dT_da * da_dq
        gradient[2] = dT_de + dT_da * da_de
    end
    gradient[3] = dT_di
    return propagatedsigma(kep, gradient)
end

function heliocentricc3(kep)
    return -gm(kep) / semimajoraxis(kep)
end

function heliocentricc3sigma(kep)
    μ, a = gm(kep), semimajoraxis(kep)
    gradient = zeros(length(elements(kep)))
    if iselliptic(kep)
        gradient[1] = μ / a^2
    else
        q, e = pericenter(kep), eccentricity(kep)
        gradient[1] = -μ * (e - 1) / q^2
        gradient[2] = μ / q
    end
    return propagatedsigma(kep, gradient)
end

function geocentricc3(attr)
    _, δdeg, vαdeg, vδdeg, ρ, vρ = elements(attr)
    δ = deg2rad(δdeg)
    vα, vδ = deg2rad(vαdeg), deg2rad(vδdeg)
    η2 = vα^2 * cos(δ)^2 + vδ^2
    return vρ^2 + ρ^2 * η2 - 2 * gm(attr) / ρ
end

function geocentricc3sigma(attr)
    _, δdeg, vαdeg, vδdeg, ρ, vρ = elements(attr)
    δ = deg2rad(δdeg)
    vα, vδ = deg2rad(vαdeg), deg2rad(vδdeg)
    η2 = vα^2 * cos(δ)^2 + vδ^2
    gradient = zeros(length(elements(attr)))
    gradient[2] = -2 * ρ^2 * vα^2 * cos(δ) * sin(δ) * (pi / 180)
    gradient[3] = 2 * ρ^2 * vα * cos(δ)^2 * (pi / 180)
    gradient[4] = 2 * ρ^2 * vδ * (pi / 180)
    gradient[5] = 2 * ρ * η2 + 2 * gm(attr) / ρ^2
    gradient[6] = 2 * vρ
    return propagatedsigma(attr, gradient)
end

function c3classification(c3::Real, σ::Real)
    isfinite(c3) && isfinite(σ) && σ >= 0 || return "classification unavailable"
    c3 + σ < 0 && return "two-body bound at >1σ"
    c3 - σ > 0 && return "two-body unbound at >1σ"
    return "bound/unbound indeterminate at 1σ"
end

function printc3(label::AbstractString, c3::Real, σ::Real)
    c3_km, σ_km = C3_AUDAY2_TO_KMSEC2 .* (c3, σ)
    println(rpad(label, 10), "= ", @sprintf("%+.8E", c3_km), " +/- ",
            @sprintf("%.8E", σ_km), " km²/s² (", c3classification(c3, σ), ")")
    return nothing
end

keplerianelementnames(kep) =
    iselliptic(kep) ? ["a", "e", "i", "ω", "Ω", "M"] :
                      ["q", "e", "i", "ω", "Ω", "tp"]

function snrratio(nominal::Real, uncertainty::Real)
    isfinite(nominal) && isfinite(uncertainty) && uncertainty >= 0 || return NaN
    iszero(uncertainty) && return iszero(nominal) ? NaN : Inf
    return abs(nominal) / uncertainty
end

function snrvalue(x::Real)
    isnan(x) && return lpad("NaN", 16)
    isinf(x) && return lpad("Inf", 16)
    return lpad(@sprintf("%.6E", x), 16)
end

function printkepleriansnrs(kep)
    rows = collect(zip(keplerianelementnames(kep), elements(kep), sigmas(kep)))
    names = first.(rows)
    if !("q" in names)
        push!(rows, ("q", pericenter(kep), pericentersigma(kep)))
    end
    if !("tp" in names)
        push!(rows, ("tp", timeperipass(kep), timeperipasssigma(kep)))
    end
    push!(rows, ("Tj", tisserandjupiter(kep), tisserandjupitersigma(kep)))

    printitle("Keplerian SNRs", "*")
    println("SNR = |nominal value| / uncertainty")
    println(rpad("Variable", 12), lpad("SNR", 16))
    for (name, nominal, uncertainty) in rows
        println(rpad(name, 12), snrvalue(snrratio(nominal, uncertainty)))
    end
    println("")
    return nothing
end

function orbitapptype(apps::AbstractApparitionVector, params::Parameters,
                      obs_sigmas::Dict{String, Float64};
                      all_seeds::Bool = false,
                      cometary_nongravs::Bool = false,
                      max_tracklet_rms_factor::Real = 1.5,
                      max_tracklet_shift_arcsec::Real = 0.2,
                      max_rms_jump_factor::Real = MAX_RMS_REGRESSION_FACTOR,
                      max_rms_jump_arcsec::Real = MAX_RMS_REGRESSION_ARCSEC)
    napps = length(apps)
    napps > 0 || throw(ArgumentError("At least one apparition is required"))
    return orbitapptype(Val(min(napps, 3)), apps, params, obs_sigmas;
                        all_seeds, cometary_nongravs, max_tracklet_rms_factor, max_tracklet_shift_arcsec,
                        max_rms_jump_factor, max_rms_jump_arcsec)
end

function orbitapptype(::Val{1}, apps::AbstractApparitionVector, params::Parameters,
                      obs_sigmas::Dict{String, Float64};
                      all_seeds::Bool = false,
                      cometary_nongravs::Bool = false,
                      max_tracklet_rms_factor::Real = 1.5,
                      max_tracklet_shift_arcsec::Real = 0.2,
                      max_rms_jump_factor::Real = MAX_RMS_REGRESSION_FACTOR,
                      max_rms_jump_arcsec::Real = MAX_RMS_REGRESSION_ARCSEC)
    return (; orbit = singleapparition(apps, params, obs_sigmas), reference = nothing)
end

"""
    preferorbit(candidate, best, apps)

Choose between acceptable fits by observing dates, fitted apparitions, observation
count, then unweighted RMS. Count an apparition or a tracklet's date only when it
has at least two fitted observations. Use the original apparition boundaries, not
new boundaries created by rejecting observations. The caller checks that the
candidate preserves the seed apparition's residuals before comparing coverage.
"""
function preferorbit(candidate::LeastSquaresOrbit, best::Union{Nothing, LeastSquaresOrbit},
                     apps::AbstractApparitionVector)
    candidate_nrms = NEOs.nrms(candidate)
    isfinite(candidate_nrms) && candidate_nrms < MAX_ACCEPTABLE_NRMS || return best
    if isnothing(best) || !isfinite(NEOs.nrms(best)) || NEOs.nrms(best) >= MAX_ACCEPTABLE_NRMS
        return candidate
    end
    coverage = map((candidate, best)) do orbit
        optical = notoutoptical(orbit)
        fitted = Set(optical)
        napp = count(app -> count(in(fitted), NEOs.optical(app)) >= 2, apps)
        nights = Set(Date(date(trk)) for trk in reduce_tracklets(optical) if nobs(trk) >= 2)
        return (length(nights), napp, length(optical))
    end
    if coverage[1] != coverage[2]
        return coverage[1] > coverage[2] ? candidate : best
    end
    return NEOs.opticalrms(candidate) < NEOs.opticalrms(best) ? candidate : best
end

function orbitapptype(::Union{Val{2}, Val{3}}, apps::AbstractApparitionVector, params::Parameters,
                      obs_sigmas::Dict{String, Float64};
                      all_seeds::Bool = false,
                      cometary_nongravs::Bool = false,
                      max_tracklet_rms_factor::Real = 1.5,
                      max_tracklet_shift_arcsec::Real = 0.2,
                      max_rms_jump_factor::Real = MAX_RMS_REGRESSION_FACTOR,
                      max_rms_jump_arcsec::Real = MAX_RMS_REGRESSION_ARCSEC)
    optical = NEOs.optical(first(apps))
    ranked_apps = sort(copy(apps), by = apparitionrank, rev = true)
    od = overriddenod(newtonian!, NEOs.optical(first(ranked_apps)), obs_sigmas)
    first_seed = nothing
    best = nothing
    reference = nothing
    for app in ranked_apps
        updateoverriddenod!(od, NEOs.optical(app), obs_sigmas)
        orbitSA = singleapparitionseed(od, params)
        isodvalid(od, orbitSA, params) || continue
        isnothing(first_seed) && (first_seed = orbitSA)
        # Linkage reorders apparitions; keep each seed attempt independent.
        trialapps = copy(apps)
        orbitMA = bridge(trialapps, orbitSA, params, obs_sigmas;
                         max_rms_jump_factor, max_rms_jump_arcsec)
        iszero(orbitMA) && continue
        trial = length(apps) > 1 && orbitMA isa MultipleApparitionOrbit ?
                    multipleapparition(trialapps, orbitMA, params, obs_sigmas;
                                       reference = orbitSA,
                                       cometary_nongravs,
                                       max_tracklet_rms_factor, max_tracklet_shift_arcsec,
                                       max_rms_jump_factor, max_rms_jump_arcsec) :
                    (; orbit = orbitMA, reference = nothing, screened = false)
        candidate = trial.orbit
        iszero(candidate) && continue
        # All alternative seeds must preserve the same established reference.
        # Additional coverage alone must not replace it with a worse fit.
        if !isnothing(reference) &&
           istrackletregression(reference, candidate; max_factor = max_tracklet_rms_factor,
                                max_arcsec = max_tracklet_shift_arcsec)
            continue
        end
        best = isnothing(reference) && !isnothing(trial.reference) ? candidate :
               preferorbit(candidate, best, apps)
        if candidate === best && isnothing(reference)
            reference = trial.reference
        end
        # A reference-based fit has already tested the remaining data, including
        # rejected additions. Keep alternative seeds available through --all-seeds.
        if !all_seeds && candidate === best &&
           nrms(candidate) <= 1 &&
           critical_value(candidate) < params.significance &&
           all(isfinite, sigmas(candidate))
            !isnothing(reference) && trial.screened && return (; orbit = best, reference)
            noptical(candidate) == noptical(apps) || continue
            fitted = Set(candidate.optical[i] for i in eachindex(candidate.ores)
                         if !isoutlier(candidate.ores[i]))
            # Retaining an apparition only as rejected residuals is not a full-arc fit.
            all(app -> any(in(fitted), NEOs.optical(app)), apps) &&
                return (; orbit = best, reference)
        end
    end
    orbit = !isnothing(best) ? best : !isnothing(first_seed) ? first_seed :
            zero(SingleApparitionOrbit{typeof(optical)})
    return (; orbit, reference)
end

"""
    findorbit(input; format="auto", save_obs=nothing, obs_sigma=String[], epoch=nothing,
              gap_days=15, nongravs=false, srp_nongravs=false,
              cometary_nongravs=false, exclude_fit="", force_all_fit=false, all_seeds=false,
              max_rej_perc=33.3,
              max_tracklet_rms_factor=1.5, max_tracklet_shift_arcsec=0.2,
              max_rms_jump_factor=1.5, max_rms_jump_arcsec=0.5)

Fit optical astrometry from one file or a combination of MPC designations and current
NEOCP identifiers. Supply a vector of identifiers or join them with `=` in a string.
Return the orbit, parameters, elements, absolute magnitude and exclusion information,
plus `sources`, which retains the observations for each input. `save_obs` optionally
writes the combined, sorted observations before fitting. With `format="auto"`,
remote data use ADES for `.xml` output or MPC80 for `.obs` output; without saving,
remote data default to ADES. Local file formats are detected from their contents.
Saving does not overwrite files or convert formats. `exclude_fit` specifies MPC80
input file lines, as with the command-line `-x` option; `obs_sigma` accepts strings
such as `["X05=0.1"]`. `epoch` is a Julian Date in TDB. `max_rej_perc` sets the
maximum automatic rejection percentage (0 to 100) throughout the fit, including
preliminary orbits and linkage refinement. It does not change rejection thresholds
or the observations explicitly excluded with `exclude_fit`.
For fast-moving, short arcs, try an Earth-bound starting orbit on all observations
before rejecting any. Keep it only with a valid covariance, acceptable
residuals and geocentric energy negative by more than three formal uncertainties.
Rejection, if needed, follows the requested settings. Otherwise use the usual
preliminary methods. Radiation pressure is fitted only if requested.
If a single apparition with four to eight tracklets has no preliminary orbit,
try leaving out one tracklet within the rejection budget. Only a unique fit
with inconsistent held-out positions is accepted. `force_all_fit` skips this retry.

Progress and warnings are printed, but the final report and orbit saving are separate:
use `printreport(result)` and `saveorbit(filename, result)`. Repeated calls in the
same Julia session reuse compiled code and loaded debiasing tables. A new dynamical
model or argument type can still require compilation. Fits should be run sequentially.
If an initial apparition linkage does not converge, retry it once with gravity-only
dynamics at the seed epoch before returning to weighted-mean refinement. Successful initial
linkages do not run this retry; both attempts share the cache of completed fits.
After linking two observing nights outside the seed apparition (in one or two
additional apparitions), try the full arc with rejection active. Keep the
seed apparition as the residual reference; added bridges can be rejected. If the
full-arc attempt fails, try at most three alternative bridge choices with the same
seed, then individual tracklets if necessary. Reference-tracklet RMS and mean
residual changes are limited by `max_tracklet_rms_factor` and
`max_tracklet_shift_arcsec`, without changing weights. Set `all_seeds=true` to try
every apparition's seed; alternatives must also preserve the established reference.
With `cometary_nongravs=true`, a full-arc gravity candidate rejected by the reference
guard is first tried with cometary A1/A2/A3, under the same acceptance checks.
"""
function findorbit(input::Union{AbstractString, AbstractVector{<:AbstractString}};
        format::String = "auto", save_obs::Union{Nothing, AbstractString} = nothing,
        obs_sigma::Vector{String} = String[], epoch::Union{Nothing, Real} = nothing,
        gap_days::Int = 15, nongravs::Bool = false, srp_nongravs::Bool = false,
        cometary_nongravs::Bool = false, exclude_fit::String = "",
        force_all_fit::Bool = false, all_seeds::Bool = false,
        max_rej_perc::Real = 33.3, max_rms_jump_factor::Real = 1.5,
        max_tracklet_rms_factor::Real = 1.5, max_tracklet_shift_arcsec::Real = 0.2,
        max_rms_jump_arcsec::Real = 0.5)
    input_spec = input
    input = input isa AbstractString ? String(input) : join(input, " = ")

    # Print header
    printitle("Find an orbit from a set of optical astrometry", "=")

    # Number of workers and threads
    println("• Detected 1 worker with ", Threads.nthreads(), " thread(s)")

    # Input file or identifiers
    println("• Input astrometry file/identifiers: ", input)

    # Input astrometry format
    println("• Requested input astrometry format: ", format)

    # Observatory-specific astrometric uncertainties
    obs_sigmas = parseobssigmas(obs_sigma)
    if isempty(obs_sigmas)
        println("• Observatory sigma overrides: none")
    else
        formatted = [string(code, "=", sigma, " arcsec")
                     for (code, sigma) in sort!(collect(obs_sigmas))]
        println("• Observatory sigma overrides: ", join(formatted, ", "))
    end

    # Solution epoch
    solution_epoch = isnothing(epoch) ? nothing : Float64(epoch)
    if isnothing(solution_epoch)
        println("• Requested solution epoch: weighted mean epoch of observations")
    else
        println("• Requested solution epoch: ",
                @sprintf("%.12f", solution_epoch), " JDTDB")
    end

    # Apparition split gap
    gap_days > 0 || throw(ArgumentError("Apparition split gap must be positive"))
    println("• Apparition split gap: ", gap_days, " days")
    println("• Apparition seeds: ", all_seeds ? "try all" : "stop after a satisfactory reference/full-arc fit")

    # Final refinement dynamical model
    use_nongravs = nongravs
    use_srp_nongravs = srp_nongravs
    use_cometary_nongravs = cometary_nongravs
    if count(identity, (use_nongravs, use_srp_nongravs, use_cometary_nongravs)) > 1
        throw(ArgumentError(
            "--nongravs, --srp-nongravs and --cometary-nongravs are mutually exclusive"
        ))
    end
    final_dynamics = (use_nongravs || use_srp_nongravs || use_cometary_nongravs) ?
                     nongravs! : gravityonly!
    nongrav_scalings = use_cometary_nongravs ? COMETARY_NONGRAV_SCALINGS :
                       use_srp_nongravs ? SRP_NONGRAV_SCALINGS :
                       use_nongravs ? A2_NONGRAV_SCALINGS : (0.0, 0.0, 0.0)
    nongrav_label = use_cometary_nongravs ? "cometary A1/A2/A3" :
                    use_srp_nongravs ? "A1 only (solar radiation pressure)" :
                    use_nongravs ? "A2 only" : "none"
    println("• Final refinement dynamical model: ", final_dynamics,
            " (nongravs: ", nongrav_label, ")")

    # Observations excluded from fit
    exclude_fit_spec = exclude_fit
    if isempty(strip(exclude_fit_spec))
        println("• Observations excluded from fit: none")
    else
        println("• Requested observations excluded from fit: ", exclude_fit_spec)
    end

    max_rej_perc = Float64(max_rej_perc)
    isfinite(max_rej_perc) && 0 <= max_rej_perc <= 100 ||
        throw(ArgumentError("--max-rej-perc must be finite and between 0 and 100"))
    println("• Maximum automatic rejection percentage: ", max_rej_perc, "%")
    force_all_fit && println("• Final refinement will keep all fitted observations if it converges")
    max_rms_jump_factor = Float64(max_rms_jump_factor)
    max_rms_jump_arcsec = Float64(max_rms_jump_arcsec)
    max_rms_jump_factor >= 1 ||
        throw(ArgumentError("--max-rms-jump-factor must be at least 1"))
    max_rms_jump_arcsec >= 0 ||
        throw(ArgumentError("--max-rms-jump-arcsec must be non-negative"))
    println("• RMS jump guard: factor ", max_rms_jump_factor,
            ", active above ", max_rms_jump_arcsec, " arcsec")
    isfinite(max_tracklet_rms_factor) && max_tracklet_rms_factor >= 1 ||
        throw(ArgumentError("--max-tracklet-rms-factor must be finite and at least 1"))
    isfinite(max_tracklet_shift_arcsec) && max_tracklet_shift_arcsec >= 0 ||
        throw(ArgumentError("--max-tracklet-shift-arcsec must be finite and non-negative"))
    println("• Reference-tracklet guard: factor ", max_tracklet_rms_factor,
            ", additional allowance ", max_tracklet_shift_arcsec, " arcsec")

    # Global initial time
    global_initial_time = now()
    println("• Run started at ", global_initial_time)

    # Load optical astrometry
    (; optical, format, sources) = loadorbitastrometry(input_spec; format, save_obs, exclude_fit)
    println("• Loaded ", length(optical), " ", uppercase(format), " optical observations")
    filter!(!isdeprecated, optical)
    isempty(optical) && throw(ArgumentError("No non-deprecated optical observations available for fitting"))
    sort!(optical)
    present_codes = Set(observatory(obs).code for obs in optical)
    unused_codes = sort!([code for code in keys(obs_sigmas) if !(code in present_codes)])
    isempty(unused_codes) || println("• Warning: unused observatory sigma override(s): ",
                                     join(unused_codes, ", "))
    fit_excluded = lineexcludedindices(exclude_fit_spec, input, optical, format)
    fit_optical = isempty(fit_excluded) ? optical :
                  optical[includedindices(length(optical), fit_excluded)]
    if !isempty(fit_excluded)
        println("• Excluding ", length(fit_excluded),
                " observation(s) from the fit; residuals will be kept in output")
    end
    arc_days = numberofdays(optical)
    split_gap_days = arc_days <= 2 * gap_days ? max(gap_days, ceil(Int, arc_days) + 1) :
                     gap_days
    if split_gap_days != gap_days
        println("• Effective apparition split gap: ", split_gap_days,
                " days (single short arc)")
    end

    # Parameters
    params = Parameters(
        maxsteps = 20_000, order = 15, abstol = 1E-12, parse_eqs = true,
        coeffstol = Inf, bwdoffset = 1.0, fwdoffset = 0.05,
        marsden_radial = use_cometary_nongravs ? COMETARY_MARSDEN_RADIAL :
                         (1.0, 1.0, 2.0, 0.0, 0.0),
        gaussorder = 2, safegauss = true, refscale = :log,
        mmovorder = 2, mmoviter = 500, mmovQtol = 1E-5,
        jtlsorder = 2, jtlsmask = false, jtlsiter = 20, lsiter = 30,
        jtlsproject = true, significance = 0.99, verbose = true,
        outrej = true, χ2_rec = 8.21, χ2_rej = 9.21, fudge = 100.0,
        max_per = max_rej_perc
    )

    # Split observational arc into apparitions
    apps = apparitions(fit_optical, Day(split_gap_days))
    # Try Earth-only motion before the preliminary heliocentric fits. Use the
    # requested gravity or SRP model, not two-body motion, for fitting the data.
    trial = length(apps) == 1 && !all_seeds && !use_cometary_nongravs && !use_nongravs ?
            geocentrictrial(fit_optical) : nothing
    refinement_params = params
    geo = nothing
    if !isnothing(trial)
        gp = Parameters(params; marsden_scalings=nongrav_scalings, threads=false,
                        bwdoffset=0.05, maxsteps=min(params.maxsteps, 1024),
                        outrej=params.outrej && !force_all_fit)
        geo = try
            geocentricseed(trial, final_dynamics, fit_optical, gp, obs_sigmas)
        catch err
            # A failed propagation may leave no residuals for least squares.
            err isa Union{ArgumentError, DomainError, SingularException, PosDefException,
                          LinearAlgebra.LAPACKException} || rethrow()
            nothing
        end
        !isnothing(geo) && (refinement_params = gp)
    end
    if isnothing(geo)
        (; orbit, reference) = orbitapptype(apps, params, obs_sigmas;
            all_seeds, cometary_nongravs, max_tracklet_rms_factor, max_tracklet_shift_arcsec,
            max_rms_jump_factor, max_rms_jump_arcsec)
    else
        orbit, reference = geo, nothing
    end
    # The reference-based gravity fit already tested all additions. Do not undo
    # its selection by repeating the same full-arc attempt during final refinement.
    refinement_optical = !isnothing(reference) && !force_all_fit &&
                         final_dynamics === gravityonly! ? orbit.optical : fit_optical
    if iszero(orbit) && length(apps) == 1 && !force_all_fit && max_rej_perc > 0
        seed = trackletholdoutseed(fit_optical, params, obs_sigmas)
        if !isnothing(seed)
            orbit = seed
            refinement_optical = seed.optical
            # Count the omitted tracklet against the same total rejection budget.
            n = length(fit_optical)
            remaining = round(Int, params.max_per * n / 100) - (n - noptical(seed))
            refinement_params = Parameters(params; max_per = 100 * remaining / noptical(seed))
        end
    end
    iszero(orbit) && error("Unable to determine a preliminary orbit from the fitted observations")
    if isnothing(geo) || (!force_all_fit && max_rej_perc > 0)
        orbit = finalrefinement(final_dynamics, orbit, refinement_optical, refinement_params, obs_sigmas;
            marsden_scalings = nongrav_scalings,
            reference, max_tracklet_rms_factor, max_tracklet_shift_arcsec,
            force_all_fit, max_rms_jump_factor, max_rms_jump_arcsec,
            full_arc = !isnothing(reference) && noptical(orbit) == length(fit_optical))
    end

    # JTLS fits at the weighted mean observational epoch; only shift when requested.
    if !isnothing(solution_epoch)
        try
            orbit = shiftepoch(orbit, solution_epoch, params; beyondarc = true)
        catch err
            println("• Could not shift final orbit epoch; keeping orbit at fitted epoch (",
                    typeof(err), ")")
        end
    end
    # Compute elements and H before attaching held-out observations because H currently
    # uses every optical observation and does not inspect residual outlier flags.
    kep = keplerian(orbit, params)
    attr = attributable(orbit, params)
    H, dH = absolutemagnitude(orbit, params)
    full_residuals_attached = false
    auto_excluded = missingopticalindices(orbit, optical)
    residual_excluded = sort!(unique!(vcat(fit_excluded, auto_excluded)))
    if !isempty(auto_excluded)
        println("• Keeping ", length(auto_excluded),
                " automatically skipped observation(s) as outliers in residual output")
    end
    if !isempty(residual_excluded)
        try
            orbit = attachfullresiduals(
                orbit, optical, residual_excluded, params, obs_sigmas
            )
            full_residuals_attached = true
        catch err
            @warn "Could not compute residuals for held-out observations; saving fit-only orbit" exception = (err, catch_backtrace())
        end
    end
    ele220_name = ele220inputname(input, format, designation(orbit))
    return (; orbit, params, kep, attr, H, dH, optical, fit_excluded,
              residual_excluded, full_residuals_attached, ele220_name, gap_days,
              input, format, sources, started_at = global_initial_time, finished_at = now())
end

"""
    printreport(result; ephem_days=0.0, ephem_step=1.0, ephem_obscode="500",
                include_mags=true, include_track=true)

Print the final orbit, derived quantities, tracklet motion and residuals without
repeating the fit. A positive `ephem_days` also computes a post-fit ephemeris with
sky-plane uncertainties. Ephemeris steps are in days and `ephem_obscode` is an MPC
observatory code. Reporting can be timed separately from `findorbit`.
"""
function printreport(result; ephem_days::Real = 0.0, ephem_step::Real = 1.0,
        ephem_obscode::String = "500", include_mags::Bool = true,
        include_track::Bool = true)
    (; orbit, params, kep, attr, H, dH, ele220_name, gap_days) = result
    ephem_days = Float64(ephem_days)
    ephem_step = Float64(ephem_step)
    ephem_days >= 0 || throw(ArgumentError("--ephem-days must be non-negative"))
    ephem_step > 0 || throw(ArgumentError("--ephem-step must be positive"))
    ephem_observatory = ephem_days > 0 ? search_observatory_code(ephem_obscode) : nothing
    if ephem_days > 0 && NEOs.isunknown(ephem_observatory)
        throw(ArgumentError("Unknown MPC observatory code for --ephem-obscode: $ephem_obscode"))
    end
    printitle("Final orbit", "*")
    println(summary(orbit))
    if hasproperty(result, :sources) && length(result.sources) > 1
        fitted = Set(notoutoptical(orbit))
        for (id, observations) in result.sources
            println("• ", id, ": ", count(in(fitted), observations), " fitted / ",
                    length(observations), " fetched observations")
        end
    end

    # Print heliocentric ecliptic Keplerian elements (plus q, tp)
    printitle("Keplerian elements", "*")
    println(kep)
    println("q  = ", @sprintf("%+.12E", pericenter(kep)), " +/- ",
            @sprintf("%.12E", pericentersigma(kep)), " au")
    println("tp = ", @sprintf("%+.12E", timeperipass(kep)), " +/- ",
            @sprintf("%.12E", timeperipasssigma(kep)), " MJD TDB")
    println("Tj = ", @sprintf("%.8f", tisserandjupiter(kep)), " +/- ",
            @sprintf("%.8f", tisserandjupitersigma(kep)))
    printc3("C3(Sun)", heliocentricc3(kep), heliocentricc3sigma(kep))
    printc3("C3(Earth)", geocentricc3(attr), geocentricc3sigma(attr))
    println("H  = ", @sprintf("%.3f", H), " +/- ", @sprintf("%.3f", dH), " mag")
    println("")
    printkepleriansnrs(kep)
    c3, σ = geocentricc3(attr), geocentricc3sigma(attr)
    if c3 + 3σ < 0
        # Earth-centered, J2000 equatorial; the MPC elements below remain heliocentric.
        x = orbit()[1:6] - params.eph_ea(epoch(orbit))
        r, v = x[1:3], x[4:6]
        h = cross(r, v)
        a = -NEOs.μ_E / c3
        e = norm(cross(v, h) / NEOs.μ_E - normalize(r))
        printitle("Geocentric osculating orbit at fitted epoch (J2000 equator)", "*")
        @printf("a = %.1f km   e = %.6f   i = %.3f deg   Period = %.5f days\n",
                a * NEOs.au, e, atand(hypot(h[1], h[2]), h[3]), 2π * sqrt(a^3 / NEOs.μ_E))
        @printf("Perigee = %.1f km   Apogee = %.1f km (from Earth's center)\n\n",
                a * (1 - e) * NEOs.au, a * (1 + e) * NEOs.au)
    end
    printele220arguments(ele220_name, orbit, kep, H, params, gap_days)
    try
        printpostfitephemeris(orbit, params, H, ephem_days, ephem_step,
                              ephem_observatory)
    catch err
        print("• Could not compute post-fit ephemeris: ")
        showerror(stdout, err)
        println("")
    end
    printmotionbytracklet(orbit, params)
    printmpeclikeresiduals(orbit, H, params; include_mags, include_track)
    return nothing
end

"""
    saveorbit(filename, result)

Save a `findorbit` result using the existing command-line JLD2 format. The `orbit`
entry is always written; held-out observations and residuals are also saved when
present. The fitting parameters and other report quantities remain in `result`.
"""
function saveorbit(output::AbstractString, result)
    (; orbit, optical, residual_excluded, full_residuals_attached) = result
    if isempty(residual_excluded)
        jldsave(output; orbit)
    elseif full_residuals_attached
        heldout_optical = orbit.optical[residual_excluded]
        heldout_ores = orbit.ores[residual_excluded]
        jldsave(output; orbit, fit_excluded = residual_excluded,
                heldout_optical, heldout_ores)
    else
        heldout_optical = optical[residual_excluded]
        heldout_ores = typeof(orbit.ores)()
        jldsave(output; orbit, fit_excluded = residual_excluded,
                heldout_optical, heldout_ores)
    end
    println("Final orbit saved to: ", output)
    return nothing
end

"""
    main(args=ARGS)

Run the command-line workflow, including the final report and optional file saving.
For repeated fits in a Julia session, call `findorbit` directly instead.
"""
function main(args = ARGS)
    options = parse_commandline(args)
    isnothing(options["input"]) && throw(ArgumentError("An --input file or identifier combination is required"))
    if !isnothing(options["save-obs"]) && !isnothing(options["output"]) &&
       abspath(options["save-obs"]) == abspath(options["output"])
        throw(ArgumentError("--save-obs and --output must be different files"))
    end
    global_initial_time = now()
    println("• Output .jld2 file: ", options["output"])
    result = findorbit(options["input"]; format = options["format"], save_obs = options["save-obs"],
        obs_sigma = options["obs-sigma"], epoch = options["epoch"],
        gap_days = options["gap-days"], nongravs = options["nongravs"],
        srp_nongravs = options["srp-nongravs"],
        cometary_nongravs = options["cometary-nongravs"],
        exclude_fit = options["exclude-fit"], force_all_fit = options["force-all-fit"],
        all_seeds = options["all-seeds"],
        max_rej_perc = options["max-rej-perc"],
        max_tracklet_rms_factor = options["max-tracklet-rms-factor"],
        max_tracklet_shift_arcsec = options["max-tracklet-shift-arcsec"],
        max_rms_jump_factor = options["max-rms-jump-factor"],
        max_rms_jump_arcsec = options["max-rms-jump-arcsec"])
    printreport(result; ephem_days = options["ephem-days"],
        ephem_step = options["ephem-step"], ephem_obscode = options["ephem-obscode"],
        include_mags = !options["no-mags-res"], include_track = !options["no-track-res"])
    isnothing(options["output"]) || saveorbit(options["output"], result)

    # Final time
    global_final_time = now()
    println("• Run started ", global_initial_time, " and finished ", global_final_time)
    global_computation_time = computationtime(global_initial_time, global_final_time)
    println("• Total computation time was: ", global_computation_time, " min")

    return nothing
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
