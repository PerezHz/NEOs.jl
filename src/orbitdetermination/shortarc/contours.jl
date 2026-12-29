# A von Mises-Fisher density written in squared chord distance. Subtracting
# the unit vectors preserves small angles that 1 - dot(x, y) would lose.
struct SkyKernel
    center::SVector{3,Float64}
    invwidth::Float64
    height::Float64
end

# The minor axis is tangent to the sphere at the kernel center. The two
# inverse widths are in order of increasing variance.
struct EllipticalSkyKernel
    center::SVector{3,Float64}
    minor::SVector{3,Float64}
    invwidth::SVector{2,Float64}
    height::Float64
end

struct SkyContours{O,K}
    observer::O
    time::DateTime
    levels::Vector{Float64}
    areas::Vector{Float64}
    kernels::Vector{K}
    densities::Vector{Float64}
    measurement_covariance::Union{Nothing,SMatrix{2,2,Float64,4}}
end

function show(io::IO, ::MIME"text/plain", c::SkyContours)
    label = isnothing(c.measurement_covariance) ? "Sky contours" : "Predictive sky contours"
    print(io, label, " at ", c.time, " UTC")
    for (p, area) in zip(c.levels, c.areas)
        print(io, "\n", 100p, "%: ", area, " arcmin^2")
    end
end

skyexponent(k::SkyKernel, Δ) = sum(abs2, Δ) * k.invwidth

function skyexponent(k::EllipticalSkyKernel, Δ)
    r² = sum(abs2, Δ)
    a, b = k.invwidth
    # Outside the major axis cutoff, skip the projection (singular at the antipode).
    b*r² >= 64 && return Inf
    # In the Lambert equal-area plane the radius is the chord length.
    return b*r² + (a-b)*dot(Δ, k.minor)^2 / (1-r²/4)
end

function skydensity(kernels, x)
    density = 0.0
    for k in kernels
        d = skyexponent(k, x - k.center)
        d < 64 && (density += k.height * exp(-d))
    end
    return density
end

function skydraw(k::SkyKernel, u, phi)
    # Invert the distribution of 1 - cos(angle).
    s = 0.5 / k.invwidth
    a = -s * log1p(u * expm1(-2/s))
    v = k.center
    axis = abs(v[3]) < 0.9 ? SVector(0., 0., 1.) : SVector(0., 1., 0.)
    east = normalize(cross(axis, v))
    sn, cs = sincospi(2phi)
    return (1-a)*v + sqrt(a*(2-a))*(cs*east + sn*cross(v, east))
end

function skydraw(k::EllipticalSkyKernel, u, phi)
    # Draw in the same equal-area plane used for the density, then invert.
    sn, cs = sincospi(2phi)
    x, y = sqrt.(-log1p(-u) ./ k.invwidth) .* SVector(cs, sn)
    r² = x^2 + y^2
    v = k.center
    return (1-r²/2)*v + sqrt(1-r²/4)*(x*k.minor + y*cross(v, k.minor))
end

function (c::SkyContours)(ra::Real, dec::Real)
    isfinite(ra) && -90 <= dec <= 90 || throw(ArgumentError("Invalid sky position"))
    density = skydensity(c.kernels, skyunit(Float64(ra), Float64(dec)))
    return (searchsortedfirst(c.densities, density; rev = true) - 1) / length(c.densities)
end

function skykernels(points, masses, maxkernels, rng, Γ)
    length(points) == length(masses) || throw(DimensionMismatch("Wrong number of sky weights"))
    all(w -> isfinite(w) && w >= 0, masses) && sum(masses) ≈ 1 ||
        throw(ArgumentError("Expected normalized sky weights"))
    idxs = findall(>(0), masses)
    for i in idxs
        x = points[i]
        !ismissing(x) && isfinite(x.ra) && -90 <= x.dec <= 90 ||
            throw(ArgumentError("Incomplete sky prediction"))
    end
    # Limit the quadratic bandwidth calculation by stratified resampling.
    # Repeated draws from a row share one kernel, but retain their mass.
    w = if length(idxs) > maxkernels
        cumulative = cumsum(masses[idxs])
        cumulative[end] = 1
        counts = zeros(Int, length(idxs))
        for j in 0:maxkernels-1
            counts[searchsortedfirst(cumulative, (j + rand(rng)) / maxkernels)] += 1
        end
        keep = findall(>(0), counts)
        idxs = idxs[keep]
        counts[keep] ./ maxkernels
    else
        Float64.(masses[idxs])
    end
    n = length(idxs)
    n >= 4 || throw(ArgumentError("At least four positive-mass sky samples are required"))
    dirs = [skyunit(Float64(points[i].ra), Float64(points[i].dec)) for i in idxs]
    widths = Vector{Float64}(undef, n)
    # Use half the chord covering at least four rows and 1% of the mass.
    chunks = collect(Iterators.partition(1:n, cld(n, Threads.nthreads())))
    tforeach(chunks) do chunk
        distances = Vector{Float64}(undef, n)
        perm = Vector{Int}(undef, n)
        for i in chunk
            for j in eachindex(dirs)
                distances[j] = sum(abs2, dirs[j] - dirs[i])
            end
            sortperm!(perm, distances)
            mass = 0.0
            for (l, j) in enumerate(perm)
                mass += w[j]
                if l >= 4 && mass >= 0.01
                    widths[i] = clamp(sqrt(distances[j])/2, arcsec2rad(0.01), deg2rad(5.0))
                    break
                end
            end
        end
    end
    # A circular kernel is Gaussian in the equal-area plane. Add the
    # measurement covariance there, leaving the mass of each kernel intact.
    if isnothing(Γ) || (iszero(Γ[1,2]) && Γ[1,1] == Γ[2,2])
        variance = isnothing(Γ) ? 0.0 : Γ[1,1] * arcsec2rad(1.0)^2
        kernels = map(eachindex(dirs)) do i
            b = 0.5 / (widths[i]^2 + variance)
            SkyKernel(dirs[i], b, w[i]*b / (-π * expm1(-4b)))
        end
    else
        # The orbital kernel is isotropic, so all ellipses share principal
        # axes in local east/north coordinates. The disk truncation at chord
        # length 2 is negligible for the allowed widths.
        λ, Q = eigen(Symmetric(Γ))
        variances = SVector{2}(λ) * arcsec2rad(1.0)^2
        kernels = map(eachindex(dirs)) do i
            α = Float64(points[idxs[i]].ra)
            east = SVector(-sind(α), cosd(α), 0.0)
            minor = Q[1,1]*east + Q[2,1]*cross(dirs[i], east)
            b = 0.5 ./ (widths[i]^2 .+ variances)
            EllipticalSkyKernel(dirs[i], minor, b, w[i]*sqrt(prod(b))/π)
        end
    end
    return kernels, w
end

"""
    skycontours(sky, i; levels = (0.68, 0.95), measurement_covariance = nothing,
                draws = 65536, maxkernels = 3072, rng = default_rng())

Estimate highest-density regions on the sphere at receiving epoch `sky.times[i]`
of a weighted [`predictsky`](@ref) result. Omit `i` for a single epoch. All
positive-mass predictions must be present. Use at least four samples.

By default the regions describe the object's position. For a future measurement,
pass its independent Gaussian `measurement_covariance` in (RA cos Dec, Dec)
[arcsec²], e.g. `radeccovariance(0.3, 0.2)`. The covariance is added to each
kernel in its local equal-area plane. Use a positive-definite 2x2 matrix with
standard deviations at most 5 degrees. A zero matrix is equivalent to omission.

The result `c` stores probability levels in `c.levels` and the corresponding
areas in square arcminutes in `c.areas`. Call `c(ra, dec)` with coordinates in
degrees to estimate the probability at higher density than that position.
The position is inside the region of probability `p` if `c(ra, dec) < p`.
Contour this function at `c.levels` to plot the boundaries.

Use up to `maxkernels` adaptive spherical kernels and `draws` Monte Carlo
directions to estimate the levels and areas. Pass a seeded `rng` for
reproducibility. No orbit is propagated or fitted again.
"""
function skycontours(sky, i::Int = only(eachindex(sky.times)); levels = (0.68, 0.95),
                     measurement_covariance = nothing, draws::Int = 65536,
                     maxkernels::Int = 3072, rng = default_rng())
    isnothing(sky.masses) && throw(ArgumentError("Expected weighted sky predictions"))
    draws > 0 && maxkernels >= 4 || throw(ArgumentError("Invalid sky sampling limits"))
    probs = levels isa Real ? Float64[levels] : collect(Float64, levels)
    probs isa Vector || throw(ArgumentError("Expected a list of probability levels"))
    !isempty(probs) && all(p -> 0 < p < 1, probs) ||
        throw(ArgumentError("Expected probabilities strictly between zero and one"))
    Γ = nothing
    if !isnothing(measurement_covariance)
        size(measurement_covariance) == (2, 2) ||
            throw(DimensionMismatch("Expected a 2x2 measurement covariance"))
        Γ = SMatrix{2,2,Float64}(measurement_covariance)
        if iszero(Γ)
            Γ = nothing
        elseif !isposdefcov(Γ) || max(Γ[1,1], Γ[2,2]) > (5*3600)^2
            throw(ArgumentError("Invalid measurement covariance"))
        end
    end
    kernels, w = skykernels(view(sky.data, :, i), sky.masses, maxkernels, rng, Γ)
    cumulative = cumsum(w)
    cumulative[end] = 1
    # Draw before distributing the work so the result is independent of
    # thread scheduling.
    u = rand(rng, 3, draws)
    densities = Vector{Float64}(undef, draws)
    tforeach(eachindex(densities)) do j
        k = kernels[searchsortedfirst(cumulative, u[1,j])]
        x = skydraw(k, u[2,j], u[3,j])
        densities[j] = skydensity(kernels, x)
    end
    sort!(densities; rev = true)
    # Integrate solid angle by weighting each draw by its inverse density.
    scale = (rad2arcsec(1.0)/60)^2 / draws
    areas = [scale * sum(inv, view(densities, 1:ceil(Int, p*draws))) for p in probs]
    return SkyContours(sky.observer, sky.times[i], probs, areas, kernels, densities, Γ)
end
