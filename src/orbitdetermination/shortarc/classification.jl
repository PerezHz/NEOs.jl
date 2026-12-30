# Geometric cuts from https://ssd-api.jpl.nasa.gov/doc/sbdb_filter.html
const ORBIT_CLASSES = (
    neo = x -> x.q < 1.3,
    atira = x -> x.Q < 0.983,
    aten = x -> 0 < x.a < 1 && x.Q > 0.983,
    apollo = x -> 1 < x.a < Inf && x.q < 1.017,
    amor = x -> 1 < x.a < Inf && 1.017 < x.q < 1.3,
    mars_crosser = x -> 0 < x.a < 3.2 && 1.3 < x.q < 1.666,
    inner_belt = x -> 0 < x.a < 2 && x.q > 1.666,
    main_belt = x -> 2 < x.a < 3.2 && x.q > 1.666,
    outer_belt = x -> 3.2 < x.a < 4.6 && x.q >= 1.3,
    centaur = x -> 5.5 < x.a < 30.1 && x.q >= 1.3,
    tno = x -> 30.1 < x.a < Inf && x.q >= 1.3,
    unbound = x -> x.e >= 1
)

function orbitshape(state)
    r, v = state[SVector(1, 2, 3)], state[SVector(4, 5, 6)]
    h = cross(r, v)
    # Avoid singular angular elements and cancellation in a * (1 - e).
    e = norm(cross(v, h) / μ_S - r / norm(r))
    q = dot(h, h) / (μ_S * (1 + e))
    return (; h, e, q)
end

function sampleelements(state)
    (; h, e, q) = orbitshape(state)
    iszero(h) && throw(ArgumentError("Undefined orbital plane"))
    a = e == 1 ? Inf : q / (1 - e)
    Q = e < 1 ? a * (1 + e) : Inf
    i = atand(hypot(h[1], h[2]), h[3])
    return (; a, e, i, q, Q)
end

"""
    orbitprobabilities(sol, [params]; classes = NEOs.ORBIT_CLASSES)

Sum the sample masses of a weighted short-arc solution for each orbital
class. Classes can overlap. For example, `100 * orbitprobabilities(sol).neo`
is the percentage of the mass with perihelion distance below 1.3 au.

Pass a named tuple of predicates as `classes` to define other groups.
Each predicate receives the heliocentric osculating elements `a`, `q`, `Q`
[au], `e` and ecliptic inclination `i` [deg] at the solution epoch. Use
`Q = Inf` for open orbits. Pass the same ephemerides as for [`shortarcod`](@ref).
"""
function orbitprobabilities(sol::AbstractShortArcSolution, params::Parameters = Parameters();
                            classes::NamedTuple = ORBIT_CLASSES)
    weights = sampleweights(sol)
    isnothing(weights) && throw(ArgumentError("Expected a weighted short-arc solution"))
    sun = SVector{6}(params.eph_su(epoch(sol) - JD_J2000))
    R = SMatrix{6,6}(eq2ecl(ϵ0_deg))
    total = zero(eltype(weights))
    masses = map(_ -> zero(eltype(weights)), classes)
    for (orbit, w) in zip(orbits(sol), weights)
        iszero(w) && continue
        state = R * (orbit.state - sun)
        x = sampleelements(state)
        masses = map((m, f) -> f(x) ? m + w : m, masses, classes)
        total += w
    end
    return map(m -> m / total, masses)
end
