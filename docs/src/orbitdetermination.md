# [Orbit determination](@id OrbitDetermination)

NEOs uses the procedure described in [Ramírez2025](@cite) to determine the orbit of a Near-Earth Object, either from scratch (initial orbit determination) or starting from a pre-existing orbit (orbit refinement). Below, we illustrate a typical orbit determination workflow by computing the orbit of 2024 XA1, an asteroid which hit Earth on December 3rd, 2024.

## Orbit determination problem

First, we declare the orbit determination problem that we want to solve, which consists of three basic elements [Milani2010](@cite):
- the dynamical model,
- the observations and,
- the error model.
[Selecting the dynamical model](@ref DynamicalModel) and [fetching the optical astrometry](@ref OpticalAstrometry) of a particular object have already been discussed in previous sections of this documentation. On the other hand, in NEOs an error model is composed of a weighting scheme and a debiasing scheme.

A weighting scheme assigns to each observation the covariance matrix [arcsec²] of its right ascension (times the cosine of the declination) and declination measurement errors. Currently, NEOs supports four weighting schemes:
- `UniformWeights`: all observations have uncorrelated 1 arcsec uncertainties.
- `SourceWeights`: use the reported ADES uncertainties and correlation (zero if omitted). Use `Veres17` for MPC80 and for each ADES observation with missing or invalid uncertainties or an invalid correlation. RWO observations retain their own uncertainties and selection flags.
- `Veres17` (default): assign uncertainties according to [Veres2017](@cite).
- `CustomWeights`: user-defined covariance matrices (see `radeccovariance`);
and four debiasing schemes:
- `ZeroDebiasing`: all debiasing factors are set to zero.
- `SourceDebiasing`: the debiasing factors are extracted from the observations' format.
- `Farnocchia15`: assign debiasing factors according to [Farnocchia2015](@cite).
- `Eggl20`: assign debiasing factors according to [Eggl2020](@cite).

!!! note
    Most weighting and debiasing schemes do not define a custom value for each observatory. In that case, the default uncertainty is 1 arcsec and the default debasing factor is 0 arcsec.

    To use reported uncertainties, pass `weights = SourceWeights` to `ODProblem`. For ADES and MPC80, both `SourceWeights` and `Veres17` multiply uncertainties by `sqrt(N/4)` when the same observatory reports more than four observations on the same night. The count `N` includes observations with and without reported uncertainties.

Thus, to declare the orbit determination problem use the following sintax:
```@example 2024XA1
using NEOs

optical = fetch_optical_ades("2024 XA1", MPC)

od = ODProblem(newtonian!, optical[2:5];
               weights = Veres17, debias = Eggl20)
```

## Initial orbit determination

By default, `initialorbitdetermination` tries Gauss first. If the fit is
unsatisfactory and the observed parallax indicates a distance of at least
10 au, it tries the method of [Bernstein and Khushalani (2000)](https://doi.org/10.1086/316868)
before the too short arc method. A successful fallback returns a `BKOrbit`
instead of a `LeastSquaresOrbit`. To use only the previous two methods, set
`methods = (Gauss(), TooShortArc())`.

For a distant object one can also fit the observations directly:

```julia
od = ODProblem(newtonian!, optical)
orbit = bkmethod(od, Parameters())
```

The result is a `BKOrbit` or `nothing` if the fit fails. Check `orbit.regime`
before interpreting the uncertainties. In the `:full` regime all six parameters
are fitted. In the `:acceleration` regime the line-of-sight velocity is set
to zero, with a variance estimated from the range of bound velocities.
In the `:slope` regime the fit also favors a nearly circular orbit; a small
residual alone does not establish the distance. Only the direct fit returns
a slope-only solution at the initial orbit determination step. These are
formal uncertainties. In particular, for short arcs the assumed velocity
distribution and the linear approximation can affect the accuracy of a
predicted uncertainty ellipse.

The fit uses the configured planetary ephemeris and jet transport for the
derivatives, without imposing the admissible region's `a_max`. The initial
epoch is the first non-outlying observation. The earlier light emission time
must still lie inside the ephemeris.

Pass a `BKOrbit` to `orbitdetermination(od, orbit, params)` to refine it
with the current optical observations. The fit tests the velocity constraints
again, so new observations can remove the need for them. If a constraint
is still needed, the result is a `BKOrbit`. Otherwise the result is a
`LeastSquaresOrbit` from jet transport least squares. For this refinement,
individual tracklets need not admit the distance measured over the whole
arc. The propagation and Earth radius checks still apply.

Next, to compute a preliminary orbit of 2024 XA1, we use the `initialorbitdetermination` function:
```@example 2024XA1
params = Parameters(
    maxsteps = 100, order = 15, abstol = 1E-12,
    coeffstol = Inf, bwdoffset = 0.042, fwdoffset = 0.042,
    mmovorder = 2, mmoviter = 500, mmovQtol = 1e-5,
    jtlsorder = 2, jtlsmask = false, jtlsiter = 20,
    lsiter = 10, significance = 0.99, outrej = false,
)
orbit0 = initialorbitdetermination(od, params)
nothing # hide
```
!!! tip "Parameters"
    Some of the most important parameters used in `initialorbitdetermination` are:
    - `bwdoffset/fwdoffset`: how much time [in days] to integrate beyond the first/last observation.
    - `mmovorder/gaussorder/jtlsorder`: the degree of the jet transport expansions used in different sections of the orbit determination routine.
    - `lsiter/jtlsiter`: the maximum number of iterations for normal and jet transport least squares.
    - `significance`: chi-square significance level, used to decide whether an orbit is acceptable.

`orbit0` is an instance of `LeastSquaresOrbit`, a struct containing all the information from the orbit determination process. For instance, from `orbit0` we can compute common quality metrics, e.g.:
```@example 2024XA1
# Normalized mean square residual
nrms(orbit0)
# Signal to noise ratio
snr(orbit0)
# Minor Planet Center's Uncertainty Parameter
uncertaintyparameter(orbit0, params)
```

!!! note
    We can propagate `orbit0` ten hours into the future
    ```@example 2024XA1
    using PlanetaryEphemeris, Dates

    jd0 = epoch(orbit0) + J2000
    nyears_fwd = (datetime2julian(DateTime(2024, 12, 3, 16, 15)) - jd0) / yr
    q0 = orbit0(epoch(orbit0))

    fwd = NEOs.propagate(newtonian!, q0, jd0, nyears_fwd, params)
    ```
    to visualize the asteroid's orbit approaching Earth
    ```@example 2024XA1
    using Plots

    t0, tf = epoch(orbit0), epoch(orbit0) + 10/24

    plot(params.eph_ea, t0, tf, xlabel = "x [au]", ylabel = "y [au]",
        label = "Earth", color = :green, linewidth = 2, N = 1_000,
        projection = :xy, legend = :bottomleft)
    plot!(fwd, t0, tf, label = "2024 XA1 (4 obs)", color = :deepskyblue,
        linewidth = 2, N = 1_000, projection = :xy)
    ```

## Orbit refinement

Now, to refine the orbit of 2024 XA1, we simply include the remaining observations into the orbit determination problem:
```@example 2024XA1
# Update orbit determination problem and parameters
NEOs.update!(od, optical)
params = Parameters(params; jtlsorder = 4, outrej = true, χ2_rec = sqrt(9.21),
                    χ2_rej = sqrt(10), fudge = 100.0, max_per = 34.0)
# Orbit refinement
orbit1 = orbitdetermination(od, orbit0, params)
nothing # hide
```

!!! tip "Parameters"
    The `outrej` parameter turns on/off the outlier rejection, which is based on the algorithm described by [Carpino2003](@cite). In that context, `χ2_rec` and `χ2_rej` are the recovery and rejection thresholds, respectively; `fudge` corresponds to the coefficient of the fudge term and `max_per` indicates the maximum percentage of observations that can be rejected.

!!! note
    We can compare `orbit0` with `orbit1`
    ```@example 2024XA1
    jd1 = epoch(orbit1) + J2000
    q1 = orbit1(epoch(orbit1))

    fwd1 = NEOs.propagate(newtonian!, q1, jd1, nyears_fwd, params)

    t0, tf = epoch(orbit1), epoch(orbit1) + 10/24

    plot!(fwd1, t0, tf, label = "2024 XA1 (79 obs)", color = :red,
        linewidth = 2, N = 1_000, projection = :xy)
    ```

## Short arcs

When the observed arc does not determine a unique orbit, use
`shortarcod` to fit a set of orbits. For example, given an optical
`ODProblem` named `od`:

```julia
using NEOs, Dates

grid = MOVGrid(size = (16, 16), scale = :log)
method = ManifoldOfVariations(; grid)
params = Parameters(method)
sol = shortarcod(od, params, method)
info = diagnostics(sol)
if !isempty(orbits(sol))
    choice = selectnominal(sol, MinimumChiSquare())
    state = nominalorbit(choice).state
    times = [maximum(date, od.optical) + Hour(h) for h in (1, 3, 6)]
    sky = predictsky(sol, search_observatory_code("500"), times, params)
end
```

The manifold of variations [Spoto2018](@cite) is sampled separately on
each component of the admissible region. At fixed range and range rate,
the fit corrects RA, Dec and their rates using first-order jet transport.
The four-dimensional conditional covariance is not a covariance of the
full orbit. The samples are barycentric equatorial states [au, au/day] at
`sol.jd` [JD TDB]. The input outlier flags are held fixed throughout.

If no tracklet provides an observer velocity and the accepted observations
come from one satellite at distinct times without reported velocities, both
ranging methods combine the observations. The manifold of variations also
combines them when a pair supplies an estimated velocity but spans only
part of the arc. For a combined tracklet, systematic ranging uses the
geocenter for range and range rate. The manifold of variations uses the
satellite if its velocity can be estimated, and the geocenter otherwise.
The fit still uses each reported satellite position. An explicit `anchor`
disables this fallback.

The default result is a confidence set, not a probability distribution.
`sampleweights(sol)` and `nominalorbit(sol)` both return `nothing` unless
requested. With `measure = MOVSurface()` each weight is proportional to
the Gaussian likelihood times the area of its cell on the fitted surface
in rad, rad/day, au and au/day. The area factor is
``\sqrt{\det(I + D^\mathsf{T}D)}\,d\rho\,d\dot\rho``, where ``D`` is
the Gauss-Newton derivative of the four fitted coordinates with respect to
range and range rate. These weights describe only the retained cells.
For a pair of observations or range-dependent observation errors the
result remains a confidence set. Inspect `info.warning`, `info.failures`
and `info.missed_minimum` and repeat at higher resolution before drawing
conclusions. A coarse grid can miss a narrow family even with a low
minimum chi-square. If refinement misses the best coarse fit of a
component, `info.missed_minimum` is true. The fit remains available to
`MinimumChiSquare()` but carries no additional probability mass because
the refined grid already accounts for its area.

For a narrow correlation between range and range rate, try
`MOVGrid(size = (48, 48), adaptive = true)`. The first pass is unchanged.
For each component the second pass estimates the slope and width of the
correlation from the derivatives of the fitted residuals at the best
coarse node. It uses more range columns and concentrates the rate cells
near the estimated line, keeping the same bounds and at most the requested
number of cells. The weights use the physical widths of the new cells.
If the correlation is weak or the line misses other retained coarse nodes,
the component keeps its rectangular grid. `diagnostics(sol).adapted` lists
the components sampled along a correlation.

With `adaptive = true` and `MOVSurface()`, a single rectangular component
with fewer than 10 effective samples can receive one more pass. This
uses half as many cells along each axis over a smaller box, provided both
spacings decrease and the second pass retained the minimum. The new cells
replace the previous ones only if the effective sample size increases
without increasing the minimum chi-square. In that case
`diagnostics(sol).localized` is true. Neither refinement can recover
a component missed entirely by the first pass.

The propagation settings matter for nearby objects. In particular,
`coeffstol` limits the Taylor coefficients, not the error in the predicted
position. It can exclude short-distance solutions with large higher
derivatives. For the manifold of variations, `shortarcod(od, method)` uses
`Parameters(method)`, with `coeffstol = Inf` and both propagation offsets
set to 0.007 days. This removes the bound on finite coefficients without
changing the integrator tolerance. To override these settings, pass
explicit parameters as above. The fit extends the backward interval for
light time using the largest admissible range. For predictions, choose
an interval long enough to cover emission at the requested receiving times.

Each column of `sky.data` corresponds to a receiving time in UTC. Failed
predictions are `missing`. For weighted samples `sky.missing_mass` reports
the original mass lost at each epoch. Pass a single-epoch prediction to
`selectnominal(sol, NearestSkyMedian(), sky)` to select one member of a
weighted sample. Selection does not reorder or reweight the sample.

To include the uncertainty of the four fitted coordinates in a prediction,
request a positive even number of conditional draws per weighted grid point:

```julia
using Random: Xoshiro

method = ManifoldOfVariations(; grid, measure = MOVSurface())
sol = shortarcod(od, params, method)
if !isnothing(sampleweights(sol))
    times = [maximum(date, od.optical) + Hour(h) for h in (1, 3, 6)]
    sky = predictsky(sol, search_observatory_code("500"), times, params;
                     conditional_draws = 32, rng = Xoshiro(42))
end
```

At each fixed range and range rate, the draws come in opposite pairs about
the fit under a local Gaussian approximation. Each row follows one draw
across all epochs. Use `sky.masses` for these rows: they share the parent
mass equally and `sky.ids` repeats the parent ID. Zero-mass points are
omitted. The default `conditional_draws = 0` predicts the original grid
members and is the form to use for nominal selection.

Separately, `shortarcod(od, params, method; timing_sigma = :reported)`
adds the random ADES `rmsTime` uncertainty where available. Alternatively,
provide a standard deviation in seconds or a vector in observation order.
For the accepted tracklet motion ``v = (\dot\alpha\cos\delta, \dot\delta)``
in arcsec/s, the added covariance is ``\sigma_t^2 v v^\mathsf{T}``.
Single positions have no measured rate. This option does not shift times
or model systematic clock errors. Leave it off (the default) if positional
uncertainties already include timing errors.

### Systematic ranging

Following [Farnocchia2015b](@cite), fit the four angular coordinates
on a grid of range and range rate. Unlike the MOV surface measure, the
profile density uses the likelihood at the fit times the range-plane
prior. The default prior is flat in physical range and range rate, even
when the range axis is logarithmic. Heliocentrically unbound fits have
zero weight by default. This test is applied before perturbing the angles.

```julia
using Random: Xoshiro

domain = FlatRangePrior((0.0001, 5.0), (-0.05, 0.05))  # au, au/day
method = SystematicRanging(; domain, samples = 1000)
sol = shortarcod(od, method; rng = Xoshiro(42))
diagnostics(sol)
```

To use a cheaper model for the proposal grid, pass
`proposal_dynamics = sunearthmoon!` to `SystematicRanging`. This option
applies only to importance sampling. The grid in `sol.payload.raster` and
the diagnostics `edge_mass` and `prefers_unbound` describe the proposal
model. Each draw and the nominal orbit are refitted with the dynamics
of `od`. By default both stages use the dynamics of `od`.

The default importance sampler mixes the raster probabilities with a
uniform proposal over the entire rectangle. With an adaptive grid, fixed
weights and the default flat prior, it also tries to improve the best
supported fit in range and range rate. If the profile likelihood increases
at least tenfold, it draws 75% of proposals from a Gaussian around this
minimum, with the local standard deviations multiplied by 1.5. The other
25% still sample the original proposal. Check `diagnostics(sol).local_proposal`
to see whether this correction was used.

If the local correction fails and only one coarse range column was
selected, the sampler tries fitting the range rate at each coarse range.
It requires a tenfold likelihood improvement over the coarse grid and
a narrow correlation extending beyond the refined interval. In this case
75% of draws follow the fitted rates within the supported columns, and
25% still use the original proposal. Check `diagnostics(sol).rate_proposal`
to see whether this fallback was used.

If neither proposal applies, the sampler also uses the Gaussian when the
local correction converges and the marginal uncertainty in topocentric
range is below 10% of the fitted range, before broadening. This includes
well determined minima near a grid point without relying on the cell widths.
For these narrow fits, the sampler searches the range profile for other
competitive minima. The local proposal gives each distinct minimum equal
weight. The importance weights determine their relative posterior masses.

At each proposed point the sampler refits the angles and divides the
profile density by the full mixture density. The angular coordinates
are then drawn from the conditional Gaussian. Use `sampleweights(sol)`
and call `predictsky` without additional conditional draws. Each orbit's
reported chi-square is evaluated after the draw, not used to weight it again.

Use `sampler = :raster` to return just the fitted nodes, or
`sampler = :rejection` for uniform proposals with fixed observation
weights. The latter can exhaust `maxtrials` on a narrow distribution.
Check `diagnostics(sol)` for failures, effective sample size and the
probability in outermost raster cells. Increase the domain if the grid
truncates a likely solution. A small edge mass does not rule out an
unresolved mode. For predictions, allow enough backward propagation
time for light to travel from the most distant members.

### Statistical ranging

Instead of fitting four angular coordinates at each range and range rate,
draw two directions and two distances following
[Virtanen, Muinonen and Bowell (2001)](https://doi.org/10.1006/icar.2001.6592).
We fix the first and last accepted observations. Solve for the state at the
midpoint using the same optical model as for the residuals. Neither a tracklet
velocity nor a preliminary orbit is required.

```julia
using Random: Xoshiro

prior = BoundedCartesianPrior(rmin = 0.0, rmax = 10.0, vmax = 1.0, bound = true)
method = StatisticalRanging(; prior, trials = 1000)
sol = shortarcod(od, method; rng = Xoshiro(42))
diagnostics(sol)
```

The prior above is flat in Cartesian phase volume, subject to limits on
heliocentric distance [au], speed [au/day] and orbital energy. The sampling
box is separate: `domain` limits the first range and the change in range
divided by the observing span. At each endpoint, transform two angular
deviates between `-nsigma` and `nsigma` by the Cholesky factor of the
measurement covariance. The full likelihood includes all accepted positions,
including both endpoints, and any observer position uncertainty.

By default, draw the angular deviates independently from a standard normal
truncated at five standard deviations per coordinate (`nsigma = 5`).
Use `angles = :uniform` for uniform draws instead.

For a single ground-based tracklet with at least three accepted positions,
use `angles = :guided` to draw the four endpoint errors together. Fit constant
angular motion to the accepted positions using their measurement covariances.
Draw from the resulting Gaussian with probability 0.9 and from independent
standard normals otherwise. Discard draws outside the same angular limits
and use the full mixture density for the importance weights. The constant
motion guides the draws only, not the orbit propagation or the likelihood.
For other arcs use the independent Gaussian proposal.

With at least four accepted pilot orbits, use their intermediate residuals
to check whether curvature makes the constant motion fit a poor guide.
At each pair of ranges, approximate the conditional angular distribution
by a Gaussian. Compare the log second moments of the importance weights
for the guided and independent Gaussians, ignoring truncation and the
mixture for this check only. Average the differences over the pilot,
integrating out the angular errors. Switch to independent draws if the
estimated increase exceeds one standard error. Inspect
`diagnostics(sol).angles` for the proposal used after the pilot.

If the guide is retained, fit the four conditional means ``m`` from the pilot
by least squares, ``\rho m = \rho b_0 + b_1 + v b_2``, where ``\rho`` is the
first range and ``v`` is the range difference divided by the observing span.
Use ``b_0 + b_1/\rho + b_2 v/\rho`` as the mean of the guided component for
each subsequent draw, keeping its covariance fixed. If the fit is rank
deficient, keep the constant motion mean.

The range and rate proposal is uniform unless a pilot is requested:

```julia
method = StatisticalRanging(; prior, trials = 1024, pilot = 256)
```

Here the first 256 trials do not enter the posterior. Draw their angular
deviates uniformly within ±`min(3, nsigma)`. Set `nsigma = 3` to use the
previous three-sigma limits for both the pilot and the final sample.
Draw each pilot range uniformly in log range with probability
`pilot_log_fraction` (default 0.2) and uniformly in range otherwise.
This gives nearby solutions more
chances to enter the box. The rates remain uniform. Set `pilot_log_fraction = 0`
to use only uniform ranges. A zero lower range limit, fewer than four
pilot trials or `broad = 1` also gives a uniform pilot.

Enclose the accepted pilot draws in a box, extend each side by 10% of
the sampled span and clip to the original domain. Of the remaining 768
trials, draw a fraction `broad` (default 0.1) from the full domain and
the rest from this box. Use the full domain alone if fewer than four
pilot draws survive or the box has zero area. Inspect `diagnostics(sol).pilot`
for the pilot counts and `diagnostics(sol).box` for the smaller domain.
The weights use the full mixture density, including both contributions
inside the box. Neither option changes the prior.

If at least 2% of the posterior mass falls in or above the upper 5% of
the box's range interval, increase the upper range by 20% of the interval
width, without exceeding the domain. If the box grows, discard the 768
draws and draw 768 replacements once, using the new mixture density.
`diagnostics(sol).box_retry` gives the original box, edge mass and counts
when this happens. This does not change the range rate limits or the prior,
and is independent of the global domain extension controlled by `max_range`.

Let `F` map a Cartesian state to the two sets of east and north residuals and
geometric ranges. Divide the posterior by the density of the draw and by
`abs(det(dF/dx))` to obtain the importance weight. The latter factor is the
change of variables from state to endpoint coordinates, not the MOV surface
factor. See [Virtanen et al. (2005), Eq. 2.15](https://doi.org/10.1017/S1743921304008713).
Use `predictsky` without additional conditional draws.

To use the same range and range-rate prior as systematic ranging, specify
how to distribute the other four coordinates:

```julia
plane = FlatRangePrior((0.0001, 5.0), (-0.05, 0.05))
method = StatisticalRanging(prior = AttributablePrior(plane), trials = 10000)
```

`AttributablePrior` requires a ranging anchor. It is uniform in solid angle
and in the east and north angular rates. The range and instantaneous range
rate refer to the anchor, not the endpoint proposal. At fixed time the
Cartesian volume element contains a factor ``\rho^4``: two powers from
position and two from transverse velocity. The prior divides by this
factor and accounts for propagation and the change in emission time.
The endpoint Jacobian in the importance weight is still required.

By default each sampled state must be heliocentrically bound. Pass
`AttributablePrior(plane; bound = false)` to remove this restriction.
Identical range priors need not yield identical distributions: systematic
ranging weights the best angular fit at each range and rate, whereas
statistical ranging integrates over the angular uncertainty.

To use a population model instead, pass bin edges and a four-dimensional
array of counts in perihelion distance [au], eccentricity, ecliptic
inclination [deg] and absolute magnitude. For example, given a table
`counts` with dimensions `length(q)-1` by `length(e)-1` by `length(i)-1`
by `length(H)-1`:

```julia
model = OrbitalPopulation(q, e, i, H, counts)
prior = PopulationPrior(model; V = 21.3, sigma = 0.5)
method = ProfileRanging(; prior, trials = 10000)
```

The same prior works with `StatisticalRanging`, `MCMCRanging` and
`AttributableMCMC`. It assumes bound orbits and uniform angular elements
and mean anomaly. For a density in ``(q,e,i)`` at the common epoch, the
Cartesian density at that epoch is proportional to that density times
``(1-e)/(\sqrt{a}\, e\sin i)``. Zero-count cells have no support.
The table is supplied by the caller and no survey selection function is
applied. Use the same `domain` for the prior and the sampler when changing
the range limits. Population priors do not widen the domain automatically.

Omit `V` to sum over the tabulated H bins. Otherwise supply an apparent
V magnitude at the anchor and its uncertainty `sigma` [mag]. The likelihood
uses the phase law in `absolutemagnitude`. By default the density in the
last H bin continues to fainter magnitudes when integrating this likelihood.
This is an extrapolation, not a calibrated size distribution. Pass
`overflow = false` for a finite upper limit.

Only the local solution reached from the short-time initial estimate is
sampled. No weights can recover solutions outside the box or on another
branch. Check `diagnostics(sol).effective`, `outside` and `failures` before
interpreting the ensemble. A small effective sample size can occur even
when all the endpoint solves converge.

### Markov chain Monte Carlo ranging

Use `MCMCRanging` to sample the same endpoint posterior with several
Metropolis-Hastings chains:

```julia
using Random: Xoshiro
plane = FlatRangePrior((0.0001, 5.0), (-0.05, 0.05))
method = MCMCRanging(prior = AttributablePrior(plane))
sol = shortarcod(od, method; rng = Xoshiro(42))
diagnostics(sol).status, diagnostics(sol).stats
```

By default the initial pilot for `MCMCRanging` is uniform in range.
Use the weighted statistical ranging sample to start the chains at
different range quantiles and estimate a common covariance. Keep the
proposals fixed during warm-up and sampling. Even when many pilot orbits
survive, concentrated weights can give two chains the same starting orbit.
If initialization fails, retry once with a pilot uniform in log range,
provided the lower range limit is positive, the pilot can narrow the
proposal and `pilot_log_fraction < 1`. Only the discarded pilot changes
distribution.
Inspect `diagnostics(sol).first_attempt` for the original counts on retry.

If the Gaussian initializer still has an effective sample size below 1%
of the non-pilot trials, try guided endpoint errors once on an eligible
tracklet. Keep the pilot range distribution and use the guided proposal
only if it improves the effective sample size and supplies distinct
starts. Inspect `diagnostics(sol).initial.guided_retry` for the two
effective sample sizes and `diagnostics(sol).initial.angles` for the
proposal used.

Choose a Gaussian random walk or an independent Gaussian draw at each
step and apply the Hastings ratio for the chosen proposal.
The target includes the endpoint Jacobian,
but not the proposal density of the initial statistical ranging sample.

By default, discard 1500 warm-up transitions and check 10000 draws in each
of four chains. Check the two whitened angular residuals and range at the
first epoch, the two whitened angular residuals and range difference per
day at the last epoch, then heliocentric eccentricity and perihelion
distance. Require split R-hat at most 1.01 and bulk and tail effective
sample sizes of at least 400 for each quantity. These checks cannot rule
out a missed mode or a branch outside the sampling domain.

If all chains moved but the checks fail, continue each chain once for
another `draws` transitions with the same proposal and random stream.
Do not repeat warm-up or reset the failure counts. Check the combined
draws before assigning probabilities. Inspect `diagnostics(sol).extended`
to see whether the chains were extended. Set `extend = false` in either
MCMC constructor to keep a fixed number of draws.

On success, all retained draws have equal mass, including repetitions
after rejected proposals. A `:partial` result also passed the chain checks
but encountered numerical failures. Inspect `sol.payload.chains` for the
individual draws, proposals used, acceptance flags and failure counts.
No probabilities are assigned if initialization fails, a chain exceeds
`maxfailures` or the chains fail the convergence checks.

To check the same attributable prior independently of the endpoint
solver, use:

```julia
method = AttributableMCMC(domain = plane, prior = AttributablePrior(plane))
sol = shortarcod(od, method; rng = Xoshiro(42))
```

Use a systematic ranging grid only to initialize the chains and estimate
the proposal covariance. Sample right ascension relative to the anchor,
declination, east and north angular rates, log range and range rate jointly.
The target in these coordinates includes the factors cos(declination)
for solid angle and range for the change to log range. Evaluate the
likelihood of all observations at each proposed orbit, without refitting
the angles. Apply the same endpoint limits as in `MCMCRanging` and the
range and rate limits at the anchor. For a direct comparison, use the
same `domain`, `nsigma` and `AttributablePrior` for both methods, with
the prior supported within `domain`. The first six diagnostics refer to
the sampled coordinates; the last two and the convergence checks are
unchanged.

### Profile ranging

Use `ProfileRanging` to draw independent importance samples with the same
prior and limits as `AttributableMCMC`. Specify the same `nsigma` for a
direct comparison: the defaults are 5 and 3, respectively.

```julia
using Random: Xoshiro
plane = FlatRangePrior((0.0001, 5.0), (-0.05, 0.05))
method = ProfileRanging(domain = plane, trials = 2000)
sol = shortarcod(od, method; rng = Xoshiro(42))
info = diagnostics(sol)
info.accepted, info.effective, info.outside, info.failures
```

At each of 64 logarithmically spaced ranges, fit the range rate and the
four angular coordinates. The lower range limit must be positive.
Use the fitted profile and local minima to propose ranges, retaining a
log-uniform component over the full domain. Near the solar escape speed,
use the conditional angular covariance to estimate the probability of a
bound orbit. This approximation affects only the proposal. Evaluate the
observations, prior and bound-orbit condition for each draw and divide by
the proposal density to obtain its importance weight.

`trials` includes rejected draws. Check the effective sample size before
interpreting the weights: even a large accepted sample can be dominated
by a few orbits. Use `predictsky` without additional conditional draws.

By default all accepted observations are retained. For a single profile
minimum, `shortarcod(od, method; retry_outlier = true)` can retry a failed
or poorly sampled fit (at least 100 trials, fewer than 10 effective samples).
With at least five observations and a failed chi-square test, try omitting
each position with a normalized residual above 5, one at a time. Retry only
if exactly one omission passes the test. Keep the retry only if it succeeds
with at least 10 effective samples. Check `info.outlier` for the omitted
index or `nothing`, and `info.mask` for the retained indices. Probabilities
then refer to the retained observations only.

### Orbital classes

For any weighted short-arc solution, sum the masses of the orbits in each
class at the solution epoch:

```julia
p = orbitprobabilities(sol, params)
score = 100 * p.neo
p.atira, p.aten, p.apollo, p.amor
orbitprobabilities(sol, params; classes = (high_inclination = x -> x.i > 30,))
```

The score is the percentage of the mass with heliocentric perihelion
distance below 1.3 au. It depends on the sampling measure, prior and
search limits. It is not a population-based digest2 score. Check the
weights and convergence before interpreting it.

The defaults use the [JPL orbital cuts](https://ssd-api.jpl.nasa.gov/doc/sbdb_filter.html)
with the outer belt, Centaur and trans-Neptunian bins restricted to
non-NEOs. These are geometric groups, not identifications. The groups
need not sum to one: the NEO fraction includes its subgroups, and an
unbound orbit can also have a small perihelion distance. An unweighted
confidence set does not define class probabilities.

### Short-term Earth encounters

For a weighted short-arc solution, use the same propagation parameters as
in the fit. The interval starts at the solution epoch, not the current date.

```julia
a = impactassessment(sol, params; days = 7, altitude = 100)
impact_probability(a), unresolvedprobability(a), geocentricscore(sol, params)
```

By default, `impactassessment` uses the available Julia threads to propagate
different orbits in parallel. Pass `Parameters(params; threads = false)` for
serial propagation, for instance when processing several objects in parallel.

The impact fraction sums the masses of trajectories entering the specified
height above WGS84. It depends on the sampled region and prior. Missing
propagations are reported separately, not counted as flybys. Zero sampled
entries do not exclude an impact. For each sample, `a.encounters` gives
the first entry or the minimum geocentric distance within the interval.
Times are UTC. Entry coordinates refer to atmospheric crossing, not a
predicted landing point. See [Impact monitoring](@ref ImpactMonitoring) for
the corresponding line of variations calculations.

The geocentric score is the percentage of orbital mass with negative
geocentric two-body energy at the epoch. It need not be high for an
impactor and does not identify an artificial satellite.

```julia
using Plots
plot(a; projection = :corridor, colorby = :time, probabilities = (0.68, 0.95))
plot(a; projection = :targetplane)
```

The corridor shows entry samples, colored by seconds since the first entry
or by Earth-fixed speed (`colorby = :speed`). Pass `observed = [(lon, lat)]`
in degrees and optionally `coastlines = (longitudes, latitudes)`. Contours
use the mass conditional on the plotted encounters. `maxpoints` limits the
scatter only. The target plane scales each hyperbolic encounter by its own
gravitationally focused Earth radius; the unit circle is a two-body reference,
not the atmospheric entry criterion.

Histograms of `:entrytime`, `:velocity` and `:distance` retain the original
probability masses. Only the last includes non-impacting trajectories.

### Automatic nominal orbit

Pass `nominal = AutomaticNominal()` to a short-arc method to try a
six-parameter least-squares fit at the common epoch, without rejecting
observations. For example:

```julia
sol = shortarcod(od, method; nominal = AutomaticNominal(), rng = Xoshiro(42))
orbit = nominalorbit(sol)
sol.nominal.status, sol.nominal.score
for mode in sol.nominal.modes
    @show mode.chi2 mode.fraction
    display(mode.orbit)
end
```

The example uses systematic ranging. Omit `rng` for the manifold of
variations. The fitted orbit is available only for at least two tracklets,
positive residual degrees of freedom, a bound heliocentric solution,
an acceptable chi-square and a positive-definite covariance. The score is
the formal fractional geocentric range uncertainty, when available.
The default limit of 0.1 is a heuristic, not a coverage guarantee.

When a ranging anchor is available, the selector also fits the angular
coordinates and range rate at fixed ranges to find additional starting
points. `sol.nominal.modes` lists distinct, bound fits that pass the
chi-square test, in order of increasing chi-square, even if their range
uncertainties are large. Two fits within one unit of Mahalanobis distance
using the sum of their Cartesian covariances count as the same solution.
For competing minima within the two-parameter
delta chi-square threshold (9.21 at the default significance of 0.99),
the status is `:multiple_modes` and `nominalorbit(sol)` returns `nothing`.
The fits do not carry probabilities. A finite search can miss a minimum.

Recheck the decision at each update. `predictsky(sol, ...)` always
uses the original ensemble, even if a nominal orbit is available.
Check `isempty(orbits(sol))` before making predictions.

### Sky probability contours

Use `skycontours` on the weighted predictions from any sampling method.
For the MOV, include the conditional draws when calling `predictsky`.
Systematic ranging already includes them by default. Choose a receiving
epoch by column index, or omit the index for a single epoch.

```julia
using Random: Xoshiro

c = skycontours(sky, 1; levels = (0.68, 0.95), rng = Xoshiro(42))
c.time, c.observer
c.areas                       # square arcminutes, in the order of c.levels

# For an independent follow-up obs at this time and station:
Γ = covariances(SourceWeights([obs]), 1)
pred = skycontours(sky, 1; measurement_covariance = Γ, rng = Xoshiro(42))
rank = pred(rad2deg(ra(obs)), rad2deg(dec(obs)))
inside95 = rank < 0.95
```

Use `c` for the object's position and `pred` for the measured position. For
example, before obtaining a follow-up you can use `radeccovariance(0.3, 0.2)`
for independent east and north errors of 0.3 and 0.2 arcseconds. The optional
third argument is their correlation. Use only the new measurement's covariance;
the orbital distribution already accounts for the observations used in the fit.

Each spherical kernel is convolved with the Gaussian measurement error in
its own local equal-area plane. This adds the covariance in (RA cos Dec, Dec)
to the kernel's isotropic variance without changing its probability mass.
The approximation is for small astrometric errors. No orbit is propagated again.

The value at a position is the estimated probability at **higher** density,
not the probability of the position itself. For example, a rank of 0.80 is
outside the 68% region but inside the 95% region. This is a prediction for
the specified orbit distribution, not a guarantee of follow-up coverage.
Unweighted confidence sets and missing predictions with positive mass are
not accepted.

To plot the boundaries, evaluate the same function on a grid in degrees.
For example, with Plots.jl and a field straddling zero right ascension:

```julia
α = range(-0.5, 0.5; length = 301)
δ = range(14.5, 15.5; length = 301)
contour(α, δ, c.(α', δ); levels = c.levels, xflip = true)
```

The density is estimated on the unit sphere, so a region may have several
disconnected parts. Each kernel has half the chord width enclosing at least
four rows and 1% of the probability, limited to 0.01 arcseconds through
5 degrees. Large ensembles are reduced by stratified sampling. Areas are
estimated by integrating inverse density over draws inside each contour,
independently of the plotting grid. Check sensitivity to `rng`, `draws` and
`maxkernels` for sparse predictions or positions close to a boundary.

### Plotting short arcs

Load Plots.jl to use the RecipesBase extension. For a solution `sol` and
predictions `sky` computed with the same parameters:

```julia
using Plots

plot(sol; projection = :qe, params, probabilities = (0.68, 0.95))
plot(sol; projection = :rangerate, params)
plot(sol; projection = :qH, params, V = 21.5)

c = skycontours(sky, 1)
plot(c; sky, resolution = 301)
plot(c; observed = [(rad2deg(ra(obs)), rad2deg(dec(obs)))])
```

Use `:qe`, `:qi`, `:ae` or `:ai` for heliocentric osculating elements at the
solution epoch. The semimajor axis is negative for hyperbolic samples.
Prefer `:qe` near escape, where the semimajor axis diverges. The dashed
lines mark the NEO boundary and escape where applicable. Use `:rangerate`
for simultaneous geocentric distance and radial velocity, not the
topocentric coordinates at the ranging anchor. For `:qH` supply a geocentric
apparent V magnitude at the solution epoch. This estimates H from the
instantaneous geometry, not a photometric fit over the arc.

Marker area is proportional to sample mass when available. Stars mark the
nominal orbit and diamonds mark other local minima, not their probability.
Set `shownominal = false`, `showmodes = false` or `boundaries = false` to
omit these. Pass additional orbits as `solutions` or use `plot!` to compare
ensembles. For weighted samples, `probabilities` draws approximate
highest-density contours of a uniform histogram smoothed with three
binomial passes along each axis. Check sensitivity to `bins` (default 64),
especially for thin or widely separated regions. These are not RMS curves.
To keep negligible tails from setting the bin width, the grid may omit
up to 0.1% of the mass, never more than a tenth of the mass outside the
outermost requested level. The ranks use the original total mass. The
scatter retains the tails. If either coordinate is constant, only the
scatter and overlays are shown. These rules also apply to motion contours.

Both recipes label the contours by probability. The defaults for 68%, 95%
and 99.7% are navy, dark orange and dashed purple. Pass `contourcolors`
and `contourstyles` as symbols or tuples in the requested level order.
For example, use color for the sampler and line style for the probability:

```julia
opts = (; probabilities = (0.68, 0.95), contourstyles = (:solid, :dash))
plot(mov; opts..., contourcolors = :navy, label = "MOV")
plot!(sr; opts..., contourcolors = :darkorange, label = "Systematic")
```

For a weighted short arc, pass the original optical problem `od` to plot
the fitted positions at their UTC epochs and observing sites. The crosses
and one-sigma ellipses use the positions and covariances in `od`. They do
not broaden the orbital contours. For a prediction instead, omit `od`
and specify the MPC observatory code and UTC time. Both forms require
fixed stations. Pass `params` if the fit used nondefault parameters.

```julia
using Dates
plot(sol, od; projection = :sky, stars = true, maglimit = 21)
plot(sol, od; projection = :vectors, maxpoints = 600)
plot(sol, od; projection = :motion)
plot(sol, od; projection = :ratepa)
plot(sol; projection = :sky, obscode = "F51", time = DateTime(2027, 1, 2, 6),
     probabilities = (0.68, 0.95, 0.997))
```

These calls propagate once per station. For repeated plots of the same
prediction, compute `predictsky` and `skycontours` once as above.
The sky recipe evaluates the existing spherical contours on a grid in
degrees. Pass `sky` for the sample overlay. For a small field, pass
`center = (α, δ)` in degrees and `covariance = Γ` in (RA cos Dec, Dec)
square arcseconds for a nominal position and its one-sigma ellipse.
This overlay does not change the probability regions. Set
`window = (αmin, αmax, δmin, δmax)` to choose the contour grid, e.g.
`(-0.5, 0.5, 14.5, 15.5)` across zero RA. Use the same window for
overlaid predictions and increase `resolution` for narrow features.

For a small field, fetch Gaia DR3 stars explicitly or pass local rows with
`ra`, `dec` (degrees at the observing epoch) and `mag`. This overlay is
available for `:sky` and `:vectors`. Marker size indicates brightness.
Stars within `matchradius` arcseconds of an observed position appear in
red. Proximity alone does not establish contamination.

```julia
stars = gaiastars(sky, 1; maglimit = 21)
plot(c; sky, stars, starlabels = true, observed = [(α, δ)], matchradius = 1.5)
```

The query applies proper motion when available. Sources with
`has_motion == false` remain at their catalogue positions. Neither parallax
nor perspective acceleration is included. Only `stars = true` on a solution
plot queries the archive. It fetches a single field (radius at most two
degrees) at the first plotted epoch. Set `window` to restrict the field
or pass previously fetched rows as `stars` to work offline.

Use the same predictions for instantaneous motion. No new propagation is
needed. The first two plots use the weighted motion samples at the time
and station of `c`, with the probability levels from `c.levels`. They do
not add position measurement errors to the rates.

```julia
plot(c; sky, projection = :motion)
plot(c; sky, projection = :ratepa, bins = 100, maxpoints = 500)
plot(c; sky, projection = :vectors, minutes = 5, maxarrows = 8)
```

For both motion plots supply `observed` and `modes` as collections of
(east, north) pairs in arcsec/minute and `center` as one such pair.
Pass `observed_covariance` to draw a one-sigma ellipse around each
measurement. Use one 2 by 2 matrix for all points or one per point.
Position plots use east and north in arcsec, defaulting to the measurement
covariance supplied to `skycontours`. Motion plots need a separate covariance
in (arcsec/minute)², also for `:ratepa`. The ellipses do not modify the
probability contours.

```julia
# Straight-line fit with independent positions of equal precision.
minutes = Dates.value.(times .- first(times)) ./ 60_000
Γrate = Γ / sum(abs2, minutes .- sum(minutes)/length(minutes))
plot(c; sky, projection = :motion, observed = [(east, north)],
     observed_covariance = Γrate)
```

The east component already includes cos(Dec). Position angle is measured
east of north and unwrapped about the highest-weight sample at the first
plotted epoch, using the same reference for all epochs. It is
undefined at zero speed. For `:vectors` the overlays remain (RA, Dec)
in degrees. Arrows show a local linear displacement over `minutes`
(default 0.2), not a propagation to a second epoch.

The open arrowheads have a length of `headsize` arcseconds (default 0.05),
capped at 8% of the displacement. Set it to zero for plain segments.
Changing the head size does not move the tip.

By default all positive-weight points and up to 8 arrows are displayed.
When a limit is smaller than the sample count, the recipe selects rows
at evenly spaced cumulative probability intervals. Repeated arrows are
shown once. Neither display limit changes the contour calculation.

## References
```@bibliography
Pages = ["orbitdetermination.md"]
Canonical = false
```
