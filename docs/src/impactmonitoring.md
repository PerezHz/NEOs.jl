# [Impact monitoring](@id ImpactMonitoring)

!!! warning
    The impact monitoring code is under active development.

## Impact and unresolved probabilities

For a weighted short-arc solution, `impact_probability` sums the weights of
trajectories that enter the atmosphere during the specified interval.
`unresolvedprobability` sums the weights of trajectories whose encounters
could not be resolved. These are neither entries nor flybys, and their
weights are not redistributed.

```julia
a = impactassessment(sol, params; days = 7, altitude = 100)
impact_probability(a), unresolvedprobability(a)
```

Use `impactdiagnostics` to check how well each outcome is sampled.

```julia
d = impactdiagnostics(a, sol, params)
d.effective, d.impact.effective, d.nonimpact.effective
d.impact.minimum_chi2, d.nonimpact.minimum_chi2
d.impact.median_range, d.nonimpact.median_range
d.bounds, d.mcse, d.nominal_status, d.fit
```

For each class of positive weights, the effective sample size is
``(\sum_i w_i)^2 / \sum_i w_i^2``. A large overall value can coexist with
very few effective entries. Zero sampled entries do not rule out impact.
On a grid this measures the concentration of weights, not independent draws.
For Markov chains use the sampling error of the entry indicator and the
convergence diagnostics in `diagnostics(a).stats` instead of counting draws.
The sampling error is in probability units and cannot detect a missed mode.

Passing `sol` also compares the two classes at the solution epoch. Similar
minimum sampled chi-squares at different median distances suggest that the
astrometry alone does not distinguish the outcomes. Do not interpret the
sample minimum as the chi-square of a least-squares fit. If a nominal fit
was retained by `AutomaticNominal`, inspect `d.fit` for its chi-square,
degrees of freedom and largest normalized residual. Use `diagnostics(a)`
to check the sampler status and the observations and timing errors used.

The interval `d.bounds` runs from the measured impact mass to that mass
plus all unresolved mass, independently of sampling error.

For a line of variations (LOV), `impact_probability` gives the probability
of each verified virtual impactor. Given the returns `RTs` along the LOV:

```julia
vis = virtualimpactors(IM, lov, RTs, params)
impact_probability.(vis)
unresolvedprobability(RTs)
```

Here `unresolvedprobability` sums **upper bounds** on the impact probability
of gaps in the returns, by default those marked `:negligible` or `:unresolved`.
It is not a measured fraction of the orbital ensemble.
