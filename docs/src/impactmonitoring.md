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
