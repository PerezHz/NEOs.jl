# NEOCP

Use `scripts/neocp/samplemov.jl` to sample the manifold of variations of an
object on the [NEO Confirmation Page (NEOCP)](https://www.minorplanetcenter.net/iau/NEO/toconfirm_tabular.html).
The script calls `shortarcod` with `ManifoldOfVariations`
and writes the orbits in the NEOCP format. To use the current checkout,
run the following commands from the root of the repository:

```sh
julia --project=scripts/neocp -e 'using Pkg; Pkg.develop(path=pwd()); Pkg.instantiate()'
julia --project=scripts/neocp scripts/neocp/samplemov.jl -h
```

Pass a local ADES XML, ADES PSV or MPC80 file to work offline. Use
`--trkids` to select ADES tracklets before computing the weights. The
default is Veres17. With `--weights source`, reported uncertainties are
used where available and Veres17 otherwise.

```sh
julia --project=scripts/neocp -p 2 scripts/neocp/samplemov.jl -i observations.psv --weights source --refine --minimum -o orbits.neos
```

The script uses the workers started with `-p` to fit independent batches
of grid cells. Both the chi-square cut and the refinement are applied to
the combined results. Unlike the historical script, this uses the cell
centers of every admissible component, fits all accepted observations
at a common epoch and does not download external weights.
Use `--adaptive` instead of `--refine` to concentrate the second grid along
a narrow correlation between range and range rate when one is detected.
With `--median`, this also allows one extra local pass if fewer than 10
effective samples remain on a single rectangular grid.

By default the output lists the variants in order of increasing chi-square.
The following options put the requested orbits first, in the order shown,
without reordering the sample returned by the package:

- `--minimum`: member with the smallest chi-square (`NEOCPMinim`).
- `--penalty`: separate penalized `mmov` refit starting at the best
  grid member (`NEOCPPenal`). It does not contribute to the sample weights.
- `--median`: member nearest the weighted sky median one day after the
  anchor tracklet, at its station (`NEOCPMedia`). This requires a fixed
  station, `MOVSurface` weights and predictions for all members
  of positive mass. For a pair of observations, use `--minimum` instead.

The script prints the common epoch in JD TDB. As in the historical
output, the epoch field is blank and the `r.m.s.` column gives the
normalized RMS. If two rules select the same member both labels are kept.

Passing a designation instead of a file requests the current NEOCP
astrometry. The optional `--scout`, `--neoscan` and `--neocp` flags fetch
external results for comparison only. The figures below are historical
examples for objects listed on January 17, 2025, not live test cases.

![Manifold of variations sampling for NEOCP object A11xtrt](figures/A11xtrt.png)

![Manifold of variations sampling for NEOCP object JKu348](figures/JKu348.png)

![Manifold of variations sampling for NEOCP object TF26AC0](figures/TF26AC0.png)

![Manifold of variations sampling for NEOCP object X88481](figures/X88481.png)

!!! note
    In the figures above, the main differences between NEOs, NEOCP, NEOScan and Scout are due to the sampling strategy. On one hand, both NEOs and NEOScan follow [Spoto2018](@cite) and use a refined square grid. On the other hand, NEOCP uses a Markov Chain Monte Carlo algorithm to sample the manifold of variations, while Scout follows the systematic ranging approach described by [Farnocchia2015b](@cite).

## References
```@bibliography
Pages = ["neocp.md"]
Canonical = false
```
