# Short-arc validation with Scout

Run from the repository root. Capture is opt-in and serial. Use an archive
outside the checkout. Do not redistribute live snapshots without checking
the terms of the [NASA/JPL CNEOS Scout API](https://ssd-api.jpl.nasa.gov/doc/scout.html).

## Collecting observations and orbits

Run independent fetch-only jobs under the archive owner's account. For
example, with absolute paths in JULIA, REPO and ARCHIVE and an existing
private archive directory, the Scout crontab entry is:

```cron
*/5 * * * * umask 077; flock -n "$ARCHIVE/scout.lock" "$JULIA" --project="$REPO" "$REPO/scripts/validation/scout/archive.jl" scout "$ARCHIVE/scout"
```

One summary request per pass, then one serial object request for each
unseen designation, lastRun, count and arc. Optional last argument: one
designation. Each raw response includes fileMPC and the sampled orbits.
Updates with the same summary key between polls can be missed. A count
or arc discrepancy is stored under review rather than matched. Matching
does not establish which weights or rejection mask JPL used.

In the existing legacy collector, keep its schedule and original fetch
of the Cartesian file and trkid sidecar. For each new, complete pair run:

```sh
flock "$ARCHIVE/legacy.lock" "$JULIA" --project="$REPO" "$REPO/scripts/validation/scout/archive.jl" legacy "$ARCHIVE/legacy" "$DESIG" "$CARTESIAN_FILE" "$TRKIDS"
```

Pass the sidecar value, not the filename. This step fetches ADES XML and
OBS80 independently, checking IDs, stations, times and positions. It does
not generate an orbit or run a fit. Only compare matched snapshots with
the same MPC80 fingerprint in manifest.json, not nearest timestamps.
Hashes in the manifest cover the uncompressed contents. Do not run a
second Scout fetch in the legacy job. Keep the heavier station-specific
capture below for dedicated ephemeris comparisons.

## Station-specific capture

```sh
julia --project=. scripts/validation/scout/test_capture.jl
julia --project=. scripts/validation/scout/capture.jl summary
julia --project=. scripts/validation/scout/capture.jl capture DIR DESIGNATION DISTANT_SITE
julia --project=. scripts/validation/scout/capture.jl replay SNAPSHOT
```

Use `capture(dir, id, site; expected=mpc80_text)` to require a specific
revision. The key includes the Scout run and a SHA-256 fingerprint of
complete MPC80 optical records, ignoring order and line endings but not
multiplicity. A new count or correction is a new input. A skipped revision
cannot be reconstructed. Record missing revisions, failed requests and
unsupported sites in the acquisition log. Retry a changed run from scratch.
Directories starting with `pending-` are not snapshots.

Fit **only** `read_optical_mpc80(joinpath(path, "observations.obs"))`.
Reserve `replay(path).products` for comparison. Each station response pairs
its own orbit and ephemeris tables by `idx`, not row order. Do not assume
two requests sampled the same trajectories. Interpret columns by their
field names. Compare the geocenter, discovery station and a remote station
at 1, 3, 6, 12 and 24 hours from the last observation rounded to UTC seconds.
Use the returned epochs. Angles are degrees, motion is arcsec/minute,
ranges are au and sigma-pos is arcminutes, not a containment radius.

## Comparison protocol

Choose 12 development and 12 locked objects before fitting. Keep all
revisions of a designation together. Log order, arc, rate, score and
station choices. Include at least two per split, where available, in
each group: discovery tracks shorter than 30 minutes, fast or high
parallax objects, slow objects, and multi-site or multi-night arcs.
Include low and high NEO scores. Seek consecutive revisions, RA wrap
and high declination. Compare revisions at common UTC epochs as well.
Do not replace an object because the fit is poor.

Check the comparator against permutations, known shifts and split samples
of Scout first. Verify element and motion conventions by replay before
scoring. Freeze the solver configuration, seeds and comparator before
opening the locked set. Use the actual sample count, five independent
seeds for stochastic draws and a doubled resolution check. Give each
object one vote. Do not claim validation from a pilot.

Proposed engineering tolerances per site and epoch, using great-circle
separations and b = max(Scout 68% radius, 1 arcsec):

* Median position error at most 0.25 b. Allow 25% or 1 arcsec, whichever
  is larger, for the 68% and 95% containment radii about each median.
* Mean projected Wasserstein-1 distance of the unit directions over 32
  fixed axes including local east and north, divided by max(2 sin(b/2),
  1e-12) with b in radians, at most 0.25.
* East/north motion error at most 10% of the speed or 0.1 arcsec/minute,
  whichever is larger. Report PA separately.
* Weighted empirical CDF distances at most 0.15 for topocentric and
  heliocentric range, q, e and inclination. Allow 0.10 difference in
  the sample NEO fraction, distinct from the headline score.
