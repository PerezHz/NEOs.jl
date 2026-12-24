# [Astrometry](@id Astrometry)

NEOs can fetch, read and write astrometric observations of Near-Earth Objects. Currently,
it recognizes two types of astrometry: optical and radar. Each astrometry type is distributed
in various formats, depending on the source. Hence, NEOs defines an interface to work
with different formats in a uniform way.

## [Optical astrometry](@id OpticalAstrometry)

An optical observation is a tuple of topocentric right ascension and declination. NEOs can
parse optical astrometry in three different formats:
- The Minor Planet Center's [80-column](https://docs.minorplanetcenter.net/mpc-ops-docs/observations/mpc1992-format/) format,
    represented internally as `OpticalMPC80`.
- The Minor Planet Center's [ADES](https://github.com/IAU-ADES/ADES-Master/blob/master/ADES_Description.pdf) format,
    in XML or pipe-separated value (PSV) files, both represented internally as
    `OpticalADES`.
- The OrbFit's [RWO](https://neo.ssa.esa.int/objects/help#obs) format,
    represented internally as `OpticalRWO`.

To fetch the optical astrometry of a particular object, we use the following set of functions:
```julia
using NEOs

# optical = fetch_optical_[format]([designation], [source])

# 80-column
optical = fetch_optical_mpc80("2024 YR4", MPC)
optical = fetch_optical_mpc80("P12jLGB", NEOCP)
# ADES
optical = fetch_optical_ades("2024 YR4", MPC)
optical = fetch_optical_ades("P12jLGB", NEOCP)
# RWO
optical = fetch_optical_rwo("2024 YR4", NEOCC)
optical = fetch_optical_rwo("2024 YR4", NEODyS2)
```
which leverage the Minor Planet Center's [Observations API](https://docs.minorplanetcenter.net/mpc-ops-docs/apis/get-obs/) and the NEOCC's [Automated Data Access](https://neo.ssa.esa.int/computer-access).

Also, we can read and write observations from a file in a similar fashion:
```julia
# Read and write observations in their original format
optical = read_optical_mpc80("2024YR4.txt")
write_optical_mpc80(optical, "observations.txt")
optical = read_optical_ades("2024YR4.xml")
write_optical_ades(optical, "observations.xml")
optical = read_optical_rwo("2024YR4.rwo")
write_optical_rwo(optical, "observations.rwo")
```

For MPC80 and ADES files, `read_optical_astrometry` detects the format from the
contents of the file. We can also specify the format:

```julia
optical = read_optical_astrometry("observations.psv")
optical = read_optical_astrometry("observations.psv"; format = ADESPSVFormat())
optical = read_optical_ades("observations.psv"; format = :psv)
write_optical_ades(optical[1:3], "subset.psv")
```

The ADES reader uses the column names in each PSV observation block. As with
XML, it sorts the observations by date and removes duplicates. The reported
uncertainties are available to `SourceWeights` in both cases. The writer keeps
the original records, including the PSV headers needed to read a subset of the
observations. It does not convert between XML and PSV. Observations fetched
from the MPC in ADES format are still read as XML.

Regardless of the format, we can access the most important information in an optical observation
using the same functions:
```julia
x = optical[1]
date(x)             # Date of observation [UTC]
ra(x)               # Right ascension [rad]
dec(x)              # Declination [rad]
mag(x)              # Apparent magnitude
band(x)             # Photometric band
observatory(x)      # Observing telescope
catalogue(x)        # Reference star catalogue
rms(x)              # A-priori formal RMS [arcsec].
debias(x)           # Debiasing factor [arcsec].
```

### Light time

By default, the optical and radar calculations stop when the light-time
correction is small enough. The two radar legs are solved independently.

```@docs
LightTimeTolerance
```

Use the same settings for both kinds of astrometry or choose them separately:

```julia
criterion = LightTimeTolerance(atol = 1e-11, miniter = 2, maxiter = 6)
params = Parameters(opticaliter = criterion, radariter = criterion)
# To use the previous fixed numbers of corrections:
params = Parameters(opticaliter = 5, radariter = 10)
```

### Solar deflection

By default, the optical model includes the deflection of light from the
asteroid by the Sun. Choose the convention according to how the positions
were reduced, not the name of the reference catalogue.

```@docs
AbsoluteDeflection
DifferentialDeflection
NoDeflection
```

For example, to fit positions from which the stellar deflection was
subtracted, use `Parameters(deflection = DifferentialDeflection())`.
The choice applies to all optical observations in the fit. It does not
change the light-time solution or radar astrometry.

### Position and motion

Given the backward and forward propagations `bwd` and `fwd` and the
parameters `params`, we can compute the position and instantaneous motion
at the time and observatory of an optical observation `x`:

```julia
prediction = optical_astrometry(x; xva = (bwd, fwd), xve = params.eph_ea,
    xvs = params.eph_su, niter = params.opticaliter, deflection = params.deflection)
α, δ, vα, vδ = prediction  # Angles [arcsec] and rates [arcsec/sec]
motion = skymotion(prediction)
motion.east                # vα times the cosine of the predicted declination
motion.north               # vδ
motion.rate                # Angular speed [arcsec/sec]
motion.pa                  # Position angle east of north [deg]
```

For the corresponding optical residual `res`, `track_residuals(res, prediction)`
returns the along-track and cross-track residuals in `atct` [arcsec] and
the equivalent time offset in `dt` [sec]. A positive offset means the observed
position is ahead of the prediction. For a spacecraft with no velocity,
the position is still available but the instantaneous rates are `NaN`.

With jet transport, `prediction` contains four Taylor series. Evaluate them
at the desired corrections before calling `skymotion` or `track_residuals`.
Use `skyplanecovariance(prediction, fit)` with a least squares fit in the
same variables to obtain the joint covariance of east and north position
offsets and rates.

## Radar astrometry

A radar observation is a measurement of time-delay or Doppler shift. NEOs can
parse radar astrometry in two different formats:
- The JPL's [radar](https://ssd-api.jpl.nasa.gov/doc/sb_radar.html) format,
    represented internally as `RadarJPL`.
- The OrbFit's [RWO](https://neo.ssa.esa.int/objects/help#obs) format,
    represented internally as `RadarRWO`.

To fetch the radar astrometry of a particular object, we use the following set of functions:
```julia
using NEOs

# radar = fetch_radar_[format]([designation], [source])

# JPL
radar = fetch_radar_jpl("des" => "2024 YR4", JPL)
# RWO
radar = fetch_radar_rwo("2024 YR4", NEOCC)
radar = fetch_radar_rwo("2024 YR4", NEODyS2)
```
which leverage the JPL's [Small-Body Radar Astrometry API](https://ssd-api.jpl.nasa.gov/doc/sb_radar.html)
and the NEOCC's [Automated Data Access](https://neo.ssa.esa.int/computer-access).

Also, we can read and write observations from a file in a similar fashion:
```julia
# Read
radar = read_radar_jpl("2024YR4.json")
radar = read_radar_rwo("2024YR4.rwo")
# Write
write_radar_jpl(radar, "2024YR4.json")
write_radar_rwo(radar, "2024YR4.rwo")
```

Regardless of the format, we can access the most important information in a radar observation
using the same functions:
```julia
x = radar[1]
date(x)             # Date of observation [UTC]
measure(x)          # Time-delay [us] or Doppler shift [Hz]
frequency(x)        # Transmitter frequency [MHz]
observatory(x)      # Observing station
rms(x)              # A-priori formal RMS [same units as `measure(x)`]
debias(x)           # Debiasing factor [same units as `measure(x)`]
```
