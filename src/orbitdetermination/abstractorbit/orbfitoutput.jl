"""
    write_orbfit_equinoctial(filename, orbit)

Write `orbit` to `filename` in the OrbFit equinoctial elements format.
"""
function write_orbfit_equinoctial(filename::AbstractString, orbit::AbstractOrbit, params::Parameters)
    # Asteroid name
    name = replace(designation(orbit), " " => "")
    # Number of degrees of freedom
    Ndof = dof(orbit)
    # Reference epoch [MJD TDB]
    mjd = epoch(orbit) + MJD2000
    # Absolute magnitude and slope parameter
    H, G = absolutemagnitude(orbit, params)[1], params.slope
    # Equinoctial elements and their uncertainties
    eqn = equinoctial(orbit, params)
    idxs = [1, 2, 3, 5, 6, 4]
    ele = elements(eqn)[idxs]
    sig = sigmas(eqn)[idxs]
    # Covariance matrix and its eigenpairs
    Γ = Symmetric(covariance(eqn)[idxs, idxs])
    eig = eigen(Γ)
    if eig.values[1] < 0
        Γ = Γ + 2 * abs(eig.values[1]) * I
        eig = eigen(Γ)
    end
    cov = [Γ[i, j] for j in axes(Γ, 2), i in axes(Γ, 1) if i ≤ j]
    # Normal matrix and the weak direction
    C = inv(Γ)
    wea = eigvecs(C)[:, 1]
    nor = [C[i, j] for j in axes(C, 2), i in axes(C, 1) if i ≤ j]
    # Lines
    eqn_s = join([@sprintf("%24.16E", x) for x in ele], " ")
    mjd_s = @sprintf("%19.9f", mjd)
    H_s = string(@sprintf("%.3f", H), "  ", @sprintf("%.3f", G))
    lsp_s = string(Int(dynamicalmodel(orbit) == nongravs!), "  ", Ndof - 6, "    ", Ndof)
    rms_s = join([@sprintf("%13.5E", x) for x in sig], " ")
    eig_s = join([@sprintf("%13.5E", sqrt(x)) for x in eig.values], " ")
    wea_s = join([@sprintf("%9.5f", x) for x in wea], " ")
    cov_s = [join([@sprintf("%22.15E", y) for y in x], " ") for x in Iterators.partition(cov, 3)]
    nor_s = [join([@sprintf("%22.15E", y) for y in x], " ") for x in Iterators.partition(nor, 3)]
    # Assemble lines
    s = join([
        "format  = 'OEF2.0'       ! file format",
        "rectype = 'ML'           ! record type (1L/ML)",
        "refsys  = ECLM J2000     ! default reference system",
        "END_OF_HEADER",
        name,
        "! Equinoctial elements: a, e*sin(LP), e*cos(LP), tan(i/2)*sin(LN), tan(i/2)*cos(LN), mean long.",
        " EQU $eqn_s",
        " MJD $mjd_s TDB",
        " MAG  $H_s",
        "! Non-gravitational parameters: model used, number of model parameters, dimension",
        " LSP   $lsp_s",
        "! RMS  $rms_s",
        "! EIG $eig_s",
        "! WEA $wea_s",
        (" COV  $s" for s in cov_s)...,
        (" NOR  $s" for s in nor_s)...,
        ""
    ], '\n')
    write(filename, s)
    return nothing
end

"""
    read_orbfit_equinoctial(od, filename)
"""
function read_orbfit_equinoctial(od::ODProblem, filename::AbstractString,
                                 params::Parameters)
    # Read lines
    lines = readlines(filename)
    # Parse reference epoch
    i = findfirst(startswith(" MJD"), lines)
    jd0 = parse(Float64, split(lines[i])[2]) + (PE.J2000 - MJD2000)
    # Parse initial condition
    i = findfirst(startswith(" EQU"), lines)
    eqn = parse.(Float64, split(lines[i])[2:end])[[1, 2, 3, 6, 4, 5]]
    q00 = ecliptic2equatorial(equinoctial2cartesian(eqn)) + params.eph_su(jd0 - PE.J2000)
    # Reconstruct orbit
    return LeastSquaresOrbit(od, q00, jd0, params)
end