using NEOs
using Test
using NEOs: OpticalADES, parse_optical_ades

@testset "Space-based observer velocities" begin
    header = "# version=2022\ntrkSub|mode|stn|sys|ctr|pos1|pos2|pos3|vel1|vel2|vel3|obsTime|ra|dec\n"
    row = "TEST|CCD|C51|ICRF_KM|399|7000|0|0|0.1|7.5|-0.2|2024-01-01T06:10:00Z|12|-5"
    x = only(parse_optical_ades(header * row))
    state = [7000, 0, 0, 0.1, 7.5, -0.2]
    @test obsposvelECI(x) == state
    xml = """
    <ades version="2022"><optical>
      <trkSub>TEST</trkSub><mode>CCD</mode><stn>C51</stn><sys>ICRF_AU</sys><ctr>399</ctr>
      <pos1>$(7000 / NEOs.au)</pos1><pos2>0</pos2><pos3>0</pos3>
      <vel1>$(0.1 * NEOs.daysec / NEOs.au)</vel1><vel2>$(7.5 * NEOs.daysec / NEOs.au)</vel2>
      <vel3>$(-0.2 * NEOs.daysec / NEOs.au)</vel3>
      <obsTime>2024-01-01T06:10:00Z</obsTime><ra>12</ra><dec>-5</dec>
    </optical></ades>
    """
    @test obsposvelECI(only(parse_optical_ades(xml))) ≈ state
    trk = only(reduce_tracklets([x]))
    @test obsposvelECI(trk) == state
    params = Parameters()
    A = AdmissibleRegion(trk, params)
    t = NEOs.dtutc2days(trk.date)
    @test A.observer ≈ params.eph_ea(t) + NEOs.kmsec2auday(state) - params.eph_su(t)

    # An explicit zero is a measurement. An incomplete velocity is not.
    for v in ("||", "0.1||-0.2", "0|0|0")
        y = only(parse_optical_ades(header * replace(row, "0.1|7.5|-0.2" => v)))
        @test obsposvelECI(y)[1:3] == state[1:3]
        if v == "0|0|0"
            @test iszero(obsposvelECI(y)[4:6])
        else
            @test all(isnan, obsposvelECI(y)[4:6])
            @test iszero(AdmissibleRegion(only(reduce_tracklets([y])), params))
        end
    end

    # A close pair may supply a mean velocity, but a longer gap must not.
    firstrow = replace(row, "0.1|7.5|-0.2" => "||")
    lastrow = replace(firstrow, "7000|0|0" => "7000|75|0", "10:00" => "10:10", "12|-5" => "12.001|-5")
    pair = parse_optical_ades(header * firstrow * "\n" * lastrow)
    @test obsposvelECI(only(reduce_tracklets(pair)))[4:6] == [0, 7.5, 0]
    @test all(o -> all(isnan, obsposvelECI(o)[4:6]), pair)
    @test obsposvelECI(only(reduce_tracklets([x, last(pair)]))) == state
    wide = parse_optical_ades(header * firstrow * "\n" * replace(lastrow, "10:10" => "20:00"))
    @test all(isnan, obsposvelECI(only(reduce_tracklets(wide)))[4:6])

    # Repeated positions give no velocity estimate and hence no MOV starting points.
    repeated = parse_optical_ades(header * firstrow * "\n" * replace(lastrow, "7000|75" => "7000|0"))
    od = ODProblem(newtonian!, repeated; debias = ZeroDebiasing)
    trk = only(od.tracklets)
    @test nobs(trk) == 2
    @test all(isnan, obsposvelECI(trk)[4:6])
    empty_region = AdmissibleRegion(trk, params)
    @test iszero(empty_region)
    @test isempty(NEOs.iodinitcond(empty_region))
    @test iszero(mmov(od, empty_region, 0.1, 0.0, params))
    @test iszero(mmov(od, NEOs.zerolsorbit(od), 1, params))
    @test length(NEOs.iodinitcond(A)) == 4
end

@testset "Ground-based ADES tracklets without identifiers" begin
    psv = """
    # version=2022
    trkSub|mode|stn|obsTime|ra|dec|trkID
    TEST|CCD|691|2024-01-01T06:00:00Z|12.00|60.00|
    TEST|CCD|691|2024-01-01T06:01:00Z|12.02|59.99|
    TEST|CCD|704|2024-01-01T06:03:00Z|12.08|59.97|
    TEST|CCD|691|2024-01-01T06:04:00Z|12.09|59.96|explicit
    TEST|CCD|691|2024-01-02T06:02:00Z|12.16|59.90|
    """
    trks = reduce_tracklets(parse_optical_ades(psv))
    @test NEOs.opticalindices.(trks) == [[1, 2], [3], [4], [5]]
end

@testset "ADES XML and PSV" begin
    # The first observation has no reported uncertainties. The second block
    # changes the column order and includes a satellite position.
    header = "trkSub | mode | stn | obsTime | ra | dec | rmsRA | rmsDec | rmsCorr | trkID | precTime"
    firstrow = "TEST | CCD | 691 | 2024-01-01T06:00:00Z | 12 | -5 | | | | id1 |"
    lastrow = "TEST | CCD | 691 | 2024-01-01T06:20:00Z | 13 | -6 | 0.1 | 0.3 | -0.4 | id1 | 10"
    psv = """
    # version=2022
    # observatory
    ! mpcCode 691

    $header
    $lastrow
    $firstrow
    $firstrow
    # observatory
    ! mpcCode C51
    stn|trkSub|mode|sys|pos1|pos2|pos3|obsTime|dec|ra|logSNR
    C51|TEST|CCD|ICRF_KM|7000|120|25|2024-01-01T06:10:00.123Z|-5.5|12.5|1.2
    """
    xml = """
    <ades version="2022">
      <obsBlock><obsContext><observatory><mpcCode>691</mpcCode></observatory></obsContext>
        <obsData>
          <optical>
            <trkSub>TEST</trkSub><mode>CCD</mode><stn>691</stn><trkID>id1</trkID>
            <obsTime>2024-01-01T06:00:00Z</obsTime><ra>12</ra><dec>-5</dec>
            <rmsRA/><rmsDec> </rmsDec>
          </optical>
          <optical>
            <trkSub>TEST</trkSub><mode>CCD</mode><stn>691</stn><trkID>id1</trkID>
            <obsTime>2024-01-01T06:20:00Z</obsTime><ra>13</ra><dec>-6</dec>
            <rmsRA>0.1</rmsRA><rmsDec>0.3</rmsDec><rmsCorr>-0.4</rmsCorr><precTime>10</precTime>
          </optical>
        </obsData>
      </obsBlock>
      <obsBlock><obsData><optical>
        <trkSub>TEST</trkSub><mode>CCD</mode><stn>C51</stn><sys>ICRF_KM</sys>
        <pos1>7000</pos1><pos2>120</pos2><pos3>25</pos3>
        <obsTime>2024-01-01T06:10:00.123Z</obsTime><ra>12.5</ra><dec>-5.5</dec>
      </optical></obsData></obsBlock>
    </ades>
    """
    a = parse_optical_ades(xml)
    b = parse_optical_ades(psv)
    @test a == b
    @test b isa Vector{OpticalADES{Float64}}
    @test length(b) == 3
    @test issorted(b)
    # Observation equality only checks the time, coordinates and station.
    @test all(isequal(getfield(x, f), getfield(y, f)) for (x,y) in zip(a,b)
              for f in fieldnames(eltype(b)) if f != :source)
    @test trackletid.(b) == ["id1", "", "id1"]
    @test observatory(b[2]).coords == [7000, 120, 25]
    @test covariances(SourceWeights(a)) == covariances(SourceWeights(b))
    @test covariances(SourceWeights(b))[3] ≈ radeccovariance(0.1, 0.3, -0.4)
    @test nobs.(reduce_tracklets(a)) == nobs.(reduce_tracklets(b))
    @test occursin("logSNR", b[2].source)

    mktempdir() do dir
        file = joinpath(dir, "observations.txt")
        write(file, "\ufeff" * replace(psv, "\n" => "\r\n"))
        for format in (:auto, :ades, "PSV", ADESPSVFormat())
            @test load_optical_astrometry(file; format) == (b, "ades")
            @test read_optical_ades(file; format) == b
        end
        @test_throws ArgumentError fetch_optical_astrometry("433"; format = :psv)
        other = parse_optical_ades(replace(psv, "version=2022" => "version=2017"))
        before = read(file)
        @test_throws ArgumentError write_optical_ades([b[1], other[2]], file)
        @test_throws ArgumentError write_optical_ades([a[1], b[2]], file)
        @test read(file) == before
        @test_throws ArgumentError write_optical_ades(b, joinpath(dir, "out.xml"))
        out = joinpath(dir, "out.psv")
        write_optical_ades(b, out)
        @test count("# version", read(out, String)) == 1
        @test getfield.(read_optical_ades(out), :source) == getfield.(b, :source)
        write_optical_ades(b[2:2], out)
        @test only(read_optical_ades(out)).source == b[2].source

        # A standalone header ends the preceding observatory's block.
        g96 = replace(lastrow, "691" => "G96")
        rows = parse_optical_ades("# version=2022\n# observatory\n! mpcCode 691\n" *
                                  "$header\n$firstrow\n$header\n$g96")
        @test occursin("! mpcCode 691", first(rows).source)
        write_optical_ades(rows[2:2], out)
        @test read(out, String) == "# version=2022\n$header\n$g96\n"

        write_optical_ades(a, file)
        @test read_optical_astrometry(file; format = ADESXMLFormat()) == b

        # A vertical bar in column 14 is an MPC80 program code, not a PSV separator.
        write(file, "     K11D10V*|C2011 02 26.30148 10 35 36.34 +06 07 35.5          21.1 Vr~0TBhG96\n")
        @test only(read_optical_astrometry(file)) == only(read_optical_mpc80(file))
    end

    # Unblocked observations, with a new header for an occultation.
    occ = "trkSub|stn|obsTime|mode|raStar|decStar|deltaRA|deltaDec\n" *
          "TEST|691|2024-01-02T06:00:00Z|OCC|12|0|1|0"
    rows = parse_optical_ades("$header\n$firstrow\n$occ")
    @test length(rows) == 2
    @test ra(last(rows)) ≈ deg2rad(12) + arcsec2rad(1.0)
    shortrow = "TEST | CCD | 691 | 2024-01-01T06:00:00Z | 12 | -5"
    shortobs = only(parse_optical_ades("$header\n$shortrow"))
    @test measure(shortobs) == measure(first(b))
    @test isnan(shortobs.rmsra) && isempty(trackletid(shortobs))
    @test_throws ArgumentError parse_optical_ades("$header\nTEST|CCD|691")
    @test_throws ArgumentError parse_optical_ades("$header\n" * replace(shortrow, " | -5" => ""))
    @test_throws ArgumentError parse_optical_ades(firstrow)
    @test_throws ArgumentError parse_optical_ades("$header\n$firstrow|unexpected")
    @test_throws ArgumentError parse_optical_ades("$header|ra\n$firstrow|13")
    @test_throws ArgumentError parse_optical_ades("$header\n" * replace(firstrow, "-5" => "bad"))
    @test_throws ArgumentError parse_optical_ades("$header\n" * replace(firstrow, "691" => ""))
end
