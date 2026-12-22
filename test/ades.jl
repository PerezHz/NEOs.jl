using NEOs
using Test
using NEOs: OpticalADES, parse_optical_ades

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
