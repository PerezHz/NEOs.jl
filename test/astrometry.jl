using NEOs
using Dates
using PlanetaryEphemeris
using SatelliteToolboxTransformations
using Test

using NEOs: SCRATCH_PATH

const TEST_DATA = joinpath(pkgdir(NEOs), "test", "data")

@testset "AbstractAstrometry" begin

    @testset "Utils" begin

        # numberofdays
        date1, date2 = julian2datetime(PE.J2000), now()
        @test floor(Int, numberofdays([date1, date2])) == floor(date2 - date1, Day).value

        # (un)packdesig

        # This tests are based on the examples in:
        # https://docs.minorplanetcenter.net/mpc-ops-docs/designations/provisional-designations/
        packedids = [
            "J95X00A", "J95X01L", "J95F13B", "J98SA8Q", "J98SC7V",
            "J98SG2S", "K99AJ3Z", "K08Aa0A", "K07Tf8A", "PLS2040",
            "T1S3138", "T2S1010", "T3S4101", "K26Cz9Z", "_QC0000",
            "_QC0aEM", "_QCzzzz", "K23B00A", "K24C03Z", "K25Dz9Z",
            "_PD0000", "_QD000N", "_RD0aEM", "_SEZZZZ", "_TFzzzz"
        ]

        unpackedids = [
            "1995 XA", "1995 XL1", "1995 FB13", "1998 SQ108", "1998 SV127",
            "1998 SS162", "2099 AZ193", "2008 AA360", "2007 TA418", "2040 P-L",
            "3138 T-1", "1010 T-2", "4101 T-3", "2026 CZ619", "2026 CA620",
            "2026 CZ6190", "2026 CL591673", "2023 BA", "2024 CZ3", "2025 DZ619",
            "2025 DA620", "2026 DY620", "2027 DZ6190", "2028 EA339749", "2029 FL591673"
        ]

        @test all(unpackdesig.(packedids) .== unpackedids)
        @test all(packdesig.(unpackedids) .== packedids)

        @test unpackdesig("K09B010") == "2009 B1"
        @test unpackdesig("K88AA30") == "2088 A103"
        @test unpackdesig("J94P01b") == "1994 P1-B"

        # (un)packnum
        # This tests are based on the examples in:
        # https://docs.minorplanetcenter.net/mpc-ops-docs/designations/packed-designations/
        packednums = [
            "03202", "50000", "A0345", "a0017", "K3289",
            "~0000", "~000z", "~AZaz", "~zzzz", "0003I"
        ]
        unpackednums = [
            "3202", "50000", "100345", "360017", "203289",
            "620000", "620061", "3140113", "15396335", "3I"
        ]

        @test all(unpacknum.(packednums) .== unpackednums)
        @test all(packnum.(unpackednums) .== packednums)

        dict = fetch_designation_information("2010 EJ27", "2017 HK118")
        @test haskey(dict, "2010 EJ27") && haskey(dict, "2017 HK118")
        @test dict["2010 EJ27"]["unpacked_secondary_provisional_designations"] == ["2017 HK118"]
        @test dict["2017 HK118"]["unpacked_primary_provisional_designation"] == "2010 EJ27"

        dict = fetch_mpec_information("2008 TC3", "2014 AA")
        @test haskey(dict, "request") && haskey(dict, "results")
        @test haskey(dict["request"], "terms") && dict["request"]["terms"] == ["2008 TC3", "2014 AA"]
        @test haskey(dict["results"], "2008 TC3") && !isempty(dict["results"]["2008 TC3"])
        @test haskey(dict["results"], "2014 AA") && !isempty(dict["results"]["2014 AA"])
    end

    @testset "Earth Orientation Parameters" begin
        using NEOs: EOP_IAU2000A, convert_usno_to_iers

        @test isa(EOP_IAU2000A, EopIau2000A)

        filename1 = joinpath(TEST_DATA, "finals2000A.all.csv")
        filename2 = joinpath(TEST_DATA, "finals2000A.all")
        text1 = read(filename1, String)
        text2 = read(filename2, String)
        convert_usno_to_iers(filename2)
        text3 = read(filename2, String)
        if Sys.iswindows()
            # Windows uses \r\n as newline instead of \n
            text1 = replace(text1, "\r\n" => '\n')
            text3 = replace(text3, "\r\n" => '\n')
        end
        @test text1 == text3
        write(filename2, text2)
    end

    @testset "CatalogueMPC" begin

        using NEOs: CATALOGUES_MPC, CatalogueMPC, isdeprecated, isunknown, unknowncat,
            parse_catalogues_mpc, read_catalogues_mpc

        # Check global variable CATALOGUES_MPC[]
        @test allunique(CATALOGUES_MPC[])
        @test issorted(CATALOGUES_MPC[])
        @test isa(CATALOGUES_MPC[], Vector{CatalogueMPC})
        @test count(isdeprecated, CATALOGUES_MPC[]) == 42
        @test count(isunknown, CATALOGUES_MPC[]) == 1

        # Parse CatalogueMPC
        gaia_s = """
        [
            {
                "Value": "Gaia2016",
                "Meaning": "Gaia epoch 2016",
                "Deprecated": "No"
            }
        ]
        """
        gaia_p = parse_catalogues_mpc(gaia_s)
        @test isa(gaia_p, Vector{CatalogueMPC})
        @test isone(length(gaia_p))
        gaia = first(gaia_p)
        @test gaia.code == '6'
        @test gaia.value == "Gaia2016"
        @test gaia.meaning == "Gaia epoch 2016"
        @test !isdeprecated(gaia)
        @test gaia in CATALOGUES_MPC[]
        @test isa(string(gaia), String)

        # Unknown catalogue
        unkcat = unknowncat()
        @test isunknown(unkcat)
        @test !isunknown(gaia)

        # CatalogueMPC equality
        @test unkcat == unkcat
        @test gaia == gaia
        @test gaia != unkcat

        # Read catalogues file
        CATALOGUES_PATH = joinpath(SCRATCH_PATH[], "astCat_photCat.json")
        @test isfile(CATALOGUES_PATH)
        cats = read_catalogues_mpc(CATALOGUES_PATH)
        @test CATALOGUES_MPC[] == cats

        # Update catalogues file
        # Note: the tests below have been commented as they break consistently
        # in Github because the MPC's website rejects the HTTP request needed
        # to download the catalogues file (16/12/2025)
        # update_catalogues_mpc()
        # @test allunique(CATALOGUES_MPC[])
        # @test issorted(CATALOGUES_MPC[])
        # @test isa(CATALOGUES_MPC[], Vector{CatalogueMPC})
        # @test count(isdeprecated, CATALOGUES_MPC[]) == 42
        # @test count(isunknown, CATALOGUES_MPC[]) == 1

        # Search catalogue code and value
        cat = search_catalogue_code('6')
        @test cat == gaia
        cat = search_catalogue_value("Gaia2016")
        @test cat == gaia

    end

    @testset "ObservatoryMPC" begin

        using NEOs: OBSERVATORIES_MPC, ObservatoryMPC, isoptical, isoccultation,
            issatellite, isradar, isroving, isgeocentric, hascoord, isunknown,
            unknownobs, parse_observatories_mpc, read_observatories_mpc

        # Check global variable OBSERVATORIES_MPC[]
        Ntotal = length(OBSERVATORIES_MPC[])
        Nradar = count(isradar, OBSERVATORIES_MPC[])
        Ncoord = count(hascoord, OBSERVATORIES_MPC[])
        Nroving = count(isroving, OBSERVATORIES_MPC[])
        Nunknown = count(isunknown, OBSERVATORIES_MPC[])
        Noptical = count(isoptical, OBSERVATORIES_MPC[])
        Nsatellite = count(issatellite, OBSERVATORIES_MPC[])
        Ngeocentric = count(isgeocentric, OBSERVATORIES_MPC[])
        Noccultation = count(isoccultation, OBSERVATORIES_MPC[])

        @test issorted(OBSERVATORIES_MPC[])
        @test allunique(OBSERVATORIES_MPC[])
        @test isa(OBSERVATORIES_MPC[], Vector{ObservatoryMPC{Float64}})

        @test Nroving ≥ 2
        @test Nunknown == 0
        @test Ngeocentric ≥ 2
        @test Noccultation ≥ 2
        @test Noptical + Nradar ≤ Ncoord
        @test Nsatellite + Nroving + Noccultation ≥ Ntotal - Ncoord
        @test Noptical + Nradar + Nroving + Nsatellite + Noccultation == Ntotal

        # Parse ObservatoryMPC
        lemmon_s = """
        {
            "G96": {
                "created_at": "Sat, 25 May 2019 00:11:26 GMT",
                "firstdate": "2007-09-14",
                "lastdate": null,
                "longitude": "249.21128",
                "name": "University of Arizona Mt. Lemmon Survey",
                "name_latex": "University of Arizona Mt. Lemmon Survey",
                "name_utf8": "University of Arizona Mt. Lemmon Survey",
                "obscode": "G96",
                "observations_type": "optical",
                "old_names": ["Mt. Lemmon Survey"],
                "rhocosphi": "0.845107",
                "rhosinphi": "0.533611",
                "short_name": "University of Arizona Mt. Lemmon Survey",
                "updated_at": "Tue, 26 May 2026 20:34:56 GMT",
                "uses_two_line_observations": false,
                "web_link": "https://catalina.lpl.arizona.edu/"
            }
        }
        """
        lemmon_p = parse_observatories_mpc(lemmon_s)
        @test isa(lemmon_p, Vector{ObservatoryMPC{Float64}})
        @test isone(length(lemmon_p))
        lemmon = first(lemmon_p)
        @test lemmon.code == "G96"
        @test lemmon.coords == [249.21128, 0.845107, 0.533611]
        @test lemmon.name == "University of Arizona Mt. Lemmon Survey"
        @test lemmon.uses_two_line_observations == false
        @test lemmon.observations_type == "optical"
        @test lemmon in OBSERVATORIES_MPC[]
        @test isa(string(lemmon), String)

        # Unknown observatory
        unkobs = unknownobs()
        @test !hascoord(unkobs)
        @test isunknown(unkobs)
        @test !isunknown(lemmon)

        # ObservatoryMPC equality
        @test unkobs == unkobs
        @test lemmon == lemmon
        @test lemmon != unkobs

        # Read observatories file
        OBSERVATORIES_PATH = joinpath(SCRATCH_PATH[], "observatoriesmpc.json")
        @test isfile(OBSERVATORIES_PATH)
        obs = read_observatories_mpc(OBSERVATORIES_PATH)
        @test OBSERVATORIES_MPC[] == obs

        # Update observatories file
        update_observatories_mpc()

        Ntotal = length(OBSERVATORIES_MPC[])
        Nradar = count(isradar, OBSERVATORIES_MPC[])
        Ncoord = count(hascoord, OBSERVATORIES_MPC[])
        Nroving = count(isroving, OBSERVATORIES_MPC[])
        Nunknown = count(isunknown, OBSERVATORIES_MPC[])
        Noptical = count(isoptical, OBSERVATORIES_MPC[])
        Nsatellite = count(issatellite, OBSERVATORIES_MPC[])
        Ngeocentric = count(isgeocentric, OBSERVATORIES_MPC[])
        Noccultation = count(isoccultation, OBSERVATORIES_MPC[])

        @test issorted(OBSERVATORIES_MPC[])
        @test allunique(OBSERVATORIES_MPC[])
        @test isa(OBSERVATORIES_MPC[], Vector{ObservatoryMPC{Float64}})

        @test Nroving ≥ 2
        @test Nunknown == 0
        @test Ngeocentric ≥ 2
        @test Noccultation ≥ 2
        @test Noptical + Nradar ≤ Ncoord
        @test Nsatellite + Nroving + Noccultation ≥ Ntotal - Ncoord
        @test Noptical + Nradar + Nroving + Nsatellite + Noccultation == Ntotal

        # Search observatory code
        obs = search_observatory_code("G96")
        @test obs == lemmon

        # Types of observations
        obs = search_observatory_code("F51")
        @test hascoord(obs)
        @test isoptical(obs)

        obs = search_observatory_code("244")
        @test hascoord(obs)
        @test isoccultation(obs)
        obs = search_observatory_code("275")
        @test !hascoord(obs)
        @test isoccultation(obs)

        obs = search_observatory_code("274")
        @test !hascoord(obs)
        @test issatellite(obs)

        obs = search_observatory_code("251")
        @test hascoord(obs)
        @test isradar(obs)

        obs = search_observatory_code("270")
        @test !hascoord(obs)
        @test isroving(obs)

        obs = search_observatory_code("500")
        @test hascoord(obs)
        @test isgeocentric(obs)

        # Fetch obervatory information
        obs = fetch_observatory_information("G96")
        @test obs["created_at"] == "Sat, 25 May 2019 00:11:26 GMT"
        @test obs["firstdate"] == "2004-09-22"
        @test isnothing(obs["lastdate"])
        @test obs["longitude"] == "249.21128"
        @test obs["name"] == "University of Arizona Mt. Lemmon Survey"
        @test obs["name_latex"] == "University of Arizona Mt. Lemmon Survey"
        @test obs["name_utf8"] == "University of Arizona Mt. Lemmon Survey"
        @test obs["obscode"] == "G96"
        @test obs["observations_type"] == "optical"
        @test obs["old_names"] == ["Mt. Lemmon Survey"]
        @test obs["rhocosphi"] == "0.845107"
        @test obs["rhosinphi"] == "0.533611"
        @test obs["short_name"] == "University of Arizona Mt. Lemmon Survey"
        # @test obs["updated_at"] == "Tue, 26 May 2026 20:34:56 GMT"
        @test obs["uses_two_line_observations"] == false
        @test obs["web_link"] == "https://catalina.lpl.arizona.edu/"

    end

    @testset "MagnitudeBandMPC" begin

        using NEOs: MAGNITUDE_BANDS_MPC, MagnitudeBandMPC, isallowed, isunknown, unknownband,
              parse_magnitude_bands_mpc, read_magnitude_bands_mpc

        # Check global variable MAGNITUDE_BANDS_MPC[]
        @test allunique(MAGNITUDE_BANDS_MPC[])
        @test issorted(MAGNITUDE_BANDS_MPC[])
        @test isa(MAGNITUDE_BANDS_MPC[], Vector{MagnitudeBandMPC{Float64}})
        @test count(!isallowed, MAGNITUDE_BANDS_MPC[]) == 2
        @test count(isunknown, MAGNITUDE_BANDS_MPC[]) == 1

        # Parse MagnitudeBandMPC
        ultraviolet_s = """
        {
            "request": {
                "band": "all"
            },
            "response": [
                {
                    "allowed" : true,
                    "band" : "u",
                    "notes" : "Ultraviolet",
                    "v_conversion" : -2.5
                }
            ]
        }
        """
        ultraviolet_p = parse_magnitude_bands_mpc(ultraviolet_s)
        @test isa(ultraviolet_p, Vector{MagnitudeBandMPC{Float64}})
        @test isone(length(ultraviolet_p))
        ultraviolet = first(ultraviolet_p)
        @test ultraviolet.allowed
        @test ultraviolet.band == "u"
        @test ultraviolet.notes == "Ultraviolet"
        @test ultraviolet.v_conversion == -2.5
        @test isa(string(ultraviolet), String)

        # Unknown magnitude band
        unkband = unknownband()
        @test isunknown(unkband)
        @test !isunknown(ultraviolet)

        # MagnitudeBandMPC equality
        @test unkband == unkband
        @test ultraviolet == ultraviolet
        @test ultraviolet != unkband

        # Read magnitude bands file
        MAGNITUDE_BANDS_PATH = joinpath(SCRATCH_PATH[], "magnitudebandsmpc.json")
        @test isfile(MAGNITUDE_BANDS_PATH)
        bands = read_magnitude_bands_mpc(MAGNITUDE_BANDS_PATH)
        @test MAGNITUDE_BANDS_MPC[] == bands

        # Search magnitude band
        band = search_magnitude_band("u")
        @test band == ultraviolet

        # Fetch obervatory information
        dict = fetch_magnitude_band_information("u")
        @test haskey(dict, "request") && haskey(dict, "response")
        @test haskey(dict["request"], "band") && dict["request"]["band"] == "u"
        @test length(dict["response"]) == 1
        subdict = dict["response"][1]
        @test subdict["allowed"]
        @test subdict["band"] == "u"
        @test subdict["notes"] == "Ultraviolet"
        @test subdict["v_conversion"] == -2.5

    end

    # Load optical astrometry
    mpc80_file = joinpath(TEST_DATA, "433.txt")
    optical1 = read_optical_mpc80(mpc80_file)
    filter!(x -> Date(2000) < date(x) < Date(2025) && observatorycode(x) != "K73", optical1)
    # Load radar astrometry
    json_file = joinpath(TEST_DATA, "433.json")
    radar1 = read_radar_jpl(json_file)

    @testset "Apparition" begin

        using NEOs: OpticalMPC80, RadarJPL, radartype, opticaltype, scalartype,
              radarindices, opticalindices

        apps = apparitions(optical1, radar1, Day(238))

        @test all(Base.Fix2(isa, String), sprint.(show, apps))
        @test all(Base.Fix2(isa, String), sprint.(Ref(show), Ref(MIME("text/plain")), apps))

        @test all(==(RadarJPL{Float64}), radartype.(apps))
        @test all(==(OpticalMPC80{Float64}), opticaltype.(apps))
        @test all(==(Float64), scalartype.(apps))

        @test length(apps) == 13
        @test nradar(apps) == length(radar1)
        @test noptical(apps) == length(optical1)
        @test nobs(apps) == length(radar1) + length(optical1)

        @test radar(apps) == radar1
        @test optical(apps) == optical1

        @test numberofdays(apps) < numberofdays(optical1, radar1)

        @test radarindices(apps) == collect(eachindex(radar1))
        @test opticalindices(apps) == collect(eachindex(optical1))

    end

end
