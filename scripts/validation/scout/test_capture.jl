module TestScout
using Test
include("archive.jl")

@testset "Scout observation revisions" begin
    lines = readlines(joinpath(@__DIR__, "../../../test/data/2024BX1.txt"); keep=true)
    id = "K24B01X"
    signature = (; version="1.3")
    obs = join(lines[1:4])
    object = (; objectName=id, lastRun="2024-01-20 22:12", nObs=4, arc="0.34")
    raw = JSON.json((; signature, object..., fileMPC=obs))
    rev = revision(raw, id)
    @test fingerprint(join(reverse(lines[1:4]))) == rev.hash
    @test fingerprint(replace(obs, "18.0"=>"18.1")) != rev.hash
    @test_throws ErrorException revision(JSON.json((; signature, object..., fileMPC=join(lines[1:5]))), id)
    fields = split("idx qr ec inc epoch tp om w")
    orbits = (; fields, data=[collect(1:8)], count=1)
    eph = [Dict("time"=>rev.start+Hour(i), "data"=>[collect(1:8)],
                "median"=>Dict("ra"=>2, "dec"=>3), "sigma-pos"=>"1") for i in 1:24]
    product = Dict("signature"=>signature, "object"=>object, "orbits"=>orbits,
                   "orbit-count"=>1, "data-fields"=>split("idx ra dec rate pa neo re rs"), "eph"=>eph)
    response = JSON.json(product)
    @test_throws ErrorException checkproduct(replace(response, "22:12"=>"22:13"), rev)
    @test_throws ErrorException checkproduct(replace(response, "0.34"=>"0.35"), rev)
    @test_throws ErrorException revision(JSON.json((; error="expired")), id)
    @test_throws ErrorException revision(replace(raw, "1.3\""=>"2.0\""), id)
    @test_throws ErrorException checkproduct(JSON.json(merge(product, Dict("eph"=>eph[2:end]))), rev)
    wrong = JSON.parse(response)
    wrong.eph[1].data[1][1] = 2
    @test_throws ErrorException checkproduct(JSON.json(wrong), rev)
    @test_throws ErrorException sampleids(["idx"], [[1], ["1"]], ("idx",), 2)
    @test_throws ErrorException sampleids(["idx"], [[1.5]], ("idx",), 1)
    @test sampleids(["idx"], [["1"], [2.0]], ("idx",), 2) == Set([1, 2])

    mktempdir() do dir
        summary = JSON.json((; signature, count=1, data=[object]))
        detail = JSON.json((; signature, object..., fileMPC=obs, orbits))
        queries = [summary, detail, summary]
        getnext(q) = popfirst!(queries)
        path = only(pollscout(dir; fetch=getnext))
        @test read(`gzip -dc $(joinpath(path,"scout.json.gz"))`, String) == detail
        @test JSON.parsefile(joinpath(path,"manifest.json")).hash == rev.hash
        @test only(pollscout(dir; fetch=getnext)) == path
        @test isempty(queries)
        next = merge(object, (; lastRun="2024-01-20 22:13"))
        @test_throws ErrorException scoutproduct(dir,next;fetch=q->detail)
        @test_throws ErrorException scoutproduct(dir,next;fetch=q->JSON.json(
            (; signature, next..., fileMPC=obs, orbits=merge(orbits,(; count=2)))))
        bad = scoutproduct(dir,merge(next,(; arc="4.5"));
            fetch=q->JSON.json((; signature, next..., arc="4.5", fileMPC=obs, orbits)))
        @test !JSON.parsefile(joinpath(bad,"manifest.json")).matched
        short = merge(next,(; nObs=3))
        bad = scoutproduct(dir,short;fetch=q->JSON.json((; signature, short..., fileMPC=obs, orbits)))
        @test !JSON.parsefile(joinpath(bad,"manifest.json")).matched
        @test length(readdir(joinpath(dir,"matched",id))) == 1
        xml = """<ades version="2022"><optical><provID>2024 BX1</provID>
        <trkID>000000000001</trkID><mode>CCD</mode><stn>K88</stn>
        <obsTime>2024-01-20T21:48:27.360Z</obsTime><ra>116.619417</ra>
        <dec>45.391194</dec><astCat>Gaia2</astCat></optical></ades>"""
        mpc(_, ; format, kwargs...) = JSON.json([Dict(format=>format=="XML" ? xml : lines[1])])
        legacy = legacyproduct(dir,id,"cartesian","000000000001";fetch=mpc)
        @test JSON.parsefile(joinpath(legacy,"manifest.json")).matched
        stale = legacyproduct(dir,id,"cartesian","000000000002";fetch=mpc)
        @test !JSON.parsefile(joinpath(stale,"manifest.json")).matched
        duplicate = replace(xml, "</ades>" => split(xml, '>'; limit=2)[2])
        for (a, b) in ((duplicate, lines[1]), (xml, repeat(lines[1], 2)))
            repeated(_, ; format, kwargs...) = JSON.json([Dict(format=>format=="XML" ? a : b)])
            path = legacyproduct(dir,id,"cartesian","000000000001";fetch=repeated)
            @test !JSON.parsefile(joinpath(path,"manifest.json")).matched
        end
    end

    mktempdir() do dir
        fetch(q) = haskey(q,"file") ? raw : response
        for n in (5, 6)
            @test_throws ErrorException capture(dir,id,"F51"; expected=join(lines[1:n]),fetch)
        end
        @test_throws ErrorException capture(dir,id,"F51"; expected=replace(obs,"18.0"=>"18.1"),fetch)
        @test isempty(readdir(dir))
        replies = [raw, response, response, response, replace(raw,"18.0"=>"18.1")]
        @test_throws ErrorException capture(dir,id,"F51"; fetch=q->popfirst!(replies))
        @test startswith(only(readdir(joinpath(dir,id))), "pending-")
        path = capture(dir,id,"F51"; expected=obs,fetch)
        snapshot = replay(path)
        @test snapshot.rev == rev
        @test length(snapshot.optical) == 4
        @test Set(keys(snapshot.products)) == Set(["500","K88","F51"])
        @test capture(dir,id,"F51";fetch) == path
        write(joinpath(path,"500.json"), "corrupt")
        @test_throws ErrorException replay(path)
    end
end
end
