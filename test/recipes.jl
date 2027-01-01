# This file is part of the NEOs.jl package; MIT licensed

using NEOs
using Dates
using PlanetaryEphemeris
using TaylorIntegration
using Plots
using Test

const NEOs_DATA = joinpath(pkgdir(NEOs), "data")
const TEST_DATA = joinpath(pkgdir(NEOs), "test", "data")

# Load optical astrometry
obs99942 = read_optical_mpc80(joinpath(NEOs_DATA, "99942_2004_2020.dat"))
filter!(x -> Date(2005, 1, 27) < date(x) < Date(2005, 1, 31), obs99942)
obs895907 = read_optical_mpc80(joinpath(TEST_DATA, "895907.txt"))
filter!(x -> Date(2016, 1, 9) < date(x) < Date(2016, 1, 20), obs895907)
# Reduce optical tracklets
trks99942 = reduce_tracklets(obs99942)
trks895907 = reduce_tracklets(obs895907)
# Parameters
params = Parameters(
    coeffstol = Inf, bwdoffset = 0.007, fwdoffset = 0.007,
    gaussorder = 2, safegauss = false,
    mmovorder = 2, mmoviter = 500, mmovQtol = 1e-5, jtlsorder = 2,
    jtlsmask = false, jtlsiter = 20, lsiter = 10, significance = 0.99,
    outrej = true, χ2_rec = 7.0, χ2_rej = 8.0,
    fudge = 100.0, max_per = 34.0,
)
# Preliminary orbit
loadjpleph()
od = ODProblem(newtonian!, obs99942)
jd0 = datetime2julian(DateTime(2005, 1, 29))
q00 = kmsec2auday(apophisposvel199(julian2etsecs(jd0)))
orbit = LeastSquaresOrbit(od, q00, jd0, params)

@testset "RecipesBase.jl extension" begin

    @testset "Earth encounters" begin
        t = DateTime(2008, 10, 7)
        entries = [NEOs.AtmosphericEntry(10. + i/10, isodd(i) ? 179.9 : -179.9,
                                        12. + i/10, 100., 30.) for i in 1:8]
        plane = NEOs.BPlane(1., -2., 2., 0., 1.)
        events = Union{Missing,NEOs.EarthEncounter{Float64}}[
            NEOs.EarthEncounter(t + Second(i), 6477., 8., e, plane) for (i,e) in pairs(entries)]
        push!(events, NEOs.EarthEncounter(t, 9100., 8., nothing, plane), missing)
        a = ImpactAssessment(collect(1:10), fill(0.1, 10), events, 100., 0.8, 0.1, 0., (;))
        fig = plot(a; observed = [(-179.8, 10.4)])
        @test length(fig[1][1][:x]) == 8
        @test maximum(fig[1][1][:x]) - minimum(fig[1][1][:x]) ≈ 0.2
        @test last(fig.series_list)[:markershape] == :star5
        @test [only(z[:levels]) for z in fig.series_list if z[:seriestype] == :contour] ==
              [0.68, 0.95]
        reduced = plot(a; colorby = :speed, maxpoints = 3, probabilities = ())
        @test length(reduced[1][1][:x]) == 3
        for projection in (:entrytime, :velocity, :distance)
            hist = plot(a; projection)
            @test sum(last(hist.series_list)[:y]) ≈ (projection == :distance ? 0.9 : 0.8)
        end
        planeplot = plot(a; projection = :targetplane)
        @test planeplot[1][2][:x] == fill(0.5, 9)
        @test_throws ArgumentError plot(a; colorby = :bad)
        @test_throws ArgumentError plot(a; probabilities = (1.,))
        @test_throws ArgumentError plot(a; projection = :bad)
        empty = ImpactAssessment([9], [1.], events[9:9], 100., 0., 0., 0., (;))
        @test_throws ArgumentError plot(empty)
    end

    @testset "Short arcs" begin
        samples = [ShortArcOrbit(i, q00[1:6] .+ i*1e-6, 0., 0.) for i in 1:9]
        info = (; status = :success, measure = :importance)
        sol = ShortArcSolution(newtonian!, jd0, samples, info; weights = [1:8; 0.])
        for projection in (:qe, :qi, :qH, :ae, :ai, :rangerate)
            fig = plot(sol; projection, V = 20., probabilities = (0.68, 0.95),
                       solutions = [samples[2]])
            @test length(fig[1][1][:x]) == 8
            @test fig[1][1][:x][2] == last(fig.series_list)[:x][1]
            @test [only(z[:levels]) for z in fig.series_list if z[:seriestype] == :contour] ==
                  [0.68, 0.95]
        end
        @test_throws ArgumentError plot(sol; projection = :qH)
        @test_throws ArgumentError plot(sol; projection = :bad)
        unweighted = ShortArcSolution(newtonian!, jd0, samples,
                                      (; status = :success, measure = :confidence_set))
        @test plot(unweighted) isa Plots.Plot
        @test_throws ArgumentError plot(unweighted; probabilities = (0.95,))
        # The heavier of two isolated points has the highest density, even
        # when the other point appears more often in the input.
        ext = Base.get_extension(NEOs, :NEOsRecipesBaseExt)
        _, _, ranks = ext.massgrid([0., 0., 1.], [0., 0., 1.], [0.05, 0.05, 0.9], 16)
        @test ranks[20,20] == 0
        @test ranks[5,5] > 0.68
        # An isolated tail should not set the resolution unless the requested
        # contour is close enough to unit probability to need it.
        x = [0., 1., 1e6]
        w = [0.5, 0.4999, 0.0001]
        @test maximum(first(ext.massgrid(x, x, w, 16))) < 2
        @test maximum(first(ext.massgrid(x, x, w, 16, (0.9999,)))) > 1e6
        @test maximum(first(ext.massgrid(x, x, [0.5, 0.49, 0.01], 16))) > 1e6
        choice = NEOs.NominalSelection(:success, samples[1], :member, MinimumChiSquare(),
            nothing, jd0, [(orbit = samples[1],), (orbit = samples[2],)])
        selected = ShortArcSolution(newtonian!, jd0, samples, info;
                                    weights = ones(9), nominal = choice)
        marks = plot(selected; boundaries = false).series_list
        @test length(marks) == 3
        @test marks[2][:markershape] == :diamond
        @test marks[3][:markershape] == :star5
        hidden = plot(selected; boundaries = false, shownominal = false).series_list
        @test length(hidden) == 2
        @test hidden[2][:x] == marks[2][:x]

        data = reshape([(ra = mod(i/3600, 360), dec = 10.) for i in -4:3], :, 1)
        sky = (; data, observer = observatory(first(obs99942)),
               times = [date(first(obs99942))], masses = fill(1/8, 8))
        c = skycontours(sky; draws = 512)
        rows = [(1, 359.999, 60., 360., 0., 16., 2016.),
                (2, 0., 60., nothing, nothing, 19., 2016.),
                (3, 1., 60., 0., 0., 18., 2016.)]
        field = NEOs.gaiafield(rows, NEOs.skyunit(0., 60.), 0.01, 2026.)
        @test length(field) == 2
        @test field[1].ra ≈ 0.001 atol = 1e-9
        @test field[1].has_motion && !field[2].has_motion
        @test field[2].ra == 0.
        @test_throws ArgumentError gaiastars(sky; radius = 3.)
        @test_throws ArgumentError gaiastars(0., 91., 1., first(sky.times))
        stars = [(ra = 359.9999, dec = 10., mag = 17.),
                 (ra = 0.003, dec = 10., mag = 19.),
                 (ra = 0.005, dec = 10., mag = 22.),
                 (ra = 359., dec = 10., mag = 13.)]
        fieldplot = plot(c; stars, observed = [(0., 10.)], maglimit = 21, starlabels = true,
                         window = (-0.01, 0.01, 9.99, 10.01), resolution = 31)
        @test fieldplot[1][1][:x] ≈ [-0.0001, 0.003]
        @test first(fieldplot[1][1][:markersize]) > last(fieldplot[1][1][:markersize])
        @test first(fieldplot[1][1][:markercolor]) != last(fieldplot[1][1][:markercolor])
        @test_throws ArgumentError plot(c; sky, stars, projection = :motion)
        @test_throws ArgumentError plot(c; stars, matchradius = -1.)
        fig = plot(c; sky, observed = [(0., 10.)], center = (0., 10.),
                   covariance = [1. 0.; 0. 4.], resolution = 51)
        @test maximum(fig[1][1][:x]) - minimum(fig[1][1][:x]) < 0.01
        @test first(fig[1][1][:x]) ≈ data[1].ra
        zoom = plot(c; sky, window = (-0.01, 0.01, 9.99, 10.01))
        @test maximum(abs, zoom[1][1][:x]) < 0.01
        @test [only(z[:levels]) for z in fig.series_list if z[:seriestype] == :contour] ==
              c.levels
        @test maximum(last(fig.series_list)[:y]) ≈ 10 + 2/3600
        for graph in (fig, plot(sol; probabilities = (0.95, 0.68, 0.997)))
            keys = Dict(z[:label] => z for z in graph.series_list if endswith(z[:label], "%"))
            @test keys["68%"][:linecolor] != keys["95%"][:linecolor]
            if graph !== fig
                @test keys["99.7%"][:linestyle] == :dash
            end
        end
        for graph in (plot(c; contourcolors = :purple, contourstyles = (:solid, :dash),
                           label = "MOV"),
                      plot(sol; probabilities = (0.68, 0.95), contourcolors = :purple,
                           contourstyles = (:solid, :dash), label = "MOV"))
            lines = filter(z -> z[:seriestype] == :contour, graph.series_list)
            @test first(lines)[:linecolor] == last(lines)[:linecolor]
            @test [z[:linestyle] for z in lines] == [:solid, :dash]
            @test [z[:label] for z in graph.series_list if !isempty(z[:label])] ==
                  ["MOV 68%", "MOV 95%"]
        end
        @test_throws ArgumentError plot(c; covariance = ones(2, 2))

        rates = [merge(data[i], (east = (i-4.5)/100, north = 1+i/100)) for i in 1:8]
        predicted = merge(sky, (; data = reshape(rates, :, 1)))
        components = plot(c; sky = predicted, projection = :motion)
        @test components[1][1][:x] == getproperty.(rates, :east)
        @test components[1][1][:y] == getproperty.(rates, :north)
        @testset "Short-arc sky plots" begin
            # Two stations and a repeated epoch. Keep both measurements, but
            # predict only once at a given site and time.
            arc = obs99942[[1, 1, 2, 3, 4]]
            problem = ODProblem(newtonian!, arc; debias = ZeroDebiasing)
            ids = [1, 2, 4, 5]
            fitted = ShortArcSolution(newtonian!, jd0, samples,
                (; info..., mask = ids, method = ProfileRanging()); weights = [1:8; 0.])
            xy = [(rad2deg(ra(o)), rad2deg(dec(o))) for o in arc[ids]]
            catalogue = [(ra = x, dec = y, mag = m) for ((x,y), m) in zip(xy, 17:20)]
            graph = plot(fitted, problem; stars = catalogue, maglimit = 19, maxpoints = 3,
                         probabilities = (0.9,), resolution = 31)
            ss = graph.series_list
            @test only(s for s in ss if s[:label] == "Stars")[:x] ≈ first.(xy[1:3])
            @test last(ss)[:x] ≈ first.(xy)
            @test last(ss)[:y] ≈ last.(xy)
            @test count(s -> s[:seriestype] == :scatter && isempty(s[:label]) &&
                        length(s[:x]) == 3, ss) == 3
            @test [only(s[:levels]) for s in ss if s[:seriestype] == :contour] == fill(0.9, 3)
            @test count(s -> s[:label] == "90%" && s[:primary], ss) == 1
            for (i, s) in zip(ids, ss[end-4:end-1])
                @test length(s[:x]) == 181
                o = arc[i]
                @test (first(s[:x]) - rad2deg(ra(o))) * cos(dec(o)) * 3600 ≈
                      sqrt(NEOs.covariances(problem)[i][1,1]) atol=1e-7
            end

            site = observatory(first(arc))
            time = date(first(arc))
            direct = predictsky(fitted, site, [time], params)
            opts = (; obscode = site.code, time, params, resolution = 31)
            pred = plot(fitted; projection = :sky, opts...)
            @test first(pred.series_list)[:x] ≈ [p.ra for p in direct.data[1:8,1]]
            @test !any(s -> s[:markershape] == :xcross, pred.series_list)
            for projection in (:motion, :ratepa, :vectors)
                graph = plot(fitted, problem; projection, resolution = 31)
                @test count(s -> s[:seriestype] == :scatter, graph.series_list) ==
                      (projection == :vectors ? 4 : 3)
                @test count(s -> s[:label] == "Observed 1σ", graph.series_list) ==
                      (projection == :vectors ? 1 : 0)
            end
            @test_throws ArgumentError plot(fitted; projection = :sky)
            @test_throws ArgumentError plot(fitted; projection = :sky, obscode = "?", time)
            @test_throws ArgumentError plot(fitted, problem; time)
            @test_throws ArgumentError plot(fitted, problem; projection = :motion, stars = true)
            @test_throws ArgumentError plot(fitted, problem; probabilities = (1.,))
            @test_throws ArgumentError plot(unweighted, problem)

            # Both epochs of a northbound track must use the same PA wrap.
            times = [time, time + Minute(5)]
            north = [(east = sind(a), north = cosd(a)) for _ in 1:8, a in (359., 1.)]
            pair = merge(sky, (; times, data = north))
            pa = ext.referencepa(pair, 1)
            for (i, angle) in enumerate((359., 361.))
                epoch = ext.MotionEpoch(pair.observer, times[i], c.levels, pa)
                panel = plot(epoch; sky = pair, projection = :ratepa)
                @test only(panel.series_list)[:y] ≈ fill(angle, 8)
            end
        end

        @testset "Observed position and motion uncertainties" begin
            Γ = radeccovariance(0.5, 1.0, 0.5)
            measured = skycontours(sky; measurement_covariance = Γ, draws = 512)
            pos = plot(measured; observed = [(0., 60.)], resolution = 11,
                       window = (-0.01, 0.01, 59.99, 60.01))
            ellipse = pos.series_list[end-1]
            @test ellipse[:label] == "Observed 1σ"
            @test first(ellipse[:x]) * cosd(first(ellipse[:y])) ≈ 0.5/3600
            @test first(ellipse[:y]) ≈ 60 + 0.5/3600
            @test last(pos.series_list)[:markershape] == :xcross

            # A one-arcsecond circle crosses the pole and wraps in RA.
            circle = radeccovariance(1., 1.)
            for d in (-89.99999, 89.99999)
                x, y = ext.ellipsepoints((0., d), circle, :sky, tuple)
                @test any(isnan, x)
                @test all(Δ -> isnan(Δ) || abs(Δ) <= 180, diff(x))
                @test maximum(abs, filter(isfinite, y)) ≈ 180 - abs(d) - 1/3600 atol = 1E-10
            end

            # Position uncertainties alone cannot determine a tracklet's motion error.
            obs = [(0., 1.)]
            plain = plot(measured; sky = predicted, observed = obs, projection = :motion)
            @test length(plain.series_list) == length(components.series_list) + 1
            motion = plot(measured; sky = predicted, projection = :motion, observed = obs,
                          observed_covariance = Γ / 100)
            @test first(motion.series_list[end-1][:x]) ≈ 0.05
            @test first(motion.series_list[end-1][:y]) ≈ 1.05
            polar = plot(c; sky = predicted, projection = :ratepa, observed = obs,
                         observed_covariance = [Γ / 100])
            curve = polar.series_list[end-1]
            @test first(curve[:x]) ≈ hypot(0.05, 1.05)
            @test first(curve[:y]) ≈ 360 + atand(0.05, 1.05)
            @test maximum(abs, diff(curve[:y])) < 1
            slow = plot(c; sky = predicted, projection = :ratepa, observed = [(0., 0.1)],
                        observed_covariance = Γ)
            angles = slow.series_list[end-1][:y]
            @test any(isnan, angles)
            @test all(d -> isnan(d) || abs(d) <= 180, diff(angles))
            # A nonzero measured rate may have an ellipse tangent to zero speed.
            tangent = plot(c; sky = predicted, projection = :ratepa, observed = [(1., 0.)],
                           observed_covariance = circle)
            curve = tangent.series_list[end-1]
            @test isnan(curve[:x][91]) && isnan(curve[:y][91])
            @test count(isfinite, curve[:y]) == 180
            @test only(last(tangent.series_list)[:x]) == 1
            @test_throws ArgumentError plot(c; observed = obs, observed_covariance = ones(2,2))
            @test_throws ArgumentError plot(c; observed = obs, observed_covariance = [Γ, Γ])
        end
        thin = plot(c; sky = predicted, projection = :motion, maxpoints = 3)
        @test length(thin[1][1][:x]) == 3
        @test thin[1][2][:z].surf == components[1][2][:z].surf
        constant = merge(sky, (; data = map(p -> merge(p, (east = 0.,)), predicted.data)))
        @test only(plot(c; sky = constant, projection = :motion).series_list)[:seriestype] == :scatter
        unit = merge(sky, (; data = map(p -> merge(p, (east = sign(p.east), north = 0.)), predicted.data)))
        @test only(plot(c; sky = unit, projection = :ratepa).series_list)[:x] == ones(8)
        polar = plot(c; sky = predicted, projection = :ratepa, observed = [(0., 1.)],
                     modes = [(0.01, 1.)], center = (0., 1.))
        @test first(polar[1][1][:x]) ≈ hypot(rates[1].east, rates[1].north)
        @test maximum(polar[1][1][:y]) - minimum(polar[1][1][:y]) < 5
        @test last(polar.series_list)[:x] == [1.]
        @test only(last(polar.series_list)[:y]) ≈ 360
        @test polar.series_list[end-2][:markershape] == :diamond
        @test polar.series_list[end-1][:markershape] == :xcross
        defaults = plot(c; sky = predicted, projection = :vectors, maxarrows = 2,
                        stars, window = (-0.01, 0.01, 9.99, 10.01))
        @test length(defaults[1][1][:x]) == 3
        shaft = last(defaults.series_list)
        @test shaft[:linewidth] == 0.4
        @test shaft[:linealpha] == 1.0
        @test shaft[:linecolor] == plot([1, 2]; linecolor = :black)[1][1][:linecolor]
        dy = filter(isfinite, shaft[:y])
        @test dy[2]-dy[1] ≈ 0.2rates[2].north/3600
        @test dy[2]-(dy[3]+dy[5])/2 ≈ 0.08*(dy[2]-dy[1])
        arrows = plot(c; sky = predicted, projection = :vectors, maxarrows = 2, minutes = 5,
                      headsize = 0.3)
        paths = last(arrows.series_list)
        x, y = filter(isfinite, paths[:x]), filter(isfinite, paths[:y])
        @test length(x) == length(y) == 10
        @test (x[2], y[2]) == (x[4], y[4])
        @test x[2]-x[1] ≈ 5rates[2].east/(3600cosd(10.)) atol=1e-12
        @test y[2]-y[1] ≈ 5rates[2].north/3600
        small = plot(c; sky = predicted, projection = :vectors, maxarrows = 2,
                     minutes = 5, headsize = 0.15)
        ys = filter(isfinite, last(small.series_list)[:y])
        @test ys[1:2] == y[1:2]
        @test ys[2]-ys[3] ≈ (y[2]-y[3])/2
        @test_throws ArgumentError plot(c; sky = predicted, projection = :vectors, headsize = -1)
        @test_throws ArgumentError plot(c; projection = :motion)
        @test_throws ArgumentError plot(c; sky = predicted, projection = :vectors, minutes = 0)
        @test_throws ArgumentError plot(c; sky = predicted, maxpoints = 0)
    end

    @testset "OpticalResidual" begin
        @test plot(
            orbit.ores, xlabel = "αcos(δ)", ylabel = "δ",
            xlim = (-2.5, 2.5), ylim = (-2.5, 2.5),
            xticks = -2.5:0.5:2.5, yticks = -2.5:0.5:2.5,
            aspect_ratio = 1, label = "", framestyle = :box
        ) isa Plots.Plot
    end

    @testset "AdmissibleRegion" begin

        # Common keyword arguments
        N = 1_000
        framestyle = :box
        Hs = vcat(34.5, 32:-2:14)

        @testset "One component" begin
            A = AdmissibleRegion(trks99942[1], params)
            @test_throws AssertionError plot(A, N = 0)
            @test_throws AssertionError plot(A, ρscale = :invalid)
            @test plot(
                A; ρscale = :log, N, Hs, framestyle,
                xlabel = "log₁₀(ρ)", ylabel = "v_ρ",
                xlim = (-4, 0), ylim = (-0.01, 0.04),
                xticks = -4:0, yticks = -0.01:0.01:0.04
            ) isa Plots.Plot
            @test plot(
                A; ρscale = :linear, N, Hs, framestyle,
                xlabel = "ρ", ylabel = "v_ρ",
                xlim = (-0.01, 1.0), ylim = (-0.01, 0.04),
                xticks = 0:0.1:1.0, yticks = -0.01:0.01:0.04
            ) isa Plots.Plot
        end

        @testset "Two components" begin
            A = AdmissibleRegion(trks895907[1], params)
            @test_throws AssertionError plot(A, N = 0)
            @test_throws AssertionError plot(A, ρscale = :invalid)
            @test plot(
                A; ρscale = :log, N, Hs, framestyle,
                xlabel = "log₁₀(ρ)", ylabel = "v_ρ",
                xlim = (-3, 2), ylim = (-0.03, 0.02),
                xticks = -3:2, yticks = -0.03:0.01:0.02
            ) isa Plots.Plot
            @test plot(
                A; ρscale = :linear, N, Hs, framestyle,
                xlabel = "ρ", ylabel = "v_ρ",
                xlim = (-1, 50), ylim = (-0.03, 0.02),
                xticks = 0:10:50, yticks = -0.03:0.01:0.02
            ) isa Plots.Plot
        end

    end

    @testset "TaylorSolution / AbstractOrbit" begin
        N = 1_000
        t0, tf = lasttime(orbit.bwd), lasttime(orbit.fwd)
        projections = (:x, :y, :z, :xy, :xz, :yz, :xyz)
        @test_throws AssertionError plot(orbit, t0, tf, N = 0)
        @test_throws AssertionError plot(orbit, t0, tf, projection = :invalid)
        for projection in projections
            @test plot(orbit, t0, tf; N, projection) isa Plots.Plot
        end
    end
end
