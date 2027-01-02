# Temporary CI setup until TaylorIntegration 0.20 and a compatible
# PlanetaryEphemeris are registered. Resolve both packages together.
using Pkg

packages = PackageSpec[]
for (repo, branch) in (("TaylorIntegration.jl", "jp/taylorize-ir-default"),
                       ("PlanetaryEphemeris.jl", "jp/ti-0.20"))
    path = joinpath(ENV["RUNNER_TEMP"], repo)
    if !isdir(path)
        url = "https://github.com/PerezHz/$repo.git"
        run(`git clone --depth 1 --branch $branch $url $path`)
    end
    println(repo, " ", readchomp(`git -C $path rev-parse HEAD`))
    push!(packages, PackageSpec(path=path))
end

# The documentation and NEOCP script have their own environments.
if Pkg.project().name != "NEOs"
    push!(packages, PackageSpec(path=pwd()))
end
Pkg.develop(packages)
Pkg.instantiate()
