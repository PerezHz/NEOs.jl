# This file is part of the NEOs.jl package; MIT licensed

testfiles = (
    "common.jl",
    "astrometry.jl",
    "optical.jl",
    "ades.jl",
    "radar.jl",
    "propagation.jl",
    "propres.jl",
    "orbitdetermination.jl",
    "bk.jl",
    "shortarc.jl",
    "metropolis.jl",
    "mov.jl",
    "systematicranging.jl",
    "impactmonitoring.jl",
    "assessment.jl",
    "recipes.jl",
    "aqua.jl",
)

for file in testfiles
    include(file)
end
