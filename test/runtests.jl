using Test
using ClimaViz
import ClimaAnalysis

@testset "ClimaViz.jl" begin
    include("test_utils.jl")
    include("test_benchmark.jl")
    include("test_cache.jl")
    include("test_coupler.jl")
    include("test_transect.jl")
    include("test_paramviz.jl")
end
