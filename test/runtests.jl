using Test

@testset "PowerFlowFeasibility.jl" begin
    include("test_model.jl")
    include("test_starting_points.jl")
end
