using Test

using SatelliteToolboxGravityModels

using Dates
using DelimitedFiles
using LinearAlgebra
using SatelliteToolboxTransformations
using Scratch

# We must clear the scratch space before the tests to avoid errors.
clear_scratchspaces!(SatelliteToolboxGravityModels)

@testset "ICGEM" verbose = true begin
    include("./icgem.jl")
end

@testset "GravityModels API" verbose = true begin
    include("./gravity_models.jl")
end

if isempty(VERSION.prerelease)
    using Pkg
    Pkg.add("DifferentiationInterface")
    Pkg.add("ForwardDiff")
    Pkg.add("Zygote")
    Pkg.add("JET")
    Pkg.add("Aqua")

    @testset "Zygote Extension" verbose = true begin
        include("./zygote_ext.jl")
    end

    using JET
    using Aqua

    @testset "Performance Tests" verbose = true begin
        include("./allocations.jl")
    end
else
    @warn "Performance checks not guaranteed to work on julia-nightly, skipping tests"
end
