## Description #############################################################################
#
# Tests related to performance and memory allocations.
#
############################################################################################

@testset "Aqua.jl" begin
    Aqua.test_all(
        SatelliteToolboxGravityModels;
        ambiguities = (recursive = false),
        deps_compat = (check_extras = false),
    )
end

if VERSION.major == 1 && VERSION.minor == 12
    @warn "JET.jl test skipped on Julia 1.12 due to MethodTableView incompatibility"
else
    @testset "JET Testing" begin
        rep = JET.test_package(
            SatelliteToolboxGravityModels;
            toplevel_logger = nothing,
            target_modules  = (@__MODULE__,),
        )
    end
end

# The recursion coefficients are cached by SolidHarmonicExpansions.jl at the first call that
# requires a higher degree. Hence, the allocations must be measured at run time.
#
# `f` must not have arguments because Julia 1.10 boxes the splatted ones.
_allocations(f::F) where {F} = @allocated f()

@testset "Allocations" begin
    model = GravityModels.load(IcgemFile, fetch_icgem_file(:EGM96))
    r_itrf = [7000.0e3, 1000.0e3, 2000.0e3]

    for f in (
            GravityModels.gravitational_acceleration,
            GravityModels.gravitational_field_derivative,
            GravityModels.gravitational_potential,
            GravityModels.gravity_acceleration,
        ),
        max_degree in (-1, 10)

        g = () -> f(model, r_itrf, 0.0; max_degree)
        _allocations(g)
        @test _allocations(g) == 0
    end
end
