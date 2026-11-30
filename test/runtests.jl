#=~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
#   Project      : MAGEMinApp
#   License      : GNU GENERAL PUBLIC LICENSE Version 3, 29 June 2007
#   Developers   : Nicolas Riel, Boris Kaus
#   Contributors : Nerone, S., Dominguez, H., Moyen, J-F.
#   Organization : Institute of Geosciences, Johannes-Gutenberg University, Mainz
#   Contact      : nriel[at]uni-mainz.de
#
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ =#
# this tests the julia interface to MAGEMin
using Test

# MAGEMin_C loads a locally compiled version of the library if it detects
# a file with the appropriate name in the current working directory.
# To make use of this also for tests, we change the working directory to
# the parent directory of the package iff necessary.
cur_dir = pwd()

if endswith(cur_dir, "test")
    cd("../")           # change to main directory if we are in /test
end


@testset "state io" begin
    include(joinpath(@__DIR__, "test_state_io.jl"))
end

@testset "serial" begin
    include(joinpath(@__DIR__, "tests.jl"))
end

@testset "PTX mass balance" begin
    include(joinpath(@__DIR__, "test_ptx_mass_balance.jl"))
end

@testset "section fill" begin
    include(joinpath(@__DIR__, "test_section_fill.jl"))
end

@testset "mini pie charts" begin
    include(joinpath(@__DIR__, "test_minipie.jl"))
end

@testset "axis ticks" begin
    include(joinpath(@__DIR__, "test_axis_ticks.jl"))
end

@testset "GeoModel export" begin
    include(joinpath(@__DIR__, "test_geomodel_export.jl"))
end

@testset "isotopes" begin
    include(joinpath(@__DIR__, "test_isotopes.jl"))
end

using MAGEMinApp

if MAGEMinApp.ENABLE_MAGERES
    @testset "MAGERes eruption ages" begin
        include(joinpath(@__DIR__, "test_eruption_age.jl"))
    end

    @testset "MAGERes injection temperature" begin
        include(joinpath(@__DIR__, "test_injection_signal.jl"))
    end

    @testset "MAGERes composition variability" begin
        include(joinpath(@__DIR__, "test_composition_variability.jl"))
    end

    @testset "MAGERes zircon nucleation" begin
        include(joinpath(@__DIR__, "test_zircon_nucleation.jl"))
    end

    @testset "MAGERes zircon assimilation" begin
        include(joinpath(@__DIR__, "test_zircon_assimilation.jl"))
    end
else
    @info "MAGERes tests skipped: MAGEMinApp.ENABLE_MAGERES = false"
end

@testset "threaded" begin
    # Do a dummy `@test true`:
    # If the process errors out the testset would error out as well
    @test true

    # Only run additional tests if we are running with a single thread right now
    if Threads.nthreads(:default) == 1
        # We explicitly disable code coverage tracking with multiple threads since
        # this is expensive, see https://github.com/JuliaLang/julia/issues/36142
        run(`$(Base.julia_cmd()) --threads=2 --check-bounds=yes --code-coverage=none $(abspath(joinpath(@__DIR__, "tests.jl")))`)
    end
end


# Change back to the working directory we used when starting to run the tests
cd(cur_dir)
