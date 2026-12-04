using SmoQyDEAC
using Test
using Random
using Statistics
using LinearAlgebra


@testset "SmoQyDEAC.jl" begin
    # Test gemmSIMD!()
    A = rand(Float64,(101,20))
    B = rand(Float64,(20,45))
    C = Array{Float64}(undef,(size(A,1),size(B,2)))
    SmoQyDEAC.gemmSIMD!(C,A,B)
    @test all(A*B .≈  C)

    # Uniform grids preserve the original rectangle-rule weights, while
    # nonuniform grids use their local energy-bin widths.
    @test SmoQyDEAC.omega_weights([0.0, 0.5, 1.0]) == [0.5, 0.5, 0.5]
    @test SmoQyDEAC.omega_weights([0.0, 0.25, 1.0]) == [0.25, 0.5, 0.75]
    @test_throws ArgumentError SmoQyDEAC.omega_weights([0.0, 1.0, 0.5])

    params = SmoQyDEAC.DEACParameters(
        1.0, [0.0, 1.0], [0.0, 0.25, 1.0], "time_bosonic",
        "", "", 2, 1, 8, 1, 0.9, 0.1, 0.9, 0.1, 0.9, 1,
    )
    K = SmoQyDEAC.generate_K(params)
    @test K[1, :] ≈ [0.25, 0.5, 0.75]

    covariance = [0.04 0.0; 0.0 0.01]
    cov_params = SmoQyDEAC.DEACParameters(
        1.0, [0.0, 1.0], [-1.0, 0.0, 1.0], "time_bosonic",
        "", "", 2, 1, 8, 1, 0.9, 0.1, 0.9, 0.1, 0.9, 1,
    )
    cov_K = SmoQyDEAC.generate_K(cov_params)
    W, Kp, corr_p, eigenvalues = SmoQyDEAC.calculate_fit_matrices(
        ([0.5, 0.25], covariance), cov_K, false, false, cov_params, 1e-8,
    )
    @test sort(W) ≈ [0.5 / (2 * 0.04), 0.5 / (2 * 0.01)]
    @test size(Kp) == size(cov_K)
    @test length(corr_p) == 2
    @test eigenvalues ≈ [0.01, 0.04]

    symmetric_params = SmoQyDEAC.DEACParameters(
        1.0, [0.0, 0.25], [0.0, 1.0], "time_bosonic_symmetric",
        "", "", 2, 1, 8, 1, 0.9, 0.1, 0.9, 0.1, 0.9, 1,
    )
    symmetric_K = SmoQyDEAC.generate_K(symmetric_params)
    samples = [1.0 0.0; -1.0 0.0; 0.0 2.0; 0.0 -2.0]
    for input in (([0.5, 0.25], covariance), (samples, nothing))
        W, Kp, _, _ = SmoQyDEAC.calculate_fit_matrices(
            input, symmetric_K, false, false, symmetric_params, 1e-8,
        )
        @test length(W) == 2
        @test size(Kp) == size(symmetric_K)
    end
    W, _, _, _ = SmoQyDEAC.calculate_fit_matrices(
        ([0.5, 0.25], [1.0 1.0; 1.0 1.0]), symmetric_K, false, false,
        symmetric_params, 1e-8,
    )
    @test length(W) == 1

    for (observations, errors) in (([0.5], [0.1, 0.1]), ([0.5, 0.25], [0.1]))
        @test_throws DimensionMismatch SmoQyDEAC.DEAC_Std(
            observations, errors, 1.0, [0.0, 1.0], [-1.0, 0.0, 1.0],
            "time_bosonic", 2, 1, "", ""; number_of_generations=1,
        )
    end

    @test_throws DimensionMismatch SmoQyDEAC.DEAC_Cov(
        [0.5, 0.25], ones(3, 3), 1.0, [0.0, 1.0], [-1.0, 0.0, 1.0],
        "time_bosonic", 2, 1, "", ""; number_of_generations=1,
    )

    Greens = [0.5,0.4,0.3,0.2,0.1,0.05,0.1,0.2,0.3,0.4,0.5]
    Greens_std = zeros(Float64,11) .+ 0.02

    @test typeof( SmoQyDEAC.DEAC_Std(Greens,Greens_std,1.0,collect(LinRange(0.0,1.0,11)),collect(LinRange(-10.0,10.0,401)),"time_fermionic",2,10,"x.jld2","DEAC_checkpoint.jld2")) == Dict{String,Any}
    rm("x.jld2")


end

@testset "Fit regressions and optional checkpointing" begin
    mktempdir() do dir
        grid = [1.0, 3.0]
        ωs = [0.0, 1.0, 2.0]
        observed = Float32[0.5, 0.25]
        errors = ones(Float32, 2)
        output = joinpath(dir, "result.jld2")
        targets = [1e10, 1e9]
        loose_fit = DEAC_Std(
            observed, errors, 1.0, grid, ωs, "frequency_bosonic_symmetric",
            2, 1, output, nothing; fitness=targets, number_of_generations=1,
            autoresume_from_checkpoint=true,
        )
        @test all(isfinite, loose_fit["A"])
        @test loose_fit["avg_generations"] == 0
        @test readdir(dir) == ["result.jld2"]
        moments = loose_fit["bin_zeroth_moment"][1,:,:]
        @test loose_fit["zeroth_moment"] ≈ vec(mean(moments, dims=1))
        @test loose_fit["zeroth_moment_σ"] ≈ vec(std(moments, dims=1)) ./ sqrt(2)

        covariance_fit = DEAC_Cov(
            observed, [1.0 0.0; 0.0 1.0], 1.0, grid, ωs, "frequency_fermionic",
            2, 1, output, nothing; fitness=1e-12, number_of_generations=1,
            find_fitness_floor=true, keep_bin_data=false, svd_acceleration=false,
        )
        @test only(covariance_fit["fitness"]) > 0
        @test isfinite(only(covariance_fit["zeroth_moment_σ"]))
        @test !haskey(covariance_fit, "bin_data")
        @test !covariance_fit["svd_enabled"]

        # The samples and their mean lie in the same complex covariance mode.
        samples = ComplexF64[0 0; 2 2im; 3 3im; -1 -1im]
        kernel = ComplexF64[1 0; 1im 0]
        _, projected_kernel, projected_avg, _ = SmoQyDEAC.calculate_fit_matrices(
            (samples, nothing), kernel, false, false, nothing, 1e-8,
        )
        @test abs2(only(projected_avg)) ≈ 2.0
        @test projected_kernel[:,1] ≈ projected_avg
        binned_fit = DEAC_Binned(
            repeat(samples, 3, 1), 1.0, grid, ωs, "frequency_fermionic", 2, 1,
            output, nothing; fitness=1e10, number_of_generations=1, svd_max_rank=1,
        )
        @test all(isfinite, binned_fit["A"])
        @test binned_fit["fitness_rank"] == binned_fit["svd_max_rank"] == 1
        @test_throws ArgumentError DEAC_Binned(
            ones(10, 2), 1.0, grid, ωs, "frequency_fermionic", 2, 1,
            output, nothing; number_of_generations=1,
        )

        saved_output = read(output)
        @test_throws ArgumentError DEAC_Std(
            observed, errors, 1.0, grid, ωs, "frequency_bosonic_symmetric",
            2, 1, output, joinpath(dir, ".", "result.jld2"); number_of_generations=1,
        )
        @test read(output) == saved_output
        @test readdir(dir) == ["result.jld2"]

        checkpoint = joinpath(dir, "checkpoint.jld2")
        params = SmoQyDEAC.DEACParameters(
            1.0, grid, ωs, "frequency_bosonic_symmetric", output, checkpoint,
            2, 1, 8, 8675309, 0.9, 0.1, 0.9, 0.1, 0.9, 1,
        )
        bins = zeros(3, 2, 1)
        bins[:,1,1] .= 42
        SmoQyDEAC.save_checkpoint(
            bins, zeros(UInt64, 2, 1), 1, params, (observed, errors),
            zeros(1, 2, 1), [1e10], [0, 8675310],
        )
        resumed = DEAC_Std(
            observed, errors, 1.0, grid, ωs, "frequency_bosonic_symmetric",
            2, 1, output, checkpoint; fitness=1e10, number_of_generations=1,
            autoresume_from_checkpoint=true, svd_acceleration=false,
        )
        @test resumed["bin_data"][:,1,1] == fill(42.0, 3)
        @test isfile(output)
        @test !isfile(checkpoint)
    end
end

include("svd_tests.jl")
include("moment_tests.jl")
