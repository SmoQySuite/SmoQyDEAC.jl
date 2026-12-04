@testset "Weighted SVD fitness" begin
    rng = Xoshiro(47)
    weights = rand(rng, 7)
    genomes = rand(rng, 4, 3)
    for T in (Float64, ComplexF64)
        K = randn(rng, T, 7, 4)
        observations = randn(rng, T, 7)
        exact = vec(sum(weights .* abs2.(K * genomes .- observations); dims=1))
        B, y = SmoQyDEAC.whiten_fitness(K, observations, weights)
        for enabled in (false, true)
            model = SmoQyDEAC.compress_fitness(B, y; enabled, rtol=0.0)
            scores = zeros(3)
            SmoQyDEAC.score_population!(scores, zeros(model.rank, 3), model, genomes)
            @test scores ≈ exact
            @test !model.truncated
        end
        for discarded_correction in (false, true)
            model = SmoQyDEAC.compress_fitness(B, y; max_rank=2, discarded_correction)
            scores = zeros(3)
            SmoQyDEAC.score_population!(scores, zeros(2, 3), model, genomes)
            bounds = [SmoQyDEAC.fitness_error_bound(model, x) for x in eachcol(genomes)]
            @test all(abs.(scores - exact) .<= bounds .+ 1e-12)
            if !discarded_correction
                @test all(scores .<= exact .+ 1e-12)
            end
        end
    end
end

@testset "SVD checkpoint diagnostics" begin
    mktempdir() do dir
        checkpoint = joinpath(dir, "checkpoint.jld2")
        grid = [0.0, 1.0]
        ωs = [1.0, 2.0]
        kind = "frequency_bosonic_symmetric"
        observations = [0.5, 0.25]
        errors = ones(2)
        params = SmoQyDEAC.DEACParameters(1.0, grid, ωs, kind, nothing, checkpoint,
            2, 1, 8, 8675309, 0.9, 0.1, 0.9, 0.1, 0.9, 1)
        svd = SmoQyDEAC.svd_options(true, 1e-8, 1, :adaptive, true, true)
        fit_config = (; svd, bootstrap=false, eigenvalue_ratio_min=nothing,
            requested_fitness=[1e6], find_fitness_floor=false, mutation_type=string(Nothing))
        fit_diagnostics = (; successes=[1], ranks=[2 0], fallbacks=[0, 0], expansions=[1, 0])
        SmoQyDEAC.save_checkpoint(ones(2, 2, 1), zeros(UInt64, 2, 1), 1, params,
            (observations, errors), ones(1, 2, 1), [1e6], [0, 8675310]; fit_config, fit_diagnostics)
        function resume(policy)
            return DEAC_Std(observations, errors, 1.0, grid, ωs, kind, 2, 1, nothing, checkpoint;
                fitness=1e6, number_of_generations=1, svd_max_rank=1, svd_fallback=policy,
                autoresume_from_checkpoint=true)
        end
        @test_throws ArgumentError resume(:never)
        @test isfile(checkpoint)
        result = resume(:adaptive)
        @test result["success_fraction"] == [1.0]
        @test result["final_fitness_ranks"] == [2 1]
        @test result["svd_rank_expansions"] == 1
        @test !isfile(checkpoint)
    end
end

@testset "SVD policies through DEAC_Std" begin
    grid = [0.0, 1.0]
    ωs = [1.0, 2.0]
    kind = "frequency_bosonic_symmetric"
    params = SmoQyDEAC.DEACParameters(1.0, grid, ωs, kind, nothing, nothing,
        2, 1, 8, 1, 0.9, 0.1, 0.9, 0.1, 0.9, 1)
    kernel = SmoQyDEAC.generate_K(params)
    # The rank-one model ignores the large data component in the second mode.
    observations = 100 .* svd(kernel).U[:,2]
    errors = ones(2)
    function run(; kwargs...)
        return DEAC_Std(observations, errors, 1.0, grid, ωs, kind, 2, 1, nothing, nothing;
            fitness=100.0, number_of_generations=1, svd_rtol=0.0, svd_max_rank=1,
            svd_discarded_correction=false, kwargs...)
    end
    for policy in (:never, :adaptive, :full)
        result = run(; svd_fallback=policy)
        @test result["fitness_rank"] == 1
        @test result["full_fitness_rows"] == 2
        @test result["success_fraction"] == [0.0]
        @test result["avg_generations_by_target"] == [1.0]
        @test result["svd_rank_expansions"] == (policy === :adaptive ? 2 : 0)
        @test result["full_fallback_runs"] == (policy === :full ? 2 : 0)
        @test all(==(policy === :never ? 1 : 2), result["final_fitness_ranks"])
    end
    err = try
        run(; svd_fallback=:error)
        nothing
    catch exception
        exception
    end
    @test occursin("SVD target failed full-fitness verification", sprint(showerror, err))
    @test_throws ArgumentError run(; svd_fallback=:unknown)
    result = run(; svd_acceleration=false)
    @test !result["svd_enabled"]
    @test isempty(result["singular_values"])
    @test result["fitness_rank"] == result["full_fitness_rows"]
end
