moment_spec(order, value=1.0, error=0.1) = (; order, value, error)

@testset "Moment kernels and input validation" begin
    for ω in ([-2.0, -1.0, 0.0, 1.0], [-2.0, -0.4, 0.0, 0.8, 2.0])
        w = SmoQyDEAC.omega_weights(ω)
        spectrum = collect(range(0.2, 0.8; length=length(ω)))
        for kind in SmoQyDEAC.allowable_kernels
            params = SmoQyDEAC.DEACParameters(1.4, [0.0, 0.5], ω, kind, nothing, nothing,
                2, 1, 8, 1, 0.9, 0.1, 0.9, 0.1, 0.9, 1)
            output_scale = SmoQyDEAC.spectral_output_scale(params)
            scaled = occursin("bosonic", kind) && kind != "time_bosonic_symmetric_w"
            physical = scaled ? spectrum .* (0.5 .* (1 .- exp.(-1.4 .* ω))) : spectrum
            for orders in ([0], [1], [2], [0, 1, 2, 7])
                specs = [moment_spec(n, 0.3, 0.2) for n in orders]
                moments = SmoQyDEAC.prepare_moments(specs, ω, w, output_scale)
                expected = [sum(w .* ω.^n .* physical) for n in orders]
                @test moments.physical_kernel * physical ≈ expected atol=1e-13 rtol=1e-12
                @test moments.weighted_kernel * spectrum ≈ expected ./ 0.2 atol=1e-13 rtol=1e-12
                @test moments.weighted_targets ≈ fill(1.5, length(orders))
            end
        end
    end
    ω, w = [-2.0, -0.5, 0.5], [1.5, 1.25, 1.0]
    negative = SmoQyDEAC.prepare_moments([moment_spec(-1)], ω, w, nothing)
    @test vec(negative.physical_kernel) ≈ w ./ ω
    @test SmoQyDEAC.prepare_moments(nothing, ω, w, nothing) === nothing
    @test SmoQyDEAC.prepare_moments([], ω, w, nothing) === nothing
    for specs in ([moment_spec(1.2)], [moment_spec(true)], [moment_spec(1, NaN)],
                  [moment_spec(1, Inf)], [moment_spec(1, 1, 0)], [moment_spec(1, 1, -1)],
                  [moment_spec(1, 1, Inf)], [moment_spec(1, 1, nextfloat(0.0))],
                  [(order=1, value=0.0)], [moment_spec(10000)], 4)
        @test_throws ArgumentError SmoQyDEAC.prepare_moments(specs, ω, w, nothing)
    end
    @test_throws ArgumentError SmoQyDEAC.prepare_moments([moment_spec(-1)], [0.0, 1.0], [1.0, 1.0], nothing)
end

@testset "Moment outputs, empty constraints, and verbose runs" begin
    ω, grid = [-1.0, 0.0, 0.4, 2.0], [1.0, 2.0, 3.0]
    kind = "frequency_bosonic"
    g, C = ComplexF64[0.2+0.1im, 0.1-0.02im, 0.1], Matrix(0.1I, 3, 3)
    function continuation(specs; kwargs...)
        return DEAC_Cov(g, C, 1.0, grid, ω, kind, 2, 1, nothing, nothing;
            fitness=[1e6, 1e5], number_of_generations=2, moments=specs, kwargs...)
    end
    without, empty = continuation(nothing), continuation([])
    for k in keys(without)
        k in ("runtime", "svd_preprocessing_seconds", "bin_data", "bin_zeroth_moment") && continue
        @test without[k] == empty[k]
    end
    # The same seeded runs may finish in a different order across threads.
    sort_bins(result) = sortperm(result["bin_data"][1,:,1])
    for k in ("bin_data", "bin_zeroth_moment")
        @test without[k][:,sort_bins(without),:] == empty[k][:,sort_bins(empty),:]
    end
    @test !haskey(without, "moment_values")
    specs = [moment_spec(0, 0.0, 0.4), moment_spec(1, 0.0, 0.3)]
    mktemp() do path, io
        result = redirect_stdout(io) do
            continuation(specs; verbose=true, svd_max_rank=1)
        end
        w = SmoQyDEAC.omega_weights(ω)
        moments = [sum(w .* ω.^n .* result["A"][:, j]) for n in 0:1, j in 1:2]
        @test result["moment_values"] ≈ moments
        @test result["moment_standardized_residuals"] ≈ moments ./ [0.4, 0.3]
        @test result["moment_fitness"] ≈ vec(sum(abs2, moments ./ [0.4, 0.3]; dims=1)) ./ 10
        @test result["total_fitness"] ≈ result["moment_fitness"] + result["correlation_fitness"]
        @test size(result["moment_bin_values"]) == (2, 2, 2)
        @test result["moment_bin_errors"] ≈ dropdims(std(result["moment_bin_values"]; dims=2); dims=2) ./ sqrt(2)
        @test result["fitness_rank"] == 1
        @test result["full_fitness_rows"] == 6
        flush(io)
        logs = read(path, String)
        lines = collect(eachmatch(r"Bin\s+(\d+) \| Run\s+(\d+) \| Fitness\s+([\d.]+).*\| Corr\.\s+([\d.]+) \| Moments\s+([\d.]+)", logs))
        @test [(m[1], m[2]) for m in lines] == [("1", "1"), ("2", "1")]
        for m in lines
            @test parse(Float64, m[3]) ≈ parse(Float64, m[4]) + parse(Float64, m[5]) atol=2e-6
        end
        @test length(collect(eachmatch(r"Spectral moment constraints", logs))) == 2
    end
    @test continuation(specs; svd_acceleration=false)["moment_values"] ≈ continuation(specs)["moment_values"]
end

@testset "Moment fitness under every SVD fallback" begin
    grid, ω, kind = [0.0, 1.0], [1.0, 2.0], "frequency_bosonic_symmetric"
    params = SmoQyDEAC.DEACParameters(1.0, grid, ω, kind, nothing, nothing,
        2, 1, 8, 1, 0.9, 0.1, 0.9, 0.1, 0.9, 1)
    g = 100 .* svd(SmoQyDEAC.generate_K(params)).U[:,2]
    function continuation(policy)
        return DEAC_Std(g, ones(2), 1.0, grid, ω, kind, 2, 1, nothing, nothing;
            fitness=100.0, number_of_generations=1, moments=[moment_spec(0, 0.0, 10.0)],
            svd_rtol=0.0, svd_max_rank=1, svd_discarded_correction=false, svd_fallback=policy)
    end
    for policy in (:never, :adaptive, :full)
        result = continuation(policy)
        @test result["success_fraction"] == [0.0]
        @test result["svd_rank_expansions"] == (policy === :adaptive ? 2 : 0)
        @test result["full_fallback_runs"] == (policy === :full ? 2 : 0)
        @test only(result["moment_fitness"]) > 0
    end
    err = try
        continuation(:error)
        nothing
    catch e
        e
    end
    @test occursin("SVD target failed full-fitness verification", sprint(showerror, err))
end

@testset "Noisy Gaussian continuation with moments" begin
    ω, τ = collect(range(-6, 6; length=41)), [0.0, 0.1, 0.3, 0.6, 1.0]
    μ, width = 0.7, 0.85
    gaussian = @. exp(-0.5 * ((ω - μ) / width)^2) / (sqrt(2π) * width)
    targets = [1.0, μ, μ^2 + width^2]
    w = SmoQyDEAC.omega_weights(ω)
    @test [sum(w .* ω.^n .* gaussian) for n in 0:2] ≈ targets atol=1e-7
    params = SmoQyDEAC.DEACParameters(1.0, τ, ω, "time_fermionic", nothing, nothing,
        3, 3, 12, 1, 0.9, 0.1, 0.9, 0.1, 0.9, 400)
    K = SmoQyDEAC.generate_K(params)
    errors = fill(0.012, length(τ))
    data = K * gaussian + errors .* randn(Xoshiro(519), length(τ))
    function continuation(specs)
        return DEAC_Std(data, errors, 1.0, τ, ω, "time_fermionic", 3, 3, nothing, nothing;
            population_size=12, number_of_generations=400, fitness=0.15, moments=specs)
    end
    baseline = continuation(nothing)
    constrained = continuation([moment_spec(n, targets[n+1], 0.05) for n in 0:2])
    reconstructed = only(eachcol(constrained["moment_values"]))
    unconstrained = [sum(w .* ω.^n .* baseline["A"][:,1]) for n in 0:2]
    correlation_fitness(result) = sum(abs2, (K * result["A"][:,1] - data) ./ errors) / (2 * length(τ))
    @test norm(reconstructed - targets) < 0.35 * norm(unconstrained - targets)
    @test correlation_fitness(constrained) < correlation_fitness(baseline) + 0.25
    @test only(constrained["correlation_fitness"]) ≈ correlation_fitness(constrained) * 5 / 8
end

function warmed_moment_scoring_allocations(scores, predictions, model, genomes)
    SmoQyDEAC.score_population!(scores, predictions, model, genomes)
    return @allocated SmoQyDEAC.score_population!(scores, predictions, model, genomes)
end

@testset "Binned moment constraints and resumed diagnostics" begin
    ω, τ = [-1.0, 0.0, 0.3, 1.0], [0.0, 0.4]
    samples = repeat([0.6 0.3; 0.7 0.3; 0.6 0.4; 0.5 0.3; 0.6 0.2], 2, 1)
    binned = DEAC_Binned(samples, 1.0, τ, ω, "time_bosonic", 2, 1, nothing, nothing;
        moments=[moment_spec(1, 0.2, 0.2)], number_of_generations=2, fitness=1e5,
        keep_bin_data=false, find_fitness_floor=true)
    @test size(binned["moment_bin_values"]) == (1, 2, length(binned["fitness"]))
    @test !haskey(binned, "bin_data")
    @test all(isfinite, binned["total_fitness"])

    mktempdir() do dir
        checkpoint = joinpath(dir, "moments.jld2")
        observations, errors = [0.6, 0.2], [0.1, 0.1]
        fitness = [1e5, 1e4]
        params = SmoQyDEAC.DEACParameters(1.0, τ, ω, "time_bosonic", nothing, checkpoint,
            2, 1, 8, 8675309, 0.9, 0.1, 0.9, 0.1, 0.9, 1)
        specs = [moment_spec(1, 0.2, 0.2)]
        svd = SmoQyDEAC.svd_options(true, 1e-8, typemax(Int), :never, true, true)
        moment_config = (; orders=[1], targets=[0.2], errors=[0.2],
            normalization=:half_chisquared_per_covariance_mode_and_moment)
        fit_config = (; svd, bootstrap=false, eigenvalue_ratio_min=nothing,
            requested_fitness=fitness, find_fitness_floor=false,
            mutation_type=string(Nothing), moments=moment_config)
        fit_diagnostics = (; successes=[1, 1], ranks=[2 0], fallbacks=[0, 0], expansions=[0, 0])
        genomes = zeros(4, 2, 2)
        genomes[2,1,:] .= 0.6  # Observable by the correlation kernel, invisible in physical A.
        bins = genomes .* SmoQyDEAC.spectral_output_scale(params)
        SmoQyDEAC.save_checkpoint(bins, zeros(UInt64, 2, 2), 1, params,
            (observations, errors), zeros(1, 2, 2), fitness, [0, 8675310];
            fit_config, fit_diagnostics, genome_bins=genomes)
        function resume(specs)
            return DEAC_Std(observations, errors, 1.0, τ, ω, "time_bosonic", 2, 1, nothing, checkpoint;
                fitness, moments=specs, number_of_generations=1, autoresume_from_checkpoint=true)
        end
        for invalid in (nothing, [moment_spec(0, 0.2, 0.2)], [moment_spec(1, 0.3, 0.2)], [moment_spec(1, 0.2, 0.3)])
            @test_throws ArgumentError resume(invalid)
            @test isfile(checkpoint)
        end
        result = resume(specs)
        @test result["moment_bin_values"][:,1,:] == zeros(1, 2)
        @test result["success_fraction"] == [1.0, 1.0]
        # Round-trip the physical bin where the scale is nonzero. The saved bin's
        # zero-mode genome contributes to the correlation prediction separately.
        scale = SmoQyDEAC.spectral_output_scale(params)
        @test result["bin_data"][:,1,:] == zeros(4, 2)
        zero_index = only(findall(iszero, scale))
        nonzero = findall(!iszero, scale)
        w = SmoQyDEAC.omega_weights(ω)
        K = SmoQyDEAC.generate_K(params)
        for j in eachindex(fitness)
            second_genome = zeros(length(ω))
            second_genome[nonzero] = result["bin_data"][nonzero,2,j] ./ scale[nonzero]
            second_genome[zero_index] = (observations[1] - dot(w, second_genome)) / w[zero_index]
            mean_genome = (genomes[:,1,j] + second_genome) / 2
            @test result["correlation_fitness"][j] ≈ sum(abs2, (K * mean_genome - observations) ./ errors) / 6
        end
        @test all(iszero, result["A"][zero_index,:])
        @test !isfile(checkpoint)
    end
end

@testset "Direct and augmented moment fitness" begin
    rng = Xoshiro(114)
    ω = [-2.0, -0.5, 0.0, 1.0, 2.0]
    w = SmoQyDEAC.omega_weights(ω)
    specimens = [moment_spec(0, 0.6), moment_spec(2, 0.5, 0.4)]
    moments = SmoQyDEAC.prepare_moments(specimens, ω, w, nothing)
    genomes = rand(rng, 5, 3)
    ng = 4
    mf = SmoQyDEAC.normalize_moment_fit(moments, ng)
    expected_moment = mf.normalization .* vec(sum(abs2,
        (moments.physical_kernel * genomes .- moments.targets) ./ moments.errors; dims=1))
    for T in (Float64, ComplexF64)
        K, data = randn(rng, T, ng, 5), randn(rng, T, ng)
        errors = rand(rng, ng) .+ 0.5
        B, y = SmoQyDEAC.whiten_fitness(K, data, mf.normalization ./ errors.^2)
        direct = mf.normalization .* vec(sum(abs2, (K * genomes .- data) ./ errors; dims=1)) + expected_moment
        for enabled in (true, false), correction in (true, false), rank in (2, 5)
            model = SmoQyDEAC.compress_fitness(B, y; enabled, rtol=0.0, max_rank=rank,
                discarded_correction=correction)
            augmented = SmoQyDEAC.augment_fitness(model, mf)
            prediction, scores = zeros(model.rank + 2, 3), zeros(3)
            SmoQyDEAC.score_population!(scores, prediction, augmented, genomes)
            corr_scores = similar(scores)
            SmoQyDEAC.score_population!(corr_scores, zeros(model.rank, 3), model, genomes)
            @test scores - corr_scores ≈ expected_moment
            @test augmented.rank == model.rank
            if model.truncated
                bounds = [SmoQyDEAC.fitness_error_bound(augmented, x) for x in eachcol(genomes)]
                @test all(abs.(scores - direct) .<= bounds .+ 1e-11)
            else
                @test scores ≈ direct
            end
            @test warmed_moment_scoring_allocations(scores, prediction, augmented, genomes) == 0
        end
    end
end
