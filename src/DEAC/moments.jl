prepare_moments(::Nothing, ω, weights, output_scale) = nothing

function prepare_moments(moments, ω, weights, output_scale)
    moments isa AbstractVector || throw(ArgumentError("moments must be a vector of named tuples or nothing"))
    isempty(moments) && return nothing
    orders = Integer[]
    targets = Float64[]
    errors = Float64[]
    physical_kernel = Matrix{Float64}(undef, length(moments), length(ω))
    for (i, moment) in enumerate(moments)
        moment isa NamedTuple && all(k -> haskey(moment, k), (:order, :value, :error)) ||
            throw(ArgumentError("each moment must supply order, value, and error"))
        order = moment.order
        order isa Integer && !(order isa Bool) || throw(ArgumentError("moment order must be an integer"))
        moment.value isa Real && isfinite(Float64(moment.value)) ||
            throw(ArgumentError("moment target must be finite and real"))
        moment.error isa Real && isfinite(Float64(moment.error)) && Float64(moment.error) > 0 ||
            throw(ArgumentError("moment error must be finite and strictly positive"))
        order < 0 && any(iszero, ω) &&
            throw(ArgumentError("negative moment order $order is undefined on a grid containing zero"))
        push!(orders, order)
        push!(targets, moment.value)
        push!(errors, moment.error)
        for j in eachindex(ω, weights)
            physical_kernel[i,j] = weights[j] * ω[j]^order
        end
    end
    all(isfinite, physical_kernel) || throw(ArgumentError("moment kernel coefficients must be finite"))
    inverse_errors = inv.(errors)
    genome_kernel = output_scale === nothing ? physical_kernel : physical_kernel .* transpose(output_scale)
    weighted_kernel = inverse_errors .* genome_kernel
    weighted_targets = inverse_errors .* targets
    all(isfinite, weighted_kernel) && all(isfinite, weighted_targets) ||
        throw(ArgumentError("uncertainty-weighted moment coefficients and targets must be finite"))
    return (; orders, targets, errors, inverse_errors, physical_kernel, weighted_kernel, weighted_targets)
end

function normalize_moment_fit(moments, ng)
    normalization = 0.5 / (ng + length(moments.orders))
    scale = sqrt(normalization)
    return (; kernel=scale .* moments.weighted_kernel, data=scale .* moments.weighted_targets, normalization)
end

augment_fitness(model, ::Nothing) = model

function augment_fitness(model, moments)
    return merge(model, (; kernel=vcat(model.kernel, moments.kernel), data=vcat(model.data, moments.data)))
end

function final_moment_diagnostics!(result, moments, moment_fit, B, y, genome_bins, physical_bins, data)
    nm, nb, nt = length(moments.orders), size(physical_bins, 2), size(physical_bins, 3)
    bin_values = reshape(moments.physical_kernel * reshape(physical_bins, size(data, 1), :), nm, nb, nt)
    bin_errors = dropdims(std(bin_values; dims=2); dims=2) ./ sqrt(nb)
    values = moments.physical_kernel * data
    residuals = values .- moments.targets
    standardized = moments.inverse_errors .* residuals
    mean_genomes = dropdims(mean(genome_bins; dims=2); dims=2)
    correlation_fitness = vec(sum(abs2, B * mean_genomes .- y; dims=1))
    moment_fitness = moment_fit.normalization .* vec(sum(abs2, standardized; dims=1))
    merge!(result, Dict(
        "moment_orders" => moments.orders, "moment_targets" => moments.targets,
        "moment_errors" => moments.errors, "moment_values" => values,
        "moment_residuals" => residuals, "moment_standardized_residuals" => standardized,
        "moment_fitness" => moment_fitness, "correlation_fitness" => correlation_fitness,
        "total_fitness" => correlation_fitness + moment_fitness,
        "moment_bin_values" => bin_values, "moment_bin_errors" => bin_errors,
    ))
end

function print_moment_summary(result)
    for (j, target_fitness) in enumerate(result["fitness"])
        println("\nSpectral moment constraints (fitness target ", target_fitness, ")")
        println("Order       Target     Reconstructed    Input error  Optimizer SE          z")
        for (i, order) in enumerate(result["moment_orders"])
            @printf("%5s %12.5g %17.5g %14.5g %13.5g %10.4g\n", string(order),
                result["moment_targets"][i], result["moment_values"][i,j], result["moment_errors"][i],
                result["moment_bin_errors"][i,j], result["moment_standardized_residuals"][i,j])
        end
    end
end
