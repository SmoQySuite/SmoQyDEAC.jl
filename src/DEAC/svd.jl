# The genomes are real. Stacking the real and imaginary residuals preserves
# the weighted squared norm for complex kernels and observations.
function whiten_fitness(K, observations, weights)
    length(observations) == size(K, 1) == length(weights) ||
        throw(DimensionMismatch("kernel, observations, and fitness weights must have matching rows"))
    all(w -> isfinite(w) && w >= 0, weights) ||
        throw(ArgumentError("fitness weights must be finite and nonnegative"))
    scale = sqrt.(Float64.(weights))
    B = scale .* K
    y = scale .* observations
    if !(eltype(B) <: Real && eltype(y) <: Real)
        B = vcat(real.(B), imag.(B))
        y = vcat(real.(y), imag.(y))
    end
    B = Matrix{Float64}(B)
    y = Vector{Float64}(y)
    all(isfinite, B) && all(isfinite, y) ||
        throw(ArgumentError("whitened kernel and observations must be finite"))
    return B, y
end

function svd_options(enabled, rtol, max_rank, fallback, discarded_correction, error_bound)
    isfinite(rtol) && 0 <= rtol < 1 || throw(ArgumentError("svd_rtol must be in [0, 1)"))
    max_rank >= 1 || throw(ArgumentError("svd_max_rank must be positive"))
    fallback in (:never, :adaptive, :full, :error) ||
        throw(ArgumentError("svd_fallback must be :never, :adaptive, :full, or :error"))
    return (; enabled, rtol=Float64(rtol), max_rank, fallback, discarded_correction, error_bound)
end

function full_fitness_model(B, y)
    return (; kernel=view(B, 1:size(B, 1), :), data=view(y, 1:length(y)),
        constant=0.0, rank=size(B, 1), singular_values=Float64[],
        discarded_norm=0.0, discarded_data_norm=0.0, orthogonal_residual=0.0,
        discarded_constant=0.0, truncated=false, basis=B, projected_data=y,
        discarded_correction=false)
end

function compress_fitness(B, y; enabled=true, rtol=1e-8, max_rank=typemax(Int),
                          discarded_correction=true)
    size(B, 1) == length(y) && !isempty(B) ||
        throw(DimensionMismatch("fitness kernel must have nonempty rows matching the observations"))
    enabled || return full_fitness_model(B, y)
    F = svd(B; full=false)
    k = length(F.S)
    rank = Int(min(max_rank, rtol == 0 ? k : max(1, count(>(rtol * F.S[1]), F.S))))
    projected_data = F.U' * y
    orthogonal_residual = sum(abs2, y - F.U * projected_data)
    basis = Diagonal(F.S) * F.Vt
    return rank_model((; basis, projected_data, singular_values=F.S,
        orthogonal_residual, discarded_correction), rank)
end

# All runs share the same thin factors. Expanding a run's rank only creates views.
function rank_model(factors, rank)
    k = length(factors.singular_values)
    omitted = norm(view(factors.projected_data, rank+1:k))
    correction = factors.discarded_correction ? omitted^2 : 0.0
    return (; kernel=view(factors.basis, 1:rank, :), data=view(factors.projected_data, 1:rank),
        constant=factors.orthogonal_residual + correction, rank,
        singular_values=factors.singular_values, discarded_norm=rank < k ? factors.singular_values[rank+1] : 0.0,
        discarded_data_norm=omitted, orthogonal_residual=factors.orthogonal_residual,
        discarded_constant=correction, truncated=rank < k, basis=factors.basis,
        projected_data=factors.projected_data, discarded_correction=factors.discarded_correction)
end

@inline function fitness_error_bound(model, genome)
    model.truncated || return 0.0
    a = model.discarded_norm * norm(genome)
    b = model.discarded_data_norm
    return model.discarded_correction ? a * (a + 2b) : (a + b)^2
end

function target_ready(scores, population, model, target; conservative=false)
    threshold = target + 64 * eps(Float64) * max(1.0, abs(target))
    for j in eachindex(scores)
        scores[j] <= threshold || continue
        if !conservative || scores[j] + fitness_error_bound(model, view(population, :, j)) <= threshold
            return true
        end
    end
    return false
end

function score_population!(scores, predictions, model, population)
    mul!(predictions, model.kernel, population)
    @inbounds for j in axes(predictions, 2)
        residual = 0.0
        @simd for i in axes(predictions, 1)
            residual += abs2(predictions[i,j] - model.data[i])
        end
        scores[j] = residual + model.constant
    end
    return nothing
end
