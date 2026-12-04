


function Χ²!(Χ,observed,calculated,W)
    fill!(Χ, 0)
    for pop in axes(calculated,2)
        for τ in axes(calculated,1)
            @inbounds Χ[pop] += abs2(observed[τ] - calculated[τ,pop]) * W[τ]
        end
    end
end



# return mutant indices
# links our genomes together for mutation
function get_mutant_indices!(indices,rng,pop_size)
    # indices = zeros(Int64,(3,pop_size))
    for pop in 1:pop_size
        indices[:,pop] .= pop
        while (indices[1,pop] == pop)
            indices[1,pop] = 1 + mod(Random.rand(rng,Int64),pop_size)
        end
        while (indices[2,pop] == pop) || (indices[2,pop] == indices[1,pop])
            indices[2,pop] = 1 + mod(Random.rand(rng,Int64),pop_size)
        end
        while (indices[3,pop] == pop) || (indices[3,pop] == indices[1,pop]) || (indices[3,pop] == indices[2,pop])
            indices[3,pop] = 1 + mod(Random.rand(rng,Int64),pop_size)
        end
    end
    # return indices
end # get_mutant_indices

# Loop vectorized Matrix Multiply
function gemmSIMD!(C::AbstractMatrix{T}, A::AbstractMatrix{T}, B::AbstractMatrix{T}) where {T}
    @turbo for m ∈ axes(A,1), n ∈ axes(B,2)
        Cmn = zero(T)
        for k ∈ axes(A,2)
            Cmn += A[m,k] * B[k,n]
        end
        C[m,n] = Cmn
    end
end

# Determine if to use gemmavx! or LinearAlgebra mul!
function useSIMD(K,M,N)

    # Matrices for GEMM
    C = Matrix{Float64}(undef, M, N)
    A = Random.rand(Float64,(M, K))
    B = Random.rand(Float64,(K, N))

    # Benchmark
    
    t_linAlg = @b mul!($C,$A,$B)
    t_avx = @b gemmSIMD!($C,$A,$B)
    use_SIMD = t_avx.time < t_linAlg.time
    if use_SIMD
        println("SIMD GEMM faster than BLAS, using SmoQyDEAC's gemmSIMD!()")
    else
        println("SIMD GEMM slower than BLAS, using BLAS mul!()")
    end
    
    return use_SIMD
end

# GEMM wrapper to select appropriate method
function GEMM!(C,A,B,use_SIMD)
    if use_SIMD && eltype(C) === Float64 && eltype(A) === Float64 && eltype(B) === Float64
        gemmSIMD!(C,A,B)
    else
        mul!(C,A,B)
    end
end

# Calculate binned data and save to a checkpoint
function bin_results!(bin_data,calculated_zeroth_moment,run_data,weight_data,curbin,ω_weights,Greens_tuple,fitness,seed_vec,generations,params;
                      fit_config, fit_diagnostics)
    for fit_idx ∈ 1:size(fitness,1)
        bin_data[:,curbin,fit_idx] = run_data[:,curbin,fit_idx] ./  sum(weight_data[curbin,fit_idx])
        calculated_zeroth_moment[1,curbin,fit_idx] = dot(ω_weights, @view bin_data[:,curbin,fit_idx])
    
        # Bosonic time kernels steal a factor of ω from the spectral function.
        # Multiply it back in if needed
    
        if  occursin("bosonic",params.kernel_type) && (params.kernel_type != "time_bosonic_symmetric_w")
            bin_data[:,curbin,fit_idx] = @. 0.5 * bin_data[:,curbin,fit_idx] * (1- exp(-params.β * params.out_ωs))
        end
    end    
    
    if params.checkpoint_file !== nothing && curbin != params.num_bins
        save_checkpoint(bin_data,generations,curbin,params,Greens_tuple,calculated_zeroth_moment,fitness,seed_vec;
                        fit_config, fit_diagnostics)
    end
    
    println("Finished bin ",curbin," of ",params.num_bins)
    
end

# Calculate matrices used to go from ω to τ space and χ² fit
function calculate_fit_matrices(Greens_tuple,K,_use_SIMD,bootstrap,_params,eigenvalue_ratio_min)
    observations, uncertainty = Greens_tuple
    if uncertainty === nothing || uncertainty isa AbstractMatrix
        if uncertainty === nothing
            corr_avg = vec(Statistics.mean(observations, dims=1))
            cov_matrix = Statistics.cov(observations, dims=1, corrected=true)
            # Bootstrap samples are already estimates of the mean.
            mean_covariance_scale = bootstrap ? 1 : size(observations, 1)
        else
            corr_avg = observations
            cov_matrix = uncertainty
            mean_covariance_scale = 1
        end

        F = eigen(Hermitian(cov_matrix))
        max_eig = maximum(F.values)
        max_eig > zero(max_eig) || throw(ArgumentError(
            "covariance_matrix must have at least one positive eigenvalue"))
        mask = F.values .> max_eig * eigenvalue_ratio_min
        any(mask) || throw(ArgumentError(
            "eigenvalue_ratio_min excludes every covariance eigenvector"))

        U = F.vectors[:,mask]
        corr_avg_p = adjoint(U) * corr_avg
        Kp = adjoint(U) * K

        Nsteps = length(corr_avg_p)
        W = (0.5 * mean_covariance_scale) ./ (F.values[mask] .* Nsteps)
        full_eigen = F.values
    else
        # Diagonal error method
        Nsteps = length(observations)
        W = 0.5 ./ (abs2.(uncertainty) .* Nsteps)
        Kp = K
        corr_avg_p = observations
        full_eigen = nothing
    end
    return W, Kp, corr_avg_p, full_eigen

end
