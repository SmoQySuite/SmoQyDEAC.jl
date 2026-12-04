# About the Package

[`SmoQyDEAC.jl`](https://github.com/SmoQySuite/SmoQyDEAC.jl.git) utilizes the Differential Evolution for Analytic Continuation algorithm developed by Nathan S. Nichols, Paul Sokol, and Adrian Del Maestro [arXiv:2201.04155](https://arxiv.org/abs/2201.04155).

This package takes imaginary time or Matsubara frequency correlation functions from condensed matter Monte Carlo simulations and provides the associated spectral function on the real axis. 

# Installation

**NOTE**: This package is in the experimental phase of development and is not yet published to the Julia [`General`](https://github.com/JuliaRegistries/General.git) registry.

Open a Julia REPL environment and run the following commands:
```
julia> ]
pkg> add SmoQyDEAC
```

# Running SmoQyDEAC

Choose the entry point that matches the uncertainty information you have. All three return a `Dict{String,Any}` with one spectrum per requested fitness target.

## API

### Binned measurements

Use [`DEAC_Binned`](@ref) when you have the original correlation bins. Pass an `AbstractMatrix` with **bins in rows** and imaginary-time or Matsubara points in columns. The function estimates the correlation mean and its covariance.

```julia
DEAC_Binned(correlation_function, β, input_grid, out_ωs, kernel_type,
            num_bins, runs_per_bin, output_file, checkpoint_file;
            bootstrap_bins=0, eigenvalue_ratio_min=1e-8, kwargs...)
```

| Keyword | Effect |
| :-- | :-- |
| `bootstrap_bins=0` | Bootstrap is automatic if there are fewer than five times as many input bins as grid points. A positive value requests bootstrap explicitly. When enabled, the number of resampled means is the larger of this value and five times the input-grid length. |
| `eigenvalue_ratio_min=1e-8` | Keep covariance eigenmodes whose eigenvalues exceed this fraction of the largest eigenvalue. |

The input bins are distinct from `num_bins`, which controls how the continuation's independent optimization runs are grouped.

### Mean with covariance

Use [`DEAC_Cov`](@ref) when you have the correlation mean and the covariance **of that mean**. Pass the mean as an `AbstractVector` and the covariance as an `AbstractMatrix` with shape `length(input_grid) × length(input_grid)`. The covariance must be symmetric for real data or Hermitian for complex data. If you estimated covariance across independent raw bins, divide it by the number of bins before passing it here.

```julia
DEAC_Cov(correlation_function, covariance_matrix, β, input_grid, out_ωs,
         kernel_type, num_bins, runs_per_bin, output_file, checkpoint_file;
         eigenvalue_ratio_min=1e-8, kwargs...)
```

The fit uses covariance eigenmodes with eigenvalues strictly greater than `eigenvalue_ratio_min * maximum(eigenvalues)`. The cutoff must be in `[0, 1)`, and the fit needs at least one retained positive mode.

### Mean with standard errors

Use [`DEAC_Std`](@ref) when only pointwise standard errors are available. Pass the correlation mean and its standard errors as `AbstractVector` values, each with one entry per input-grid point. Errors must be finite and nonzero. The fit uses `abs2(error)` as the variance and assumes the errors are independent.

```julia
DEAC_Std(correlation_function, correlation_function_error, β, input_grid,
         out_ωs, kernel_type, num_bins, runs_per_bin, output_file,
         checkpoint_file; kwargs...)
```

### Shared arguments and execution settings

| Positional argument | Meaning |
| :-- | :-- |
| `β::Float64` | Positive inverse temperature. |
| `input_grid::Vector{Float64}` | Imaginary times for a time kernel or Matsubara frequencies for a frequency kernel, in the same order as the data. |
| `out_ωs::Vector{Float64}` | Real-frequency bin centers. Supply at least two strictly increasing values. Nonuniform spacing is supported. Interior quadrature weights are half the distance between the two neighboring centers. At the endpoints, the weight equals the adjacent spacing. |
| `kernel_type::String` | An exact name from the kernel table below. |
| `num_bins::Int64`, `runs_per_bin::Int64` | Number of output bins (at least two) and independent runs per bin (at least one). The optimizer runs their product in total. |
| `output_file::Union{String,Nothing}` | Result path, typically ending in `.jld2`. Pass `nothing` to return results in memory. |
| `checkpoint_file::Union{String,Nothing}` | Checkpoint path. Pass `nothing` to disable checkpoint I/O. Supply both positional path arguments even when using `nothing`. If both are paths, they must identify different files. |

| Keyword | Default | Meaning |
| :-- | :-- | :-- |
| `fitness` | `1.0` | Positive scalar or mutable vector of targets. A supplied vector is sorted in place in descending order. Pass a copy if you need its original order. |
| `number_of_generations` | `20_000` | Maximum generations per run. The starting population is generation zero. |
| `population_size` | `8` for `DEAC_Std`, `20` otherwise | Number of candidate spectra per run, at least six. |
| `base_seed` | `8675309` | Positive base seed for the independent optimization runs. |
| `find_fitness_floor` | `false` | Run a preliminary full-kernel search, remove targets below the estimated floor, and include the floor as a target. |
| `autoresume_from_checkpoint` | `false` | Resume at the next completed-bin boundary when a matching checkpoint exists. Has no effect when `checkpoint_file=nothing`. |
| `keep_bin_data` | `true` | Include the full per-bin spectra and legacy per-bin zeroth moments in the result. |
| `verbose` | `false` | Print per-run progress. With moments enabled, also print the separate fitness contributions and a moment summary. |
| `user_mutation!` | `nothing` | Optional callback `(population_new, population_old, rng)`. Fill the trial matrix; it is not prepopulated with a copy of the current population. Both matrices have shape `(nω, population_size)` in the internal genome representation. Trials are scored with the current objective, including any moment penalties. |

The advanced evolution keywords are `crossover_probability=0.9`, `self_adapting_crossover_probability=0.1`, `differential_weight=0.9`, and `self_adapting_differential_weight_probability=0.1`. All four must be strictly between zero and one. `self_adapting_differential_weight=0.9` is accepted and validated for compatibility; the current update rule draws replacement differential weights as `2 * rand(rng)`.

Without moment constraints, each target is measured against `χ²_G / (2 * N_G)`, where `N_G` is the number of retained covariance modes or, for `DEAC_Std`, the number of input points. Runs are averaged within each output bin with inverse-fitness weights. The result then averages the bin spectra equally.

The package saves a checkpoint after each completed bin except the last. A successful continuation removes its checkpoint. Incompatible parameters, SVD settings, or moment constraints raise `ArgumentError` on resume. Checkpoints from before SVD can resume with `svd_acceleration=false`; ranks and success counters for runs finished before those diagnostics were introduced are unavailable.

## Kernel SVD acceleration

SVD acceleration is enabled by default for all three entry points. It compresses the covariance-weighted correlation kernel, leaving the real-frequency grid and the genome representation unchanged. The initial population, final population, and eligible intermediate target hits are checked against the full objective. Truncation can change which candidates are selected during evolution.

| Keyword | Default | Meaning |
| :-- | :-- | :-- |
| `svd_acceleration` | `true` | Set to `false` to use the full weighted kernel for all scores. |
| `svd_rtol` | `1e-8` | Relative cutoff in `[0, 1)`. Keep singular values above this fraction of the largest singular value, with at least one retained mode. Use `0.0` to retain all thin SVD modes up to the rank cap. |
| `svd_max_rank` | `typemax(Int)` | Positive integer cap on the initial number of retained singular modes. |
| `svd_fallback` | `:never` | On a reduced fit that appears to meet a target but fails full verification, `:never` keeps the rank, `:adaptive` increases it up to the full thin rank even beyond the initial cap, `:full` switches to the uncompressed kernel, and `:error` throws. |
| `svd_discarded_correction` | `true` | Include the squared norm of the discarded data projection as a constant in the reduced score. |
| `svd_error_bound` | `true` | With `:never`, use a conservative correlation truncation bound to screen intermediate full-fitness checks. |

## Spectral moment constraints

Pass `moments=[(order=1, value=-0.5, error=0.02)]` to any entry point. The penalty is the squared standardized residual of a moment of the returned spectrum. Smaller errors give the moment more influence. Use `nothing` (the default) or an empty vector for the original objective. Orders are integers with finite coefficients; negative orders require a grid that excludes zero. Targets must be finite, and errors must be finite and strictly positive.

The combined fitness is `(χ²_G + χ²_M) / (2 * (N_G + N_M))`. `N_G` is the number of retained covariance modes, or the number of input points for `DEAC_Std`. A complex mode counts once and contributes its squared modulus. `N_M` is the number of supplied moments. Each moment adds an exact row after SVD, so the retained SVD rank does not enter this normalization. Full verification, fitness-floor search, and the weights used to average runs use the same objective.

Moment targets must use the spectral representation of the returned `A`, including the bosonic conversion described below. The time-domain normalization already present in the algorithm still applies. In particular, a time-fermionic zeroth-moment penalty cannot change a mass that the normalization fixes.

The supplied moment errors are treated as independent Gaussian standard deviations and as independent of the correlation measurements. Moments estimated from the same DQMC configurations can violate these assumptions and double-count information. Tiny errors, inconsistent targets, or an insufficient frequency range can prevent convergence or distort the spectrum.

### Working example

This example uses the same synthetic data with each uncertainty interface. Only the binned example adds moment constraints.

```julia
using SmoQyDEAC, Random, Statistics

β = 1.0
τ = collect(range(0.0, β; length=11))
ω = collect(range(-12.0, 12.0; length=121))
μ, s = -0.5, sqrt(3.75)
A = @. exp(-0.5 * ((ω - μ) / s)^2) / (sqrt(2π) * s)
Δω = ω[2] - ω[1]
K = [Δω / (exp(w * t) + exp(-w * (β - t))) for t in τ, w in ω]
rng = Xoshiro(42)
bins = reshape(K * A, 1, :) .+ 0.04 .* randn(rng, 80, length(τ))
n_samples = size(bins, 1)
g = vec(mean(bins; dims=1))
C_mean = cov(bins; dims=1) / n_samples
g_error = sqrt.([C_mean[i, i] for i in eachindex(g)])
common = (β, τ, ω, "time_fermionic", 3, 4, nothing, nothing)

binned = DEAC_Binned(bins, common...;
    moments=[(order=1, value=-0.5, error=0.02),
             (order=2, value=4.0, error=0.05)],
    svd_acceleration=true, svd_rtol=1e-8, svd_fallback=:never,
    number_of_generations=1_000)
from_cov = DEAC_Cov(g, C_mean, common...; number_of_generations=1_000)
from_std = DEAC_Std(g, g_error, common...; number_of_generations=1_000)
```

## Result dictionary

All three entry points return these keys. Array dimensions use the frequency, output-bin, and fitness-target order indicated below. Fitness-target columns follow `result["fitness"]` in descending order.

| Keys | Meaning |
| :-- | :-- |
| `A`, `σ` | Averaged spectra and optimizer standard errors, both `(nω, nfitness)`. The errors describe variation across optimization bins, not physical measurement uncertainty. |
| `ωs`, `fitness` | Real-frequency grid and effective target vector, including changes from the optional fitness-floor search. |
| `avg_generations`, `avg_generations_by_target` | Mean generations for the strictest target and for each target, respectively. Runs that miss a target contribute the generation limit. |
| `success_fraction` | Share of runs with recorded diagnostics that reached each target under full-fitness verification. |
| `zeroth_moment`, `zeroth_moment_by_target`, `zeroth_moment_σ` | Legacy zeroth moments and optimizer standard errors by target. These are computed on the internal genome before bosonic output conversion. For the quadrature of the returned spectrum, supply an order-zero constraint and read `moment_values`. |
| `full_eigenvalues` | Covariance eigenvalues before filtering for `DEAC_Binned` and `DEAC_Cov`. `nothing` for `DEAC_Std`. |
| `runtime`, `svd_preprocessing_seconds` | Production optimization and fitness preprocessing times, respectively, in seconds. |
| `svd_enabled`, `svd_rtol`, `svd_max_rank`, `svd_fallback`, `svd_discarded_correction`, `svd_error_bound` | Effective SVD settings. `svd_enabled` reports the input keyword `svd_acceleration`. |
| `singular_values`, `fitness_rank`, `full_fitness_rows` | Correlation singular values, initial correlation rank, and full correlation row count. Complex data can require two real rows per covariance mode. These counts exclude exact moment rows. With SVD disabled, the singular value vector is empty and the two row counts agree. |
| `discarded_singular_value`, `discarded_data_norm`, `discarded_noise_constant`, `orthogonal_residual` | Initial truncation diagnostics for the weighted correlation kernel and data. The orthogonal residual and discarded noise constant are squared-score contributions. |
| `svd_rank_expansions`, `full_fallback_runs`, `final_fitness_ranks` | Total adaptive expansions, number of runs that switched to the uncompressed kernel, and final correlation rank per run and bin. The rank matrix has shape `(runs_per_bin, num_bins)`; zero indicates missing historical diagnostics. |

When `keep_bin_data=true`, `bin_data` has shape `(nω, num_bins, nfitness)` and contains the physical output spectrum in each bin. `bin_zeroth_moment` has shape `(1, num_bins, nfitness)` and contains the legacy genome moments before output conversion.

With nonempty `moments`, the following keys are present even when `keep_bin_data=false`.

| Keys | Shape and meaning |
| :-- | :-- |
| `moment_orders`, `moment_targets`, `moment_errors` | Vectors in the supplied moment order. `moment_errors` holds the input measurement errors. |
| `moment_values`, `moment_residuals`, `moment_standardized_residuals` | Matrices `(nmoments, nfitness)` of reconstructed physical moments, reconstructed minus target, and residual divided by input error. |
| `moment_bin_values`, `moment_bin_errors` | Per-bin physical moments `(nmoments, num_bins, nfitness)` and optimizer standard errors across bins `(nmoments, nfitness)`. |
| `moment_fitness`, `correlation_fitness`, `total_fitness` | One normalized score of each kind per averaged spectrum. The total is the sum of its two components. These are scores of the averaged spectrum, which generally differ from averages of individual run scores. The correlation score uses the average internal genome to retain information at frequencies where the bosonic conversion is zero. |

## Kernels and spectral conventions

The table gives the implemented kernel acting on the **internal genome**, before multiplication by the real-frequency quadrature weights. Let `u = exp(-τω) + exp(-(β-τ)ω)` and let `ν` be the supplied Matsubara frequency.

| Kernel name | Kernel formula |
| :-- | :-- |
| `time_fermionic` | `1 / (exp(τω) + exp(-(β-τ)ω))` |
| `time_bosonic` | `exp(-τω)` |
| `time_bosonic_symmetric` | `u` |
| `time_bosonic_symmetric_w` | `c * u * ω / (1 - exp(-βω))`, with `c=1/2` when the final time exceeds `β/2`, and `1/4` otherwise. The thermal factor tends to `1/β` at zero. |
| `time_bosonic_no_bose_einstein` | `c * u`, with `c=1` when the final time exceeds `β/2`, and `1/2` otherwise. |
| `frequency_fermionic` | `-1 / (im*ν - ω)` |
| `frequency_bosonic` | `ω / (im*ν - ω)`, with `-1` at `ν=ω=0`. |
| `frequency_bosonic_symmetric` | `2ω² / (ν² + ω²)`, with `2` at `ν=ω=0`. |

For fermionic kernels and `time_bosonic_symmetric_w`, the returned `A` is in the genome representation. For every other bosonic kernel, the package historically multiplies the genome by `(1 - exp(-βω))/2`, which is zero at `ω=0`. This conversion also applies to the frequency-bosonic kernels and `time_bosonic_no_bose_einstein`, despite their different kernel factors. Convert moment targets defined in another bosonic convention before fitting.

## Julia help entries

```@docs
DEAC_Binned
DEAC_Cov
DEAC_Std
```

# Multithreading
SmoQyDEAC utilizes Julia's `Threads.@threads` multithreading capability. To take advantage of this run your code using 
```$ julia --threads=auto yourscript.jl```. 
`auto` will automatically use any available cores or hyperthreads. You can set the value to a fixed number as you wish.

## Tips, tricks and caveats

- You will likely never need to adjust any of the Optional Algorithm Arguments from the default. Many are merely initial values and will be updated stochastically early and often in the code.
- The DEAC algorithm can have edge effects where it places spectral weight on the first or last ω point. This occurs when there is spectral weight just outside of your range of ωs. The solution is simply expanding the range of your output energies.
- Different simulation codes may report correlation functions slightly differently. E.g. for [`SmoQyDQMC`](https://github.com/SmoQySuite/SmoQyDQMC.jl) `phonon_greens` $=\langle X(\tau)X(0)\rangle$ not the actual phonon green's function of $-2\Omega_0\langle X(\tau)X(0)\rangle$. While the negative sign will cancel out by our choice of Kernel, you may need to postprocess the spectral function you recover. In this case $\mathcal{A}\rightarrow \dfrac{\mathcal{A}}{2\Omega_0}$. 

## Funding
This work was supported by the U.S. Department of Energy, Office of Science, Office of Basic Energy Sciences, under Award Number DE-SC0022311. N.S.N. was supported by the Argonne Leadership Computing Facility, which is a U.S. Department of Energy Office of Science User Facility operated under contract DE-AC02-06CH11357. 

## Citation
If you found this library to be useful in the course of academic work, please consider citing us:

```bibtex
@Article{10.21468/SciPostPhysCodeb.39,
	title={{SmoQyDEAC.jl: A differential evolution package for the analytic continuation of imaginary time correlation functions}},
	author={James Neuhaus and Nathan S. Nichols and Debshikha Banerjee and Benjamin Cohen-Stead and Thomas A. Maier and Adrian Del Maestro and Steven Johnston},
	journal={SciPost Phys. Codebases},
	pages={39},
	year={2024},
	publisher={SciPost},
	doi={10.21468/SciPostPhysCodeb.39},
	url={https://scipost.org/10.21468/SciPostPhysCodeb.39},
}
```

## Publication List

This sections lists of some of the publications that report results generated
using the [SmoQyDEAC.jl](https://github.com/SmoQySuite/SmoQyDEAC.jl) package.

```@bibliography
*
```


## Contact Us

For question and comments regarding this package, please email either (preferably) James Neuhaus at [jneuhau1@utk.edu](mailto:jneuhau1@utk.edu) or Professor Steven Johnston at [sjohn145@utk.edu](mailto:sjohn145@utk.edu).
