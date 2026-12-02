@doc raw"""
    bootstrap_hankel_correlation_cleaner(
        correlation_bins::AbstractMatrix{T};
        # KEYWORD ARGUMENTS
        N_bootstrap::Int = 100,
        sign_bins::AbstractVector{T} = one.(view(correlation_bins, 1, :)),
        covariance::Bool = false,
        bias_corrected::Bool = true,
        maxiter::Int = 1000,
        tol::T = T(1e-4),
        fermionic::Bool = false,
        symmetric::Bool = false,
        end_points::Union{Tuple{T,T}, Nothing} = nothing,
        positive_curvature::Bool = false,
        rng::AbstractRNG = Random.default_rng()
    ) where {T<:AbstractFloat}

Denoise binned imaginary-time correlation data, propagating the error using the bootstrapping algorithm.
Returns the mean and error of the denoised imaginary-time correlation data.
If `covariance = true`, then the covariance matrix is also returned.

# Arguments

- `correlation_bins::AbstractMatrix{T}`: Binned imaginary-time correlations where the columns correspond to the bins and the rows to the imaginary time slices.

# Keyword Arguments

- Refer to [`bootstrap_hankel_correlation_cleaner!`](@ref).
"""
function bootstrap_hankel_correlation_cleaner(
    correlation_bins::AbstractMatrix{T};
    # KEYWORD ARGUMENTS
    N_bootstrap::Int = 100,
    sign_bins::AbstractVector{T} = one.(view(correlation_bins, 1, :)),
    covariance::Bool = false,
    bias_corrected::Bool = true,
    maxiter::Int = 1000,
    tol::T = T(1e-4),
    fermionic::Bool = false,
    symmetric::Bool = false,
    end_points::Union{Tuple{T,T}, Nothing} = nothing,
    positive_curvature::Bool = false,
    rng::AbstractRNG = Random.default_rng()
) where {T<:AbstractFloat}

    clean_correlations_mean = zeros(T, size(correlation_bins,1))
    clean_correlations_error = zeros(T, size(correlation_bins,1))

    covariance_matrix = bootstrap_hankel_correlation_cleaner!(
        clean_correlations_mean, clean_correlations_error, correlation_bins,
        N_bootstrap = N_bootstrap,
        sign_bins = sign_bins,
        covariance = covariance,
        bias_corrected = bias_corrected,
        maxiter = maxiter,
        tol = tol,
        fermionic = fermionic,
        symmetric = symmetric,
        end_points = end_points,
        positive_curvature = positive_curvature,
        rng = rng
    )

    if covariance
        vals = (clean_correlations_mean, clean_correlations_error, covariance_matrix)
    else
        vals = (clean_correlations_mean, clean_correlations_error)
    end

    return vals
end

@doc raw"""
    bootstrap_hankel_correlation_cleaner!(
        clean_correlations_mean::AbstractVector{T},
        clean_correlations_error::AbstractVector{T},
        correlation_bins::AbstractMatrix{T};
        # KEYWORD ARGUMENTS
        N_bootstrap::Int = 100,
        sign_bins::AbstractVector{T} = one.(view(correlation_bins, 1, :)),
        covariance::Bool = false,
        bias_corrected::Bool = true,
        maxiter::Int = 1000,
        tol::T = T(1e-4),
        fermionic::Bool = false,
        symmetric::Bool = false,
        end_points::Union{Tuple{T,T}, Nothing} = nothing,
        positive_curvature::Bool = false,
        rng::AbstractRNG = Random.default_rng()
    ) where {T<:AbstractFloat}

Denoise binned imaginary-time correlation data, propagating the error via bootstrapping.

# Arguments

- `clean_correlations_mean::AbstractVector{T}`: Vector to contain denoised imaginary time correlations.
- `clean_correlations_error::AbstractVector{T}`: Vector to contain error associated with denoised imaginary time correlations.
- `correlation_bins::AbstractMatrix{T}`: Binned imaginary time correlations where the columns correspond to the bins and the rows to the imaginary time slices.

# Keyword Arguments

- `N_bootstrap::Int = 100`: Number of bootstrap samples. Must be at least 2.
- `sign_bins::AbstractVector{T} = ones(eltype(correlation_bins), size(correlation_bins, 2))`: For data generated via a quantum Monte Carlo simulation with a sign problem, the average sign associated with each bin.
- `covariance::Bool = false`: If true, this method also returns the covariance matrix estimate using bootstrap resampling.
- `bias_corrected::Bool = true`: If `true`, apply ``\mathcal{O}(1/N)`` bias correction to the reported mean.
- `rng::AbstractRNG = Random.default_rng()`: Random number generator used for bootstrap sampling.
- Refer to [`hankel_correlation_cleaner`](@ref) for definitions of other keyword arguments.
"""
function bootstrap_hankel_correlation_cleaner!(
    clean_correlations_mean::AbstractVector{T},
    clean_correlations_error::AbstractVector{T},
    correlation_bins::AbstractMatrix{T};
    # KEYWORD ARGUMENTS
    N_bootstrap::Int = 100,
    sign_bins::AbstractVector{T} = one.(view(correlation_bins, 1, :)),
    covariance::Bool = false,
    bias_corrected::Bool = true,
    maxiter::Int = 1000,
    tol::T = T(1e-4),
    fermionic::Bool = false,
    symmetric::Bool = false,
    end_points::Union{Tuple{T,T}, Nothing} = nothing,
    positive_curvature::Bool = false,
    rng::AbstractRNG = Random.default_rng()
) where {T<:AbstractFloat}

    # get length of imaginary time axis plus one and number of samples
    (Lτp1, N_bin) = size(correlation_bins)

    # the bootstrap error uses an N_bootstrap/(N_bootstrap-1) correction
    N_bootstrap ≥ 2 || throw(ArgumentError("N_bootstrap must be at least 2, got N_bootstrap = $N_bootstrap"))

    # vector to contain single bootstrap sample
    bootstrap_sample = zeros(T, Lτp1)

    # to track bootstrap variance and full covariance
    bootstrap_cov_tracker = OnlineStats.CovMatrix(Lτp1)

    # size of Hankel matrix, checking that the number of imaginary-time slices is odd
    N_hankel = hankel_size(Lτp1)

    # initialize projections once, reusing them (including any QP model) for every sample
    projections!, projection_names = _init_projections(
        T, N_hankel, fermionic, symmetric, end_points, positive_curvature
    )

    # allocate Dykstra work arrays once, reusing them for every sample
    workspace = _init_workspace(T, N_hankel, length(projections!))

    # calculate mean of binned correlations
    mean!(clean_correlations_mean, correlation_bins)

    # calculate the mean of the binned sign values
    mean_sign = mean(sign_bins)

    # denoise mean of binned data
    @. clean_correlations_mean = clean_correlations_mean / mean_sign
    iter, err = _hankel_correlation_cleaner!(
        clean_correlations_mean, clean_correlations_mean, projections!, projection_names,
        maxiter, tol, false, workspace
    )

    # iterate over number of bootstrap samples
    for n in 1:N_bootstrap

        # initialize bootstrap sample to zero
        fill!(bootstrap_sample, 0)

        # initialize bootstrap sign to zero
        bootstrap_sign = zero(T)

        # iterate over bins
        for i in 1:N_bin

            # randomly sample bin
            bin = rand(rng, 1:N_bin)

            # record correlation bin
            @views @. bootstrap_sample += correlation_bins[:,bin]

            # record sign bin
            bootstrap_sign += sign_bins[bin]
        end

        # calculate final bootstrap sample mean, accounting for sign
        @. bootstrap_sample = bootstrap_sample / bootstrap_sign

        # denoise the bootstrap sample
        iter, err = _hankel_correlation_cleaner!(
            bootstrap_sample, bootstrap_sample, projections!, projection_names,
            maxiter, tol, false, workspace
        )

        # update variances and covariance
        OnlineStats.fit!(bootstrap_cov_tracker, bootstrap_sample)
    end

    # calculate bootstrap error, with the N/(N-1) correction for the bias of the
    # plug-in variance estimate of the mean
    bootstrap_var = var(bootstrap_cov_tracker, corrected = false)
    @. clean_correlations_error = sqrt( N_bootstrap/(N_bootstrap - 1) * bootstrap_var )

    # calculate bootstrap covariance matrix
    bootstrap_cov = nothing
    if covariance
        bootstrap_cov = N_bootstrap/(N_bootstrap - 1) * cov(bootstrap_cov_tracker, corrected = false)
    end

    # if correcting O(1/N) bias
    if bias_corrected
        # calculate mean of bootstrap samples
        bootstrap_mean = mean(bootstrap_cov_tracker)
        # calculate bias corrected estimator
        @. clean_correlations_mean = 2 * clean_correlations_mean - bootstrap_mean
    end

    return bootstrap_cov
end