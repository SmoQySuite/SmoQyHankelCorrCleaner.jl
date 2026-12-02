@doc raw"""
    jackknife_hankel_correlation_cleaner(
        correlation_bins::AbstractMatrix{T};
        # KEYWORD ARGUMENTS
        sign_bins::AbstractVector{T} = one.(view(correlation_bins, 1, :)),
        covariance::Bool = false,
        bias_corrected::Bool = true,
        maxiter::Int = 1000,
        tol::T = 1e-4,
        fermionic::Bool = false,
        symmetric::Bool = false,
        end_points::Union{Tuple{T,T}, Nothing} = nothing,
        positive_curvature::Bool = false
    ) where {T<:AbstractFloat}

Denoise binned imaginary-time correlation data, propagating the error using the jackknife algorithm.
Returns the mean and error of the denoised imaginary-time correlation data.
If `covariance = true`, then the covariance matrix is also returned.

# Arguments

- `correlation_bins::AbstractMatrix{T}`: Binned imaginary-time correlations where the columns correspond to the bins and the rows to the imaginary time slices.

# Keyword Arguments

- Refer to [`jackknife_hankel_correlation_cleaner!`](@ref).
"""
function jackknife_hankel_correlation_cleaner(
    correlation_bins::AbstractMatrix{T};
    # KEYWORD ARGUMENTS
    sign_bins::AbstractVector{T} = one.(view(correlation_bins, 1, :)),
    covariance::Bool = false,
    bias_corrected::Bool = true,
    maxiter::Int = 1000,
    tol::T = 1e-4,
    fermionic::Bool = false,
    symmetric::Bool = false,
    end_points::Union{Tuple{T,T}, Nothing} = nothing,
    positive_curvature::Bool = false
) where {T<:AbstractFloat}

    clean_correlations_mean = zeros(T, size(correlation_bins,1))
    clean_correlations_error = zeros(T, size(correlation_bins,1))

    covariance_matrix = jackknife_hankel_correlation_cleaner!(
        clean_correlations_mean, clean_correlations_error, correlation_bins,
        sign_bins = sign_bins,
        bias_corrected = bias_corrected,
        maxiter = maxiter,
        tol = tol,
        fermionic = fermionic,
        symmetric = symmetric,
        end_points = end_points,
        positive_curvature = positive_curvature
    )

    if covariance
        vals = (clean_correlations_mean, clean_correlations_error, covariance_matrix)
    else
        vals = (clean_correlations_mean, clean_correlations_error)
    end

    return vals
end


@doc raw"""
    jackknife_hankel_correlation_cleaner!(
        clean_correlations_mean::AbstractVector{T},
        clean_correlations_error::AbstractVector{T},
        correlation_bins::AbstractMatrix{T};
        # KEYWORD ARGUMENTS
        sign_bins::AbstractVector{T} = one.(view(correlation_bins, 1, :)),
        covariance::Bool = false,
        maxiter::Int = 1000,
        tol::T = 1e-4,
        positive_curvature::Bool = false,
        fixed_end_points::Bool = true,
        symmetric::Bool = false
    ) where {T<:AbstractFloat}

Denoise binned imaginary-time correlation data, propagating the error using the jackknife algorithm.
Refer to [`hankel_correlation_cleaner`](@ref) for more information.

# Arguments

- `clean_correlations_mean::AbstractVector{T}`: Vector to contain denoised imaginary time correlations.
- `clean_correlations_error::AbstractVector{T}`: Vector to contain error associated with denoised imaginary time correlations.
- `correlation_bins::AbstractMatrix{T}`: Binned imaginary time correlations where the columns correspond to the bins and the rows to the imaginary time slices.

# Keyword Arguments

- `sign_bins::AbstractVector{T} = ones(eltype(correlation_bins), size(correlation_bins, 2))`: For data generated via a quantum Monte Carlo simulation with a sign problem, the average sign associated with each bin.
- `covariance::Bool = false`: If true, this method also returns the covariance matrix estimate using the jackknife method.
- `bias_correct::Bool`:  If `true`, apply ``\mathcal{O}(1/N)`` bias correction to the reported mean.
- Refer to [`hankel_correlation_cleaner`](@ref) for definitions of other keyword arguments.
"""
function jackknife_hankel_correlation_cleaner!(
    clean_correlations_mean::AbstractVector{T},
    clean_correlations_error::AbstractVector{T},
    correlation_bins::AbstractMatrix{T};
    # KEYWORD ARGUMENTS
    sign_bins::AbstractVector{T} = one.(view(correlation_bins, 1, :)),
    covariance::Bool = false,
    bias_corrected::Bool = true,
    maxiter::Int = 1000,
    tol::T = 1e-4,
    fermionic::Bool = false,
    symmetric::Bool = false,
    end_points::Union{Tuple{T,T}, Nothing} = nothing,
    positive_curvature::Bool = false
) where {T<:AbstractFloat}

    # get length of imaginary time axis plus one and number of samples
    (Lτp1, N) = size(correlation_bins)

    # calculate mean correlations
    mean_correlations = zeros(T, Lτp1)
    mean!(mean_correlations, correlation_bins)

    # calculate the average sign
    mean_sign = mean(sign_bins)

    # to contain jackknife samples
    jackknife_samples = zero(correlation_bins)

    # construct jackknife samples
    for i in axes(correlation_bins, 2)
        # calculate the jackknife sign by updating the mean sign to reflect removing the
        # average sign associated with the i'th bin
        jackknife_sign = mean_sign + (mean_sign - sign_bins[i])/(N-1)
        # calculate the i'th jackknife sample by updating the mean with respect to removing the i'th bin
        correlation_sample = @view correlation_bins[:,i]
        jackknife_sample = @view jackknife_samples[:,i]
        @. jackknife_sample = (mean_correlations + (mean_correlations - correlation_sample)/(N-1)) / jackknife_sign
    end

    # initialize projections
    projections!, projection_names = _init_projections(
        fermionic, symmetric, end_points, positive_curvature
    )

    # denoise mean of binned data
    @. clean_correlations_mean = mean_correlations / mean_sign
    iter, err = _hankel_correlation_cleaner!(
        clean_correlations_mean, clean_correlations_mean, projections!, projection_names,
        maxiter, tol, false
    )

    # iterate over jackknife samples
    for i in axes(jackknife_samples, 2)
        # retrieve the current jackknife sample
        jackknife_sample = @view jackknife_samples[:, i]
        # denoise the current jackknife sample
        iter, err = _hankel_correlation_cleaner!(
            jackknife_sample, jackknife_sample, projections!, projection_names,
            maxiter, tol, false
        )
    end
    clean_jackknife_samples = jackknife_samples

    # calculate mean of jackknife correlations
    clean_jackknife_correlations_mean = mean_correlations
    mean!(clean_jackknife_correlations_mean, clean_jackknife_samples)

    # calculate the jackknife error
    for l in eachindex(clean_jackknife_samples)
        jackknife_samples_l = @view jackknife_samples[l,:]
        clean_correlations_error[l] = sqrt((N-1)*varm(jackknife_samples_l, clean_jackknife_correlations_mean[l], corrected = false))
    end

    # calculate the full covariance matrix
    jackknife_cov = nothing
    if covariance
        jackknife_cov = (N-1) * cov(clean_jackknife_samples, dims = 2, corrected = false)
    end

    # correct O(1/N) bias
    if bias_corrected
        @. clean_correlations_mean = N * clean_correlations_mean - (N-1) * clean_jackknife_correlations_mean
    end

    return jackknife_cov
end