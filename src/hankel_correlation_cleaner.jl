@doc raw"""
    hankel_correlation_cleaner(
        noisy_correlations::AbstractVector{T};
        # KEYWORD ARGUMENTS
        maxiter::Int,
        tol::T,
        fermionic::Bool = false,
        symmetric::Bool = false,
        end_points::Union{Tuple{T,T}, Nothing} = nothing,
        positive_curvature::Bool = false,
    ) where {T<:AbstractFloat}

Denoise imaginary-time correlation data using the Hankel projection method.
Returns the tuple `(clean_correlations iter, err)` where `clean_correlation` is a vector of the cleaned correlations,
`iter` is the number of iterations and `err` is the final error.

Assumes the imaginary-time correlation function is defined as
``C_A(\tau_l) = +\langle \hat{A}(\tau)^\dagger(\tau) \hat{A}^{\phantom\dagger}(0) \rangle \ge 0``
defined on a regular imaginary-time grid ``\tau = l \ cdot(\beta/L)`` for ``l = 0, 1, \dots, L`` where ``L``
is even, such that ``\tau_0 = 0`` and ``\tau_L = \beta``.

# Arguments

- `noisy_correlations::AbstractVector{T}`: Vector of imaginary time correlation data to be cleaned. Its length must be odd.

# Keyword Arguments

- `maxiter::Int`: Maximum number of iterations used in Dykstra's algorithm.
- `tol::T`: Tolerance threshold used in Dykstra's algorithm.
- `fermionic::Bool = false`: Specifies whether the correlation function is known to be fermionic, obeying
  the ``C_A(\tau = 0) + C_A(\tau = \beta) = 1`` boundary condition. A projection enforcing this constraint is then applied.
- `symmetric::Bool = false`: If the correlation function ``C_A(\tau)`` is symmetric about ``\tau = \beta/2``.
  If so, a projection enforcing this constraint is applied.
- `end_points::Union{Tuple{T,T}, Nothing} = nothing`: Optionally specify fixed endpoint ``(C_A(\tau = 0), C_A(\tau = \beta))`` for the
  correlation function in imaginary-time. If specified, then a projection enforcing this constraint is applied.
- `positive_curvature::Bool = false`: Whether to apply a projection enforcing that the second finite-difference of ``C_A(\tau_l)`` remain strictly positive.
- `verbose::Bool = false`: Whether to print statements tracking the convergence of the denoising process.
"""
function hankel_correlation_cleaner(
    noisy_correlations::AbstractVector{T};
    # KEYWORD ARGUMENTS
    maxiter::Int,
    tol::T,
    fermionic::Bool = false,
    symmetric::Bool = false,
    end_points::Union{Tuple{T,T}, Nothing} = nothing,
    positive_curvature::Bool = false,
    verbose::Bool = false
) where {T<:AbstractFloat}

    clean_correlations = zero(noisy_correlations)
    iter, err = hankel_correlation_cleaner!(
        clean_correlations, noisy_correlations,
        maxiter = maxiter,
        tol = tol,
        fermionic = fermionic,
        symmetric = symmetric,
        end_points = end_points,
        positive_curvature = positive_curvature,
        verbose = verbose
    )

    return clean_correlations, iter, err
end


@doc raw"""
    hankel_correlation_cleaner!(
        correlations::AbstractVector{T};
        # KEYWORD ARGUMENTS
        maxiter::Int,
        tol::T,
        fermionic::Bool = false,
        symmetric::Bool = false,
        end_points::Union{Tuple{T,T}, Nothing} = nothing,
        positive_curvature::Bool = false,
        verbose::Bool = false
    ) where {T<:AbstractFloat}

Denoise imaginary-time correlation data stored in ``correlations`` in-place using the Hankel projection method.
Also returns the tuple `(iter, err)` where `iter::Int` is the number of iterations
and `err::T` is the final error.

Refer to [`hankel_correlation_cleaner`](@ref) for more information.
"""
function hankel_correlation_cleaner!(
    correlations::AbstractVector{T};
    # KEYWORD ARGUMENTS
    maxiter::Int,
    tol::T,
    fermionic::Bool = false,
    symmetric::Bool = false,
    end_points::Union{Tuple{T,T}, Nothing} = nothing,
    positive_curvature::Bool = false,
    verbose::Bool = false
) where {T<:AbstractFloat}

    return hankel_correlation_cleaner!(
        correlations, correlations,
        maxiter = maxiter,
        tol = tol,
        fermionic = fermionic,
        symmetric = symmetric,
        end_points = end_points,
        positive_curvature = positive_curvature,
        verbose = verbose
    )
end


@doc raw"""
    hankel_correlation_cleaner!(
        clean_correlations::AbstractVector{T},
        noisy_correlations::AbstractVector{T};
        # KEYWORD ARGUMENTS
        maxiter::Int,
        tol::T,
        fermionic::Bool = false,
        symmetric::Bool = false,
        end_points::Union{Tuple{T,T}, Nothing} = nothing,
        positive_curvature::Bool = false,
        verbose::Bool = false
    ) where {T<:AbstractFloat}

Denoise imaginary-time correlation data using the Hankel projection method stored in `noisy_correlation`
writing the result to `clean_correlation`.
Also returns the tuple `(iter, err)` where `iter::Int` is the number of iterations
and `err::T` is the final error.

Refer to [`hankel_correlation_cleaner`](@ref) for more information.
"""
function hankel_correlation_cleaner!(
    clean_correlations::AbstractVector{T},
    noisy_correlations::AbstractVector{T};
    # KEYWORD ARGUMENTS
    maxiter::Int,
    tol::T,
    fermionic::Bool = false,
    symmetric::Bool = false,
    end_points::Union{Tuple{T,T}, Nothing} = nothing,
    positive_curvature::Bool = false,
    verbose::Bool = false
) where {T<:AbstractFloat}


    # initialize projections
    projections!, projection_names = init_projections(
        fermionic, symmetric, end_points, positive_curvature
    )

    iter, err = _hankel_correlation_cleaner!(
        clean_correlations, noisy_correlations, projections!,
        maxiter, tol, verbose
    )

    return iter, err
end

# apply hankel correlation cleaning
function _hankel_correlation_cleaner!(
    clean_correlations::AbstractVector{T},
    noisy_correlations::AbstractVector{T},
    projections!::Vector{Functions},
    projection_names::Vector{String},
    maxiter::Int,
    tol::T,
    verbose::Bool
) where {T<:AbstractFloat}

    # construct initial Hankel matrix based on correlation data
    H = init_hankel_matrix(noisy_correlations)

    # initialize storage matrices
    A  = zero(H)

    # perform Dykstra's algorithm with given projections
    iter, err = dykstra!(
        H = H,
        projections! = projections!,
        tol = tol,
        maxiter = maxiter,
        verbose = verbose,
        projection_names = projection_names
    )

    # record the cleaned correlations by averaging anti-diagonals
    Lτo2p1 = size(H,1)
    fill!(clean_correlations, 0)
    @simd for j in 1:Lτo2p1
        for i in 1:Lτo2p1
            clean_correlations[i+j-1] += H[i, j]
        end
    end

    # normalize the clean correlations
    @simd for i in 1:Lτo2p1
        clean_correlations[i] /= i
    end
    @simd for j in 2:Lτo2p1
        clean_correlations[Lτo2p1+j-1] /= (Lτo2p1-j+1)
    end

    return iter, err
end


# this function initializes the relevant projections that
# will by applied in Dykstra's algorithm
function init_projections(
    fermionic::Bool,
    symmetric::Bool,
    end_points::Union{Tuple{T,T}, Nothing},
    positive_curvature::Bool,
    verbose::Bool
) where {T<:AbstractFloat}

    # initialize vector to contain projection functions
    projections! = Function[]

    # initialize vector to contain projection names
    projection_names = String[]

    # if fermionic and symmetric, then end_points should be 0.5 at both τ = 0 and τ = 0
    if fermionic && symmetric
        end_points = (T(0.5), T(0.5))
    end

    # if C(0) and C(β) end point values are specified
    if !isnothing(end_points)
        # add projection applying those specified C(0) and C(β) end point values
        proj_endpoints!(H) = project_endpoints!(H, end_points)
        push!(projections!, proj_endpoints!)
        if verbose
            push!(projection_names, "End Point Projection")
        end
    # if fermionic boundary conditions
    elseif fermionic
        # add fermionic projection
        push!(projections!, project_fermionic!)
        if verbose
            push!(projection_names, "Fermionic Projection")
        end
    end

    # initialize shifted PSD projection function. Dropping the first column and last row
    # of H gives the shifted Hankel matrix H′[i,j] = G(τ[i+j]) = G((i+j-1)Δτ), which must
    # also be positive semi-definite.
    proj_psd_shifted!(X) = project_psd!(view(X, 1:size(X,1)-1, 2:size(X,2)), A′)
    push!(projections!, proj_psd_shifted!)
    if verbose
        push!(projection_names, "Shifted PSD Projection")
    end

    # initialize full PSD projection function
    proj_psd_full!(X) = project_psd!(X, A)
    push!(projections!, proj_psd_full!)
    if verbose
        push!(projection_names, "Full PSD Projection")
    end

    # initialize hankel projection function
    push!(projections!, project_hankel!)
    if verbose
        push!(projection_names, "Hankel Projection")
    end

    # initialize positive curvature projection
    if positive_curvature
        # model = define_project_positive_curvature(H, end_points)
        proj_pos_curv!(X) = project_positive_curvature!(X, end_points)
        push!(projections!, proj_pos_curv!)
        if verbose
            push!(projection_names, "Positive Curvature Projection")
        end
    end

    # if correlation function symmetric about τ=β/2
    if symmetric
        # apply Symmetrizing projection
        push!(projections, project_symmetrized!)
        if verbose
            push!(projection_names, "Symmetrizing Projection")
        end
    end

    return projections!
end