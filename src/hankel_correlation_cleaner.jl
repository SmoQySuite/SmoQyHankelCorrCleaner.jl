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
        verbose::Bool = false
    ) where {T<:AbstractFloat}

Denoise imaginary-time correlation data using the Hankel projection method.
Returns the tuple `(clean_correlations, iter, err)` where `clean_correlations` is a vector of the cleaned correlations,
`iter` is the number of iterations and `err` is the final error.

Assumes the imaginary-time correlation function is defined as
``C_A(\tau_l) = +\langle \hat{A}^\dagger(\tau) \hat{A}^{\phantom\dagger}(0) \rangle \ge 0``
defined on a regular imaginary-time grid ``\tau = l \cdot (\beta/L)`` for ``l = 0, 1, \dots, L`` where ``L``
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
  The end point (or fermionic) projection is applied last in each Dykstra iteration, so the returned correlations
  satisfy it exactly. If `symmetric = true` (and `fermionic = false`), the two end points must be equal, otherwise an
  `ArgumentError` is thrown. If `fermionic = true` and `symmetric = true`, the end points are set to `(0.5, 0.5)`,
  with a warning if different values were supplied.
- `positive_curvature::Bool = false`: Whether to apply a projection enforcing that the second finite-difference of ``C_A(\tau_l)`` remain non-negative.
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

Denoise the imaginary-time correlation data stored in `noisy_correlations` using the Hankel projection method,
writing the result to `clean_correlations`.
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

    # size of Hankel matrix, checking that the input length is odd
    N = hankel_size(length(noisy_correlations))

    # initialize projections
    projections!, projection_names = _init_projections(
        T, N, fermionic, symmetric, end_points, positive_curvature
    )

    # allocate work arrays
    workspace = _init_workspace(T, N, length(projections!))

    iter, err = _hankel_correlation_cleaner!(
        clean_correlations, noisy_correlations, projections!, projection_names,
        maxiter, tol, verbose, workspace
    )

    return iter, err
end


# Allocate the Hankel matrix H and the work arrays (H0, P0, Ps) used by dykstra!,
# so they can be reused across repeated calls to _hankel_correlation_cleaner!
function _init_workspace(::Type{T}, N::Int, N_projections::Int) where {T<:AbstractFloat}

    H  = zeros(T, N, N)
    H0 = zeros(T, N, N)
    P0 = zeros(T, N, N)
    Ps = zeros(T, N, N, N_projections)

    return (; H, H0, P0, Ps)
end


# apply hankel correlation cleaning, using pre-allocated work arrays
function _hankel_correlation_cleaner!(
    clean_correlations::AbstractVector{T},
    noisy_correlations::AbstractVector{T},
    projections!::Vector{Function},
    projection_names::Vector{String},
    maxiter::Int,
    tol::T,
    verbose::Bool,
    workspace::NamedTuple
) where {T<:AbstractFloat}

    (; H, H0, P0, Ps) = workspace
    length(noisy_correlations) == 2*size(H,1)-1 || throw(DimensionMismatch(
        "length(noisy_correlations) = $(length(noisy_correlations)) does not match the $(size(H,1))×$(size(H,1)) workspace"
    ))

    # initialize Hankel matrix based on correlation data
    init_hankel_matrix!(H, noisy_correlations)

    # perform Dykstra's algorithm with given projections
    iter, err = dykstra!(
        H = H,
        projections! = projections!,
        tol = tol,
        maxiter = maxiter,
        H0 = H0,
        P0 = P0,
        Ps = Ps,
        verbose = verbose,
        projection_names = projection_names
    )

    # record the cleaned correlations by averaging anti-diagonals
    Lτo2p1 = size(H,1)
    fill!(clean_correlations, 0)
    for j in 1:Lτo2p1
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
function _init_projections(
    ::Type{T},
    N::Int,
    fermionic::Bool,
    symmetric::Bool,
    end_points::Union{Tuple{T,T}, Nothing},
    positive_curvature::Bool
) where {T<:AbstractFloat}

    # initialize vector to contain projection functions
    projections! = Function[]

    # initialize vector to contain projection names (only printed by dykstra! when verbose)
    projection_names = String[]

    # if fermionic and symmetric, then end_points must be 0.5 at both τ = 0 and τ = β
    if fermionic && symmetric
        fermionic_symmetric_end_points = (T(0.5), T(0.5))
        if !isnothing(end_points) && end_points != fermionic_symmetric_end_points
            @warn "fermionic = true and symmetric = true imply end_points = (0.5, 0.5); " *
                  "overriding user-supplied end_points = $end_points"
        end
        end_points = fermionic_symmetric_end_points
    end

    # a symmetric correlation function requires C(0) = C(β), so unequal end points
    # make the intersection of constraint sets empty and Dykstra's algorithm cannot converge
    if symmetric && !isnothing(end_points) && end_points[1] != end_points[2]
        throw(ArgumentError(
            "symmetric = true requires C(0) = C(β), but end_points = $end_points"
        ))
    end

    # initialize shifted PSD projection function. Dropping the first column and last row
    # of H gives the shifted Hankel matrix H′[i,j] = G(τ[i+j]) = G((i+j-1)Δτ), which must
    # also be positive semi-definite.
    proj_psd_shifted!(X) = project_psd!(view(X, 1:size(X,1)-1, 2:size(X,2)))
    push!(projections!, proj_psd_shifted!)
    push!(projection_names, "Shifted PSD Projection")

    # initialize full PSD projection function
    push!(projections!, project_psd!)
    push!(projection_names, "Full PSD Projection")

    # initialize hankel projection function
    push!(projections!, project_hankel!)
    push!(projection_names, "Hankel Projection")

    # initialize positive curvature projection
    if positive_curvature
        # build the QP model once, then reuse it for every projection
        pcm = PositiveCurvatureModel(T, N)
        proj_pos_curv!(X) = project_positive_curvature!(X, pcm)
        push!(projections!, proj_pos_curv!)
        push!(projection_names, "Positive Curvature Projection")
    end

    # if correlation function symmetric about τ=β/2
    if symmetric
        # apply Symmetrizing projection
        push!(projections!, project_symmetrized!)
        push!(projection_names, "Symmetrizing Projection")
    end

    # The end point / fermionic projection is applied last in each Dykstra sweep. H[1,1] and
    # H[end,end] are the only entries on the first and last anti-diagonals, so they map directly
    # onto C(0) and C(β) in the returned correlations, which therefore satisfy this constraint
    # exactly even when Dykstra's algorithm terminates before full convergence.
    
    # if C(0) and C(β) end point values are specified
    if !isnothing(end_points)
        # add projection applying those specified C(0) and C(β) end point values
        proj_endpoints!(H) = project_endpoints!(H, end_points)
        push!(projections!, proj_endpoints!)
        push!(projection_names, "End Point Projection")
    # if fermionic boundary conditions
    elseif fermionic
        # add fermionic projection
        push!(projections!, project_fermionic!)
        push!(projection_names, "Fermionic Projection")
    end

    return projections!, projection_names
end