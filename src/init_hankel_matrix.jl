# Size N of the (N×N) Hankel matrix holding Lτp1 = 2N-1 correlation values.
# An even-length input would silently drop the last point, so it is rejected.
function hankel_size(Lτp1::Int)

    isodd(Lτp1) || throw(ArgumentError(
        "length(correlations) = $Lτp1 must be odd, i.e. Lτ = β/Δτ must be even"
    ))

    return (Lτp1 + 1) ÷ 2
end


@doc raw"""
    init_hankel_matrix(
        correlations::AbstractVector{T}
    ) where {T<:AbstractFloat}

Allocate, initialize and return the Hankel matrix based on the vector of `correlations`.
"""
function init_hankel_matrix(
    correlations::AbstractVector{T}
) where {T<:AbstractFloat}

    # size of the (N×N) Hankel matrix, checking that the input length is odd
    Lτo2p1 = hankel_size(length(correlations))

    # allocate hankel matrix
    H = zeros(T, Lτo2p1, Lτo2p1)

    # initialize hankel matrix
    init_hankel_matrix!(H, correlations)

    return H
end

@doc raw"""
    init_hankel_matrix!(
        H::AbstractMatrix{T},
        correlations::AbstractVector{T}
    ) where {T<:AbstractFloat}

Initialize the Hankel matrix `H` in-place based on the vector of `correlations`.
"""
function init_hankel_matrix!(
    H::AbstractMatrix{T},
    correlations::AbstractVector{T}
) where {T<:AbstractFloat}

    # iterate over columns of Hankel matrix
    @simd for j in axes(H,2)
        # iterate over rows of Hankel matrix
        for i in axes(H,1)
            H[i,j] = correlations[i+j-1]
        end
    end

    return nothing
end