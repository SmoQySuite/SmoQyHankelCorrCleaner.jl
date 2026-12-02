@testitem "Test bootstrap_hankel_correlation_cleaner()" begin

    using Statistics
    using Random
    Random.seed!(1234)

    # single-site hubbard model green's function
    function eval_Ghub(τ, β, U, μ)

        Zhub = exp(-β*U/4) + 2*exp(β*(U/4+μ)) + exp(-β*(U/4-2*μ))
        Gτ = exp(τ*U/2 + τ*μ - β*U/4) + exp(-τ*U/2 + τ*μ + β*U/4 + β*μ)
        Gτ = Gτ / Zhub
        return Gτ
    end
    
    # calculate single-site hubbard model greens function
    U  = 5.00
    μ  = 2.50
    β  = 5.00
    Δτ = 0.05
    τ  = collect(range(start = 0.0, stop = β, step = Δτ))
    Lτ = length(τ)
    G_exact = eval_Ghub.(τ, β, U, μ)

    # generate synthetic noisy binned greens function data
    N_bins = 32
    G_binned = hcat((G_exact for b in 1:N_bins)...) + 0.01 * randn(Lτ, N_bins)
    @views G_binned[1,:] .+= 0.002 .* randn(N_bins)
    @views @. G_binned[end,:] = 1 - G_binned[1,:] # enforce sum rule G(τ=0) + G(τ=β) = 1

    # get mean of noisy binned greens function data
    G_mean = mean(G_binned, dims=2)

    # perform jackknife correlation cleaning
    G_clean_mean, G_clean_err, G_cov = bootstrap_hankel_correlation_cleaner(
        G_binned;
        sign_bins = ones(N_bins),
        N_bootstrap = N_bins,
        maxiter = 100,
        tol = 1e-3,
        positive_curvature = true,
        fermionic = true,
        symmetric = false,
        covariance = true
    )

    # make sure sum rule still statisfied
    @test G_clean_mean[1] + G_clean_mean[end] ≈ 1.0

    # check that the curvature is non-negative. The fermionic projection is applied last in
    # each Dykstra sweep, so the sum rule is exact but curvature only holds to within the
    # convergence tolerance (tol = 1e-3 above)
    @test all(g -> g > -1e-3, diff(diff(G_clean_mean)))

    # check that the error is reduced
    G_clean_err = sum((G_clean_mean[i]-G_exact[i])^2 for i in eachindex(G_clean_mean))
    G_noisy_err = sum((G_mean[i]-G_exact[i])^2 for i in eachindex(G_mean))
    @test G_noisy_err > G_clean_err
end

@testitem "Test bootstrap_hankel_correlation_cleaner() covariance, Float32 and argument checks" begin

    using Random
    using LinearAlgebra
    Random.seed!(1234)
    bins = 0.5 .+ 0.01 .* randn(21, 8)

    # covariance = true returns the covariance matrix, whose diagonal is the squared error
    G_mean, G_err, G_cov = bootstrap_hankel_correlation_cleaner(bins; maxiter = 20, tol = 1e-3, covariance = true)
    @test G_cov isa AbstractMatrix
    @test size(G_cov) == (21, 21)
    @test sqrt.(diag(G_cov)) ≈ G_err

    # Float32 bins work with the default tol
    G_mean32, G_err32 = bootstrap_hankel_correlation_cleaner(Float32.(bins); maxiter = 20)
    @test eltype(G_mean32) == Float32

    # the bootstrap error needs at least two bootstrap samples
    @test_throws ArgumentError bootstrap_hankel_correlation_cleaner(bins; N_bootstrap = 1, maxiter = 20, tol = 1e-3)
end
