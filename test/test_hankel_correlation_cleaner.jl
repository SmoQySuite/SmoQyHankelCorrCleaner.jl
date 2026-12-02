@testitem "Test hankel_correlation_cleaner()" begin

    using Random
    Random.seed!(1234)

    # single-site hubbard model green's function
    function eval_Ghub(τ, β, U, μ)

        Zhub = exp(-β*U/4) + 2*exp(β*(U/4+μ)) + exp(-β*(U/4-2*μ))
        Gτ = exp(τ*U/2 + τ*μ - β*U/4) + exp(-τ*U/2 + τ*μ + β*U/4 + β*μ)
        Gτ = Gτ / Zhub
        return Gτ
    end
    
    U  = 5.00
    μ  = 2.50
    β  = 5.00
    Δτ = 0.05
    τ  = collect(range(start = 0.0, stop = β, step = Δτ))
    Lτ = length(τ)
    G_exact = eval_Ghub.(τ, β, U, μ)
    G_noisy = G_exact + 0.01 * randn(Lτ)
    G_noisy[1] = G_exact[1] + 0.002 * randn()
    G_noisy[end] = 1.0 - G_noisy[1] # enforce sum rule G(τ=0) + G(τ=β) = 1.0
    G_clean, iter, err = hankel_correlation_cleaner(
        G_noisy;
        maxiter = 100,
        tol = 1e-3,
        end_points = (G_noisy[1], G_noisy[end]),
        positive_curvature = true,
        symmetric = false,
        verbose = false
    )

    # test that the endpoint did not change
    @test G_clean[1]   == G_noisy[1]
    @test G_clean[end] == G_noisy[end]

    # check that the curvature is non-negative. The end point projection is applied last in
    # each Dykstra sweep, so the end points are exact but curvature only holds to within the
    # convergence tolerance (tol = 1e-3 above)
    @test all(g -> g > -1e-3, diff(diff(G_clean)))

    # check that the error is reduced
    G_clean_err = sum((G_clean[i]-G_exact[i])^2 for i in eachindex(G_clean))
    G_noisy_err = sum((G_noisy[i]-G_exact[i])^2 for i in eachindex(G_noisy))
    @test G_noisy_err > G_clean_err
end

@testitem "Test hankel_correlation_cleaner() PSD constraints" begin

    using LinearAlgebra
    using Random
    import SmoQyHankelCorrCleaner: init_hankel_matrix

    # single-site hubbard model green's function
    function eval_Ghub(τ, β, U, μ)

        Zhub = exp(-β*U/4) + 2*exp(β*(U/4+μ)) + exp(-β*(U/4-2*μ))
        Gτ = exp(τ*U/2 + τ*μ - β*U/4) + exp(-τ*U/2 + τ*μ + β*U/4 + β*μ)
        Gτ = Gτ / Zhub
        return Gτ
    end

    Random.seed!(1234)
    U  = 5.00
    μ  = 2.50
    β  = 5.00
    Δτ = 0.10
    τ  = collect(range(start = 0.0, stop = β, step = Δτ))
    G_exact = eval_Ghub.(τ, β, U, μ)
    G_noisy = G_exact + 0.01 * randn(length(τ))
    G_clean, iter, err = hankel_correlation_cleaner(
        G_noisy;
        maxiter = 5000,
        tol = 1e-8,
        end_points = (G_noisy[1], G_noisy[end]),
        positive_curvature = false,
        symmetric = false,
        verbose = false
    )
    @test err < 1e-8

    # both the full Hankel matrix H[i,j] = G(τ[i+j-1]) and the shifted Hankel matrix
    # H′[i,j] = G(τ[i+j]), obtained by dropping the first column and last row of H,
    # must be positive semidefinite
    H = init_hankel_matrix(G_clean)
    H′ = H[1:end-1, 2:end]
    @test minimum(eigvals(Symmetric(H)))  > -1e-8
    @test minimum(eigvals(Symmetric(H′))) > -1e-8

    # for reference, the noisy input violates both constraints
    H_noisy = init_hankel_matrix(G_noisy)
    @test minimum(eigvals(Symmetric(H_noisy[1:end-1, 2:end]))) < -1e-4
end


@testitem "Test project_positive_curvature!() is an exact Frobenius projection" begin

    using Random
    import SmoQyHankelCorrCleaner: project_positive_curvature!, antidiagonal_average, JuMP, HiGHS

    # brute-force projection: optimize over all N² entries of X directly
    function brute_force_projection(H)
        N = size(H, 1)
        L = 2N - 1
        model = JuMP.Model(HiGHS.Optimizer)
        JuMP.set_silent(model)
        JuMP.@variable(model, X[1:N, 1:N])
        avg(l) = sum(X[i, l-i+1] for i in max(1, l-N+1):min(N, l)) / min(l, L-l+1)
        JuMP.@constraint(model, [l in 2:L-1], avg(l+1) + avg(l-1) - 2avg(l) ≥ 0)
        JuMP.@objective(model, Min, sum((X[i, j] - H[i, j])^2 for i in 1:N, j in 1:N))
        JuMP.optimize!(model)
        return JuMP.value.(X)
    end

    Random.seed!(3)
    N = 6
    H = randn(N, N) # deliberately not Hankel, as happens during Dykstra iterations
    H_proj = copy(H)
    project_positive_curvature!(H_proj)
    @test maximum(abs, H_proj - brute_force_projection(H)) < 1e-5

    # the result satisfies the constraint
    a = [antidiagonal_average(H_proj, l) for l in 1:2N-1]
    @test all(≥(-1e-9), diff(diff(a)))
end


@testitem "Test hankel_correlation_cleaner() with symmetric = true" begin

    using Random
    import SmoQyHankelCorrCleaner: project_symmetrized!, antidiagonal_average

    # the symmetrization projection is idempotent and symmetrizes anti-diagonal averages
    Random.seed!(5)
    N = 7
    H = randn(N, N)
    project_symmetrized!(H)
    a = [antidiagonal_average(H, l) for l in 1:2N-1]
    @test a ≈ reverse(a)
    H2 = copy(H)
    project_symmetrized!(H2)
    @test H2 ≈ H

    # particle-hole symmetric single-site Hubbard model: G(τ) = G(β-τ)
    function eval_Ghub(τ, β, U, μ)
        Zhub = exp(-β*U/4) + 2*exp(β*(U/4+μ)) + exp(-β*(U/4-2*μ))
        Gτ = exp(τ*U/2 + τ*μ - β*U/4) + exp(-τ*U/2 + τ*μ + β*U/4 + β*μ)
        return Gτ / Zhub
    end
    β  = 5.00
    τ  = collect(range(start = 0.0, stop = β, step = 0.05))
    G_exact = eval_Ghub.(τ, β, 5.0, 0.0)
    G_noisy = G_exact + 0.01 * randn(length(τ))
    G_noisy[1] = G_exact[1] + 0.002 * randn()
    G_noisy[end] = G_noisy[1]
    G_clean, iter, err = hankel_correlation_cleaner(
        G_noisy;
        maxiter = 100,
        tol = 1e-3,
        end_points = (G_noisy[1], G_noisy[end]),
        positive_curvature = true,
        symmetric = true
    )
    @test G_clean ≈ reverse(G_clean) atol = 1e-3
    @test sum(abs2, G_clean - G_exact) < sum(abs2, G_noisy - G_exact)
end


@testitem "Test even-length input is rejected" begin
    @test_throws ArgumentError hankel_correlation_cleaner(rand(10); maxiter = 10, tol = 1e-3)
end


@testitem "Test hankel_correlation_cleaner() keyword paths" begin

    using Random
    import SmoQyHankelCorrCleaner: project_fermionic!

    # the fermionic projection enforces C(0) + C(β) = 1
    H = [0.3 0.0; 0.0 0.6]
    project_fermionic!(H)
    @test H[1, 1] + H[end, end] ≈ 1.0

    # particle-hole symmetric single-site Hubbard model, so fermionic and symmetric both hold
    function eval_Ghub(τ, β, U, μ)
        Zhub = exp(-β*U/4) + 2*exp(β*(U/4+μ)) + exp(-β*(U/4-2*μ))
        Gτ = exp(τ*U/2 + τ*μ - β*U/4) + exp(-τ*U/2 + τ*μ + β*U/4 + β*μ)
        return Gτ / Zhub
    end
    Random.seed!(7)
    β  = 4.00
    τ  = collect(range(start = 0.0, stop = β, step = 0.2))
    G_exact = eval_Ghub.(τ, β, 4.0, 0.0)
    G_noisy = G_exact + 0.01 * randn(length(τ))

    clean(; kw...) = hankel_correlation_cleaner(G_noisy; maxiter = 200, tol = 1e-6, kw...)

    # every keyword path runs and returns a vector of the right length
    for kw in (
        (;),
        (; end_points = (G_exact[1], G_exact[end])),
        (; fermionic = true),
        (; symmetric = true),
        (; fermionic = true, symmetric = true),
        (; positive_curvature = true),
    )
        G_clean, iter, err = clean(; kw...)
        @test length(G_clean) == length(G_noisy)
        @test all(isfinite, G_clean)
    end

    # verbose = true runs, printing to a redirected stdout
    redirect_stdout(devnull) do
        G_clean, iter, err = clean(; verbose = true)
        @test all(isfinite, G_clean)
    end

    # the end point / fermionic projection is applied last, so it holds exactly on the
    # output even when Dykstra stops early (maxiter = 5)
    G_clean, _, _ = clean(; fermionic = true, maxiter = 5)
    @test G_clean[1] + G_clean[end] ≈ 1.0

    G_clean, _, _ = clean(; end_points = (0.4, 0.6), maxiter = 5)
    @test G_clean[1]   == 0.4
    @test G_clean[end] == 0.6

    # fermionic + symmetric pins both end points to 1/2
    G_clean, _, _ = clean(; fermionic = true, symmetric = true, maxiter = 5)
    @test G_clean[1]   == 0.5
    @test G_clean[end] == 0.5

    # symmetric with unequal end points has no solution
    @test_throws ArgumentError clean(; symmetric = true, end_points = (0.4, 0.6))
    G_clean, _, _ = clean(; symmetric = true, end_points = (0.5, 0.5))
    @test G_clean[1] == G_clean[end] == 0.5

    # user-supplied end_points that conflict with fermionic + symmetric are overridden with a warning
    @test_logs (:warn,) clean(; fermionic = true, symmetric = true, end_points = (1.0, 0.0))
    @test_logs clean(; fermionic = true, symmetric = true, end_points = (0.5, 0.5))
end


@testitem "Test reused PositiveCurvatureModel and Float32 input" begin

    using Random
    import SmoQyHankelCorrCleaner: project_positive_curvature!, PositiveCurvatureModel

    # reusing one model across several projections matches building a fresh model each time
    Random.seed!(11)
    N = 6
    pcm = PositiveCurvatureModel(Float64, N)
    for _ in 1:3
        H = randn(N, N)
        H_fresh, H_reused = copy(H), copy(H)
        project_positive_curvature!(H_fresh)
        project_positive_curvature!(H_reused, pcm)
        @test H_reused ≈ H_fresh atol = 1e-6
    end

    # a model built for the wrong size is rejected
    @test_throws DimensionMismatch project_positive_curvature!(randn(N+1, N+1), pcm)

    # Float32 input runs through every projection, returning Float32
    G = Float32[exp(-0.5f0*t) + exp(-0.5f0*(4-t)) for t in range(0, 4, length = 21)]
    G_clean, iter, err = hankel_correlation_cleaner(
        G; maxiter = 20, tol = 1f-3, positive_curvature = true, symmetric = true
    )
    @test eltype(G_clean) == Float32
    @test all(isfinite, G_clean)
end
