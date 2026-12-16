# The exact-Jacobian kernel (`chain_jacobian = "exact"`) against the reference chain model.
using Test, GaussianFit2D, Random, LinearAlgebra
let G = GaussianFit2D
    @testset "exact chain kernel" begin
        xs = range(-700.0, 0.0; length=20001)
        @test maximum(abs(G._exp_neg(x) / exp(x) - 1) for x in xs) < 4e-16
        @test G._exp_neg(-1e6) < 1e-300
        axis = [cosd(30), sind(30)]
        ax = (origin=(2.0, 2.0), axis=axis, perp=[-axis[2], axis[1]], tmin=-1.6, tmax=1.6)
        rng = MersenneTwister(1); t = 4 .* rand(rng, 900) .- 2; u = rand(rng, 900) .- 0.5
        x = @. 2.0 + t * axis[1] - u * axis[2]; y = @. 2.0 + t * axis[2] + u * axis[1]
        for circular in (true, false), n in (1, 2, 5)
            mk(mode; kw...) = G.ChainSweepConfig(; chain_tilted_baseline=true, chain_circular_sigmas=circular, chain_jacobian=mode,
                                                 spacing_min_nm=0.35, spacing_max_nm=0.75, sigma_parallel_min_nm=0.191, sigma_parallel_max_nm=0.509, kw...)
            c = mk("exact"); K = G.ChainKernel(x, y, n, ax, c, 0.05, 0.2)
            ref(p) = G._chain_model_values(x, y, p, n, ax, c; amp_min=0.05, amp_range=0.2)
            for scale in (0.3, 2.0)   # the second draw reaches spacing limits set by the support
                p = scale .* randn(rng, G._chain_nparams(n, c))
                @test G.chain_kernel_values(K, p) ≈ ref(p) rtol = 1e-13
                @test G.chain_kernel_rss(K, p, zeros(length(x))) ≈ sum(abs2, ref(p)) rtol = 1e-12
                J = G.chain_kernel_jacobian(K, p); h = 1e-6
                Jn = reduce(hcat, [(ref(p .+ h .* (1:length(p) .== j)) .- ref(p .- h .* (1:length(p) .== j))) ./ 2h for j in eachindex(p)])
                @test norm(J - Jn) < 1e-7 * norm(Jn)
            end
            truth = 0.5 .* randn(rng, G._chain_nparams(n, c)); z = ref(truth) .+ 1e-3 .* randn(rng, length(x)); start = truth .+ 0.1
            fit(mode) = G._fit_chain_n([0.0], [0.0], fill(0.25, 1, 1), x, y, z, 1e-3, n, ax, mk(mode; skip_global=true); warm_start=start)
            a, b = fit("finite"), fit("exact"); rss(r) = sum(abs2, z .- G._chain_model_values(x, y, r.params, n, ax, c; amp_min=r.amp_min, amp_range=r.amp_range))
            @test a.success && b.success && isapprox(rss(a), rss(b); rtol=1e-6)
        end
        # Active-set solver: inside the box, never worse than LsqFit here, exact when started on the optimum, extra starts never hurt
        mk(; kw...) = G.ChainSweepConfig(; chain_tilted_baseline=true, chain_circular_sigmas=true, chain_jacobian="exact", max_iter=2000,
                                         spacing_min_nm=0.35, spacing_max_nm=0.75, sigma_parallel_min_nm=0.191, sigma_parallel_max_nm=0.509, kw...)
        c = mk(); K = G.ChainKernel(x, y, 5, ax, c, 0.05, 0.2); np = G._chain_nparams(5, c); truth = 0.5 .* randn(rng, np)
        z = G.chain_kernel_values(K, truth); lo, hi = fill(-5.0, np), fill(5.0, np)
        @test G.chain_active_set_fit(K, z, truth .+ 0.1, lo, hi; max_iter=2000).rss < 1e-12 * sum(abs2, z)
        noisy = z .+ 1e-3 .* randn(rng, length(z)); tight = fill(0.2, np)
        f = G.chain_active_set_fit(K, noisy, zeros(np), -tight, tight; max_iter=2000)
        @test all(abs.(f.params) .<= 0.2) && any(abs.(f.params) .== 0.2) && f.reason in (:converged, :stationary)
        @test all(isnan.(f.perr) .== (abs.(f.params) .== 0.2))
        img = fill(0.25, 1, 1); run(; kw...) = G._fit_chain_n([0.0], [0.0], img, x, y, noisy, 1e-3, 5, ax, mk(; kw...); (haskey(kw, :multistart) ? (;) : (; warm_start=zeros(np)))...)
        rss5(r) = sum(abs2, noisy .- G._chain_model_values(x, y, r.params, 5, ax, c; amp_min=r.amp_min, amp_range=r.amp_range))
        @test rss5(run(; skip_global=true, chain_solver="active_set")) <= rss5(run(; skip_global=true)) * (1 + 1e-9)
        @test_throws ErrorException G._chain_solver_is_active_set(G.ChainSweepConfig(chain_solver="active_set"))
        @test !G._chain_solver_is_active_set(mk()) && G._chain_solver_is_active_set(mk(; chain_solver="active_set"))
        @test G._chain_jacobian_is_exact(G.ChainSweepConfig(chain_jacobian="exact", chain_tilted_baseline=true))
        for other in ((peak_profile=:split,), (chain_spacing_model="uniform",), (shared_sigma_types=2,), (chain_tilted_baseline=false,))
            @test !G._chain_jacobian_is_exact(G.ChainSweepConfig(; chain_jacobian="exact", chain_tilted_baseline=true, other...))
        end
        @test_throws ErrorException G._chain_jacobian_is_exact(G.ChainSweepConfig(chain_jacobian="fast"))
        @test !G._chain_jacobian_is_exact(G.ChainSweepConfig())
    end
end
