using Test
using LinearAlgebra
using Random
using Statistics

include(joinpath(@__DIR__, "..", "src", "HardEdgeFK.jl"))
using .HardEdgeFK

@testset "Wishart spectrum" begin
    lambda = sample_wishart_spectrum(24; rng=MersenneTwister(1))
    @test length(lambda) == 24
    @test minimum(lambda) > 0
    @test isapprox(mean(lambda), 1; atol=0.35)
end

@testset "MP quantiles" begin
    lambda = mp_quantile_spectrum(128; q=1.0)
    @test issorted(lambda)
    @test minimum(lambda) > 0
    @test isapprox(mean(lambda), 1; atol=0.03)
end

@testset "Killed operator and spectral weights" begin
    lambda = mp_quantile_spectrum(48; q=1.0)
    H = Matrix(killed_label_operator(lambda))
    @test ishermitian(H)
    @test minimum(eigvals(Symmetric(H))) > 0
    sr = analyze_spectrum(lambda)
    @test all(sr.weights .>= -1e-14)
    @test isapprox(sum(sr.weights), 1; atol=1e-12)
    # The hopping Laplacian kills constants; H*1 is exactly the killing vector.
    @test H * ones(48) ≈ lambda atol=1e-9 rtol=1e-9
end

@testset "Cumulative measure" begin
    sr = SpectrumResult([0.1, 0.2, 0.4], [0.2, 0.3, 0.5])
    grid = [0.05, 0.1, 0.3, 1.0]
    # cumulative_measure is intentionally internal but available by qualification.
    @test HardEdgeFK.cumulative_measure(sr, grid) ≈ [0.0, 0.2, 0.5, 1.0]
end

@testset "Small end-to-end run" begin
    cfg = AnalysisConfig(dimensions=[20, 24], nsamples=3, grid_size=30,
                         b_values=[0.4, 0.7], energy_floor_factor=1.1, seed=7)
    result = run_static_analysis(cfg)
    @test sort(collect(keys(result))) == [20, 24]
    @test all(diff(result[20].aggregate.annealed) .>= -1e-14)
    @test last(result[20].aggregate.annealed) <= 1 + 1e-12
end

@testset "Finite-q continuum operator" begin
    op = continuum_operator(0.8; ngrid=48)
    @test ishermitian(Matrix(op.S))
    @test isapprox(sum(op.weights), 1; atol=1e-14)
    @test minimum(eigvals(op.S)) > 0
    @test op.S * op.sqrtweights ≈ op.lambda .* op.sqrtweights atol=2e-9 rtol=2e-9
end

@testset "Direct and spectral continuum IAT" begin
    r = solve_continuum(0.8; ngrid=56)
    @test r.theta > 1
    @test r.residual < 1e-10
    @test r.spectral_relative_error < 1e-10
    @test r.delta_draft ≈ 0.25
    @test r.delta_frac ≈ 0.2
    times = collect(range(0.0, 40.0; length=4001))
    acf = continuum_acf(0.8, times; ngrid=56)
    integral = (times[2]-times[1]) *
               (0.5acf[1] + sum(@view acf[2:end-1]) + 0.5acf[end])
    @test acf[1] ≈ 1 atol=1e-13
    @test all(diff(acf) .<= 0)
    @test integral ≈ r.theta rtol=2e-5
end

@testset "Continuum asymptotics and clocks" begin
    far = solve_continuum(1/101; ngrid=64)
    @test isapprox(far.theta, 1; atol=0.08)
    near = solve_continuum(1/1.05; ngrid=64)
    @test near.theta > far.theta
    @test isapprox(de_acceptance(2.38), 0.23404639204621747; atol=1e-14)
    @test de_clock_factor(2.38; two_sided=true) ≈
          4/(2.38^2*de_acceptance(2.38))
    @test de_clock_factor(2.38; two_sided=true) ≈
          2de_clock_factor(2.38; two_sided=false)
end


@testset "Dimension-scaled stretch clock" begin
    rho = 1.0
    @test sm_scaled_acceptance(rho) ≈ 0.6745821631837152 atol=2e-14
    @test sm_scaled_mobility(rho) ≈ 0.17384897256448026 atol=2e-14
    @test sm_scaled_clock_factor(rho; two_sided=false) ≈
        inv(sm_scaled_mobility(rho))
    @test sm_scaled_clock_factor(rho; two_sided=true) ≈
        2inv(sm_scaled_mobility(rho))
    @test sm_scaled_acceptance(1e-5) ≈ 1 rtol=1e-5
    @test sm_scaled_mobility(1e-5) ≈ 1e-10 / 3 rtol=1e-5
    @test_throws ArgumentError sm_scaled_mobility(0.0)
end

include(joinpath(@__DIR__, "test_dynamic_hard_edge_fk.jl"))
include(joinpath(@__DIR__, "test_gaussian_mean.jl"))
include(joinpath(@__DIR__, "test_bimodal.jl"))
include(joinpath(@__DIR__, "test_rosenbrock.jl"))
include(joinpath(@__DIR__, "test_figure3.jl"))
