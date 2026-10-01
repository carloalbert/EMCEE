using Test, LinearAlgebra, Random, Statistics
include(joinpath(@__DIR__, "..", "src", "HardEdgeFK.jl"))
using .HardEdgeFK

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



include("test_gaussian_mean.jl")
include("test_bimodal.jl")
include("test_rosenbrock.jl")
