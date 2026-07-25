using Test
using LinearAlgebra
using Random

include(joinpath(@__DIR__, "..", "scripts", "simulate_dynamic_hard_edge_fk.jl"))

@testset "Dynamic hard-edge FK" begin
    @testset "Wishart log-density gradient" begin
        d, L = 5, 8
        alpha = 0.5 * (L - d - 2)
        u = log.([0.04, 0.15, 0.45, 0.9, 1.8])
        grad = zeros(d)
        lambda = zeros(d)
        logtarget_gradient!(grad, lambda, u, L, alpha)
        h = 1e-6
        for i in eachindex(u)
            up = copy(u); up[i] += h
            um = copy(u); um[i] -= h
            lp = logtarget_gradient!(zeros(d), zeros(d), up, L, alpha)
            lm = logtarget_gradient!(zeros(d), zeros(d), um, L, alpha)
            @test grad[i] ≈ (lp - lm) / (2h) rtol=2e-7 atol=2e-8
        end
    end

    @testset "Hopping conserves mass without killing" begin
        lambda = [0.03, 0.2, 0.7, 1.6]
        H = Matrix(killed_hamiltonian(lambda, 7))
        mixing = H - Diagonal(lambda)
        @test mixing * ones(4) ≈ zeros(4) atol=2e-14
        @test eigmin(Symmetric(mixing)) > -2e-14
    end

    @testset "Linear solve equals spectral FK integral" begin
        lambda = [0.025, 0.11, 0.42, 0.95, 1.7]
        L = 9
        H = killed_hamiltonian(lambda, L)
        decomp = eigen(H)
        one = ones(length(lambda))
        coeff = decomp.vectors' * one
        theta_spectral = sum(abs2.(coeff) ./ decomp.values) / length(lambda)
        @test static_theta(lambda, L) ≈ theta_spectral rtol=2e-13
    end

    @testset "Exact Wishart initialization" begin
        rng = MersenneTwister(42)
        d, L = 6, 11
        traces = [mean(initial_spectrum(rng, d, L)) for _ in 1:1500]
        @test mean(traces) ≈ (L - 1) / L atol=0.012
    end
end
