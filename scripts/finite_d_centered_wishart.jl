#!/usr/bin/env julia

using LinearAlgebra
using Random
using Statistics

const D = 20
const DELTAS = [0.1, 1.0, 10.0]
const NSAMPLES = parse(Int, get(ENV, "NSAMPLES", "20000"))
const SEED = 20260719
const ROOT = normpath(joinpath(@__DIR__, ".."))

"""Dimensionless killed label operator for an actual centered covariance spectrum.

The eigenvalues are those of C = Z*Z'/L, with Z of size d x (L-1).  After
factoring out gamma^2, the pairwise angular rate is

    r_ij = (4/L) lambda_i lambda_j / (lambda_i-lambda_j)^2,

and the killing rate is lambda_i.
"""
function killed_operator(lambda::AbstractVector{<:Real}, L::Int)
    d = length(lambda)
    H = zeros(Float64, d, d)
    prefactor = 4.0 / L
    @inbounds for j in 2:d, i in 1:j-1
        gap = Float64(lambda[j] - lambda[i])
        rate = prefactor * Float64(lambda[i]) * Float64(lambda[j]) / gap^2
        H[i,i] += rate
        H[j,j] += rate
        H[i,j] = -rate
        H[j,i] = -rate
    end
    @inbounds for i in eachindex(lambda)
        H[i,i] += Float64(lambda[i])
    end
    Symmetric(H)
end

function one_sample(rng::AbstractRNG, d::Int, L::Int)
    n = L - 1
    Z = randn(rng, d, n)
    lambda = eigvals!(Symmetric((Z * Z') / L))
    H = killed_operator(lambda, L)
    one = ones(d)
    u = cholesky(H; check=true) \ one
    theta = dot(one, u) / d

    ev = eigen(H)
    overlaps = vec(ev.vectors' * (one / sqrt(d)))
    theta_spectral = sum(overlaps.^2 ./ ev.values)
    return theta, theta_spectral, ev.values[1], lambda[1], mean(lambda)
end

quantile_sorted(x, p) = x[clamp(ceil(Int, p * length(x)), 1, length(x))]

function summarize_case(rng, d, delta, nsamples)
    Lf = d * (1 + delta)
    L = round(Int, Lf)
    isapprox(L, Lf; atol=1e-10) || error("L is not integral for d=$d, delta=$delta")
    theta = Vector{Float64}(undef, nsamples)
    theta_sp = similar(theta)
    slowest = similar(theta)
    lambda_min = similar(theta)
    trace_mean = similar(theta)
    @inbounds for s in 1:nsamples
        theta[s], theta_sp[s], slowest[s], lambda_min[s], trace_mean[s] =
            one_sample(rng, d, L)
    end
    sorttheta = sort(theta)
    stderr = std(theta) / sqrt(nsamples)
    spectral_rel = maximum(abs.(theta .- theta_sp) ./ theta_sp)
    return (
        d=d, L=L, n=L-1, delta_draft=delta,
        delta_frac=1-d/L, q_naive=d/L, q_centered=d/(L-1),
        rectangularity=L-1-d, covariance_scale=(L-1)/L,
        nsamples=nsamples,
        theta_mean=mean(theta), theta_stderr=stderr,
        theta_median=median(theta),
        theta_q05=quantile_sorted(sorttheta, 0.05),
        theta_q95=quantile_sorted(sorttheta, 0.95),
        theta_q99=quantile_sorted(sorttheta, 0.99),
        theta_q999=quantile_sorted(sorttheta, 0.999),
        theta_max=maximum(theta),
        theta_sd=std(theta),
        mean_slowest_rate=mean(slowest), median_slowest_rate=median(slowest),
        mean_lambda_min=mean(lambda_min), median_lambda_min=median(lambda_min),
        mean_eigenvalue=mean(trace_mean),
        max_spectral_relative_error=spectral_rel,
    )
end

rng = MersenneTwister(SEED)
rows = [summarize_case(rng, D, delta, NSAMPLES) for delta in DELTAS]

outpath = joinpath(ROOT, "outputs", "finite_d20_centered_wishart.csv")
open(outpath, "w") do io
    names = propertynames(first(rows))
    println(io, join(string.(names), ','))
    for row in rows
        println(io, join((getproperty(row, name) for name in names), ','))
    end
end

println("Finite-d centered-Wishart killed-operator calculation")
println("d=$D, samples/case=$NSAMPLES, seed=$SEED")
for row in rows
    println()
    println("delta=$(row.delta_draft), L=$(row.L), n=L-1=$(row.n), centered rectangularity=$(row.rectangularity)")
    println("  q=d/L=$(row.q_naive), q_centered=d/(L-1)=$(row.q_centered)")
    println("  Theta=$(row.theta_mean) +/- $(row.theta_stderr) (MC s.e.)")
    println("  median=$(row.theta_median), 90% interval=[$(row.theta_q05), $(row.theta_q95)]")
    println("  q99=$(row.theta_q99), q99.9=$(row.theta_q999), max=$(row.theta_max)")
    println("  mean slowest killed rate=$(row.mean_slowest_rate)")
    println("  mean lambda_min=$(row.mean_lambda_min), mean eigenvalue=$(row.mean_eigenvalue)")
end
println("\nWrote $outpath")
