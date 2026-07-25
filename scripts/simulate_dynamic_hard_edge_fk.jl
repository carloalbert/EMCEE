#!/usr/bin/env julia

using DelimitedFiles
using LinearAlgebra
using Printf
using Random
using Statistics
using Base.Threads

BLAS.set_num_threads(1)

const D = parse(Int, get(ENV, "D", "20"))
const DELTAS = parse.(Float64, split(get(ENV, "DELTAS", "0.05,0.1,0.15,0.2,0.25,0.3,0.5,1.0"), ','))
const NPATHS = parse(Int, get(ENV, "NPATHS", "64"))
const EIG_DT = parse(Float64, get(ENV, "EIG_DT", "0.002"))
const FK_DT = parse(Float64, get(ENV, "FK_DT", "0.02"))
const EIGEN_SPEED = parse(Float64, get(ENV, "EIGEN_SPEED", "1.0"))
const TMAX_FACTOR = parse(Float64, get(ENV, "TMAX_FACTOR", "12.0"))
const TMAX_MIN = parse(Float64, get(ENV, "TMAX_MIN", "30.0"))
const SEED = parse(Int, get(ENV, "SEED", "20260720"))
const ROOT = normpath(joinpath(@__DIR__, ".."))
const OUTDIR = get(ENV, "OUTDIR", joinpath(ROOT, "outputs", "dynamic_hard_edge_fk"))

const EIGEN_STEPS_PER_FK_BLOCK = round(Int, EIGEN_SPEED * FK_DT / EIG_DT)
isapprox(EIGEN_STEPS_PER_FK_BLOCK * EIG_DT, EIGEN_SPEED * FK_DT;
         rtol=1e-12, atol=1e-14) ||
    error("EIGEN_SPEED * FK_DT must be an integer multiple of EIG_DT")

"""Scratch storage for one MALA eigenvalue path."""
mutable struct MalaScratch
    proposal::Vector{Float64}
    lambda::Vector{Float64}
    lambda_proposal::Vector{Float64}
    gradient::Vector{Float64}
    gradient_proposal::Vector{Float64}
end

MalaScratch(d::Int) = MalaScratch(zeros(d), zeros(d), zeros(d), zeros(d), zeros(d))

"""Log density and gradient in ordered log-eigenvalues.

For centered Gaussian particles, C = Z*Z'/L with Z of size d x (L-1).
The ordered eigenvalue density is

    p(lambda) proportional to prod(lambda_i^alpha) exp(-L sum(lambda_i)/2)
                              prod_{i<j}(lambda_j-lambda_i),

where alpha=(L-d-2)/2.  The log-coordinate Jacobian changes alpha to alpha+1.
"""
function logtarget_gradient!(gradient::Vector{Float64}, lambda::Vector{Float64},
                             u::Vector{Float64}, L::Int, alpha::Float64)
    d = length(u)
    @inbounds for i in 1:d
        lambda[i] = exp(u[i])
        gradient[i] = alpha + 1.0 - 0.5L * lambda[i]
    end
    logp = (alpha + 1.0) * sum(u) - 0.5L * sum(lambda)
    @inbounds for j in 2:d, i in 1:j-1
        gap = lambda[j] - lambda[i]
        gap > 0.0 || return -Inf
        logp += log(gap)
        gradient[i] -= lambda[i] / gap
        gradient[j] += lambda[j] / gap
    end
    logp
end

"""One Metropolis-adjusted step of the reversible log-eigenvalue diffusion.

The limiting SDE has diffusion variance 8/L in each log eigenvalue and drift
(4/L) grad(log p).  MALA removes time-step bias in the stationary Wishart law.
"""
function mala_step!(rng::AbstractRNG, u::Vector{Float64}, scratch::MalaScratch,
                    L::Int, alpha::Float64, dt::Float64)
    d = length(u)
    lp = logtarget_gradient!(scratch.gradient, scratch.lambda, u, L, alpha)
    drift_scale = 4.0 / L
    noise_sd = sqrt(8.0dt / L)
    @inbounds for i in 1:d
        scratch.proposal[i] = u[i] + dt * drift_scale * scratch.gradient[i] + noise_sd * randn(rng)
    end
    # Ordered Dyson particles cannot cross. Crossing proposals have zero target density.
    @inbounds for i in 1:d-1
        scratch.proposal[i] < scratch.proposal[i+1] || return false
    end
    lpp = logtarget_gradient!(scratch.gradient_proposal, scratch.lambda_proposal,
                              scratch.proposal, L, alpha)
    isfinite(lpp) || return false

    forward2 = 0.0
    reverse2 = 0.0
    @inbounds for i in 1:d
        df = scratch.proposal[i] - u[i] - dt * drift_scale * scratch.gradient[i]
        dr = u[i] - scratch.proposal[i] - dt * drift_scale * scratch.gradient_proposal[i]
        forward2 += df * df
        reverse2 += dr * dr
    end
    variance = 8.0dt / L
    log_accept = lpp - lp + (forward2 - reverse2) / (2.0variance)
    if log(rand(rng)) < min(0.0, log_accept)
        copyto!(u, scratch.proposal)
        return true
    end
    false
end

"""Dimensionless killed label Hamiltonian at one ordered spectrum.

The exact angular quadratic variation gives

    r_ij = (4/L) lambda_i lambda_j / (lambda_i-lambda_j)^2,

and the killing rate is lambda_i after gamma^2 has been factored from time.
"""
function killed_hamiltonian(lambda::AbstractVector{<:Real}, L::Int)
    d = length(lambda)
    H = zeros(Float64, d, d)
    @inbounds for j in 2:d, i in 1:j-1
        gap = Float64(lambda[j] - lambda[i])
        rate = (4.0 / L) * Float64(lambda[i]) * Float64(lambda[j]) / gap^2
        H[i,i] += rate
        H[j,j] += rate
        H[i,j] = -rate
        H[j,i] = -rate
    end
    @inbounds for i in 1:d
        H[i,i] += Float64(lambda[i])
    end
    Symmetric(H)
end

"""Apply exp(-dt H) to an FK weight vector using the symmetric eigendecomposition."""
function propagate_weight!(weight::Vector{Float64}, lambda::Vector{Float64},
                           L::Int, dt::Float64)
    decomposition = eigen(killed_hamiltonian(lambda, L))
    coefficients = decomposition.vectors' * weight
    @inbounds for i in eachindex(coefficients)
        coefficients[i] *= exp(-dt * max(decomposition.values[i], 0.0))
    end
    copyto!(weight, decomposition.vectors * coefficients)
    weight
end

function initial_spectrum(rng::AbstractRNG, d::Int, L::Int)
    Z = randn(rng, d, L - 1)
    eigvals!(Symmetric((Z * Z') / L))
end

function static_theta(lambda::Vector{Float64}, L::Int)
    one = ones(length(lambda))
    dot(one, cholesky(killed_hamiltonian(lambda, L); check=true) \ one) / length(lambda)
end

"""One stationary eigenvalue path coupled to Rao-Blackwellized FK weights."""
function simulate_path(d::Int, L::Int, tmax::Float64, seed::Int)
    rng = MersenneTwister(seed)
    lambda0 = initial_spectrum(rng, d, L)
    u = log.(lambda0)
    scratch = MalaScratch(d)
    alpha = 0.5 * (L - d - 2)
    nblocks = ceil(Int, tmax / FK_DT)
    actual_tmax = nblocks * FK_DT
    acf = Vector{Float64}(undef, nblocks + 1)
    acf[1] = 1.0
    weight = fill(1.0 / d, d)
    accepted = 0
    attempted = 0
    min_sum = 0.0
    trace_sum = 0.0
    nspectrum = 0

    old_lambda = copy(lambda0)
    mid_lambda = similar(lambda0)
    @inbounds for block in 1:nblocks
        copyto!(old_lambda, exp.(u))
        for _ in 1:EIGEN_STEPS_PER_FK_BLOCK
            accepted += mala_step!(rng, u, scratch, L, alpha, EIG_DT)
            attempted += 1
        end
        new_lambda = exp.(u)
        for i in 1:d
            mid_lambda[i] = 0.5 * (old_lambda[i] + new_lambda[i])
        end
        propagate_weight!(weight, mid_lambda, L, FK_DT)
        acf[block+1] = sum(weight)
        min_sum += new_lambda[1]
        trace_sum += mean(new_lambda)
        nspectrum += 1
    end

    theta = FK_DT * (0.5acf[1] + sum(@view acf[2:end-1]) + 0.5acf[end])
    return (
        acf=acf,
        theta=theta,
        final_acf=acf[end],
        acceptance=accepted / attempted,
        static_theta=static_theta(lambda0, L),
        initial_lambda_min=lambda0[1],
        path_mean_lambda_min=min_sum / nspectrum,
        path_mean_trace=trace_sum / nspectrum,
        actual_tmax=actual_tmax,
    )
end

function output_label(delta::Float64)
    replace(@sprintf("%.6g", delta), "." => "p")
end

function write_case(delta::Float64, L::Int, results)
    npaths = length(results)
    ntime = length(results[1].acf)
    acf_matrix = Matrix{Float64}(undef, ntime, npaths)
    @inbounds for p in 1:npaths
        acf_matrix[:,p] = results[p].acf
    end
    mean_acf = vec(mean(acf_matrix; dims=2))
    se_acf = vec(std(acf_matrix; dims=2)) / sqrt(npaths)
    times = collect(0:FK_DT:results[1].actual_tmax)

    # Keep every early point, then approximately logarithmically thin the tail.
    indices = unique(vcat(collect(1:min(101, ntime)),
                          round.(Int, exp.(range(log(101.0), log(Float64(ntime)); length=min(900, ntime))))))
    indices = sort(filter(i -> 1 <= i <= ntime, indices))
    label = output_label(delta)
    acf_path = joinpath(OUTDIR, "acf_delta_$(label).csv")
    open(acf_path, "w") do io
        println(io, "time,acf,acf_se")
        for i in indices
            println(io, "$(times[i]),$(mean_acf[i]),$(se_acf[i])")
        end
    end

    theta_values = [r.theta for r in results]
    static_values = [r.static_theta for r in results]
    (
        delta_draft=delta,
        d=D,
        L=L,
        n_centered=L-1,
        rectangularity=L-1-D,
        npaths=npaths,
        eig_dt=EIG_DT,
        fk_dt=FK_DT,
        eigen_speed=EIGEN_SPEED,
        tmax=results[1].actual_tmax,
        theta_dynamic=mean(theta_values),
        theta_dynamic_se=std(theta_values)/sqrt(npaths),
        theta_dynamic_median=median(theta_values),
        theta_static_mean=mean(static_values),
        theta_static_median=median(static_values),
        mean_final_acf=mean(r.final_acf for r in results),
        mean_mala_acceptance=mean(r.acceptance for r in results),
        mean_initial_lambda_min=mean(r.initial_lambda_min for r in results),
        mean_path_lambda_min=mean(r.path_mean_lambda_min for r in results),
        mean_path_trace=mean(r.path_mean_trace for r in results),
        target_mean_trace=(L-1)/L,
    )
end

function main()
    mkpath(OUTDIR)
    println("Dynamic hard-edge FK simulation")
    println("d=$D paths/case=$NPATHS eig_dt=$EIG_DT fk_dt=$FK_DT eigen_speed=$EIGEN_SPEED threads=$(nthreads())")
    println("output=$OUTDIR")
    flush(stdout)

    summary_rows = NamedTuple[]
    for (case_index, delta) in enumerate(DELTAS)
        Lfloat = D * (1.0 + delta)
        L = round(Int, Lfloat)
        isapprox(L, Lfloat; atol=1e-10) || error("nonintegral L for delta=$delta")
        tmax = max(TMAX_MIN, TMAX_FACTOR / delta)
        results = Vector{Any}(undef, NPATHS)
        @threads for path in 1:NPATHS
            results[path] = simulate_path(D, L, tmax,
                                          SEED + 1_000_003case_index + 10_007path)
        end
        row = write_case(delta, L, results)
        push!(summary_rows, row)
        @printf("delta=%g L=%d k=%d theta=%.6f +/- %.6f static median=%.6f acceptance=%.3f final R=%.3e\n",
                delta, L, row.rectangularity, row.theta_dynamic, row.theta_dynamic_se,
                row.theta_static_median, row.mean_mala_acceptance, row.mean_final_acf)
        flush(stdout)
    end

    summary_path = joinpath(OUTDIR, "summary.csv")
    open(summary_path, "w") do io
        names = propertynames(first(summary_rows))
        println(io, join(string.(names), ','))
        for row in summary_rows
            println(io, join((getproperty(row, name) for name in names), ','))
        end
    end

    open(joinpath(OUTDIR, "config.txt"), "w") do io
        println(io, "model=reversible finite-d Wishart eigenvalue diffusion + dynamic FK weights")
        println(io, "d=$D")
        println(io, "deltas=$(join(DELTAS, ','))")
        println(io, "npaths=$NPATHS")
        println(io, "eig_dt=$EIG_DT")
        println(io, "fk_dt=$FK_DT")
        println(io, "eigen_speed=$EIGEN_SPEED")
        println(io, "tmax_factor=$TMAX_FACTOR")
        println(io, "tmax_min=$TMAX_MIN")
        println(io, "seed=$SEED")
        println(io, "julia_threads=$(nthreads())")
    end

    println("Wrote $summary_path")
end

if abspath(PROGRAM_FILE) == abspath(@__FILE__)
    main()
end
