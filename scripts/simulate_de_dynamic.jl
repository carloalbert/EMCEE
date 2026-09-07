#!/usr/bin/env julia

using DelimitedFiles
using Random
using Statistics
using Base.Threads

const D = parse(Int, get(ENV, "D", "20"))
const DELTAS = parse.(Float64, split(get(ENV, "DELTAS", "0.1,1.0,10.0"), ','))
const ELL = parse(Float64, get(ENV, "ELL", "2.38"))
const NSWEEPS = parse(Int, get(ENV, "NSWEEPS", "100000"))
const NREPS = parse(Int, get(ENV, "NREPS", "8"))
const SEED = parse(Int, get(ENV, "SEED", "20260719"))
const UPDATE_INPLACE = lowercase(get(ENV, "UPDATE_INPLACE", "true")) in ("1", "true", "yes")
const ROOT = normpath(joinpath(@__DIR__, ".."))
const DATA_ROOT = get(ENV, "EMCEE_SIMULATION_DATA", joinpath(ROOT, "simulation_data"))
const OUTDIR = get(ENV, "OUTDIR", joinpath(DATA_ROOT, "new_runs", "de_dynamic_traces"))

"""Draw an index uniformly from 1:L except i."""
@inline function partner_except(rng, L::Int, i::Int)
    j = rand(rng, 1:L-1)
    j >= i ? j + 1 : j
end

"""One stationary DE trajectory; one recorded point is one ordered sweep."""
function simulate_one(d::Int, L::Int, ell::Float64, nsweeps::Int, seed::Int;
                      update_inplace::Bool=true)
    rng = MersenneTwister(seed)
    X = randn(rng, d, L)
    z = ell / sqrt(2d)
    trace = Vector{Float64}(undef, nsweeps)
    mean_component = sum(@view X[1,:]) / L
    accepted = 0
    attempted = 0
    X_previous = similar(X)

    @inbounds for sweep in 1:nsweeps
        update_inplace || copyto!(X_previous, X)
        for i in 1:L
            j = partner_except(rng, L, i)
            k = partner_except(rng, L, i)
            while k == j
                k = partner_except(rng, L, i)
            end

            dot_x_delta = 0.0
            norm_delta2 = 0.0
            for a in 1:d
                delta = update_inplace ? z * (X[a,j] - X[a,k]) :
                                         z * (X_previous[a,j] - X_previous[a,k])
                dot_x_delta += X[a,i] * delta
                norm_delta2 += delta * delta
            end
            logratio = -dot_x_delta - 0.5norm_delta2
            attempted += 1
            if log(rand(rng)) < min(0.0, logratio)
                delta1 = update_inplace ? z * (X[1,j] - X[1,k]) :
                                          z * (X_previous[1,j] - X_previous[1,k])
                for a in 1:d
                    X[a,i] += update_inplace ? z * (X[a,j] - X[a,k]) :
                                              z * (X_previous[a,j] - X_previous[a,k])
                end
                mean_component += delta1 / L
                accepted += 1
            end
        end
        trace[sweep] = mean_component
    end
    (trace=trace, acceptance=accepted/attempted)
end

mkpath(OUTDIR)
tasks = [(delta=delta, rep=rep) for delta in DELTAS for rep in 1:NREPS]
traces = Vector{Vector{Float64}}(undef, length(tasks))
acceptance = Vector{Float64}(undef, length(tasks))

println("DE dynamic simulation")
println("d=$D ell=$ELL sweeps/rep=$NSWEEPS reps/case=$NREPS update_inplace=$UPDATE_INPLACE threads=$(nthreads())")
flush(stdout)

@threads for task_index in eachindex(tasks)
    task = tasks[task_index]
    Lfloat = D * (1 + task.delta)
    L = round(Int, Lfloat)
    isapprox(L, Lfloat; atol=1e-10) || error("nonintegral L for delta=$(task.delta)")
    result = simulate_one(D, L, ELL, NSWEEPS,
                          SEED + 100_000task_index + 997task.rep;
                          update_inplace=UPDATE_INPLACE)
    traces[task_index] = result.trace
    acceptance[task_index] = result.acceptance
    println("finished delta=$(task.delta) L=$L rep=$(task.rep) acceptance=$(round(result.acceptance,digits=4))")
    flush(stdout)
end

for delta in DELTAS
    indices = findall(t -> t.delta == delta, tasks)
    M = hcat(traces[indices]...)
    label = replace(string(delta), "." => "p")
    writedlm(joinpath(OUTDIR, "trace_delta_$(label).csv"), M, ',')
end

open(joinpath(OUTDIR, "metadata.csv"), "w") do io
    println(io, "delta_draft,d,L,rep,ell,nsweeps,acceptance,seed,update_inplace")
    for i in eachindex(tasks)
        task = tasks[i]
        L = round(Int, D*(1+task.delta))
        println(io, join((task.delta,D,L,task.rep,ELL,NSWEEPS,acceptance[i],
                         SEED + 100_000i + 997task.rep,UPDATE_INPLACE), ','))
    end
end

println("Wrote traces to $OUTDIR")
