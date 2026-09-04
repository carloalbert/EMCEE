#!/usr/bin/env julia

using Random
using Base.Threads

length(ARGS) == 8 || error(
    "usage: simulate_sm_stream.jl d L rho nsweeps nrep batch_size seed output_dir"
)
d = parse(Int, ARGS[1])
L = parse(Int, ARGS[2])
rho = parse(Float64, ARGS[3])
nsweeps = parse(Int, ARGS[4])
nrep = parse(Int, ARGS[5])
batch_size = parse(Int, ARGS[6])
seed = parse(Int, ARGS[7])
output_dir = ARGS[8]

d > 0 || error("d must be positive")
L >= d + 1 || error("stretch move needs L >= d+1 for a full-dimensional initial affine hull")
rho > 0 || error("rho must be positive")
alpha = 1 + rho / sqrt(d)
delta_L = (L - d) / d
delta_label = replace(string(delta_L), "." => "p")
mkpath(output_dir)

@inline function partner_except(rng, population::Int, excluded::Int)
    index = rand(rng, 1:population-1)
    index >= excluded ? index + 1 : index
end

function simulate_trace!(trace, d, L, alpha, seed)
    rng = MersenneTwister(seed)
    population = randn(rng, d, L)
    mean_component = sum(@view population[1, :]) / L
    accepted = 0
    attempted = 0
    accepted_u2 = 0.0
    accepted_half_jump_norm2 = 0.0
    sqrt_d = sqrt(d)
    @inbounds for sweep in eachindex(trace)
        for i in 1:L
            j = partner_except(rng, L, i)
            z = ((alpha - 1) * rand(rng) + 1)^2 / alpha
            epsilon = z - 1
            dot_x_delta = 0.0
            norm_delta2 = 0.0
            delta1 = 0.0
            for coordinate in 1:d
                delta = epsilon * (
                    population[coordinate, i] - population[coordinate, j]
                )
                coordinate == 1 && (delta1 = delta)
                dot_x_delta += population[coordinate, i] * delta
                norm_delta2 += delta * delta
            end
            attempted += 1
            log_ratio = (d - 1) * log(z) - dot_x_delta - 0.5norm_delta2
            if log(rand(rng)) < min(0.0, log_ratio)
                for coordinate in 1:d
                    population[coordinate, i] += epsilon * (
                        population[coordinate, i] - population[coordinate, j]
                    )
                end
                mean_component += delta1 / L
                accepted += 1
                accepted_u2 += (sqrt_d * epsilon)^2
                accepted_half_jump_norm2 += 0.5norm_delta2
            end
        end
        trace[sweep] = mean_component
    end
    (
        acceptance=accepted / attempted,
        accepted_u2_per_attempt=accepted_u2 / attempted,
        half_jump_norm2_per_attempt=accepted_half_jump_norm2 / attempted,
    )
end

trace_path = joinpath(output_dir, "trace_delta_$(delta_label).bin")
metadata = Vector{NamedTuple}(undef, nrep)
open(trace_path, "w") do stream
    completed = 0
    while completed < nrep
        current_batch = min(batch_size, nrep - completed)
        traces = Matrix{Float64}(undef, nsweeps, current_batch)
        diagnostics = Vector{NamedTuple}(undef, current_batch)
        @threads for local_rep in 1:current_batch
            global_rep = completed + local_rep
            replicate_seed = seed + 1_000_003global_rep
            diagnostics[local_rep] = simulate_trace!(
                @view(traces[:, local_rep]), d, L, alpha, replicate_seed,
            )
            metadata[global_rep] = (
                move="SM",
                delta_draft=delta_L,
                d=d,
                L=L,
                rep=global_rep,
                rho=rho,
                alpha=alpha,
                nsweeps=nsweeps,
                acceptance=diagnostics[local_rep].acceptance,
                accepted_u2_per_attempt=diagnostics[local_rep].accepted_u2_per_attempt,
                half_jump_norm2_per_attempt=diagnostics[local_rep].half_jump_norm2_per_attempt,
                seed=replicate_seed,
                update_inplace=true,
            )
        end
        write(stream, traces)
        flush(stream)
        completed += current_batch
        batch_acceptance = sum(x.acceptance for x in diagnostics) / current_batch
        println(stderr, "simulated=$completed/$nrep acceptance=$batch_acceptance")
        flush(stderr)
    end
end

metadata_path = joinpath(output_dir, "metadata.csv")
open(metadata_path, "w") do stream
    names = propertynames(first(metadata))
    println(stream, join(names, ','))
    for row in metadata
        println(stream, join((getproperty(row, name) for name in names), ','))
    end
end
