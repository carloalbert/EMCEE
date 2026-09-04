#!/usr/bin/env julia

using Random
using Base.Threads

length(ARGS) == 8 || error(
    "usage: simulate_de_walker_stream.jl d L ell nsweeps nrep batch_size seed fifo"
)
d = parse(Int, ARGS[1]); L = parse(Int, ARGS[2]); ell = parse(Float64, ARGS[3])
nsweeps = parse(Int, ARGS[4]); nrep = parse(Int, ARGS[5])
batch_size = parse(Int, ARGS[6]); seed = parse(Int, ARGS[7]); fifo = ARGS[8]
z = ell / sqrt(2d)

@inline function partner_except(rng, population::Int, excluded::Int)
    index = rand(rng, 1:population-1)
    index >= excluded ? index + 1 : index
end

function simulate_walkers!(traces, d, L, z, seed)
    rng = MersenneTwister(seed)
    population = randn(rng, d, L)
    accepted = 0
    @inbounds for sweep in axes(traces, 1)
        for i in 1:L
            j = partner_except(rng, L, i)
            k = partner_except(rng, L, i)
            while k == j
                k = partner_except(rng, L, i)
            end
            dot_x_delta = 0.0
            norm_delta2 = 0.0
            for coordinate in 1:d
                delta = z * (population[coordinate,j] - population[coordinate,k])
                dot_x_delta += population[coordinate,i] * delta
                norm_delta2 += delta * delta
            end
            if log(rand(rng)) < min(0.0, -dot_x_delta - 0.5norm_delta2)
                for coordinate in 1:d
                    population[coordinate,i] +=
                        z * (population[coordinate,j] - population[coordinate,k])
                end
                accepted += 1
            end
        end
        for walker in 1:L
            traces[sweep, walker] = population[1,walker]
        end
    end
    accepted / (length(axes(traces,1)) * L)
end

open(fifo, "w") do stream
    completed = 0
    while completed < nrep
        current_batch = min(batch_size, nrep-completed)
        traces = Array{Float64}(undef, nsweeps, L, current_batch)
        acceptance = Vector{Float64}(undef, current_batch)
        @threads for local_rep in 1:current_batch
            acceptance[local_rep] = simulate_walkers!(
                @view(traces[:,:,local_rep]), d, L, z,
                seed + 1_000_003(completed+local_rep),
            )
        end
        write(stream, traces); flush(stream)
        completed += current_batch
        println(stderr, "simulated=$completed/$nrep acceptance=$(sum(acceptance)/current_batch)")
        flush(stderr)
    end
end
