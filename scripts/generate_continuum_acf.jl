#!/usr/bin/env julia

using DelimitedFiles

include(joinpath(@__DIR__, "..", "src", "HardEdgeFK.jl"))
using .HardEdgeFK

length(ARGS) == 5 || error("usage: generate_continuum_acf.jl d L gamma max_sweep output.csv")
d = parse(Int, ARGS[1])
L = parse(Int, ARGS[2])
gamma = parse(Float64, ARGS[3])
max_sweep = parse(Int, ARGS[4])
output = ARGS[5]
q = d / L
sweeps = collect(0:max_sweep)
times = gamma^2 .* sweeps
acf = continuum_acf(q, times; ngrid=240)
mkpath(dirname(output))
open(output, "w") do io
    println(io, "sweep,scaled_time,acf_continuum,delta_L,delta_frac,q,gamma")
    for i in eachindex(sweeps)
        println(io, join((sweeps[i], times[i], acf[i], (L-d)/d,
                          (L-d)/L, q, gamma), ','))
    end
end
