#!/usr/bin/env julia
# One immutable batch, with full-resolution population-mean traces.
using LinearAlgebra, Printf
using Base.Threads
include(joinpath(@__DIR__, "..", "src", "HardEdgeFK.jl"))
using .HardEdgeFK
BLAS.set_num_threads(1)

function main()
    length(ARGS) == 8 || error("usage: move d L tuning nsweeps nrep seed output_dir")
    move = Symbol(ARGS[1]); d = parse(Int,ARGS[2]); L = parse(Int,ARGS[3])
    tuning = parse(Float64,ARGS[4]); ntime = parse(Int,ARGS[5])
    nrep = parse(Int,ARGS[6]); seed = parse(Int,ARGS[7]); out = ARGS[8]
    ispath(out) && error("Refusing to overwrite $out")
    mkpath(out)
    open(joinpath(out,"config.txt"),"w") do f
        println(f,"move=$move\nd=$d\nL=$L\nl=$((L-d)/d)\ndelta_L=$((L-d)/d)\ndelta_frac=$((L-d)/L)\nq=$(d/L)\ncentered_k=$(L-1-d)\ntuning=$tuning\nnsweeps=$ntime\nnrep=$nrep\nseed=$seed\ndtype=float32_little_endian\nlayout=Julia_d_by_sweeps_by_replica\nobservable=all_coordinates_of_population_mean\nrecording=every_ordered_sequential_sweep\ninitialization=independent_product_standard_Gaussian\n")
    end
    started = time()
    rows = Vector{NamedTuple}(undef,nrep)
    @threads for rep in 1:nrep
        trace = Matrix{Float32}(undef,d,ntime)
        repseed = seed + 1_000_003rep
        result = HardEdgeFK.gaussian_mean_trace!(trace,L,move,tuning,repseed)
        open(joinpath(out,@sprintf("rep_%04d.bin",rep)),"w") do f
            write(f,trace)
        end
        rows[rep] = (;rep,seed=repseed,result...)
    end
    open(joinpath(out,"replicas.csv"),"w") do f
        println(f,join(propertynames(first(rows)),','))
        for row in rows
            println(f,join(values(row),','))
        end
    end
    elapsed=time()-started
    open(joinpath(out,"COMPLETE"),"w") do f
        println(f,"elapsed_seconds=$elapsed")
    end
    println("$move d=$d L=$L reps=$nrep sweeps=$ntime seconds=$elapsed acceptance=$(sum(r.acceptance for r in rows)/nrep)")
end
if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
