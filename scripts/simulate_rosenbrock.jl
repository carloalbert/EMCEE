#!/usr/bin/env julia
using LinearAlgebra,Printf
using Base.Threads
include(joinpath(@__DIR__,"..","src","HardEdgeFK.jl"))
BLAS.set_num_threads(1)
length(ARGS)==7 || error("usage: move L sigma nsweeps nrep seed out")
move=Symbol(ARGS[1]);L=parse(Int,ARGS[2]);sigma=parse(Float64,ARGS[3]);n=parse(Int,ARGS[4])
nr=parse(Int,ARGS[5]);seed=parse(Int,ARGS[6]);out=ARGS[7]
ispath(out) && error("Refusing to overwrite $out")
mkpath(out);tuning=move==:DE ? 2.38 : 2.151;started=time()
write(joinpath(out,"config.txt"),"move=$move\nd=2\nL=$L\nsigma=$sigma\nmu=1.0\nsigma1=1.0\nnsweeps=$n\nnrep=$nr\nseed=$seed\ntuning=$tuning\nl=$(L/2-1)\ndelta_frac=$(1-2/L)\ncolumns=mean_x,mean_y,mean_standardized_residual\ndtype=float32_little_endian\ninitialization=independent_exact_product_rosenbrock\nrecording=every_ordered_sequential_sweep\n")
rows=Vector{NamedTuple}(undef,nr)
@threads for rep in 1:nr
    trace=Matrix{Float32}(undef,3,n);repseed=seed+1_000_003rep
    stats=HardEdgeFK.rosenbrock_mean_trace!(trace,L,move,tuning,repseed;sigma=sigma)
    open(joinpath(out,@sprintf("rep_%04d.bin",rep)),"w") do f;write(f,trace);end
    rows[rep]=(;rep,seed=repseed,stats...)
end
open(joinpath(out,"replicas.csv"),"w") do f
    println(f,join(propertynames(rows[1]),','))
    for row in rows;println(f,join(values(row),','));end
end
write(joinpath(out,"COMPLETE"),"elapsed_seconds=$(time()-started)\n")
println("$move L=$L sigma=$sigma: $nr x $n sweeps in $(time()-started) seconds")
