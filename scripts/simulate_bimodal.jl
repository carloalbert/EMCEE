#!/usr/bin/env julia
using LinearAlgebra, Printf
using Base.Threads
include(joinpath(@__DIR__,"..","src","HardEdgeFK.jl"))
BLAS.set_num_threads(1)
length(ARGS)==5 || error("usage: move nsweeps nrep seed out")
move=Symbol(ARGS[1]);n=parse(Int,ARGS[2]);nrep=parse(Int,ARGS[3]);seed=parse(Int,ARGS[4]);out=ARGS[5]
ispath(out) && error("Refusing to overwrite $out")
mkpath(out);tuning=move==:DE ? 2.38 : 2.151
write(joinpath(out,"config.txt"),"move=$move\nd=2\nL=20\nnsweeps=$n\nnrep=$nrep\nseed=$seed\ntuning=$tuning\nseparation=8.0\nsigma=1.0\nleft_mass=0.8\ncolumns=mean_x,mean_y,right_fraction\ndtype=float32_little_endian\ninitialization=independent_exact_product_mixture\nrecording=every_ordered_sequential_sweep\n")
rows=Vector{NamedTuple}(undef,nrep);started=time()
@threads for rep in 1:nrep
    trace=Matrix{Float32}(undef,3,n)
    repseed=seed+1_000_003rep
    result=HardEdgeFK.bimodal_mean_trace!(trace,20,move,tuning,repseed)
    open(joinpath(out,@sprintf("rep_%04d.bin",rep)),"w") do f
        write(f,trace)
    end
    rows[rep]=(;rep,seed=repseed,result...)
end
open(joinpath(out,"replicas.csv"),"w") do f
    println(f,join(propertynames(rows[1]),','))
    for r in rows;println(f,join(values(r),','));end
end
write(joinpath(out,"COMPLETE"),"elapsed_seconds=$(time()-started)\n")
println("$move completed $nrep replicas x $n sweeps in $(time()-started) seconds")
