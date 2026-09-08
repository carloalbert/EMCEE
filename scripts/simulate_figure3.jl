#!/usr/bin/env julia
using LinearAlgebra,Printf
using Base.Threads
include(joinpath(@__DIR__,"..","src","HardEdgeFK.jl"))
BLAS.set_num_threads(1)
length(ARGS)==8 || error("usage: move L sigma nsweeps nrep initial_seed proposal_seed out")
move=Symbol(ARGS[1]);L=parse(Int,ARGS[2]);sigma=parse(Float64,ARGS[3]);n=parse(Int,ARGS[4]);nr=parse(Int,ARGS[5])
iseed=parse(Int,ARGS[6]);pseed=parse(Int,ARGS[7]);out=ARGS[8]
ispath(out)&&error("Refusing to overwrite $out");mkpath(out)
times=unique(sort(vcat(collect(0:10),round.(Int,exp.(range(log(12),log(n);length=86))))))
tuning=move==:DE ? 2.38 : 2.151
write(joinpath(out,"times.csv"),"sweep\n"*join(times,'\n')*"\n")
write(joinpath(out,"config.txt"),"move=$move\nd=2\nL=$L\nsigma=$sigma\nmu=1\nsigma1=1\nepsilon=0.05\nnsweeps=$n\nnrep=$nr\ninitial_seed=$iseed\nproposal_seed=$pseed\ntuning=$tuning\nl=$(L/2-1)\ndelta_frac=$(1-2/L)\nncheckpoints=$(length(times))\nlayout=Julia_2_by_L_by_checkpoint\ndtype=float64_little_endian\ninitialization=local_Hessian_Gaussian_centroid_exactly_at_mode\n")
rows=Vector{NamedTuple}(undef,nr);started=time()
@threads for rep in 1:nr
    snap=zeros(2,L,length(times));rs=iseed+1_000_003rep;ps=pseed+1_000_003rep
    stats=HardEdgeFK.rosenbrock_snapshots!(snap,times,move,tuning,rs,ps;sigma=sigma)
    open(joinpath(out,@sprintf("rep_%04d.bin",rep)),"w") do f;write(f,snap);end
    rows[rep]=(;rep,initial_seed=rs,proposal_seed=ps,stats...)
end
open(joinpath(out,"replicas.csv"),"w") do f
    println(f,join(propertynames(rows[1]),','));for row in rows;println(f,join(values(row),','));end
end
write(joinpath(out,"COMPLETE"),"elapsed_seconds=$(time()-started)\n")
println("$move L=$L sigma=$sigma: $nr replicas to $n sweeps, $(time()-started) seconds")
