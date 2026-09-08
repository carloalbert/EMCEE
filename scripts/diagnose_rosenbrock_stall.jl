#!/usr/bin/env julia
using Random,Printf,Test
include(joinpath(@__DIR__,"..","src","HardEdgeFK.jl"))
seed=912393000369;L=10;sigma=.03;rng=MersenneTwister(seed);X=zeros(2,L)
for i in 1:L;X[1,i]=1+randn(rng);X[2,i]=X[1,i]^2+sigma*randn(rng);end
ai=zeros(L)
for i in 1:L,j in 1:L,k in 1:L
 (i==j||i==k||j==k)&&continue
 xp=X[1,i]+1.19*(X[1,j]-X[1,k]);yp=X[2,i]+1.19*(X[2,j]-X[2,k])
 lr=HardEdgeFK.rosenbrock_logdensity(xp,yp,sigma)-HardEdgeFK.rosenbrock_logdensity(X[1,i],X[2,i],sigma)
 ai[i]+=exp(min(0.,lr))/((L-1)*(L-2))
end
psweep=-expm1(sum(log1p.(-ai)));n=1048576
out=joinpath(@__DIR__,"..","outputs","rosenbrock_20260908","stall_diagnostic.txt")
open(out,"w") do io
 println(io,"DE sigma2=0.03 L=10, refined replica 123, seed=$seed")
 println(io,"Exact enumeration of all 720 ordered particle/partner triples in the initial configuration.")
 println(io,"Per-particle acceptance probabilities: ",ai)
 println(io,"Probability of at least one acceptance per unchanged sweep: ",psweep)
 println(io,"Expected sweeps to first acceptance: ",1/psweep)
 println(io,"Probability of no acceptance in $n sweeps: ",exp(n*sum(log1p.(-ai))))
 println(io,"Initial particles (x,y):")
 for i in 1:L;println(io,X[1,i],",",X[2,i]);end
end
saved=Matrix{Float32}(undef,3,n)
open(joinpath(@__DIR__,"..","simulation_data","rosenbrock_20260908","refined","DE_L10_sigma0.03","rep_0123.bin"),"r") do io;read!(io,saved);end
replay=similar(saved);stats=HardEdgeFK.rosenbrock_mean_trace!(replay,L,:DE,2.38,seed;sigma=sigma)
@test saved==replay
@test stats.acceptance==0
println(read(out,String));println("Replica 123 exact replay verified; zero acceptance reproduced.")
