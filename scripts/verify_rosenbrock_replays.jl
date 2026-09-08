#!/usr/bin/env julia
using Test
include(joinpath(@__DIR__,"..","src","HardEdgeFK.jl"))
root=joinpath(@__DIR__,"..","simulation_data","rosenbrock_20260908","refined")
@testset "Rosenbrock serial replay after runtime diagnostic" begin
 for move in (:DE,:SM), rep in (1,64,128)
  run=joinpath(root,"$(move)_L50_sigma0.03")
  cfg=Dict(split(line,'=';limit=2) for line in readlines(joinpath(run,"config.txt")))
  n=parse(Int,cfg["nsweeps"]);seed=parse(Int,cfg["seed"])+1_000_003rep
  saved=Matrix{Float32}(undef,3,n)
  open(joinpath(run,"rep_$(lpad(rep,4,'0')).bin"),"r") do f;read!(f,saved);end
  replay=similar(saved)
  HardEdgeFK.rosenbrock_mean_trace!(replay,50,move,move==:DE ? 2.38 : 2.151,seed;sigma=.03)
  @test saved==replay
  println("Exact serial replay: $move replica $rep")
 end
end
