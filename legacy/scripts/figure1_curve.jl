#!/usr/bin/env julia
using LinearAlgebra
include(joinpath(@__DIR__,"..","src","HardEdgeFK.jl"))
using .HardEdgeFK
BLAS.set_num_threads(1)
out=length(ARGS)>0 ? ARGS[1] : "outputs/figure1_20260907"
mkpath(out)
anchors=[0.03,0.05,0.1,0.2,0.3,0.5,1.0,2.0,3.0,5.0,10.0,50.0]
ls=sort(unique(vcat(exp.(range(log(0.03),log(55.0),length=160)),anchors)))
factor=de_clock_factor(2.38;two_sided=true)
function point(l,n)
    op=continuum_operator(1/(1+l);ngrid=n)
    x=cholesky(op.S)\op.sqrtweights
    theta=dot(op.sqrtweights,x)
    theta, norm(op.S*x-op.sqrtweights)/norm(op.sqrtweights)
end
open(joinpath(out,"analytical_curve.csv"),"w") do f
    println(f,"l,delta_L,delta_frac,q,Theta,G,ngrid,residual")
    for l in ls
        theta,res=point(l,1024)
        println(f,join((l,l,l/(1+l),1/(1+l),theta,factor*theta,1024,res),','))
    end
end
open(joinpath(out,"quadrature_convergence.csv"),"w") do f
    println(f,"l,delta_L,delta_frac,ngrid,Theta,G,residual")
    for l in anchors, n in (512,1024,2048)
        theta,res=point(l,n)
        println(f,join((l,l,l/(1+l),n,theta,factor*theta,res),','))
    end
end
println("Analytical curve complete; G=",factor," * Theta, c_DE=1")
