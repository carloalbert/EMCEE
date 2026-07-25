#!/usr/bin/env julia

using DelimitedFiles, LinearAlgebra, Statistics

include("/Users/albertca/Documents/Codex/2026-07-19/referenced-chatgpt-conversation-this-is-untrusted/src/HardEdgeFK.jl")
using .HardEdgeFK

const KAPPA_EFF = 9.934
const NGRID = 512
const ROOT = "/Users/albertca/Documents/Codex/2026-07-19/referenced-chatgpt-conversation-this-is-untrusted-2"

raw = readdlm(joinpath(ROOT,"outputs","fig2_digitized.csv"), ',', header=true)
A, header = raw[1], vec(raw[2])
col = Dict(Symbol(x)=>i for (i,x) in enumerate(header))
delta = Float64.(A[:,col[:delta_draft]])
y = Float64.(A[:,col[:rescaled_tau]])
move = String.(A[:,col[:move]])

unique_delta = sort(unique(delta))
theta_map = Dict(dd => solve_continuum(1/(1+dd); ngrid=NGRID,
                                        angular_prefactor=KAPPA_EFF,
                                        delta_draft=dd).theta
                 for dd in unique_delta)
theta = [theta_map[x] for x in delta]
prediction = zeros(length(y))
factors = Dict{String,Float64}()
for mv in ("DE","SM")
    mask = move .== mv
    factors[mv] = dot(theta[mask],y[mask]) / dot(theta[mask],theta[mask])
    prediction[mask] = factors[mv] .* theta[mask]
end
residual = y-prediction
rss = sum(abs2,residual)
rmse = sqrt(rss/length(y))
r2 = 1-rss/sum(abs2,y.-mean(y))

open(joinpath(ROOT,"outputs","effective_angular_fit_summary.csv"),"w") do io
    println(io,"angular_coefficient,ngrid,DE_scale,SM_scale,n,rss,rmse,r2,max_abs_residual")
    println(io,join((KAPPA_EFF,NGRID,factors["DE"],factors["SM"],length(y),rss,rmse,r2,maximum(abs.(residual))),','))
end

open(joinpath(ROOT,"outputs","effective_angular_fit_points.csv"),"w") do io
    println(io,"move,delta_draft,rescaled_tau,Theta_effective,prediction,residual")
    for i in eachindex(y)
        println(io,join((move[i],delta[i],y[i],theta[i],prediction[i],residual[i]),','))
    end
end

curve_delta = delta_grid(lo=0.03,hi=50.0,n=100,
    anchors=[0.03,0.05,0.075,0.1,0.15,0.2,0.3,0.5,0.75,1.0,1.5,2.0,3.0,5.0,10.0,20.0,50.0])
open(joinpath(ROOT,"outputs","effective_angular_curve.csv"),"w") do io
    println(io,"delta_draft,delta_frac,q,Theta_effective,DE_prediction,SM_prediction")
    for dd in curve_delta
        q=1/(1+dd)
        th=solve_continuum(q;ngrid=NGRID,angular_prefactor=KAPPA_EFF,delta_draft=dd).theta
        println(io,join((dd,1-q,q,th,factors["DE"]*th,factors["SM"]*th),','))
    end
end

println("kappa_eff=$KAPPA_EFF ngrid=$NGRID")
de_scale, sm_scale = factors["DE"], factors["SM"]
println("DE scale=$de_scale, SM scale=$sm_scale")
println("RMSE=$rmse R2=$r2 max_abs=$(maximum(abs.(residual)))")
