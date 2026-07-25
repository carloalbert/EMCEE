#!/usr/bin/env julia

include(joinpath(@__DIR__, "..", "src", "HardEdgeFK.jl"))
using .HardEdgeFK

function parse_int_list(s)
    parse.(Int, split(s, ','))
end

function parse_float_list(s)
    parse.(Float64, split(s, ','))
end

function value_after(args, flag, default)
    i = findfirst(==(flag), args)
    i === nothing ? default : args[i+1]
end

args = ARGS
cfg = AnalysisConfig(
    dimensions=parse_int_list(value_after(args, "--dimensions", "64,96,128,192,256")),
    nsamples=parse(Int, value_after(args, "--samples", "100")),
    gamma=parse(Float64, value_after(args, "--gamma", "1.0")),
    rectangularity=parse(Int, value_after(args, "--rectangularity", "0")),
    b_values=parse_float_list(value_after(args, "--b-values", "0.25,0.4,0.55,0.7,0.85")),
    grid_size=parse(Int, value_after(args, "--grid-size", "240")),
    seed=parse(Int, value_after(args, "--seed", "12345")),
)
outdir = value_after(args, "--out", joinpath(@__DIR__, "..", "outputs", "static_spectrum"))

println("Running hard-edge static-spectrum analysis")
println("dimensions=$(cfg.dimensions), samples=$(cfg.nsamples), rectangularity=$(cfg.rectangularity)")
results = run_static_analysis(cfg)
write_results(outdir, cfg, results)
make_plots(outdir, results)
println("Results written to $outdir")

