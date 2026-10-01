using SHA
include(joinpath(@__DIR__,"..","src","HardEdgeFK.jl"))
root=joinpath(@__DIR__,"..","simulation_data","figure1_20260907")
for case in ("SM_d100_L110","DE_d100_L120","DE_d100_L130")
    run=joinpath(root,case)
    cfg=Dict(split(line,'=';limit=2) for line in readlines(joinpath(run,"config.txt")) if occursin('=',line))
    trace=Matrix{Float32}(undef,parse(Int,cfg["d"]),parse(Int,cfg["nsweeps"]))
    HardEdgeFK.gaussian_mean_trace!(trace,parse(Int,cfg["L"]),Symbol(cfg["move"]),
                                 parse(Float64,cfg["tuning"]),parse(Int,cfg["seed"])+1_000_003)
    expected=open(sha256,joinpath(run,"rep_0001.bin"))
    actual=sha256(reinterpret(UInt8,vec(trace)))
    @assert expected==actual
    println("$case replica 1 exactly reproduced: $(bytes2hex(actual))")
end
