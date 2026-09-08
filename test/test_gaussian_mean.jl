@testset "Gaussian population-mean simulation" begin
    @test_throws ArgumentError HardEdgeFK.gaussian_mean_trace!(zeros(5,16),6,:DE,2.38,1)
    for move in (:DE,:SM)
        nrep,d,L,ntime = 96,5,12,2048
        moments = Float64[]; variances = Float64[]; means = Float64[]
        for rep in 1:nrep
            trace=zeros(d,ntime)
            result=HardEdgeFK.gaussian_mean_trace!(trace,L,move,move==:DE ? 2.38 : 2.151,rep)
            push!(moments,result.target_second_moment)
            push!(variances,L*mean(abs2,trace))
            push!(means,mean(trace))
            @test result.mean_tracking_error < 1e-12
        end
        @test abs(mean(moments)-1) < 0.04
        @test abs(mean(variances)-1) < 0.06
        @test abs(mean(means)) < 0.025
        a=zeros(5,128); b=zeros(Float32,5,128)
        HardEdgeFK.gaussian_mean_trace!(a,L,move,2.151,88)
        HardEdgeFK.gaussian_mean_trace!(b,L,move,2.151,88)
        @test Float32.(a) == b
    end
end
