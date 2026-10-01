@testset "Rosenbrock stationary ensemble" begin
    @test HardEdgeFK.rosenbrock_logdensity(1.,1.,.03)==0
    @test HardEdgeFK.rosenbrock_logdensity(2.,4.1,.1) ≈ -1
    for (move,tuning) in ((:DE,2.38),(:SM,2.151))
        vals=zeros(3,3000)
        for r in 1:3000
            tr=zeros(3,5)
            HardEdgeFK.rosenbrock_mean_trace!(tr,10,move,tuning,90908000+r;sigma=.03)
            vals[:,r]=tr[:,end]
        end
        @test abs(mean(vals[1,:])-1)<.025
        @test abs(mean(vals[2,:])-2)<.06
        @test abs(mean(vals[3,:]))<.025
        @test abs(var(vals[1,:])-.1)<.012
        @test abs(var(vals[2,:])-.60009)<.08
        @test abs(var(vals[3,:])-.1)<.012
    end
end
