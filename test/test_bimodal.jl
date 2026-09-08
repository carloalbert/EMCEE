@testset "Bimodal target and invariant ensemble" begin
    # With coincident centers this must reduce to a single standard Gaussian.
    @test HardEdgeFK.bimodal_logdensity(1.,2.,0.,1.,.8) ≈ -2.5
    @test HardEdgeFK.bimodal_logdensity(-4.,0.,8.,1.,.8)-HardEdgeFK.bimodal_logdensity(4.,0.,8.,1.,.8) ≈ log(4) atol=1e-12
    @test isfinite(HardEdgeFK.bimodal_logdensity(100.,100.,8.,1.,.8))
    for (move,tuning) in ((:DE,2.38),(:SM,2.151))
        # Fresh exact starts: check population normalization at a fixed short lag,
        # without relying on a long trajectory mixing between modes.
        vals=zeros(3,2000)
        for r in 1:2000
            tr=zeros(3,4)
            HardEdgeFK.bimodal_mean_trace!(tr,20,move,tuning,909000+r)
            vals[:,r]=tr[:,end]
        end
        @test abs(mean(vals[1,:])+2.4)<.08
        @test abs(mean(vals[2,:]))<.025
        @test abs(mean(vals[3,:])-.2)<.01
        @test abs(var(vals[1,:])-11.24/20)<.07
        @test abs(var(vals[2,:])-.05)<.01
    end
end
