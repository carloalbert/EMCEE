@testset "Mode-centered Rosenbrock start and snapshot kernel" begin
    X=HardEdgeFK.rosenbrock_initial_cloud(50,.03,4001)
    @test maximum(abs.(vec(mean(X;dims=2)).-[1,1]))<1e-14
    @test var(X[1,:])<.01
    for (move,tuning) in ((:DE,2.38),(:SM,2.151))
        vals=zeros(3,3000)
        for r in 1:3000
            snap=zeros(2,10,2)
            HardEdgeFK.rosenbrock_snapshots!(snap,[0,5],move,tuning,230000+r,240000+r;sigma=.03,initial=:stationary)
            x=snap[1,:,2];y=snap[2,:,2]
            vals[:,r]=[mean(x),mean(y),mean((y.-x.^2)./.03)]
        end
        @test abs(mean(vals[1,:])-1)<.025
        @test abs(mean(vals[2,:])-2)<.06
        @test abs(mean(vals[3,:]))<.025
        @test abs(var(vals[1,:])-.1)<.015
        @test abs(var(vals[2,:])-.60009)<.08
        @test abs(var(vals[3,:])-.1)<.015
    end
    a=zeros(2,10,2);b=similar(a)
    HardEdgeFK.rosenbrock_snapshots!(a,[0,1],:DE,2.38,91,92)
    HardEdgeFK.rosenbrock_snapshots!(b,[0,1],:SM,2.151,91,93)
    @test a[:,:,1]==b[:,:,1]
end
