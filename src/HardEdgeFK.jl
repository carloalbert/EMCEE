module HardEdgeFK

using LinearAlgebra
using Random
using Statistics

export ContinuumResult, continuum_operator, solve_continuum, continuum_acf, de_acceptance, de_clock_factor

"""Result of one finite-q deterministic MP continuum calculation."""
struct ContinuumResult
    delta_draft::Float64
    delta_frac::Float64
    q::Float64
    theta::Float64
    theta_spectral::Float64
    slowest_rate::Float64
    residual::Float64
    spectral_relative_error::Float64
    weight_error::Float64
    ngrid::Int
end

"""Gauss--Legendre nodes and weights on [a,b], using only stdlib LAPACK."""
function _gausslegendre(n::Int, a::Real, b::Real)
    n >= 2 || throw(ArgumentError("n must be at least 2"))
    beta = [k / sqrt(4k^2 - 1) for k in 1:n-1]
    F = eigen(SymTridiagonal(zeros(n), beta))
    x = (Float64(b)-Float64(a)) / 2 .* F.values .+ (Float64(a)+Float64(b)) / 2
    w = (Float64(b)-Float64(a)) .* vec(F.vectors[1,:]).^2
    x, w
end

"""
Build the symmetrized, dimensionless finite-q MP Feynman--Kac operator.

The MP parametrization lambda(theta)=1+q-2sqrt(q)cos(theta) removes both
square-root endpoint singularities. The returned matrix S is similar to the
quadrature discretization of

    Hhat f(lambda) = lambda*f(lambda)
      + angular_prefactor*q*integral rho(eta) lambda*eta/(lambda-eta)^2
        [f(lambda)-f(eta)] deta.

`angular_prefactor=4` is the exact hopping prefactor derived from the matrix
covariance SDE after gamma^2 is factored out.
"""
function continuum_operator(q::Real; ngrid::Int=160,
                            angular_prefactor::Real=4.0)
    q = Float64(q)
    0 < q < 1 || throw(ArgumentError("finite-q continuum requires q in (0,1)"))
    theta, wtheta = _gausslegendre(ngrid, 0.0, pi)
    sq = sqrt(q)
    lambda = @. 1 + q - 2sq*cos(theta)
    # rho_MP(lambda(theta))*d lambda/d theta = 2 sin(theta)^2/(pi*lambda)
    mu = @. wtheta * 2sin(theta)^2 / (pi*lambda)
    mu ./= sum(mu) # remove quadrature roundoff while preserving detailed balance
    sqrtmu = sqrt.(mu)
    S = zeros(Float64, ngrid, ngrid)
    pref = Float64(angular_prefactor) * q
    @inbounds for j in 2:ngrid, i in 1:j-1
        gap = lambda[j] - lambda[i]
        kernel = pref * lambda[i] * lambda[j] / gap^2
        S[i,i] += mu[j] * kernel
        S[j,j] += mu[i] * kernel
        off = -sqrtmu[i] * sqrtmu[j] * kernel
        S[i,j] = off
        S[j,i] = off
    end
    @inbounds for i in 1:ngrid
        S[i,i] += lambda[i]
    end
    (S=Symmetric(S), lambda=lambda, weights=mu, sqrtweights=sqrtmu,
     theta_nodes=theta)
end

"""
Compute Theta(q)=<1,Hhat_q^-1 1> by a direct positive-definite solve and,
independently, by the complete spectral sum.
"""
function solve_continuum(q::Real; ngrid::Int=160,
                         angular_prefactor::Real=4.0,
                         delta_draft::Union{Nothing,Real}=nothing)
    op = continuum_operator(q; ngrid=ngrid,
                            angular_prefactor=angular_prefactor)
    rhs = op.sqrtweights
    fac = cholesky(op.S; check=true)
    y = fac \ rhs
    theta = dot(rhs, y)
    residual = norm(op.S * y - rhs) / norm(rhs)

    ev = eigen(op.S)
    overlaps = vec(ev.vectors' * rhs)
    theta_spectral = sum(overlaps.^2 ./ ev.values)
    relerr = abs(theta-theta_spectral) / abs(theta_spectral)
    dd = isnothing(delta_draft) ? 1/Float64(q)-1 : Float64(delta_draft)
    ContinuumResult(dd, 1-Float64(q), Float64(q), theta, theta_spectral,
                    first(ev.values), residual, relerr,
                    abs(sum(op.weights)-1), ngrid)
end

"""Normalized deterministic MP continuum ACF at dimensionless times."""
function continuum_acf(q::Real, times::AbstractVector{<:Real}; ngrid::Int=160,
                       angular_prefactor::Real=4.0)
    all(t -> t >= 0, times) || throw(ArgumentError("times must be nonnegative"))
    op = continuum_operator(q; ngrid=ngrid,
                            angular_prefactor=angular_prefactor)
    decomposition = eigen(op.S)
    overlaps2 = abs2.(decomposition.vectors' * op.sqrtweights)
    [sum(overlaps2 .* exp.(-decomposition.values .* Float64(t))) for t in times]
end

"""High-dimensional DE acceptance for z=ell/sqrt(2d)."""
function de_acceptance(ell::Real)
    x = Float64(ell) / (2sqrt(2.0))
    ccall(:erfc, Cdouble, (Cdouble,), x)
end

"""Two-sided-IAT factor tau_DE/d = factor*Theta(q)."""
function de_clock_factor(ell::Real; two_sided::Bool=true,
                         global_factor::Real=1.0)
    base = 2 / (Float64(ell)^2 * de_acceptance(ell))
    # gamma_DE^2 = ell^2*a/(2d), so two-sided integral contributes 2/gamma^2.
    factor = two_sided ? 2base : base
    Float64(global_factor) * factor
end


"""
Run ordered sequential Gaussian DE/SM and record every coordinate of the
population mean after every sweep. Coordinates are averaged as observables,
not treated as independent replicas. `trace` has shape (d, nsweeps).
Returns acceptance, stationary second-moment diagnostics, and a direct check
of the incrementally maintained population mean. Computation is Float64 even
when the retained trace is Float32.
"""
function gaussian_mean_trace!(trace::AbstractMatrix, L::Int, move::Symbol,
                              tuning::Real, seed::Integer)
    d, nsweeps = size(trace)
    d > 0 && nsweeps > 0 || throw(ArgumentError("empty trace"))
    move in (:DE, :SM) || throw(ArgumentError("move must be DE or SM"))
    L >= d + (move == :DE ? 2 : 1) || throw(ArgumentError("insufficient population"))
    tuning > 0 || throw(ArgumentError("tuning must be positive"))
    rng = MersenneTwister(seed)
    X = randn(rng, d, L)
    mean_x = vec(sum(X; dims=2)) ./ L
    jump = zeros(d)
    z_de = tuning / sqrt(2d)
    a = 1 + tuning / sqrt(d)
    accepted = 0
    moment_sum = 0.0
    moment_count = 0
    @inbounds for t in 1:nsweeps
        for i in 1:L
            j = rand(rng, 1:L-1)
            j += j >= i
            if move == :DE
                k = rand(rng, 1:L-2)
                lo, hi = minmax(i, j)
                k += k >= lo
                k += k >= hi
                @simd for c in 1:d
                    jump[c] = z_de * (X[c,j] - X[c,k])
                end
                log_jacobian = 0.0
            else
                z = ((a-1)*rand(rng)+1)^2/a
                @simd for c in 1:d
                    jump[c] = (z-1) * (X[c,i] - X[c,j])
                end
                log_jacobian = (d-1)*log(z)
            end
            energy = 0.0
            @simd for c in 1:d
                energy += X[c,i]*jump[c] + 0.5jump[c]^2
            end
            if log(rand(rng)) < min(0.0, log_jacobian-energy)
                @simd for c in 1:d
                    X[c,i] += jump[c]
                    mean_x[c] += jump[c]/L
                end
                accepted += 1
            end
        end
        for c in 1:d
            trace[c,t] = mean_x[c]
        end
        if t % 256 == 0 || t == nsweeps
            moment_sum += sum(abs2, X)/(d*L)
            moment_count += 1
        end
    end
    (acceptance=accepted/(L*nsweeps),
     target_second_moment=moment_sum/moment_count,
     mean_tracking_error=maximum(abs.(mean_x-vec(sum(X; dims=2))./L)))
end

"""Log density up to one constant for equal-width 2D Gaussian modes at (+/-D/2,0)."""
function bimodal_logdensity(x::Real, y::Real, separation::Real, sigma::Real, left_mass::Real)
    u=log(left_mass)-((x+separation/2)^2+y^2)/(2sigma^2)
    v=log1p(-left_mass)-((x-separation/2)^2+y^2)/(2sigma^2)
    m=max(u,v)
    m+log1p(exp(-abs(u-v)))
end

"""Exact product-mixture initialization; ordered DE/SM; mean x, mean y, right-half occupancy."""
function bimodal_mean_trace!(trace::AbstractMatrix, L::Int, move::Symbol,
                            tuning::Real, seed::Integer; separation=8.0, sigma=1.0, left_mass=0.8)
    size(trace,1)==3 || throw(ArgumentError("trace must have three rows"))
    L>=4 && size(trace,2)>0 || throw(ArgumentError("invalid ensemble or trace size"))
    move in (:DE,:SM) || throw(ArgumentError("invalid move"))
    0<left_mass<1 && sigma>0 && separation>=0 && tuning>0 || throw(ArgumentError("invalid target/tuning"))
    rng=MersenneTwister(seed);X=sigma.*randn(rng,2,L)
    for i in 1:L
        X[1,i]+=rand(rng)<left_mass ? -separation/2 : separation/2
    end
    logp=[bimodal_logdensity(X[1,i],X[2,i],separation,sigma,left_mass) for i in 1:L]
    a=1+tuning/sqrt(2);zde=tuning/2;accepted=0;crossings=0
    collapsed=0;episodes=0;longest=0;duration=0;right_sum=0.0;xx_sum=0.0;yy_sum=0.0
    n=size(trace,2)
    @inbounds for t in 1:n
        for i in 1:L
            j=rand(rng,1:L-1);j+=j>=i
            if move==:DE
                k=rand(rng,1:L-2);lo,hi=minmax(i,j);k+=k>=lo;k+=k>=hi
                xp=X[1,i]+zde*(X[1,j]-X[1,k]);yp=X[2,i]+zde*(X[2,j]-X[2,k]);jac=0.0
            else
                z=((a-1)*rand(rng)+1)^2/a
                xp=X[1,j]+z*(X[1,i]-X[1,j]);yp=X[2,j]+z*(X[2,i]-X[2,j]);jac=log(z)
            end
            lp=bimodal_logdensity(xp,yp,separation,sigma,left_mass)
            if log(rand(rng))<min(0.0,jac+lp-logp[i])
                crossings+=(xp>0)!=(X[1,i]>0)
                X[1,i]=xp;X[2,i]=yp;logp[i]=lp;accepted+=1
            end
        end
        nr=count(>(0),view(X,1,:));empty_mode=nr==0||nr==L
        if empty_mode
            collapsed+=1;episodes+=duration==0;duration+=1;longest=max(longest,duration)
        else
            duration=0
        end
        trace[1,t]=sum(view(X,1,:))/L;trace[2,t]=sum(view(X,2,:))/L;trace[3,t]=nr/L
        right_sum+=nr/L;xx_sum+=sum(abs2,view(X,1,:))/L;yy_sum+=sum(abs2,view(X,2,:))/L
    end
    (acceptance=accepted/(L*n),crossing_rate=crossings/(L*n),
     collapsed_fraction=collapsed/n,collapse_episodes=episodes,max_collapse_sweeps=longest,
     right_fraction=right_sum/n,x_second_moment=xx_sum/n,y_second_moment=yy_sum/n)
end

"""Unnormalized 2D Rosenbrock log density; x ~ N(mu,1), y|x ~ N(x^2,sigma^2)."""
rosenbrock_logdensity(x::Real,y::Real,sigma::Real;mu=1.0) = -0.5*((x-mu)^2+((y-x^2)/sigma)^2)

"""Exact product initialization and ordered DE/SM. Rows: mean x, mean y, mean standardized residual."""
function rosenbrock_mean_trace!(trace::AbstractMatrix,L::Int,move::Symbol,tuning::Real,
                                seed::Integer;sigma=0.1,mu=1.0)
    size(trace,1)==3 && size(trace,2)>0 && L>=4 || throw(ArgumentError("invalid trace/population"))
    move in (:DE,:SM) && sigma>0 && tuning>0 || throw(ArgumentError("invalid move/parameters"))
    rng=MersenneTwister(seed);X=zeros(2,L)
    for i in 1:L
        X[1,i]=mu+randn(rng);X[2,i]=X[1,i]^2+sigma*randn(rng)
    end
    logp=[rosenbrock_logdensity(X[1,i],X[2,i],sigma;mu=mu) for i in 1:L]
    a=1+tuning/sqrt(2);zde=tuning/2;n=size(trace,2)
    attempts=zeros(Int,2);accepts=zeros(Int,2);streak=zeros(Int,L);longest=0
    sx=0.0;sy=0.0;sxx=0.0;sr2=0.0;maxx=0.0
    @inbounds for t in 1:n
        for i in 1:L
            j=rand(rng,1:L-1);j+=j>=i
            if move==:DE
                k=rand(rng,1:L-2);lo,hi=minmax(i,j);k+=k>=lo;k+=k>=hi
                xp=X[1,i]+zde*(X[1,j]-X[1,k]);yp=X[2,i]+zde*(X[2,j]-X[2,k]);jac=0.0
            else
                z=((a-1)*rand(rng)+1)^2/a
                xp=X[1,j]+z*(X[1,i]-X[1,j]);yp=X[2,j]+z*(X[2,i]-X[2,j]);jac=log(z)
            end
            b=abs(X[1,i]-mu)>2 ? 2 : 1;attempts[b]+=1
            lp=rosenbrock_logdensity(xp,yp,sigma;mu=mu)
            if log(rand(rng))<min(0.0,jac+lp-logp[i])
                X[1,i]=xp;X[2,i]=yp;logp[i]=lp;accepts[b]+=1;streak[i]=0
            else
                streak[i]+=1;longest=max(longest,streak[i])
            end
        end
        xx=0.0;yy=0.0;rr=0.0;xx2=0.0;rr2=0.0
        for i in 1:L
            x=X[1,i];y=X[2,i];r=(y-x^2)/sigma
            xx+=x;yy+=y;rr+=r;xx2+=x*x;rr2+=r*r;maxx=max(maxx,abs(x-mu))
        end
        trace[1,t]=xx/L;trace[2,t]=yy/L;trace[3,t]=rr/L
        sx+=xx/L;sy+=yy/L;sxx+=xx2/L;sr2+=rr2/L
    end
    (acceptance=sum(accepts)/(L*n),bulk_attempts=attempts[1],tail_attempts=attempts[2],
     bulk_accepted=accepts[1],tail_accepted=accepts[2],mean_x=sx/n,mean_y=sy/n,
     x_second_moment=sxx/n,residual_second_moment=sr2/n,
     max_abs_standard_x=maxx,longest_rejection_streak=longest)
end


end # module
