module HardEdgeFK

using LinearAlgebra
using Random
using Statistics

export AnalysisConfig, SpectrumResult, sample_wishart_spectrum,
       mp_quantile_spectrum, killed_label_operator, analyze_spectrum,
       log_energy_grid, aggregate_curves, local_log_slope,
       run_static_analysis, write_results, make_plots,
       ContinuumResult, continuum_operator, solve_continuum, continuum_acf,
       delta_grid, de_acceptance, de_clock_factor, sm_clock_factor,
       sm_scaled_acceptance, sm_scaled_mobility, sm_scaled_clock_factor,
       read_empirical_csv, fit_vertical_factor, interpolate_curve,
       run_universal_curve, write_universal_curve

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

"""Logarithmic manuscript-grid delta_draft=L/d-1, with optional anchors."""
function delta_grid(; lo::Real=0.03, hi::Real=50.0, n::Int=90,
                    anchors::AbstractVector{<:Real}=Float64[])
    lo > 0 && hi > lo || throw(ArgumentError("require 0 < lo < hi"))
    base = exp.(range(log(Float64(lo)), log(Float64(hi)); length=n))
    raw = sort(vcat(base, Float64.(anchors)))
    out = Float64[]
    for x in raw
        if isempty(out) || abs(x-last(out)) > 32eps(Float64)*max(1.0,abs(x))
            push!(out, x)
        end
    end
    out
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
Stretch-move clock for fixed g(z) proportional to z^(-1/2) on [1/a,a].
Returns the factor in tau_SM/d^(3/2)=factor*Theta. Set `global_factor`
to fit clock conventions without changing the continuum shape.
"""
function sm_clock_factor(a::Real=2.0; two_sided::Bool=true,
                         global_factor::Real=1.0)
    a = Float64(a)
    a > 1 || throw(ArgumentError("stretch range a must exceed one"))
    g1 = 1 / (2(sqrt(a)-inv(sqrt(a))))
    acceptance_integral = 32 / (9sqrt(3.0)) * sqrt(2/pi)
    mobility = g1 * acceptance_integral
    base = inv(mobility)
    Float64(global_factor) * (two_sided ? 2base : base)
end

"""
Large-`d` mean acceptance of the stretch move when
`a_d = 1 + rho/sqrt(d)`.  In this limit `u=sqrt(d)(z-1)` is uniform on
`[-rho,rho]`, and its conditional acceptance is
`erfc(sqrt(3/8)*abs(u))`.
"""
function sm_scaled_acceptance(rho::Real=1.0)
    rho = Float64(rho)
    rho > 0 || throw(ArgumentError("scaled stretch range rho must be positive"))
    b = sqrt(3.0 / 8.0)
    x = b * rho
    y = x^2
    complementary = ccall(:erfc, Cdouble, (Cdouble,), x)
    complementary - expm1(-y) / (x * sqrt(pi))
end

"""
Large-`d` stretch-move mobility numerator for
`a_d = 1 + rho/sqrt(d)`:

`m(rho) = E[u^2 alpha(u)]`, with `u` uniform on `[-rho,rho]`.

The common-covariance diffusion has `gamma^2=m(rho)/d`.
"""
function sm_scaled_mobility(rho::Real=1.0)
    rho = Float64(rho)
    rho > 0 || throw(ArgumentError("scaled stretch range rho must be positive"))
    b = sqrt(3.0 / 8.0)
    x = b * rho
    y = x^2
    complementary = ccall(:erfc, Cdouble, (Cdouble,), x)
    tail = if y < 1e-4
        y^2 * (1/2 - y/3 + y^2/8 - y^3/30)
    else
        -expm1(-y) - y * exp(-y)
    end
    rho^2 * complementary / 3 +
        tail / (3b^3 * sqrt(pi) * rho)
end


"""Factor in `tau_SM/d = factor*Theta` for `a_d=1+rho/sqrt(d)`."""
function sm_scaled_clock_factor(rho::Real=1.0; two_sided::Bool=true,
                                global_factor::Real=1.0)
    base = inv(sm_scaled_mobility(rho))
    Float64(global_factor) * (two_sided ? 2base : base)
end

"""Linear interpolation of y(delta) on a sorted positive delta grid."""
function interpolate_curve(delta, y, x::Real)
    x = Float64(x)
    x <= first(delta) && return first(y)
    x >= last(delta) && return last(y)
    k = searchsortedfirst(delta, x)
    t = (log(x)-log(delta[k-1]))/(log(delta[k])-log(delta[k-1]))
    (1-t)*y[k-1] + t*y[k]
end


"""Read the deliberately simple empirical-overlay CSV without CSV.jl."""
function read_empirical_csv(path::AbstractString)
    isfile(path) || return NamedTuple[]
    lines = filter(x -> !isempty(strip(x)) && !startswith(strip(x), '#'), readlines(path))
    isempty(lines) && return NamedTuple[]
    names = Symbol.(strip.(split(first(lines), ',')))
    rows = NamedTuple[]
    for line in Iterators.drop(lines, 1)
        vals = strip.(split(line, ','))
        length(vals) == length(names) || continue
        parsed = map(vals) do v
            isempty(v) ? NaN : something(tryparse(Float64, v), NaN)
        end
        push!(rows, NamedTuple{Tuple(names)}(Tuple(parsed)))
    end
    rows
end

"""Least-squares vertical factor y ~= factor*Theta(delta), ignoring NaNs."""
function fit_vertical_factor(rows, delta, theta, field::Symbol)
    xx = Float64[]; yy = Float64[]
    for row in rows
        hasproperty(row, :delta_draft) && hasproperty(row, field) || continue
        x, y = row.delta_draft, getproperty(row, field)
        isfinite(x) && isfinite(y) || continue
        push!(xx, interpolate_curve(delta, theta, x)); push!(yy, y)
    end
    isempty(xx) && return NaN
    dot(xx, yy) / dot(xx, xx)
end

"""Calculate the complete dimensionless universal curve and clock predictions."""
function run_universal_curve(deltas::AbstractVector{<:Real}; ngrid::Int=160,
                             angular_prefactor::Real=4.0, ell::Real=2.38,
                             stretch_a::Real=2.0, two_sided::Bool=true,
                             de_global_factor::Real=1.0,
                             sm_global_factor::Real=1.0)
    results = ContinuumResult[]
    for dd in deltas
        q = inv(1 + Float64(dd))
        push!(results, solve_continuum(q; ngrid=ngrid,
              angular_prefactor=angular_prefactor, delta_draft=dd))
    end
    de_factor = de_clock_factor(ell; two_sided=two_sided,
                                global_factor=de_global_factor)
    sm_factor = sm_clock_factor(stretch_a; two_sided=two_sided,
                                global_factor=sm_global_factor)
    (results=results, de_factor=de_factor, sm_factor=sm_factor,
     tau_de_over_d=de_factor .* getfield.(results, :theta),
     tau_sm_over_d32=sm_factor .* getfield.(results, :theta))
end

function write_universal_curve(path::AbstractString, curve)
    mkpath(dirname(path))
    r = curve.results
    _write_csv(path,
        ["delta_draft","delta_frac","q","Theta","Theta_spectral",
         "slowest_rate","linear_residual","spectral_relative_error",
         "weight_error","ngrid","tau_DE_over_d","tau_SM_over_d32"],
        getfield.(r,:delta_draft), getfield.(r,:delta_frac), getfield.(r,:q),
        getfield.(r,:theta), getfield.(r,:theta_spectral),
        getfield.(r,:slowest_rate), getfield.(r,:residual),
        getfield.(r,:spectral_relative_error), getfield.(r,:weight_error),
        getfield.(r,:ngrid), curve.tau_de_over_d, curve.tau_sm_over_d32)
    nothing
end

"""Configuration for the quenched hard-edge calculation."""
Base.@kwdef struct AnalysisConfig
    dimensions::Vector{Int} = [64, 96, 128, 192, 256]
    nsamples::Int = 100
    gamma::Float64 = 1.0
    # n = d + rectangularity. Set to zero for the q=1 square ensemble.
    rectangularity::Int = 0
    b_values::Vector{Float64} = [0.25, 0.4, 0.55, 0.7, 0.85]
    grid_size::Int = 240
    energy_floor_factor::Float64 = 2.0
    energy_ceiling::Float64 = 0.5
    slope_ratio::Float64 = 1.35
    seed::Int = 12345
end

"""Eigenvalues, ACF spectral weights, and cumulative weighted measure."""
struct SpectrumResult
    energies::Vector{Float64}
    weights::Vector{Float64}
end

"""
Sample eigenvalues of C = X*X'/n for X in R^(d x n), X_ij ~ N(0,1).
At n=d this is the square real Wishart/Laguerre ensemble at the hard edge.
"""
function sample_wishart_spectrum(d::Int; n::Int=d,
                                  rng::AbstractRNG=Random.default_rng())
    n >= d || throw(ArgumentError("n must be at least d for a full-rank spectrum"))
    X = randn(rng, d, n)
    return eigvals!(Symmetric((X * X') / n))
end

"""
Deterministic Marchenko--Pastur midpoint quantiles for aspect ratio q=d/n.
The theta parametrization removes the square-root endpoint singularities.
"""
function mp_quantile_spectrum(d::Int; q::Float64=1.0, ntheta::Int=max(20_000, 100d))
    0 < q <= 1 || throw(ArgumentError("q must lie in (0,1]"))
    theta = collect(range(0.0, pi; length=ntheta))
    lambda = @. 1 + q - 2sqrt(q) * cos(theta)
    density_theta = similar(theta)
    @inbounds for k in eachindex(theta)
        if lambda[k] <= eps(Float64)
            density_theta[k] = 2 / pi
        else
            density_theta[k] = 2sin(theta[k])^2 / (pi * lambda[k])
        end
    end
    cdf = zeros(ntheta)
    @inbounds for k in 2:ntheta
        cdf[k] = cdf[k-1] + (theta[k]-theta[k-1]) *
                 (density_theta[k]+density_theta[k-1]) / 2
    end
    cdf ./= cdf[end]
    targets = ((1:d) .- 0.5) ./ d
    result = Vector{Float64}(undef, d)
    @inbounds for i in eachindex(targets)
        k = clamp(searchsortedfirst(cdf, targets[i]), 2, ntheta)
        a = (targets[i]-cdf[k-1]) / (cdf[k]-cdf[k-1])
        result[i] = (1-a)*lambda[k-1] + a*lambda[k]
    end
    result
end

"""
Construct H_omega = -Q_omega + gamma^2*diag(lambda), where
r_ij = (4 gamma^2/d) lambda_i lambda_j/(lambda_i-lambda_j)^2.
H is symmetric and positive definite for strictly positive distinct eigenvalues.
"""
function killed_label_operator(lambda::AbstractVector{<:Real}; gamma::Real=1.0)
    d = length(lambda)
    H = zeros(Float64, d, d)
    prefactor = 4Float64(gamma)^2 / d
    @inbounds for j in 2:d, i in 1:j-1
        gap = Float64(lambda[j] - lambda[i])
        gap == 0 && throw(ArgumentError("repeated eigenvalues make labeled eigenvectors undefined"))
        rate = prefactor * Float64(lambda[i]) * Float64(lambda[j]) / gap^2
        H[i,i] += rate
        H[j,j] += rate
        H[i,j] = -rate
        H[j,i] = -rate
    end
    @inbounds for i in 1:d
        H[i,i] += Float64(gamma)^2 * Float64(lambda[i])
    end
    Symmetric(H)
end

"""
Diagonalize H and compute weights |<1,psi_n>_mu|^2, mu_i=1/d.
LAPACK eigenvectors have Euclidean norm one, hence weight=(sum psi)^2/d.
"""
function analyze_spectrum(lambda::AbstractVector{<:Real}; gamma::Real=1.0)
    F = eigen(killed_label_operator(sort(Float64.(lambda)); gamma=gamma))
    weights = vec(sum(F.vectors; dims=1)).^2 ./ length(lambda)
    weights ./= sum(weights) # removes only roundoff; exact sum is one
    SpectrumResult(F.values, weights)
end

"""Evaluate N1(E)=sum_{E_n<=E} w_n on an arbitrary sorted grid."""
function cumulative_measure(result::SpectrumResult, grid::AbstractVector{<:Real})
    order = sortperm(result.energies)
    energies = result.energies[order]
    cumweights = cumsum(result.weights[order])
    out = zeros(Float64, length(grid))
    @inbounds for k in eachindex(grid)
        j = searchsortedlast(energies, grid[k])
        out[k] = j == 0 ? 0.0 : cumweights[j]
    end
    out
end

function log_energy_grid(d::Int, cfg::AnalysisConfig)
    lo = cfg.energy_floor_factor / d
    hi = cfg.energy_ceiling
    lo < hi || throw(ArgumentError("energy grid is empty for d=$d"))
    exp.(range(log(lo), log(hi); length=cfg.grid_size))
end

"""Centered finite-difference estimate d log(y)/d log(x); NaN at zeros."""
function local_log_slope(x::AbstractVector, y::AbstractVector)
    n = length(x)
    beta = fill(NaN, n)
    @inbounds for i in 2:n-1
        if y[i-1] > 0 && y[i+1] > 0
            beta[i] = (log(y[i+1])-log(y[i-1])) / (log(x[i+1])-log(x[i-1]))
        end
    end
    beta
end

"""
Aggregate sample curves. `typical` is the pointwise median (robust and defined
when individual step CDFs are zero); `geometric` is reported only where every
sample is positive, avoiding an arbitrary pseudocount.
"""
function aggregate_curves(curves::AbstractMatrix)
    annealed = vec(mean(curves; dims=2))
    typical = [median(@view curves[i,:]) for i in axes(curves,1)]
    geometric = [all((@view curves[i,:]) .> 0) ?
                 exp(mean(log.(@view curves[i,:]))) : NaN
                 for i in axes(curves,1)]
    (annealed=annealed, typical=typical, geometric=geometric)
end

function _beta_at(grid, curve, E, ratio)
    lo, hi = E/ratio, E*ratio
    (lo < first(grid) || hi > last(grid)) && return NaN
    # linear interpolation in log E and N; undefined across zero plateaus
    function loginterp(x)
        k = clamp(searchsortedfirst(grid, x), 2, length(grid))
        curve[k-1] > 0 && curve[k] > 0 || return NaN
        a = (log(x)-log(grid[k-1]))/(log(grid[k])-log(grid[k-1]))
        (1-a)*log(curve[k-1]) + a*log(curve[k])
    end
    yl, yh = loginterp(lo), loginterp(hi)
    (isfinite(yl) && isfinite(yh)) ? (yh-yl)/log(hi/lo) : NaN
end

"""Run quenched Wishart samples and the deterministic MP-quantile baseline."""
function run_static_analysis(cfg::AnalysisConfig)
    results = Dict{Int,NamedTuple}()
    master = MersenneTwister(cfg.seed)
    seeds = rand(master, UInt, sum(cfg.nsamples for _ in cfg.dimensions))
    seedpos = 1
    for d in cfg.dimensions
        n = d + cfg.rectangularity
        q = d/n
        grid = log_energy_grid(d, cfg)
        curves = Matrix{Float64}(undef, length(grid), cfg.nsamples)
        minrates = Vector{Float64}(undef, cfg.nsamples)
        for s in 1:cfg.nsamples
            rng = MersenneTwister(seeds[seedpos]); seedpos += 1
            spec = sample_wishart_spectrum(d; n=n, rng=rng)
            sr = analyze_spectrum(spec; gamma=cfg.gamma)
            curves[:,s] = cumulative_measure(sr, grid)
            minrates[s] = first(sr.energies)
        end
        agg = aggregate_curves(curves)
        mp_spec = mp_quantile_spectrum(d; q=q)
        mp_sr = analyze_spectrum(mp_spec; gamma=cfg.gamma)
        mp_curve = cumulative_measure(mp_sr, grid)
        bdiag = [(b=b, E=d^(-b),
                  beta_ann=_beta_at(grid, agg.annealed, d^(-b), cfg.slope_ratio),
                  beta_typ=_beta_at(grid, agg.typical, d^(-b), cfg.slope_ratio),
                  beta_mp=_beta_at(grid, mp_curve, d^(-b), cfg.slope_ratio))
                 for b in cfg.b_values]
        results[d] = (q=q, grid=grid, curves=curves, aggregate=agg,
                      beta_ann=local_log_slope(grid, agg.annealed),
                      beta_typ=local_log_slope(grid, agg.typical),
                      beta_mp=local_log_slope(grid, mp_curve),
                      mp_curve=mp_curve, bdiag=bdiag, minrates=minrates)
    end
    results
end

function _write_csv(path, header, columns...)
    open(path, "w") do io
        println(io, join(header, ','))
        for row in zip(columns...)
            println(io, join(row, ','))
        end
    end
end

"""Write machine-readable curves and double-scaling diagnostics."""
function write_results(outdir::AbstractString, cfg::AnalysisConfig, results)
    mkpath(outdir)
    open(joinpath(outdir, "config.txt"), "w") do io
        show(io, "text/plain", cfg); println(io)
    end
    diag_rows = Tuple[]
    for d in sort(collect(keys(results)))
        r = results[d]
        _write_csv(joinpath(outdir, "spectral_measure_d$(d).csv"),
                   ["E","N1_annealed","N1_typical_median","N1_geometric","N1_MP",
                    "beta_annealed","beta_typical","beta_MP"],
                   r.grid, r.aggregate.annealed, r.aggregate.typical,
                   r.aggregate.geometric, r.mp_curve,
                   r.beta_ann, r.beta_typ, r.beta_mp)
        for x in r.bdiag
            push!(diag_rows, (d, r.q, x.b, x.E, x.beta_ann, x.beta_typ, x.beta_mp,
                              mean(r.minrates), median(r.minrates)))
        end
    end
    cols = [getindex.(diag_rows, i) for i in 1:9]
    _write_csv(joinpath(outdir, "double_scaling.csv"),
               ["d","q","b","E_d_minus_b","beta_annealed","beta_typical",
                "beta_MP","mean_min_rate","median_min_rate"], cols...)
    nothing
end

"""Create plots when Plots.jl is installed; analysis itself has no plotting dependency."""
function make_plots(outdir::AbstractString, results)
    try
        @eval import Plots
    catch err
        @warn "Plots.jl unavailable; CSV output was still produced" exception=(err, catch_backtrace())
        return false
    end
    mkpath(outdir)
    p1 = Plots.plot(xscale=:log10, yscale=:log10, xlabel="E", ylabel="N1(E)",
                    title="ACF-weighted cumulative spectral measure")
    p2 = Plots.plot(xscale=:log10, xlabel="E", ylabel="beta_eff(E)", ylim=(0,2),
                    title="Local spectral exponent")
    for d in sort(collect(keys(results)))
        r = results[d]
        Plots.plot!(p1, r.grid, r.aggregate.annealed; label="annealed d=$d")
        Plots.plot!(p1, r.grid, r.aggregate.typical; ls=:dash, label="typical d=$d")
        Plots.plot!(p1, r.grid, r.mp_curve; ls=:dot, label="MP d=$d")
        Plots.plot!(p2, r.grid, r.beta_ann; label="annealed d=$d")
        Plots.plot!(p2, r.grid, r.beta_typ; ls=:dash, label="typical d=$d")
    end
    Plots.savefig(p1, joinpath(outdir, "N1_typical_vs_annealed.png"))
    Plots.savefig(p2, joinpath(outdir, "beta_eff.png"))

    rows = [(d, x.b, x.beta_ann, x.beta_typ, x.beta_mp)
            for d in sort(collect(keys(results))) for x in results[d].bdiag]
    p3 = Plots.plot(xlabel="1/d", ylabel="beta_eff(E=d^-b)", title="Double-scaling diagnostic")
    for b in sort(unique(getindex.(rows,2)))
        rr = filter(x -> x[2] == b, rows)
        Plots.plot!(p3, 1.0 ./ getindex.(rr,1), getindex.(rr,3); marker=:circle, label="ann b=$b")
        Plots.plot!(p3, 1.0 ./ getindex.(rr,1), getindex.(rr,4); marker=:diamond, ls=:dash,
                    label="typ b=$b")
    end
    Plots.savefig(p3, joinpath(outdir, "double_scaling_beta.png"))

    # If N1(E) ~ A*E with a finite-size cutoff E_min ~ 1/d, then plotting
    # d*N1 against d*E exposes the microscopic crossover and should collapse.
    p4 = Plots.plot(xscale=:log10, yscale=:log10, xlabel="d E", ylabel="d N1(E)",
                    title="Hard-edge finite-size collapse")
    for d in sort(collect(keys(results)))
        r = results[d]
        Plots.plot!(p4, d .* r.grid, d .* r.aggregate.annealed; label="annealed d=$d")
        Plots.plot!(p4, d .* r.grid, d .* r.aggregate.typical; ls=:dash,
                    label="typical d=$d")
    end
    Plots.savefig(p4, joinpath(outdir, "hard_edge_collapse.png"))
    true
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

"""Rosenbrock initialization, either exact product target or a mode-centered local Gaussian cloud."""
function rosenbrock_initial_cloud(L::Int,sigma::Real,seed::Integer;epsilon=.05,initial=:underdispersed)
    L>=4 && sigma>0 && epsilon>0 || throw(ArgumentError("invalid initialization"))
    initial in (:underdispersed,:stationary) || throw(ArgumentError("invalid initial law"))
    Z=randn(MersenneTwister(seed),2,L);X=similar(Z)
    if initial==:underdispersed
        Z .-= sum(Z;dims=2)./L
        Z .*= sqrt(L/(L-1))
        for i in 1:L
            X[1,i]=1+epsilon*Z[1,i]
            X[2,i]=1+2epsilon*Z[1,i]+epsilon*sigma*Z[2,i]
        end
    else
        for i in 1:L;X[1,i]=1+Z[1,i];X[2,i]=X[1,i]^2+sigma*Z[2,i];end
    end
    X
end

"""Save full Rosenbrock populations at specified sweep times, including zero; separate initial/proposal RNGs."""
function rosenbrock_snapshots!(snapshots::AbstractArray{T,3},times::Vector{Int},move::Symbol,
                              tuning::Real,initial_seed::Integer,proposal_seed::Integer;
                              sigma=.1,epsilon=.05,initial=:underdispersed) where T
    L=size(snapshots,2)
    size(snapshots,1)==2 && size(snapshots,3)==length(times) || throw(ArgumentError("snapshot shape"))
    first(times)==0 && all(diff(times).>0) || throw(ArgumentError("times must start at zero and increase"))
    move in (:DE,:SM) && tuning>0 || throw(ArgumentError("invalid move/tuning"))
    X=rosenbrock_initial_cloud(L,sigma,initial_seed;epsilon=epsilon,initial=initial)
    rng=MersenneTwister(proposal_seed);snapshots[:,:,1]=X
    logp=[rosenbrock_logdensity(X[1,i],X[2,i],sigma) for i in 1:L]
    a=1+tuning/sqrt(2);zde=tuning/2;accepted=0;streak=zeros(Int,L);longest=0;next=2
    for t in 1:last(times)
        @inbounds for i in 1:L
            j=rand(rng,1:L-1);j+=j>=i
            if move==:DE
                k=rand(rng,1:L-2);lo,hi=minmax(i,j);k+=k>=lo;k+=k>=hi
                xp=X[1,i]+zde*(X[1,j]-X[1,k]);yp=X[2,i]+zde*(X[2,j]-X[2,k]);jac=0.0
            else
                z=((a-1)*rand(rng)+1)^2/a
                xp=X[1,j]+z*(X[1,i]-X[1,j]);yp=X[2,j]+z*(X[2,i]-X[2,j]);jac=log(z)
            end
            lp=rosenbrock_logdensity(xp,yp,sigma)
            if log(rand(rng))<min(0.,jac+lp-logp[i])
                X[1,i]=xp;X[2,i]=yp;logp[i]=lp;accepted+=1;streak[i]=0
            else
                streak[i]+=1;longest=max(longest,streak[i])
            end
        end
        if next<=length(times) && t==times[next]
            snapshots[:,:,next]=X;next+=1
        end
    end
    (acceptance=accepted/(L*max(last(times),1)),longest_rejection_streak=longest)
end

end # module
