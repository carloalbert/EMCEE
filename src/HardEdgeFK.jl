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

end # module
