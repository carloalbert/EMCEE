#!/usr/bin/env julia

using LinearAlgebra
using Statistics

include(joinpath(@__DIR__, "..", "src", "HardEdgeFK.jl"))
using .HardEdgeFK

function argvalue(flag, default)
    i = findfirst(==(flag), ARGS)
    isnothing(i) || i == length(ARGS) ? default : ARGS[i+1]
end

ngrid = parse(Int, argvalue("--ngrid", "144"))
ndelta = parse(Int, argvalue("--ndelta", "72"))
ell = parse(Float64, argvalue("--ell", "2.38"))
stretch_a = parse(Float64, argvalue("--stretch-a", "2.0"))
outdir = abspath(argvalue("--out", joinpath(@__DIR__, "..", "outputs", "universal_curve")))
empirical_path = abspath(argvalue("--empirical", joinpath(@__DIR__, "..", "data", "fig2_empirical.csv")))

anchors = [0.03, 0.05, 0.075, 0.1, 0.15, 0.2, 0.3, 0.5, 0.75,
           1.0, 1.5, 2.0, 3.0, 5.0, 10.0, 20.0, 50.0]
deltas = delta_grid(lo=0.03, hi=50.0, n=ndelta, anchors=anchors)
curve = run_universal_curve(deltas; ngrid=ngrid, ell=ell,
                            stretch_a=stretch_a, two_sided=true)
mkpath(outdir)
write_universal_curve(joinpath(outdir, "universal_curve.csv"), curve)

rows = read_empirical_csv(empirical_path)
theta = getfield.(curve.results, :theta)
de_fit = fit_vertical_factor(rows, deltas, theta, :tau_DE_over_d)
sm_fit = fit_vertical_factor(rows, deltas, theta, :tau_SM_over_d32)

open(joinpath(outdir, "normalization.txt"), "w") do io
    println(io, "Dimensionless operator: Hhat = H/gamma^2")
    println(io, "Theta(q) = <1,Hhat^-1 1> (one-sided dimensionless IAT)")
    println(io, "Manuscript convention: tau = 1 + 2 sum_{lag>=1} R(lag)")
    println(io, "DE: z=ell/sqrt(2d), acceptance=2Phi(-ell/2)")
    println(io, "ell=$ell")
    println(io, "a_DE=$(de_acceptance(ell))")
    println(io, "tau_DE/d factor=$(curve.de_factor)")
    println(io, "stretch_a=$stretch_a")
    println(io, "tau_SM/d^(3/2) semi-analytic factor=$(curve.sm_factor)")
    println(io, "fitted DE vertical factor=$de_fit")
    println(io, "fitted SM vertical factor=$sm_fit")
end

function writecsv(path, header, rows)
    open(path, "w") do io
        println(io, join(header, ','))
        for r in rows
            println(io, join(r, ','))
        end
    end
end

# Small-delta fits. The power fit is descriptive; the log fit is the theory.
mask = deltas .<= 0.30
x = deltas[mask]; y = theta[mask]
Xlog = hcat(ones(length(x)), log.(1 ./ x))
coeflog = Xlog \ y
Xpow = hcat(ones(length(x)), -log.(x))
coefpow = Xpow \ log.(y)
ylog = Xlog * coeflog
ypow = exp.(Xpow * coefpow)
rsslog = sum(abs2, y-ylog)
rsspow = sum(abs2, y-ypow)
writecsv(joinpath(outdir, "small_delta_fits.csv"),
         ["model","parameter_1","parameter_2","rss"],
         [("A+B_log",coeflog[1],coeflog[2],rsslog),
          ("C_delta_minus_p",exp(coefpow[1]),coefpow[2],rsspow)])

# A deeper small-gap run validates the asymptotic logarithm separately from
# the manuscript-range crossover fit. A finer grid is used because convergence
# becomes slower as the lower MP edge approaches zero.
asym_deltas = [0.003, 0.004, 0.005, 0.0075, 0.01, 0.015, 0.02, 0.03]
asym_ngrid = max(256, ngrid)
asym = run_universal_curve(asym_deltas; ngrid=asym_ngrid, ell=ell,
                           stretch_a=stretch_a)
ay = getfield.(asym.results,:theta)
aX = hcat(ones(length(asym_deltas)), log.(1 ./ asym_deltas))
acoef = aX \ ay
aresid = ay-aX*acoef
writecsv(joinpath(outdir,"asymptotic_validation.csv"),
         ["delta_draft","delta_frac","q","Theta","log_inverse_delta",
          "log_fit","residual","ngrid"],
         [(r.delta_draft,r.delta_frac,r.q,r.theta,log(1/r.delta_draft),
           acoef[1]+acoef[2]*log(1/r.delta_draft),aresid[k],asym_ngrid)
          for (k,r) in enumerate(asym.results)])

# Grid convergence on a compact grid that spans both asymptotic ends.
conv_deltas = [0.03, 0.05, 0.1, 0.2, 0.5, 1.0, 3.0, 10.0, 50.0]
conv_sizes = [48, 72, 96, 120, 192, 256, 384, ngrid]
conv_rows = Tuple[]
for n in unique(sort(conv_sizes))
    cc = run_universal_curve(conv_deltas; ngrid=n, ell=ell,
                             stretch_a=stretch_a)
    for r in cc.results
        push!(conv_rows, (n,r.delta_draft,r.delta_frac,r.q,r.theta,
                          r.theta_spectral,r.slowest_rate,r.residual,
                          r.spectral_relative_error))
    end
end
writecsv(joinpath(outdir, "grid_convergence.csv"),
         ["ngrid","delta_draft","delta_frac","q","Theta","Theta_spectral",
          "slowest_rate","linear_residual","spectral_relative_error"], conv_rows)

# Publication-friendly, dependency-free SVG helpers.
function svg_plot(path; series, xlabel, ylabel, title,
                  xlog=true, ylog=false, width=920, height=620)
    left, right, top, bottom = 92.0, 32.0, 54.0, 76.0
    tx(v) = xlog ? log10(v) : v
    ty(v) = ylog ? log10(v) : v
    allx = reduce(vcat, [tx.(s.x[s.x .> 0]) for s in series])
    ally = reduce(vcat, [ty.(s.y[(s.x .> 0) .& (s.y .> 0)]) for s in series])
    xmin,xmax = extrema(allx); ymin,ymax = extrema(ally)
    dx=max(xmax-xmin,eps()); dy=max(ymax-ymin,eps())
    X(v)=left+(tx(v)-xmin)/dx*(width-left-right)
    Y(v)=top+(ymax-ty(v))/dy*(height-top-bottom)
    colors=["#1f4e79","#c44e52","#2a9d8f","#9467bd","#e69f00","#555555"]
    open(path,"w") do io
        println(io,"<svg xmlns='http://www.w3.org/2000/svg' width='$width' height='$height' viewBox='0 0 $width $height'>")
        println(io,"<rect width='100%' height='100%' fill='white'/>")
        println(io,"<style>text{font-family:Helvetica,Arial,sans-serif;fill:#222}.axis{stroke:#222;stroke-width:1.4}.grid{stroke:#ddd;stroke-width:1}.curve{fill:none;stroke-width:2.7}</style>")
        for k in 0:5
            yy=top+k*(height-top-bottom)/5
            val=ymax-k*dy/5
            label=ylog ? "10^$(round(val,digits=2))" : string(round(val,digits=3))
            println(io,"<line class='grid' x1='$left' y1='$yy' x2='$(width-right)' y2='$yy'/><text x='$(left-10)' y='$(yy+5)' text-anchor='end' font-size='13'>$label</text>")
        end
        for k in 0:5
            xx=left+k*(width-left-right)/5
            val=xmin+k*dx/5
            label=xlog ? string(round(10.0^val,sigdigits=3)) : string(round(val,digits=3))
            println(io,"<line class='grid' x1='$xx' y1='$top' x2='$xx' y2='$(height-bottom)'/><text x='$xx' y='$(height-bottom+24)' text-anchor='middle' font-size='13'>$label</text>")
        end
        println(io,"<line class='axis' x1='$left' y1='$(height-bottom)' x2='$(width-right)' y2='$(height-bottom)'/><line class='axis' x1='$left' y1='$top' x2='$left' y2='$(height-bottom)'/>")
        for (k,s) in enumerate(series)
            ok=(s.x .> 0) .& (s.y .> 0)
            pts=join(["$(X(a)),$(Y(b))" for (a,b) in zip(s.x[ok],s.y[ok])]," ")
            color=colors[mod1(k,length(colors))]
            println(io,"<polyline class='curve' stroke='$color' points='$pts'/>")
            ly=top+22*(k-1)
            println(io,"<line x1='$(width-245)' y1='$ly' x2='$(width-215)' y2='$ly' stroke='$color' stroke-width='3'/><text x='$(width-205)' y='$(ly+5)' font-size='14'>$(s.label)</text>")
        end
        println(io,"<text x='$(width/2)' y='28' text-anchor='middle' font-size='20' font-weight='bold'>$title</text>")
        println(io,"<text x='$(width/2)' y='$(height-18)' text-anchor='middle' font-size='16'>$xlabel</text>")
        println(io,"<text transform='translate(24 $(height/2)) rotate(-90)' text-anchor='middle' font-size='16'>$ylabel</text></svg>")
    end
end

svg_plot(joinpath(outdir,"theta_vs_delta.svg"),
         series=[(x=deltas,y=theta,label="continuum Theta")],
         xlabel="delta_draft = L/d - 1",ylabel="Theta(q)",
         title="Universal covariance Feynman-Kac curve",xlog=true,ylog=false)

pred_series=[(x=deltas,y=curve.tau_de_over_d,label="DE semi-analytic clock"),
             (x=deltas,y=curve.tau_sm_over_d32,label="SM semi-analytic clock")]
if isfinite(de_fit); push!(pred_series,(x=deltas,y=de_fit.*theta,label="DE fitted clock")); end
if isfinite(sm_fit); push!(pred_series,(x=deltas,y=sm_fit.*theta,label="SM fitted clock")); end
if !isempty(rows)
    ex=Float64[]; eyde=Float64[]; eysm=Float64[]
    for r in rows
        isfinite(r.delta_draft) || continue
        if hasproperty(r,:tau_DE_over_d) && isfinite(r.tau_DE_over_d)
            push!(ex,r.delta_draft); push!(eyde,r.tau_DE_over_d)
        end
    end
    !isempty(eyde) && push!(pred_series,(x=copy(ex),y=eyde,label="DE empirical"))
    empty!(ex)
    for r in rows
        isfinite(r.delta_draft) || continue
        if hasproperty(r,:tau_SM_over_d32) && isfinite(r.tau_SM_over_d32)
            push!(ex,r.delta_draft); push!(eysm,r.tau_SM_over_d32)
        end
    end
    !isempty(eysm) && push!(pred_series,(x=copy(ex),y=eysm,label="SM empirical"))
end
svg_plot(joinpath(outdir,"sampler_predictions.svg"),series=pred_series,
         xlabel="delta_draft = L/d - 1",ylabel="rescaled two-sided IAT",
         title="Eq. (9) shape and sampler clocks",xlog=true,ylog=true)

svg_plot(joinpath(outdir,"small_delta_log_vs_power.svg"),
         series=[(x=x,y=y,label="continuum"),(x=x,y=ylog,label="A+B log(1/delta)"),
                 (x=x,y=ypow,label="C delta^(-p)")],
         xlabel="delta_draft",ylabel="Theta(q)",
         title="Small-gap asymptotics",xlog=true,ylog=false)

for dd in conv_deltas
    rr=filter(r->r[2]==dd,conv_rows)
    svg_plot(joinpath(outdir,"grid_convergence_delta_$(replace(string(dd),'.'=>'p')).svg"),
             series=[(x=Float64[getindex.(rr,1)...],y=Float64[getindex.(rr,5)...],label="Theta")],
             xlabel="quadrature grid size",ylabel="Theta(q)",
             title="Grid convergence, delta=$dd",xlog=false,ylog=false)
end

println("Wrote universal curve and diagnostics to $outdir")
println("max direct-vs-spectral relative error = ", maximum(getfield.(curve.results,:spectral_relative_error)))
println("max linear residual = ", maximum(getfield.(curve.results,:residual)))
println("small-delta log fit: A=$(coeflog[1]), B=$(coeflog[2]), RSS=$rsslog")
println("small-delta power fit: C=$(exp(coefpow[1])), p=$(coefpow[2]), RSS=$rsspow")
println("deep asymptotic log fit: A=$(acoef[1]), B=$(acoef[2]), RSS=$(sum(abs2,aresid)), ngrid=$asym_ngrid")
