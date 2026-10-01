#!/usr/bin/env julia

using DelimitedFiles
using LinearAlgebra
using Printf
using Statistics

const ROOT = normpath(joinpath(@__DIR__, ".."))
const OUTDIR = get(ENV, "OUTDIR", joinpath(ROOT, "outputs", "tagged_acf_tail"))

const CASES = [
    (
        label="DE d=10, L=12",
        short_label="de_d10_l12",
        filename="acfSum_gauss10_de_npop12_nrep10k_2p18_zm.txt",
        move="DE",
        d=10,
        L=12,
        nrep=10_000,
        nsweeps=2^18,
        late_lag_window=(75, 250),
    ),
    (
        label="DE d=20, L=24",
        short_label="de_d20_l24",
        filename="acfSum_gauss20_de_npop24_nrep100k_2p20_zm.txt",
        move="DE",
        d=20,
        L=24,
        nrep=100_000,
        nsweeps=2^20,
        late_lag_window=(200, 500),
    ),
    (
        label="SM d=20, L=22",
        short_label="sm_d20_l22",
        filename="acfSum_gauss20_sm_npop22_nrep10k_2p20_zm.txt",
        move="SM",
        d=20,
        L=22,
        nrep=10_000,
        nsweeps=2^20,
        late_lag_window=(1600, 2500),
    ),
]

function read_acf(filename::String)
    values = vec(readdlm(joinpath(ROOT, "data", filename), Float64))
    values ./ values[1]
end

function tail_noise(acf::Vector{Float64})
    tail = @view acf[fld(length(acf), 2):end]
    center = median(tail)
    1.4826 * median(abs.(tail .- center))
end

function half_decay_time(acf::Vector{Float64})
    index = findfirst(<=(0.5), acf)
    isnothing(index) && error("ACF does not reach one half")
    index == 1 && return 0.0
    lag_lo = index - 2
    fraction = (0.5 - acf[index-1]) / (acf[index] - acf[index-1])
    lag_lo + fraction
end

function continuous_snr_limit(acf::Vector{Float64}, sigma::Float64, ratio::Float64)
    threshold = ratio * sigma
    first_below = findfirst(<(threshold), acf)
    isnothing(first_below) ? length(acf) - 1 : max(first_below - 2, 0)
end

function log_indices(first_lag::Real, last_lag::Real; count::Int=400)
    lo = max(1.0, Float64(first_lag))
    hi = max(lo, Float64(last_lag))
    unique(round.(Int, exp.(range(log(lo), log(hi); length=count))))
end

function linear_fit(X::Matrix{Float64}, response::Vector{Float64})
    coefficients = cholesky(Symmetric(transpose(X) * X); check=true) \
                   (transpose(X) * response)
    residual = response - X * coefficients
    coefficients, sqrt(mean(abs2, residual))
end

function fit_window(acf::Vector{Float64}, first_lag::Int, last_lag::Int)
    lags = filter(
        lag -> 1 <= lag < length(acf) && acf[lag+1] > 0.0,
        log_indices(first_lag, last_lag),
    )
    length(lags) >= 8 || error("too few positive points in fit window")
    time = Float64.(lags)
    log_time = log.(time)
    log_acf = log.(acf[lags .+ 1])

    Xpower = hcat(ones(length(lags)), log_time)
    power_coef, power_rmse = linear_fit(Xpower, log_acf)
    power_prediction = @. exp(power_coef[1]) * time^power_coef[2]
    power_raw_rmse = sqrt(mean(abs2, acf[lags .+ 1] - power_prediction))

    Xexp = hcat(ones(length(lags)), time)
    exp_coef, exp_rmse = linear_fit(Xexp, log_acf)
    exp_prediction = @. exp(exp_coef[1] + exp_coef[2] * time)
    exp_raw_rmse = sqrt(mean(abs2, acf[lags .+ 1] - exp_prediction))

    # Profile a stretched exponential over beta.  For each beta, amplitude and
    # rate are ordinary linear least squares in t^beta.
    stretched = (beta=NaN, rate=NaN, amplitude=NaN, rmse=Inf)
    for beta in range(0.05, 1.5; length=581)
        X = hcat(ones(length(lags)), time .^ beta)
        coef, rmse = linear_fit(X, log_acf)
        if coef[2] < 0.0 && rmse < stretched.rmse
            stretched = (
                beta=beta,
                rate=-coef[2],
                amplitude=exp(coef[1]),
                rmse=rmse,
            )
        end
    end

    # Test the conjectured t^-3 sector with and without a finite exponential
    # cutoff.  The latter has log R = c - 3 log t - gap*t.
    fixed3_log_amplitude = mean(log_acf .+ 3.0log_time)
    fixed3_residual = log_acf .- (fixed3_log_amplitude .- 3.0log_time)
    fixed3_rmse = sqrt(mean(abs2, fixed3_residual))
    fixed3_prediction = @. exp(fixed3_log_amplitude) * time^(-3.0)
    fixed3_raw_rmse = sqrt(mean(abs2, acf[lags .+ 1] - fixed3_prediction))
    cutoff3_coef, cutoff3_rmse = linear_fit(Xexp, log_acf .+ 3.0log_time)

    Xcutoff = hcat(ones(length(lags)), log_time, time)
    cutoff_coef, cutoff_rmse = linear_fit(Xcutoff, log_acf)

    (
        npoints=length(lags),
        power_alpha=-power_coef[2],
        power_amplitude=exp(power_coef[1]),
        power_log_rmse=power_rmse,
        power_raw_rmse=power_raw_rmse,
        exponential_rate=-exp_coef[2],
        exponential_amplitude=exp(exp_coef[1]),
        exponential_log_rmse=exp_rmse,
        exponential_raw_rmse=exp_raw_rmse,
        stretched_beta=stretched.beta,
        stretched_rate=stretched.rate,
        stretched_amplitude=stretched.amplitude,
        stretched_log_rmse=stretched.rmse,
        fixed3_amplitude=exp(fixed3_log_amplitude),
        fixed3_log_rmse=fixed3_rmse,
        fixed3_raw_rmse=fixed3_raw_rmse,
        cutoff3_gap=-cutoff3_coef[2],
        cutoff3_amplitude=exp(cutoff3_coef[1]),
        cutoff3_log_rmse=cutoff3_rmse,
        cutoff_power_alpha=-cutoff_coef[2],
        cutoff_power_gap=-cutoff_coef[3],
        cutoff_power_amplitude=exp(cutoff_coef[1]),
        cutoff_power_log_rmse=cutoff_rmse,
    )
end

function local_exponent(acf::Vector{Float64}, lag::Int; ratio::Float64=1.25)
    first_lag = max(1, round(Int, lag / ratio))
    last_lag = min(length(acf) - 1, round(Int, lag * ratio))
    lags = filter(
        index -> acf[index+1] > 0.0,
        log_indices(first_lag, last_lag; count=100),
    )
    length(lags) < 8 && return NaN
    X = hcat(ones(length(lags)), log.(Float64.(lags)))
    coefficients, _ = linear_fit(X, log.(acf[lags .+ 1]))
    -coefficients[2]
end

function compensation_stats(acf::Vector{Float64}, half_time::Float64,
                            xlo::Float64, xhi::Float64)
    first_lag = max(1, ceil(Int, xlo * half_time))
    last_lag = min(length(acf) - 1, floor(Int, xhi * half_time))
    lags = collect(first_lag:last_lag)
    values = @. (lags / half_time)^3 * acf[lags+1]
    (
        mean=mean(values),
        minimum=minimum(values),
        maximum=maximum(values),
        cv=std(values) / mean(values),
    )
end

function write_namedtuples(path::String, rows)
    isempty(rows) && error("cannot write an empty table")
    names = propertynames(first(rows))
    csv_field(value) = begin
        field = string(value)
        if occursin(',', field) || occursin('"', field) || occursin('\n', field)
            "\"" * replace(field, "\"" => "\"\"") * "\""
        else
            field
        end
    end
    open(path, "w") do io
        println(io, join(csv_field.(names), ','))
        for row in rows
            println(io, join((csv_field(getproperty(row, name)) for name in names), ','))
        end
    end
end

function main()
    mkpath(OUTDIR)
    summaries = NamedTuple[]
    fit_rows = NamedTuple[]
    diagnostic_rows = NamedTuple[]

    for case in CASES
        acf = read_acf(case.filename)
        sigma = tail_noise(acf)
        thalf = half_decay_time(acf)
        k = (case.L - 1) - case.d
        delta_L = (case.L - case.d) / case.d
        delta_frac = (case.L - case.d) / case.L
        q = case.d / case.L
        q_centered = case.d / (case.L - 1)
        limit20 = continuous_snr_limit(acf, sigma, 20.0)
        limit10 = continuous_snr_limit(acf, sigma, 10.0)
        limit5 = continuous_snr_limit(acf, sigma, 5.0)

        windows = [
            (
                name="common_x5_x8",
                xlo=5.0,
                xhi=8.0,
                first_lag=round(Int, 5.0thalf),
                last_lag=round(Int, 8.0thalf),
            ),
            (
                name="resolved_x6_x12",
                xlo=6.0,
                xhi=12.0,
                first_lag=round(Int, 6.0thalf),
                last_lag=round(Int, 12.0thalf),
            ),
            (
                name="later_case_window",
                xlo=case.late_lag_window[1]/thalf,
                xhi=case.late_lag_window[2]/thalf,
                first_lag=case.late_lag_window[1],
                last_lag=case.late_lag_window[2],
            ),
        ]
        case_fits = Dict{String,Any}()
        for window in windows
            first_lag = window.first_lag
            last_lag = window.last_lag
            fit = fit_window(acf, first_lag, last_lag)
            case_fits[window.name] = fit
            push!(fit_rows, (
                dataset=case.short_label,
                window=window.name,
                xlo=window.xlo,
                xhi=window.xhi,
                first_lag=first_lag,
                last_lag=last_lag,
                fit...,
            ))
        end

        common_comp = compensation_stats(acf, thalf, 5.0, 8.0)
        resolved_comp = compensation_stats(acf, thalf, 6.0, 12.0)
        common_fit = case_fits["common_x5_x8"]
        resolved_fit = case_fits["resolved_x6_x12"]
        later_fit = case_fits["later_case_window"]
        push!(summaries, (
            dataset=case.short_label,
            label=case.label,
            move=case.move,
            d=case.d,
            L=case.L,
            n_centered=case.L-1,
            rectangularity_k=k,
            delta_L=delta_L,
            delta_frac=delta_frac,
            q=q,
            q_centered=q_centered,
            nrep=case.nrep,
            nsweeps=case.nsweeps,
            max_lag=length(acf)-1,
            half_decay_lag=thalf,
            tail_noise_mad=sigma,
            continuous_20sigma_lag=limit20,
            continuous_10sigma_lag=limit10,
            continuous_5sigma_lag=limit5,
            common_x5_x8_alpha=common_fit.power_alpha,
            common_x5_x8_power_log_rmse=common_fit.power_log_rmse,
            common_x5_x8_exponential_log_rmse=common_fit.exponential_log_rmse,
            common_x5_x8_stretched_beta=common_fit.stretched_beta,
            common_x5_x8_stretched_log_rmse=common_fit.stretched_log_rmse,
            common_x5_x8_t3_cv=common_comp.cv,
            resolved_x6_x12_alpha=resolved_fit.power_alpha,
            resolved_x6_x12_power_log_rmse=resolved_fit.power_log_rmse,
            resolved_x6_x12_exponential_log_rmse=resolved_fit.exponential_log_rmse,
            resolved_x6_x12_t3_cv=resolved_comp.cv,
            later_first_lag=case.late_lag_window[1],
            later_last_lag=case.late_lag_window[2],
            later_xlo=case.late_lag_window[1]/thalf,
            later_xhi=case.late_lag_window[2]/thalf,
            later_alpha=later_fit.power_alpha,
            later_power_log_rmse=later_fit.power_log_rmse,
            later_power_raw_rmse=later_fit.power_raw_rmse,
            later_exponential_log_rmse=later_fit.exponential_log_rmse,
            later_exponential_raw_rmse=later_fit.exponential_raw_rmse,
            later_fixed3_log_rmse=later_fit.fixed3_log_rmse,
            later_fixed3_raw_rmse=later_fit.fixed3_raw_rmse,
        ))

        last_diagnostic = min(length(acf) - 1, max(limit5, round(Int, 25thalf)))
        for lag in log_indices(1, last_diagnostic; count=600)
            value = acf[lag+1]
            value > 0.0 || continue
            push!(diagnostic_rows, (
                dataset=case.short_label,
                label=case.label,
                lag=lag,
                scaled_lag=lag/thalf,
                acf=value,
                snr=value/sigma,
                local_alpha=local_exponent(acf, lag),
                scaled_t3_acf=(lag/thalf)^3 * value,
            ))
        end
    end

    write_namedtuples(joinpath(OUTDIR, "summary.csv"), summaries)
    write_namedtuples(joinpath(OUTDIR, "fits.csv"), fit_rows)
    write_namedtuples(joinpath(OUTDIR, "diagnostics.csv"), diagnostic_rows)
    open(joinpath(OUTDIR, "config.txt"), "w") do io
        println(io, "observable=mean of exact-mean-zero individual-walker ACFs")
        println(io, "acf_normalization=each supplied aggregate divided by its lag-zero value")
        println(io, "clock_free_time=lag/linearly_interpolated_half_decay_lag")
        println(io, "noise=1.4826*MAD over the final half of supplied lags")
        println(io, "local_exponent=log-log OLS over multiplicative lag window [t/1.25,1.25t]")
        println(io, "fit_weighting=approximately uniform in log lag")
        println(io, "fit_residual=RMSE in log ACF")
        println(io, "common_test_window=scaled lag 5 to 8")
        println(io, "resolved_test_window=scaled lag 6 to 12")
    end

    for row in summaries
        @printf(
            "%s: k=%d t_half=%.3f noise=%.3g alpha[5,8]=%.3f alpha[6,12]=%.3f later_alpha=%.3f\n",
            row.label,
            row.rectangularity_k,
            row.half_decay_lag,
            row.tail_noise_mad,
            row.common_x5_x8_alpha,
            row.resolved_x6_x12_alpha,
            row.later_alpha,
        )
    end
    println("Wrote analysis to $OUTDIR")
end

if abspath(PROGRAM_FILE) == abspath(@__FILE__)
    main()
end
