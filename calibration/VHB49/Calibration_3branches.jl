# VHB 4910 at the reference temperature, three viscous branches.
#
#   Slow branches: loading-unloading cycles of Hossain, Vu & Steinmann (2012), 0.01-0.05 1/s.
#   Fast branch:   shear storage modulus of Molberg et al. (2009), 23 °C, 1 mHz - 1 Hz, measured
#                  isothermally (no time-temperature superposition). See data/Molberg_2009.
#
# At small strain the model is the linear generalised Maxwell solid, so the same parameters give
#   G'(ω) = μₑ + Σ μᵢ (ωτᵢ)² / (1 + (ωτᵢ)²)

using Revise
using HyperFEM, HyperCalibration
using CSV, Optim, Random, LinearAlgebra
using Printf, Plots, LaTeXStrings
import HyperCalibration: experiment_prediction, normalized_mse

default(linewidth=2, mswidth=0, palette=:seaborn_colorblind, size=(390, 290), guidefontsize=9,
        tickfontsize=8, legendfontsize=8, fontfamily="Computer Modern")
Random.seed!(1234)

const DATA_DIR = joinpath(@__DIR__, "data")
const FIG_DIR  = mkpath(joinpath(@__DIR__, "../../latex/figures/VHB49/three_branches"))
const kPa      = 1e-3
const N_BRANCHES = 3
const N_STARTS   = 20      # random starting points
const N_BOOT     = 200     # bootstrap replicates
const DMA_SCALE  = 0.10    # assumed batch-to-batch scatter of the DMA modulus (log-std)

# Former two-branch calibration, cycles of Hossain et al. (2012) only (Calibration_2branches.jl). Fixed values, shown
# as a reference in the storage modulus figure and not used anywhere else.
const TWO_BRANCHES = (11053.7, 151.68, 30480.1, 7.0731)   # μ₁ [Pa], τ₁ [s], μ₂ [Pa], τ₂ [s]

const XLABEL = "Stretch λ [-]"
const YLABEL = "Nominal stress $(L"P_{11}") [kPa]"


## Storage modulus as a new experiment type

struct StorageMeasurement <: HyperCalibration.AbstractMeasurement
  G::Vector{Float64}
end

const StorageModulusTest = ExperimentData{StorageMeasurement, FrequencySweepProtocol, StandardCondition, PlateGeometry}

StorageModulusTest(id, f, G, weight=1.0) =
  ExperimentData(id, StorageMeasurement(collect(Float64, G)), FrequencySweepProtocol(f), StandardCondition(), PlateGeometry(), Float64(weight))

storage_modulus(m::GeneralizedMaxwell, f) = m.longterm.μ + sum(b -> b.μ * (2π*f*b.τ)^2 / (1 + (2π*f*b.τ)^2), m.branches.branches)
loss_modulus(m::GeneralizedMaxwell, f)    = sum(b -> b.μ * (2π*f*b.τ) / (1 + (2π*f*b.τ)^2), m.branches.branches)

experiment_prediction(m::PhysicalModel, d::StorageModulusTest) = d.measurement.G, storage_modulus.(Ref(m), frequencies(d))

# G' spans a decade, so its residual is relative to each value instead of to the maximum
residual(m, d) = ((y, yp) = experiment_prediction(m, d); (yp .- y) ./ (maximum(abs, y) * sqrt(length(y))))
residual(m, d::StorageModulusTest) = ((y, yp) = experiment_prediction(m, d); (yp ./ y .- 1) ./ sqrt(length(y)))
normalized_mse(m::PhysicalModel, d::StorageModulusTest) = d.weight * sum(abs2, residual(m, d))


## Data

quasi_static_set = sort!(CSV.read(joinpath(DATA_DIR, "Hossain_2012/quasi-static.csv"), UniaxialQuasiStaticTest), by = d -> d.id)
cyclic_set       = sort!(CSV.read(joinpath(DATA_DIR, "Hossain_2012/cyclic-loading.csv"), UniaxialCyclicLoadingTest), by = d -> (max_stretch(d), rate(d)))
dma_file         = CSV.File(joinpath(DATA_DIR, "Molberg_2009/storage-modulus.csv"))
dma(scale=1.0)   = StorageModulusTest(1, dma_file.freq, scale .* dma_file.storage, length(cyclic_set))  # both datasets weigh the same


## Step 1: equilibrium component

build_equilibrium(μ) = NeoHookean3D(μ=μ, λ=0.0)
equil_opt    = optimize(p -> normalized_mse(build_equilibrium, p, quasi_static_set), [1e4], NelderMead())
equil_result = CalibrationResult(build_equilibrium, Optim.minimizer(equil_opt), quasi_static_set)
display(parameter_stats(equil_result, names=["μₑ"]))


## Step 2: branches. Least squares on log-parameters, so that μ, τ > 0 by construction

build_visco(p...) = GeneralizedMaxwell(equil_result.model, map(q -> ViscousPolyconvex(μ=q[1], τ=q[2]), Iterators.partition(p, 2))...)
residuals_all(p, data) = (m = build_visco(p...); reduce(vcat, [sqrt(d.weight) .* residual(m, d) for d in data]))
jacobian(p, data; h=1e-5) = reduce(hcat, map(eachindex(p)) do j
  e = [i == j ? exp(h) : 1.0 for i in eachindex(p)]
  (residuals_all(p .* e, data) .- residuals_all(p ./ e, data)) ./ 2h     # ∂r/∂log(p)
end)

function levenberg_marquardt(p0, data; maxiter=80, tol=1e-12)
  q = log.(p0); r = residuals_all(exp.(q), data); c = sum(abs2, r); ν = 1e-3
  for _ in 1:maxiter
    J = jacobian(exp.(q), data); A = J'J; g = J'r; improved = false; δ = 0.0
    while !improved && ν < 1e10
      s = -(A + ν * Diagonal(diag(A))) \ g
      if maximum(abs, s) < 5
        rn = residuals_all(exp.(q .+ s), data); cn = sum(abs2, rn)
        improved = cn < c
        improved && ((δ, q, r, c) = (c - cn, q .+ s, rn, cn))
      end
      ν = improved ? max(ν / 10, 1e-12) : 10ν
    end
    (!improved || δ < tol * c) && break
  end
  p = exp.(q); o = sortperm(p[2:2:end], rev=true)
  reduce(vcat, [[p[2i-1], p[2i]] for i in o]), c
end

data = Any[cyclic_set...; dma()]
random_start() = reduce(vcat, [[10^(3.5 + 2rand()), 10^(-1.5 + 4.5rand())] for _ in 1:N_BRANCHES])
fits = sort!([levenberg_marquardt(random_start(), data) for _ in 1:N_STARTS], by = last)
p_opt, c_opt = first(fits)
model = build_visco(p_opt...)
@printf("Multi-start: %d of %d runs reach the best optimum\n", count(f -> f[2] < 1.001c_opt, fits), N_STARTS)


## Uncertainty: curve-wise bootstrap of the cycles, with the DMA modulus rescaled by its assumed scatter.
# The sandwich estimator is not used: the DMA is a single curve, whose own residual vanishes in the
# normal equations, so it would report an error close to zero for the fast branch.

boot = map(1:N_BOOT) do _
  first(levenberg_marquardt(p_opt, Any[rand(cyclic_set, length(cyclic_set))...; dma(exp(DMA_SCALE * randn()))]))
end
quant(x, a) = sort(x)[clamp(round(Int, a * length(x)), 1, length(x))]
J = jacobian(p_opt, data)
S = 2 .* diag(J'J) ./ c_opt      # same definition of the normalised sensitivity as HyperCalibration

r2 = r2_score(model, cyclic_set)
dma_rms = 100 * sqrt(sum(abs2, residual(model, dma())))
@printf("\nμₑ = %.2f kPa, R² (cycles) = %.4f, rms error of G' = %.1f %%\n", kPa * equil_result.params[1], r2, dma_rms)
println("Param |  Estimate |        95 % interval | Rel. err (%) | Sensitivity")
for j in eachindex(p_opt)
  x = getindex.(boot, j); lo, hi = quant(x, 0.025), quant(x, 0.975); s = isodd(j) ? kPa : 1.0
  @printf("%s%d    | %9.3g | [%8.3g, %8.3g] | %12.1f | %10.1f\n", isodd(j) ? "μ" : "τ", (j+1)÷2, s*p_opt[j], s*lo, s*hi, 50*(hi-lo)/p_opt[j], S[j])
end

println("Values for the simulations [Pa, s]: ", join((@sprintf("%.6g", x) for x in p_opt), ", "))


## Figures

for (name, subset, label) in (("fixed_stretch", filter(d -> abs(max_stretch(d) - 2) < 0.1, cyclic_set), rate),
                              ("fixed_rate", filter(d -> rate(d) ≈ 0.03, cyclic_set), max_stretch))
  p = plot(xlabel=XLABEL, ylabel=YLABEL)
  for (k, d) in enumerate(subset)
    y, yp = experiment_prediction(model, d)
    plot!(p, stretches(d), kPa .* yp, color=k, label=pretty_label(label, d))
    scatter!(p, stretches(d), kPa .* y, color=k, markersize=2, label=false)
  end
  savefig(p, joinpath(FIG_DIR, "calibration_$name.pdf"))
end

let f = exp10.(range(-3, 0, length=200)), p = plot(xlabel="Frequency [Hz]", ylabel="Storage modulus G′ [kPa]", xscale=:log10, yscale=:log10, legend=:topleft, yticks=([20, 50, 100], ["20", "50", "100"]))
  bands = [storage_modulus(build_visco(b...), x) for x in f, b in boot]
  lo = [quant(bands[i, :], 0.025) for i in eachindex(f)]; hi = [quant(bands[i, :], 0.975) for i in eachindex(f)]
  plot!(p, f, kPa .* lo, fillrange = kPa .* hi, fillalpha=0.25, linewidth=0, color=1, label="95 % interval")
  plot!(p, f, kPa .* storage_modulus.(Ref(model), f), color=1, label="Model 3-branches")
  plot!(p, f, kPa .* storage_modulus.(Ref(build_visco(TWO_BRANCHES...)), f), color=2, linestyle=:dash, label="Model 2-branches")
  scatter!(p, dma_file.freq, kPa .* dma_file.storage, color=:black, markersize=2.5, label="Molberg et al. (2009)")
  savefig(p, joinpath(FIG_DIR, "calibration_storage_modulus.pdf"))
end

let d = only(filter(d -> abs(max_stretch(d) - 2) < 0.1 && rate(d) ≈ 0.03, cyclic_set)), p = plot(xlabel=XLABEL, ylabel=YLABEL, ylims=(-3, 63), yticks=0:10:60)  # same axes as the figures of Calibration_2branches.jl
  for b in first(boot, 100); plot!(p, stretches(d), kPa .* last(experiment_prediction(build_visco(b...), d)), color=1, alpha=0.05, label=false); end
  y, yp = experiment_prediction(model, d)
  plot!(p, stretches(d), kPa .* yp, color=1, label="Model"); scatter!(p, stretches(d), kPa .* y, color=:black, label="Data")
  savefig(p, joinpath(FIG_DIR, "uncertainty_3_branches.pdf"))
end
