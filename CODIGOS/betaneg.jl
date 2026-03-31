using Random
using Distributions
using Plots, Measures
using GLM, DataFrames
gr()
using LaTeXStrings
# using FFTW
using Statistics
using DifferentialEquations

Random.seed!(5678)

const t_start::Int64 = 0
const t_end::Int64 = 1100
const t_range = t_end - t_start
const Dom::Int64 = 110
const F::Int64 = 3000
const x_o = rand(Uniform(-1,1), Dom) .* (π)
const y_o::Float64 = 0
const w::Float64 = 1
const b = range(0.01, 0.9, length = F).*w
const f = range(0.1, 1.5, length = F).*2*π
tspan = (t_start, t_end)
incond = [x_o[10],y_o]

cb = DiscreteCallback(
(u, t, integrator) -> u[2] > 2.99e8,
integrator -> terminate!(integrator)
)

@inline function PhaseSpace!(du::Vector{Float64}, u::Vector{Float64}, Ω::Vector{Float64}, t::Float64)
    x, y = u
    b, w, p = Ω
    du[1] = y
    du[2] = -(b*y + w^2 * sin(p*t) * sin(x))
end

function LinealPlot!(x::Vector{Float64}, a::Float64, b::Float64)
    return a .* x .+ b
end

Ω5 = [-0.5, w, f[10]]

probl05 = ODEProblem(PhaseSpace!, incond, tspan, Ω5)
sol_05 = solve(probl05, Tsit5(), reltol=1e-8, abstol=1e-8, callback=cb)

theta = [exp(-Ω5[1]*t) for t in sol_05.t]
y = [i[2] for i in sol_05.u]
dif = log10.(abs.((y-theta)))
DF = DataFrame(x=sol_05.t, y=dif)
lineal = lm(@formula(y ~ x), DF)
y2 = LinealPlot!(sol_05.t, coef(lineal)[2], coef(lineal)[1])

plot(sol_05.t,
dif,
label = L"$v-\Theta$",
title=L"$v-\Theta$ con $\beta = -0.5$",
xlabel=L"$t$",
ylabel=L"$v-\Theta$, escala $log_{10}$")
plot!(sol_05.t, y2, label = "Ajuste lineal")
savefig("/home/edvku/Documentos/Tesis/DOCS/Manuscrito/betaneg_0_5_cota.png")


Ω10 = [-1, w, f[10]]

probl10 = ODEProblem(PhaseSpace!, incond, tspan, Ω10)
sol_10 = solve(probl10, Tsit5(), reltol=1e-8, abstol=1e-8, callback=cb)

theta = [exp(-Ω10[1]*t) for t in sol_10.t]
y = [i[2] for i in sol_10.u]
dif = log10.(abs.((y-theta).+1e-5))
DF = DataFrame(x=sol_10.t, y=dif)
lineal = lm(@formula(y ~ x), DF)
y2 = LinealPlot!(sol_10.t, coef(lineal)[2], coef(lineal)[1])


plot(sol_10.t,
dif,
label = L"$v-\Theta$",
title=L"$v-\Theta$ con $\beta = -1$",
xlabel=L"$t$",
ylabel=L"$v-\Theta$, escala $log_{10}$")
plot!(sol_10.t, y2, label = "Ajuste lineal")
savefig("/home/edvku/Documentos/Tesis/DOCS/Manuscrito/betaneg_1_cota.png")

Ω = [-0.01, w, f[10]]

probl = ODEProblem(PhaseSpace!, incond, tspan, Ω)
sol_ = solve(probl, Tsit5(), reltol=1e-8, abstol=1e-8, callback=cb)

theta = [exp(-Ω[1]*t) for t in sol_.t]
y = [i[2] for i in sol_.u]
dif = log10.(abs.((y-theta).+1e-5))
DF = DataFrame(x=sol_.t, y=dif)
lineal = lm(@formula(y ~ x), DF)

y2 = LinealPlot!(sol_.t, coef(lineal)[2], coef(lineal)[1])

plot(sol_.t,
dif,
label = L"$v-\Theta$",
title=L"$v-\Theta$ con $\beta = -0.01$",
xlabel=L"$t$",
ylabel=L"$v-\Theta$, escala $log_{10}$")
plot!(sol_.t, y2, label = "Ajuste lineal")
savefig("/home/edvku/Documentos/Tesis/DOCS/Manuscrito/betaneg_0_01_cota.png")