using Random
using Distributions
using Plots, Measures
gr()
using LaTeXStrings
# using FFTW
using Statistics
using DifferentialEquations

Random.seed!(5678)

const t_start::Int64 = 0
#const t_end::Int64 = 5000
#const t_range = t_end - t_start
const Dom::Int64 = 110
const F::Int64 = 3000
const x_o = rand(Uniform(-1,1), Dom) .* (π)
const y_o::Float64 = 0
const w::Float64 = 1
const b = range(0.01, 0.9, length = F).*w
const f = range(0.1, 1.5, length = F).*2*π
const x_oLE = rand(Uniform(-1,1), Dom) .* (sqrt(6)-1)

t_end = [100, 500, 1000, 5000]
Ω = [0.50, w, f[15]]
incond = [x_o[20], 0]

@inline function PhaseSpace!(du::Vector{Float64}, u::Vector{Float64}, Ω::Vector{Float64}, t::Float64)
    x, y = u
    b, w, p = Ω
    du[1] = y
    du[2] = -(b*y + w^2 * sin(p*t) * sin(x))
end

@inline function PhaseSpaceLE!(du::Vector{Float64}, u::Vector{Float64}, Ω::Vector{Float64}, t::Float64, m::int64)
    x, y = u
    b, w, p = Ω
    hm = 8*(factorial(m)*factorial(m-1)*b/4)^(1/m)
    gm = (8/(m^2-1))*(factorial(m)*factorial(m-1)*b/4)^(2/m) + (b/4)^2
    w = hm
    du[1] = y
    du[2] = -(b*y +(m^2 + gm + (w * sin(p*t))) * x)
end

@inline function PhaseSpaceLE2!(du::Vector{Float64}, u::Vector{Float64}, Ω::Vector{Float64}, t::Float64)
    x, y = u
    b, w, p = Ω
    hm = 8*(factorial(m)*factorial(m-1)*b/4)^(1/m)
    gm = (8/(m^2-1))*(factorial(m)*factorial(m-1)*b/4)^(2/m) + (b/4)^2
    w = hm
    du[1] = y
    du[2] = -(b*y + (w * sin(p*t)) * x)
end

@inline function dEnergies!(u::Vector{Vector{Float64}}, t::Vector{Float64}, m::Float64, p::Float64, w::Float64)
    x = [i[1] for i in u]
    y = [i[2] for i in u]
    E = zeros(length(t))
    for i in eachindex(t)
        PE = -w^2*cos(x[i])*sin(p*t[i])
        KE = 1/2*m*y[i]^2
        E[i] = KE + PE
    end
    return t, E
end

@inline function Energies!(u::Vector{Vector{Float64}}, t::Vector{Float64}, m::Float64, p::Float64, w::Float64)
    x = [i[1] for i in u]
    y = [i[2] for i in u]
    E = zeros(length(t))
    for i in eachindex(t)
        PE = -w^2*cos(x[i])*sin(p*t[i])
        KE = 1/2*m*y[i]^2
        E[i] = KE + PE
    end
    return t, E
end




E_ = Vector{Vector{Float64}}()
T_ = Vector{Vector{Float64}}()
for j in eachindex(t_end)
    tspan = (t_start, t_end[j])
    probl = ODEProblem(PhaseSpace!, incond, tspan, Ω)
    sol_ = solve(probl, Tsit5(), reltol=1e-8, abstol=1e-8)
    t_, energies = Energies!(sol_.u, sol_.t, 0.010, Ω[3], w)
    push!(E_, energies)
    push!(T_, t_)
end

E1 = plot(T_[1]
, E_[1]
, label = false
, xlabel = L"$t$"
, ylabel = L"$E(t)$")
E2 = plot(T_[2]
, E_[2]
, label = false
, xlabel = L"$t$"
, ylabel = L"$E(t)$")
E3 = plot(T_[3]
, E_[3]
, label = false
, xlabel = L"$t$"
, ylabel = L"$E(t)$")
E4 = plot(T_[4]
, E_[4]
, label = false
, xlabel = L"$t$"
, ylabel = L"$E(t)$")

plot(E1, E2, E3, E4,
layout = (2,2))
savefig("resultados_finales/Energias_$(Ω).png")
