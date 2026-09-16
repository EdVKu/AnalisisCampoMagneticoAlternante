include("energias.jl")

using Random
using Distributions
using Plots, Measures
gr()
using LaTeXStrings
# using FFTW
using Statistics
using DifferentialEquations
using .Energias: Energies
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
Ω = [0.01, w, f[15]]
incond = [x_o[20], 0]

@inline function PhaseSpace!(du::Vector{Float64}, u::Vector{Float64}, Ω::Vector{Float64}, t::Float64)
    x, y = u
    b, w, p = Ω
    du[1] = y
    du[2] = -(b*y + w^2 * sin(p*t) * sin(x))
end

@inline function PhaseSpaceLE2!(du::Vector{Float64}, u::Vector{Float64}, Ω::Vector{Float64}, t::Float64, m::Int64)
    x, y = u
    b, w, p = Ω
    if m >= 2
        hm = 8*(factorial(m)*factorial(m-1)*b/4)^(1/m)
        gm = (8/(m^2-1))*(factorial(m)*factorial(m-1)*b/4)^(2/m) + (b/4)^2
        w = hm
        a = m^2 + gm
    else
        a = 0
    end
    du[1] = y
    du[2] = -(b*y + (a + w * sin(2*t)) * x)
end

@inline function PhaseSpaceLE!(du::Vector{Float64}, u::Vector{Float64}, Ω::Vector{Float64}, t::Float64)
    x, y = u
    b, w, p = Ω
    du[1] = y
    du[2] = -(b*y + w^2 * sin(p*t) * x)
end

E_ = Vector{Vector{Float64}}()
T_ = Vector{Vector{Float64}}()

for j in eachindex(t_end)
    tspan = (t_start, t_end[j])
    probl = ODEProblem(PhaseSpace!, incond, tspan, Ω)
    sol_ = solve(probl, Tsit5(), reltol=1e-8, abstol=1e-8)
    t_, energies = Energies!(sol_.u, sol_.t, Ω[3], Ω[2], 0.010)
    push!(E_, energies)
    push!(T_, t_)
end


E1 = plot(T_[1], E_[1],
    label = false,
    xlabel = L"$t$",
    ylabel = L"$E(t)$",
    title = "(a)",                     
    titleloc = :left,                  
    titlefontsize = 10,               
    margin = 7mm)                      

E2 = plot(T_[2], E_[2],
    label = false,
    xlabel = L"$t$",
    ylabel = L"$E(t)$",
    title = "(b)",
    titleloc = :left,
    titlefontsize = 10,
    margin = 7mm)

E3 = plot(T_[3], E_[3],
    label = false,
    xlabel = L"$t$",
    ylabel = L"$E(t)$",
    title = "(c)",
    titleloc = :left,
    titlefontsize = 10,
    margin = 7mm)

E4 = plot(T_[4], E_[4],
    label = false,
    xlabel = L"$t$",
    ylabel = L"$E(t)$",
    title = "(d)",
    titleloc = :left,
    titlefontsize = 10,
    margin = 7mm)

plot(E1, E2, E3, E4,
    layout = (2,2),
    size = (800, 700))     

savefig("resultados_finales/DifLE_$(Ω).png")