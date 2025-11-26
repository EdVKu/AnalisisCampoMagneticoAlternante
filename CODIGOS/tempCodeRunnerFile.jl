using Random
using Distributions
using Plots
using FFTW
using Statistics
using DifferentialEquations

Random.seed!(5678)
const t_start::Int64 = 0
const t_end::Int64 = 6000
const t_range = t_end - t_start
const Dom::Int64 = 900
const F::Int64 = 800
const x_o = rand(Uniform(-1,1), Dom) .* (π)
const y_o::Float64 = 0
const w::Float64 = 1
const b = range(0.01,0.7, length = F).*w
const f = range(0.1, 1.5, length=F).*2*π
tspan = (t_start, t_end)
#const h::Float64 = 1e-2

#const n_steps::Int64 = Int((t_range) / h)
#const TT::Int64 = n_steps + 1

#const t_start_period::Int = 100
#u0 = i -> [x_o[i],y_o]
#Ω0 = (b, w, 0.045)

# revisar β ∈ [0.01,0.1999], f ∈ (0.1,2.2] 

@inline function PhaseSpace!(du::Vector{Float64}, u::Vector{Float64}, Ω::Vector{Float64}, t::Float64)
    x, y = u
    b, w, p = Ω
    du[1] = y
    du[2] = -(b*y + w^2 * sin(p*t) * sin(x))
end

Ω1 = [0.01,w,f[10]]
v1 = zeros(length(x_o))

for i in eachindex(x_o)
    incond1 = [i,y_o]
    probl = ODEProblem(PhaseSpace!, incond1, tspan, Ω1)
    sol = solve(probl, Tsit5(), reltol=1e-8, abstol=1e-8)
    local y_ = [u[2] for u in sol.u]
    v1[i] = mean(y_)
end
#=
incond1 = [x_o[8],y_o]
probl = ODEProblem(PhaseSpace!, incond1, tspan, Ω1)
sol = solve(probl, Tsit5(), reltol=1e-8, abstol=1e-8)
local xp = [t[1] for t in sol.u]
local yp = [t[2] for t in sol.u] 
=#

plot(x_o, v1, label = "<v>",title = "velocidad promedio sobre x_o")

savefig("resultados_mod_xo/prom_v_b_$(Ω1[1]).png")