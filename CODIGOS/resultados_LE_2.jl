using Random
using Distributions
using Plots, Measures
gr()
using LaTeXStrings
# using FFTW
using Statistics, StatsBase
using DifferentialEquations

Random.seed!(5678)

const t_start::Int64 = 0
#const t_end::Int64 = 5000
#const t_range = t_end - t_start
const Dom::Int64 = 5000
const F::Int64 = 3000
const x_o = rand(Uniform(-1,1), Dom) .* (π)
const y_o::Float64 = 0
const w::Float64 = 1
#const b = range(0.01, 0.9, length = F).*w
const f = range(0.8, 1.01, length = F)
const x_oLE = rand(Uniform(-1,1), Dom) .* (sqrt(6)-1)
b = [0.2, 0.25, 0.3, 0.4].+0.2
t_end = 200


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
        gm = (8/(m^2-1))*(factorial(m)*factorial(m-1)*b/4)^(2/m) + (b/2)^2
        w = hm
        a = m^2 + gm
    else
        hm = 8*(factorial(m)*factorial(m-1)*b/4)^(1/m)
        a = m^2
        w = hm
    end
    du[1] = y*p/2
    du[2] = -p/2*(b*y + (a + w * sin(p*t)) * x)
end

@inline function PhaseSpaceMathieu!(du::Vector{Float64}, u::Vector{Float64}, Ω::Vector{Float64}, t::Float64)
    x, y = u
    b, w, p = Ω
    du[1] = y*p/2
    du[2] = -p/2*(b*y + (a + w * sin(p*t)) * x)
end

@inline function PhaseSpaceLE!(du::Vector{Float64}, u::Vector{Float64}, Ω::Vector{Float64}, t::Float64)
    x, y = u
    b, w, p = Ω
    du[1] = y
    du[2] = -(b*y + w^2 * sin(p*t) * x)
end

@inline function PhaseSpaceLEmod2pi!(du::Vector{Float64}, u::Vector{Float64}, Ω::Vector{Float64}, t::Float64)
    x, y = u
    b, w, p = Ω
    du[1] = y
    du[2] = -(b*y + w^2 * sin(p*t) * (x % (2 * π)))
end

diff_LEx = Vector{Vector{Float64}}()
diff_LEy = Vector{Vector{Float64}}()

incond = [sqrt(6)-1, 0]
Ω = [1.0, w, 1.19]
EcuacionLEInestable = (du, u, Ω, t) -> PhaseSpaceLE2!(du, u, Ω, t, 2)
time_def = range(t_start, t_end, length=12*t_end)
tspan = (t_start, t_end)
probl = ODEProblem(PhaseSpace!, incond, tspan, Ω)
probLE = ODEProblem(PhaseSpaceLEmod2pi!, incond, tspan, Ω)
probLE2 = ODEProblem(EcuacionLEInestable, incond, tspan, Ω)
sol_ = solve(probl, Tsit5(), reltol=1e-8, abstol=1e-8, saveat=time_def)
soLE_ = solve(probLE, Tsit5(), reltol=1e-8, abstol=1e-8, saveat=time_def)
soLE_2 = solve(probLE2, Tsit5(), reltol = 1e-8, abstol=1e-8, saveat=time_def)


E1 = plot(sol_,
    label = ["x" "v"],
    title = "original",
    titleloc = :left,
    titlefontsize = 10,
    margin = 7mm)                      


E2 = plot(soLE_,
    label = ["x" "v"],
    title = L"angulos cortos (mod $2\pi$)",
    titleloc = :left,
    titlefontsize = 10,
    margin = 7mm)

E3 = plot(soLE_2,
    label = ["x" "v"],
    title = "Mathieu",
    titleloc = :left,
    titlefontsize = 10,
    margin = 7mm)



plot(E1, E2, E3,
    layout = (3,1),
    size = (800, 800))   
#vline!([-sqrt(6)+0.25, sqrt(6)-0.25], label = false)

savefig("resultados_finales/comparaciones/soluciones_LE_Comparacion_Omega_$(Ω)-2.png")