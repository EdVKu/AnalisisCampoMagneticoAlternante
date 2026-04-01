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
const Dom::Int64 = 30
const F::Int64 = 30
const x_o = LinRange(-π, π, Dom)
const y_o::Float64 = 0
const w::Float64 = 1
const b = range(0.05, 1, length = F).*w
const f = range(0.8, 1.5, length = F)
#f = [1.1,1.15,1.17,1.2,1.3]
const x_oLE = rand(Uniform(-1,1), Dom) .* (sqrt(6)-1)
#b = [0.2, 0.4, 0.6, 0.8, 1]
#x_o = [-sqrt(6),-1,-0.5,0,0.5,1,sqrt(6)]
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
    du[2] = -(p)/2*(b*y + (a + w * sin(p*t)) * x)
end

@inline function PhaseSpaceLE!(du::Vector{Float64}, u::Vector{Float64}, Ω::Vector{Float64}, t::Float64)
    x, y = u
    b, w, p = Ω
    du[1] = y
    du[2] = -(b*y + w^2 * sin(p*t) * x)
end

@inline function comparar(a::Float64, epsilon::Float64)
    return a<epsilon
end



diff_LEx = Array{Float64, 2}(undef, Dom, F)
diff_LEy = Array{Float64, 2}(undef, Dom, F)
diff_LEx_2 = Array{Float64, 2}(undef, Dom, F)
diff_LEy_2 = Array{Float64, 2}(undef, Dom, F)

for i in eachindex(x_o)
    incond = [x_o[i], 0]
    for j in eachindex(b)
        Ω = [b[j], w, 2.2]
        EcuacionLEInestable = (du, u, Ω, t) -> PhaseSpaceLE2!(du, u, Ω, t, 2)
        time_def = range(t_start, t_end, length=12*t_end)
        tspan = (t_start, t_end)
        probl = ODEProblem(PhaseSpace!, incond, tspan, Ω)
        probLE = ODEProblem(PhaseSpaceLE!, incond, tspan, Ω)
        probLE2 = ODEProblem(EcuacionLEInestable, incond, tspan, Ω)
        sol_ = solve(probl, Tsit5(), reltol=1e-8, abstol=1e-8, saveat=time_def)
        soLE_ = solve(probLE, Tsit5(), reltol=1e-8, abstol=1e-8, saveat=time_def)
        soLE_2 = solve(probLE2, Tsit5(), reltol = 1e-8, abstol=1e-8, saveat=time_def)
        diff_LEx[i,j] = comparar(maximum(abs.([w[1] for w in sol_.u] - [w[1] for w in soLE_.u])), 1e-2)
        diff_LEy[i,j] = comparar(maximum(abs.([w[2] for w in sol_.u] - [w[2] for w in soLE_.u])), 1e-2)
        diff_LEx_2[i,j] = comparar(maximum(abs.([w[1] for w in sol_.u] - [w[1] for w in soLE_2.u])), 1e-2)
        diff_LEy_2[i,j] = comparar(maximum(abs.([w[2] for w in sol_.u] - [w[2] for w in soLE_2.u])), 1e-2)
    end
end



E1 = heatmap(x_o,
    b,
    diff_LEx,
    title = "a",
    titleloc = :left,
    titlefontsize = 10)                      

E2 = heatmap(x_o,
    b,
    diff_LEy,
    title = "b",
    titleloc = :left,
    titlefontsize = 10)  

E3 = heatmap(x_o,
    b,
    diff_LEx_2,
    title = "c",
    titleloc = :left,
    titlefontsize = 10)  

E4 = heatmap(x_o,
    b,
    diff_LEy_2,
    title = "d",
    titleloc = :left,
    titlefontsize = 10)  

plot(E1, E2, E3, E4,
    layout = (2,2),
    size = (800, 800))   
#vline!([-sqrt(6)+0.25, sqrt(6)-0.25], label = false)

savefig("resultados_finales/soluciones_LE_Comparacion_f_2.2.png")