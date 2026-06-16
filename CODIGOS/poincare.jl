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
const t_end::Int64 = 1000
const t_range = t_end - t_start
const Dom::Int64 = 600
const F::Int64 = 300
const x_o = LinRange(-π, π, Dom)
const y_o::Float64 = 0
const w::Float64 = 1
const a = range(0.01, 2, length = F)
const b = range(0.01, 2, length = F)
tspan = (t_start, t_end)

@inline function PhaseSpace!(du::Vector{Float64}, u::Vector{Float64}, Ω::Vector{Float64}, t::Float64)
    x, y = u
    a, b = Ω
    du[1] = y
    du[2] = -(a*y + b * sin(t) * sin(x))
end



function Poincare(t_end::Int64, sec::Float64 = 2*pi, xo::Float64 = x_o, params_::Vector64{Vector64})
    Npi = Int64(round(t_end/(sec)))
    soluciones_poincare = []
    estrobo1 = []
    u0 = [xo[150], y_o]
    for ti in 0:(Npi-1)
        tspanE = (ti*2*pi, (ti+1)*2*pi)
        probl = ODEProblem(PhaseSpace!, u0, tspanE, params_)
        sol = solve(probl, Rodas5P(), reltol=1e-8, abstol=1e-8)
        push!(estrobo1, (sol.u[end,:][1][1], sol.u[end,:][1][2]))
        u0 = [sol.u[end,:][1][1], sol.u[end,:][1][2]]

        push!(soluciones_poincare, estrobo1)

    end
    return soluciones_poincare
end


Sup_x = Array{Float64, 2}(undef, Dom, F)
Sup_y = Array{Float64, 2}(undef, Dom, F)



for i in eachindex(x_o)
    #Lyap1 = Vector{Float64}()
    #Lyap2 = Vector{Float64}()
    for j in eachindex(b)
        incond = [x_o[i], 0]
        Ω = [a[60], b[j]]
        probl = ODEProblem(PhaseSpace!, incond, tspan, Ω)
        sol_ = solve(probl, Tsit5(), reltol=1e-8, abstol=1e-8)
        x = [w[1] for w in sol_.u]
        y = [w[2] for w in sol_.u]
        l1, l2 = Lyapunov(x, y)
        #push!(Lyap1, l1)
        #push!(Lyap2, l2)
        Sup_x[i, j] = l1
        Sup_y[i, j] = l2
    end
    println("listo", i)
end

E1 = heatmap(x_o, b, Sup_x, label = L"$x$", 
xlabel = L"$x_o$", ylabel = L"$\frac{\beta}{2\pi f}$")
E2 = heatmap(x_o, b, Sup_y, label = L"$\dot{x}$", 
xlabel = L"$x_o$", ylabel = L"$\frac{\beta}{2\pi f}$")

plot(E1, E2,
    layout = (2,1),
    size = (800, 800))  

savefig("resultados_finales/Lyapunov/Lyapunov_sobre_b_xo.png")