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
const Dom::Int64 = 100
const F::Int64 = 50
const x_o = LinRange(-π, π, Dom)
const y_o::Float64 = 0
const w = range(0.1, 3, length = F)
const a = range(0.01, 1.95, length = F)
const b = range(0.01, 3, length = F)
tspan = (t_start, t_end)

@inline function PhaseSpace!(du::Vector{Float64}, u::Vector{Float64}, Ω::Vector{Float64}, t::Float64)
    x, y = u
    a, b = Ω
    du[1] = y
    du[2] = -(a*y + b * sin(t) * sin(x))
end

@inline function Pendulum!(du, u, p, t)
    x, y = u
    b, w, p_forcing = p  # Renombro p_forcing para no confundir con tiempo
    du[1] = y
    du[2] = -(b*y + w * cos(p_forcing * t) + sin(x)) 
end


function Lyapunov(x::Vector{Float64}, y::Vector{Float64})
    if 0 in abs.(x[1:end-1]) || 0 in abs.(y[1:end-1])
        lambda = mean(log.(abs.(x[1:end-1].+ 1e-12)))
        lambda2 = mean(log.(abs.(y[1:end-1].+ 1e-12)))
    else
        lambda = mean(log.(abs.(x[1:end-1])))
        lambda2 = mean(log.(abs.(y[1:end-1])))
    end
    return lambda, lambda2
end


Sup_x = Array{Float64, 2}(undef, Dom, F)
Sup_y = Array{Float64, 2}(undef, Dom, F)



for i in eachindex(b)
    for j in eachindex(a)
        Lyap1 = Vector{Float64}()
        Lyap2 = Vector{Float64}()
        for xo in eachindex(x_o)
            incond = [x_o[xo], 0]
            Ω = [a[j], b[i], w[60]]
            probl = ODEProblem(Pendulum!, incond, tspan, Ω)
            sol_ = solve(probl, Rodas5P(), reltol=1e-8, abstol=1e-8)
            x = [w[1] for w in sol_.u]
            y = [w[2] for w in sol_.u]
            l1, l2 = Lyapunov(x, y)
            push!(Lyap1, l1)
            push!(Lyap2, l2)
        end
        Sup_x[i, j] = maximum(Lyap1)
        Sup_y[i, j] = maximum(Lyap2)
    end 
    println("listo ", i)
end

E1 = heatmap(b, a, Sup_x, label = L"$\theta$", 
xlabel = L"$\kappa\sqrt{\frac{g}{r}}$", ylabel = L"$\frac{\omega^2 r}{g}$")
E2 = heatmap(b, a, Sup_y, label = L"$\frac{d\theta}{d \tau}$", 
xlabel = L"$\kappa\sqrt{\frac{g}{r}}$", ylabel = L"$\frac{\omega^2 r}{g}$")

plot(E1, E2,
    layout = (2,1),
    size = (800, 800))  

savefig("resultados_finales/Lyapunov/Lyapunov_pendulo_sobre_a_xo.png")