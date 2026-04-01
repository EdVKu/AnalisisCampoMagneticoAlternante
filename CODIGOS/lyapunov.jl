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
const F::Int64 = 100
const x_o = rand(Uniform(-1,1), Dom) .* (π)
const y_o::Float64 = 0
const w::Float64 = 1
const b = range(0.01, 0.9, length = F).*w
const f = range(0.1, 1.5, length = F).*2*π
tspan = (t_start, t_end)

@inline function PhaseSpace!(du::Vector{Float64}, u::Vector{Float64}, Ω::Vector{Float64}, t::Float64)
    x, y = u
    b, w, p = Ω
    du[1] = y
    du[2] = -(b*y + w^2 * sin(p*t) * sin(x))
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


Sup_x = Array{Float64, 2}(undef, F, Dom)
Sup_y = Array{Float64, 2}(undef, F, Dom)

for u in eachindex(b)
    for i in eachindex(x_o)
        Lyap1 = Vector{Float64}()
        Lyap2 = Vector{Float64}()
        incond = [x_o[i], 0]
        for j in eachindex(f)
            Ω = [b[u], w, f[j]]
            probl = ODEProblem(PhaseSpace!, incond, tspan, Ω)
            sol_ = solve(probl, Tsit5(), reltol=1e-8, abstol=1e-8)
            x = [w[1] for w in sol_.u]
            y = [w[2] for w in sol_.u]
            l1, l2 = Lyapunov(x, y)
            push!(Lyap1, l1)
            push!(Lyap2, l2)
        end
        Sup_x[u, i] = maximum(Lyap1)
        Sup_y[u, i] = maximum(Lyap2)
    end
end

E1 = heatmap(b,x_o, Sup_x, label = "x", xlabel = L"$\beta$", ylabel = L"$x_o$")
E2 = heatmap(b, x_o, Sup_y, label = "y", xlabel = L"$\beta$", ylabel = L"$x_o$")

plot(E1, E2,
    layout = (2,1),
    size = (800, 800))  

savefig("resultados_finales/Lyapunov/Lyapunov_sobre_b_x_o_f.png")