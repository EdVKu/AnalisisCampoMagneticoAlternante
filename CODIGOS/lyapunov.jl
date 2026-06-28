using Random
using Distributions
using Plots, Measures
gr()
using LaTeXStrings
# using FFTW
using Statistics
using DifferentialEquations, ChaosTools
Random.seed!(5678)

const t_start::Int64 = 0
const t_end::Int64 = 1000
const t_range = t_end - t_start
const Dom::Int64 = 100
const F::Int64 = 50
const x_o = LinRange(-π, π, Dom)
const y_o::Float64 = 0
const w = range(0.1, 3, length = F)
const a = range(0.1, 2.0, length = F).*(2*pi)
const b = range(0.01, 1.5, length = F)
tspan = (t_start, t_end)

@inline function PhaseSpace!(du, u, Ω, t)
    x, y = u
    a, b, p = Ω
    du[1] = y
    du[2] = -(a*y + b * sin(p*t) * sin(x))
end

@inline function Pendulum!(du, u, p, t)
    x, y = u
    b, w, p_forcing = p  # Renombro p_forcing para no confundir con tiempo
    du[1] = y
    du[2] = -(b*y + w * cos(p_forcing * t) + sin(x)) 
end
Sup_x = zeros(Float64, F, F)
Sup_y = zeros(Float64, F, F)

for j in eachindex(w)
    for i in eachindex(b)
        Lyap1 = Vector{Float64}()
        Lyap2 = Vector{Float64}()
        for xo in x_o
            incond = [xo, 0]
            Ω = [b[i], w[j], 1.0]
            ds = CoupledODEs(PhaseSpace!, incond, Ω)
            lambd = lyapunovspectrum(ds, 1000; Ttr = 5.0, Δt = 0.01) 
            push!(Lyap1, lambd[1])
            push!(Lyap2, lambd[2])
        end
        Sup_x[j,i] = maximum(Lyap1)
        Sup_y[j,i] = maximum(Lyap2)
    end
    println("listo ", j)
end



E1 = heatmap(a, b, Sup_x, legend = L"$\theta$", 
    xlabel = L"$\omega^2$", ylabel = L"$\beta$")

E2 = heatmap(a, b, Sup_y, legend = L"$\frac{d\theta}{d \tau}$",
    xlabel = L"$\omega^2$", ylabel = L"$\beta$")



# Líneas verticales
#vline!([1/190], label = L"$\frac{\kappa}{\omega^2}\sqrt{\frac{g}{r}}= \frac{1}{190}$", linestyle = :dash, color = :red)

# TOMAR EL VALOR MAXIMO SOBRE THETA_O
plot(E1, E2,
    plot_title = L"$\max_{\theta_o}\left(\lambda\right)$",
    layout = (2,1),
    size = (1600, 800),
    top_margin = 6mm,
    right_margin = 6mm,
    left_margin = 15mm,
    bottom_margin = 15mm)  

savefig("resultados_finales/Lyapunov/Lyapunov_sobre_w_b-.png")