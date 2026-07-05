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
const Dom::Int64 = 500
const F::Int64 = 50
const x_o = LinRange(-π, π, Dom)
const y_o::Float64 = 0
const w = range(0.005, 0.6, length = F)
const a = range(0.1, 3.0, length = F).*(2*pi)
const b = range(0.01, 1.5, length = F)
tspan = (t_start, t_end)

@inline function Mathieu!(du, u, Ω, t)
    x, y = u
    b, w, p = Ω
    du[1] = y*p/2
    du[2] = -(p)/2*(b*y +  (0.5 +  sin(p*t)) * (x % (2 * π)) * w)
end

@inline function PhaseSpaceLEmod2pi!(du, u, Ω, t)
    x, y = u
    b, w, p = Ω
    du[1] = y
    du[2] = -(b*y + w^2 * sin(p*t) * (x % (2 * π)))
end

@inline function PhaseSpace!(du, u, Ω, t)
    x, y = u
    a, b, p = Ω
    du[1] = y
    du[2] = -(a*y + sin(p*t) * sin(x))
end

@inline function Pendulum!(du, u, p, t)
    x, y = u
    b, w, p_forcing = p  # Renombro p_forcing para no confundir con tiempo
    du[1] = y
    du[2] = -(b*y + w * cos(p_forcing * t) + sin(x)) 
end

Sup_x = zeros(Float64, F, F)
Sup_y = zeros(Float64, F, F)
for j in eachindex(a)
    for i in eachindex(w)
        Lyap1 = Vector{Float64}()
        Lyap2 = Vector{Float64}()
        Ω = [w[i], 1.0, a[j]]
        for xo in x_o
            incond = [xo, 0]
            ds = CoupledODEs(Mathieu!, incond, Ω)
            lambd = lyapunovspectrum(ds, 1000; Ttr = 5.0, Δt = 0.01) 
            push!(Lyap1, lambd[1])
            push!(Lyap2, lambd[2])
        end
        Sup_x[j, i] = maximum(Lyap1)
        Sup_y[j, i] = maximum(Lyap2)
    end
    println("listo ", j)
end


E1 = heatmap(a, w, Sup_x, label = L"$\theta$", 
    ylabel = L"$\frac{\beta}{\omega}$", xlabel = L"$\frac{2 \pi f}{\omega^2}$",
    xtickfontsize = 15,
    ytickfontsize = 13,
    xguidefontsize = 26,
    yguidefontsize = 24,
    titlefontsize = 20,
    legendspacing = 9,              # Cambios en espaciado vertical
    legendfontsize = 13,            # Tamaño de fuente
    legendmarkerspacing = 10       # Espacio marcador-texto
    )

E2 = heatmap(a, w, Sup_y, label = L"$\frac{d\theta}{d \tau}$",   
    ylabel = L"$\frac{\beta}{\omega}$", xlabel = L"$\frac{2 \pi f}{\omega^2}$",
    xtickfontsize = 15,
    ytickfontsize = 13,
    xguidefontsize = 26,
    yguidefontsize = 24,
    titlefontsize = 20,
    legendspacing = 9,              # Cambios en espaciado vertical
    legendfontsize = 13,            # Tamaño de fuente
    legendmarkerspacing = 10       # Espacio marcador-texto
    )



# Líneas verticales
#vline!([1/190], label = L"$\frac{\kappa}{\omega^2}\sqrt{\frac{g}{r}}= \frac{1}{190}$", linestyle = :dash, color = :red)

# TOMAR EL VALOR MAXIMO SOBRE THETA_O
plot(E1, E2,
    plot_title = L"$\max_{\theta_o}\left(\lambda\right)$",
    plot_titlefontsize = 26,
    layout = (2,1),
    size = (2000, 1800),
    top_margin = 10mm,
    right_margin = 6mm,
    left_margin = 15mm,
    bottom_margin = 15mm,
    )  

savefig("resultados_finales/Lyapunov/Lyapunov_Mathieu_sobre_a_b.png")