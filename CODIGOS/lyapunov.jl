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
const Dom::Int64 = 400   
const F::Int64 = 2000
const x_o = LinRange(-π, π, Dom)
const y_o::Float64 = 0
const w = range(0.005, 0.9, length = F)
const a = range(0.005, 1.50, length = F)
const b = range(0.0005, 0.31, length = F).*1.90
tspan = (t_start, t_end)

@inline function Mathieu!(du, u, Ω, t)
    x, y, tau = u
    b, w, p = Ω
    du[1] = y*p/2
    du[2] = -(p)/2*(b*y +  (0.5 +  sin(tau)) * (x % (2 * π)) * w)
    du[3] = p
end

@inline function PhaseSpaceLEmod2pi!(du, u, Ω, t)
    x, y, tau = u
    b, w, p = Ω
    du[1] = y
    du[2] = -(b*y + w^2 * sin(tau) * (x % (2 * π)))
    du[3] = p
end

@inline function PhaseSpace!(du, u, Ω, t)
    x, y, tau = u
    a, b, p = Ω
    du[1] = y
    du[2] = -(a*y + sin(tau) * sin(x))
    du[3] = p
end

@inline function Pendulum!(du, u, p, t)
    x, y = u
    b, w, p_forcing = p  # Renombro p_forcing para no confundir con tiempo
    du[1] = y
    du[2] = -(b*y + w * cos(p_forcing * t) + sin(x)) 
end

Sup_x = zeros(Float64, F)
#Sup_y = zeros(Float64, F, F)
#Sup_tau = zeros(Float64, F, F)

for i in eachindex(b)
        Lyap1 = Vector{Float64}()
        #Lyap2 = Vector{Float64}()
        #Lyap3 = Vector{Float64}()
        Ω = [b[i], 1.90, 1.0]
        for xo in x_o
            incond = [xo, 0, t_start]
            ds = CoupledODEs(Pendulum!, incond, Ω)
            lambd = lyapunovspectrum(ds, 1000; Ttr = 500.0, Δt = 0.01) 
            push!(Lyap1, lambd[1])
            #push!(Lyap2, lambd[2])
            #push!(Lyap3, lambd[3])
        end
        Sup_x[i] = maximum(Lyap1)
        #Sup_y[j, i] = maximum(Lyap2)
        #Sup_tau[j, i] = maximum(Lyap3)
    println("listo ", i) 
end
    

plot(b./1.90, Sup_x, 
    xlabel = L"$\frac{\beta}{\omega^2}\sqrt{\frac{g}{r}}$",
    ylabel = L"$\max_{\theta_o}\left(\lambda\right)$",
    label = L"$\lambda_1$",
    size = (2300, 1600),
    top_margin = 7mm,
    right_margin = 4mm,
    left_margin = 17mm,
    bottom_margin = 9mm,
    xtickfontsize = 20,
    ytickfontsize = 20,
    xguidefontsize = 26,
    yguidefontsize = 24,
    #titlefontsize = 26,
    legendspacing = 9,              # Cambios en espaciado vertical
    legendfontsize = 19,            # Tamaño de fuente
    legendmarkerspacing = 10       # Espacio marcador-texto
    )
vline!([1/190], label = L"$\frac{\beta}{\omega^2}\sqrt{\frac{g}{r}}= \frac{1}{190}$", linestyle = :dash, color = :red)
hline!([0], label = L"$\max_{\theta_o}\left(\lambda\right) = 0$", linestyle = :dash, color = :blue)

#=
ET = heatmap(a, w, Sup_tau, label = L"$\frac{d t}{d \tau}$",   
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
#
TOMAR EL VALOR MAXIMO SOBRE THETA_O
plot(E1, ET, E2,
    plot_title = L"$\max_{\theta_o}\left(\lambda\right)$",
    plot_titlefontsize = 26,
    layout = (3,1),
    size = (3000, 1800),
    top_margin = 10mm,
    right_margin = 6mm,
    left_margin = 15mm,
    bottom_margin = 15mm,
    )  
=#
savefig("resultados_finales/Lyapunov/Lyapunov_pendulo_sobre_b.png")