ENV["QT_QPA_PLATFORM"] = "xcb" # usado para resolver problemas de compatibilidad gráfica en Wayland, 
                               # puede retirarse si se usa W11 (gracias totales al usuario
                               # mkitti del blog de Julialang)
using Random
using CSV, DataFrames
using Distributions
using Plots, Measures
gr()
using LaTeXStrings
# using FFTW
using Statistics
Random.seed!(5678)

const t_start::Int64 = 0
const t_end::Int64 = 1000
const t_range = t_end - t_start
const Dom::Int64 = 250   
const F::Int64 = 85
const F2::Int64 = 350
const w = range(0.005, 0.9, length = F)
const a = range(0.00005, 0.2, length = F) 
const a2 = range(0.20, 0.90, length = F)
const b = range(0.0005, 1.0, length = F)
const b1 = range(0.00005, 0.32, length = F2).*1.90
const b2 = range(0.32, 3.0, length = F2).*1.90


dir = joinpath(@__DIR__, "datos_graficas")

Sup_x  = Matrix(CSV.read(joinpath(dir, "Lyapunov_ec1.csv"),   DataFrame; header=false))
Sup_x2 = transpose(Matrix(CSV.read(joinpath(dir, "Lyapunov_ec1_2.csv"), DataFrame; header=false)))

s2 = heatmap(b, a2, Sup_x2, 
    ylabel = L"$\frac{\beta}{\omega}$",
    xlabel = L"$\frac{2 \pi f}{\omega}$",
    #label = L"$\lambda_1$",
    #size = (2300, 2100),
    #titlefontsize = 52,
    color = :seismic,  # Azul → Blanco → Rojo
    clim = (-maximum(abs.(Sup_x)), maximum(abs.(Sup_x)))  
)

s1 = heatmap(b, a, Sup_x, 
    ylabel = L"$\frac{\beta}{\omega}$",
    xlabel = L"$\frac{2 \pi f}{\omega}$",
    #label = L"$\lambda_1$",
    #size = (2300, 2100),
    
    #titlefontsize = 52,

    color = :seismic,  # Azul → Blanco → Rojo
    clim = (-maximum(abs.(Sup_x)), maximum(abs.(Sup_x)))  
)

plot(s1, s2,
    #plot_title = L"$\max_{\theta_o}\left(\lambda\right)$",
    #plot_titlefontsize = 26,
    xguidefontsize = 50,
    yguidefontsize = 50,
    xtickfontsize = 39,
    ytickfontsize = 39,
    layout = (1,2),
    size = (3467, 1400),
    top_margin = 25mm,
    right_margin = 15mm,
    left_margin = 35mm,
    bottom_margin = 35mm)

dir_out = joinpath(@__DIR__, "resultados_finales", "Lyapunov")

savefig(joinpath(dir_out, "Lyapunov_sobre_a_b-poster.png"))