ENV["QT_QPA_PLATFORM"] = "xcb" # usado para resolver problemas de compatibilidad gráfica en Wayland, 
                               # puede retirarse si se usa W11 (gracias totales al usuario
                               # mkitti del blog de Julialang)
using Random
using Distributions
using Plots, Measures
using Base.Threads
gr()
using LaTeXStrings
# using FFTW
using Statistics
using DifferentialEquations, ChaosTools
Random.seed!(5678)

const t_start::Int64 = 0
const t_end::Int64 = 1000
const t_range = t_end - t_start
const Dom::Int64 = 250   
const F::Int64 = 85
const F2::Int64 = 350
const x_o = LinRange(-pi, pi, Dom)
const y_o::Float64 = 0
const w = range(0.005, 0.9, length = F)
const a = range(0.00005, 0.32, length = F) 
const a2 = range(0.20, 0.90, length = F)
const b = range(0.0005, 1.0, length = F)
const b1 = range(0.00005, 0.32, length = F2).*1.90
const b2 = range(0.32, 3.0, length = F2).*1.90
tspan = (t_start, t_end)

@inline function Mathieu!(du, u, Ω, t)
    x, y, tau = u
    a, b, p = Ω
    du[1] = y*p/2
    du[2] = -(p)/2*(a*y +  (0.5 +  sin(tau)) * (x) * b)
    du[3] = p
end
@inline function PhaseSpaceLEmod2pi!(du, u, Ω, t)
    x, y, tau = u   
    a, b, p = Ω
    du[1] = y
    du[2] = -(a*y + b * sin(tau) * (mod(x, 2.0*pi)))
    du[3] = p
end
@inline function PhaseSpaceLE!(du, u, Ω, t)
    x, y, tau = u   
    a, b, p = Ω
    du[1] = y
    du[2] = -(a*y + b * sin(tau) * (x))
    du[3] = p
end
@inline function PhaseSpace!(du, u, Ω, t)
    x, y, tau = u
    a, b, p = Ω
    du[1] = y
    du[2] = -(a*y + b * sin(tau) * sin(x))
    du[3] = p
end
@inline function Pendulum!(du, u, p, t)
    x, y = u
    a, b, p_forcing = p  # Renombro p_forcing para no confundir con tiempo
    du[1] = y
    du[2] = -(a*y + b * cos(p_forcing * t) + sin(x)) 
end

Sup_x = zeros(Float64, F, F)
Sup_x_pen = zeros(Float64, F2)
Sup_x_pen2 = zeros(Float64, F2)
Sup_x2 = zeros(Float64, F, F)

#L"$\frac{\beta}{\Omega}$",
#L"$\left(\frac{\omega}{\Omega}\right)^2$",

for i in eachindex(b1)
    Lyap1 = Vector{Float64}()
    Lyap2 = Vector{Float64}()
    Ω = [b1[i], 1.90, 1.0]
    Ω2 = [b2[i], 1.90, 1.0]
    for xo in x_o
        incond = [xo, 0, t_start]
        ds = CoupledODEs(Pendulum!, incond, Ω)
        ds2 = CoupledODEs(Pendulum!, incond, Ω2)
        lambd1 = lyapunovspectrum(ds, 1000; Ttr = 500.0, Δt = 0.001) 
        lambd2 = lyapunovspectrum(ds2, 1000; Ttr = 500.0, Δt = 0.001) 
        push!(Lyap1, lambd1[1])
        push!(Lyap2, lambd2[1])
    end
    Sup_x_pen[i] = maximum(Lyap1)
    Sup_x_pen2[i] = maximum(Lyap2)
    println("listo pendulo ",i)
end



plot(b1./1.90, Sup_x_pen, 
    xlabel = L"$\frac{\beta}{\omega^2}\sqrt{\frac{g}{r}}$",
    ylabel = L"$\max_{\theta_o}\left(\lambda\right)$",
    label = L"$\lambda_1$",
    size = (3467, 1600),
    xtickfontsize = 35,
    legendspacing = 9,
    legendfontsize = 31,
    legendmarkerspacing = 10,
    ytickfontsize = 35,
    #titlefontsize = 52,
   xguidefontsize = 38,
    yguidefontsize = 43,
    linewidth = 6,
    top_margin = 25mm,
    right_margin = 15mm,
    left_margin = 30mm,
    bottom_margin = 30mm
    
)
vline!([1/1900], 
label = L"$\frac{\beta}{\omega^2}\sqrt{\frac{g}{r}}= \frac{1}{1900}$", 
linestyle = :dash, 
color = :red,
linewidth = 6)
hline!([0], 
label = L"$\max_{\theta_o}\left(\lambda\right) = 0$", 
linestyle = :dash, 
color = :blue,
linewidth = 6)


savefig("resultados_finales/Lyapunov/Lyapunov_pendulo_sobre_b_1.png")


plot(b2./1.90, Sup_x_pen2, 
    xlabel = L"$\frac{\beta}{\omega^2}\sqrt{\frac{g}{r}}$",
    ylabel = L"$\max_{\theta_o}\left(\lambda\right)$",
    label = L"$\lambda_1$",
    size = (3467, 1600),
    xtickfontsize = 35,
    legendspacing = 9,
    legendfontsize = 31,
    legendmarkerspacing = 10,
    ytickfontsize = 35,
    #titlefontsize = 52,
   xguidefontsize = 38,
    yguidefontsize = 43,
    linewidth = 6,
    top_margin = 25mm,
    right_margin = 15mm,
    left_margin = 30mm,
    bottom_margin = 30mm
)
hline!([0], 
label = L"$\max_{\theta_o}\left(\lambda\right) = 0$", 
linestyle = :dash, 
color = :blue,
linewidth = 6)

savefig("resultados_finales/Lyapunov/Lyapunov_pendulo_sobre_b_2.png")


Threads.@threads for j in eachindex(a)
    for i in eachindex(b)
        Lyap1 = Vector{Float64}()
        #Lyap2 = Vector{Float64}()
        Ω = [a[j], 1.0, b[i]]
        #Ω2 = [a2[j], 1.0, b[i]]
        for xo in x_o
            incond = [xo, 0, t_start]
            ds = CoupledODEs(Pendulum!, incond, Ω)
            #ds2 = CoupledODEs(PhaseSpaceLE!, incond, Ω2)
            lambd1 = lyapunovspectrum(ds, 1000; Ttr = 500.0, Δt = 0.001) 
            #lambd2 = lyapunovspectrum(ds2, 1000; Ttr = 500.0, Δt = 0.01) 
            push!(Lyap1, lambd1[1])
            #push!(Lyap2, lambd2[1])
        end
        Sup_x[i, j] = maximum(Lyap1)
        #Sup_x2[j, i] = maximum(Lyap2)
    end
println("listo ", j)
end

s1 = heatmap(b, a, Sup_x, 
    ylabel = L"$\frac{\beta}{\omega^2}\sqrt{\frac{g}{r}}$",
    xlabel = L"$\Omega\sqrt{\frac{r}{g}}$",
    #label = L"$\lambda_1$",
    #size = (2300, 2100),
    xtickfontsize = 35,
    ytickfontsize = 35,
    #titlefontsize = 52,
   xguidefontsize = 38,
    yguidefontsize = 43,
    color = :seismic,  # Azul → Blanco → Rojo
    clim = (-maximum(abs.(Sup_x)), maximum(abs.(Sup_x)))  
)

plot(s1, 
    #plot_title = L"$\max_{\theta_o}\left(\lambda\right)$",
    #plot_titlefontsize = 26,
    layout = (1,1),
    size = (3467, 1600),
    top_margin = 25mm,
    right_margin = 15mm,
    left_margin = 30mm,
    bottom_margin = 30mm)
 
savefig("resultados_finales/Lyapunov/Lyapunov_pendulo_sobre_a_b.png")


#=

s2 = heatmap(b, a2, Sup_x2, 
    ylabel = L"$\frac{\beta}{\omega}$",
    xlabel = L"$\frac{2 \pi f}{\omega}$",
    #label = L"$\lambda_1$",
    #size = (2300, 2100),
    xtickfontsize = 35,
    ytickfontsize = 35,
    #titlefontsize = 52,
   xguidefontsize = 38,
    yguidefontsize = 43,
    color = :seismic,  # Azul → Blanco → Rojo
    clim = (-maximum(abs.(Sup_x)), maximum(abs.(Sup_x)))  
)

s2 = heatmap(b, a2, Sup_x2, 
    ylabel = L"$\frac{\beta}{\omega}$",
    xlabel = L"$\frac{2 \pi f}{\omega^2}$",
    #label = L"$\lambda_1$",
    #size = (2300, 2100),
    top_margin = 5mm,
    right_margin = 10mm,
    left_margin = 15mm,
    bottom_margin = 10mm,
    xtickfontsize = 25,
    ytickfontsize = 25,
    xguidefontsize = 33,
    yguidefontsize = 33,
    legendspacing = 9,
    legendfontsize = 31,
    legendmarkerspacing = 10,
    color = :seismic,  # Azul → Blanco → Rojo
    clim = (-maximum(abs.(Sup_x)), maximum(abs.(Sup_x)))  
)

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




=#

