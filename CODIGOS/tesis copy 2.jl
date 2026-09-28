# figura de duplicación de periodos
# revisar lo que ocurre con las trayectorias en el espacio fase a baja frecuencias 
# sacar periodos temporales
# investigar diagramas de bifurcacion
ENV["QT_QPA_PLATFORM"] = "xcb" # usado para resolver problemas de compatibilidad gráfica en Wayland, 
                               # puede retirarse si se usa W11 (gracias totales al usuario
                               # mkitti del blog de Julialang)
using Random
using Trapz
using Distributions
using Plots, Measures
gr()
using LaTeXStrings
# using FFTW
using Statistics
using DifferentialEquations

Random.seed!(5678)

const t_start::Int64 = 0
const Trange::Int64 = 90
const t_end::Int64 = 1000
const t_range = t_end - t_start
const Dom::Int64 = 110
const F::Int64 = 1000
const Xf::Int64 = 5000
const x_o = rand(Uniform(-1,1), Dom) .* (π)
const y_o::Float64 = 0
const w::Float64 = 1
const b = range(0.1, 0.9, length = Xf).*w
const f = range(0.01, 1.5, length = F)
const T_ = range(5, t_end, length = Trange)

tspan = (t_start, t_end)

# xo = sort(x_o)

# revisar β ∈ [0.01,0.1999], f ∈ (0.1,2.2] 


@inline function PhaseSpace!(du::Vector{Float64}, u::Vector{Float64}, Ω::Vector{Float64}, t::Float64)
    x, y = u
    a, b, p = Ω
    du[1] = y
    du[2] = -(a*y + b * sin(p*t) * sin(x))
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

@inline function Mathieu!(du::Vector{Float64}, u::Vector{Float64}, Ω::Vector{Float64}, t::Float64)
    x, y = u
    b, w, p = Ω
    du[1] = y*p/2
    du[2] = -(p)/2*(b*y +  (0.5 +  sin(p*t)) * (x % (2 * π)) * w)
end

@inline function PhaseSpaceLEmod2pi!(du::Vector{Float64}, u::Vector{Float64}, Ω::Vector{Float64}, t::Float64)
    x, y = u
    b, w, p = Ω
    du[1] = y
    du[2] = -(b*y + w^2 * sin(p*t) * (x % (2 * π)))
end

@inline function PhaseSpaceLE!(du::Vector{Float64}, u::Vector{Float64}, Ω::Vector{Float64}, t::Float64)
    x, y = u
    b, w, p = Ω
    du[1] = y
    du[2] = -(b*y + w^2 * sin(p*t) * x)
end
prueba, prueba2, prueba3, prueba4 = zeros(length(T_)),zeros(length(T_)),zeros(length(T_)),zeros(length(T_))
vtot, vtot2, vtot3, vtot4 = zeros(5, length(f)), zeros(5, length(f)), zeros(5, length(f)), zeros(5, length(f))
xos = [i*20 for i in 1:5]
# [b[i],w,f[1,5,15,25]]
function vprom(b_,xo::Float64,w_::Float64,f_,yo::Float64, func)
    yr = zeros(length(f_))
    incond = [xo,yo]
    for i in eachindex(f_)
        Ω = [b_,w_,f_[i]]
        probl = ODEProblem(func, incond, tspan, Ω)
        sol = solve(probl, Tsit5(), reltol=1e-8, abstol=1e-8)
        Ymean = trapz(sol.t,[t[2] for t in sol.u])/(t_end-t_start)
        if Ymean < 1e70
            yr[i] = Ymean
        else
            yr[i] = 1e70
        end
    end
    return yr
end

function vpromTest(b_,xo::Float64,f_,yo::Float64, func, t_end)
    T = (t_start, t_end)
    incond = [xo,yo]
    Ω = [b_,1.0,f_]
    probl = ODEProblem(func, incond, T, Ω)
    sol = solve(probl, Tsit5(), reltol=1e-8, abstol=1e-8)
    Ymean = trapz(sol.t,[t[2] for t in sol.u])/(t_end-t_start)
    return Ymean
end

beta_ = [0.05, 0.5, 0.7, 0.8]

#=

for j in eachindex(beta_)
    vtot[j,:] = abs.(vprom(beta_[j],x_o[xos[1]],w,f,y_o, PhaseSpaceLEmod2pi!))
    println("listo ", j)
end
#labels = [string(L"$x_o =$ ", round(x_o[xos[i]]; digits = 2)) for i in 1:5]

b1 = scatter(f, vtot[1,:], 
    label = false,
    title = L"$\beta = 0.05$",
    xlabel = L"$2 \pi f$",
    ylabel = L"$\vert\left<v\right>\vert$")

b2 = scatter(f, vtot[2,:], 
    label = false,
    title = L"$\beta = 0.5$",
    xlabel = L"$2 \pi f$",
    ylabel = L"$\vert\left<v\right>\vert$")

#label = [L"$\beta = 0.05$" L"$\beta = $0.1" L"$\beta = $0.5" L"$\beta = $0.7" L"$\beta = $0.8"],

b3 = scatter(f, vtot[3,:], 
    label = false,
    title = L"$\beta = 0.7$",
    xlabel = L"$2 \pi f$",
    ylabel = L"$\vert\left<v\right>\vert$")

b4 = scatter(f, vtot[4,:], 
    label = false,
    title = L"$\beta = 0.8$",
    xlabel = L"$2 \pi f$",
    ylabel = L"$\vert\left<v\right>\vert$")

#b5 = scatter(f, vtot[5,:], 
#    label = false,
#    title = L"$\beta = 0.8$",
#    xlabel = L"$2 \pi f$",

#    ylabel = L"$\vert\left<v\right>\vert$")

plot(b1, b2, b3, b4, 
    layout = (2, 2),
    xguidefontsize = 55,
    yguidefontsize = 55,
    xtickfontsize = 40,
    ytickfontsize = 40,
    titlefontsize = 65,
    legendspacing = 15,
    legendfontsize = 29,
    legendmarkerspacing = 15,
    size = (3467, 2000),
    markersize = 15,
    top_margin = 30mm,
    right_margin = 15mm,
    left_margin = 35mm,
    bottom_margin = 35mm)  

savefig("solsobref_b_$(beta_)_LE.png")
println("todo listo")

=#

for (k, j) in enumerate(T_)          
    prueba[k]  = abs.(vpromTest(beta_[1], x_o[xos[1]], 0.5, y_o, Mathieu!, j))
    prueba2[k] = abs.(vpromTest(beta_[2], x_o[xos[1]], 0.5, y_o, Mathieu!, j))
    prueba3[k] = abs.(vpromTest(beta_[3], x_o[xos[1]], 0.5, y_o, Mathieu!, j))
    prueba4[k] = abs.(vpromTest(beta_[4], x_o[xos[1]], 0.5, y_o, Mathieu!, j))
end

p1 = plot(T_, prueba, 
    label = false,
    xlabel = L"$T$",
    ylabel = L"$\vert\left<v\right>\vert$",
    title = string(L"$\beta = $ ",beta_[1]))

p2 = plot(T_, prueba2, 
    label = false,
    xlabel = L"$T$",
    ylabel = L"$\vert\left<v\right>\vert$",
    title = string(L"$\beta = $ ",beta_[2]))

p3 = plot(T_, prueba3, 
    label = false,
    xlabel = L"$T$",
    ylabel = L"$\vert\left<v\right>\vert$",
    title = string(L"$\beta = $ ",beta_[3]))

p4 = plot(T_, prueba4, 
    label = false,
    xlabel = L"$T$",
    ylabel = L"$\vert\left<v\right>\vert$",

    title = string(L"$\beta = $ ",beta_[4]))

plot(p1, p2, p3, p4, 
    layout = (2, 2),
    xguidefontsize = 55,
    titlefontsize = 55,
    yguidefontsize = 55,
    xtickfontsize = 40,
    ytickfontsize = 40,
    legendspacing = 15,
    legendfontsize = 35,
    legendmarkerspacing = 15,
    size = (3467, 2000),
    linewidth = 5,
    top_margin = 30mm,
    right_margin = 15mm,
    left_margin = 35mm,
    bottom_margin = 35mm)  


savefig("Pruebas/Pruebassolsobref_b_$(beta_)_LE.png")
println("todo listo")


# Encontrar los valores para T(α), T(̇α)
# Utilizar estos valores de T para obtener valores promedio de α, particionando el tiempo total en trozos de periodo T
# Obtener las soluciones y presentarlas en un diagrama de bifurcacion respecto a f
