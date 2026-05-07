using Random
using Distributions
using Plots, Measures
gr()
using LaTeXStrings
using Statistics
using DifferentialEquations

Random.seed!(5678)

const t_start::Int64 = 0
const t_end::Int64 = 1000
const Dom::Int64 = 110
const F::Int64 = 1000
const Xf::Int64 = 5000
const x_o = rand(Uniform(-1,1), Dom) .* (π)
const y_o::Float64 = 0
const w::Float64 = 1
const b = range(0.01, 0.9, length = Xf).*w
const f = range(0.1, 1.5, length = F).*(2)
tspan = (t_start, t_end)


@inline function PhaseSpace!(du::Vector{Float64}, u::Vector{Float64}, p::Vector{Float64}, t::Float64)
    x, y = u
    b, w, p_forcing, c = p  # Renombro p_forcing para no confundir con tiempo
    du[1] = y
    du[2] = -(b*y + w^2 * cos(p_forcing * t) + c * sin(x))
end

Ω1 = [0.0, 0.0, 1.0, 100.0]
Ω4 = [1.0, 1.0, 1.0, 100.0]
Ω2 = [1.0, 0.0, 1.0, 100.0]
Ω3 = [0.0, 1.0, 1.0, 100.0]

Q = [Ω2, Ω4]

soluciones_guardadas = []

for i in Q  
    u0 = [x_o[100], y_o]
    probl = ODEProblem(PhaseSpace!, u0, tspan, i)
    println("Resolviendo con parámetros: ", i)
    sol = solve(probl, Tsit5(), reltol=1e-8, abstol=1e-8)
    push!(soluciones_guardadas, sol)  # Guardo la solución completa, no solo sol.u
    println("listo ", i)
end

Energia = []
solucion00_x = []
solucion00_y = []

N_puntos = 1000 
t_salida = range(t_start, t_end, length=N_puntos)

for i in 1:5
    u0 = [x_o[13*i], y_o]
    E1 = -100*cos(x_o[13*i])   
    probl = ODEProblem(PhaseSpace!, u0, tspan, Ω1)
    sol = solve(probl, Tsit5(), reltol=1e-8, abstol=1e-8, saveat=t_salida)
    x = [t[1] for t in sol.u]
    y = [t[2] for t in sol.u]
    push!(solucion00_x, x)
    push!(solucion00_y, y)  
    push!(Energia, round(E1; digits = 3))
end


labels = [string(L"$E = $", i, L" $s^{-2}$") for i in Energia]
# Para graficar necesitas extraer los valores de x e y de la solución
# La solución es un objeto que contiene los valores de tiempo y los estados
println("Primera solución: tamaño = ", length(soluciones_guardadas[1].u))

PS1 = plot(title = string(L"Caso $\kappa = 0,\ \omega^2 = 0$"),
           xlabel = L"$\theta$",
           ylabel = L"$\dot{\theta}$",
           xguidefontsize = 20,
           yguidefontsize = 20)

for i in 1:5
    plot!(PS1, solucion00_x[i], solucion00_y[i], label = labels[i])
end

println("listo PS1")

P1 = plot(xlabel = L"$\theta$",
           ylabel = L"$\dot{\theta}$",
           xguidefontsize = 35,
           yguidefontsize = 35)

p1 = plot(P1, solucion00_x[1], solucion00_y[1], label = labels[1])
p2 = plot(P1, solucion00_x[2], solucion00_y[2], label = labels[2])
p3 = plot(P1, solucion00_x[3], solucion00_y[3], label = labels[3])
p4 = plot(P1, solucion00_x[4], solucion00_y[4], label = labels[4])
p5 = plot(P1, solucion00_x[5], solucion00_y[5], label = labels[5])

plot(p1, p2, p3, p4, p5,
    layout = (1,5),
    size = (3100, 1000),
    top_margin = 15mm,
    right_margin = 5mm,
    left_margin = 19mm,
    bottom_margin = 15mm,
    plot_title = string(L"Caso $\kappa = 0,\ \omega^2 = 0$"),
    plot_titlefontsize = 35,
    legendfontsize = 20)

savefig("espacio_fase_energias.png")

PS4 = plot(soluciones_guardadas[2],    
    idxs=(1,2),
    label = false,
    xlabel = L"$\theta$",
    ylabel = L"$\dot{\theta}$",
    xguidefontsize = 20,
    yguidefontsize = 20,
    title = L"Caso $\kappa \neq 0,\ \omega^2 \neq 0$")
println("listo PS2")

PS2 = plot(soluciones_guardadas[1],
    idxs=(1,2),  # Grafica la componente 1 (x) vs componente 2 (y)
    label = false,
    xlabel = L"$\theta$",
    ylabel = L"$\dot{\theta}$",
    xguidefontsize = 20,
    yguidefontsize = 20,
    title = L"Caso $\kappa \neq 0,\ \omega^2 = 0$")
println("listo PS4")

plot(PS2, PS4,
    layout = (1, 2),
    size = (1300, 500),
    top_margin = 20mm,
    right_margin = 20mm,
    left_margin = 15mm,
    bottom_margin = 15mm)
savefig("espacios_fase_pendulos.png")
println("todo listo")