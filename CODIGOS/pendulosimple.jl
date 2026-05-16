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
const Dom::Int64 = 110*3
const F::Int64 = 1000
const Xf::Int64 = 5000
const x_o = range(-2*pi, 2*pi, length = Dom)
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
Ω2 = [1.0, 0.0, 1.0, 100.0]
Ω3 = [20.0, 0.0, 1.0, 100.0]
Ω4 = [35.0, 0.0, 1.0, 100.0]
Ω5 = [1.0, 3.0, 9.0, 100.0]
Ω6 = [20.0, 3.0, 9.0, 100.0]
Ω7 = [35.0, 3.0, 9.0, 100.0]

Q = [Ω2, Ω3, Ω4, Ω5, Ω6, Ω7]

soluciones_guardadas = []

for i in Q  
    u0 = [x_o[15], y_o]
    probl = ODEProblem(PhaseSpace!, u0, tspan, i)
    println("Resolviendo con parámetros: ", i, ", ", u0)
    sol = solve(probl, Tsit5(), reltol=1e-8, abstol=1e-8)
    push!(soluciones_guardadas, sol)  # Guardo la solución completa, no solo sol.u
    println("listo ", i)
end

solucion00_x = []
solucion00_y = []

N_puntos = 1000 
t_salida = range(t_start, t_end, length=N_puntos)

E = [10, 50, 100, 150, 250]

function Thetadot(e, x)
    argumento = 2 * (e + 100 * cos(x))
    if argumento >= 0
        return sqrt(argumento)
    else
        return NaN  # O devolver missing
    end
end

p = plot(xlabel = L"$\theta$",ylabel = L"$\dot{\theta}$", title=string(L"Caso $\kappa = 0,\ \omega^2 = 0$"),
         legend=:topleft, grid=true, size = (1000, 500),
    top_margin = 5mm,
    right_margin = 2mm,
    left_margin = 5mm,
    bottom_margin = 8mm)
colores = [:red, :blue, :green, :purple, :orange]

for (idx, i) in enumerate(E)
    omega_pos = Thetadot.(i, x_o)
    valid_indices = @. 2*(i + 10*cos(x_o)) >= 0
    theta_valid = x_o[valid_indices]
    omega_pos_valid = omega_pos[valid_indices]
    
    color_actual = colores[idx]
    
    # Graficar ambas ramas con el MISMO color
    scatter!(p, theta_valid, omega_pos_valid, 
             label="E = $(round(i; digits = 3))", 
             linewidth=1, color=color_actual)
    scatter!(p, theta_valid, -omega_pos_valid, 
             label=false, linewidth=1, color=color_actual)
end

savefig(p, "espacio_fase_energias.png")

PS4_3 = plot(soluciones_guardadas[1],    
    idxs=(1,2),
    label = L"$\kappa = 1$",
    xlabel = L"$\theta$",
    ylabel = L"$\dot{\theta}$",
    xguidefontsize = 20,
    yguidefontsize = 15)
PS4_4 = plot(soluciones_guardadas[2],    
    idxs=(1,2),
    label = L"$\kappa = 20$",
    xlabel = L"$\theta$",
    ylabel = L"$\dot{\theta}$",
    xguidefontsize = 20,
    yguidefontsize = 15)
PS4_5 = plot(soluciones_guardadas[3],    
    idxs=(1,2),
    label = L"$\kappa = 35$",
    xlabel = L"$\theta$",
    ylabel = L"$\dot{\theta}$",
    xguidefontsize = 20,
    yguidefontsize = 15)

PS2_3 = plot(soluciones_guardadas[4],
    idxs=(1,2),  
    label = L"$\kappa = 1,\ \omega^2 = 3$",
    xlabel = L"$\theta$",
    ylabel = L"$\dot{\theta}$",
    xguidefontsize = 20,
    yguidefontsize = 20)
PS2_4 = plot(soluciones_guardadas[5],
    idxs=(1,2),  
    label = L"$\kappa = 20,\ \omega^2 = 3$",
    xlabel = L"$\theta$",
    ylabel = L"$\dot{\theta}$",
    xguidefontsize = 20,
    yguidefontsize = 20)
PS2_5 = plot(soluciones_guardadas[6],
    idxs=(1,2),  
    label = L"$\kappa = 35,\ \omega^2 = 3$",
    xlabel = L"$\theta$",
    ylabel = L"$\dot{\theta}$",
    xguidefontsize = 20,
    yguidefontsize = 20)


plot(PS4_3,PS4_4,PS4_5,
    layout = (1, 3),
    size = (1300, 500),
    top_margin = 5mm,
    right_margin = 2mm,
    left_margin = 8mm,
    bottom_margin = 5mm,
    plot_title = L"Caso $\kappa \neq 0,\ \omega^2 = 0$")
savefig("espacios_fase_pendulos_4.png")

plot(PS2_3,PS2_4,PS2_5,
    layout = (1, 3),
    size = (1300, 500),
    top_margin = 5mm,
    right_margin = 2mm,
    left_margin = 8mm,
    bottom_margin = 5mm,
    plot_title = L"Caso $\kappa \neq 0,\ \omega^2 \neq 0$")
savefig("espacios_fase_pendulos_2.png")

println("todo listo")