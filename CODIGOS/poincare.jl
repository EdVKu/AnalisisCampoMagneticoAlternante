using Random
using Distributions
using Plots, Measures
gr()
using LaTeXStrings
# using FFTW
using Statistics
using DifferentialEquations
using Printf

Random.seed!(5678)

const Dom::Int64 = 330
const F::Int64 = 300
const x_o = LinRange(-π, π, Dom)
const y_o::Float64 = 0
const w::Float64 = 1
const a = range(0.01, 2, length = F)
const b = range(0.01, 2, length = F)


@inline function Pendulum!(du, u, p, t)
    x, y = u
    p_forcing, b, w = p  # Renombro p_forcing para no confundir con tiempo
    du[1] = y
    du[2] = -(b*y + w * cos(p_forcing * t) + sin(x)) 
end

# ylims = (-0.6308, -0.6302), xlims = (0.0327, 0.03285),

@inline function PhaseSpace!(du, u, p, t)
    x, y = u
    p_force, a, b = p
    du[1] = y
    du[2] = -(a * y + sin(b*t) * sin(x))
end

function estrobo(xo, params_, yo, func, N)
    soluciones_estrobo = Float64[]
    estrobox = []
    estroboy = []
    u0 = [xo[290], yo]
    for i in 0:(N-1)
        tspanE = (0, 2*pi)       
        probl = ODEProblem(func, u0, tspanE, params_)
        sol = solve(probl, Rodas5P(), reltol=1e-8, abstol=1e-8)
        x = [w[1] for w in sol.u]
        y = [w[2] for w in sol.u]
        push!(estrobox, x[end] % (2 * pi))
        push!(estroboy, y[end])
        u0 = [x[end] % (2 * pi), y[end]]
    end
    soluciones_estrobo = [estrobox, estroboy]
    return soluciones_estrobo

end
#xformatter = val -> @sprintf("%.7f", val),
#yformatter = val -> @sprintf("%.7f", val),

Ω1 = [1.0, 1.90, 0.01]
Ω2 = [1.0, 0.01, 1.90]
Ω3 = [1.0, 1.5, 0.95]
Estrobo1 = estrobo(x_o, Ω1, y_o, Pendulum!, 10000)
Estrobo2 = estrobo(x_o, Ω2, y_o, Pendulum!, 10000)
Estrobo3 = estrobo(x_o, Ω3, y_o, Pendulum!, 10000)
es1 = scatter(Estrobo1[1], Estrobo1[2], 
    label = L"\beta = {190} \omega^2",
    xtickfontsize = 22,
    ytickfontsize = 22,
    xguidefontsize = 35,
    yguidefontsize = 33,
    titlefontsize = 20,
    legendspacing = 9,              # Cambios en espaciado vertical
    legendfontsize = 22,            # Tamaño de fuente
    legendmarkerspacing = 10       # Espacio marcador-texto
    )
es2 = scatter(Estrobo2[1], Estrobo2[2], 
    label = L"\beta = \frac{1}{190} \omega^2",
    xtickfontsize = 22,
    ytickfontsize = 22,
    xguidefontsize = 35,
    yguidefontsize = 33,
    titlefontsize = 20,
    legendspacing = 9,              # Cambios en espaciado vertical
    legendfontsize = 22,            # Tamaño de fuente
    legendmarkerspacing = 10       # Espacio marcador-texto
)
es3 = scatter(Estrobo3[1], Estrobo3[2],
    label = L"\beta = \frac{150}{95} \omega^2",
    xtickfontsize = 22,
    ytickfontsize = 22,
    xguidefontsize = 35,
    yguidefontsize = 33,
    titlefontsize = 20,
    legendspacing = 9,              # Cambios en espaciado vertical
    legendfontsize = 22,            # Tamaño de fuente
    legendmarkerspacing = 10       # Espacio marcador-texto
)

plot(es1,es2, es3,
    xlabel = L"$\theta$",
    ylabel = L"$\frac{d\theta}{d\tau}$",
    layout = (3, 1),
    size = (2300, 2100),
    top_margin = 10mm,
    right_margin = 8mm,
    left_margin = 20mm,
    bottom_margin = 20mm)
savefig("poincare/pendulos.png")

#=

Sup_x = Array{Float64, 2}(undef, Dom, F)
Sup_y = Array{Float64, 2}(undef, Dom, F)

for i in eachindex(x_o)
    #Lyap1 = Vector{Float64}()
    #Lyap2 = Vector{Float64}()
    for j in eachindex(b)
        incond = [x_o[i], 0]
        Ω = [a[60], b[j]]
        probl = ODEProblem(PhaseSpace!, incond, tspan, Ω)
        sol_ = solve(probl, Tsit5(), reltol=1e-8, abstol=1e-8)
        x = [w[1] for w in sol_.u]
        y = [w[2] for w in sol_.u]
        l1, l2 = Lyapunov(x, y)
        #push!(Lyap1, l1)
        #push!(Lyap2, l2)
        Sup_x[i, j] = l1
        Sup_y[i, j] = l2
    end
    println("listo", i)
end

E1 = heatmap(x_o, b, Sup_x, label = L"$x$", 
xlabel = L"$x_o$", ylabel = L"$\frac{\beta}{2\pi f}$")
E2 = heatmap(x_o, b, Sup_y, label = L"$\dot{x}$", 
xlabel = L"$x_o$", ylabel = L"$\frac{\beta}{2\pi f}$")

plot(E1, E2,
    layout = (2,1),
    size = (800, 800))  

savefig("resultados_finales/Lyapunov/Lyapunov_sobre_b_xo.png")

=#
