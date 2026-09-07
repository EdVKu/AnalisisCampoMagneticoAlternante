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

const Dom::Int64 = 5
const F::Int64 = 300
const x_o = LinRange(-pi, pi, Dom)
x_o_round = [round(i; digits = 4) for i in x_o]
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

# b = 0.19, f = 0.3
# ylims = (-0.6308, -0.6302), xlims = (0.0327, 0.03285),

@inline function PhaseSpace!(du, u, p, t)
    x, y = u
    a, w, b = p
    du[1] = y
    du[2] = -(a * y + w * sin(b*t) * sin(x))
end

@inline function Mathieu1!(du, u, p, t)
    x, y = u
    a, b, w = p
    du[1] = y
    du[2] = -(a * y + w * sin(b*t) * mod(x, 2*pi))
end



@inline function Mathieu!(du, u, Ω, t)
    x, y, tau = u
    p, b, w = Ω
    du[1] = y*p/2
    du[2] = -(p)/2*(b*y + w * (0.5 +  sin(tau)) * (mod(x, 2*pi)))
    du[3] = p
end

function estrobo(xo, params_, yo, func, N)
    soluciones_estrobox = Vector{Vector{Float64}}(undef, length(xo))
    soluciones_estroboy = Vector{Vector{Float64}}(undef, length(xo))
    for (idx, x_) in enumerate(xo)
        estrobox = zeros(Float64, N)
        estroboy = zeros(Float64, N)
        u0 = [x_, yo, 0]
        for i in 1:N
            tspanE = (0.0, 2.0*pi/params_[1])       
            probl = ODEProblem(func, u0, tspanE, params_)
            sol = solve(probl, Rodas5P(), reltol=1e-8, abstol=1e-8)
            x = Float64[w[1] for w in sol.u]
            y = Float64[w[2] for w in sol.u]
            x_end = mod(x[end], 2.0*pi)
            y_end = y[end]
            estrobox[i] = x_end
            estroboy[i] = y_end
            u0 = [x_end, y_end, tspanE[end]]
        end
        soluciones_estrobox[idx] = estrobox
        soluciones_estroboy[idx] = estroboy

    end 
    return (soluciones_estrobox, soluciones_estroboy)
end
#xformatter = val -> @sprintf("%.7f", val),
#yformatter = val -> @sprintf("%.7f", val),

Ω1 = [0.05, 1.0, 0.25]
Ω2 = [0.39, 1.0, 1.0]
Ω3 = [0.001, 1.0, 1.0]


Estrobo2_x, Estrobo2_y = estrobo(x_o, Ω2, y_o, Mathieu!, 1000)
Estrobo3_x, Estrobo3_y = estrobo(x_o, Ω3, y_o, Mathieu!, 1000)
Estrobo1_x, Estrobo1_y = estrobo(x_o, Ω1, y_o, Mathieu!, 1000)
println("Listos los resultados")

es1 = scatter(Estrobo1_x[1], Estrobo1_y[1], 
    title = L"$\frac{\beta}{\omega} = 0.05, \frac{2 \pi f}{\omega} = 0.25$",
    label = string(L"$x_o = $",x_o_round[1]),
    xtickfontsize = 27,
    ytickfontsize = 27,
    xguidefontsize = 29,
    yguidefontsize = 29,
    legendspacing = 9,
    legendfontsize = 25,
    legendmarkerspacing = 10,
    markersize = 10,
    titlefontsize = 35
    )


#=
for i in 2:Dom
    scatter!(Estrobo1_x[i], Estrobo1_y[i], 
    label = string(L"$x_o = $",x_o_round[i]),
    xtickfontsize = 27,
    ytickfontsize = 27,
    xguidefontsize = 30,
    yguidefontsize = 28,
    markersize = 10,
    titlefontsize = 35,
    legendspacing = 9,              # Cambios en espaciado vertical
    legendfontsize = 22,            # Tamaño de fuente
    legendmarkerspacing = 10       # Espacio marcador-texto
    )
end
=#

es2 = scatter(Estrobo2_x[1], Estrobo2_y[1], 
    title = L"$\frac{\beta}{\omega} = 0.39, \frac{2 \pi f}{\omega} = 1.00$",
    label = string(L"$x_o = $",x_o_round[1]),
    xtickfontsize = 27,
    ytickfontsize = 27,
    xguidefontsize = 29,
    yguidefontsize = 29,
    legendspacing = 9,
    legendfontsize = 25,
    legendmarkerspacing = 10,
    markersize = 10,
    titlefontsize = 35
)

es3 = scatter(Estrobo3_x[1], Estrobo3_y[1],
    title = L"$\frac{\beta}{\omega} = 0.001, \frac{2 \pi f}{\omega} = 1.00$",
    label = string(L"$x_o = $",x_o_round[1]),
    xtickfontsize = 27,
    ytickfontsize = 27,
    xguidefontsize = 29,
    yguidefontsize = 29,
    legendspacing = 9,
    legendfontsize = 25,
    legendmarkerspacing = 10,
    markersize = 10,
    titlefontsize = 35
)

#=

for i in 2:Dom
    scatter!(Estrobo2_x[i], Estrobo2_y[i], 
    label = string(L"$x_o = $",x_o_round[i]),
    xtickfontsize = 27,
    ytickfontsize = 27,
    xguidefontsize = 30,
    yguidefontsize = 28,
    markersize = 10,
    titlefontsize = 35,
    legendspacing = 9,              # Cambios en espaciado vertical
    legendfontsize = 22,            # Tamaño de fuente
    legendmarkerspacing = 10       # Espacio marcador-texto
    )
end



for i in 2:Dom
    scatter!(Estrobo3_x[i], Estrobo3_y[i], 
    label = string(L"$x_o = $",x_o_round[i]),
    xtickfontsize = 27,
    ytickfontsize = 27,
    xguidefontsize = 30,
    yguidefontsize = 28,
    markersize = 10,
    titlefontsize = 35,
    legendspacing = 9,              # Cambios en espaciado vertical
    legendfontsize = 22,            # Tamaño de fuente
    legendmarkerspacing = 10       # Espacio marcador-texto
    )
end

=#
#=

Sup_x = Array{Float64, 2}(undef, Dom, F)
Sup_y = Array{Float64, 2}(undef, Dom, F)

for i in eachindex(x_o)
    #Lyap1 = Vector{Float64}()
    #Lyap2 = Vector{Float64}()
    for j in eachindex(b)
        incond = [x_o_round[i], 0]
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

plot(es1, es2, es3,
    xlabel = L"$\theta$",
    ylabel = L"$\frac{d\theta}{d\tau}$",
    ylabelfontsize = 30,
    xlabelfontsize = 40,
    layout = (1, 3),
    size = (3900, 2000),
    top_margin = 35mm,
    right_margin = 20mm,
    left_margin = 40mm,
    bottom_margin = 30mm)
savefig("resultados_finales/Poincare/poincare/ec1_comparaciones_Mathieu.png")
