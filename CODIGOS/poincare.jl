ENV["QT_QPA_PLATFORM"] = "xcb" # usado para resolver problemas de compatibilidad gráfica en Wayland, 
                               # puede retirarse si se usa W11 (gracias totales al usuario
                               # mkitti del blog de Julialang)
using Random
using Distributions
using Plots, Measures
gr()
using LaTeXStrings
# using FFTW
using Statistics
using DifferentialEquations, DynamicalSystems
using Printf

Random.seed!(5678)
const Dom::Int64 = 5
const F::Int64 = 300
const x_o = range(-pi, pi, length = Dom)
x_o_round = [round(i; digits = 4) for i in x_o]
const y_o::Float64 = 0
const w::Float64 = 1
const a = range(0.01, 2, length = F)
const b = range(0.01, 2, length = F)


@inline function Pendulum!(du, u, Ω, t)
    x, y = u
    a, b, p = Ω  
    du[1] = y
    du[2] = -(a*y + b * cos(p*t) + sin(x))
end

# b = 0.19, f = 0.3
# ylims = (-0.6308, -0.6302), xlims = (0.0327, 0.03285),

@inline function PhaseSpace!(du, u, p, t)
    x, y = u
    a, w, b = p
    du[1] = y
    du[2] = -(a * y + w * sin(b*t) * sin(x))
end

@inline function PhaseSpaceLE!(du, u, Ω, t)
    x, y, tau = u   
    a, b, p = Ω
    du[1] = y
    du[2] = -(a*y + b * sin(tau) * mod(x, 2*pi))
    du[3] = p
end

@inline function Mathieu1!(du, u, p, t)
    x, y, tau = u
    a, b, p = Ω
    du[1] = y
    du[2] = -(a * y + b * sin(tau) * mod(x, 2*pi))
    du[3] = p
end



@inline function Mathieu!(du, u, Ω, t)
    x, y, tau = u
    a, b, p = Ω
    du[1] = y*p/2
    du[2] = -(p)/2*(a*y + b * (0.5 +  sin(tau)) * (mod(x, 2*pi)))
    du[3] = p
end
rho0 = (b, om, gr) -> sqrt((b*om)^2 + (gr - om^2)^2)

function Laplace_points(xo, yo, om2, om, gr, b, t2)
    rhoo = rho0(b, om, gr)
    A = (gr-om^2)/(rhoo^2)
    B = (b*om^2)/(rhoo^2)
    a = b/2
    b = sqrt(gr-a^2)
    t = t2
    
    
    arg1 = a.*t
    arg2 = b.*t
    arg3 = om.*t
    argexp = (xo.*(cos.(arg2) + (a/b).*sin.(arg2))) .- om2 .* (-A.*(cos.(arg2) + a/b .* sin.(arg2)) .+ ((B*gr)/(om^2*b)).*sin.(arg2))
    argexpdif2 = (xo.*((a/b).*sin.(arg2))) .- om2 .* (-A.*(a/b .* sin.(arg2)) .+((B*gr)/(om^2*b)).*sin.(arg2))
    argexpdif = ((xo*b).*sin.(arg2)+om2.*((-A*b).*sin.(arg2).+((B*gr)/(om^2)).*cos.(arg2)))
    x = exp.(-arg1).*(argexp) .- (om2).*(A.*cos.(arg3)+ (B/om).*(sin.(arg3)))
    y = exp.(-arg1).*(-a.*argexpdif2 .- argexpdif) .- (om2).*(-(A*om).*sin.(arg3)+ (B).*(cos.(arg3)))
    y[1] = yo
    return x, y
end



function estrobo2(params_, yo, N)
    soluciones_estrobox = Vector{Vector{Float64}}(undef, 1)
    soluciones_estroboy = Vector{Vector{Float64}}(undef, 1)
    for (idx, x_) in enumerate([2.3776795463339164])
        estrobox = zeros(Float64, N)
        estroboy = zeros(Float64, N)
        u0 = [x_, yo]
        for i in 1:N     
            x, y = Laplace_points(u0[1], u0[2], params_[2], params_[3], 1.0, params_[1], LinRange(0, 2.0*pi/params_[3], 60000))
            x_end = mod(x[end], 2.0*pi)
            y_end = y[end]
            estrobox[i] = x_end
            estroboy[i] = y_end
            u0 = [x_end, y_end]
        end
        soluciones_estrobox[idx] = estrobox
        soluciones_estroboy[idx] = estroboy

    end 
    return (soluciones_estrobox, soluciones_estroboy)
    
end


function estrobo(xo, params_, yo, func, N)
    soluciones_estrobox = Vector{Vector{Float64}}(undef, length(xo))
    soluciones_estroboy = Vector{Vector{Float64}}(undef, length(xo))
    estrobox = zeros(Float64, N)
    estroboy = zeros(Float64, N)
    for (idx, x_) in enumerate(xo)
        u0 = [x_, yo]
        for i in 1:N
            tspanE = (0.0, (2*pi)/params_[3])       
            probl = ODEProblem(func, u0, tspanE, params_)
            sol = solve(probl, Tsit5(), reltol=1e-8, abstol=1e-8)
            x = Float64[w[1] for w in sol.u]
            y = Float64[w[2] for w in sol.u]
            x_end = mod(x[end], 2.0*pi) - pi
            y_end = y[end]
            estrobox[i] = x_end
            estroboy[i] = y_end
            u0 = [x_end, y_end]
        end
        soluciones_estrobox[idx] = estrobox
        soluciones_estroboy[idx] = estroboy

    end 
    return (soluciones_estrobox, soluciones_estroboy)
end

function estrobo3(xo, params_, yo, func, N)
    soluciones_estrobox = Vector{Vector{Float64}}(undef, length(xo))
    soluciones_estroboy = Vector{Vector{Float64}}(undef, length(xo))
    for (idx, x_) in enumerate(xo)
        u0 = [x_, yo]
        T = (2*pi)/params_[3]
        ds = CoupledODEs(func, u0, params_)
        smap = StroboscopicMap(ds, T)
        tr_X, tr_T = trajectory(smap, N, Ttr=1000)
        soluciones_estrobox[idx] = tr_X[:,1]
        soluciones_estroboy[idx] = tr_X[:,2]
        
    end 
    return (soluciones_estrobox, soluciones_estroboy)
end

#xformatter = val -> @sprintf("%.7f", val),
#yformatter = val -> @sprintf("%.7f", val),

Ω1 = [0.1, 1.0, 0.75]
Ω2 = [0.8, 1.0, 0.4]
Ω3 = [0.77, 1.0, 1.0]
#Estrobo2_x, Estrobo2_y = estrobo2(Ω2, y_o, 20000)
#Estrobo3_x, Estrobo3_y = estrobo2(Ω3, y_o, 20000)
#Estrobo1_x, Estrobo1_y = estrobo2(Ω1, y_o, 20000)
Estrobo1_x, Estrobo1_y = estrobo(x_o, Ω1, y_o, Pendulum!, 500000)
Estrobo2_x, Estrobo2_y = estrobo(x_o, Ω2, y_o, Pendulum!, 500000)
Estrobo3_x, Estrobo3_y = estrobo(x_o, Ω3, y_o, Pendulum!, 500000)
#Estrobo1_x, Estrobo1_y = estrobo3(x_o, Ω1, y_o, Pendulum!, 6000)
#Estrobo2_x, Estrobo2_y = estrobo3(x_o, Ω2, y_o, Pendulum!, 6000)
#Estrobo3_x, Estrobo3_y = estrobo3(x_o, Ω3, y_o, Pendulum!, 6000)
println("Listos los resultados")

#title = string(L"$\frac{\beta}{\omega} = $",Ω1[1], L" $, \frac{2 \pi f}{\omega} = $",Ω1[3]),
#title =  string(L"$\beta = \frac{1}{1900}  \omega^2\sqrt{\frac{r}{g}}$"),


es1 = scatter(Estrobo1_x[1], Estrobo1_y[1], 
    title =  string(L"$\beta = 190  \omega^2\sqrt{\frac{r}{g}}$"),
    label = string(L"$\theta_o = $",x_o_round[1]),
    #yformatter = v -> string(round(v, digits=3)),
    #xformatter = v -> string(round(v, digits=1)),
    #ylims =(-0.005, -0.004),
    #xlims = (-1.5, 0),
    xtickfontsize = 30,
    ytickfontsize = 30,
    legendspacing = 9,
    legendfontsize = 31,
    legendmarkerspacing = 10,
    markersize = 5,
    titlefontsize = 42,
    color = :red
    #legend = false
    )



#=
for i in 2:Dom
    scatter!(Estrobo1_x[i], Estrobo1_y[i], 
    label = string(L"$\theta_o = $",x_o_round[i]),
    xtickfontsize = 30,
    ytickfontsize = 30,
    legendspacing = 9,
    legendfontsize = 31,
    legendmarkerspacing = 10,
    markersize = 11
    )
end
=#

#L"$\frac{\beta}{\omega} = 0.001, \frac{2 \pi f}{\omega} = 1.00$"

es2 = scatter(Estrobo1_x[5], Estrobo1_y[5], 
    title =  string(L"$\beta = \frac{1}{1900}  \omega^2\sqrt{\frac{r}{g}}$"),
    label = string(L"$\theta_o = $",x_o_round[5]),
    #yformatter = v -> string(round(v, digits=3)),
    #xformatter = v -> string(round(v, digits=2)),
    xtickfontsize = 30,
    ytickfontsize = 30,
    legendspacing = 9,
    legendfontsize = 31,
    legendmarkerspacing = 10,
    markersize = 5,
    titlefontsize = 42,
    color = :green
    #legend = false
)



#=
for i in 2:Dom
    scatter!(Estrobo2_x[i], Estrobo2_y[i], 
    label = string(L"$\theta_o = $",x_o_round[i]),
    xtickfontsize = 30,
    ytickfontsize = 30,
    legendspacing = 9,
    legendfontsize = 31,
    legendmarkerspacing = 10,
    markersize = 11
    )
end
=#


es3 = scatter(Estrobo1_x[4], Estrobo1_y[4],
    title =  string(L"$\beta = \frac{150}{95}  \omega^2\sqrt{\frac{r}{g}}$"),
    label = string(L"$\theta_o = $",x_o_round[4]),
    #yformatter = v -> string(round(v, digits=3)),
    #xformatter = v -> string(round(v, digits=2)),
    xtickfontsize = 30,
    ytickfontsize = 30,
    legendspacing = 9,
    legendfontsize = 31,
    legendmarkerspacing = 10,
    markersize = 5,
    titlefontsize = 42  
)


#=
for i in 2:Dom
    scatter!(Estrobo3_x[i], Estrobo3_y[i], 
    label = string(L"$\theta_o = $",x_o_round[i]),
    xtickfontsize = 30,
    ytickfontsize = 30,
    legendspacing = 9,
    legendfontsize = 31,
    legendmarkerspacing = 10,
    markersize = 11
    )
end
=#

plot(es1, es2, es3,
    plot_title = string(L"$\frac{\beta}{\omega} = $",Ω1[1], L" $, \frac{2 \pi f}{\omega} = $",Ω1[3]),
    xlabel = L"$\theta$",
    ylabel = L"$\frac{d\theta}{dt}$",
    ylabelfontsize = 38,
    xlabelfontsize = 43,
    plot_titlefontsize = 42,  
    layout = (1, 3),
    size = (3567, 1600),
    top_margin = 25mm,
    right_margin = 15mm,
    left_margin = 30mm,
    bottom_margin = 30mm)
savefig("resultados_finales/Poincare/ec1-caos.png")



#=

for i in 2:Dom
    scatter!(Estrobo2_x[i], Estrobo2_y[i], 
    label = string(L"$\theta_o = $",x_o_round[i]),
    xtickfontsize = 27,
    ytickfontsize = 27,
    xguidefontsize = 30,
    yguidefontsize = 28,
    markersize = 20,
    titlefontsize = 42,
    legendspacing = 9,              # Cambios en espaciado vertical
    legendfontsize = 22,            # Tamaño de fuente
    legendmarkerspacing = 10       # Espacio marcador-texto
    )
end



for i in 2:Dom
    scatter!(Estrobo3_x[i], Estrobo3_y[i], 
    label = string(L"$\theta_o = $",x_o_round[i]),
    xtickfontsize = 27,
    ytickfontsize = 27,
    xguidefontsize = 30,
    yguidefontsize = 28,
    markersize = 20,
    titlefontsize = 42,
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
        probl = ODEProblem(Pendulum!, incond, tspan, Ω)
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


