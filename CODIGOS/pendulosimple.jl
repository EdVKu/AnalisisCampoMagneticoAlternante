ENV["QT_QPA_PLATFORM"] = "xcb" # usado para resolver problemas de compatibilidad gráfica en Wayland, 
                               # puede retirarse si se usa W11 (gracias totales al usuario
                               # mkitti del blog de Julialang)
using Random
using Distributions
using Plots, Measures
gr()
using LaTeXStrings
using Statistics, StatsBase
using DifferentialEquations

Random.seed!(5678)

const t_start::Int64 = 0
const t_end::Int64 =1000
const Dom::Int64 = 110*3
const F::Int64 = 1000
const Xf::Int64 = 5000
const x_o = range(-2.9, 2.9, length = Dom)
const y_o::Float64 = 0
const w::Float64 = 1
const b = range(0.01, 0.9, length = Xf).*w
const f = range(0.1, 1.5, length = F).*(2)
const n0::Int64 = 60000
const t1 = range(0, 1*pi, length=n0)
const t2 = range(t_start, t_end, length=n0)
tspan = (t_start, t_end)

# Ecuación general del péndulo amortiguado y accionado

@inline function PhaseSpace!(du, u, p, t)
    x, y = u
    b, w, p_forcing, c = p  # Renombro p_forcing para no confundir con tiempo
    du[1] = y
    du[2] = -(b*y + w * cos(p_forcing * t) + c * sin(x)) 
end
rho0 = (k, om, gr) -> sqrt((k*om)^2 + (gr - om^2)^2)

# Caso kappa = 0, omega = 0

# Planteamiento de las órbitas con valor E constante

function Thetadot(e, x)
    argumento = 2 * (e + 100 * cos(x))
    if argumento >= 0
        return sqrt(argumento)
    else
        return NaN  # O devolver missing
    end
end

function Laplace_points(xo, om2, om, gr, k)
    rhoo = rho0(k, om, gr)
    A = (gr-om^2)/(rhoo^2)
    B = (k*om^2)/(rhoo^2)
    a = k/2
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
    y[1] = 0
    return x, y
end

function exp_points(xo, b, c, n=n0)
    t = t2
    cc = 4 * c
    bsq = b^2
    if bsq < cc
        
        l1 = -1/2 * (b)
        lj = sqrt(cc-bsq)
        int = t .* l1
        intj = t .* (lj / 2)
        x =  xo .* exp.(int) .* (cos.(intj) .+ (b)/(lj) .* sin.(intj)) 
        y = - xo .* exp.(int) .* (((2 * c) / (lj)) .* sin.(intj))
    elseif bsq == cc
        int = t .* sqrt(c)
        int2 = t .* c
        theta2 = (int .+ 1)
        x = xo .* exp.(-int) .* theta2 
        y = -xo .* (exp.(-int)) .* int2    
    else 
        lj = sqrt(bsq - cc)
        Aplus = xo * (lj - b)/(2 * lj)
        Aminus = xo * (lj + b)/(2 * lj)
        intplus = -1/2*(b + lj)
        intminus = -1/2*(b - lj)
        int1 = t .* intplus
        int2 = t .* intminus
        x = (Aplus .* exp.(int1) + Aminus .* exp.(int2)) 
        y = ((Aplus * intplus) .* exp.(int1) + (Aminus * intminus) .* exp.(int2)) 
    end
    return x , y 
end


Ω1 = [0.0, 0.0, 1.0, 100.0]


Ω2 = [1.0, 0.0, 0.0, 100.0]
Ω3 = [20.0, 0.0, 0.0, 100.0]
Ω4 = [35.0, 0.0, 0.0, 100.0]
Ω5 = [1.90, 0.01, 1.0, 1.0]
Ω6 = [0.001, 1.90, 1.0, 1.0]
Ω7 = [1.5, 0.95, 1.0, 1.0]




rho05 = rho0(Ω5[1], Ω5[3], Ω5[4])
rho06 = rho0(Ω6[1], Ω6[3], Ω6[4])
rho07 = rho0(Ω7[1], Ω7[3], Ω7[4])

println(rho05," ", rho06," ",rho07, " xo = ", x_o[290])


Q = [Ω2, Ω3, Ω4, Ω5, Ω6, Ω7]


solucion00_x = []
solucion00_y = []

N_puntos = 1000 

E = [10, 50, 100, 150, 250]

p = plot(xlabel = L"$\theta$", ylabel = L"$\frac{d \theta}{dt}$", 
         legend = :topleft, 
         grid = true, 
         size = (1300, 500),
        xtickfontsize = 17,
        ytickfontsize = 17,
        xguidefontsize = 20,
        yguidefontsize = 20,
        legendspacing = 9,
        legendfontsize = 13,
        legendmarkerspacing = 10,
        markersize = 17,
         top_margin = 5mm, right_margin = 2mm,
         left_margin = 11mm, bottom_margin = 8mm)
colores = [:red, :blue, :green, :purple, :orange]

for (idx, i) in enumerate(E)
    omega_pos = Thetadot.(i, x_o)
    valid_indices = @. 2*(i + 10*cos(x_o)) >= 0
    theta_valid = x_o[valid_indices]
    omega_pos_valid = omega_pos[valid_indices]
    
    color_actual = colores[idx]
    
    # Graficar ambas ramas con el MISMO color
    scatter!(p, theta_valid, omega_pos_valid, 
             label=string(L"E = ",round(i/100; digits = 3),L" $\frac{g}{r}$"), 
             linewidth=1, color=color_actual, markersize = 5)
    scatter!(p, theta_valid, -omega_pos_valid, 
             label=false, linewidth=1, color=color_actual, markersize = 5)
end

savefig(p, "espacio_fase_energias.png")


soluciones_guardadas = []
soluciones_estrobo = []

for i in Q[1:3]
    u0 = [x_o[290], y_o]
    probl = ODEProblem(PhaseSpace!, u0, tspan, i)
    println("Resolviendo con parámetros: ", i, ", ", u0)
    sol = solve(probl, Tsit5(), reltol=1e-8, abstol=1e-8)
    push!(soluciones_guardadas, sol)  # Guardo la solución completa, no solo sol.u
    println("listo ", i)
    
end


Rmsd_x = []
Rmsd_y = []
mediax_1 = []
mediax_2 = []
mediax_3 = []
mediay_1 = []
mediay_2 = []
mediay_3 = []
#media_1_ell = []
#media_2_ell = []
#media_3_ell = []

for h in x_o

    soluciones_guardadas0 = []
    u0 = [h, y_o]
    for i in Q
        
        probl = ODEProblem(PhaseSpace!, u0, tspan, i)
    
        sol = solve(probl, Tsit5(), saveat = t2, reltol=1e-8, abstol=1e-8)
        push!(soluciones_guardadas0, sol)  # Guardo la solución completa, no solo sol.u
        
    end
    # Unificar usando NamedTuples
    datos_exp = []
    datos_ell = []
    params_exp = [1, 20, 35]

    for param in params_exp
        x_exp, y_exp = exp_points(h, param, 100)
        #x_ell, y_ell = ellipse_points(h,param,100)
        
        # Crear un NamedTuple con la información
        exp_data = (
            param = param,
            t = t2,
            u = [[x_exp[i], y_exp[i]] for i in 1:min(length(x_exp), length(t2))],  # Asegurar misma longitud
            x = x_exp,
            y = y_exp
        )
    

    
        push!(datos_exp, exp_data)

        #push!(datos_ell, ell_data)
    end
    
    x_num = [[j[1] for j in soluciones_guardadas0[k].u] for k in eachindex([1,2,3])]
    y_num = [[j[2] for j in soluciones_guardadas0[k].u] for k in eachindex([1,2,3])]
    correcciones_x = [rmsd(x_num[i], datos_exp[i].x) for i in eachindex([1,2,3])]
    correcciones_y = [rmsd(y_num[i], datos_exp[i].y) for i in eachindex([1,2,3])]
    push!(Rmsd_x, correcciones_x)
    push!(Rmsd_y, correcciones_y)

    #x_1 = mean([j[1] for j in soluciones_guardadas0[4].u])
    #x_2 = mean([j[1] for j in soluciones_guardadas0[5].u])
    #x_3 = mean([j[1] for j in soluciones_guardadas0[6].u])
    #y_1 = mean([j[2] for j in soluciones_guardadas0[4].u])
    #y_2 = mean([j[2] for j in soluciones_guardadas0[5].u])
    #y_3 = mean([j[2] for j in soluciones_guardadas0[6].u])
    # obtener RMSE entre la solución numérica y la aproximación de ángulos cortos para el ángulo inicial theta_t dado (entre -2pi y 2pi)

    #push!(media_1, num_1)
    #push!(media_2, num_2)
    #push!(media_3, num_3)


    #push!(mediax_1, x_1)
    #push!(mediax_2, x_2)
    #push!(mediax_3, x_3)
    #push!(mediay_1, y_1)
    #push!(mediay_2, y_2)
    #push!(mediay_3, y_3)

end


errores_1_x = [Rmsd_x[j][1] for j in eachindex(Rmsd_x)]
errores_2_x = [Rmsd_x[j][2] for j in eachindex(Rmsd_x)]
errores_3_x = [Rmsd_x[j][3] for j in eachindex(Rmsd_x)]
errores_1_y = [Rmsd_y[j][1] for j in eachindex(Rmsd_y)]
errores_2_y = [Rmsd_y[j][2] for j in eachindex(Rmsd_y)]
errores_3_y = [Rmsd_y[j][3] for j in eachindex(Rmsd_y)]

errores_1_plot = plot(x_o, [errores_1_x errores_1_y],
    xlabel = L"$\theta_o$ (rad)",
    ylabel = "RMSD",
    label = [L"$\theta$" L"$\frac{d \theta}{dt}$"], 
    title = L"$\beta = 0.1\ \sqrt{\frac{g}{r}}$",
    titlefontsize = 52,
    legendmarkerspacing = 10,
    markersize = 14,
    xtickfontsize = 37,
    ytickfontsize = 37,
    linewidth = 10,    
    legendspacing = 15,              # Cambios en espaciado vertical
    legendfontsize = 29           # Tamaño de fuente 
    )

errores_2_plot = plot(x_o, [errores_2_x errores_2_y], 
    xlabel = L"$\theta_o$ (rad)",
    ylabel = "RMSD",
    label = [L"$\theta$" L"$\frac{d \theta}{dt}$"], 
    title = L"$\beta = 2\ \sqrt{\frac{g}{r}}$",
    titlefontsize = 52,
    legendmarkerspacing = 10,
    markersize = 14,
    xtickfontsize = 37,
    ytickfontsize = 37,
    linewidth = 10,    
    legendspacing = 15,              # Cambios en espaciado vertical
    legendfontsize = 29           # Tamaño de fuente 
    )

errores_3_plot = plot(x_o, [errores_3_x errores_3_y], 
    xlabel = L"$\theta_o$ (rad)",
    ylabel = "RMSD",
    label = [L"$\theta$" L"$\frac{d \theta}{dt}$"], 
    title = L"$\beta = 3.5\ \sqrt{\frac{g}{r}}$",
    titlefontsize = 52,
    legendmarkerspacing = 10,
    markersize = 14,
    xtickfontsize = 37,
    ytickfontsize = 37,
    linewidth = 10,    
    legendspacing = 15,              # Cambios en espaciado vertical
    legendfontsize = 29           # Tamaño de fuente 
    )

plot(errores_1_plot, errores_2_plot, errores_3_plot,
layout = (1,3),
ylabelfontsize = 40,
    xlabelfontsize = 45,
    size = (3467, 1600),

    top_margin = 35mm,
    right_margin = 20mm,
    left_margin = 40mm,
    bottom_margin = 30mm)

savefig("errores_plot.png")

exit()

#=


mx1 = plot(x_o[5:end], mediax_1[5:end], label = L"$\theta$", ylabel = "promedio", xlabel = L"\theta_o", title = L"$\beta = 0.1\ \sqrt{\frac{g}{r}}$",
    xguidefontsize = 20,
    xtickfontsize = 12,
    ytickfontsize = 12,
    yguidefontsize = 15,
    linewidth = 3,
    linecolor = :orange,
    titlefontsize = 52,
    legendspacing = 9,              # Cambios en espaciado vertical
    legendfontsize = 20,           # Tamaño de fuente
    legendmarkerspacing = 7       # Espacio marcador-texto
    )
mx2 = plot(x_o[5:end], mediax_2[5:end], label = L"$\theta$", ylabel = "promedio", xlabel = L"\theta_o", title = L"$\beta = 2\ \sqrt{\frac{g}{r}}$",
    xguidefontsize = 20,
    xtickfontsize = 12,
    ytickfontsize = 12,
    yguidefontsize = 15,
    linewidth = 3,
    linecolor = :green,
    titlefontsize = 52,
    legendspacing = 9,              # Cambios en espaciado vertical
    legendfontsize = 20,           # Tamaño de fuente
    legendmarkerspacing = 7       # Espacio marcador-texto
    )
mx3 = plot(x_o[5:end], mediax_3[5:end], label = L"$\theta$", ylabel = "promedio", xlabel = L"\theta_o", title = L"$\beta = 3.5\ \sqrt{\frac{g}{r}}$",
    xguidefontsize = 20,
    xtickfontsize = 12,
    ytickfontsize = 12,
    linewidth = 3,
    linecolor = :red,
    yguidefontsize = 15,
    titlefontsize = 52,
    legendspacing = 9,              # Cambios en espaciado vertical
    legendfontsize = 20,           # Tamaño de fuente
    legendmarkerspacing = 7       # Espacio marcador-texto
    )
my1 = plot(x_o[5:end], mediay_1[5:end], label = L"$\frac{d \theta}{d t}$", ylabel = "promedio", xlabel = L"\theta_o",
    xguidefontsize = 20,
    xtickfontsize = 12,
    ytickfontsize = 12,
    linewidth = 3,
    linecolor = :orange,
    yguidefontsize = 15,
    titlefontsize = 52,
    legendspacing = 9,              # Cambios en espaciado vertical
    legendfontsize = 20,           # Tamaño de fuente
    legendmarkerspacing = 7       # Espacio marcador-texto
    )
my2 = plot(x_o[5:end], mediay_2[5:end], label = L"$\frac{d \theta}{d t}$", ylabel = "promedio", xlabel = L"\theta_o",
    xguidefontsize = 20,
    xtickfontsize = 12,
    ytickfontsize = 12,
    linewidth = 3,
    linecolor = :green,
    yguidefontsize = 15,
    titlefontsize = 52,
    legendspacing = 9,              # Cambios en espaciado vertical
    legendfontsize = 20,           # Tamaño de fuente
    legendmarkerspacing = 7       # Espacio marcador-texto
    )
my3 = plot(x_o[5:end], mediay_3[5:end], label = L"$\frac{d \theta}{d t}$", ylabel = "promedio", xlabel = L"\theta_o",
    xguidefontsize = 20,
    xtickfontsize = 12,
    ytickfontsize = 12,
    linewidth = 3,
    linecolor = :red,
    yguidefontsize = 15,
    titlefontsize = 52,
    legendspacing = 9,              # Cambios en espaciado vertical
    legendfontsize = 20,           # Tamaño de fuente
    legendmarkerspacing = 7       # Espacio marcador-texto
    )

plot(mx1,mx2,mx3,
my1,my2,my3,
layout = (2,3),
size = (1800, 1500),
top_margin = 5mm,
right_margin = 2mm,
left_margin = 8mm,
bottom_margin = 5mm)
savefig("promedios_forzado.png")

=#

x_exp1, y_exp1 = exp_points(x_o[290], 1, 100)
x_exp2, y_exp2 = exp_points(x_o[290], 20, 100)
x_exp3, y_exp3 = exp_points(x_o[290], 35, 100)

PS4_3 = scatter(soluciones_guardadas[1],    
    idxs=(1,2),
    title = L"$\beta = 0.1\ \sqrt{\frac{g}{r}}$",
    label = "Sol. Ecuación (2.26)",
    xlabel = L"$\theta$",
    ylabel = L"$\frac{d \theta}{d t}$",
    xtickfontsize = 37,
    ytickfontsize = 37,
    xguidefontsize = 35,
    yguidefontsize = 33,
    color = :red,
    markersize = 14,
    legendspacing = 9,              # Cambios en espaciado vertical
    legendfontsize = 22,            # Tamaño de fuente
    legendmarkerspacing = 7       # Espacio marcador-texto
    )
plot!(x_exp1, y_exp1,    
    idxs=(1,2),
    label = "Sol. Ángulos cortos",
    xlabel = L"$\theta$",
    ylabel = L"$\frac{d \theta}{d t}$",
    xtickfontsize = 37,
    ytickfontsize = 37,
    xguidefontsize = 35,
    yguidefontsize = 33,
    titlefontsize = 52,
    color = :orange,
    linewidth = 10,
    markersize = 14,
    legendspacing = 9,              # Cambios en espaciado vertical
    legendfontsize = 22,            # Tamaño de fuente
    legendmarkerspacing = 7       # Espacio marcador-texto
    )

PS4_4 = scatter(soluciones_guardadas[2],    
    idxs=(1,2),
    title = L"$\beta = 2\ \sqrt{\frac{g}{r}}$",
    label = "Sol. Ecuación (2.26)",
    xlabel = L"$\theta$",
    ylabel = L"$\frac{d \theta}{d t}$",
    xtickfontsize = 37,
    ytickfontsize = 37,
    xguidefontsize = 35,
    yguidefontsize = 33,
    color = :red,
    markersize = 14,
    legendspacing = 9,              # Cambios en espaciado vertical
    legendfontsize = 22,            # Tamaño de fuente
    legendmarkerspacing = 10       # Espacio marcador-texto
    )
plot!(x_exp2, y_exp2,    
    idxs=(1,2),
    label = "Sol. Ángulos cortos",
    xlabel = L"$\theta$",
    ylabel = L"$\frac{d \theta}{d t}$",
    xtickfontsize = 37,
    ytickfontsize = 37,
    titlefontsize = 52,
    color = :orange,
    linewidth = 10,    
    legendspacing = 9,              # Cambios en espaciado vertical
    legendfontsize = 22,            # Tamaño de fuente
    legendmarkerspacing = 10       # Espacio marcador-texto
    )

PS4_5 = scatter(soluciones_guardadas[3],    
    idxs=(1,2),
    title = L"$\beta = 3.5\ \sqrt{\frac{g}{r}}$",
    label = "Sol. Ecuación (2.26)",
    xlabel = L"$\theta$",
    ylabel = L"$\frac{d \theta}{d t}$",
    xtickfontsize = 37,
    ytickfontsize = 37,
    titlefontsize = 52,
    color = :red,
    markersize = 14,
    legendspacing = 9,              # Cambios en espaciado vertical
    legendfontsize = 22,            # Tamaño de fuente
    legendmarkerspacing = 10       # Espacio marcador-texto
    )
plot!(x_exp3, y_exp3,    
    idxs=(1,2),
    label = "Sol. Ángulos cortos",
    xlabel = L"$\theta$",
    ylabel = L"$\frac{d \theta}{d t}$",
    xtickfontsize = 37,
    ytickfontsize = 37,
    titlefontsize = 52,
    color = :orange,
    linewidth = 10,
    legendspacing = 9,              # Cambios en espaciado vertical
    legendfontsize = 22,            # Tamaño de fuente
    legendmarkerspacing = 10      # Espacio marcador-texto
    )


x_Laplace, y_Laplace = Laplace_points(x_o[290], Ω5[2], Ω5[3], Ω5[4], Ω5[1])


#=
PS2_3 = scatter(soluciones_guardadas[4],
    idxs=(1,2),  
    title = string(L"$\beta = 190 \omega^2 \sqrt{\frac{r}{g}}$"),
    label = "Sol. Ecuación (2.26)",
    xlabel = L"$\theta$",
    ylabel = L"$\frac{d\theta}{d\tau}$",
    xtickfontsize = 37,
    ytickfontsize = 37,
    xguidefontsize = 35,
    yguidefontsize = 33,
    titlefontsize = 52,
    legendspacing = 9,              # Cambios en espaciado vertical
    legendfontsize = 22,            # Tamaño de fuente
    legendmarkerspacing = 10       # Espacio marcador-texto
   )
PS2_4 = scatter(soluciones_guardadas[5],
    idxs=(1,2),      
    title = string(L"$\beta = \frac{1}{190} \omega^2 \sqrt{\frac{r}{g}}$"),
    xlabel = L"$\theta$",
    label = "Sol. Ecuación (2.26)",   
    ylabel = L"$\frac{d\theta}{d\tau}$",
    xtickfontsize = 37,
    ytickfontsize = 37,
    xguidefontsize = 35,
    yguidefontsize = 33,
    titlefontsize = 52,
    legendspacing = 9,              # Cambios en espaciado vertical
    legendfontsize = 22,            # Tamaño de fuente
    legendmarkerspacing = 10       # Espacio marcador-texto
    )

PS2_5 = scatter(soluciones_guardadas[6],
    idxs=(1,2),  
    title = L"\beta = \frac{150}{95} \omega^2\sqrt{\frac{r}{g}}",
    label = "Sol. Ecuación (2.26)",
    xlabel = L"$\theta$",    
    ylabel = L"$\frac{d\theta}{d\tau}$",
    xtickfontsize = 37,
    ytickfontsize = 37,
    xguidefontsize = 35,
    yguidefontsize = 33,
    titlefontsize = 52,
    legendspacing = 9,              # Cambios en espaciado vertical
    legendfontsize = 22,            # Tamaño de fuente
    legendmarkerspacing = 10       # Espacio marcador-texto
    )

=#
PS2_3_LE = plot(x_Laplace, y_Laplace,   linecolor=:orange, label="Sol. Ecuación (2.28)",
    title = string(L"$\beta = 190 \omega^2 \sqrt{\frac{r}{g}}$"),
    xlabel = L"$\theta$",
    ylabel = L"$\frac{d\theta}{d\tau}$",
    xtickfontsize = 37,
    linewidth = 10,
    ytickfontsize = 37,
    markersize = 4,
    titlefontsize = 52,
    legendspacing = 9,              # Cambios en espaciado vertical
    legendfontsize = 22,            # Tamaño de fuente
    legendmarkerspacing = 10       # Espacio marcador-texto

    )
x_Laplace, y_Laplace = Laplace_points(x_o[290], Ω6[2], Ω6[3], Ω6[4], Ω6[1])



PS2_4_LE = plot(x_Laplace, y_Laplace,   linecolor=:orange, label="Sol. Ecuación (2.28)",
    title = string(L"$\beta = \frac{1}{1900} \omega^2 \sqrt{\frac{r}{g}}$"),
    xlabel = L"$\theta$",
    ylabel = L"$\frac{d\theta}{d\tau}$",
    xtickfontsize = 37,
    linewidth = 10,
    ytickfontsize = 37,
    markersize = 4,
    titlefontsize = 52,
    legendspacing = 9,              # Cambios en espaciado vertical
    legendfontsize = 22,            # Tamaño de fuente
    legendmarkerspacing = 10       # Espacio marcador-texto
    )
x_Laplace, y_Laplace = Laplace_points(x_o[290], Ω7[2], Ω7[3], Ω7[4], Ω7[1])


PS2_5_LE = plot(x_Laplace, y_Laplace,   linecolor=:orange, label="Sol. Ecuación (2.28)",
    title = L"\beta = \frac{150}{95} \omega^2\sqrt{\frac{r}{g}}",
    xlabel = L"$\theta$",
    ylabel = L"$\frac{d\theta}{d\tau}$",
    xtickfontsize = 37,
    linewidth = 10,
    markersize = 4,
    ytickfontsize = 37,
    titlefontsize = 52,
    legendspacing = 9,              # Cambios en espaciado vertical
    legendfontsize = 22,            # Tamaño de fuente
    legendmarkerspacing = 10       # Espacio marcador-texto
    )

plot(PS4_3,PS4_4,PS4_5,
    layout = (1, 3),
    size = (3467, 1600),
    ylabelfontsize = 45,
    xlabelfontsize = 50,
    top_margin = 35mm,
    right_margin = 20mm,
    left_margin = 40mm,
    bottom_margin = 30mm)
savefig("espacios_fase_pendulos_4.png")

plot(PS2_3_LE, PS2_4_LE, PS2_5_LE,
    layout = (1, 3),
    size = (3467, 1600),
    ylabelfontsize = 45,
    xlabelfontsize = 50,
    top_margin = 35mm,
    right_margin = 20mm,
    left_margin = 40mm,
    bottom_margin = 30mm)
savefig("espacios_fase_pendulos_2-comparacion-$(x_o[290])-sin-nolineal.png")

println("todo listo")