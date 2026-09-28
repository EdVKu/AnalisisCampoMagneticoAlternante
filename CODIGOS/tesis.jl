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
const Xf::Int64 = 2000
const x_o = rand(Uniform(-1,1), Dom) .* (π)
const y_o::Float64 = 0
const w::Float64 = 1
const a = range(0.01, 0.2, length = Xf)
const q = range(0.1, 2, length = F).*(2*pi)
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

@inline function Mathieu!(du::Vector{Float64}, u::Vector{Float64}, Ω::Vector{Float64}, t::Float64)
    x, y = u
    b, w, p = Ω
    du[1] = y*p/2
    du[2] = -(p)/2*(b*y +  (0.5 +  sin(p*t)) * (x % (2 * π)) * w)
end

@inline function Mathieu0!(du::Vector{Float64}, u::Vector{Float64}, Ω::Vector{Float64}, t::Float64)
    x, y = u
    b, w, p = Ω
    du[1] = y*p/2
    du[2] = -(p)/2*(b*y +  (0.5 +  sin(p*t)) * (x) * w)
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

@inline function PhaseSpaceLE!(du::Vector{Float64}, u::Vector{Float64}, Ω::Vector{Float64}, t::Float64)
    x, y = u
    a, q = Ω
    du[1] = y
    du[2] = -(a*y + q * sin(t) * x)
end

@inline function PhaseSpaceLEmod2pi!(du::Vector{Float64}, u::Vector{Float64}, Ω::Vector{Float64}, t::Float64)
    x, y = u
    b, w, p = Ω
    du[1] = y
    du[2] = -(b*y + w * sin(p*t) * (x % (2 * π)))
end

function vprom(b_,xo::Float64,f_,yo::Float64, func, T)
    yr = zeros(length(b_))
    incond = [xo,yo]
    for i in eachindex(b_)
        Ω = [b_[i],1.0,f_]
        probl = ODEProblem(func, incond, T, Ω)
        sol = solve(probl, Tsit5(), reltol=1e-8, abstol=1e-8)
        Ymean = trapz(sol.t,[t[2] for t in sol.u])/(t_end-t_start)
        yr[i] = Ymean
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
dospif = [0.63, 0.66, 0.70, 0.80]

vtot, vtot2, vtot3, vtot4 = zeros(5,length(a)),zeros(5,length(a)),zeros(5,length(a)),zeros(5,length(a))
prueba, prueba2, prueba3, prueba4 = zeros(5, length(T_)),zeros(5, length(T_)),zeros(5, length(T_)),zeros(5, length(T_))
xos = [i*20 for i in 1:5]
lambda_ = [-1,-0.5,-0.3,0.3,0.5,1]
labels = [string(L"$\theta_o =$ ", round(x_o[xos[i]]; digits = 2)) for i in 1:5]

#=
# [b[i],w,f[1,5,15,25]]
for j in 1:5
    vtot[j,:] =abs.(vprom(a,x_o[xos[j]],dospif[1],y_o, Mathieu!, tspan))
    vtot2[j,:] = abs.(vprom(a,x_o[xos[j]],dospif[2],y_o, Mathieu!, tspan))
    vtot4[j,:] = abs.(vprom(a,x_o[xos[j]],dospif[4],y_o, Mathieu!, tspan))
    vtot3[j,:] = abs.(vprom(a,x_o[xos[j]],dospif[3],y_o, Mathieu!, tspan))
    println("listo ", j)
end


f1 = scatter(a, [vtot[1,:] vtot[2,:] vtot[3,:] vtot[4,:] vtot[5,:]], 
    label = false,
    xlabel = L"$\beta$",
    ylabel = L"$\vert\left<v\right>\vert$",
    title = string(L"$2 \pi f = $ ",dospif[1]))

f2 = scatter(a, [vtot2[1,:] vtot2[2,:] vtot2[3,:] vtot2[4,:] vtot2[5,:]], 
    label = false,
    xlabel = L"$\beta$",
    ylabel = L"$\vert\left<v\right>\vert$",
    title = string(L"$2 \pi f = $ ",dospif[2]))

f3 = scatter(a, [vtot3[1,:] vtot3[2,:] vtot3[3,:] vtot3[4,:] vtot3[5,:]], 
    label = false,
    xlabel = L"$\beta$",
    ylabel = L"$\vert\left<v\right>\vert$",
    title = string(L"$2 \pi f = $ ",dospif[3]))

f4 = scatter(a, [vtot4[1,:] vtot4[2,:] vtot4[3,:] vtot4[4,:] vtot4[5,:]], 
    label = [labels[1] labels[2] labels[3] labels[4] labels[5]],
    xlabel = L"$\beta$",
    ylabel = L"$\vert\left<v\right>\vert$", 
    title = string(L"$2 \pi f = $ ",dospif[4]))

plot(f1, f2, f3, f4, 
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
    markersize = 10,
    top_margin = 30mm,
    right_margin = 15mm,
    left_margin = 35mm,
    bottom_margin = 35mm)  

savefig("solsobreBeta_original_qa_0.63_qb_0.66_qc_0.70_qd_0.80.png")
=#

for i in 1:5
    for (k, j) in enumerate(T_)          
        prueba[i,k]  = abs.(vpromTest(0.2, x_o[xos[i]], dospif[1], y_o, PhaseSpaceLE!, j))
        prueba2[i,k] = abs.(vpromTest(0.2, x_o[xos[i]], dospif[2], y_o, PhaseSpaceLE!, j))
        prueba3[i,k] = abs.(vpromTest(0.2, x_o[xos[i]], dospif[3], y_o, PhaseSpaceLE!, j))
        prueba4[i,k] = abs.(vpromTest(0.2, x_o[xos[i]], dospif[4], y_o, PhaseSpaceLE!, j))
    end
    println("listo ", i)

end

p1 = plot(T_, [prueba[1,:] prueba[2,:] prueba[3,:] prueba[4,:] prueba[5,:]], 
    label = false,
    xlabel = L"$T$",
    ylabel = L"$\vert\left<v\right>\vert$, escala $\log_{10}$",
    title = string(L"$2 \pi f = $ ",dospif[1]),
    yaxis = :log10)

p2 = plot(T_, [prueba2[1,:] prueba2[2,:] prueba2[3,:] prueba2[4,:] prueba2[5,:]], 
    label = false,
    xlabel = L"$T$",
    ylabel = L"$\vert\left<v\right>\vert$, escala $\log_{10}$",
    title = string(L"$2 \pi f = $ ",dospif[2]),
    yaxis = :log10)

p3 = plot(T_, [prueba3[1,:] prueba3[2,:] prueba3[3,:] prueba3[4,:] prueba3[5,:]], 
    label = false,
    xlabel = L"$T$",
    ylabel = L"$\vert\left<v\right>\vert$, escala $\log_{10}$",
    title = string(L"$2 \pi f = $ ",dospif[3]),
    yaxis = :log10)

p4 = plot(T_, [prueba4[1,:] prueba4[2,:] prueba4[3,:] prueba4[4,:] prueba4[5,:]], 
    label = [labels[1] labels[2] labels[3] labels[4] labels[5]],
    xlabel = L"$T$",
    ylabel = L"$\vert\left<v\right>\vert$, escala $\log_{10}$",
    title = string(L"$2 \pi f = $ ",dospif[4]),
    yaxis = :log10)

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

println("todo listo")

savefig("Pruebas/Pruebas_solsobreBeta_LE_sin2pi_qa_0.63_qb_0.66_qc_0.70_qd_0.80_log_0.2.png")


#=
incond1 = [xo[end-20],y_o]
probl = ODEProblem(Mathieu!, incond1, tspan, Ω1)
sol = solve(probl, Tsit5(), reltol=1e-8, abstol=1e-8)
xp = [i[1] for i in sol.u]
yp = [i[2] for i in sol.u] 
tp = sol.t
xoround = round(incond1[1]; digits = 3)
nmax = min(1000, length(xp))
x = xp[1:nmax]
y = yp[1:nmax]

dt = tp[10]-tp[9]
anim = @animate for i ∈ 1:nmax
    temp = round(tp[i]; digits = 3)
    plot(xp[1:i], yp[1:i], 
        label=false,
        title="β = "+"$(Ω1[1]), x₀ = $xoround, t = $temp",
        xlabel="x", ylabel="y",
        xlims = (minimum(xp), maximum(xp)),
        ylims = (minimum(yp), maximum(yp)),
        linewidth=2)
end
gif(anim, "espacio_fase/sols_b_$(Ω1[1])_xo_$xoround.gif", fps=50)

plot(xp, yp, label = "x, v",title = "solucion para beta = "+"$(Ω1[1]), x_o = "+"$(incond1[1])")

savefig("espacio_fase/sols_b_$(Ω1[1])_xo_$xoround.png")
=#
#condition(u, t, integrator) = any(x -> abs(x)>1e10, u)
#affect!(integrator) = terminate!(integrator)
#cb = DiscreteCallback(condition, affect!)   

#cond_plot = [w^2 - Ω1[1]*i for i in y_]
#exp_cota = [Ω1[2]^2/Ω1[1]*(1-exp(-Ω1[1]*i)) for i in t_plot]
#ymcota = exp_cota-y_.+ 1e-2
#plot(x_, y_, xlabel="x", ylabel="v", label = "trayectoria", title="espacio fase con beta positivo ($(Ω1[1]))")
#plot!(t_plot, cond_plot,  label = "ω_o^2-βv")
#velocidad angular con promedios nulos y no nulos

#=
plot(f, ω_t[1, :]
, label = "b = "+"$(b[5])"
, marker =:circle
, size = (900,600))
plot!(f, ω_t[2, :]
, label = "b = "+"$(b[2])"
, marker =:circle)
plot!(f, ω_t[3, :]
, label = "b = "+"$(b[3])"
, marker =:circle)
plot!(f, ω_t[4, :]
, label = "b = "+"$(b[4])"
, marker =:circle)
plot!(f, ω_t[5, :]
, label = "b = "+"$(b[5])"
, marker =:circle)


xlabel!("2πf")
ylabel!("<v>/ω")
savefig("V_Avg$(f[1])_$(f[end]).png")
=#

# relaciones entre β y f, umbral de f para obtener <v> no nulo, respecto a β
# proponer un parametro de tipo β α̇ ^{γ}, revisar cómo se comporta con cambios de γ

#=

incond1 = [x_o[10], y_o]
incond2 = [x_o[15], y_o]
incond3 = [x_o[20], y_o]
om0 = (b, w, f[end])
prob = ODEProblem(Mathieu!, incond1, tspan, om0)
sol = solve(prob, Tsit5())
prob2 = ODEProblem(Mathieu!, incond2, tspan, om0)
sol2 = solve(prob2, Tsit5())
prob3 = ODEProblem(Mathieu!, incond3, tspan, om0)
sol3 = solve(prob3, Tsit5())

x = [Q[1] for Q in sol.u]
v = [Q[2] for Q in sol.u]
x2 = [Q[1] for Q in sol2.u]
v2 = [Q[2] for Q in sol2.u]
x3 = [Q[1] for Q in sol3.u]
v3 = [Q[2] for Q in sol3.u] 

    print("Hola mundo0")

# Precalcular límites para todos los subplots
x_lims = (min(minimum(x), minimum(x2), minimum(x3)), 
          max(maximum(x), maximum(x2), maximum(x3)))
v_lims = (min(minimum(v), minimum(v2), minimum(v3)), 
          max(maximum(v), maximum(v2), maximum(v3)))

# Crear animación con 3 subplots
anim = @animate for i in 1:length(x)-1  
    plot(layout=(3,1), size=(800, 900))
    
    # Subplot 1
    plot!(subplot=1, x[1:i], v[1:i], 
          title="x₀ = "+"$(round(incond1[1]; digits=3))",
          xlims=x_lims, ylims=v_lims,
          label=false, linewidth=1.5)
    
    # Subplot 2
    plot!(subplot=2, x2[1:i], v2[1:i],
          title="x₀ = "+"$(round(incond2[1]; digits=3))",
          xlims=x_lims, ylims=v_lims,
          label=false, linewidth=1.5)
    
    # Subplot 3
    plot!(subplot=3, x3[1:i], v3[1:i],
          title="x₀ = "+"$(round(incond3[1]; digits=3))",
          xlims=x_lims, ylims=v_lims,
          label=false, linewidth=1.5)
end

# Guardar animación
gif(anim, "espacio_fase_$(f[end]).gif", fps=15)


=#


#=
solution = [Matrix{Float64}(undef, X, F) for _ in 1:2]
θ_t = solution[1]
ω_t = solution[2]


for i in eachindex(x_o)
    incond = [x_o[i], y_o]
    for j in eachindex(f)
        Ω0 = (b, w, f[j])
        probl = ODEProblem(Mathieu!, incond, tspan, Ω0)
        sol = solve(probl, Tsit5())
        θ_t[i,j] = mean([Q[1] for Q in sol.u])
        ω_t[i,j] = mean([Q[2] for Q in sol.u])
    end
end

poin = Float64[mean(θ_t[i,j] for i in 1:X) for j in 1:F]
poin2 = Float64[mean(ω_t[i,j] for i in 1:X) for j in 1:F]
println(poin2)

plot(f, poin2
, label = "<v>(t)"
, size = (900,600))
xlabel!("f")
savefig("poin$(f[1])_$(f[end]).png")

=#

#=
probl =ODEProblem(Mathieu!, incond, tspan, Ω0)
plot!(f, poin2
, label = "<v>(t)")
sol = solve(probl, Tsit5())
Xt = [Q[1] for Q in sol.u][t_start_period:end]
Xt_2 = [Q[1] for Q in sol.u]
Yt = [Q[2] for Q in sol.u]
Tt = [Q for Q in sol.t][t_start_period:end]
Tt2 = [Q for Q in sol.t]

# intentar fftshift
# separatriz entre orbitas cerradas y no cerradas
# melinkov, releer Gitterman
# barrido más fino
# kick rotator model
plot(Tt, Xt, 
     xlabel="Tiempo (Tt)", 
     ylabel="Posición (Xt)", 
     title="Comparación de soluciones",
     label="Ω = "+"$(Ω0[3])",
     linewidth=1.5)
savefig("soluciones_$(Ω0[3]).png")
Xt_centrado = Xt.- mean(Xt)
powspec = abs.(fft(Xt_centrado))
plot(powspec
, label = "Ω = "+"$(Ω0[3])")
xlabel!("Frecuencia")
ylabel!("Amplitud")
title!("Espectro de frecuencias")

savefig("espectro_$(Ω0[3]).png")




plot!(abs.(fft(Xt))
, label = "Ω = 0.01 (IM)")
xlabel!("Ω")
ylabel!("Amplitud")
title!("Espectro de frecuencias")
savefig("espectro0_01.png")

=#
#=

plot!(sol, label=["x(t) Ω = 0.01" "v(t) Ω = 0.01"], xlabel="Tiempo", ylabel="Solución", title="Oscilador no lineal")
vline!([t_start_period], label="Inicio periodicidad", ls=:dash)
savefig("soluciones1.png")


plot!(sol, label=["x(t) Ω = 0.01" "v(t) Ω = 0.01"], xlabel="Tiempo", ylabel="Solución", title="Oscilador no lineal")
plot!(sol2, label=["x(t) Ω = 0.04" "v(t) Ω = 0.04"], xlabel="Tiempo", ylabel="Solución", title="Oscilador no lineal")
savefig("soluciones12.png")
plot!(real.(fft(Xt))
, label = "Ω = 0.01")

solution = Matrix{Float64}(undef, 3, TT)
function rk4_step(u::Vector{Float64}, p::Float64)
    k1 = h .* PhaseSpace(u, p)
    k2 = h .* PhaseSpace(u .+ k1./2, p)
    k3 = h .* PhaseSpace(u .+ k2./2, p)
    k4 = h .* PhaseSpace(u .+ k3, p)
    return u .+ (k1 .+ 2 .* k2 .+ 2 .* k3 .+ k4)./6
end

function integrate_rk4(n_steps::Int64, u0::Vector{Float64}, p::Float64)
    solution[:,1] = u0
    numInt = u -> rk4_step(u,p)
    
    for i in 1:n_steps
        u = solution[:,i]
        u2 = numInt(u)
        solution[:,i+1] = u2
    end
    
    return solution
end

solpar = integrate_rk4(n_steps, [x_o[10], y_o, t_start], 100)

plot(solpar[3,:], solpar[1,:])
savefig("sol100.png")

# ver trayectorias en EF para frecuencias bajas, revisar periodicidad, etc 
# ver que valores de Omega hay trayectorias periodicas,
# obtener su periodo, si es posible conocer el periodo como función de f

vels_ = [Matrix{Float64}(undef, X, F) for _ in 1:10]
vels = vels_[1]
vels2 = vels_[2]
vels3 = vels_[3]
vels4 = vels_[4]
vels5 = vels_[5]
vels6 = vels_[6]
vels7 = vels_[7]
vels8 = vels_[8]
vels9 = vels_[9]
vels10 = vels_[10]

for i in eachindex(x_o)
    initial_conditions = [x_o[i], y_o, t_start]
    solpar = f -> integrate_rk4(n_steps, initial_conditions, f)

    for j in eachindex(f)

        vels[i, j] = solpar(f[j])[2, trunc(Int64, TT / 10)]
        vels2[i, j] = solpar(f[j])[2, trunc(Int64, 2*TT / 10)]
        vels3[i, j] = solpar(f[j])[2, trunc(Int64, 3*TT / 10)]
        vels4[i, j] = solpar(f[j])[2, trunc(Int64, 4*TT / 10)]
        vels5[i, j] = solpar(f[j])[2, trunc(Int64, 5*TT / 10)]
        vels6[i, j] = solpar(f[j])[2, trunc(Int64, 6*TT / 10)]
        vels7[i, j] = solpar(f[j])[2, trunc(Int64, 7*TT / 10)]
        vels8[i, j] = solpar(f[j])[2, trunc(Int64, 8*TT / 10)]
        vels9[i, j] = solpar(f[j])[2, trunc(Int64, 9*TT / 10)]
        vels10[i, j] = solpar(f[j])[2, trunc(Int64, TT)]

    end

end

poin = Float64[mean(vels[i,j] for i in 1:X) for j in 1:F]
poin2 = Float64[mean(vels2[i,j] for i in 1:X) for j in 1:F]
poin3 = Float64[mean(vels3[i,j] for i in 1:X) for j in 1:F]
poin4 = Float64[mean(vels4[i,j] for i in 1:X) for j in 1:F]
poin5 = Float64[mean(vels5[i,j] for i in 1:X) for j in 1:F]
poin6 = Float64[mean(vels6[i,j] for i in 1:X) for j in 1:F]
poin7 = Float64[mean(vels7[i,j] for i in 1:X) for j in 1:F]
poin8 = Float64[mean(vels8[i,j] for i in 1:X) for j in 1:F]
poin9 = Float64[mean(vels9[i,j] for i in 1:X) for j in 1:F]
poin10 = Float64[mean(vels10[i,j] for i in 1:X) for j in 1:F]

plot!(f[1:15], poin[1:15]
, label = "<v>(t(1))"
, size = (900,600))
plot!(f[1:15], poin2[1:15]
, label = "<v>(t(2))")
plot!(f[1:15], poin3[1:15]
, label = "<v>(t(3))")
plot!(f[1:15], poin4[1:15]
, label = "<v>(t(4))")
plot!(f[1:15], poin5[1:15]
, label = "<v>(t(5))")
plot!(f[1:15], poin6[1:15]
, label = "<v>(t(6))")
plot!(f[1:15], poin7[1:15]
, label = "<v>(t(7))")
plot!(f[1:15], poin8[1:15]
, label = "<v>(t(8))")
plot!(f[1:15], poin9[1:15]
, label = "<v>(t(9))")
plot!(f[1:15], poin10[1:15]
, label = "<v>(t(10))")
xlabel!("2πf/w")
ylabel!("<v>")
savefig("respromv3.png")

=#
# Encontrar los valores para T(α), T(̇α)
# Utilizar estos valores de T para obtener valores promedio de α, particionando el tiempo total en trozos de periodo T
# Obtener las soluciones y presentarlas en un diagrama de bifurcacion respecto a f
