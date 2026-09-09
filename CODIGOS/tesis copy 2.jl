# figura de duplicación de periodos
# revisar lo que ocurre con las trayectorias en el espacio fase a baja frecuencias 
# sacar periodos temporales
# investigar diagramas de bifurcacion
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
const t_end::Int64 = 1000
const t_range = t_end - t_start
const Dom::Int64 = 110
const F::Int64 = 1000
const Xf::Int64 = 5000
const x_o = rand(Uniform(-1,1), Dom) .* (π)
const y_o::Float64 = 0
const w::Float64 = 1
const b = range(0.01, 0.9, length = Xf).*w
const f = range(0.01, 1.5, length = F)
tspan = (t_start, t_end)

# xo = sort(x_o)

# revisar β ∈ [0.01,0.1999], f ∈ (0.1,2.2] 

@inline function PhaseSpace!(du::Vector{Float64}, u::Vector{Float64}, Ω::Vector{Float64}, t::Float64)
    x, y = u
    b, w, p = Ω
    du[1] = y
    du[2] = -(b*y + w^2 * sin(p*t) * sin(x))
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

beta_ = [0.05, 0.1, 0.5, 0.7, 0.8]


for j in eachindex(1:5)
    vtot[j,:] = abs.(vprom(beta_[j],x_o[xos[1]],w,f,y_o, PhaseSpaceLEmod2pi!))
    println("listo ", j)
end
#labels = [string(L"$x_o =$ ", round(x_o[xos[i]]; digits = 2)) for i in 1:5]

b1 = scatter(f, vtot[1,:], 
    label = false,
    title = L"$\beta = 0.05$",
    xlabel = L"$2 \pi f$",
    titlefontsize = 24,
    xlabelfontsize = 25,
    ylabelfontsize = 25,
    xtickfontsize = 20,
    ytickfontsize = 20,
    xguidefontsize = 25,
    yguidefontsize = 25,
    legendspacing = 9,
    legendfontsize = 25,
    legendmarkerspacing = 10,
    ylabel = L"$\vert\left<v\right>\vert$")

b2 = scatter(f, vtot[2,:], 
    label = false,
    title = L"$\beta = 0.1$",
    xlabel = L"$2 \pi f$",
    titlefontsize = 24,
    xlabelfontsize = 25,
    ylabelfontsize = 25,
    xtickfontsize = 20,
    ytickfontsize = 20,
    xguidefontsize = 25,
    yguidefontsize = 25,
    legendspacing = 9,
    legendfontsize = 25,
    legendmarkerspacing = 10,
    ylabel = L"$\vert\left<v\right>\vert$")

#label = [L"$\beta = 0.05$" L"$\beta = $0.1" L"$\beta = $0.5" L"$\beta = $0.7" L"$\beta = $0.8"],

b3 = scatter(f, vtot[3,:], 
    label = false,
    title = L"$\beta = 0.5$",
    xlabel = L"$2 \pi f$",
    titlefontsize = 24,
    xlabelfontsize = 25,
    ylabelfontsize = 25,
    xtickfontsize = 20,
    ytickfontsize = 20,
    xguidefontsize = 25,
    yguidefontsize = 25,
    legendspacing = 9,
    legendfontsize = 25,
    legendmarkerspacing = 10,
    ylabel = L"$\vert\left<v\right>\vert$")

b4 = scatter(f, vtot[4,:], 
    label = false,
    title = L"$\beta = 0.7$",
    xlabel = L"$2 \pi f$",
    titlefontsize = 24,
    xlabelfontsize = 25,
    ylabelfontsize = 25,
    xtickfontsize = 20,
    ytickfontsize = 20,
    xguidefontsize = 25,
    yguidefontsize = 25,
    legendspacing = 9,
    legendfontsize = 25,
    legendmarkerspacing = 10,
    ylabel = L"$\vert\left<v\right>\vert$")

b5 = scatter(f, vtot[5,:], 
    label = false,
    title = L"$\beta = 0.8$",
    xlabel = L"$2 \pi f$",
    titlefontsize = 24,
    xlabelfontsize = 25,
    ylabelfontsize = 25,
    xtickfontsize = 20,
    ytickfontsize = 20,
    xguidefontsize = 25,
    yguidefontsize = 25,
    legendspacing = 9,
    legendfontsize = 25,
    legendmarkerspacing = 10,
    ylabel = L"$\vert\left<v\right>\vert$")

plot(b1, b2, b3, b4, b5, 
    layout = (3, 2),
    size = (1560, 1200),
    top_margin = 20mm,
    right_margin = 15mm,
    left_margin = 25mm,
    bottom_margin = 5mm)  

savefig("solsobref_b_$(beta_)_LE-2pi.png")
println("todo listo")

#=
incond1 = [xo[end-20],y_o]
probl = ODEProblem(PhaseSpace!, incond1, tspan, Ω1)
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
prob = ODEProblem(PhaseSpace!, incond1, tspan, om0)
sol = solve(prob, Tsit5())
prob2 = ODEProblem(PhaseSpace!, incond2, tspan, om0)
sol2 = solve(prob2, Tsit5())
prob3 = ODEProblem(PhaseSpace!, incond3, tspan, om0)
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
        probl = ODEProblem(PhaseSpace!, incond, tspan, Ω0)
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
probl =ODEProblem(PhaseSpace!, incond, tspan, Ω0)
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
