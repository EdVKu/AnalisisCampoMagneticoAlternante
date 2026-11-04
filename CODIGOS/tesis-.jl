
ENV["QT_QPA_PLATFORM"] = "xcb" # usado para resolver problemas de compatibilidad gráfica en Wayland, 
                               # puede retirarse si se usa W11 (gracias totales al usuario
                               # mkitti del blog de Julialang)
using Random
using Trapz
using Distributions
using Plots, Measures
gr()
using LaTeXStrings

using Statistics
using DifferentialEquations

Random.seed!(5678)

const Trange::Int64 = 90
const t_start::Int64 = 0
const t_end::Int64 = 1000
const t_range = t_end - t_start
const Dom::Int64 = 110
const F::Int64 = 1000
const Xf::Int64 = 2000
const x_o = rand(Uniform(-1,1), Dom) .* (pi)
const y_o::Float64 = 0
const w::Float64 = 1
const beta_ = range(0.01, 0.9, length = Xf)
const q = range(0.1, 2, length = F).*(2*pi)
const T_ = range(5, t_end, length = Trange)
tspan = (t_start, t_end)

# xo = sort(x_o)

# revisar β ∈ [0.01,0.1999], f ∈ (0.1,2.2] 

@inline function PhaseSpace!(du::Vector{Float64},
     u::Vector{Float64}, omega::Vector{Float64}, t::Float64)
    x, y = u
    a, b, p = omega
    du[1] = y
    du[2] = -(a*y + b * sin(p*t) * sin(x))
end

@inline function Mathieu!(du::Vector{Float64},
     u::Vector{Float64}, omega::Vector{Float64}, t::Float64)
    x, y = u
    b, w, p = omega
    du[1] = y*p/2
    du[2] = -(p)/2*(b*y +  (0.5 +  sin(p*t)) * (x % (2 * pi)) * w)
end

@inline function Mathieu0!(du::Vector{Float64},
     u::Vector{Float64}, omega::Vector{Float64}, t::Float64)
    x, y = u
    b, w, p = omega
    du[1] = y*p/2
    du[2] = -(p)/2*(b*y +  (0.5 +  sin(p*t)) * (x) * w)
end

@inline function PhaseSpaceLE2!(du::Vector{Float64},
     u::Vector{Float64}, omega::Vector{Float64}, t::Float64, m::Int64)
    x, y = u
    b, w, p = omega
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

@inline function PhaseSpaceLE!(du::Vector{Float64},
     u::Vector{Float64}, omega::Vector{Float64}, t::Float64)
    x, y = u
    a, q = omega
    du[1] = y
    du[2] = -(a*y + q * sin(t) * x)
end

@inline function PhaseSpaceLEmod2pi!(du::Vector{Float64},
     u::Vector{Float64}, omega::Vector{Float64}, t::Float64)
    x, y = u
    b, w, p = omega
    du[1] = y
    du[2] = -(b*y + w * sin(p*t) * (x % (2 * pi)))
end

function vprom(b_,xo::Float64,f_,yo::Float64, func)
    yr = zeros(length(b_))
    incond = [xo,yo]
    for i in eachindex(b_)
        omega = [b_[i],1.0,f_]
        probl = ODEProblem(func, incond, tspan, omega)
        sol = solve(probl, Tsit5(), reltol=1e-8, abstol=1e-8)
        Ymean = trapz(sol.t,[t[2] for t in sol.u])/(t_end-t_start)
        yr[i] = Ymean
    end
    return yr
end

function vpromTest(b_,xo::Float64,f_,yo::Float64, func, t_end)
    T = (t_start, t_end)
    incond = [xo,yo]
    omega = [b_,1.0,f_]
    probl = ODEProblem(func, incond, T, omega)
    sol = solve(probl, Tsit5(), reltol=1e-8, abstol=1e-8)
    Ymean = trapz(sol.t,[t[2] for t in sol.u])/(t_end-t_start)
    return Ymean
end
dospif = [0.63, 0.66, 0.70, 0.80]

vtot, vtot2, vtot3, vtot4 = zeros(5,length(beta_)),zeros(5,length(beta_)),zeros(5,length(beta_)),zeros(5,length(beta_))
prueba, prueba2, prueba3, prueba4 = zeros(5, length(T_)),zeros(5, length(T_)),zeros(5, length(T_)),zeros(5, length(T_))
xos = [i*20 for i in 1:5]
lambda_ = [-1,-0.5,-0.3,0.3,0.5,1]
labels = [string(L"$\theta_o =$ ", round(x_o[xos[i]]; digits = 2)) for i in 1:5]


# [b[i],w,f[1,5,15,25]]
for j in 1:5
    vtot[j,:] =abs.(vprom(beta_,x_o[xos[j]],dospif[1],y_o, PhaseSpace!))
    vtot2[j,:] = abs.(vprom(beta_,x_o[xos[j]],dospif[2],y_o, PhaseSpace!))
    vtot4[j,:] = abs.(vprom(beta_,x_o[xos[j]],dospif[4],y_o, PhaseSpace!))
    vtot3[j,:] = abs.(vprom(beta_,x_o[xos[j]],dospif[3],y_o, PhaseSpace!))
    println("listo ", j)
end


f1 = scatter(beta_, [vtot[1,:] vtot[2,:] vtot[3,:] vtot[4,:] vtot[5,:]], 
    label = false,
    xlabel = L"$\beta$",
    ylabel = L"$\vert\left<v\right>\vert$",
    title = string(L"$2 \pi f = $ ",dospif[1]))

f2 = scatter(beta_, [vtot2[1,:] vtot2[2,:] vtot2[3,:] vtot2[4,:] vtot2[5,:]], 
    label = false,
    xlabel = L"$\beta$",
    ylabel = L"$\vert\left<v\right>\vert$",
    title = string(L"$2 \pi f = $ ",dospif[2]))

f3 = scatter(beta_, [vtot3[1,:] vtot3[2,:] vtot3[3,:] vtot3[4,:] vtot3[5,:]], 
    label = false,
    xlabel = L"$\beta$",
    ylabel = L"$\vert\left<v\right>\vert$",
    title = string(L"$2 \pi f = $ ",dospif[3]))

f4 = scatter(beta_, [vtot4[1,:] vtot4[2,:] vtot4[3,:] vtot4[4,:] vtot4[5,:]], 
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
    size = (3467, 1500),
    markersize = 10,
    top_margin = 30mm,
    right_margin = 15mm,
    left_margin = 35mm,
    bottom_margin = 35mm)  

savefig("solsobreBeta_original_qa_0.63_qb_0.66_qc_0.70_qd_0.80-poster.png")

println("todo listo")

exit()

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
    size = (3467, 1400),
    linewidth = 5,
    top_margin = 30mm,
    right_margin = 15mm,
    left_margin = 35mm,
    bottom_margin = 35mm)  
savefig("Pruebas/Pruebas_solsobreBeta_LE_sin2pi_qa_0.63_qb_0.66_qc_0.70_qd_0.80_log_0.2.png")

println("todo listo")
