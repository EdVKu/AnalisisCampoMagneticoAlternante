using Random
using Distributions
using Plots, Measures
gr()
using LaTeXStrings
# using FFTW
using Statistics
using DifferentialEquations

Random.seed!(5678)

const t_start::Int64 = 0
const t_end::Int64 = 4000
const t_range = t_end - t_start
const Dom::Int64 = 110
const F::Int64 = 1000
const Xf::Int64 = 3000
const x_o = rand(Uniform(-1,1), Dom) .* (π)
const y_o::Float64 = 0
const w::Float64 = 1
const b = range(0.01, 0.9, length = Xf).*w
const f = range(0.1, 1.5, length = F).*2*π
tspan = (t_start, t_end)

# xo = sort(x_o)

# revisar β ∈ [0.01,0.1999], f ∈ (0.1,2.2] 

@inline function PhaseSpace!(du::Vector{Float64}, u::Vector{Float64}, Ω::Vector{Float64}, t::Float64)
    x, y = u
    b, w, p = Ω
    du[1] = y
    du[2] = -(b*y + w^2 * sin(p*t) * sin(x))
end

vtot, vtot2, vtot3, vtot4 = zeros(5, length(b)), zeros(5, length(b)), zeros(5, length(b)), zeros(5, length(b))
xos = [i*20 for i in 1:5]
# [b[i],w,f[1,5,15,25]]
function vprom(b_,xo::Float64,w_::Float64,f_::Float64,yo::Float64)
    yr = zeros(1,length(b_))
    incond = [xo,yo]
    for i in eachindex(b)
        Ω = [b_[i],w_,f_]
        probl = ODEProblem(PhaseSpace!, incond, tspan, Ω)
        sol = solve(probl, Tsit5(), reltol=1e-8, abstol=1e-8)
        yr[1,i] =  mean([t[2] for t in sol.u])
    end
    return yr
end
for j in eachindex(1:5)
    vtot[j,:] = vprom(b,x_o[xos[j]],w,f[1],y_o)
    vtot2[j,:] = vprom(b,x_o[xos[j]],w,f[10],y_o)
    vtot3[j,:] = vprom(b,x_o[xos[j]],w,f[15],y_o)
    vtot4[j,:] = vprom(b,x_o[xos[j]],w,f[25],y_o)
    println("listo ", j)
end
labels = [string(L"$x_o =$ ", round(x_o[xos[i]]; digits = 2)) for i in 1:5]

f1 = scatter(b, [vtot[1,:] vtot[2,:] vtot[3,:] vtot[4,:] vtot[5,:]], 
    label = false,
    xlabel = L"$\beta$",
    ylabel = L"$\left<v\right>$",
    annotation = (0.95, 0.95, text("(a)", :right, 10)))

f2 = scatter(b, [vtot2[1,:] vtot2[2,:] vtot2[3,:] vtot2[4,:] vtot2[5,:]], 
    label = false,
    xlabel = L"$\beta$",
    ylabel = L"$\left<v\right>$",
    annotation = (0.95, 0.95, text("(b)", :right, 10)))

f3 = scatter(b, [vtot3[1,:] vtot3[2,:] vtot3[3,:] vtot3[4,:] vtot3[5,:]], 
    label = false,
    xlabel = L"$\beta$",
    ylabel = L"$\left<v\right>$",
    annotation = (0.95, 0.95, text("(c)", :right, 10)))

f4 = scatter(b, [vtot4[1,:] vtot4[2,:] vtot4[3,:] vtot4[4,:] vtot4[5,:]], 
    label = [labels[1] labels[2] labels[3] labels[4] labels[5]],
    xlabel = L"$\beta$",
    ylabel = L"$\left<v\right>$",
    annotation = (0.95, 0.95, text("(d)", :right, 10)))

plot(f1, f2, f3, f4, 
    layout = (2,2),
    size = (900, 500),
    top_margin = 15mm,
    right_margin = 15mm,
    left_margin = 5mm,
    bottom_margin = 5mm)  

savefig("resultados_finales/solsobreBeta_f_a=$(round(f[1];digits = 2)),f_b=$(round(f[10];digits = 2)),f_c=$(round(f[15];digits = 2)),f_d=$(round(f[25];digits = 2)).png")
println("todo listo")