using Random
using Distributions
using Plots, Measures
gr()
using LaTeXStrings
# using FFTW
using Statistics, StatsBase
using DifferentialEquations

Random.seed!(5678)

const t_start::Int64 = 0
#const t_end::Int64 = 5000
#const t_range = t_end - t_start
const Dom::Int64 = 5000
const F::Int64 = 3000
const x_o = rand(Uniform(-1,1), Dom) .* (π)
const y_o::Float64 = 0
const w::Float64 = 1
#const b = range(0.01, 0.9, length = F).*w
const f = range(0.01, 1.5, length = F)
const x_oLE = rand(Uniform(-1,1), Dom) .* (sqrt(6)-1)
b = [0.2, 0.25, 0.3, 0.4].+0.6
t_end = 1000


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

@inline function PhaseSpaceLE!(du::Vector{Float64}, u::Vector{Float64}, Ω::Vector{Float64}, t::Float64)
    x, y = u
    b, w, p = Ω
    du[1] = y
    du[2] = -(b*y + w^2 * sin(p*t) * x)
end

@inline function PhaseSpaceLEmod2pi!(du::Vector{Float64}, u::Vector{Float64}, Ω::Vector{Float64}, t::Float64)
    x, y = u
    b, w, p = Ω
    du[1] = y
    du[2] = -(b*y + w^2 * sin(p*t) * (x % (2 * π)))
end



diff_LEx = Vector{Vector{Float64}}()
diff_LEy = Vector{Vector{Float64}}()


for i in b
    
    difx = zeros(length(f))
    dify = zeros(length(f))
    
    incond = [0.05, 0]
    for j in eachindex(f)
        EcuacionLEInestable = (du, u, Ω, t) -> PhaseSpaceLE2!(du, u, Ω, t, 2)
        Ω = [i, w, f[j]]
        time_def = range(t_start, t_end, length=12*t_end)
        tspan = (t_start, t_end)
        probl = ODEProblem(PhaseSpace!, incond, tspan, Ω)
        probLE = ODEProblem(PhaseSpaceLEmod2pi!, incond, tspan, Ω)
        sol_ = solve(probl, Tsit5(), reltol=1e-8, abstol=1e-8, saveat=time_def)
        soLE_ = solve(probLE, Tsit5(), reltol=1e-8, abstol=1e-8, saveat=time_def)
        difx[j] = rmsd([w[1] for w in sol_.u], [w[1] for w in soLE_.u])
        dify[j] = rmsd([w[2] for w in sol_.u], [w[2] for w in soLE_.u])
    end
    push!(diff_LEx, difx)
    push!(diff_LEy, dify)
end

E1 = scatter(f,
    [diff_LEx[1] diff_LEy[1]],
    label = [L"$RMSD(x)$" L"$RMSD(y)$"],
    xlabel = L"$f$",
    #title = "(a)",
    #titleloc = :left,
    #titlefontsize = 10,
    margin = 7mm)                      


E2 = scatter(f,
    [diff_LEx[2] diff_LEy[2]],
    label = false,
    xlabel = L"$f$",
    #title = "(b)",
    #titleloc = :left,
    #titlefontsize = 10,
    margin = 7mm)

E3 = scatter(f,
    [diff_LEx[3] diff_LEy[3]],
    label = false,
    xlabel = L"$f$",
    #title = "(c)",
    titleloc = :left,
    #titlefontsize = 10,
    margin = 7mm)

E4 = scatter(f,
    [diff_LEx[4] diff_LEy[4]],
    label = false,
    xlabel = L"$f$",
    #title = "(d)",
    titleloc = :left,
    #titlefontsize = 10,
    margin = 7mm)

plot(E1, E2, E3, E4,
    layout = (2,2),
    size = (800, 800))   
#vline!([-sqrt(6)+0.25, sqrt(6)-0.25], label = false)

savefig("resultados_finales/DifLLE_original_f_$(f[1])-$(f[end])_tfinal_$(t_end)_$(b)_.png")