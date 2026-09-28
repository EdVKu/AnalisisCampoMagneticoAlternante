using CSV, DataFrames
using Random
using Distributions
# using FFTW
using Statistics
using DifferentialEquations, ChaosTools
Random.seed!(5678)



const t_start::Int64 = 0
const t_end::Int64 = 1000
const t_range = t_end - t_start
const Dom::Int64 = 250   
const F::Int64 = 85
const F2::Int64 = 350
const x_o = LinRange(-pi, pi, Dom)
const y_o::Float64 = 0
const w = range(0.005, 0.9, length = F)
const a = range(0.00005, 0.2, length = F) 
const a2 = range(0.20, 0.90, length = F)
const b = range(0.0005, 1.0, length = F)
const b1 = range(0.00005, 0.32, length = F2).*1.90
const b2 = range(0.32, 3.0, length = F2).*1.90
tspan = (t_start, t_end)

@inline function Mathieu!(du, u, Ω, t)
    x, y, tau = u
    a, b, p = Ω
    du[1] = y*p/2
    du[2] = -(p)/2*(a*y +  (0.5 +  sin(tau)) * (x) * b)
    du[3] = p
end
@inline function PhaseSpaceLEmod2pi!(du, u, Ω, t)
    x, y, tau = u   
    a, b, p = Ω
    du[1] = y
    du[2] = -(a*y + b * sin(tau) * (mod(x, 2.0*pi)))
    du[3] = p
end
@inline function PhaseSpaceLE!(du, u, Ω, t)
    x, y, tau = u   
    a, b, p = Ω
    du[1] = y
    du[2] = -(a*y + b * sin(tau) * (x))
    du[3] = p
end
@inline function PhaseSpace!(du, u, Ω, t)
    x, y, tau = u
    a, b, p = Ω
    du[1] = y
    du[2] = -(a*y + b * sin(tau) * sin(x))
    du[3] = p
end
@inline function Pendulum!(du, u, p, t)
    x, y = u
    a, b, p_forcing = p  # Renombro p_forcing para no confundir con tiempo
    du[1] = y
    du[2] = -(a*y + b * cos(p_forcing * t) + sin(x)) 
end

Sup_x = zeros(Float64, F, F)
Sup_x_pen = zeros(Float64, F2)
Sup_x_pen2 = zeros(Float64, F2)
Sup_x2 = zeros(Float64, F, F)

for j in eachindex(a1)
    for i in eachindex(b)
        Lyap1 = Vector{Float64}()
        Ω = [a1[j], 1.0, b[i]]
        for xo in x_o
            incond = [xo, 0]
            ds = CoupledODEs(Pendulum!, incond, Ω)
            lambd1 = lyapunovspectrum(ds, 1000; Ttr = 500.0, Δt = 0.001) 
            push!(Lyap1, lambd1[1])
        end
        Sup_x[j, i] = maximum(Lyap1)
    end

end
C1 = DataFrame(
    Sup_x, :auto
)

CSV.write("datos_graficas/Lyapunov_pendulo.csv", C1; header = false)
println("listo pendulo")
exit()

for j in eachindex(a)
    for i in eachindex(b)
        Lyap1 = Vector{Float64}()
        Lyap2 = Vector{Float64}()
        Ω = [a[j], 1.0, b[i]]
        Ω2 = [a2[j], 1.0, b[i]]
        for xo in x_o
            incond = [xo, 0, t_start]
            ds = CoupledODEs(PhaseSpace!, incond, Ω)
            ds2 = CoupledODEs(PhaseSpace!, incond, Ω2)
            lambd1 = lyapunovspectrum(ds, 1000; Ttr = 500.0, Δt = 0.001) 
            lambd2 = lyapunovspectrum(ds2, 1000; Ttr = 500.0, Δt = 0.001) 
            push!(Lyap1, lambd1[1])
            push!(Lyap2, lambd2[1])
        end
        Sup_x[i, j] = maximum(Lyap1)
        Sup_x2[i, j] = maximum(Lyap2)
    end

end
C1 = DataFrame(
    Sup_x, :auto
)
C2 = DataFrame(
    Sup_x2, :auto
)
CSV.write("datos_graficas/Lyapunov_ec1.csv", C1; header = false)
CSV.write("datos_graficas/Lyapunov_ec1_2.csv", C2; header = false)
println("listo EC1")

for j in eachindex(a)
    for i in eachindex(b)
        Lyap1 = Vector{Float64}()
        Lyap2 = Vector{Float64}()
        Ω = [a[j], 1.0, b[i]]
        Ω2 = [a2[j], 1.0, b[i]]
        for xo in x_o
            incond = [xo, 0, t_start]
            ds = CoupledODEs(Mathieu!, incond, Ω)
            ds2 = CoupledODEs(Mathieu!, incond, Ω2)
            lambd1 = lyapunovspectrum(ds, 1000; Ttr = 500.0, Δt = 0.001) 
            lambd2 = lyapunovspectrum(ds2, 1000; Ttr = 500.0, Δt = 0.001) 
            push!(Lyap1, lambd1[1])
            push!(Lyap2, lambd2[1])
        end
        Sup_x[i, j] = maximum(Lyap1)
        Sup_x2[i, j] = maximum(Lyap2)
    end
    
end
C1 = DataFrame(
    Sup_x, :auto
)
C2 = DataFrame(
    Sup_x2, :auto
)
CSV.write("datos_graficas/Lyapunov_Mathieu.csv", C1; header = false)
CSV.write("datos_graficas/Lyapunov_Mathieu_2.csv", C2; header = false)

println("listo Mahtieu")

for j in eachindex(a)
    for i in eachindex(b)
        Lyap1 = Vector{Float64}()
        Lyap2 = Vector{Float64}()
        Ω = [a[j], 1.0, b[i]]
        Ω2 = [a2[j], 1.0, b[i]]
        for xo in x_o
            incond = [xo, 0, t_start]
            ds = CoupledODEs(PhaseSpaceLE!, incond, Ω)
            ds2 = CoupledODEs(PhaseSpaceLE!, incond, Ω2)
            lambd1 = lyapunovspectrum(ds, 1000; Ttr = 500.0, Δt = 0.001) 
            lambd2 = lyapunovspectrum(ds2, 1000; Ttr = 500.0, Δt = 0.001) 
            push!(Lyap1, lambd1[1])
            push!(Lyap2, lambd2[1])
        end
        Sup_x[i, j] = maximum(Lyap1)
        Sup_x2[i, j] = maximum(Lyap2)
    end
    
end
C1 = DataFrame(
    Sup_x, :auto
)
C2 = DataFrame(
    Sup_x2, :auto
)
CSV.write("datos_graficas/Lyapunov_LE.csv", C1; header = false)
CSV.write("datos_graficas/Lyapunov_LE_2.csv", C2; header = false)
println("listo LE")