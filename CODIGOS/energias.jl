module Energias  # Define un módulo llamado Energias

    export Energies!, dEnergies!
    


    @inline function dEnergies!(u::Vector{Vector{Float64}}, t::Vector{Float64}, p::Float64, w::Float64, m::Float64)
        x = [i[1] for i in u]
        y = [i[2] for i in u]
        E = zeros(length(t))
        for i in eachindex(t)
            PE = -w^2*cos(x[i])*sin(p*t[i])
            KE = 1/2*m*y[i]^2
            E[i] = KE + PE
        end
        return t, E
    end

    @inline function Energies!(u::Vector{Vector{Float64}}, t::Vector{Float64},p::Float64, w::Float64, m::Float64)
        x = [i[1] for i in u]
        y = [i[2] for i in u]
        E = zeros(length(t))
        for i in eachindex(t)
            PE = -w^2*cos(x[i])*sin(p*t[i])
            KE = 1/2*m*y[i]^2
            E[i] = KE + PE
        end
        return t, E
    end

end