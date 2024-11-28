using DifferentialEquations
using Plots

tspan = (0.0, 100000.0)

ra = 2
w = 0.004
wb = 4
zo = 35
G = 1
Ma = 39300000
Mb = 389
Mc = 389
rb = ra*Ma/Mb
to = 3
mu_ab = (Ma + Mb)/(Ma*Mb)
mu_bc = (Mb + Mc)/(Mb*Mc)
mu_ca = (Ma + Mc)/(Ma*Mc)

u0 = [5.0; sqrt(7.0^2-5.0^2); 35.0; 5.0; 20.0; 0.0]

function Po(t,r,w)
    [r*cos(w*t), r*sin(w*t), zo]
end

"uc = [qx, qy, qz, px, py, pz]"

function Pc!(du, u, p, t)
    mt = t + pi
    A = Po(t+to,ra,w)
    B = Po(mt+to,rb,w)
    du[1] = u[4]
    du[2] = u[5]
    du[3] = u[6]
    rac = sqrt((u[1]-A[1])^2 + (u[2]-A[2])^2 + (u[3]-A[3])^2)^3
    rbc = sqrt((u[1]-B[1])^2 + (u[2]-B[2])^2 + (u[3]-B[3])^2)^3
    du[4] = -G*((Ma*Mc)*(u[1]-A[1])/(rac^3) + (Mc*Mb)*(u[1]-B[1])/(rbc^3))
    du[5] = -G*((Ma*Mc)*(u[2]-A[2])/(rac^3) + (Mc*Mb)*(u[2]-B[2])/(rbc^3))
    du[6] = 0
end

function Pa!(du, u, p, t)
    mt = t + pi
    A = Po(t+to,ra,w)
    B = Po(mt+to,rb,w)
    du[1] = u[4]
    du[2] = u[5]
    du[3] = u[6]
    rac = sqrt((u[1]-A[1])^2 + (u[2]-A[2])^2 + (u[3]-A[3])^2)^3
    rbc = sqrt((u[1]-B[1])^2 + (u[2]-B[2])^2 + (u[3]-B[3])^2)^3
    du[4] = -G*((Ma*Mc)*(u[1]-A[1])/(rac^3) + (Mc*Mb)*(u[1]-B[1])/(rbc^3))
    du[5] = -G*((Ma*Mc)*(u[2]-A[2])/(rac^3) + (Mc*Mb)*(u[2]-B[2])/(rbc^3))
    du[6] = 0
end

function Pb!(du, u, p, t)
    mt = t + pi
    A = Po(t+to,ra,w)
    B = Po(mt+to,rb,w)
    du[1] = u[4]
    du[2] = u[5]
    du[3] = u[6]
    rac = sqrt((u[1]-A[1])^2 + (u[2]-A[2])^2 + (u[3]-A[3])^2)^3
    rbc = sqrt((u[1]-B[1])^2 + (u[2]-B[2])^2 + (u[3]-B[3])^2)^3
    du[4] = -G*((Ma*Mc)*(u[1]-A[1])/(rac^3) + (Mc*Mb)*(u[1]-B[1])/(rbc^3))
    du[5] = -G*((Ma*Mc)*(u[2]-A[2])/(rac^3) + (Mc*Mb)*(u[2]-B[2])/(rbc^3))
    du[6] = 0
end

function lorenz!(du, u, p, t)
    du[1] = 13.0 * (u[2] - u[1])
    du[2] = u[1] * (20.0 - u[3]) - u[2]
    du[3] = u[1] * u[2] - (11 / 3) * u[3]
end

prob = ODEProblem(Pc!, u0, tspan)
sol = solve(prob)
espfase1 = [sol[1,:],sol[2,:],sol[3,:]]
espfase2 = [sol[4,:],sol[5,:],sol[6,:]]
inicial = Float64[Po(3,2,2)[1] Po(5,2,2)[1]; Po(3,2,2)[2] Po(5,2,2)[2]; Po(3,2,2)[3] Po(5,2,2)[3]]
plot(sol, idxs = (1,2,3))