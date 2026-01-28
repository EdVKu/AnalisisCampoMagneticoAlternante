using Plots
using LaTeXStrings
gr()
labels = ["sin(x)", "cos(x)"]

x = range(0, 10, length=100)
y1 = sin.(x)
y2 = cos.(x)
y3 = @. sin(x)^2 - 1/2
plot(x, [y1 y2], label=[labels[1] labels[2]], lw=[2 1])
plot!(x, y3, label="sin(x)^2 - 1/2", lw=3, ls=:dot)
plot!(legend=:outerbottom, legendcolumns=3)
xlims!(0, 2pi)
title!(string(L"$\pi$: ", round(3.14159; digits = 2)))
xlabel!("x")
ylabel!("y") 

println()