import Pkg; Pkg.add("PyCall")
import Pkg; Pkg.add("DifferentialEquations")
ENV["PYTHON"]=""
import Pkg; Pkg.add("Plots")
import Pkg; Pkg.add("SciPy")

using DifferentialEquations
using Plots

#Note: must either include or run find_periodicity_and_amplitude.jl to run this file
include("find_periodicity_and_amplitude.jl")

function get_problem(p, u0, t)
    #Define sigmoidal function
    function S(z, z0)
        return atan(pi*z/(2*z0))*2/pi
    end

    #Function of our differential equation
    function f!(du, u, p, t)
        #Create k value including external forcing
        k = p[2]*(1 + p[4] * cos(2 * pi * t / 40000))
        du[1] = p[1]*(1 + p[5]*S(u[1]-p[3]/p[2], 0.1)) - k * u[1] * exp(u[2])
        du[2] = k * u[1] - p[3]
    end
    prob = ODEProblem(f!, u0, t, p);
    return prob
end

function run_example1()
tspan = (0.0, 5.0*10.0^6);
#p = [I, k, M, alpha, gamma]
p = [4*10^(-6), 0.05, 0.1, 0.012, 0.0];
#u0 = [A0, P0]
u0 = [p[3]/p[2], log(p[1]/p[3])];
prob = get_problem(p, u0, tspan)
#Solve ODE with high tolerance and accurate solver for stiff differential equations
sol = solve(prob, KenCarp58(), maxiters=10^(10), reltol=10^(-16), abstol=10^(-16));
(p, a, t) = get_amp_period_and_time(sol);

len = length(sol.u)
Alk = Vector{Float64}(undef, len)
time = Vector{Float64}(undef, len)
for ii in 1:len
    row = sol.u[ii]
    Alk[ii] = row[1]
    time[ii] = sol.t[ii]
end

plot(time/1000000, Alk, legend=false)
xlabel!("Time (Myr)")
ylabel!("Alkalinity (mM eq)")
savefig("Fig1A.png")

plot(t./1000000, p./1000, legend=false)
xlabel!("Time (Myr)")
ylabel!("Periodicity (kyr)")
savefig("Fig1B.png")
end

run_example1()
