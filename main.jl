PATHCSIM="P:/MEA4/Modelisation_3D/mini_projet/mini_projet_a_jour";
include("P:/MEA4/Modelisation_3D/mini_projet/mini_projet_a_jour/lib-robotique.jl"); 
CreateRobotKukaLwr()
include("P:/MEA4/Modelisation_3D/mini_projet/mini_projet_a_jour/lib-CSim.jl")
include("P:/MEA4/Modelisation_3D/mini_projet/mini_projet_a_jour/Fonction_mvmt.jl")

global clientID = startsimulation(simx_opmode_oneshot)

if clientID==0 
    println("Connection established")
else 
    println("Connection error")
end

using LinearAlgebra, Plots
T7=zeros(4,4)
init_pos()

global rob = CreateRobotKukaLwr()
global θmin = [-2.96705973, -2.0943951, -2.96705973, -2.0943951, -2.96705973, -2.0943951, -2.96705973]
global θmax = [2.96705973, 2.0943951, 2.96705973, 2.0943951, 2.96705973, 2.0943951,2.96705973]
global θinit = [0.143019, -0.109465, -0.011994, -1.1788, -0.154233, 0.93555, 0.264868]
global pA = [-0.3668, -0.0379, 0.8634]
global pB = [0.5, 0.5, 0.1]


global α = 0.1

setjointposition(clientID, θinit, 7, 0, objectname_kuka)
sleep(2)



function mvmt2(θinit, #initial θ
    PA, #Start point
    PB, #End point
    Ad, #desired orientation
    dt, #Time step
    θmin,
    θmax,
    α,
    rob) 

    θ = copy(θinit) #copy of the initial θ
    n = 200 #number of iterations

    θ_traj = zeros(length(θ), n)
    traj = zeros(3, n)

    k_end = n

    θmoy = (θmin .+ θmax) ./ 2

    for k = 1:n

        Pd = PA + (PB - PA) * k/(n-1)

        mgd = MGD(θ,rob)
        Pe = mgd[1:3, 4]

        ep = PB - Pe

        Ae = mgd[1:3, 1:3] 

        A = Ad*transpose(Ae) #end-effector orientation matrix


        ϕa = A[3, 2] - A[2, 3]
        θa = A[1, 3] - A[3, 1]
        ψa = A[2, 1] - A[1, 2]

        eo = 0.5 .* [ϕa, θa, ψa]

        e = [ep; eo]

        grad_phi = [(θ[i] - θmoy[i]) / (θmax[i] - θmin[i])^2 for i in 1:length(θ)]

        J = Jacobian(θ, rob, Pe)[1:6, :] #Jacobian

        P = Matrix(I, length(θ), length(θ)) - pinv(J) * J 

        θ_point = pinv(J) * e + α * P * grad_phi

        θ += θ_point * dt

        θ_traj[:, k] = θ
        traj[:, k] = Pe

        setjointposition(clientID,θ,7,0,objectname_kuka)
        sleep(dt)

        if (norm(ep) < 0.0001) && (norm(eo) < 0.01)
            k_end = k
            break
        end
    end

    println(θmoy)

    mgd_final = MGD(θ, rob)       # θ contains the final angles
    Pe_final = mgd_final[1:3, 4]  # final position
    Ae_final = mgd_final[1:3, 1:3] # final orientation (3x3 matrix)

    Orientation_f = R2RTL(Ae_final)

    println("Final position (m): ", Pe_final)
    println("Final orientation (rad): ", Orientation_f)
    return θ_traj[:, 1:k_end], traj[:, 1:k_end]
end





Ad = RTL2R(pi/12, pi/6, 0.0)

α = -13

θ_traj, traj = mvmt2(
    θinit,
    pA,
    pB,
    Ad,
    0.05,  
    θmin,
    θmax,
    α, 
    rob
)

stopsimulation(clientID, simx_opmode_oneshot)


# Time axis (iterations)
t = 1:size(θ_traj, 2)

# List of plots
plots = Any[]

#= --- Plot of displacement along z ---
push!(
    plots,
    plot(
        t,
        z_traj,
        xlabel = "Time (iterations)",
        ylabel = "z (m)",
        title  = "End-effector displacement along z",
        legend = false
    )
)

# --- Joint plots ---
for i = 1:size(θ_traj, 1)
    push!(
        plots,
        plot(
            t,
            θ_traj[i, :],
            xlabel = "Time (iterations)",
            ylabel = "Joint angle (rad)",
            title  = "Joint q$i",
            legend = false
        )
    )
end

# --- Grid layout ---
plot(
    plots...,
    layout = (4, 2),
    size = (900, 900)
)=#

using Plots

# ===============================
# Data produced by your function
# ===============================
# θ_traj : (7 × N)
# traj   : (6 × N)

N = size(θ_traj, 2)
t = 1:N

# Extract end-effector trajectory
x_traj = traj[1, :]
y_traj = traj[2, :]
z_traj = traj[3, :]

# ===============================
# List of plots
# ===============================
plots = Any[]

# --- 3D end-effector trajectory ---
push!(
    plots,
    plot(
        x_traj,
        y_traj,
        z_traj,
        xlabel = "x (m)",
        ylabel = "y (m)",
        zlabel = "z (m)",
        title  = "3D end-effector trajectory",
        linewidth = 2,
        legend = false
    )
)

# --- Evolution of the first 5 joints ---
for i in 1:7
    push!(
        plots,
        plot(
            t,
            θ_traj[i, :],
            xlabel = "Time (iterations)",
            ylabel = "Angle (rad)",
            title  = "Joint q$i",
            legend = false
        )
    )
end

# ===============================
# Grid layout
# ===============================
plot(
    plots...,
    layout = (4, 2),
    size = (1000, 900)
)
