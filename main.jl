PATHCSIM="P:/MEA4/Modelisation_3D/mini_projet/mini_projet_a_jour";
include("P:/MEA4/Modelisation_3D/mini_projet/mini_projet_a_jour/lib-robotique.jl"); 
CreateRobotKukaLwr()
include("P:/MEA4/Modelisation_3D/mini_projet/mini_projet_a_jour/lib-CSim.jl")
include("P:/MEA4/Modelisation_3D/mini_projet/mini_projet_a_jour/Fonction_mvmt.jl")

global clientID = startsimulation(simx_opmode_oneshot)

if clientID==0 
    println("Connexion établie")
else 
    println("Erreur de connexion")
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



function mvmt2(θinit, #0 intiiale
    PA, #Point de départ
    PB, #Point d'arrivé
    Ad, #orientation désirée
    dt, #Pas de temps
    θmin,
    θmax,
    α,
    rob) 

    θ = copy(θinit) #copie du 0 intiale
    n = 200 #nombre d'itérations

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

        A = Ad*transpose(Ae) #matrice d'orientation de l'efectueur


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

    mgd_final = MGD(θ, rob)       # θ contient les angles finaux
    Pe_final = mgd_final[1:3, 4]  # position finale
    Ae_final = mgd_final[1:3, 1:3] # orientation finale (matrice 3x3)

    Orientation_f = R2RTL(Ae_final)

    println("Postion finale (m): ", Pe_final)
    println("Orientation finale (rad): ", Orientation_f)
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


# Axe temps (itérations)
t = 1:size(θ_traj, 2)

# Liste des graphiques
plots = Any[]

#= --- Graphe du déplacement selon z ---
push!(
    plots,
    plot(
        t,
        z_traj,
        xlabel = "Temps (itérations)",
        ylabel = "z (m)",
        title  = "Déplacement de l’effecteur selon z",
        legend = false
    )
)

# --- Graphes des articulations ---
for i = 1:size(θ_traj, 1)
    push!(
        plots,
        plot(
            t,
            θ_traj[i, :],
            xlabel = "Temps (itérations)",
            ylabel = "Angle articulaire (rad)",
            title  = "Articulation q$i",
            legend = false
        )
    )
end

# --- Affichage en grille ---
plot(
    plots...,
    layout = (4, 2),
    size = (900, 900)
)=#

using Plots

# ===============================
# Données issues de ta fonction
# ===============================
# θ_traj : (7 × N)
# traj   : (6 × N)

N = size(θ_traj, 2)
t = 1:N

# Extraction trajectoire effecteur
x_traj = traj[1, :]
y_traj = traj[2, :]
z_traj = traj[3, :]

# ===============================
# Liste des graphiques
# ===============================
plots = Any[]

# --- Trajectoire 3D de l’effecteur ---
push!(
    plots,
    plot(
        x_traj,
        y_traj,
        z_traj,
        xlabel = "x (m)",
        ylabel = "y (m)",
        zlabel = "z (m)",
        title  = "Trajectoire 3D de l’effecteur",
        linewidth = 2,
        legend = false
    )
)

# --- Évolution des 5 premières articulations ---
for i in 1:7
    push!(
        plots,
        plot(
            t,
            θ_traj[i, :],
            xlabel = "Temps (itérations)",
            ylabel = "Angle (rad)",
            title  = "Articulation q$i",
            legend = false
        )
    )
end

# ===============================
# Affichage en grille
# ===============================
plot(
    plots...,
    layout = (4, 2),
    size = (1000, 900)
)
