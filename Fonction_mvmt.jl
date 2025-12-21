function mvmt_z(θinit, #0 intiial
    PA, #Initiale position
    PB, #Final position
    dt, #Step time
    rob) 

    θ = copy(θinit) #copy intial θ
    n = 150 #max iteraton

    θ_traj = zeros(length(θ), n)
    z_traj = zeros(n)

    k_end = n 

    for k = 1:n

        mgd = MGD(θ,rob)
        Pe = mgd[1:3, 4]

        ep = PB - Pe

        J = Jacobian(θ, rob, Pe)[1:3, :] #Jacobian

        θ_point = pinv(J) * ep

        θ += θ_point * dt

        θ_traj[:, k] = θ
        z_traj[k] = Pe[3]

        setjointposition(clientID,θ,7,0,objectname_kuka)
        sleep(dt)

        if (norm(ep) < 0.0001)
            k_end = k
            break
        end
    end

    mgd_final = MGD(θ, rob)
    Pe_final = mgd_final[1:3, 4]  # position finale

    println("Final position (m): ", round.(Pe_final, digits=4))
    println(z_traj)
    return θ_traj[:, 1:k_end], z_traj[1:k_end]
end

function mvmt_z2(θinit, #0 intiiale
    PA, #Point de départ
    PB, #Point d'arrivé
    dt, #Pas de temps
    θmin,
    θmax,
    α,
    rob)  

    θ = copy(θinit) #copy intial θ
    n = 150 #max iteraton

    θ_traj = zeros(length(θ), n)
    z_traj = zeros(n)

    k_end = n 

    θmoy = (θmin .+ θmax) ./ 2

    for k = 1:n

        mgd = MGD(θ,rob)
        Pe = mgd[1:3, 4]

        ep = PB - Pe

        grad_phi = [(θ[i] - θmoy[i]) / (θmax[i] - θmin[i])^2 for i in 1:length(θ)]

        J = Jacobian(θ, rob, Pe)[1:3, :] #Jacobian

        P = Matrix(I, length(θ), length(θ)) - pinv(J) * J 

        θ_point = pinv(J) * ep + α * P * grad_phi

        θ += θ_point * dt

        θ_traj[:, k] = θ
        z_traj[k] = Pe[3]

        setjointposition(clientID,θ,7,0,objectname_kuka)
        sleep(dt)

        if (norm(ep) < 0.0001)
            k_end = k
            break
        end
    end

        mgd_final = MGD(θ, rob)
        Pe_final = mgd_final[1:3, 4]  # position finale

        println("Final position (m): ", round.(Pe_final, digits=4))
        println(z_traj)
        return θ_traj[:, 1:k_end], z_traj[1:k_end]
end

function mvmt(θinit, #0 intiiale
    PA, #Point de départ
    PB, #Point d'arrivé
    Ad, #orientation désirée
    dt, #Pas de temps
    rob) 

    θ = copy(θinit) #copie du 0 intiale
    n = 1000 #nombre d'itérations

    θ_traj = zeros(length(θ), n)
    traj = zeros(3, n)

    k_end = n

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

        J = Jacobian(θ, rob, Pe)[1:6, :] #Jacobian

        θ_point = pinv(J) * e #+ α * P * grad_phi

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

    mgd_final = MGD(θ, rob)       # θ contient les angles finaux
    Pe_final = mgd_final[1:3, 4]  # position finale
    Ae_final = mgd_final[1:3, 1:3] # orientation finale (matrice 3x3)

    Orientation_f = R2RTL(Ae_final)

    println("Postion finale (m): ", round.(Pe_final, digits=4))
    println("Orientation finale (rad): ", round.(Orientation_f, digits=4))
    return θ_traj[:, 1:k_end], traj[:, 1:k_end]
end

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
