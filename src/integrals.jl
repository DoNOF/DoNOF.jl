function compute_integrals(bset, p)

    # Overlap, Kinetics, Potential
    S = overlap(bset)
    S = (S .+ S') ./ 2
    T = kinetic(bset)
    T = (T .+ T') ./ 2
    V = nuclear(bset)
    V = (V .+ V') ./ 2
    H = T + V
    I = nothing
    println("Basis Set                                            = ", bset.name)
    if (!p.RI)
        # Integrales de Repulsión Electrónica, ERIs (mu nu | sigma lambda)
        I = ERI_2e4c(bset)
    else
        aux = nothing
        if p.spherical
            try
                aux = BasisSet(bset.name * "-jkfit", bset.atoms)
            catch
                aux = BasisSet("def2-universal-jkfit", bset.atoms)
            end
        else
            try
                aux = BasisSet(
                    bset.name * "-jkfit",
                    bset.atoms,
                    spherical = false,
                    lib = :acsint,
                )
            catch
                aux = BasisSet(
                    "def2-universal-jkfit",
                    bset.atoms,
                    spherical = false,
                    lib = :acsint,
                )
            end
        end
        println("Auxiliary Basis Set                                  = ", aux.name)
        println(
            "Gaussian Type                                        = ",
            p.spherical ? "Spherical" : "Cartesian",
        )

        G = ERI_2e2c(aux)
        G = (G .+ G') ./ 2
        I = ERI_2e3c(bset, aux)
        ext = Base.get_extension(@__MODULE__, :DoNOFGPUExt)
        if !isnothing(ext)
            I = ext.Iaux_gpu(G, I)
        else
            I = Iaux(G, I)
        end
        p.nbfaux = size(I)[3]
    end

    ext = Base.get_extension(@__MODULE__, :DoNOFGPUExt)
    if !isnothing(ext)
        I = ext.eris_to_gpu(I)
    end

    return S, T, V, H, I

end

function _dipole_pair!(out, B1::CartesianShell, B2::CartesianShell)
    # Momento <r> con la misma recurrencia y normalización que generate_S_pair!.
    out .= 0.0
    am1 = B1.l
    am2 = B2.l
    bohr_to_angstrom = GaussianBasis.Molecules.bohr_to_angstrom
    A = B1.atom.xyz ./ bohr_to_angstrom
    B = B2.atom.xyz ./ bohr_to_angstrom

    E = similar(A, 3, am1 + am2 + 2, am1 + 1, am2 + 1)
    E .= 0.0
    for (ca, a) in zip(B1.coef, B1.exp)
        for (cb, b) in zip(B2.coef, B2.exp)
            p = a + b
            P = (a * A + b * B) / p
            prefac = ca * cb * (π / p)^1.5
            GaussianBasis.Acsint.generate_E_matrix!(E, am1, am2, P, A, B, a, b)

            index1 = 1
            for l1 = am1:-1:0
                for n1 = 0:am1-l1
                    m1 = am1 - l1 - n1
                    index2 = 1
                    for l2 = am2:-1:0
                        for n2 = 0:am2-l2
                            m2 = am2 - l2 - n2
                            ex = E[1, 1, l1+1, l2+1]
                            ey = E[2, 1, m1+1, m2+1]
                            ez = E[3, 1, n1+1, n2+1]
                            out[index1, index2, 1] +=
                                (P[1] * ex + E[1, 2, l1+1, l2+1]) * ey * ez * prefac
                            out[index1, index2, 2] +=
                                ex * (P[2] * ey + E[2, 2, m1+1, m2+1]) * ez * prefac
                            out[index1, index2, 3] +=
                                ex * ey * (P[3] * ez + E[3, 2, n1+1, n2+1]) * prefac
                            index2 += 1
                        end
                    end
                    index1 += 1
                end
            end
        end
    end
    return out
end

function _cartesian_dipole(bset)
    out = zeros(bset.nbas, bset.nbas, 3)
    nvals = GaussianBasis.num_basis.(bset.basis)
    offsets = [sum(nvals[1:(i-1)]) for i = 1:bset.nshells]

    Threads.@threads for j = 1:bset.nshells
        for i = 1:j
            ni = nvals[i]
            nj = nvals[j]
            block = zeros(ni, nj, 3)
            _dipole_pair!(block, bset.basis[i], bset.basis[j])
            ir = (offsets[i]+1):(offsets[i]+ni)
            jr = (offsets[j]+1):(offsets[j]+nj)
            out[ir, jr, :] .= block
            if i != j
                out[jr, ir, :] .= permutedims(block, (2, 1, 3))
            end
        end
    end
    return out
end

function compute_dipole_integrals(bset, p)
    if p.spherical
        return GaussianBasis.dipole(bset)
    else
        return _cartesian_dipole(bset)
    end
end

function compute_dipole(bset, n, C, p; origin = nothing, Dipole = nothing)
    """Electronic, nuclear and total dipoles in atomic units.

    `origin` is given in Angstrom, as are the GaussianBasis coordinates. The
    default is the center of mass. `Dipole` can reuse a previously computed
    tensor with elements <mu|r|nu> in bohr.
    """
    if isnothing(Dipole)
        Dipole = compute_dipole_integrals(bset, p)
    end

    bohr_to_angstrom = GaussianBasis.Molecules.bohr_to_angstrom
    coords = [atom.xyz[d] for atom in bset.atoms, d = 1:3] ./ bohr_to_angstrom
    origin_angstrom = isnothing(origin) ? center_of_mass(bset)[2] : origin
    if length(origin_angstrom) != 3
        throw(ArgumentError("Dipole origin must contain three coordinates in Angstrom"))
    end
    origin_bohr = collect(origin_angstrom) ./ bohr_to_angstrom

    C_active = view(C, :, 1:p.nbf5)
    weights = 2 .* n[1:p.nbf5]

    @tullio density[m, n] := C_active[m, i] * weights[i] * C_active[n, i]
    electronic = zeros(3)
    @tullio electronic[k] += -Dipole[m, n, k] * density[m, n]
    electronic .+= sum(weights) .* origin_bohr

    charges = [atom.Z for atom in bset.atoms]
    nuclear = [
        sum(charges[a] * (coords[a, k] - origin_bohr[k]) for a = 1:p.natoms) for k = 1:3
    ]

    return electronic, nuclear, electronic + nuclear
end

function Iaux(G::Matrix{Float64}, I::Array{Float64,3})

    nbf = size(I)[1]
    nbfaux = size(I)[3]

    G = Symmetric(G)
    evals, evecs = eigen(G)
    sqrtinv = Float64[]
    for i = 1:nbfaux
        if (evals[i] < 0.0)
            append!(sqrtinv, 0.0)
        else
            append!(sqrtinv, 1 / sqrt(evals[i]))
        end
    end
    Gmsqrt = evecs * Diagonal(sqrtinv) * evecs'

    #@tullio I[m, n, l] := I[m, n, k] * Gmsqrt[k, l]
    Threads.@threads for m = 1:nbf
        I[m, :, :] = I[m, :, :] * Gmsqrt
    end

    return I
end

######################################### J_mn^(j) K_mn^(j) #########################################

function computeJKj(C, I::Array{Float64,4}, p)

    nbf5 = p.nbf5

    Cnbf5 = view(C, :, 1:nbf5)

    @tullio D[i, m, n] := Cnbf5[m, i] * Cnbf5[n, i]
    @tullio J[i, m, n] := D[i, s, l] * I[m, n, s, l]
    @tullio K[i, m, s] := D[i, n, l] * I[m, n, s, l]

    return J, K

end

function computeJKj(C, b_mnl::Array{Float64,3}, p)

    nbf5 = p.nbf5

    Cnbf5 = view(C, :, 1:nbf5)

    #b_transform
    @tullio b_qnl[q, n, l] := Cnbf5[m, q] * b_mnl[m, n, l]
    @tullio b_qql[q, l] := Cnbf5[n, q] * b_qnl[q, n, l]

    #hstarj
    @tullio J[q, m, n] := b_qql[q, l] * b_mnl[m, n, l]

    #hstark
    @tullio K[q, m, n] := b_qnl[q, m, l] * b_qnl[q, n, l]

    return J, K

end

######################################### J_pq K_pq #########################################

function computeJKH_MO(C, H, I, p)

    if (p.RI)
        J_MO, K_MO, H_core = JKH_MO(C, H, I, p.nbf, p.nbf5, p.nbfaux)
    else
        J_MO, K_MO, H_core = JKH_MO(C, H, I, p.nbf, p.nbf5)
    end
    return J_MO, K_MO, H_core

end

#########################################

function JKH_MO(
    C::Matrix{Float64},
    H::Matrix{Float64},
    b_mnl::Array{Float64,3},
    nbf::Int64,
    nbf5::Int64,
    nbfaux::Int64,
)

    Cnbf5 = view(C, :, 1:nbf5)

    #denmatj
    @tullio grad=false D[i, m, n] := Cnbf5[m, i] * Cnbf5[n, i]

    #b transform
    @tullio grad=false b_pnl[p, n, l] := Cnbf5[m, p] * b_mnl[m, n, l]
    @tullio grad=false b_pql[p, q, l] := Cnbf5[n, q] * b_pnl[p, n, l]

    #QJMATm
    @tullio grad=false J_MO[p, q] := b_pql[p, p, l] * b_pql[q, q, l]

    #QKMATm
    @tullio grad=false K_MO[p, q] := b_pql[p, q, l] * b_pql[p, q, l]

    #QHMATm
    @tullio grad=false H_core[i] := D[i, m, n] * H[m, n]

    return J_MO, K_MO, H_core
end

function JKH_MO(
    C::Matrix{Float64},
    H::Matrix{Float64},
    I::Array{Float64,4},
    nbf::Int64,
    nbf5::Int64,
)


    Cnbf5 = view(C, :, 1:nbf5)

    #denmatj
    @tullio grad=false D[i, m, n] := Cnbf5[m, i] * Cnbf5[n, i]

    #QJMATm
    @tullio grad=false J[j, m, n] := D[j, s, l] * I[m, n, s, l]
    @tullio grad=false J_MO[i, j] := D[i, m, n] * J[j, m, n]

    #QKMATm
    @tullio grad=false K[j, m, s] := D[j, n, l] * I[m, n, s, l]
    @tullio grad=false K_MO[i, j] := D[i, m, s] * K[j, m, s]

    #QHMATm
    @tullio grad=false H_core[i] := D[i, m, n] * H[m, n]

    return J_MO, K_MO, H_core
end

function computeD_HF(C, I, b_mnl, p)

    Cbeta = view(C, :, 1:p.nbeta)

    @tullio D[m, n] := Cbeta[m, j] * Cbeta[n, j]

    return D
end

function computeDalpha_HF(C, I, b_mnl, p)

    Calpha = view(C, :, (p.nbeta+1):p.nalpha)
    @tullio D[m, n] := Calpha[m, j] * Calpha[n, j]

    return D
end

function computeJK_HF(D, I, p)

    #if(p.gpu)
    #    J,K = JK_HF_Full(CuArray(D),I,p)
    #    return Array(J),Array(K)
    #else
    J, K = JK_HF_Full(D, I, p)
    return J, K
    #end


end

function JK_HF_Full(D, I, p)

    #denmatj
    @tullio J[m, n] := D[l, s] * I[m, n, s, l]
    @tullio K[m, s] := D[n, l] * I[m, n, s, l]

    return J, K

end

function compute_iajb(C, I, p)

    #if(p.gpu)
    #    iajb = iajb_Full(CuArray(C),I,p.no1,p.nalpha,p.nbf,p.nbf5)
    #	return Array(iajb)
    #else
    iajb = iajb_Full(C, I, p.no1, p.nalpha, p.nbf, p.nbf5)
    return iajb
    #end

end

function iajb_Full(C, I, no1, nalpha, nbf, nbf5)

    Cocc = view(C, :, (no1+1):nalpha)
    Ccwo = view(C, :, (nalpha+1):nbf)

    @tullio iajb[i, a, j, b] :=
        ((Ccwo[n, a] * ((Cocc[m, i] * I[m, n, s, l]) * Cocc[s, j])) * Ccwo[l, b])

    return iajb

end

function compute_eris_full(I_AO::Array{Float64,4}, C, nbf5)

    C_nbf5 = @view C[1:end, 1:nbf5]

    @tullio Iinsl[i, n, s, l] := I_AO[m, n, s, l] * C_nbf5[m, i]
    @tullio Iijsl[i, j, s, l] := Iinsl[i, n, s, l] * C_nbf5[n, j]
    Iinsl = nothing
    @tullio Iijkl[i, j, k, l] := Iijsl[i, j, s, l] * C_nbf5[s, k]
    Iijsl = nothing
    @tullio I_MO[i, j, k, r] := Iijkl[i, j, k, l] * C_nbf5[l, r]
    Iijkl = nothing
    #if(pp.gpu):
    #    I = I.get()

    return I_MO
end

function compute_eris_full(b_mnl::Array{Float64,3}, C, nbf5)

    C_nbf5 = @view C[1:end, 1:nbf5]

    @tullio b_pnl[p, n, l] := C_nbf5[m, p] * b_mnl[m, n, l]
    @tullio b_pql[p, q, l] := C_nbf5[n, q] * b_pnl[p, n, l]
    b_pnl = nothing
    @tullio I_MO[p, q, s, l] := b_pql[p, q, R] * b_pql[s, l, R]
    b_pql = nothing

    return I_MO
end
