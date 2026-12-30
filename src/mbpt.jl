function _mbpt_impl(n, C, H, I, b_mnl, E_nuc, E_elec, p)

    t1 = time()

    println(" MBPT")
    println("=========")

    nab = p.nvir * p.nalpha
    last_coup = p.nalpha + p.ncwo * (p.ndoc)

    @printf("Number of orbitals        (NBASIS) = %d\n", p.nbf)
    @printf("Number of frozen pairs       (NFR) = %d\n", p.no1)
    @printf("Number of occupied orbs.     (NOC) = %d\n", p.nalpha)
    @printf("Number of virtual orbs.     (NVIR) = %d\n", p.nvir)
    @printf("Size of A+B and A-B (NAB=NOCxNVIR) = %d\n", nab)
    println("")
    flush(stdout)


    occ = zeros(p.nbf)
    occ[1:p.nbf5] = n

    println(" ....Building F_MO")
    flush(stdout)
    EHFL, F_MO = build_F_MO(C, H, I, b_mnl, p)

    println(" ....Transforming ERIs mnsl->pqrt")
    flush(stdout)

    if p.RI
        @tullio tmp[p, n, l] := C[m, p] * b_mnl[m, n, l]
        @tullio pql[p, q, l] := C[n, q] * tmp[p, n, l]
        tmp = nothing
    else
        @tullio tmp[p, n, s, l] := C[m, p] * I[m, n, s, l]
        @tullio tmp2[p, q, s, l] := C[n, q] * tmp[p, n, s, l]
        @tullio tmp3[p, q, r, l] := C[s, r] * tmp2[p, q, s, l]
        @tullio pqrt[p, q, r, t] := C[l, t] * tmp3[p, q, r, l]
    end

    # Eq. (17) and (18)
    Cintra = 1 .- (1 .- abs.(1 .- 2 * occ)) .^ 2
    Cinter = abs.(1 .- 2 * occ) .^ 2
    Cinter[1:p.nalpha] .= 1.0

    # Eq. (19) Canonicalization of NOs Step 1
    println(" ....Attenuating F_MO")
    flush(stdout)
    F_MO_at = F_MO_attenuated(
        F_MO,
        Cintra,
        Cinter,
        p.no1,
        p.nalpha,
        p.ndoc,
        p.nsoc,
        p.ndns,
        p.ncwo,
        p.nbf5,
        p.nbf,
    )

    # Eq. (20)
    println(" ....Attenuating pqrt")
    flush(stdout)
    if p.RI
        pql_at_intra, pql_at_inter = ERIS_RI_attenuated(
            pql,
            Cintra,
            Cinter,
            p.no1,
            p.ndoc,
            p.nsoc,
            p.ndns,
            p.ncwo,
            p.nbf5,
            p.nbf,
            p.nbfaux,
        )
    else
        pqrt_at = ERIS_attenuated(
            pqrt,
            Cintra,
            Cinter,
            p.no1,
            p.ndoc,
            p.nsoc,
            p.ndns,
            p.ncwo,
            p.nbf5,
            p.nbf,
        )
    end

    # Canonicalization of NOs Step 2 and 3
    eig, C_can = eigen(Symmetric(F_MO_at))

    if (p.RI)
        @tullio tmp[p, n, l] := C_can[m, p] * pql[m, n, l]
        @tullio pql[p, q, l] := C_can[n, q] * tmp[p, n, l]
        tmp = nothing

        @tullio tmp[p, n, l] := C_can[m, p] * pql_at_intra[m, n, l]
        @tullio pql_at_intra[p, q, l] := C_can[n, q] * tmp[p, n, l]
        tmp = nothing
        @tullio tmp[p, n, l] := C_can[m, p] * pql_at_inter[m, n, l]
        @tullio pql_at_inter[p, q, l] := C_can[n, q] * tmp[p, n, l]
        tmp = nothing
    else
        @tullio tmp[p, n, s, l] := C_can[m, p] * pqrt[m, n, s, l]
        @tullio tmp2[p, q, s, l] := C_can[n, q] * tmp[p, n, s, l]
        @tullio tmp3[p, q, r, l] := C_can[s, r] * tmp2[p, q, s, l]
        @tullio pqrt[p, q, r, t] := C_can[l, t] * tmp3[p, q, r, l]

        @tullio tmp[p, n, s, l] := C_can[m, p] * pqrt_at[m, n, s, l]
        @tullio tmp2[p, q, s, l] := C_can[n, q] * tmp[p, n, s, l]
        @tullio tmp3[p, q, r, l] := C_can[s, r] * tmp2[p, q, s, l]
        @tullio pqrt_at[p, q, r, t] := C_can[l, t] * tmp3[p, q, r, l]
    end

    println("List of qp-orbital energies (a.u.) and occ numbers used")
    println()
    flush(stdout)
    mu = (eig[p.nalpha] + eig[p.nalpha+1]) / 2
    eig = eig .- mu
    for i = 1:p.nbf
        @printf(" %8.6f %5.3f\n", eig[i], occ[i])
    end
    @printf("Chemical potential used for qp-orbital energies: %6.4f\n", mu)
    println("")
    flush(stdout)

    ECndHF, ECndl = ECorrNonDyn(n, C, H, I, b_mnl, p)

    ESD = EHFL + E_nuc + ECndHF
    ESDc = ESD + ECndl
    EPNOF = E_elec + E_nuc

    @printf(" E(SD)                = %f\n", ESD)
    @printf(" E(SD+ND)             = %f\n", ESDc)
    @printf(" E(PNOFi)             = %f\n", EPNOF)
    @printf("\n")
    @printf(" Ec(ND)               = %f\n", ECndl)
    flush(stdout)
    #    print(" Ec(RPA-FURCHE)       = {: f}".format(EcRPA))
    #    print(" Ec(RPA)              = {: f}".format(iEcRPA))
    #    print(" Ec(AC-SOSEX)         = {: f}".format(iEcSOSEX))
    #    print(" Ec(RPA+AC-SOSEX)     = {: f}".format(iEcRPASOS))
    #    print(" Ec(GW@GM)            = {: f}".format	(EcGoWo))
    #    print(" Ec(SOSEX@GM)         = {: f}".format(EcGMSOS))
    #    print(" Ec(GW@GM+SOSEX@GM)   = {: f}".format(EcGoWoSOS))
    #
    if p.RI
        EcMP2 = mp2_RI_eq(
            eig,
            pql,
            pql_at_intra,
            pql_at_inter,
            p.no1,
            p.ndoc,
            p.nsoc,
            p.ndns,
            p.ncwo,
            p.nbf5,
            p.nbeta,
            p.nalpha,
            p.nbf,
            p.nbfaux,
        )
    else
        EcMP2 = mp2_eq(eig, pqrt, pqrt_at, p.nbeta, p.nalpha, p.nbf)
    end

    @printf(" Ec(MP2)              = %f\n", EcMP2)
    #    print(" Ec(CCSD)             = {: f}".format(EcCCSD))
    #    print("")
    #    print(" E(RPA-FURCHE)       = {: f}".format(ESD + EcRPA))
    #    print(" E(RPA)              = {: f}".format(ESD + iEcRPA))
    #    print(" E(RPA+AC-SOSEX)     = {: f}".format(ESD + iEcRPASOS))
    #    print(" E(GW@GM)            = {: f}".format(ESD + EcGoWo))
    #    print(" E(SOSEX@GM)         = {: f}".format(ESD + EcGMSOS))
    #    print(" E(GW@GM+SOSEX@GM)   = {: f}".format(ESD + EcGoWoSOS))
    @printf(" E(MP2)               = %f\n", ESD + EcMP2)
    #    print(" E(CCSD)             = {: f}".format(ESD + EcCCSD))
    #    print("")
    #    print(" E(NOF-c-RPA-FURCHE)       = {: f}".format(ESDc + EcRPA))
    #    print(" E(NOF-c-RPA)              = {: f}".format(ESDc + iEcRPA))
    #    print(" E(NOF-c-RPA+AC+SOSEX)     = {: f}".format(ESDc + iEcRPASOS))
    #    print(" E(NOF-c-GW@GM)            = {: f}".format(ESDc + EcGoWo))
    #    print(" E(NOF-c-SOSEX@GM)         = {: f}".format(ESDc + EcGMSOS))
    #    print(" E(NOF-c-GW@GM+SOSEX@GM)   = {: f}".format(ESDc + EcGoWoSOS))
    @printf(" E(NOF-c-MP2)         = %f\n", ESDc + EcMP2)
    #    print(" E(NOF-c-CCSD)             = {: f}".format(ESDc + EcCCSD))


end

function build_F_MO(C, H, I, b_mnl, p)

    C_beta = C[:, 1:p.nbeta]
    D = C_beta * C_beta'
    if (p.nsoc > 0)
        C_alpha = C[:, (p.nbeta+1):p.nalpha]
        Dalpha = C_alpha * C_alpha'
        D = D + 0.5 * Dalpha
    end

    #if(p.gpu)
    #    D = CuArray(D)
    #    @tensor J[m,n] := D[l,s] * I[m,n,s,l]
    #    @tensor K[m,s] := D[n,l] * I[m,n,s,l]
    #    J,K,D = Array(J), Array(K), Array(D)
    #else
    if p.RI
        @tullio X[l] := b_mnl[m, n, l] * D[m, n]
        @tullio J[m, n] := b_mnl[m, n, l] * X[l]
        @tullio tmp[m, s, l] := b_mnl[m, n, l] * D[s, n]
        @tullio K[m, s] := b_mnl[m, n, l] * tmp[s, n, l]
        tmp = nothing
    else
        @tullio J[m, n] := D[l, s] * I[m, n, s, l]
        @tullio K[m, s] := D[n, l] * I[m, n, s, l]
    end
    #end
    F = H + 2 * J - K
    EHFL = tr(D * H + D * F)

    F_MO = C' * F * C
    eig = diag(F_MO)

    return EHFL, F_MO

end

function F_MO_attenuated(
    F_MO,
    Cintra,
    Cinter,
    no1,
    nalpha,
    ndoc,
    nsoc,
    ndns,
    ncwo,
    nbf5,
    nbf,
)

    F_MO_at = zeros(nbf, nbf)

    subspaces = zeros(nbf)
    for i = 1:no1
        subspaces[i] = i
    end
    for i = 1:ndoc
        subspaces[no1+i] = no1 + i
        ll = no1 + ndns + ncwo * (ndoc - i) + 1
        ul = no1 + ndns + ncwo * (ndoc - i + 1)
        subspaces[ll:ul] .= no1 + i
    end
    for i = 1:nsoc
        subspaces[no1+ndoc+i] = no1 + ndoc + i
    end
    subspaces[(nbf5+1):end] .= -1

    for p = 1:nbf
        for q = 1:nbf
            if (p != q)
                if (subspaces[p] == subspaces[q])
                    F_MO_at[p, q] = F_MO[p, q] * Cintra[p] * Cintra[q]
                else
                    F_MO_at[p, q] = F_MO[p, q] * Cinter[p] * Cinter[q]
                end
            else
                F_MO_at[p, q] = F_MO[p, q]
            end
        end
    end
    F_MO_at[1:nalpha, (nalpha+1):nbf] .= 0.0
    F_MO_at[(nalpha+1):nbf, 1:nalpha] .= 0.0

    return F_MO_at

end

function ERIS_attenuated(pqrt, Cintra, Cinter, no1, ndoc, nsoc, ndns, ncwo, nbf5, nbf)

    subspaces = zeros(nbf)
    for i = 1:no1
        subspaces[i] = i
    end
    for i = 1:ndoc
        subspaces[no1+i] = no1 + i
        ll = no1 + ndns + ncwo * (ndoc - i) + 1
        ul = no1 + ndns + ncwo * (ndoc - i + 1)
        subspaces[ll:ul] .= no1 + i
    end
    for i = 1:nsoc
        subspaces[no1+ndoc+i] = no1 + ndoc + i
    end
    subspaces[(nbf5+1):end] .= -1

    pqrt_at = zeros(nbf, nbf, nbf, nbf)
    for p = 1:nbf
        for q = 1:nbf
            for r = 1:nbf
                for t = 1:nbf
                    if (
                        subspaces[p] == subspaces[q] &&
                        subspaces[p] == subspaces[r] &&
                        subspaces[p] == subspaces[t] &&
                        subspaces[p] != -1
                    )
                        pqrt_at[p, q, r, t] =
                            pqrt[p, q, r, t] * Cintra[p] * Cintra[q] * Cintra[r] * Cintra[t]
                    else
                        pqrt_at[p, q, r, t] =
                            pqrt[p, q, r, t] * Cinter[p] * Cinter[q] * Cinter[r] * Cinter[t]
                    end
                end
            end
        end
    end
    return pqrt_at
end

function ERIS_RI_attenuated(
    pql,
    Cintra,
    Cinter,
    no1,
    ndoc,
    nsoc,
    ndns,
    ncwo,
    nbf5,
    nbf,
    nbfaux,
)

    subspaces = zeros(nbf)
    for i = 1:no1
        subspaces[i] = i
    end
    for i = 1:ndoc
        subspaces[no1+i] = no1 + i
        ll = no1 + ndns + ncwo * (ndoc - i) + 1
        ul = no1 + ndns + ncwo * (ndoc - i + 1)
        subspaces[ll:ul] .= no1 + i
    end
    for i = 1:nsoc
        subspaces[no1+ndoc+i] = no1 + ndoc + i
    end
    subspaces[(nbf5+1):end] .= -1

    @tullio pql_at_intra[p, q, l] := pql[p, q, l] * Cintra[p] * Cintra[q]
    @tullio pql_at_inter[p, q, l] := pql[p, q, l] * Cinter[p] * Cinter[q]

    return pql_at_intra, pql_at_inter
end

function mp2_eq(eig, pqrt, pqrt_at, nbeta, nalpha, nbf)

    EcMP2 = 0
    for a = (nalpha+1):nbf
        for b = (nalpha+1):nbf
            for i = 1:nbeta
                for j = 1:nbeta
                    EcMP2 +=
                        pqrt[i, a, j, b] * (2 * pqrt_at[i, a, j, b] - pqrt_at[i, b, j, a]) /
                        (eig[i] + eig[j] - eig[a] - eig[b] + 1e-10)
                end
                for j = (nbeta+1):nalpha
                    EcMP2 +=
                        pqrt[i, a, j, b] *
                        (pqrt_at[i, a, j, b] - 0.5 * pqrt_at[i, b, j, a]) /
                        (eig[i] + eig[j] - eig[a] - eig[b] + 1e-10)
                end
            end
            for i = (nbeta+1):nalpha
                for j = 1:nbeta
                    EcMP2 +=
                        pqrt[i, a, j, b] *
                        (pqrt_at[i, a, j, b] - 0.5 * pqrt_at[i, b, j, a]) /
                        (eig[i] + eig[j] - eig[a] - eig[b] + 1e-10)
                end
                for j = (nbeta+1):nalpha
                    EcMP2 +=
                        0.5 *
                        pqrt[i, a, j, b] *
                        (pqrt_at[i, a, j, b] - 0.5 * pqrt_at[i, b, j, a]) /
                        (eig[i] + eig[j] - eig[a] - eig[b] + 1e-10)
                end
            end
        end
    end

    return EcMP2
end

function build_I_at(
    subspaces,
    i,
    j,
    ial_at_intra,
    jbl_at_intra,
    ial_at_inter,
    jbl_at_inter,
    nalpha,
    nbf,
    nbfaux,
)
    I_at = zeros(nbf - nalpha, nbf - nalpha)
    Threads.@threads for a = (nalpha+1):nbf
        for b = (nalpha+1):nbf
            if (
                subspaces[i] == subspaces[a] &&
                subspaces[i] == subspaces[b] &&
                subspaces[i] == subspaces[j] &&
                subspaces[i] != -1
            )
                ial_tmp = view(ial_at_intra, a, 1:nbfaux)
                jbl_tmp = view(jbl_at_intra, b, 1:nbfaux)
            else
                ial_tmp = view(ial_at_inter, a, 1:nbfaux)
                jbl_tmp = view(jbl_at_inter, b, 1:nbfaux)
            end
            @tullio tmp := ial_tmp[l] * jbl_tmp[l]
            I_at[a-nalpha, b-nalpha] = tmp
        end
    end
    return I_at
end

function mp2_RI_eq(
    eig,
    pql,
    pql_at_intra,
    pql_at_inter,
    no1,
    ndoc,
    nsoc,
    ndns,
    ncwo,
    nbf5,
    nbeta,
    nalpha,
    nbf,
    nbfaux,
)

    subspaces = zeros(nbf)
    for i = 1:no1
        subspaces[i] = i
    end
    for i = 1:ndoc
        subspaces[no1+i] = no1 + i
        ll = no1 + ndns + ncwo * (ndoc - i) + 1
        ul = no1 + ndns + ncwo * (ndoc - i + 1)
        subspaces[ll:ul] .= no1 + i
    end
    for i = 1:nsoc
        subspaces[no1+ndoc+i] = no1 + ndoc + i
    end
    subspaces[(nbf5+1):end] .= -1

    EcMP2 = 0
    for i = 1:nbeta
        ial = view(pql, i, (nalpha+1):nbf, 1:nbfaux)
        ial_at_intra = view(pql_at_intra, i, 1:nbf, 1:nbfaux)
        ial_at_inter = view(pql_at_inter, i, 1:nbf, 1:nbfaux)
        ei = eig[i]
        for j = 1:nbeta
            jbl = view(pql, j, (nalpha+1):nbf, 1:nbfaux)
            jbl_at_intra = view(pql_at_intra, j, 1:nbf, 1:nbfaux)
            jbl_at_inter = view(pql_at_inter, j, 1:nbf, 1:nbfaux)
            ej = eig[j]

            @tullio I[a, b] := ial[a, l] * jbl[b, l]
            e = view(eig, (nalpha+1):nbf)
            I_at = build_I_at(
                subspaces,
                i,
                j,
                ial_at_intra,
                jbl_at_intra,
                ial_at_inter,
                jbl_at_inter,
                nalpha,
                nbf,
                nbfaux,
            )
            @tullio EcMP2 +=
                I[a, b] * (2 * I_at[a, b] - I_at[b, a]) / (ei + ej - e[a] - e[b])
            #            EcMP2 += pqrt[i,a,j,b]*(2*pqrt_at[i,a,j,b]-pqrt_at[i,b,j,a])/(eig[i]+eig[j]-eig[a]-eig[b]+1e-10)
        end
        for j = (nbeta+1):nalpha
            jbl = view(pql, j, (nalpha+1):nbf, 1:nbfaux)
            jbl_at_intra = view(pql_at_intra, j, 1:nbf, 1:nbfaux)
            jbl_at_inter = view(pql_at_inter, j, 1:nbf, 1:nbfaux)
            ej = eig[j]

            @tullio I[a, b] := ial[a, l] * jbl[b, l]
            e = eig[(nalpha+1):nbf]
            I_at = build_I_at(
                subspaces,
                i,
                j,
                ial_at_intra,
                jbl_at_intra,
                ial_at_inter,
                jbl_at_inter,
                nalpha,
                nbf,
                nbfaux,
            )
            @tullio EcMP2 +=
                I[a, b] * (I_at[a, b] - 0.5 * I_at[b, a]) / (ei + ej - e[a] - e[b])
            #            EcMP2 += pqrt[i,a,j,b]*(pqrt_at[i,a,j,b]-0.5*pqrt_at[i,b,j,a])/(eig[i]+eig[j]-eig[a]-eig[b]+1e-10)
        end
    end
    for i = (nbeta+1):nalpha
        ial = view(pql, i, (nalpha+1):nbf, 1:nbfaux)
        ial_at_intra = view(pql_at_intra, i, 1:nbf, 1:nbfaux)
        ial_at_inter = view(pql_at_inter, i, 1:nbf, 1:nbfaux)
        ei = eig[i]
        for j = 1:nbeta
            jbl = view(pql, j, (nalpha+1):nbf, 1:nbfaux)
            jbl_at_intra = view(pql_at_intra, j, 1:nbf, 1:nbfaux)
            jbl_at_inter = view(pql_at_inter, j, 1:nbf, 1:nbfaux)
            ej = eig[j]

            @tullio I[a, b] := ial[a, l] * jbl[b, l]
            e = eig[(nalpha+1):nbf]
            I_at = build_I_at(
                subspaces,
                i,
                j,
                ial_at_intra,
                jbl_at_intra,
                ial_at_inter,
                jbl_at_inter,
                nalpha,
                nbf,
                nbfaux,
            )
            @tullio EcMP2 +=
                I[a, b] * (I_at[a, b] - 0.5 * I_at[b, a]) / (ei + ej - e[a] - e[b])
            #            EcMP2 += pqrt[i,a,j,b]*(pqrt_at[i,a,j,b]-0.5*pqrt_at[i,b,j,a])/(eig[i]+eig[j]-eig[a]-eig[b]+1e-10)
        end
        for j = (nbeta+1):nalpha
            jbl = view(pql, j, (nalpha+1):nbf, 1:nbfaux)
            jbl_at_intra = view(pql_at_intra, j, 1:nbf, 1:nbfaux)
            jbl_at_inter = view(pql_at_inter, j, 1:nbf, 1:nbfaux)
            ej = eig[j]

            @tullio I[a, b] := ial[a, l] * jbl[b, l]
            e = eig[(nalpha+1):nbf]
            I_at = build_I_at(
                subspaces,
                i,
                j,
                ial_at_intra,
                jbl_at_intra,
                ial_at_inter,
                jbl_at_inter,
                nalpha,
                nbf,
                nbfaux,
            )
            @tullio EcMP2 +=
                0.5 * I[a, b] * (I_at[a, b] - 0.5 * I_at[b, a]) / (ei + ej - e[a] - e[b])
            #            EcMP2 += 0.5*pqrt[i,a,j,b]*(pqrt_at[i,a,j,b]-0.5*pqrt_at[i,b,j,a])/(eig[i]+eig[j]-eig[a]-eig[b]+1e-10)
        end
    end

    return EcMP2
end

function ECorrNonDyn(n, C, H, I, b_mnl, p)

    fi = 2 .* n .* (1 .- n)
    CK12nd = fi .* fi'

    beta = sqrt.((1 .- abs.(1 .- 2 .* n)) .* n)

    for l = 1:p.ndoc
        ll = p.no1 + p.ndns + p.ncwo * (p.ndoc - l) + 1
        ul = p.no1 + p.ndns + p.ncwo * (p.ndoc - l + 1)
        CK12nd[p.no1+l, ll:ul] .= beta[p.no1+l] .* beta[ll:ul]
        CK12nd[ll:ul, p.no1+l] .= beta[ll:ul] .* beta[p.no1+l]
        CK12nd[ll:ul, ll:ul] .= -beta[ll:ul] .* beta[ll:ul]'
    end

    #C^K KMO
    J_MO, K_MO, H_core = computeJKH_MO(C, H, I, b_mnl, p)

    ECndHF = 0
    ECndl = 0
    ECndHF =
        -dot(
            diag(CK12nd[(p.nbeta+1):p.nalpha, (p.nbeta+1):p.nalpha]),
            diag(K_MO[(p.nbeta+1):p.nalpha, (p.nbeta+1):p.nalpha]),
        )
    CK12nd[diagind(CK12nd)] .= 0
    ECndl -= sum(CK12nd .* K_MO')

    return ECndHF, ECndl
end
