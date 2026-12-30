@inline function _nofmp2_indices(i, j, k, l, ndns, nvir)
    ndns2 = ndns * ndns
    ijkl = i + (j - 1) * ndns + (k - 1) * ndns2 + (l - 1) * ndns2 * nvir
    ijlk = i + (j - 1) * ndns + (l - 1) * ndns2 + (k - 1) * ndns2 * nvir
    return ijkl, ijlk
end

function _nofmp2_pair_labels(ndoc, nvir, ncwo)
    npair = fill(-1, nvir)
    for i = 1:ndoc
        ll = ndoc - i + 1
        ul = ll + ndoc * (ncwo - 1)
        npair[ll:ndoc:ul] .= i
    end
    return npair
end

function _nofmp2_ecd(iajb, Tijab, p)
    ndoc = p.ndoc
    ndns = p.ndns
    nvir = p.nvir
    ECd = 0.0

    for k = 1:nvir
        for l = 1:nvir
            for i = 1:ndoc
                for j = 1:ndoc
                    ijkl, ijlk = _nofmp2_indices(i, j, k, l, ndns, nvir)
                    Xijkl = iajb[j, k, i, l]
                    ECd = ECd + Xijkl * (2 * Tijab[ijkl] - Tijab[ijlk])
                end
                for j = (ndoc+1):ndns
                    ijkl, ijlk = _nofmp2_indices(i, j, k, l, ndns, nvir)
                    Xijkl = iajb[j, k, i, l]
                    ECd = ECd + Xijkl * (Tijab[ijkl] - 0.5 * Tijab[ijlk])
                end
            end
            for i = (ndoc+1):ndns
                for j = 1:ndoc
                    ijkl, ijlk = _nofmp2_indices(i, j, k, l, ndns, nvir)
                    Xijkl = iajb[j, k, i, l]
                    ECd = ECd + Xijkl * (Tijab[ijkl] - 0.5 * Tijab[ijlk])
                end
                for j = (ndoc+1):ndns
                    ijkl, ijlk = _nofmp2_indices(i, j, k, l, ndns, nvir)
                    Xijkl = iajb[j, k, i, l]
                    if j != i
                        ECd = ECd + Xijkl * (Tijab[ijkl] - 0.5 * Tijab[ijlk]) / 2
                    end
                end
            end
        end
    end
    return ECd
end

function _nofmp2_impl(n, C, H, I, b_mnl, E_nuc, p, nofmp2strategy, tol)

    if p.RI
        # La atenuación RI debe seleccionarse antes de canonicalizar. Para
        # conservar la equivalencia se reconstruyen las ERIs completas.
        @tullio I_full[m, n, s, l] := b_mnl[m, n, R] * b_mnl[s, l, R]
        I = I_full
        p = deepcopy(p)
        p.RI = false
    end

    println(" NOF-MP2")
    println("=========")

    occ = view(n, (p.no1+1):p.nbf5)
    vec = view(C, :, (p.no1+1):p.nbf)
    D = computeD_HF(C, I, b_mnl, p)
    if p.nsoc > 0
        Dalpha = computeDalpha_HF(C, I, b_mnl, p)
        D = D + 0.5 * Dalpha
    end
    J, K = computeJK_HF(D, I, p)
    F = H + 2 * J - K
    @tullio DH[i, j] := D[i, k] * H[k, j]
    @tullio DF[i, j] := D[i, k] * F[k, j]
    DHDF = DH + DF
    @tullio EHFL := DHDF[i, i]
    #EHFL = np.trace(np.matmul(D,H)+np.matmul(D,F))

    @tullio F_MO[i, j] := vec[k, i] * F[k, l] * vec[l, j]

    F_MO_act = view(F_MO, 1:(p.nbf-p.no1), 1:(p.nbf-p.no1))
    @tullio eig[i] := F_MO_act[i, i]
    #eig = np.einsum("ii->i",F_MO[:p.nbf-p.no1,:p.nbf-p.no1])

    iajb = compute_iajb(C, I, p)
    #iajb = compute_iajb(C,I,b_mnl,p)

    FI1 = ones(p.nbf - p.no1)
    FI2 = ones(p.nbf - p.no1)

    FI1[1:(p.nbf5-p.no1)] = 1.0 .- (1.0 .- abs.(1.0 .- 2 * occ[1:(p.nbf5-p.no1)])) .^ 2

    FI2[(p.nalpha-p.no1+1):(p.nbf5-p.no1)] =
        abs.(1.0 .- 2 * occ[(p.nalpha-p.no1+1):(p.nbf5-p.no1)]) .^ 2

    Tijab = CalTijab(iajb, F_MO, eig, FI1, FI2, p, nofmp2strategy, tol)
    ECd = _nofmp2_ecd(iajb, Tijab, p)

    fi = 2 * n .* (1 .- n)

    @tullio CK12nd[i, j] := fi[i] * fi[j]
    #CK12nd = np.outer(fi,fi)

    if p.ipnof == 8
        CK12nd[(p.no1+1):p.nbeta, (p.no1+1):p.nbeta] .= 0.0
        if p.nsoc > 0
            CK12nd[(p.no1+1):p.nbeta, (p.nbeta+1):p.nalpha] .*= 0.5
            CK12nd[(p.nbeta+1):p.nalpha, (p.no1+1):p.nbeta] .*= 0.5
        end
    end

    beta = sqrt.((1 .- abs.(1 .- 2 * n)) .* n)
    #beta = np.sqrt((1-abs(1-2*n))*n)

    for l = 1:p.ndoc
        ll = p.no1 + p.ndns + (p.ndoc - l) + 1
        ul = ll + p.ndoc * (p.ncwo - 1)
        weak = ll:p.ndoc:ul
        CK12nd[p.no1+l, weak] .= beta[p.no1+l] .* beta[weak]
        CK12nd[weak, p.no1+l] .= beta[weak] .* beta[p.no1+l]
        CK12nd[weak, weak] .= -beta[weak] .* beta[weak]'
    end

    #C^K KMO
    J_MO, K_MO, H_core = computeJKH_MO(C, H, I, p)

    ECndHF = 0
    ECndl = 0
    if p.nbeta != p.nalpha
        CK12nd_alpha_beta = view(CK12nd, (p.nbeta+1):p.nalpha, (p.nbeta+1):p.nalpha)
        K_MO_alpha_beta = view(K_MO, (p.nbeta+1):p.nalpha, (p.nbeta+1):p.nalpha)
        ECndHF -= sum(diag(CK12nd_alpha_beta) .* diag(K_MO_alpha_beta))
    end
    @tullio avx = false ECndl += -CK12nd[i, j] * K_MO[j, i]
    @tullio avx = false ECndl += CK12nd[i, i] * K_MO[i, i]
    #   ECndl -= np.einsum('ij,ji->',CK12nd,K_MO) # sum_ij
    #   ECndl += np.einsum('ii,ii->',CK12nd,K_MO) # Quita i=j

    @printf("      Ehfc      = %15.7f\n", EHFL + E_nuc + ECndHF)
    @printf("\n")
    @printf("      ECd       = %15.7f\n", ECd)
    @printf("      ECnd      = %15.7f\n", ECndl)
    @printf("      Ecorre    = %15.7f\n", ECd + ECndl)
    @printf("      E(NOFMP2) = %15.7f\n", EHFL + ECd + ECndl + E_nuc + ECndHF)
    @printf("\n")

end

function CalTijab(iajb, F_MO, eig, FI1, FI2, p, nofmp2strategy, tol)

    println("Starting CalTijab")

    B = build_B(iajb, FI1, FI2, p.ndoc, p.ndns, p.nvir, p.ncwo)
    println("....B vector Computed")

    if (nofmp2strategy == "numerical")
        println("....Numerical Strategy for Tijab")
        Tijab = Tijab_guess(iajb, eig, p.ndoc, p.ndns, p.nvir)
        println("........Tijab Guess Computed")
        Tijab = vec(Tijab)
        R_norm =
            build_R(Tijab, B, F_MO, FI1, FI2, p.no1, p.ndoc, p.ndns, p.nvir, p.ncwo, p.nbf)
        @printf("............norm of the residual vector of Tijab Guess %4.1e\n", R_norm)
        res = optimize(
            Tijab -> build_R(
                Tijab,
                B,
                F_MO,
                FI1,
                FI2,
                p.no1,
                p.ndoc,
                p.ndns,
                p.nvir,
                p.ncwo,
                p.nbf,
            ),
            Tijab,
            LBFGS(),
        )
        Tijab = Optim.minimizer(res)
        if !Optim.converged(res)
            error("NOF-MP2 numerical amplitude solve did not converge")
        end
    elseif (nofmp2strategy == "analytical")
        println("....Analytical Strategy for Tijab")
        B = transpose(B)
        A = build_A(F_MO, FI1, FI2, p.no1, p.ndoc, p.ndns, p.nvir, p.ncwo, p.nbf, tol)
        println("........A matrix built")
        @printf(
            "............It has %d/%d elements with Tol = %4.1e\n",
            nnz(A),
            p.nvir^4 * p.ndoc^4,
            tol
        )
        Tijab = B / A
        B = transpose(B)
    end

    println("........Tijab found")

    R_norm = build_R(Tijab, B, F_MO, FI1, FI2, p.no1, p.ndoc, p.ndns, p.nvir, p.ncwo, p.nbf)
    @printf("............norm of the residual vector of Tijab solution %4.1e\n", R_norm)
    if R_norm > 1e-16
        error("NOF-MP2 amplitude equations did not converge (squared residual = $R_norm)")
    end
    println("")

    return Tijab

end

function build_B(iajb, FI1, FI2, ndoc, ndns, nvir, ncwo)
    B = zeros(ndns^2 * nvir^2)
    npair = _nofmp2_pair_labels(ndoc, nvir, ncwo)
    Threads.@threads for i = 1:ndns
        for j = 1:ndns
            if i == j
                for k = 1:nvir
                    ik = i + (k - 1) * ndns
                    kn = k + ndns
                    for l = 1:nvir
                        ln = l + ndns
                        if npair[k] == i && npair[l] == i
                            Ciikl = FI1[kn] * FI1[ln] * FI1[i] * FI1[i]
                        else
                            Ciikl = FI2[kn] * FI2[ln] * FI2[i] * FI2[i]
                        end
                        iikl =
                            i +
                            (i - 1) * ndns +
                            (k - 1) * ndns * ndns +
                            (l - 1) * ndns * ndns * nvir
                        B[iikl] = -Ciikl * iajb[i, k, i, l]
                    end
                end
            else
                for k = 1:nvir
                    ik = i + (k - 1) * ndns
                    kn = k + ndns
                    for l = 1:nvir
                        ln = l + ndns
                        ijkl =
                            i +
                            (j - 1) * ndns +
                            (k - 1) * ndns * ndns +
                            (l - 1) * ndns * ndns * nvir
                        Cijkl = FI2[kn] * FI2[ln] * FI2[i] * FI2[j]
                        B[ijkl] = -Cijkl * iajb[j, k, i, l]
                    end
                end
            end
        end
    end
    return B

end

function Tijab_guess(iajb, eig, ndoc, ndns, nvir)
    Tijab = zeros(nvir^2 * ndns^2)
    Threads.@threads for ia = 1:nvir
        for i = 1:ndns
            for ib = 1:nvir
                for j = 1:ndns
                    ijab =
                        i +
                        (j - 1) * ndns +
                        (ia - 1) * ndns * ndns +
                        (ib - 1) * ndns * ndns * nvir
                    Eijab = eig[ib+ndns] + eig[ia+ndns] - eig[j] - eig[i]
                    Tijab[ijab] = -iajb[j, ia, i, ib] / Eijab
                end
            end
        end
    end
    return Tijab

end

function build_R(T, B, F_MO, FI1, FI2, no1, ndoc, ndns, nvir, ncwo, nbf)
    npair = _nofmp2_pair_labels(ndoc, nvir, ncwo)

    Bp = zeros(ndns^2 * nvir^2)
    Threads.@threads for ib = 1:nvir
        for ia = 1:nvir
            for j = 1:ndns
                for i = 1:ndns
                    jab =
                        (j - 1) * ndns +
                        (ia - 1) * ndns * ndns +
                        (ib - 1) * ndns * ndns * nvir
                    iab = i + (ia - 1) * ndns * ndns + (ib - 1) * ndns * ndns * nvir
                    ijb = i + (j - 1) * ndns + (ib - 1) * ndns * ndns * nvir
                    ija = i + (j - 1) * ndns + (ia - 1) * ndns * ndns
                    ijab =
                        i +
                        (j - 1) * ndns +
                        (ia - 1) * ndns * ndns +
                        (ib - 1) * ndns * ndns * nvir

                    Bp[ijab] +=
                        (
                            F_MO[ia+ndns, ia+ndns] + F_MO[ib+ndns, ib+ndns] - F_MO[i, i] -
                            F_MO[j, j]
                        ) * T[i+jab]

                    for k = 1:(i-1)
                        if abs(F_MO[i, k]) > 1e-10
                            Cki = FI2[k] * FI2[i]
                            Bp[ijab] += (-Cki * F_MO[i, k]) * T[k+jab]
                        end
                    end

                    for k = (i+1):ndns
                        if abs(F_MO[i, k]) > 1e-10
                            Cki = FI2[k] * FI2[i]
                            Bp[ijab] += (-Cki * F_MO[i, k]) * T[k+jab]
                        end
                    end

                    for k = 1:(j-1)
                        if abs(F_MO[j, k]) > 1e-10
                            Ckj = FI2[k] * FI2[j]
                            Bp[ijab] += (-Ckj * F_MO[j, k]) * T[(k-1)*ndns+iab]
                        end
                    end
                    for k = (j+1):ndns
                        if abs(F_MO[j, k]) > 1e-10
                            Ckj = FI2[k] * FI2[j]
                            Bp[ijab] += (-Ckj * F_MO[j, k]) * T[(k-1)*ndns+iab]
                        end
                    end

                    for k = 1:(ia-1)
                        if abs(F_MO[ia+ndns, k+ndns]) > 1e-10
                            if npair[k] > 0 && npair[k] == npair[ia]
                                Ckia = FI1[k+ndns] * FI1[ia+ndns]
                            else
                                Ckia = FI2[k+ndns] * FI2[ia+ndns]
                            end
                            Bp[ijab] +=
                                (Ckia * F_MO[ia+ndns, k+ndns]) * T[(k-1)*ndns*ndns+ijb]
                        end
                    end
                    for k = (ia+1):nvir
                        if abs(F_MO[ia+ndns, k+ndns]) > 1e-10
                            if npair[k] > 0 && npair[k] == npair[ia]
                                Ckia = FI1[k+ndns] * FI1[ia+ndns]
                            else
                                Ckia = FI2[k+ndns] * FI2[ia+ndns]
                            end
                            Bp[ijab] +=
                                (Ckia * F_MO[ia+ndns, k+ndns]) * T[(k-1)*ndns*ndns+ijb]
                        end
                    end

                    for k = 1:(ib-1)
                        if abs(F_MO[ib+ndns, k+ndns]) > 1e-10
                            if npair[k] > 0 && npair[k] == npair[ib]
                                Ckib = FI1[k+ndns] * FI1[ib+ndns]
                            else
                                Ckib = FI2[k+ndns] * FI2[ib+ndns]
                            end
                            Bp[ijab] +=
                                (Ckib * F_MO[ib+ndns, k+ndns]) * T[(k-1)*ndns*ndns*nvir+ija]
                        end
                    end
                    for k = (ib+1):nvir
                        if abs(F_MO[ib+ndns, k+ndns]) > 1e-10
                            if npair[k] > 0 && npair[k] == npair[ib]
                                Ckib = FI1[k+ndns] * FI1[ib+ndns]
                            else
                                Ckib = FI2[k+ndns] * FI2[ib+ndns]
                            end
                            Bp[ijab] +=
                                (Ckib * F_MO[ib+ndns, k+ndns]) * T[(k-1)*ndns*ndns*nvir+ija]
                        end
                    end
                end
            end
        end
    end

    R = B - Bp

    return norm(R)^2
end



function build_A(F_MO, FI1, FI2, no1, ndoc, ndns, nvir, ncwo, nbf, tol)
    npair = _nofmp2_pair_labels(ndoc, nvir, ncwo)
    A = spzeros(ndns^2 * nvir^2, ndns^2 * nvir^2)

    l = Threads.SpinLock()
    Threads.@threads for ib = 1:nvir
        for ia = 1:nvir
            for j = 1:ndns
                for i = 1:ndns
                    jab =
                        (j - 1) * ndns +
                        (ia - 1) * ndns * ndns +
                        (ib - 1) * ndns * ndns * nvir
                    iab = i + (ia - 1) * ndns * ndns + (ib - 1) * ndns * ndns * nvir
                    ijb = i + (j - 1) * ndns + (ib - 1) * ndns * ndns * nvir
                    ija = i + (j - 1) * ndns + (ia - 1) * ndns * ndns
                    ijab =
                        i +
                        (j - 1) * ndns +
                        (ia - 1) * ndns * ndns +
                        (ib - 1) * ndns * ndns * nvir

                    Threads.lock(l)
                    A[ijab, i+jab] = (
                        F_MO[ia+ndns, ia+ndns] + F_MO[ib+ndns, ib+ndns] - F_MO[i, i] -
                        F_MO[j, j]
                    )
                    Threads.unlock(l)

                    for k = 1:(i-1)
                        if abs(F_MO[i, k]) > tol
                            Cki = FI2[k] * FI2[i]
                            Threads.lock(l)
                            A[ijab, k+jab] = (-Cki * F_MO[i, k])
                            A[k+jab, ijab] = (-Cki * F_MO[i, k])
                            Threads.unlock(l)
                        end
                    end
                    for k = 1:(j-1)
                        if abs(F_MO[j, k]) > tol
                            Ckj = FI2[k] * FI2[j]
                            Threads.lock(l)
                            A[ijab, (k-1)*ndns+iab] = (-Ckj * F_MO[j, k])
                            A[(k-1)*ndns+iab, ijab] = (-Ckj * F_MO[j, k])
                            Threads.unlock(l)
                        end
                    end

                    for k = 1:(ia-1)
                        if abs(F_MO[ia+ndns, k+ndns]) > tol
                            if npair[k] > 0 && npair[k] == npair[ia]
                                Ckia = FI1[k+ndns] * FI1[ia+ndns]
                            else
                                Ckia = FI2[k+ndns] * FI2[ia+ndns]
                            end
                            Threads.lock(l)
                            A[ijab, (k-1)*ndns*ndns+ijb] = (Ckia * F_MO[ia+ndns, k+ndns])
                            A[(k-1)*ndns*ndns+ijb, ijab] = (Ckia * F_MO[ia+ndns, k+ndns])
                            Threads.unlock(l)
                        end
                    end

                    for k = 1:(ib-1)
                        if abs(F_MO[ib+ndns, k+ndns]) > tol
                            if npair[k] > 0 && npair[k] == npair[ib]
                                Ckib = FI1[k+ndns] * FI1[ib+ndns]
                            else
                                Ckib = FI2[k+ndns] * FI2[ib+ndns]
                            end
                            Threads.lock(l)
                            A[ijab, (k-1)*ndns*ndns*nvir+ija] =
                                (Ckib * F_MO[ib+ndns, k+ndns])
                            Threads.unlock(l)
                            Threads.lock(l)
                            A[(k-1)*ndns*ndns*nvir+ija, ijab] =
                                (Ckib * F_MO[ib+ndns, k+ndns])
                            Threads.unlock(l)
                        end
                    end

                end
            end
        end
    end
    return A
end
