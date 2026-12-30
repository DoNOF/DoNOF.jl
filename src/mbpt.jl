function _transform_ri_integrals(C, b_mnl)
    @tullio tmp[p, n, l] := C[m, p] * b_mnl[m, n, l]
    @tullio transformed[p, q, l] := C[n, q] * tmp[p, n, l]
    return transformed
end

function _transform_full_integrals(C, I)
    @tullio tmp[p, n, s, l] := C[m, p] * I[m, n, s, l]
    @tullio tmp2[p, q, s, l] := C[n, q] * tmp[p, n, s, l]
    @tullio tmp3[p, q, r, l] := C[s, r] * tmp2[p, q, s, l]
    @tullio transformed[p, q, r, t] := C[l, t] * tmp3[p, q, r, l]
    return transformed
end

function _mbpt_impl(n, C, H, I, b_mnl, E_nuc, E_elec, p, Dipole=nothing)
    return _mbpt_full_impl(n, C, H, I, b_mnl, E_nuc, E_elec, p, Dipole)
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

function _canonicalize_fock(F_MO, nalpha)
    nbf = size(F_MO, 1)
    eig = zeros(nbf)
    U = zeros(nbf, nbf)

    if nalpha > 0
        eo, Uo = eigen(Symmetric(F_MO[1:nalpha, 1:nalpha]))
        eig[1:nalpha] = eo
        U[1:nalpha, 1:nalpha] = Uo
    end
    if nalpha < nbf
        ev, Uv = eigen(Symmetric(F_MO[(nalpha+1):nbf, (nalpha+1):nbf]))
        eig[(nalpha+1):nbf] = ev
        U[(nalpha+1):nbf, (nalpha+1):nbf] = Uv
    end
    return eig, U
end

function _mbpt_subspaces(no1, ndoc, nsoc, ndns, ncwo, nbf5, nbf)
    """Label orbitals by pair; orbitals outside the active space receive -1."""
    subspaces = zeros(nbf)
    for i = 1:no1
        subspaces[i] = i
    end
    for i = 1:ndoc
        subspaces[no1+i] = no1 + i
        ll = no1 + ndns + (ndoc - i) + 1
        ul = ll + ndoc * (ncwo - 1)
        subspaces[ll:ndoc:ul] .= no1 + i
    end
    for i = 1:nsoc
        subspaces[no1+ndoc+i] = no1 + ndoc + i
    end
    subspaces[(nbf5+1):end] .= -1
    return subspaces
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

    subspaces = _mbpt_subspaces(no1, ndoc, nsoc, ndns, ncwo, nbf5, nbf)

    for p = 1:nbf
        for q = 1:nbf
            if (p != q)
                if (subspaces[p] >= 0 && subspaces[p] == subspaces[q])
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

    subspaces = _mbpt_subspaces(no1, ndoc, nsoc, ndns, ncwo, nbf5, nbf)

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

    subspaces = _mbpt_subspaces(no1, ndoc, nsoc, ndns, ncwo, nbf5, nbf)

    @tullio pql_at_intra[p, q, l] := pql[p, q, l] * Cintra[p] * Cintra[q]
    @tullio pql_at_inter[p, q, l] := pql[p, q, l] * Cinter[p] * Cinter[q]

    return pql_at_intra, pql_at_inter
end

function mp2_eq(eig, pqrt, pqrt_at, nbeta, nalpha, nbf)
    EcMP2 = 0.0
    for a = (nalpha+1):nbf, b = (nalpha+1):nbf, i = 1:nalpha, j = 1:nalpha
        if i > nbeta && j > nbeta
            i == j && continue
            weight = 0.25
        elseif i > nbeta || j > nbeta
            weight = 0.5
        else
            weight = 1.0
        end
        denominator = eig[i] + eig[j] - eig[a] - eig[b]
        if abs(denominator) < 1e-12
            throw(ArgumentError("Zero denominator in the MP2 energy expression"))
        end
        EcMP2 += weight * pqrt[i, a, j, b] *
            (2 * pqrt_at[i, a, j, b] - pqrt_at[i, b, j, a]) / denominator
    end
    return EcMP2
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
    subspaces = _mbpt_subspaces(no1, ndoc, nsoc, ndns, ncwo, nbf5, nbf)
    EcMP2 = 0.0
    for i = 1:nalpha, j = 1:nalpha, a = (nalpha+1):nbf, b = (nalpha+1):nbf
        if i > nbeta && j > nbeta
            i == j && continue
            weight = 0.25
        elseif i > nbeta || j > nbeta
            weight = 0.5
        else
            weight = 1.0
        end
        denominator = eig[i] + eig[j] - eig[a] - eig[b]
        if abs(denominator) < 1e-12
            throw(ArgumentError("Zero denominator in the MP2 energy expression"))
        end

        intra = (
            subspaces[i] == subspaces[a] && subspaces[i] == subspaces[b] &&
            subspaces[i] == subspaces[j] && subspaces[i] != -1
        )
        full = 0.0
        direct_at = 0.0
        exchange_at = 0.0
        for R = 1:nbfaux
            full += pql[i, a, R] * pql[j, b, R]
            if intra
                direct_at += pql_at_intra[i, a, R] * pql_at_intra[j, b, R]
                exchange_at += pql_at_intra[i, b, R] * pql_at_intra[j, a, R]
            else
                direct_at += pql_at_inter[i, a, R] * pql_at_inter[j, b, R]
                exchange_at += pql_at_inter[i, b, R] * pql_at_inter[j, a, R]
            end
        end
        EcMP2 += weight * full * (2 * direct_at - exchange_at) / denominator
    end
    return EcMP2
end

function ECorrNonDyn(n, C, H, I, b_mnl, p)

    fi = 2 .* n .* (1 .- n)
    CK12nd = fi .* fi'

    if p.ipnof == 8
        CK12nd[(p.no1+1):p.nbeta, (p.no1+1):p.nbeta] .= 0.0
        if p.nsoc > 0
            CK12nd[(p.no1+1):p.nbeta, (p.nbeta+1):p.nalpha] .*= 0.5
            CK12nd[(p.nbeta+1):p.nalpha, (p.no1+1):p.nbeta] .*= 0.5
        end
    end

    beta = sqrt.((1 .- abs.(1 .- 2 .* n)) .* n)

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
    ECndHF =
        -dot(
            diag(CK12nd[(p.nbeta+1):p.nalpha, (p.nbeta+1):p.nalpha]),
            diag(K_MO[(p.nbeta+1):p.nalpha, (p.nbeta+1):p.nalpha]),
        )
    CK12nd[diagind(CK12nd)] .= 0
    ECndl -= sum(CK12nd .* K_MO')

    return ECndHF, ECndl
end

include("ccsd.jl")
include("mbpt_full.jl")
