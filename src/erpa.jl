function build_M_ERPA(nbf5, A)
    M = zeros(nbf5^2, nbf5^2)
    Threads.@threads for s = 1:nbf5
        Threads.@threads for r = (s+1):nbf5
            i = Int64((2 * nbf5 * s - s^2 - s) / 2 + r - nbf5)
            j = 0
            for q = 1:nbf5
                for p = (q+1):nbf5
                    j += 1
                    M[i, j] = A[r, s, p, q]
                end
            end
            for q = 1:nbf5
                for p = (q+1):nbf5
                    j += 1
                    M[i, j] = A[r, s, q, p]
                end
            end
            for p = 1:nbf5
                j += 1
                M[i, j] = A[r, s, p, p]
            end
        end
    end
    Threads.@threads for s = 1:nbf5
        Threads.@threads for r = (s+1):nbf5
            i = Int64(nbf5 * (nbf5 - 1) / 2 + (2 * nbf5 * s - s^2 - s) / 2 + r - nbf5)
            j = 0
            for q = 1:nbf5
                for p = (q+1):nbf5
                    j += 1
                    M[i, j] = A[r, s, q, p]
                end
            end
            for q = 1:nbf5
                for p = (q+1):nbf5
                    j += 1
                    M[i, j] = A[r, s, p, q]
                end
            end
            for p = 1:nbf5
                j += 1
                M[i, j] = A[r, s, p, p]
            end
        end
    end
    Threads.@threads for r = 1:nbf5
        i = Int64(nbf5 * (nbf5 - 1) + r)
        j = 0
        for q = 1:nbf5
            for p = (q+1):nbf5
                j += 1
                M[i, j] = A[r, r, p, q]
            end
        end
        for q = 1:nbf5
            for p = (q+1):nbf5
                j += 1
                M[i, j] = A[r, r, q, p]
            end
        end
        for p = 1:nbf5
            j += 1
            M[i, j] = A[r, r, p, p]
        end
    end
    return M
end

function build_dN_ERPA(nbf5, n)
    dN = zeros(Int64(nbf5 * (nbf5 - 1) / 2))
    Threads.@threads for s = 1:nbf5
        Threads.@threads for r = (s+1):nbf5
            i = Int64((2 * nbf5 * s - s^2 - s) / 2 + r - nbf5)
            dN[i] = +(n[s] - n[r])
        end
    end
    return dN
end

function build_M_ERPA2(nbf5, A, c)
    M = zeros(nbf5^2, nbf5^2)
    Threads.@threads for s = 1:nbf5
        Threads.@threads for r = (s+1):nbf5
            i = Int64((2 * nbf5 * s - s^2 - s) / 2 + r - nbf5)
            j = 0
            for q = 1:nbf5
                for p = (q+1):nbf5
                    j += 1
                    M[i, j] = A[r, s, p, q]
                end
            end
            for q = 1:nbf5
                for p = (q+1):nbf5
                    j += 1
                    M[i, j] = A[r, s, q, p]
                end
            end
            for p = 1:nbf5
                j += 1
                M[i, j] = A[r, s, p, p] * 1 / 2 * (c[s] / (c[p] * (c[r] + c[s])))
            end
        end
    end
    Threads.@threads for s = 1:nbf5
        Threads.@threads for r = (s+1):nbf5
            i = Int64(nbf5 * (nbf5 - 1) / 2 + (2 * nbf5 * s - s^2 - s) / 2 + r - nbf5)
            j = 0
            for q = 1:nbf5
                for p = (q+1):nbf5
                    j += 1
                    M[i, j] = A[r, s, q, p]
                end
            end
            for q = 1:nbf5
                for p = (q+1):nbf5
                    j += 1
                    M[i, j] = A[r, s, p, q]
                end
            end
            for p = 1:nbf5
                j += 1
                M[i, j] = A[r, s, p, p] * 1 / 2 * (c[r] / (c[p] * (c[r] + c[s])))
            end
        end
    end
    Threads.@threads for r = 1:nbf5
        i = Int64(nbf5 * (nbf5 - 1) + r)
        j = 0
        for q = 1:nbf5
            for p = (q+1):nbf5
                j += 1
                M[i, j] = A[r, r, p, q] * (1 / c[r])
            end
        end
        for q = 1:nbf5
            for p = (q+1):nbf5
                j += 1
                M[i, j] = A[r, r, q, p] * (1 / c[r])
            end
        end
        for p = 1:nbf5
            j += 1
            M[i, j] = A[r, r, p, p] * (1 / (4 * c[p] * c[r]))
        end
    end
    return M
end

function build_A_from_D(h, n_nbf5, I_MO, pp)

    A = zeros(pp.nbf5, pp.nbf5, pp.nbf5, pp.nbf5)
    Id = 1.0 * Matrix(I, pp.nbf5, pp.nbf5)

    @tullio A[p, s, p, q] += h[s, q] * (n_nbf5[p] - n_nbf5[s])
    @tullio A[r, q, p, q] += h[p, r] * (n_nbf5[q] - n_nbf5[r])

    Daa, Dab = compute_2RDM(pp, n_nbf5)

    @tullio A[r, s, p, q] += I_MO[s, q, t, u] * (Daa[p, u, r, t] + Dab[p, u, r, t])
    @tullio A[r, s, p, q] += I_MO[s, u, t, q] * (Dab[p, u, t, r] - Daa[p, u, r, t])
    @tullio A[r, s, p, q] += I_MO[u, t, p, r] * (Daa[s, t, q, u] + Dab[s, t, q, u])
    @tullio A[r, s, p, q] += I_MO[u, r, p, t] * (Dab[s, t, u, q] - Daa[s, t, q, u])

    ####
    @tullio A[r, s, p, q] += I_MO[p, t, s, u] * (Daa[t, u, r, q] - Dab[u, t, r, q])
    @tullio A[r, s, p, q] += I_MO[t, q, u, r] * (Daa[s, p, t, u] - Dab[p, s, t, u])
    ####
    @tullio tmp[r, p] := I_MO[t, w, p, u] * Daa[w, u, r, t]
    @tullio A[r, s, p, q] += Id[s, q] * tmp[r, p]
    @tullio tmp[r, p] := I_MO[t, w, p, u] * Dab[u, w, r, t]
    @tullio A[r, s, p, q] += -Id[s, q] * tmp[r, p]
    @tullio tmp[s, q] := I_MO[t, w, u, q] * Daa[s, w, t, u]
    @tullio A[r, s, p, q] += Id[p, r] * tmp[s, q]
    @tullio tmp[s, q] := I_MO[t, w, u, q] * Dab[w, s, t, u]
    @tullio A[r, s, p, q] += -Id[p, r] * tmp[s, q]

    return A

end

function build_A_from_pnof(n, C, H, I_AO, pp)


    n_nbf5 = view(n, 1:pp.nbf5)
    C_nbf5 = view(C, 1:pp.nbf, 1:pp.nbf5)
    @tullio h_nbf5[m, j] := H[m, n] * C_nbf5[n, j]
    @tullio h[i, j] := C_nbf5[m, i] * h_nbf5[m, j]

    I_MO = compute_eris_full(I_AO, C, pp.nbf5)

    A = zeros(pp.nbf5, pp.nbf5, pp.nbf5, pp.nbf5)
    Id = 1.0 * Matrix(I, pp.nbf5, pp.nbf5)

    @tullio A[p, s, p, q] += h[s, q] * (n_nbf5[p] - n_nbf5[s])
    @tullio A[r, q, p, q] += h[p, r] * (n_nbf5[q] - n_nbf5[r])

    ######

    inter = n .* n'
    intra = zeros(pp.nbf5, pp.nbf5)

    # Intrapair Electron Correlation
    for l = 1:pp.ndoc
        ldx = pp.no1 + l
        # inicio y fin de los orbitales acoplados a los fuertemente ocupados
        ll = pp.no1 + pp.ndns + (pp.ndoc - l) + 1
        ul = ll + pp.ndoc * (pp.ncwo - 1)

        inter[ldx, ldx] = 0
        inter[ldx, ll:pp.ndoc:ul] .= 0
        inter[ll:pp.ndoc:ul, ldx] .= 0
        inter[ll:pp.ndoc:ul, ll:pp.ndoc:ul] .= 0

        intra[ldx, ldx] = sqrt(n[ldx] * n[ldx])
        intra[ldx, ll:pp.ndoc:ul] .= -sqrt.(n[ldx] * n[ll:pp.ndoc:ul])
        intra[ll:pp.ndoc:ul, ldx] .= -sqrt.(n[ldx] * n[ll:pp.ndoc:ul])

        intra_ww = view(intra, ll:pp.ndoc:ul, ll:pp.ndoc:ul)
        n_ww = view(n, ll:pp.ndoc:ul)
        @tullio intra_ww[i, j] = sqrt(n_ww[i] * n_ww[j])
    end

    for i = (pp.nbeta+1):pp.nalpha
        inter[i, i] = 0
    end

    #@tullio Daa[p,q,r,t] :=  inter[p,q]*Id[p,r]*Id[q,t]
    #@tullio Daa[p,q,r,t] += -inter[p,q]*Id[p,t]*Id[q,r]
    #@tullio Dab[p,q,r,t] :=  inter[p,q]*Id[p,r]*Id[q,t]
    #@tullio Dab[p,q,r,t] +=  intra[p,r]*Id[p,q]*Id[r,t]

    #######################

    @tullio A[p, s, p, q] += I_MO[s, q, u, u] * inter[p, u]#*Id[p,r]*Id[u,t]#Daa[p,u,r,t] pqrt->purt
    @tullio A[r, s, p, q] += -I_MO[s, q, p, r] * inter[p, r]#*Id[p,t]*Id[u,r]#Daa[p,u,r,t] pqrt->purt
    @tullio A[p, s, p, q] += I_MO[s, q, u, u] * inter[p, u]#*Id[p,r]*Id[u,t]#Dab[p,u,r,t]
    @tullio A[r, s, p, q] += I_MO[s, q, r, p] * intra[p, r]#*Id[p,u]*Id[r,t]#Dab[p,u,r,t]
    @tullio A[r, s, p, q] += I_MO[s, r, p, q] * inter[p, r]#*Id[p,t]*Id[u,r]#Dab[p,u,t,r]
    @tullio A[r, s, p, q] += I_MO[s, p, r, q] * intra[p, r]#*Id[p,u]*Id[t,r]#Dab[p,u,t,r]
    @tullio A[p, s, p, q] += -I_MO[s, u, u, q] * inter[p, u]#*Id[p,r]*Id[u,t]#Daa[p,u,r,t] pqrt->purt
    @tullio A[r, s, p, q] += I_MO[s, r, p, q] * inter[p, r]#*Id[p,t]*Id[u,r]#Daa[p,u,r,t] pqrt->purt
    @tullio A[r, q, p, q] += I_MO[u, u, p, r] * inter[q, u]#*Id[s,q]*Id[t,u]#Daa[s,t,q,u] pqrt->stqu
    @tullio A[r, s, p, q] += -I_MO[s, q, p, r] * inter[s, q]#*Id[s,u]*Id[t,q]#Daa[s,t,q,u] pqrt->stqu
    @tullio A[r, q, p, q] += I_MO[u, u, p, r] * inter[q, u]#*Id[s,q]*Id[t,u]#Dab[s,t,q,u]
    @tullio A[r, s, p, q] += I_MO[q, s, p, r] * intra[s, q]#*Id[s,t]*Id[q,u]#Dab[s,t,q,u]
    @tullio A[r, s, p, q] += I_MO[s, r, p, q] * inter[s, q]#*Id[s,u]*Id[t,q]#Dab[s,t,u,q]
    @tullio A[r, s, p, q] += I_MO[q, r, p, s] * intra[s, q]#*Id[s,t]*Id[u,q]#Dab[s,t,u,q]
    @tullio A[r, q, p, q] += -I_MO[u, r, p, u] * inter[q, u]#*Id[s,q]*Id[t,u]#Daa[s,t,q,u] pqrt->stqu
    @tullio A[r, s, p, q] += I_MO[s, r, p, q] * inter[s, q]#*Id[s,u]*Id[t,q]#Daa[s,t,q,u] pqrt->stqu

    ####
    @tullio A[r, s, p, q] += I_MO[p, r, s, q] * inter[r, q]#*Id[t,r]*Id[u,q]#Daa[t,u,r,q] pqrt->turq
    @tullio A[r, s, p, q] += -I_MO[p, q, s, r] * inter[q, r]#*Id[t,q]*Id[u,r]#Daa[t,u,r,q] pqrt->turq
    @tullio A[r, s, p, q] += -I_MO[p, q, s, r] * inter[r, q]#*Id[u,r]*Id[t,q]#Dab[u,t,r,q]
    @tullio A[q, s, p, q] += -I_MO[p, u, s, u] * intra[q, u]#*Id[u,t]*Id[r,q]#Dab[u,t,r,q]
    @tullio A[r, s, p, q] += I_MO[s, q, p, r] * inter[s, p]#*Id[s,t]*Id[p,u]#Daa[s,p,t,u] pqrt->sptu
    @tullio A[r, s, p, q] += -I_MO[p, q, s, r] * inter[s, p]#*Id[s,u]*Id[p,t]#Daa[s,p,t,u] pqrt->sptu
    @tullio A[r, s, p, q] += -I_MO[p, q, s, r] * inter[p, s]#*Id[p,t]*Id[s,u]#Dab[p,s,t,u]
    @tullio A[r, p, p, q] += -I_MO[u, q, u, r] * intra[p, u]#*Id[p,s]*Id[t,u]#Dab[p,s,t,u]
    ####
    @tullio tmp[r, p] := I_MO[u, r, p, u] * inter[r, u]#*Id[w,r]*Id[u,t]#Daa[w,u,r,t] pqrt->wurt
    @tullio tmp[r, p] += -I_MO[u, u, p, r] * inter[u, r]#*Id[w,t]*Id[u,r]#Daa[w,u,r,t] pqrt->wurt
    @tullio A[r, s, p, q] += Id[s, q] * tmp[r, p]
    @tullio tmp[r, p] := I_MO[p, r, u, u] * inter[r, u]#*Id[u,r]*Id[w,t]#Dab[u,w,r,t]
    @tullio tmp[r, p] += I_MO[r, u, p, u] * intra[r, u]#*Id[u,w]*Id[r,t]#Dab[u,w,r,t]
    @tullio A[r, s, p, q] += -Id[s, q] * tmp[r, p]
    @tullio tmp[s, q] := I_MO[s, u, u, q] * inter[s, u]#*Id[s,t]*Id[w,u]#Daa[s,w,t,u] pqrt->swtu
    @tullio tmp[s, q] += -I_MO[u, u, s, q] * inter[s, u]#*Id[s,u]*Id[w,t]#Daa[s,w,t,u] pqrt->swtu
    @tullio A[r, s, p, q] += Id[p, r] * tmp[s, q]
    @tullio tmp[s, q] := I_MO[u, u, s, q] * inter[s, u]#*Id[w,t]*Id[s,u]#Dab[w,s,t,u]
    @tullio tmp[s, q] += I_MO[u, s, u, q] * intra[s, u]#*Id[w,s]*Id[t,u]#Dab[w,s,t,u]
    @tullio A[r, s, p, q] += -Id[p, r] * tmp[s, q]

    ######################

    if (pp.ipnof == 7 || pp.ipnof == 8)

        fi = n .* (1 .- n)
        fi[fi .<= 0] .= 0
        if (pp.ipnof == 8 && pp.ista == 2)
            fi = 0.9 * sqrt.(fi)
        else
            fi = sqrt.(fi)
        end

        Pi_s = fi .* fi'
        # Intrapair Electron Correlation
        for l = 1:pp.ndoc
            ldx = pp.no1 + l
            # inicio y fin de los orbitales acoplados a los fuertemente ocupados
            ll = pp.no1 + pp.ndns + (pp.ndoc - l) + 1
            ul = ll + pp.ndoc * (pp.ncwo - 1)

            Pi_s[ldx, ldx] = 0
            Pi_s[ldx, ll:pp.ndoc:ul] .= 0
            Pi_s[ll:pp.ndoc:ul, ldx] .= 0
            Pi_s[ll:pp.ndoc:ul, ll:pp.ndoc:ul] .= 0
        end
        for i = (pp.nbeta+1):pp.nalpha
            Pi_s[i, i] = 0
        end

        inter2 = 0 * Pi_s
        inter2[(pp.nbeta+1):pp.nalpha, (pp.nbeta+1):pp.nalpha] =
            Pi_s[(pp.nbeta+1):pp.nalpha, (pp.nbeta+1):pp.nalpha]
        Pi_s[(pp.nbeta+1):pp.nalpha, (pp.nbeta+1):pp.nalpha] .= 0

        #@tullio Dab[p,q,r,t] += -inter2[p,q]*Id[p,t]*Id[q,r]

        @tullio A[r, s, p, q] += -I_MO[s, q, p, r] * inter2[p, r]#*Id[p,t]*Id[u,r]#Dab[p,u,r,t]
        @tullio A[p, s, p, q] += -I_MO[s, u, u, q] * inter2[p, u]#*Id[p,r]*Id[u,t]#Dab[p,u,t,r]
        @tullio A[r, s, p, q] += -I_MO[s, q, p, r] * inter2[s, q]#*Id[s,u]*Id[t,q]#Dab[s,t,q,u]
        @tullio A[r, q, p, q] += -I_MO[u, r, p, u] * inter2[q, u]#*Id[s,q]*Id[t,u]#Dab[s,t,u,q]

        #####
        @tullio A[r, s, p, q] += I_MO[p, r, s, q] * inter2[q, r]#*Id[u,q]*Id[t,r]#Dab[u,t,r,q]
        @tullio A[r, s, p, q] += I_MO[s, q, p, r] * inter2[p, s]#*Id[p,u]*Id[s,t]#Dab[p,s,t,u]
        #####
        @tullio tmp[r, p] := I_MO[u, r, p, u] * inter2[r, u]#*Id[u,t]*Id[w,r]#Dab[u,w,r,t]
        @tullio A[r, s, p, q] += Id[s, q] * tmp[r, p]
        @tullio tmp[s, q] := I_MO[s, u, u, q] * inter2[s, u]#*Id[w,u]*Id[s,t]#Dab[w,s,t,u]
        @tullio A[r, s, p, q] += Id[p, r] * tmp[s, q]

        if (pp.ipnof == 8 && pp.ista==0)
            Pi_s[1:pp.nbeta, 1:pp.nbeta] .= 0
            Pi_s[1:pp.nbeta, (pp.nbeta+1):pp.nalpha] *= 0.5
            Pi_s[(pp.nbeta+1):pp.nalpha, 1:pp.nbeta] *= 0.5
        end

        #@tullio Dab[p,q,r,t] += -Pi_s[p,r]*Id[p,q]*Id[r,t]

        @tullio A[r, s, p, q] += -I_MO[s, q, p, r] * Pi_s[p, r]#*Id[p,u]*Id[r,t]#Dab[p,u,r,t]
        @tullio A[r, s, p, q] += -I_MO[s, p, r, q] * Pi_s[p, r]#*Id[p,u]*Id[t,r]#Dab[p,u,t,r]
        @tullio A[r, s, p, q] += -I_MO[s, q, p, r] * Pi_s[s, q]#*Id[s,t]*Id[q,u]#Dab[s,t,q,u]
        @tullio A[r, s, p, q] += -I_MO[q, r, p, s] * Pi_s[s, q]#*Id[s,t]*Id[u,q]#Dab[s,t,u,q]
        ####
        @tullio A[q, s, p, q] += I_MO[p, u, s, u] * Pi_s[q, u]#*Id[u,t]*Id[r,q]#Dab[u,t,r,q]
        @tullio A[r, p, p, q] += I_MO[q, u, r, u] * Pi_s[p, u]#*Id[p,s]*Id[t,u]#Dab[p,s,t,u]
        ####
        @tullio tmp[r, p] := I_MO[r, u, p, u] * Pi_s[r, u]#*Id[u,w]*Id[r,t]#Dab[u,w,r,t]
        @tullio A[r, s, p, q] += Id[s, q] * tmp[r, p]
        @tullio tmp[s, q] := I_MO[s, u, q, u] * Pi_s[s, u]#*Id[w,s]*Id[t,u]#Dab[w,s,t,u]
        @tullio A[r, s, p, q] += Id[p, r] * tmp[s, q]

        if (pp.ipnof == 8)

            h_cut = pp.h_cut
            n_d = zeros(size(n)[1])

            for i = 1:pp.ndoc
                idx = pp.no1 + i
                # inicio y fin de los orbitales acoplados a los fuertemente ocupados
                ll = pp.no1 + pp.ndns + (pp.ndoc - i) + 1
                ul = ll + pp.ndoc * (pp.ncwo - 1)

                h = 1.0 - n[idx]
                coc = h / h_cut
                arg = -coc^2
                F = exp(arg)  # ! Hd/Hole
                n_d[idx] = n[idx] * F
                n_d[ll:pp.ndoc:ul] = n[ll:pp.ndoc:ul] * F  # ROd = RO*Hd/Hole
            end

            n_d12 = sqrt.(n_d)

            inter = n_d12 .* n_d12' - n_d .* n_d'
            inter2 = n_d12 .* n_d12' + n_d .* n_d'
            # Intrapair Electron Correlation
            for l = 1:pp.ndoc
                ldx = pp.no1 + l
                # inicio y fin de los orbitales acoplados a los fuertemente ocupados
                ll = pp.no1 + pp.ndns + (pp.ndoc - l) + 1
                ul = ll + pp.ndoc * (pp.ncwo - 1)

                inter[ldx, ldx] = 0
                inter[ldx, ll:pp.ndoc:ul] .= 0
                inter[ll:pp.ndoc:ul, ldx] .= 0
                inter[ll:pp.ndoc:ul, ll:pp.ndoc:ul] .= 0
                inter2[ldx, ldx] = 0
                inter2[ldx, ll:pp.ndoc:ul] .= 0
                inter2[ll:pp.ndoc:ul, ldx] .= 0
                inter2[ll:pp.ndoc:ul, ll:pp.ndoc:ul] .= 0
            end

            inter[(pp.nbeta+1):end, (pp.nbeta+1):end] .= 0
            inter[1:pp.nalpha, 1:pp.nalpha] .= 0
            inter2[1:pp.nalpha, :] .= 0
            inter2[:, 1:pp.nalpha] .= 0

            Pi_d = inter - inter2

            #@tullio Dab[p,q,r,t] += -Pi_d[p,r]*Id[p,q]*Id[r,t]

            @tullio A[r, s, p, q] += -I_MO[r, p, s, q] * Pi_d[p, r]#*Id[p,u]*Id[r,t]#Dab[p,u,r,t]
            @tullio A[r, s, p, q] += -I_MO[r, q, s, p] * Pi_d[p, r]#*Id[p,u]*Id[t,r]#Dab[p,u,t,r]
            @tullio A[r, s, p, q] += -I_MO[r, p, s, q] * Pi_d[s, q]#*Id[s,t]*Id[q,u]#Dab[s,t,q,u]
            @tullio A[r, s, p, q] += -I_MO[r, q, s, p] * Pi_d[s, q]#*Id[s,t]*Id[u,q]#Dab[s,t,u,q]
            ####
            @tullio A[q, s, p, q] += I_MO[s, u, p, u] * Pi_d[q, u]#*Id[u,t]*Id[r,q]#Dab[u,t,r,q]
            @tullio A[r, p, p, q] += I_MO[r, u, q, u] * Pi_d[p, u]#*Id[p,s]*Id[t,u]#Dab[p,s,t,u]
            ####
            @tullio tmp[r, p] := I_MO[r, u, p, u] * Pi_d[r, u]#*Id[u,w]*Id[r,t]#Dab[u,w,r,t]
            @tullio A[r, s, p, q] += Id[s, q] * tmp[r, p]
            @tullio tmp[s, q] := I_MO[s, u, q, u] * Pi_d[s, u]#*Id[w,s]*Id[t,u]#Dab[w,s,t,u]
            @tullio A[r, s, p, q] += Id[p, r] * tmp[s, q]
        end

    end

    #########################

    #@tullio A[r,s,p,q] +=  I_MO[s,q,t,u] * Daa[p,u,r,t]
    #@tullio A[r,s,p,q] +=  I_MO[s,q,t,u] * Dab[p,u,r,t]
    #@tullio A[r,s,p,q] +=  I_MO[s,u,t,q] * Dab[p,u,t,r]
    #@tullio A[r,s,p,q] += -I_MO[s,u,t,q] * Daa[p,u,r,t]
    #@tullio A[r,s,p,q] +=  I_MO[u,t,p,r] * Daa[s,t,q,u]
    #@tullio A[r,s,p,q] +=  I_MO[u,t,p,r] * Dab[s,t,q,u]
    #@tullio A[r,s,p,q] +=  I_MO[u,r,p,t] * Dab[s,t,u,q]
    #@tullio A[r,s,p,q] += -I_MO[u,r,p,t] * Daa[s,t,q,u]

    #####
    #@tullio A[r,s,p,q] +=  I_MO[p,t,s,u] * Daa[t,u,r,q]
    #@tullio A[r,s,p,q] += -I_MO[p,t,s,u] * Dab[u,t,r,q]
    #@tullio A[r,s,p,q] +=  I_MO[t,q,u,r] * Daa[s,p,t,u]
    #@tullio A[r,s,p,q] += -I_MO[t,q,u,r] * Dab[p,s,t,u]
    #####
    #@tullio tmp[r,p] := I_MO[t,w,p,u] * Daa[w,u,r,t]
    #@tullio A[r,s,p,q] +=  Id[s,q]*tmp[r,p]
    #@tullio tmp[r,p] := I_MO[t,w,p,u] * Dab[u,w,r,t]
    #@tullio A[r,s,p,q] += -Id[s,q]*tmp[r,p]
    #@tullio tmp[s,q] :=  I_MO[t,w,u,q] * Daa[s,w,t,u]
    #@tullio A[r,s,p,q] +=  Id[p,r]*tmp[s,q]
    #@tullio tmp[s,q] :=  I_MO[t,w,u,q] * Dab[w,s,t,u]
    #@tullio A[r,s,p,q] += -Id[p,r]*tmp[s,q]

    #########################

    I_MO = nothing
    GC.gc()

    return A

end

function _erpa_impl(n, C, H, I_AO, E_nuc, E_elec, pp)

    println("\n---------------")
    println(" ERPA Analysis")
    println("---------------\n")
    flush(stdout)

    tol_dn = 10^-3

    println("Building A")
    flush(stdout)

    A = build_A_from_pnof(n, C, H, I_AO, pp)
    GC.gc()

    println("Building M")
    flush(stdout)

    M = build_M_ERPA(pp.nbf5, A)
    dN = build_dN_ERPA(pp.nbf5, n)

    v = zeros(pp.nbf5 * (pp.nbf5 - 1))
    v[1:Int64(pp.nbf5*(pp.nbf5-1)/2)] .= dN
    v[Int64(pp.nbf5*(pp.nbf5-1)/2+1):Int64(pp.nbf5*(pp.nbf5-1))] .= -dN

    A = nothing
    GC.gc()

    println("Sorting M")
    flush(stdout)

    sort_idx = sortperm(abs.(dN), rev = true)
    idx = length(dN)
    for (count, i) in enumerate(sort_idx)
        if (abs(dN[i]) < tol_dn)
            idx = count - 1
            break
        end
    end

    significant = sort_idx[1:idx]
    no_significant = sort_idx[(idx+1):end]
    empt = collect((pp.nbf5*(pp.nbf5-1)+1):(pp.nbf5^2))

    new_idx = vcat(significant, length(dN) .+ significant)
    new_idx = vcat(new_idx, no_significant)
    new_idx = vcat(new_idx, length(dN) .+ no_significant)
    v = v[new_idx]

    new_idx = vcat(significant, length(dN) .+ significant)
    new_idx = vcat(new_idx, empt)
    new_idx = vcat(new_idx, no_significant)
    new_idx = vcat(new_idx, length(dN) .+ no_significant)
    M_sorted = @view M[new_idx, new_idx]

    dim = 2 * length(significant)

    @printf(
        "M_ERPA Orig dim: %i New dim: %i Elements below tol_dN: %i \n",
        (pp.nbf5) * (pp.nbf5 - 1),
        dim,
        2 * length(no_significant)
    )
    flush(stdout)

    ######## ERPA0 ########

    dd = Int64(dim / 2)
    AA = @view M_sorted[1:dd, 1:dd]
    BB = @view M_sorted[1:dd, (dd+1):(2*dd)]

    ApB = AA .+ BB
    AmB = AA .- BB
    GC.gc()

    dN = @view v[1:dd] #Diagonal(v[1:dd])
    dNm1 = 1 ./ dN #inv(dN)

    maxApBsym = maximum(abs.(ApB .- ApB'))
    maxAmBsym = maximum(abs.(AmB .- AmB'))
    @printf("Max diff ApB %3.1e and Max AmB %3.1e\n", maxApBsym, maxAmBsym)
    println()
    flush(stdout)

    @tullio dNm1ApBdNm1[i, j] := dNm1[i] * ApB[i, j] * dNm1[j]
    @tullio MM[i, k] := dNm1ApBdNm1[i, j] * AmB[j, k]
    dNm1ApBdNm1 = nothing
    GC.gc()
    vals = eigvals!(MM)
    MM = nothing
    GC.gc()

    vals = real.(vals)
    vals_neg = vals[vals .<= 0.00]
    vals_pos = vals[vals .> 0.00]
    vals = sqrt.(vals_pos)

    n_neg_vals = size(vals_neg)[1]
    vals = vals * 27.2114

    @printf("  Excitation energies ERPA0/PNOF%i (eV)\n", pp.ipnof)
    println("  ===================================")
    for i = 1:min(10, size(vals)[1])
        @printf("    Exc. en. %2i: %6.3f\n", i, vals[i])
    end
    @printf("  Number of negative eigenvalues: %i\n", n_neg_vals)
    println()
    flush(stdout)

    ######## ERPA  ########

    CC = @view M_sorted[1:dd, (2*dd+1):(2*dd+pp.nbf5)]
    EE = @view M_sorted[(2*dd+1):(2*dd+pp.nbf5), 1:dd]
    FF = @view M_sorted[(2*dd+1):(2*dd+pp.nbf5), (2*dd+1):(2*dd+pp.nbf5)]
    GC.gc()

    FFm1 = pinv(FF)
    FF = nothing
    GC.gc()

    CCFFm1 = CC * FFm1
    FFm1 = nothing
    CC = nothing
    GC.gc()
    tmpMat = 2 * CCFFm1 * EE
    EE = nothing
    M_sorted = nothing
    M = nothing
    CCFFm1 = nothing
    GC.gc()

    @tullio dNm1ApBdNm1[i, j] := dNm1[i] * (ApB[i, j] - tmpMat[i, j]) * dNm1[j]
    ApB = nothing
    tmpMat = nothing
    GC.gc()
    @tullio MM[i, k] := dNm1ApBdNm1[i, j] * AmB[j, k]
    AmB = nothing
    dNm1ApBdNm1 = nothing
    GC.gc()
    vals = eigvals!(MM)
    MM = nothing
    GC.gc()

    vals = real.(vals)
    vals_neg = vals[vals .<= 0.00]
    vals_pos = vals[vals .> 0.00]
    vals = sqrt.(vals_pos)

    n_neg_vals = size(vals_neg)[1]
    vals = vals * 27.2114

    @printf("  Excitation energies ERPA/PNOF%i (eV)\n", pp.ipnof)
    println("  ===================================")
    for i = 1:min(10, size(vals)[1])
        @printf("    Exc. en. %2i: %6.3f\n", i, vals[i])
    end
    @printf("  Number of negative eigenvalues: %i\n", n_neg_vals)
    println()
    flush(stdout)

    ######## ERPA2 ########
    n_nbf5 = view(n, 1:pp.nbf5)
    c = sqrt.(n_nbf5)
    c[(pp.no1+pp.ndns+1):end] *= -1

    GC.gc()

    println("Building A")
    flush(stdout)
    A = build_A_from_pnof(n, C, H, I_AO, pp)
    GC.gc()

    M = build_M_ERPA2(pp.nbf5, A, c)
    dN = build_dN_ERPA(pp.nbf5, n)

    v = zeros(pp.nbf5^2)
    v[1:Int64(pp.nbf5*(pp.nbf5-1)/2)] .= dN
    v[Int64(pp.nbf5*(pp.nbf5-1)/2+1):Int64(pp.nbf5*(pp.nbf5-1))] .= -dN
    v[Int64(pp.nbf5*(pp.nbf5-1)+1):end] .= 1

    A = nothing
    GC.gc()

    #sort_idx = sortperm(abs.(dN),rev=true)
    #idx = length(dN)
    #for (count,i) in enumerate(sort_idx)
    #    if(abs(dN[i]) < tol_dn)
    #        idx = count-1
    #        break
    #    end
    #end

    #significant = sort_idx[1:idx]
    #no_significant = sort_idx[idx+1:end]
    #empt = collect(pp.nbf5*(pp.nbf5-1)+1:pp.nbf5^2)

    new_idx = vcat(significant, length(dN) .+ significant)
    new_idx = vcat(new_idx, empt)
    new_idx = vcat(new_idx, no_significant)
    new_idx = vcat(new_idx, length(dN) .+ no_significant)
    v = v[new_idx]
    M_sorted = @view M[new_idx, new_idx]

    dim = 2 * length(significant) + length(empt)

    M_ERPA2 = M_sorted[1:dim, 1:dim]
    M_sorted = nothing
    M = nothing
    GC.gc()

    for i = 1:dim
        M_ERPA2[i, :] = M_ERPA2[i, :] ./ v[i]
    end

    vals = eigvals!(M_ERPA2)
    M_ERPA2 = nothing
    GC.gc()

    vals_real = real.(vals)
    vals_complex = imag.(vals)
    n_complex_vals = size(vals_complex[abs.(vals_complex) .>= 1e-7])[1]
    vals_real = vals_real[abs.(vals_complex) .< 1e-7]
    vals = vals_real[vals_real .> 0.04]
    vals = vals * 27.2114

    @printf("  Excitation energies ERPA2/PNOF%i (eV)\n", pp.ipnof)
    println("  ===================================")
    for i = 1:min(10, size(vals)[1])
        @printf("    Exc. en. %2i: %6.3f\n", i, vals[i])
    end
    @printf("  Number of complex eigenvalues: %i\n", n_complex_vals)
    println()
    flush(stdout)

end
