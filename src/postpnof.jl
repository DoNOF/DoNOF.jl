function mulliken_pop(bset, p, n, C, S)

    C_nbf5 = view(C, 1:p.nbf, 1:p.nbf5)

    @tullio nPS[m] := 2 * n[i] * C_nbf5[m, i] * C_nbf5[l, i] * S[l, m]

    pop = zeros(p.natoms)

    ifun = 1
    for iatom = 1:bset.natoms
        nfun = bset.basis_per_atom[iatom]
        pop[iatom] += sum(nPS[ifun:(ifun+nfun-1)])
        ifun += nfun
    end

    println("")
    println("---------------------------------")
    println("  Mulliken Population Analysis   ")
    println("---------------------------------")
    println(" Idx  Atom   Population   Charge ")
    println("---------------------------------")
    for iatom = 1:p.natoms
        symbol = Z_to_symbol(bset.atoms[iatom].Z)
        @printf(
            "%3i    %2s    %6.3f      %6.3f\n",
            iatom,
            symbol,
            pop[iatom],
            bset.atoms[iatom].Z - pop[iatom]
        )
    end

end

function lowdin_pop(bset, p, n, C, S)

    evals, evecs = eigen(S)
    for i = 1:size(evals)[1]
        if (evals[i] < 0.0)
            evals[i] = 0.0
        else
            evals[i] = sqrt(evals[i])
        end
    end
    S_12 = evecs * Diagonal(evals) * evecs'

    C_nbf5 = view(C, 1:p.nbf, 1:p.nbf5)
    @tullio tmp[s, l] := 2 * S_12[s, m] * n[i] * C_nbf5[m, i] * C_nbf5[l, i]#*Sp_12[l,s]
    @tullio S_12nPS_12[s] := tmp[s, l] * S_12[l, s]

    pop = zeros(p.natoms)

    ifun = 1
    for iatom = 1:bset.natoms
        nfun = bset.basis_per_atom[iatom]
        pop[iatom] += sum(S_12nPS_12[ifun:(ifun+nfun-1)])
        ifun += nfun
    end

    println("")
    println("---------------------------------")
    println("   Lowdin Population Analysis    ")
    println("---------------------------------")
    println(" Idx  Atom   Population   Charge ")
    println("---------------------------------")
    for iatom = 1:p.natoms
        symbol = Z_to_symbol(bset.atoms[iatom].Z)
        @printf(
            "%3i    %2s    %6.3f      %6.3f\n",
            iatom,
            symbol,
            pop[iatom],
            bset.atoms[iatom].Z - pop[iatom]
        )
    end
end

function M_diagnostic(p, n; get_value = false)

    m_vals = 2 * n

    m_diagnostic = 0

    m_vals[(p.no1+1):p.nbeta] = 2.0 .- m_vals[(p.no1+1):p.nbeta]
    if p.nbeta > 0
        m_diagnostic += maximum(m_vals[(p.no1+1):p.nbeta])
    end
    #if(p.nsoc!=0): #This is always zero
    #    m_vals[p.nbeta+1:p.nalpha] = 1.0 - m_vals[p.nbeta+1:p.nalpha]
    #    m_diagnostic += max(m_vals[p.nbeta+1:p.nalpha])

    m_vals[(p.nalpha+1):p.nbf5] = m_vals[(p.nalpha+1):p.nbf5] .- 0.0
    if p.nalpha + 1 <= p.nbf5
        m_diagnostic += maximum(m_vals[(p.nalpha+1):p.nbf5])
    end
    m_diagnostic = 0.5 * m_diagnostic

    if (get_value)
        return m_diagnostic
    end

    println("")
    println("---------------------------------")
    @printf("   M Diagnostic: %4.2f\n", m_diagnostic)
    println("---------------------------------")
    println("")

end
