# Complete NOF-MBPT post-processing. The MP2 utilities live in mbpt.jl.

@inline function _mbpt_occupation_weight(i, j, nbeta)
    if i >= nbeta && j >= nbeta
        return i == j ? 0.0 : 0.25
    elseif i >= nbeta || j >= nbeta
        return 0.5
    end
    return 1.0
end

function _build_AmB_ApB(eig, pqrt_at, nalpha, nbf)
    nvir = nbf - nalpha
    nab = nalpha * nvir
    AmB = zeros(nab, nab)
    ApB = zeros(nab, nab)
    for i = 0:(nalpha-1), a = 0:(nvir-1)
        row = i * nvir + a + 1
        for j = 0:(nalpha-1), b = 0:(nvir-1)
            col = j * nvir + b + 1
            delta = i == j && a == b ? eig[nalpha+a+1] - eig[i+1] : 0.0
            AmB[row, col] = delta
            ApB[row, col] = 4.0 * pqrt_at[i+1, nalpha+a+1, j+1, nalpha+b+1] + delta
        end
    end
    EcRPA = -0.25 * (sum(diag(ApB)) + sum(diag(AmB)))
    return EcRPA, AmB, ApB
end

function _build_XmY_XpY(L, tempm, bigomega)
    XmY = L * tempm
    XpY = L' \ tempm
    for s = 1:length(bigomega)
        root = sqrt(bigomega[s])
        XmY[:, s] ./= root
        XpY[:, s] .*= root
    end
    return XmY, XpY
end

function _td_polarizability_energy(EcRPA, bigomega)
    return EcRPA + 0.5 * sum(abs.(bigomega))
end

function _td_polarizability(EcRPA, C, Dipole, bigomega, XpY, nalpha, nbf)
    """RPA-FURCHE energy and the dipole/oscillator-strength diagnostics."""
    nab = length(bigomega)
    nvir = nbf - nalpha
    nao = size(C, 1)
    Dipole_MO = zeros(3, nbf, nbf)
    for q = 1:3, i = 1:nbf, j = 1:nbf
        Dipole_MO[q, i, j] = sum(
            C[m, i] * Dipole[m, n, q] * C[n, j] for m = 1:nao, n = 1:nao
        )
    end

    tempm = zeros(3, nab)
    for q = 1:3, k = 1:nab, i = 0:(nalpha-1), a = 0:(nvir-1)
        tempm[q, k] += sqrt(2.0) * Dipole_MO[q, i+1, nalpha+a+1] * XpY[i*nvir+a+1, k]
    end
    oscstr = [2.0 / 3.0 * sum(tempm[:, k] .^ 2) * bigomega[k] for k = 1:nab]
    EcRPA += 0.5 * sum(abs.(bigomega))

    println("TD-H (RPA) CASIDA eq. solved")
    println("N. excitation   a.u.         eV            nm      osc. strenght")
    for k = 1:nab
        if oscstr[k] > 1e-6
            @printf(
                "%10d %11.5f %11.5f %11.4f %11.6f\n",
                k - 1, bigomega[k], bigomega[k] * 27.211399,
                1239.84193 / (bigomega[k] * 27.211399), oscstr[k],
            )
        end
    end
    println()
    println("Static Polarizability:")
    println()
    staticpol = zeros(3, 3)
    for i = 1:3, j = 1:3, k = 1:nab
        staticpol[i, j] += 2.0 * tempm[i, k] * tempm[j, k] / (bigomega[k] + 1e-10)
    end
    for xyz = 1:3
        @printf("%15.5f %15.5f %15.5f\n", staticpol[xyz, 1], staticpol[xyz, 2], staticpol[xyz, 3])
    end
    println()
    @printf(
        "Trace of the static polarizability %9.5f\n",
        (staticpol[1, 1] + staticpol[2, 2] + staticpol[3, 3]) / 3,
    )
    println()
    return EcRPA
end

function _build_wmn_at(pqrt_at, XpY, nalpha, nbf)
    nvir = nbf - nalpha
    nab = size(XpY, 2)
    wmn = zeros(nbf, nbf, nab)
    for p = 1:nbf, q = 1:nbf, k = 1:nab
        value = 0.0
        for i = 0:(nalpha-1), a = 0:(nvir-1)
            value += pqrt_at[p, q, i+1, nalpha+a+1] * XpY[i*nvir+a+1, k]
        end
        wmn[p, q, k] = value
    end
    return wmn
end

function _gw_gm_eq(wmn_at, pqrt, eig, bigomega, XpY, nab, nbeta, nalpha, nbf)
    direct = 0.0
    sosex = 0.0
    nvir = nbf - nalpha
    for a = nalpha:(nbf-1), b = nalpha:(nbf-1), i = 0:(nalpha-1), j = 0:(nalpha-1)
        weight = _mbpt_occupation_weight(i, j, nbeta)
        weight == 0.0 && continue
        ell = j * nvir + (b - nalpha)
        for s = 0:(nab-1)
            denominator = eig[i+1] - eig[a+1] - bigomega[s+1] + 1e-10
            direct += weight * wmn_at[i+1, a+1, s+1] * pqrt[i+1, a+1, j+1, b+1] * XpY[ell+1, s+1] / denominator
            sosex -= weight * wmn_at[i+1, a+1, s+1] * pqrt[i+1, b+1, j+1, a+1] * XpY[ell+1, s+1] / denominator
        end
    end
    return direct, sosex
end

function _mbpt_W(i, a, j, b, eri_at, wmn_at, eig, nab, bigomega, cfreq)
    value = eri_at
    for s = 0:(nab-1)
        value += wmn_at[i+1, a+1, s+1] * wmn_at[j+1, b+1, s+1] *
                 (1.0 / (cfreq - bigomega[s+1]) - 1.0 / (cfreq + bigomega[s+1]))
    end
    return 0.5 * value
end

function _integrated_omega(i, a, j, b, eri_at, wmn_at, eig, nab, bigomega, weights, freqs, cfreqs, order)
    integral = 0.0 + 0.0im
    for ii = 1:order
        integral += _mbpt_W(i, a, j, b, eri_at, wmn_at, eig, nab, bigomega, cfreqs[ii]) *
                    weights[ii] * 2.0 * (eig[i+1] - eig[a+1]) /
                    ((eig[i+1] - eig[a+1])^2 + freqs[ii]^2) *
                    2.0 * (eig[j+1] - eig[b+1]) /
                    ((eig[j+1] - eig[b+1])^2 + freqs[ii]^2)
    end
    if abs(imag(integral)) > 1e-4
        @warn "Large imaginary component in RPA frequency integration" imag=imag(integral)
    end
    return real(integral)
end

function _rpa_sosex(freqs, weights, sumw, order, wmn_at, eig, pqrt, pqrt_at, bigomega, nab, nbeta, nalpha, nbf)
    weights = weights ./ sumw
    freqs = (freqs .+ 1.0) ./ 2.0
    weights = weights ./ (1.0 .- freqs).^2
    freqs = freqs ./ (1.0 .- freqs)
    cfreqs = 1.0im .* freqs
    direct = 0.0
    sosex = 0.0
    for a = nalpha:(nbf-1), b = nalpha:(nbf-1), i = 0:(nalpha-1), j = 0:(nalpha-1)
        weight = _mbpt_occupation_weight(i, j, nbeta)
        weight == 0.0 && continue
        integral = _integrated_omega(
            i, a, j, b, pqrt_at[i+1, a+1, j+1, b+1], wmn_at,
            eig, nab, bigomega, weights, freqs, cfreqs, order,
        )
        direct -= weight * pqrt[i+1, a+1, j+1, b+1] * integral
        sosex += weight * pqrt[i+1, b+1, j+1, a+1] * integral
    end
    return 2.0 * direct / π, sosex / π
end

function _legendre_value_derivative(n, x)
    if n == 1
        return x, 1.0
    end
    p0 = 1.0
    p1 = x
    for k = 2:n
        p2 = ((2k - 1) * x * p1 - (k - 1) * p0) / k
        p0, p1 = p1, p2
    end
    derivative = n * (x * p1 - p0) / (x^2 - 1.0)
    return p1, derivative
end

function _roots_legendre(n)
    x = zeros(n)
    w = zeros(n)
    for i = 1:n
        root = cos(π * (i - 0.25) / (n + 0.5))
        for _ = 1:100
            value, derivative = _legendre_value_derivative(n, root)
            delta = -value / derivative
            root += delta
            if abs(delta) < 1e-15
                break
            end
        end
        _, derivative = _legendre_value_derivative(n, root)
        x[i] = root
        w[i] = 2.0 / ((1.0 - root^2) * derivative^2)
    end
    permutation = sortperm(x)
    return x[permutation], w[permutation]
end

function _integrate_rpa_sosex(wmn_at, eig, pqrt, pqrt_at, bigomega, nab, nbeta, nalpha, nbf; max_order=320, atol=1e-10, rtol=1e-8)
    previous = nothing
    for order in (40, 80, 160, 320)
        order > max_order && break
        freqs, weights = _roots_legendre(order)
        current = _rpa_sosex(
            freqs, weights, sum(weights), order, wmn_at, eig, pqrt, pqrt_at,
            bigomega, nab, nbeta, nalpha, nbf,
        )
        if previous !== nothing
            converged = all(
                abs(value - old) <= atol + rtol * max(abs(value), abs(old))
                for (value, old) in zip(current, previous)
            )
            converged && return current
        end
        previous = current
    end
    error("RPA frequency integration did not converge")
end

function _mbpt_full_impl(n, C, H, I, b_mnl, E_nuc, E_elec, p, Dipole=nothing)
    if p.RI
        @tullio I_full[m, n, s, l] := b_mnl[m, n, R] * b_mnl[s, l, R]
        I = I_full
        p = deepcopy(p)
        p.RI = false
    end
    if p.nalpha == 0 || p.nvir == 0
        error("MBPT requires at least one occupied and one virtual orbital")
    end

    println(" MBPT")
    println("=========")
    nab = p.nvir * p.nalpha
    occ = zeros(p.nbf)
    occ[1:p.nbf5] = n

    EHFL, F_MO = build_F_MO(C, H, I, b_mnl, p)
    pqrt = _transform_full_integrals(C, I)
    Cintra = 1.0 .- (1.0 .- abs.(1.0 .- 2.0 .* occ)).^2
    Cinter = abs.(1.0 .- 2.0 .* occ).^2
    Cinter[1:p.nalpha] .= 1.0
    F_MO_at = F_MO_attenuated(
        F_MO, Cintra, Cinter, p.no1, p.nalpha, p.ndoc, p.nsoc,
        p.ndns, p.ncwo, p.nbf5, p.nbf,
    )
    pqrt_at = ERIS_attenuated(
        pqrt, Cintra, Cinter, p.no1, p.ndoc, p.nsoc, p.ndns,
        p.ncwo, p.nbf5, p.nbf,
    )

    eig, U_can = _canonicalize_fock(F_MO_at, p.nalpha)
    C_can = C * U_can
    pqrt = _transform_full_integrals(U_can, pqrt)
    pqrt_at = _transform_full_integrals(U_can, pqrt_at)
    occ_can = [sum(U_can[q, i] * occ[q] * U_can[q, i] for q = 1:p.nbf) for i = 1:p.nbf]
    mu = (eig[p.nalpha] + eig[p.nalpha+1]) / 2.0
    eig .-= mu
    println("List of qp-orbital energies (a.u.) and occ numbers used")
    for i = 1:p.nbf
        @printf(" %8.6f %5.3f\n", eig[i], occ_can[i])
    end
    @printf("Chemical potential used for qp-orbital energies: %6.4f\n", mu)

    EcRPA, AmB, ApB = _build_AmB_ApB(eig, pqrt_at, p.nalpha, p.nbf)
    if maximum(abs.(ApB - ApB')) > 1e-10
        throw(ArgumentError("RPA A+B matrix is not symmetric"))
    end
    # The two contractions are analytically Hermitian; remove round-off before
    # Cholesky, whose Julia interface checks symmetry explicitly.
    ApB = Symmetric((ApB + ApB') / 2.0)
    L = try
        cholesky(ApB).L
    catch err
        if err isa PosDefException
            throw(ArgumentError("RPA A+B matrix is not positive definite"))
        end
        rethrow()
    end
    decomposition = eigen(Symmetric(L' * AmB * L))
    bigomega2 = decomposition.values
    if !all(isfinite, bigomega2) || any(x -> x <= 0.0, bigomega2)
        error("RPA produced non-positive or non-finite excitation energies")
    end
    bigomega = sqrt.(bigomega2)
    _, XpY = _build_XmY_XpY(L, decomposition.vectors, bigomega)
    if isnothing(Dipole)
        EcRPA = _td_polarizability_energy(EcRPA, bigomega)
    else
        EcRPA = _td_polarizability(EcRPA, C_can, Dipole, bigomega, XpY, p.nalpha, p.nbf)
    end
    wmn_at = _build_wmn_at(pqrt_at, XpY, p.nalpha, p.nbf)

    EcGoWo, EcGMSOS = _gw_gm_eq(wmn_at, pqrt, eig, bigomega, XpY, nab, p.nbeta, p.nalpha, p.nbf)
    EcGoWo *= 2.0
    EcGoWoSOS = EcGoWo + EcGMSOS
    EcMP2 = mp2_eq(eig, pqrt, pqrt_at, p.nbeta, p.nalpha, p.nbf)
    iEcRPA, iEcSOSEX = _integrate_rpa_sosex(
        wmn_at, eig, pqrt, pqrt_at, bigomega, nab, p.nbeta, p.nalpha, p.nbf,
    )
    iEcRPASOS = iEcRPA + iEcSOSEX
    EcCCSD = _ccsd_eq_nof_jl(eig, pqrt, pqrt_at, p.nbeta, p.nalpha, p.nbf)

    ECndHF, ECndl = ECorrNonDyn(n, C, H, I, b_mnl, p)
    ESD = EHFL + E_nuc + ECndHF
    ESDc = ESD + ECndl
    EPNOF = E_elec + E_nuc
    @printf(" E(SD)                = %f\n", ESD)
    @printf(" E(SD+ND)             = %f\n", ESDc)
    @printf(" E(PNOFi)             = %f\n", EPNOF)
    @printf("\n Ec(ND)               = %f\n", ECndl)
    # Eq. (24)'s frequency integral is the multiplet expression. The
    # closed-shell FURCHE trace is not occupation-weighted and is not relabeled
    # as the multiplet RPA energy.
    EcRPA_furche = p.nalpha == p.nbeta ? EcRPA : nothing
    if !isnothing(EcRPA_furche)
        @printf(" Ec(RPA-FURCHE)       = %f\n", EcRPA_furche)
    else
        println(" Ec(RPA-FURCHE)       = not applicable for restricted multiplets")
    end
    @printf(" Ec(RPA)              = %f\n", iEcRPA)
    @printf(" Ec(AC-SOSEX)         = %f\n", iEcSOSEX)
    @printf(" Ec(RPA+AC-SOSEX)     = %f\n", iEcRPASOS)
    @printf(" Ec(GW@GM)            = %f\n", EcGoWo)
    @printf(" Ec(SOSEX@GM)         = %f\n", EcGMSOS)
    @printf(" Ec(GW@GM+SOSEX@GM)   = %f\n", EcGoWoSOS)
    @printf(" Ec(MP2)              = %f\n", EcMP2)
    @printf(" Ec(CCSD)             = %f\n", EcCCSD)
    if !isnothing(EcRPA_furche)
        @printf(" E(RPA-FURCHE)        = %f\n", ESD + EcRPA_furche)
        @printf(" E(NOF-c-RPA-FURCHE)  = %f\n", ESDc + EcRPA_furche)
    end
    @printf(" E(RPA)               = %f\n", ESD + iEcRPA)
    @printf(" E(RPA+AC-SOSEX)      = %f\n", ESD + iEcRPASOS)
    @printf(" E(GW@GM)             = %f\n", ESD + EcGoWo)
    @printf(" E(SOSEX@GM)          = %f\n", ESD + EcGMSOS)
    @printf(" E(GW@GM+SOSEX@GM)    = %f\n", ESD + EcGoWoSOS)
    @printf(" E(MP2)               = %f\n", ESD + EcMP2)
    @printf(" E(CCSD)              = %f\n", ESD + EcCCSD)
    @printf(" E(NOF-c-RPA)         = %f\n", ESDc + iEcRPA)
    @printf(" E(NOF-c-RPA+AC+SOSEX)= %f\n", ESDc + iEcRPASOS)
    @printf(" E(NOF-c-GW@GM)       = %f\n", ESDc + EcGoWo)
    @printf(" E(NOF-c-SOSEX@GM)    = %f\n", ESDc + EcGMSOS)
    @printf(" E(NOF-c-GW@GM+SOSEX@GM)= %f\n", ESDc + EcGoWoSOS)
    @printf(" E(NOF-c-MP2)         = %f\n", ESDc + EcMP2)
    @printf(" E(NOF-c-CCSD)        = %f\n", ESDc + EcCCSD)
    return (
        EcRPA_furche=EcRPA_furche, EcRPA=iEcRPA, EcSOSEX=iEcSOSEX,
        EcGoWo=EcGoWo, EcGMSOS=EcGMSOS, EcMP2=EcMP2, EcCCSD=EcCCSD,
        ESD=ESD, ESDc=ESDc,
    )
end
