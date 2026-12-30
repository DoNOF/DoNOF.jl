# Restricted NOF-CCSD amplitudes and occupation-weighted energy.
# Spin orbitals use Julia's 1-based labels: 1,2 -> spatial orbital 1,
# 3,4 -> spatial orbital 2, and so on. T1/T2 virtual indices are stored
# relative to the first virtual spin orbital, as in the restricted kernel.

using LinearAlgebra

@inline function slbasis(i::Integer)
    # Julia spin orbital i (1-based) -> Julia spatial orbital (1-based).
    return div(i - 1, 2) + 1
end

@inline function spin_int(
    p::Integer, q::Integer, r::Integer, s::Integer, ERImol::AbstractArray{T,4}
) where {T}
    # Antisymmetrized spin integral, with the same ERI axis order as Python.
    value1 = zero(T)
    value2 = zero(T)
    if p % 2 == r % 2 && q % 2 == s % 2
        value1 = ERImol[slbasis(s), slbasis(p), slbasis(r), slbasis(q)]
    end
    if p % 2 == s % 2 && q % 2 == r % 2
        value2 = ERImol[slbasis(r), slbasis(p), slbasis(s), slbasis(q)]
    end
    return value1 - value2
end

@inline function _occupation_weight(i::Integer, j::Integer, nbeta::Integer)
    # i and j are 1-based spatial orbital indices.  DD=1, DS/SD=1/2,
    # SS=1/4, and the SS diagonal is zero, exactly as in PyNOF.
    if i > nbeta && j > nbeta
        return i != j ? 0.25 : 0.0
    elseif i > nbeta || j > nbeta
        return 0.5
    else
        return 1.0
    end
end

@inline function _tau(td, ts, i, j, a, b)
    return td[i, j, a, b] + ts[i, a] * ts[j, b] - ts[i, b] * ts[j, a]
end

@inline function _taus(td, ts, i, j, a, b)
    return td[i, j, a, b] + 0.5 * (ts[i, a] * ts[j, b] - ts[i, b] * ts[j, a])
end

function ccsd_initial_guess(eig, pqrt_at, nalpha, nbf)
    nocc2 = 2 * nalpha
    nbf2 = 2 * nbf
    nvir2 = nbf2 - nocc2
    ts = zeros(Float64, nocc2, nvir2)
    td = zeros(Float64, nocc2, nocc2, nvir2, nvir2)
    FockM = zeros(Float64, nbf2, nbf2)
    for p in 1:nbf2
        FockM[p, p] = eig[slbasis(p)]
    end

    for i in 1:nocc2
        for j in 1:nocc2
            for aidx in 1:nvir2
                a = nocc2 + aidx
                for bidx in 1:nvir2
                    b = nocc2 + bidx
                    denominator =
                        FockM[i, i] + FockM[j, j] - FockM[a, a] - FockM[b, b]
                    if abs(denominator) < 1e-12
                        throw(ArgumentError("Zero denominator in the CCSD initial guess"))
                    end
                    td[i, j, aidx, bidx] = spin_int(i, j, a, b, pqrt_at) / denominator
                end
            end
        end
    end
    return ts, td, FockM
end

function ccsd_update_interm(ts, td, FockM, pqrt_at, nocc2, nvir2, nbf2)
    # Occupied-occupied block.
    Fmi = zeros(Float64, nocc2, nocc2)
    Wmnij = zeros(Float64, nocc2, nocc2, nocc2, nocc2)
    for m in 1:nocc2
        for i in 1:nocc2
            if i != m
                Fmi[m, i] = FockM[m, i]
            end
            for n in 1:nocc2
                for j in 1:nocc2
                    Wmnij[m, n, i, j] = spin_int(m, n, i, j, pqrt_at)
                    for eidx in 1:nvir2
                        e = nocc2 + eidx
                        if j == 1
                            Fmi[m, i] += ts[n, eidx] * spin_int(m, n, i, e, pqrt_at)
                            if n == 1
                                Fmi[m, i] += 0.5 * ts[i, eidx] * FockM[m, e]
                            end
                        end
                        Wmnij[m, n, i, j] +=
                            ts[j, eidx] * spin_int(m, n, i, e, pqrt_at) -
                            ts[i, eidx] * spin_int(m, n, j, e, pqrt_at)
                        for fidx in 1:nvir2
                            f = nocc2 + fidx
                            tau = _tau(td, ts, i, j, eidx, fidx)
                            Wmnij[m, n, i, j] +=
                                0.25 * tau * spin_int(m, n, e, f, pqrt_at)
                            if j == 1
                                taus = _taus(td, ts, i, n, eidx, fidx)
                                Fmi[m, i] +=
                                    0.5 * taus * spin_int(m, n, e, f, pqrt_at)
                            end
                        end
                    end
                end
            end
        end
    end

    # Virtual-virtual block.
    Fae = zeros(Float64, nvir2, nvir2)
    Wabef = zeros(Float64, nvir2, nvir2, nvir2, nvir2)
    for aidx in 1:nvir2
        a = nocc2 + aidx
        for eidx in 1:nvir2
            e = nocc2 + eidx
            if a != e
                Fae[aidx, eidx] = FockM[a, e]
            end
            for bidx in 1:nvir2
                b = nocc2 + bidx
                for fidx in 1:nvir2
                    f = nocc2 + fidx
                    Wabef[aidx, bidx, eidx, fidx] = spin_int(a, b, e, f, pqrt_at)
                    for m in 1:nocc2
                        if b == nocc2 + 1
                            if f == nocc2 + 1
                                Fae[aidx, eidx] +=
                                    -0.5 * ts[m, aidx] * FockM[m, e]
                            end
                            Fae[aidx, eidx] +=
                                ts[m, fidx] * spin_int(m, a, f, e, pqrt_at)
                        end
                        Wabef[aidx, bidx, eidx, fidx] +=
                            -ts[m, bidx] * spin_int(a, m, e, f, pqrt_at) +
                            ts[m, aidx] * spin_int(b, m, e, f, pqrt_at)
                        for n in 1:nocc2
                            tau = _tau(td, ts, m, n, aidx, bidx)
                            Wabef[aidx, bidx, eidx, fidx] +=
                                0.25 * tau * spin_int(m, n, e, f, pqrt_at)
                            if b == nocc2 + 1
                                taus = _taus(td, ts, m, n, aidx, fidx)
                                Fae[aidx, eidx] +=
                                    -0.5 * taus * spin_int(m, n, e, f, pqrt_at)
                            end
                        end
                    end
                end
            end
        end
    end

    # Occupied-virtual block.
    Fme = zeros(Float64, nocc2, nvir2)
    Wmbej = zeros(Float64, nocc2, nvir2, nvir2, nocc2)
    for m in 1:nocc2
        for eidx in 1:nvir2
            e = nocc2 + eidx
            Fme[m, eidx] = FockM[m, e]
            for bidx in 1:nvir2
                b = nocc2 + bidx
                for j in 1:nocc2
                    Fme[m, eidx] += ts[j, bidx] * spin_int(m, j, e, b, pqrt_at)
                    Wmbej[m, bidx, eidx, j] = spin_int(m, b, e, j, pqrt_at)
                    for fidx in 1:nvir2
                        f = nocc2 + fidx
                        Wmbej[m, bidx, eidx, j] +=
                            ts[j, fidx] * spin_int(m, b, e, f, pqrt_at)
                    end
                    for n in 1:nocc2
                        Wmbej[m, bidx, eidx, j] +=
                            -ts[n, bidx] * spin_int(m, n, e, j, pqrt_at)
                        for fidx in 1:nvir2
                            f = nocc2 + fidx
                            Wmbej[m, bidx, eidx, j] += -(
                                0.5 * td[j, n, fidx, bidx] +
                                ts[j, fidx] * ts[n, bidx]
                            ) * spin_int(m, n, e, f, pqrt_at)
                        end
                    end
                end
            end
        end
    end

    return Fmi, Wmnij, Fae, Wabef, Fme, Wmbej
end

function ccsd_update_t1_t2(
    ts,
    td,
    Fmi,
    Wmnij,
    Fae,
    Wabef,
    Fme,
    Wmbej,
    FockM,
    pqrt_at,
    nocc2,
    nvir2,
    nbf2,
)
    # Check all denominators before allocating the new amplitudes, as in Python.
    for i in 1:nocc2
        for aidx in 1:nvir2
            a = nocc2 + aidx
            if abs(FockM[i, i] - FockM[a, a]) < 1e-12
                throw(ArgumentError("Zero CCSD T1 denominator"))
            end
        end
        for j in 1:nocc2
            for aidx in 1:nvir2
                a = nocc2 + aidx
                for bidx in 1:nvir2
                    b = nocc2 + bidx
                    denominator =
                        FockM[i, i] + FockM[j, j] - FockM[a, a] - FockM[b, b]
                    if abs(denominator) < 1e-12
                        throw(ArgumentError("Zero CCSD T2 denominator"))
                    end
                end
            end
        end
    end

    tsnew = zeros(Float64, nocc2, nvir2)
    tdnew = zeros(Float64, nocc2, nocc2, nvir2, nvir2)

    for aidx in 1:nvir2
        a = nocc2 + aidx
        for bidx in 1:nvir2
            b = nocc2 + bidx
            for i in 1:nocc2
                # T1 is formed only for the first virtual b, as in Python.
                if b == nocc2 + 1
                    tsnew[i, aidx] = FockM[i, a]
                    for m in 1:nocc2
                        tsnew[i, aidx] -= ts[m, aidx] * Fmi[m, i]
                        for eidx in 1:nvir2
                            e = nocc2 + eidx
                            tsnew[i, aidx] += td[i, m, aidx, eidx] * Fme[m, eidx]
                            tsnew[i, aidx] +=
                                -ts[m, eidx] * spin_int(m, a, i, e, pqrt_at)
                            if m == 1
                                tsnew[i, aidx] += ts[i, eidx] * Fae[aidx, eidx]
                            end
                            for fidx in 1:nvir2
                                f = nocc2 + fidx
                                tsnew[i, aidx] += -0.5 * td[i, m, eidx, fidx] *
                                    spin_int(m, a, e, f, pqrt_at)
                            end
                            for n in 1:nocc2
                                tsnew[i, aidx] += -0.5 * td[m, n, aidx, eidx] *
                                    spin_int(n, m, e, i, pqrt_at)
                            end
                        end
                    end
                    denominator_t1 = FockM[i, i] - FockM[a, a]
                    tsnew[i, aidx] = tsnew[i, aidx] / denominator_t1
                end

                # T2.
                for j in 1:nocc2
                    tdnew[i, j, aidx, bidx] = spin_int(i, j, a, b, pqrt_at)
                    for eidx in 1:nvir2
                        e = nocc2 + eidx
                        tdnew[i, j, aidx, bidx] += (
                            td[i, j, aidx, eidx] * Fae[bidx, eidx] -
                            td[i, j, bidx, eidx] * Fae[aidx, eidx]
                        )
                        for m in 1:nocc2
                            tdnew[i, j, aidx, bidx] += (
                                -0.5 * td[i, j, aidx, eidx] * ts[m, bidx] *
                                    Fme[m, eidx] +
                                0.5 * td[i, j, bidx, eidx] * ts[m, aidx] *
                                    Fme[m, eidx]
                            )
                            if e == nocc2 + 1
                                tdnew[i, j, aidx, bidx] += (
                                    -td[i, m, aidx, bidx] * Fmi[m, j] +
                                    td[j, m, aidx, bidx] * Fmi[m, i]
                                )
                                tdnew[i, j, aidx, bidx] +=
                                    -ts[m, aidx] * spin_int(m, b, i, j, pqrt_at) +
                                    ts[m, bidx] * spin_int(m, a, i, j, pqrt_at)
                                for n in 1:nocc2
                                    tau = _tau(td, ts, m, n, aidx, bidx)
                                    tdnew[i, j, aidx, bidx] +=
                                        0.5 * tau * Wmnij[m, n, i, j]
                                end
                            end
                            tdnew[i, j, aidx, bidx] += (
                                -0.5 * td[i, m, aidx, bidx] * ts[j, eidx] *
                                    Fme[m, eidx] +
                                0.5 * td[j, m, aidx, bidx] * ts[i, eidx] *
                                    Fme[m, eidx]
                            )
                            tdnew[i, j, aidx, bidx] +=
                                td[i, m, aidx, eidx] * Wmbej[m, bidx, eidx, j] -
                                ts[i, eidx] * ts[m, aidx] *
                                spin_int(m, b, e, j, pqrt_at)
                            tdnew[i, j, aidx, bidx] +=
                                -td[j, m, aidx, eidx] * Wmbej[m, bidx, eidx, i] +
                                ts[j, eidx] * ts[m, aidx] *
                                spin_int(m, b, e, i, pqrt_at)
                            tdnew[i, j, aidx, bidx] +=
                                -td[i, m, bidx, eidx] * Wmbej[m, aidx, eidx, j] +
                                ts[i, eidx] * ts[m, bidx] *
                                spin_int(m, a, e, j, pqrt_at)
                            tdnew[i, j, aidx, bidx] +=
                                td[j, m, bidx, eidx] * Wmbej[m, aidx, eidx, i] -
                                ts[j, eidx] * ts[m, bidx] *
                                spin_int(m, a, e, i, pqrt_at)
                        end
                        tdnew[i, j, aidx, bidx] +=
                            ts[i, eidx] * spin_int(a, b, e, j, pqrt_at) -
                            ts[j, eidx] * spin_int(a, b, e, i, pqrt_at)
                        for fidx in 1:nvir2
                            f = nocc2 + fidx
                            tau = _tau(td, ts, i, j, eidx, fidx)
                            tdnew[i, j, aidx, bidx] +=
                                0.5 * tau * Wabef[aidx, bidx, eidx, fidx]
                        end
                    end
                    denominator_t2 =
                        FockM[i, i] + FockM[j, j] - FockM[a, a] - FockM[b, b]
                    tdnew[i, j, aidx, bidx] = tdnew[i, j, aidx, bidx] / denominator_t2
                end
            end
        end
    end

    return tsnew, tdnew
end

function ccsd_energy(ts, td, pqrt, nbeta, nalpha, nbf)
    nocc2 = 2 * nalpha
    nvir = nbf - nalpha
    energy = 0.0

    for i in 1:nalpha
        for j in 1:nalpha
            weight = _occupation_weight(i, j, nbeta)
            if weight > 0.0
                for a in 1:nvir
                    for b in 1:nvir
                        # Python aalpha=nocc2+2*a0, bbeta=nocc2+2*b0+1;
                        # the assignments below include the +1 Julia shift.
                        aalpha = nocc2 + 2 * a - 1
                        bbeta = nocc2 + 2 * b
                        direct = spin_int(2 * i - 1, 2 * j, aalpha, bbeta, pqrt)
                        t2 = td[2 * i - 1, 2 * j, 2 * a - 1, 2 * b]
                        t2_exchange = td[2 * j - 1, 2 * i, 2 * a - 1, 2 * b]
                        t1 = ts[2 * i - 1, 2 * a - 1] * ts[2 * j - 1, 2 * b - 1]
                        t1_exchange =
                            ts[2 * j - 1, 2 * a - 1] * ts[2 * i - 1, 2 * b - 1]
                        energy += weight * direct *
                            (2 * (t2 + t1) - (t2_exchange + t1_exchange))
                    end
                end
            end
        end
    end
    return energy
end

function ccsd_eq(eig, pqrt, pqrt_at, nbeta, nalpha, nbf, maxiter=200, tol=1e-8, energy_tol=1e-10, verbose=false)
    ts, td, FockM = ccsd_initial_guess(eig, pqrt_at, nalpha, nbf)
    nocc2 = 2 * nalpha
    nbf2 = 2 * nbf
    nvir2 = nbf2 - nocc2
    if length(ts) == 0 || length(td) == 0
        return 0.0
    end

    energy = ccsd_energy(ts, td, pqrt, nbeta, nalpha, nbf)
    deltaE = Inf
    update_norm = Inf
    verbose && println()
    for iteration in 1:maxiter
        intermediates =
            ccsd_update_interm(ts, td, FockM, pqrt_at, nocc2, nvir2, nbf2)
        tsnew, tdnew = ccsd_update_t1_t2(
            ts,
            td,
            intermediates...,
            FockM,
            pqrt_at,
            nocc2,
            nvir2,
            nbf2,
        )
        update_norm = hypot(norm(tsnew .- ts), norm(tdnew .- td))
        ts, td = tsnew, tdnew
        new_energy = ccsd_energy(ts, td, pqrt, nbeta, nalpha, nbf)
        deltaE = new_energy - energy
        energy = new_energy

        if !isfinite(update_norm) || !isfinite(energy)
            error("Non-finite CCSD amplitudes or energy")
        end
        if verbose && iteration % 2 == 0
            println(
                " ....CCSD corr. energy ",
                energy,
                "  iter ",
                iteration,
                " deltaE ",
                deltaE,
                " update_norm ",
                update_norm,
            )
        end
        if update_norm < tol && abs(deltaE) < energy_tol
            if verbose
                println(
                    " ....CCSD procedure finished after ",
                    iteration,
                    " iter. with deltaE ",
                    deltaE,
                    " and update_norm ",
                    update_norm,
                )
                println()
            end
            return energy
        end
    end

    error(
        "CCSD did not converge after $(maxiter) iterations (update_norm $(update_norm), deltaE $(deltaE))",
    )
end

function _ccsd_eq_nof_jl(eig, pqrt, pqrt_at, nbeta, nalpha, nbf)
    # PyNOF's restricted kernel receives pqsr -> sqpr spin-integral tensors.
    pqrt_cc = permutedims(pqrt, (3, 2, 1, 4))
    pqrt_at_cc = permutedims(pqrt_at, (3, 2, 1, 4))
    return ccsd_eq(eig, pqrt_cc, pqrt_at_cc, nbeta, nalpha, nbf)
end
