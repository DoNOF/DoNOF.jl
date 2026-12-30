function PNOFi_selector(n, p)
    if p.ipnof == 0
        cj12, ck12 =
            CJCKD0(n, p.no1, p.ndoc, p.nsoc, p.nbeta, p.nalpha, p.ndns, p.ncwo)
    elseif p.ipnof == 1
        cj12, ck12 =
            CJCKD1(n, p.no1, p.ndoc, p.nsoc, p.nbeta, p.nalpha, p.ndns, p.ncwo)
    elseif p.ipnof == 2
        cj12, ck12 =
            CJCKD2(n, p.no1, p.ndoc, p.nsoc, p.nbeta, p.nalpha, p.ndns, p.ncwo)
    elseif p.ipnof == 3
        cj12, ck12 =
            CJCKD3(n, p.no1, p.ndoc, p.nsoc, p.nbeta, p.nalpha, p.ndns, p.ncwo)
    elseif p.ipnof == 4
        cj12, ck12 =
            CJCKD4(n, p.no1, p.ndoc, p.nsoc, p.nbeta, p.nalpha, p.ndns, p.ncwo)
    elseif p.ipnof == 5
        cj12, ck12 =
            CJCKD5(n, p.no1, p.ndoc, p.nsoc, p.nbeta, p.nalpha, p.ndns, p.ncwo)
    elseif p.ipnof == 6
        cj12, ck12 =
            CJCKD6(n, p.no1, p.ndoc, p.nsoc, p.nbeta, p.nalpha, p.ndns, p.ncwo)
    elseif p.ipnof == 7
        cj12, ck12 = CJCKD7(
            n,
            p.ista,
            p.no1,
            p.ndoc,
            p.nsoc,
            p.nbeta,
            p.nalpha,
            p.ndns,
            p.ncwo,
        )
    elseif p.ipnof == 8
        cj12, ck12 = CJCKD8(
            n,
            p.no1,
            p.ndoc,
            p.nsoc,
            p.nbeta,
            p.nalpha,
            p.ndns,
            p.ncwo,
            p.h_cut,
            p.ista,
        )
    elseif p.ipnof == 9
        cj12, ck12 = CJCKD9(
            n,
            p.no1,
            p.ndoc,
            p.nsoc,
            p.nbeta,
            p.nalpha,
            p.ndns,
            p.ncwo,
            p.h_cut,
        )
    else
        throw(ArgumentError("Unsupported PNOF$(p.ipnof)"))
    end
    cj12[diagind(cj12)] .= 0
    ck12[diagind(ck12)] .= 0

    return cj12, ck12
end

function der_PNOFi_selector(n, dn_dgamma, p)
    if p.ipnof == 0
        Dcj12r, Dck12r = der_CJCKD0(
            n, dn_dgamma, p.no1, p.ndoc, p.nalpha, p.nbeta,
            p.nv, p.nbf5, p.ndns, p.ncwo,
        )
    elseif p.ipnof == 1
        Dcj12r, Dck12r = der_CJCKD1(
            n, dn_dgamma, p.no1, p.ndoc, p.nalpha, p.nbeta,
            p.nv, p.nbf5, p.ndns, p.ncwo,
        )
    elseif p.ipnof == 2
        Dcj12r, Dck12r = der_CJCKD2(
            n, dn_dgamma, p.no1, p.ndoc, p.nalpha, p.nbeta,
            p.nv, p.nbf5, p.ndns, p.ncwo,
        )
    elseif p.ipnof == 3
        Dcj12r, Dck12r = der_CJCKD3(
            n, dn_dgamma, p.no1, p.ndoc, p.nalpha, p.nbeta,
            p.nv, p.nbf5, p.ndns, p.ncwo,
        )
    elseif p.ipnof == 4
        Dcj12r, Dck12r =
            der_CJCKD4(n, dn_dgamma, p.no1, p.ndoc, p.nalpha, p.nv, p.nbf5, p.ndns, p.ncwo)
    elseif p.ipnof == 5
        Dcj12r, Dck12r =
            der_CJCKD5(n, dn_dgamma, p.no1, p.ndoc, p.nalpha, p.nv, p.nbf5, p.ndns, p.ncwo)
    elseif p.ipnof == 6
        Dcj12r, Dck12r = der_CJCKD6(
            n,
            dn_dgamma,
            p.no1,
            p.ndoc,
            p.nalpha,
            p.nbeta,
            p.nv,
            p.nbf5,
            p.ndns,
            p.ncwo,
        )
    elseif p.ipnof == 7
        Dcj12r, Dck12r = der_CJCKD7(
            n,
            p.ista,
            dn_dgamma,
            p.no1,
            p.ndoc,
            p.nalpha,
            p.nv,
            p.nbf5,
            p.ndns,
            p.ncwo,
        )
    elseif p.ipnof == 8
        Dcj12r, Dck12r = der_CJCKD8(
            n,
            dn_dgamma,
            p.no1,
            p.ndoc,
            p.nalpha,
            p.nbeta,
            p.nv,
            p.nbf5,
            p.ndns,
            p.ncwo,
            p.nsoc,
            p.h_cut,
            p.ista,
        )
    elseif p.ipnof == 9
        Dcj12r, Dck12r = der_CJCKD9(
            n,
            dn_dgamma,
            p.no1,
            p.ndoc,
            p.nalpha,
            p.nbeta,
            p.nv,
            p.nbf5,
            p.ndns,
            p.ncwo,
            p.nsoc,
            p.h_cut,
        )
    else
        throw(ArgumentError("Unsupported PNOF$(p.ipnof)"))
    end
    for i = 1:p.nv
        for j = 1:p.nbf5
            Dcj12r[j, j, i] = 0
            Dck12r[j, j, i] = 0
        end
    end

    return Dcj12r, Dck12r
end

function _outer_derivative(a, b, da, db)
    """Derivative of outer(a, b), with the variable axis last."""
    out = zeros(length(a), length(b), size(da, 2))
    for k = 1:size(da, 2)
        for j = 1:length(b)
            for i = 1:length(a)
                out[i, j, k] = da[i, k] * b[j] + a[i] * db[j, k]
            end
        end
    end
    return out
end

function _is_two_electron_closed_shell(nbeta, nalpha)
    return nbeta == 1 && nalpha == 1
end

function diagonal_coulomb_weights(n, p)
    """Occupation weights of the diagonal J_pp=K_pp energy contribution."""
    if (p.ipnof == 0 || p.ipnof == 1) &&
       !_is_two_electron_closed_shell(p.nbeta, p.nalpha)
        return n .^ 2
    end
    return n
end

function _sqrt_and_derivative(x, dx = nothing)
    root = sqrt.(max.(x, 0.0))
    dx === nothing && return root
    droot = zero(dx)
    for i in eachindex(root)
        if root[i] > 0.0
            droot[i, :] .= dx[i, :] ./ (2 * root[i])
        end
    end
    return root, droot
end

function _lambda0(n, nbeta, dn_dgamma = nothing)
    """Basic off-diagonal exchange matrix shared by PNOF0, PNOF1, PNOF2 and PNOF3."""
    if dn_dgamma === nothing
        root = _sqrt_and_derivative(n)
    else
        root, droot = _sqrt_and_derivative(n, dn_dgamma)
    end
    weak = (nbeta+1):length(n)
    sign = ones(length(n), length(n))
    sign[weak, weak] .= -1.0
    value = sign .* (root * root')
    dn_dgamma === nothing && return value
    derivative = reshape(sign, length(n), length(n), 1) .*
                 _outer_derivative(root, root, droot, droot)
    return value, derivative
end

function _exact_two_electron_coefficients(n, nbeta, dn_dgamma = nothing)
    """Exact closed-shell two-electron limit of PNOF0, PNOF1, PNOF2 and PNOF3."""
    cj12 = zeros(length(n), length(n))
    if dn_dgamma === nothing
        return cj12, _lambda0(n, nbeta)
    end
    ck12, Dck12 = _lambda0(n, nbeta, dn_dgamma)
    return cj12, ck12, zero(Dck12), Dck12
end

function _pnof_delta(n, nbeta, dn_dgamma = nothing)
    """Delta shared by PNOF2 and PNOF3, with its full symmetric derivative."""
    strong = 1:nbeta
    weak = (nbeta+1):length(n)
    h = 1.0 .- n
    S_raw = sum(h[strong])
    if S_raw > 1.0 + 1e-12
        throw(ArgumentError("PNOF2 and PNOF3 require S <= 1"))
    end
    S = min(S_raw, 1.0)
    F = S <= 1e-20 ? 0.0 : 1.0 / S - 1.0

    Delta = zeros(length(n), length(n))
    Delta[strong, strong] .= h[strong] * h[strong]'
    Delta[weak, weak] .= n[weak] * n[weak]'
    cross = F .* (h[strong] * n[weak]')
    Delta[strong, weak] .= cross
    Delta[weak, strong] .= cross'
    dn_dgamma === nothing && return Delta

    dh_dgamma = -dn_dgamma
    D_S = vec(sum(dh_dgamma[strong, :], dims = 1))
    D_F = zeros(size(dn_dgamma, 2))
    if S_raw > 1e-20 && S_raw <= 1.0
        D_F .= -D_S ./ S^2
    end

    D_Delta = zeros(length(n), length(n), size(dn_dgamma, 2))
    D_Delta[strong, strong, :] .= _outer_derivative(
        h[strong], h[strong], dh_dgamma[strong, :], dh_dgamma[strong, :]
    )
    D_Delta[weak, weak, :] .= _outer_derivative(
        n[weak], n[weak], dn_dgamma[weak, :], dn_dgamma[weak, :]
    )
    D_cross = F .* _outer_derivative(
        h[strong], n[weak], dh_dgamma[strong, :], dn_dgamma[weak, :]
    )
    D_cross .+= reshape(h[strong] * n[weak]', length(strong), length(weak), 1) .*
                reshape(D_F, 1, 1, length(D_F))
    D_Delta[strong, weak, :] .= D_cross
    D_Delta[weak, strong, :] .= permutedims(D_cross, (2, 1, 3))
    return Delta, D_Delta
end

function _pnof01_coefficients(n, nbeta, nalpha, include_holes, dn_dgamma = nothing)
    if _is_two_electron_closed_shell(nbeta, nalpha)
        return _exact_two_electron_coefficients(n, nbeta, dn_dgamma)
    end

    nn = n * n'
    cj12 = 2.0 .* nn
    if dn_dgamma === nothing
        ck12 = _lambda0(n, nbeta)
    else
        ck12, Dck12 = _lambda0(n, nbeta, dn_dgamma)
    end

    strong = 1:nbeta
    if include_holes
        h = 1.0 .- n
        if dn_dgamma === nothing
            root_h = _sqrt_and_derivative(h)
        else
            root_h, droot_h = _sqrt_and_derivative(h, -dn_dgamma)
        end
        ck12[strong, strong] .+= root_h[strong] * root_h[strong]'
    end
    dn_dgamma === nothing && return cj12, ck12

    Dcj12 = 2.0 .* _outer_derivative(n, n, dn_dgamma, dn_dgamma)
    if include_holes
        Dck12[strong, strong, :] .+= _outer_derivative(
            root_h[strong], root_h[strong], droot_h[strong, :], droot_h[strong, :]
        )
    end
    return cj12, ck12, Dcj12, Dck12
end

function CJCKD0(n, no1, ndoc, nsoc, nbeta, nalpha, ndns, ncwo)
    """PNOF0 coefficients from Eqs. (39)-(41) and (61) of IJQC 106, 1093."""
    return _pnof01_coefficients(n, nbeta, nalpha, false)
end

function der_CJCKD0(n, dn_dgamma, no1, ndoc, nalpha, nbeta, nv, nbf5, ndns, ncwo)
    _, _, Dcj12, Dck12 = _pnof01_coefficients(n, nbeta, nalpha, false, dn_dgamma)
    return 0.5 .* Dcj12, 0.5 .* Dck12
end

function CJCKD1(n, no1, ndoc, nsoc, nbeta, nalpha, ndns, ncwo)
    """PNOF1 coefficients from Eqs. (22)-(23) of JCP 123, 214102."""
    return _pnof01_coefficients(n, nbeta, nalpha, true)
end

function der_CJCKD1(n, dn_dgamma, no1, ndoc, nalpha, nbeta, nv, nbf5, ndns, ncwo)
    _, _, Dcj12, Dck12 = _pnof01_coefficients(n, nbeta, nalpha, true, dn_dgamma)
    return 0.5 .* Dcj12, 0.5 .* Dck12
end

function _pnof2_coefficients(n, nbeta, nalpha, dn_dgamma = nothing)
    if _is_two_electron_closed_shell(nbeta, nalpha)
        return _exact_two_electron_coefficients(n, nbeta, dn_dgamma)
    end

    if dn_dgamma === nothing
        Delta = _pnof_delta(n, nbeta)
    else
        Delta, D_Delta = _pnof_delta(n, nbeta, dn_dgamma)
    end
    nn = n * n'
    cj12 = 2.0 .* (nn .- Delta)

    strong = 1:nbeta
    weak = (nbeta+1):length(n)
    h = 1.0 .- n
    if dn_dgamma === nothing
        root_n = _sqrt_and_derivative(n)
        root_h = _sqrt_and_derivative(h)
    else
        root_n, droot_n = _sqrt_and_derivative(n, dn_dgamma)
        root_h, droot_h = _sqrt_and_derivative(h, -dn_dgamma)
    end

    ck12 = zeros(size(nn))
    ck12[strong, strong] .= root_n[strong] * root_n[strong]' .+
                              root_h[strong] * root_h[strong]'
    cross = root_n[strong] * root_n[weak]' .- root_h[strong] * root_n[weak]'
    ck12[strong, weak] .= cross
    ck12[weak, strong] .= cross'
    dn_dgamma === nothing && return cj12, ck12

    Dcj12 = 2.0 .* (_outer_derivative(n, n, dn_dgamma, dn_dgamma) .- D_Delta)
    Dck12 = zero(D_Delta)
    Dck12[strong, strong, :] .= _outer_derivative(
        root_n[strong], root_n[strong], droot_n[strong, :], droot_n[strong, :]
    ) .+ _outer_derivative(
        root_h[strong], root_h[strong], droot_h[strong, :], droot_h[strong, :]
    )
    D_cross = _outer_derivative(
        root_n[strong], root_n[weak], droot_n[strong, :], droot_n[weak, :]
    ) .- _outer_derivative(
        root_h[strong], root_n[weak], droot_h[strong, :], droot_n[weak, :]
    )
    Dck12[strong, weak, :] .= D_cross
    Dck12[weak, strong, :] .= permutedims(D_cross, (2, 1, 3))
    return cj12, ck12, Dcj12, Dck12
end

function CJCKD2(n, no1, ndoc, nsoc, nbeta, nalpha, ndns, ncwo)
    """PNOF2 coefficients from Eqs. (12)-(20) and (26) of JCP 126, 214103."""
    return _pnof2_coefficients(n, nbeta, nalpha)
end

function der_CJCKD2(n, dn_dgamma, no1, ndoc, nalpha, nbeta, nv, nbf5, ndns, ncwo)
    _, _, Dcj12, Dck12 = _pnof2_coefficients(n, nbeta, nalpha, dn_dgamma)
    return 0.5 .* Dcj12, 0.5 .* Dck12
end

function _pnof3_coefficients(n, nbeta, nalpha, dn_dgamma = nothing)
    if _is_two_electron_closed_shell(nbeta, nalpha)
        return _exact_two_electron_coefficients(n, nbeta, dn_dgamma)
    end

    if dn_dgamma === nothing
        Delta = _pnof_delta(n, nbeta)
        ck12 = _lambda0(n, nbeta)
    else
        Delta, D_Delta = _pnof_delta(n, nbeta, dn_dgamma)
        ck12, Dck12 = _lambda0(n, nbeta, dn_dgamma)
    end
    cj12 = 2.0 .* (n * n') .- Delta

    strong = 1:nbeta
    weak = (nbeta+1):length(n)
    h = 1.0 .- n
    if dn_dgamma === nothing
        root_h = _sqrt_and_derivative(h)
        root_n = _sqrt_and_derivative(n)
    else
        root_h, droot_h = _sqrt_and_derivative(h, -dn_dgamma)
        root_n, droot_n = _sqrt_and_derivative(n, dn_dgamma)
    end
    cross = root_h[strong] * root_n[weak]'
    ck12[strong, weak] .+= cross
    ck12[weak, strong] .+= cross'
    dn_dgamma === nothing && return cj12, ck12

    Dcj12 = 2.0 .* _outer_derivative(n, n, dn_dgamma, dn_dgamma) .- D_Delta
    D_cross = _outer_derivative(
        root_h[strong], root_n[weak], droot_h[strong, :], droot_n[weak, :]
    )
    Dck12[strong, weak, :] .+= D_cross
    Dck12[weak, strong, :] .+= permutedims(D_cross, (2, 1, 3))
    return cj12, ck12, Dcj12, Dck12
end

function CJCKD3(n, no1, ndoc, nsoc, nbeta, nalpha, ndns, ncwo)
    """PNOF3 coefficients; N>2 follows DoNOFsw CJCKD3."""
    return _pnof3_coefficients(n, nbeta, nalpha)
end

function der_CJCKD3(n, dn_dgamma, no1, ndoc, nalpha, nbeta, nv, nbf5, ndns, ncwo)
    _, _, Dcj12, Dck12 = _pnof3_coefficients(n, nbeta, nalpha, dn_dgamma)
    return 0.5 .* Dcj12, 0.5 .* Dck12
end

function _pnof6_coefficients(n, nbeta, nalpha, dn_dgamma = nothing)
    """PNOF6 alpha-beta coefficients and the conditional DoNOFsw AACOMP step."""
    strong = 1:nbeta
    weak = (nbeta+1):length(n)
    if any(x -> !isfinite(x) || x < -1e-12 || x > 1 + 1e-12, n)
        throw(ArgumentError("PNOF6 requires finite occupations in [0, 1]"))
    end
    if any(n[strong] .< 0.5 - 1e-12) || any(n[weak] .> 0.5 + 1e-12)
        throw(ArgumentError("PNOF6 requires strong occupations >= 0.5 and weak occupations <= 0.5"))
    end

    h = 1 .- n
    S = sum(h[strong])
    exp_S = exp(-S)

    G = zeros(length(n))
    G[strong] = h[strong] .* exp_S
    G[weak] = n[weak] .* exp_S
    sum_G = sum(G[weak])
    Phi = n .* h .+ G .* (G .- sum_G)
    sum_Phi_raw = sum(Phi[weak])
    sum_Phi = sum_Phi_raw == 0.0 ? 1e-6 : sum_Phi_raw

    Delta = zeros(length(n), length(n))
    Delta[strong, strong] = G[strong] * G[strong]'
    Delta[weak, weak] = G[weak] * G[weak]'
    phi_outer = Phi[strong] * Phi[weak]'
    phi_cross = phi_outer ./ sum_Phi
    Delta[strong, weak] = phi_cross
    Delta[weak, strong] = phi_cross'

    cj12 = n * n' .- Delta
    F1 = n * h' .+ Delta
    F2 = h * n' .+ Delta
    root_G = sqrt.(max.(G, 0.0))
    ck12 = zeros(length(n), length(n))
    ck12[strong, strong] = root_G[strong] * root_G[strong]'
    ck12[weak, weak] = -(root_G[weak] * root_G[weak]')
    cross_ck = sqrt.(F1[strong, weak] .* F2[strong, weak])
    ck12[strong, weak] = cross_ck
    ck12[weak, strong] = cross_ck'

    two_electrons = nbeta == 1 && nalpha == 1
    if isnothing(dn_dgamma)
        if !two_electrons
            ck12 .+= cj12
            cj12 .*= 2.0
        end
        return cj12, ck12
    end

    dh_dgamma = -dn_dgamma
    nv = size(dn_dgamma, 2)
    D_S = vec(sum(dh_dgamma[strong, :], dims = 1))
    D_exp_S = -exp_S .* D_S
    D_G = zeros(length(n), nv)
    D_G[strong, :] = dh_dgamma[strong, :] .* exp_S .+ h[strong] .* D_exp_S'
    D_G[weak, :] = dn_dgamma[weak, :] .* exp_S .+ n[weak] .* D_exp_S'
    D_sum_G = vec(sum(D_G[weak, :], dims = 1))
    D_Phi =
        (1 .- 2 .* n) .* dn_dgamma .+
        D_G .* (G .- sum_G) .+
        G .* (D_G .- D_sum_G')
    D_sum_Phi = vec(sum(D_Phi[weak, :], dims = 1))
    if sum_Phi_raw == 0.0
        D_sum_Phi .= 0.0
    end

    D_Delta = zeros(length(n), length(n), nv)
    D_Delta[strong, strong, :] = _outer_derivative(
        G[strong], G[strong], D_G[strong, :], D_G[strong, :]
    )
    D_Delta[weak, weak, :] = _outer_derivative(
        G[weak], G[weak], D_G[weak, :], D_G[weak, :]
    )
    D_cross = _outer_derivative(
        Phi[strong], Phi[weak], D_Phi[strong, :], D_Phi[weak, :]
    ) ./ sum_Phi
    D_cross .-=
        reshape(phi_outer, length(strong), length(weak), 1) .*
        reshape(D_sum_Phi, 1, 1, nv) ./ sum_Phi^2
    D_Delta[strong, weak, :] = D_cross
    D_Delta[weak, strong, :] = permutedims(D_cross, (2, 1, 3))
    Dcj12 = _outer_derivative(n, n, dn_dgamma, dn_dgamma) .- D_Delta

    D_F1 = _outer_derivative(n, h, dn_dgamma, dh_dgamma) .+ D_Delta
    D_F2 = _outer_derivative(h, n, dh_dgamma, dn_dgamma) .+ D_Delta
    droot_G = zeros(length(n), nv)
    for k = 1:nv
        for i = 1:length(n)
            if root_G[i] > 0.0
                droot_G[i, k] = D_G[i, k] / (2 * root_G[i])
            end
        end
    end

    Dck12 = zeros(length(n), length(n), nv)
    Dck12[strong, strong, :] = _outer_derivative(
        root_G[strong], root_G[strong], droot_G[strong, :], droot_G[strong, :]
    )
    Dck12[weak, weak, :] = -_outer_derivative(
        root_G[weak], root_G[weak], droot_G[weak, :], droot_G[weak, :]
    )

    f1 = F1[strong, weak]
    f2 = F2[strong, weak]
    D_F1_cross = D_F1[strong, weak, :]
    D_F2_cross = D_F2[strong, weak, :]
    D_cross = zeros(length(strong), length(weak), nv)
    for k = 1:nv
        for j = 1:length(weak)
            for i = 1:length(strong)
                D_f1 = abs(f1[i, j]) > 0.0 ? D_F1_cross[i, j, k] / f1[i, j] : 0.0
                D_f2 = abs(f2[i, j]) > 0.0 ? D_F2_cross[i, j, k] / f2[i, j] : 0.0
                D_cross[i, j, k] = 0.5 * cross_ck[i, j] * (D_f1 + D_f2)
            end
        end
    end
    Dck12[strong, weak, :] = D_cross
    Dck12[weak, strong, :] = permutedims(D_cross, (2, 1, 3))

    if !two_electrons
        ck12 .+= cj12
        cj12 .*= 2.0
        Dck12 .+= Dcj12
        Dcj12 .*= 2.0
    end
    return cj12, ck12, Dcj12, Dck12
end

function CJCKD6(n, no1, ndoc, nsoc, nbeta, nalpha, ndns, ncwo)
    return _pnof6_coefficients(n, nbeta, nalpha)
end

function der_CJCKD6(n, dn_dgamma, no1, ndoc, nalpha, nbeta, nv, nbf5, ndns, ncwo)
    _, _, Dcj12, Dck12 = _pnof6_coefficients(n, nbeta, nalpha, dn_dgamma)
    return 0.5 .* Dcj12, 0.5 .* Dck12
end

function CJCKD4(n, no1, ndoc, nsoc, nbeta, nalpha, ndns, ncwo)
    """PNOF4 coefficients C^J and C^K that multiply J and K integrals

    E = 2sum_p n_pH_p + sum_{pq}' C^J_{pq}J_{qp} - sum_{pq}' C^K_{pq}K_{qp}

    T = (1-S_F)/S_F
    R_pq = h_p n_q/S_F; p in occ, q in vir

    Delta_{pq} = begin{cases}
                 h_p h_q   & if p in occ, q in occ
                 T h_p n_q & if p in occ, q in vir
                 T n_p h_q & if p in vir, q in occ
                 n_p n_q   & if p in vir, q in vir
               end{cases}

    Pi_{pq} = begin{cases}
                -sqrt{h_p h_q}                     & if p in occ, q in occ
                -sqrt{R_pq} sqrt{n_p - n_q + R_pq} & if p in occ, q in vir
                -sqrt{R_qp} sqrt{n_q - n_p + R_qp} & if p in vir, q in occ
                 sqrt{n_p n_q}                     & if p in vir, q in vir
               end{cases}

    C^J = 2(n_pn_q - Delta_pq)
    C^K = n_pn_q - Delta_pq - Pi_pq
    """

    nbf5 = size(n)[1]

    h = 1 .- n
    S_F = sum(h[1:ndoc])

    T = (1 - S_F) / S_F
    R = (h[1:ndoc] * n[(ndoc+1):end]') / S_F

    Delta = zeros(nbf5, nbf5)
    Delta[1:ndoc, 1:ndoc] = h[1:ndoc] * h[1:ndoc]'
    Delta[1:ndoc, (ndoc+1):end] = (1 - S_F) / S_F * h[1:ndoc] * n[(ndoc+1):end]'
    Delta[(ndoc+1):end, 1:ndoc] = (1 - S_F) / S_F * n[(ndoc+1):end] * h[1:ndoc]'
    Delta[(ndoc+1):end, (ndoc+1):end] = n[(ndoc+1):end] * n[(ndoc+1):end]'

    Pi = zeros(nbf5, nbf5)
    Pi[1:ndoc, 1:ndoc] = -sqrt.(h[1:ndoc] * h[1:ndoc]')
    Pi[1:ndoc, (ndoc+1):end] =
        -sqrt.((h[1:ndoc] * n[(ndoc+1):end]') / S_F) .*
        sqrt.((n[1:ndoc] .- n[(ndoc+1):end]') .+ R)
    Pi[(ndoc+1):end, 1:ndoc] =
        -sqrt.((n[(ndoc+1):end] * h[1:ndoc]') / S_F) .*
        sqrt.(-(n[(ndoc+1):end] .- n[1:ndoc]') .+ R')
    Pi[(ndoc+1):end, (ndoc+1):end] = sqrt.(n[(ndoc+1):end] * n[(ndoc+1):end]')

    cj12 = 2 * ((n * n') - Delta)
    ck12 = (n * n') - Delta - Pi

    return cj12, ck12
end

function der_CJCKD4(n, dn_dgamma, no1, ndoc, nalpha, nv, nbf5, ndns, ncwo)
    """PNOF4 coefficients DC^J and DC^K that multiply J and K integrals

    dE/dgamma_g = 2sum_p dn_p/dgamma_g H_p 
                  +sum_{pq} dC^J_{pq}/dgamma_g J_{qp}
                  -sum_{pq} dC^K_{pq}/dgamma_g K_{qp}

    T = (1-S_F)/S_F
    R_pq = h_p n_q/S_F; p in occ, q in vir

    dS_F/dx_g = - sum_p^F dn_p/dx_g
    dT/dx_g = -(dS_F/dx_g)/S_F^2
    dR_pq/dx_g = [(dh_p/dx_g n_q + h_p dn_q/dx_g) S_F - (h_p n_q) dS_F/dx_g ] / S_F^2

    dDelta_{pq}/dx_g = begin{cases}
                 dh_p/dx_g h_q + h_p dh_q/dx_g                       & if p in occ, q in occ
                 dT/dx_g h_p n_q + T dh_p/dx_g n_q + T h_p dn_q/dx_g & if p in occ, q in vir
                 dT/dx_g n_p h_q + T dn_p/dx_g h_q + T n_p dh_q/dx_g & if p in vir, q in occ
                 dn_p/dx_g n_q + n_p dn_q/dx_g                       & if p in vir, q in vir
               end{cases}

    dPi_{pq}/dx_g = begin{cases}
      -1/2*(1/sqrt{h_p} dh_p/dx_g sqrt{h_q} + sqrt{h_p} 1/sqrt{h_q} dh_q/dx_g )  & if p in occ, q in occ
      -((1/2sqrt{R_pq}) dR_pq/dx_g sqrt{n_p - n_q + R_pq} + sqrt{R_pq}(dn_p/dx_g - dn_q/dx_g + dR_pq/dx_g)/(2sqrt{n_q-n_p+R_pq})) & if p in occ, q in vir
      -((1/2sqrt{R_qp}) dR_qp/dx_g sqrt{n_q - n_p + R_pq} + sqrt{R_qp}(dn_q/dx_g - dn_p/dx_g + dR_qp/dx_g)/(2sqrt{n_p-n_q+R_qp})) & if p in vir, q in occ
      1/2*(1/sqrt{n_p} dn_p/dx_g sqrt{n_q} + sqrt{n_p} 1/sqrt{n_q} dn_q/dx_g )  & if p in vir, q in vir
      end{cases}

    """

    nbf5 = size(n)[1]

    h = 1 .- n
    dh_dgamma = -dn_dgamma

    S_F = max(sum(h[1:ndoc]), 1e-7)
    D_S_F = zeros(nv)
    for k = 1:nv
        D_S_F[k] = sum(dh_dgamma[1:ndoc, k])
    end
    T = (1 - S_F) / S_F
    D_T = zeros(nv)
    for k = 1:nv
        D_T[k] = (-D_S_F[k] / S_F^2)
    end

    R = (h[1:ndoc] * n[(ndoc+1):end]') / S_F
    D_R = zeros(ndoc, nbf5 - ndoc, nv)
    for k = 1:nv
        D_R[1:end, 1:end, k] =
            (
                (
                    (dh_dgamma[1:ndoc, k] * n[(ndoc+1):end]') .+
                    (h[1:ndoc] * dn_dgamma[(ndoc+1):end, k]')
                ) * S_F .- (h[1:ndoc] * n[(ndoc+1):end]') * D_S_F[k]
            ) / S_F^2
    end

    D_Delta = zeros(nbf5, nbf5, nv)
    for k = 1:nv
        D_Delta[1:ndoc, 1:ndoc, k] = dh_dgamma[1:ndoc, k] * h[1:ndoc]'
        D_Delta[1:ndoc, (ndoc+1):end, k] =
            D_T[k] .* (h[1:ndoc] * n[(ndoc+1):end]') .+
            T .* (dh_dgamma[1:ndoc, k] * n[(ndoc+1):end]')
        D_Delta[(ndoc+1):end, 1:ndoc, k] = T * (dn_dgamma[(ndoc+1):end, k] * h[1:ndoc]')
        D_Delta[(ndoc+1):end, (ndoc+1):end, k] =
            dn_dgamma[(ndoc+1):end, k] * n[(ndoc+1):end]'
    end

    D_Pi = zeros(nbf5, nbf5, nv)
    for k = 1:nv
        D_Pi[1:ndoc, 1:ndoc, k] =
            -(1 ./ max.(2 * sqrt.(h[1:ndoc]), 1e-7) .* dh_dgamma[1:ndoc, k]) *
            sqrt.(h[1:ndoc])'
        D_Pi[1:ndoc, (ndoc+1):end, k] = -(
            1 ./ max.(2 * sqrt.(R), 1e-7) .* D_R[1:end, 1:end, k] .*
            sqrt.((n[1:ndoc] .- n[(ndoc+1):end]') .+ R) .+
            sqrt.(R) .* (
                (dn_dgamma[1:ndoc, k] .- dn_dgamma[(ndoc+1):end, k]') .+
                D_R[1:end, 1:end, k]
            ) ./ max.(2 * sqrt.((n[1:ndoc] * n[(ndoc+1):end]') .+ R), 1e-7)
        )
        D_Pi[(ndoc+1):end, (ndoc+1):end, k] =
            (1 ./ max.(2 * sqrt.(n[(ndoc+1):end]), 1e-7) .* dn_dgamma[(ndoc+1):end, k]) *
            (sqrt.(n[(ndoc+1):end]))'
    end

    Dcj12r = zeros(nbf5, nbf5, nv)
    Dck12r = zeros(nbf5, nbf5, nv)
    for k = 1:nv
        Dcj12r[1:end, 1:end, k] =
            2 * ((dn_dgamma[1:end, k] * n') - D_Delta[1:end, 1:end, k])
        Dck12r[1:end, 1:end, k] =
            (dn_dgamma[1:end, k] * n') - D_Delta[1:end, 1:end, k] - D_Pi[1:end, 1:end, k]
    end

    return Dcj12r, Dck12r
end

function CJCKD5(n, no1, ndoc, nsoc, nbeta, nalpha, ndns, ncwo)

    # Interpair Electron correlation #

    @tullio cj12[i, j] := 2 * n[i] * n[j]
    @tullio ck12[i, j] := n[i] * n[j]

    # Intrapair Electron Correlation #

    if nsoc > 1
        n_beta_alpha = view(n, (nbeta+1):nalpha)
        ck12_beta_alpha = view(ck12, (nbeta+1):nalpha, (nbeta+1):nalpha)
        @tullio ck12_beta_alpha[i, j] = 2 * n_beta_alpha[i] * n_beta_alpha[j]
    end

    for l = 1:ndoc
        ldx = no1 + l
        # inicio y fin de los orbitales acoplados a los fuertemente ocupados
        ll = no1 + ndns + (ndoc - l) + 1
        ul = ll + ndoc * (ncwo - 1)

        cj12[ldx, ll:ndoc:ul] .= 0
        cj12[ll:ndoc:ul, ldx] .= 0

        cj12[ll:ndoc:ul, ll:ndoc:ul] .= 0

        ck12[ldx, ll:ndoc:ul] .= sqrt.(n[ldx] * n[ll:ndoc:ul])
        ck12[ll:ndoc:ul, ldx] .= sqrt.(n[ldx] * n[ll:ndoc:ul])

        ck12_ww = view(ck12, ll:ndoc:ul, ll:ndoc:ul)
        n_ww = view(n, ll:ndoc:ul)
        @tullio ck12_ww[i, j] = -sqrt(n_ww[i] * n_ww[j])
    end

    return cj12, ck12

end

function der_CJCKD5(n, dn_dgamma, no1, ndoc, nalpha, nv, nbf5, ndns, ncwo)

    # Interpair Electron correlation #

    @tullio Dcj12r[i, j, k] := 2 * dn_dgamma[i, k] * n[j]
    @tullio Dck12r[i, j, k] := dn_dgamma[i, k] * n[j]

    # Intrapair Electron Correlation

    for l = 1:ndoc
        ldx = no1 + l

        # inicio y fin de los orbitales acoplados a los fuertemente ocupados
        ll = no1 + ndns + (ndoc - l) + 1
        ul = ll + ndoc * (ncwo - 1)

        Dcj12r[ldx, ll:ndoc:ul, 1:nv] .= 0
        Dcj12r[ll:ndoc:ul, ldx, 1:nv] .= 0

        Dcj12r[ll:ndoc:ul, ll:ndoc:ul, 1:nv] .= 0

        a = max(n[ldx], 10^-15)
        b = n[ll:ndoc:ul]
        b[b .< 10^-15] .= 10^-15

        Dck12r_occ_cwo = view(Dck12r, ldx, ll:ndoc:ul, 1:nv)
        Dck12r_cwo_occ = view(Dck12r, ll:ndoc:ul, ldx, 1:nv)
        Dck12r_cwo_cwo = view(Dck12r, ll:ndoc:ul, ll:ndoc:ul, 1:nv)
        n_cwo = view(n, ll:ndoc:ul)
        n_occ = n[ldx]
        dn_dgamma_occ = view(dn_dgamma, ldx, 1:nv)
        dn_dgamma_cwo = view(dn_dgamma, ll:ndoc:ul, 1:nv)
        @tullio Dck12r_occ_cwo[i, j] =
            1 / 2 * 1 / sqrt(a) * dn_dgamma_occ[j] * sqrt(n_cwo[i])
        @tullio Dck12r_cwo_occ[i, j] =
            1 / 2 * 1 / sqrt(b[i]) * dn_dgamma_cwo[i, j] * sqrt(n_occ)
        @tullio Dck12r_cwo_cwo[i, j, k] =
            -1 / 2 * 1 / sqrt(b[i]) * dn_dgamma_cwo[i, k] * sqrt(n_cwo[j])

    end
    return Dcj12r, Dck12r

end

function CJCKD7(
    n::Vector{Float64},
    ista::Int64,
    no1::Int64,
    ndoc::Int64,
    nsoc::Int64,
    nbeta::Int64,
    nalpha::Int64,
    ndns::Int64,
    ncwo::Int64,
)

    if ista == 0
        fi = n .* (1 .- n)
        fi[fi .<= 0] .= 0
        fi = sqrt.(fi)
    else
        fi = 2 * n .* (1 .- n)
    end

    # Interpair Electron correlation #

    @tullio grad=false cj12[i, j] := 2 * n[i] * n[j]
    @tullio grad=false ck12[i, j] := n[i] * n[j] + fi[i] * fi[j]

    # Intrapair Electron Correlation

    if nsoc > 1
        n_beta_alpha = view(n, (nbeta+1):nalpha)
        ck12_beta_alpha = view(ck12, (nbeta+1):nalpha, (nbeta+1):nalpha)
        @tullio grad=false ck12_beta_alpha[i, j] = 2 * n_beta_alpha[i] * n_beta_alpha[j]
    end

    for l = 1:ndoc
        ldx = no1 + l
        # inicio y fin de los orbitales acoplados a los fuertemente ocupados
        ll = no1 + ndns + (ndoc - l) + 1
        ul = ll + ndoc * (ncwo - 1)

        cj12[ldx, ll:ndoc:ul] .= 0
        cj12[ll:ndoc:ul, ldx] .= 0

        cj12[ll:ndoc:ul, ll:ndoc:ul] .= 0

        ck12[ldx, ll:ndoc:ul] .= sqrt.(n[ldx] * n[ll:ndoc:ul])
        ck12[ll:ndoc:ul, ldx] .= sqrt.(n[ldx] * n[ll:ndoc:ul])

        ck12_ww = view(ck12, ll:ndoc:ul, ll:ndoc:ul)
        n_ww = view(n, ll:ndoc:ul)
        @tullio grad=false ck12_ww[i, j] = -sqrt(n_ww[i] * n_ww[j])
    end

    return cj12, ck12

end

function der_CJCKD7(
    n::Vector{Float64},
    ista::Int64,
    dn_dgamma::Matrix{Float64},
    no1::Int64,
    ndoc::Int64,
    nalpha::Int64,
    nv::Int64,
    nbf5::Int64,
    ndns::Int64,
    ncwo::Int64,
)

    if ista == 0
        fi = n .* (1 .- n)
        fi[fi .<= 0] .= 0
        fi = sqrt.(fi)
    else
        fi = 2 * n .* (1 .- n)
    end

    dfi_dgamma = zeros(nbf5, nv)
    for i = (no1+1):nbf5
        a = max(fi[i], 10^-15)
        for k = 1:nv
            if ista == 0
                dfi_dgamma[i, k] = 1 / (2 * a) * (1 - 2 * n[i]) * dn_dgamma[i, k]
            else
                dfi_dgamma[i, k] = 2 * (1 - 2 * n[i]) * dn_dgamma[i, k]
            end
        end
    end

    # Interpair Electron correlation #

    @tullio grad=false Dcj12r[i, j, k] := 2 * dn_dgamma[i, k] * n[j]
    @tullio grad=false Dck12r[i, j, k] := dn_dgamma[i, k] * n[j] + dfi_dgamma[i, k] * fi[j]

    # Intrapair Electron Correlation

    for l = 1:ndoc
        ldx = no1 + l

        # inicio y fin de los orbitales acoplados a los fuertemente ocupados
        ll = no1 + ndns + (ndoc - l) + 1
        ul = ll + ndoc * (ncwo - 1)

        Dcj12r[ldx, ll:ndoc:ul, 1:nv] .= 0
        Dcj12r[ll:ndoc:ul, ldx, 1:nv] .= 0

        Dcj12r[ll:ndoc:ul, ll:ndoc:ul, 1:nv] .= 0

        a = max(n[ldx], 10^-15)
        b = n[ll:ndoc:ul]
        b[b .< 10^-15] .= 10^-15

        Dck12r_occ_cwo = view(Dck12r, ldx, ll:ndoc:ul, 1:nv)
        Dck12r_cwo_occ = view(Dck12r, ll:ndoc:ul, ldx, 1:nv)
        Dck12r_cwo_cwo = view(Dck12r, ll:ndoc:ul, ll:ndoc:ul, 1:nv)
        n_cwo = view(n, ll:ndoc:ul)
        n_occ = n[ldx]
        dn_dgamma_occ = view(dn_dgamma, ldx, 1:nv)
        dn_dgamma_cwo = view(dn_dgamma, ll:ndoc:ul, 1:nv)
        @tullio grad=false Dck12r_occ_cwo[i, j] =
            1 / 2 * 1 / sqrt(a) * dn_dgamma_occ[j] * sqrt(n_cwo[i])
        @tullio grad=false Dck12r_cwo_occ[i, j] =
            1 / 2 * 1 / sqrt(b[i]) * dn_dgamma_cwo[i, j] * sqrt(n_occ)
        @tullio grad=false Dck12r_cwo_cwo[i, j, k] =
            -1 / 2 * 1 / sqrt(b[i]) * dn_dgamma_cwo[i, k] * sqrt(n_cwo[j])

    end
    return Dcj12r, Dck12r

end

function CJCKD8(n, no1, ndoc, nsoc, nbeta, nalpha, ndns, ncwo, h_cut, ista)

    # ista = 0 GNOF
    # ista = 1 GNOFm (with N<F static interpair interactions)
    # ista = 2 GNOFs (with N<F static interpair interactions and phi = 0.9 sqrt(n*(1-n)) )
    # ista = 2 GNOFmsta (with N<F static interpair interactions and phi = a (n*(1-n))^0.55 )
    # ista = 3 GNOFmodulated (with N<F static interpair interactions and phi = exp(-(n-0.5)^2) sqrt(n(1-n)) )

    nbf5 = size(n)[1]

    #h_cut = p.h_cut#0.02*sqrt(2.0)
    n_d = zeros(nbf5)

    c = 1.0
    if ista == 5
        c = 0.8
    end

    for i = 1:ndoc
        idx = no1 + i
        # inicio y fin de los orbitales acoplados a los fuertemente ocupados
        ll = no1 + ndns + (ndoc - i) + 1
        ul = ll + ndoc * (ncwo - 1)

        h = 1.0 - n[idx]
        coc = h / h_cut
        arg = -coc^2
        F = c*exp(arg)  # ! Hd/Hole
        n_d[idx] = n[idx] * F
        n_d[ll:ndoc:ul] = n[ll:ndoc:ul] * F  # ROd = RO*Hd/Hole

    end

    n_d12 = sqrt.(n_d)
    fi = n .* (1 .- n)
    fi[fi .<= 0] .= 0

    if ista == 0 || ista == 1 || ista == 5
        fi = sqrt.(fi)
    elseif ista == 2
        alpha = 0.9
        fi = alpha * sqrt.(fi)
    elseif ista == 3
        alpha = 0.55
        aa = 2.0^(2.0*alpha-1)
        aa = aa ^ (1/alpha)
        fi = aa * fi
        fi = fi .^ alpha
    elseif ista == 4
        fi = sqrt.(fi) .* exp.(- (n .- 0.5) .^ 2)
    end

    # Interpair Electron correlation #

    @tullio cj12[i, j] := 2 * n[i] * n[j]
    if ista == 0
        @tullio ck12[i, j] := n[i] * n[j]

        ck12_beta_cwo = view(ck12, (no1+1):nbeta, (nalpha+1):nbf5)
        ck12_cwo_beta = view(ck12, (nalpha+1):nbf5, (no1+1):nbeta)
        ck12_cwo_cwo = view(ck12, (nalpha+1):nbf5, (nalpha+1):nbf5)
        fi_beta = view(fi, (no1+1):nbeta)
        fi_cwo = view(fi, (nalpha+1):nbf5)
        @tullio ck12_beta_cwo[i, j] += fi_beta[i] * fi_cwo[j]
        @tullio ck12_cwo_beta[i, j] += fi_cwo[i] * fi_beta[j]
        @tullio ck12_cwo_cwo[i, j] += fi_cwo[i] * fi_cwo[j]
        if nsoc > 0
            ck12[(no1+1):nbeta, (nbeta+1):nalpha] .+= 0.5 * fi[(no1+1):nbeta] * 0.5
            ck12[(nbeta+1):nalpha, (no1+1):nbeta] .+= 0.5 * 0.5 * fi[(no1+1):nbeta]'
            ck12[(nbeta+1):nalpha, (nalpha+1):nbf5] .+= 0.5 * fi[(nalpha+1):nbf5]'
            ck12[(nalpha+1):nbf5, (nbeta+1):nalpha] .+= fi[(nalpha+1):nbf5] * 0.5
        end
        if nsoc > 1
            ck12[(nbeta+1):nalpha, (nbeta+1):nalpha] .= 0.5
        end
    elseif ista > 0
        @tullio ck12[i, j] := n[i] * n[j] + fi[i] * fi[j]
        ck12_beta_cwo = view(ck12, (no1+1):nbeta, (nalpha+1):nbf5)
        ck12_cwo_beta = view(ck12, (nalpha+1):nbf5, (no1+1):nbeta)
        ck12_cwo_cwo = view(ck12, (nalpha+1):nbf5, (nalpha+1):nbf5)
    end

    # Intrapair Electron Correlation

    n_d12_beta = view(n_d12, (no1+1):nbeta)
    n_d12_cwo = view(n_d12, (nalpha+1):nbf5)
    n_d_beta = view(n_d, (no1+1):nbeta)
    n_d_cwo = view(n_d, (nalpha+1):nbf5)
    @tullio ck12_beta_cwo[i, j] += n_d12_beta[i] * n_d12_cwo[j] - n_d_beta[i] * n_d_cwo[j]
    @tullio ck12_cwo_beta[i, j] += n_d12_cwo[i] * n_d12_beta[j] - n_d_cwo[i] * n_d_beta[j]
    @tullio ck12_cwo_cwo[i, j] += -n_d12_cwo[i] * n_d12_cwo[j] - n_d_cwo[i] * n_d_cwo[j]

    for l = 1:ndoc
        ldx = no1 + l
        # inicio y fin de los orbitales acoplados a los fuertemente ocupados
        ll = no1 + ndns + (ndoc - l) + 1
        ul = ll + ndoc * (ncwo - 1)

        cj12[ldx, ll:ndoc:ul] .= 0
        cj12[ll:ndoc:ul, ldx] .= 0

        cj12[ll:ndoc:ul, ll:ndoc:ul] .= 0

        ck12[ldx, ll:ndoc:ul] .= sqrt.(n[ldx] * n[ll:ndoc:ul])
        ck12[ll:ndoc:ul, ldx] .= sqrt.(n[ldx] * n[ll:ndoc:ul])

        ck12_ww = view(ck12, ll:ndoc:ul, ll:ndoc:ul)
        n_ww = view(n, ll:ndoc:ul)
        @tullio ck12_ww[i, j] = -sqrt(n_ww[i] * n_ww[j])
    end

    return cj12, ck12

end

function der_CJCKD8(
    n,
    dn_dgamma,
    no1,
    ndoc,
    nalpha,
    nbeta,
    nv,
    nbf5,
    ndns,
    ncwo,
    nsoc,
    h_cut,
    ista,
)

    nbf5 = size(n)[1]

    #h_cut = p.h_cut#0.02*sqrt(2.0)
    n_d = zeros(nbf5)
    dn_d_dgamma = zeros(nbf5, nv)
    dn_d12_dgamma = zeros(nbf5, nv)

    c = 1.0
    if ista == 5
        c = 0.8
    end
    for i = 1:ndoc
        idx = no1 + i
        # inicio y fin de los orbitales acoplados a los fuertemente ocupados
        ll = no1 + ndns + (ndoc - i) + 1
        ul = ll + ndoc * (ncwo - 1)

        h_idx = 1.0 - n[idx]
        coc = h_idx / h_cut
        arg = -coc^2
        F_idx = c * exp(arg)                # Hd/Hole
        n_d[idx] = n[idx] * F_idx
        n_d[ll:ndoc:ul] = n[ll:ndoc:ul] * F_idx      # n_d = RO*Hd/Hole
        dn_d_dgamma[idx, 1:nv] .=
            F_idx * dn_dgamma[idx, 1:nv] .* (1 - n[idx] * (-2 * coc / h_cut))
        dn_d_dgamma[ll:ndoc:ul, 1:nv] .= F_idx * dn_dgamma[ll:ndoc:ul, 1:nv]
        dn_d_dgamma_cwo_v = view(dn_d_dgamma, ll:ndoc:ul, 1:nv)
        dn_dgamma_v = view(dn_dgamma, idx, 1:nv)
        n_cwo = view(n, ll:ndoc:ul)
        @tullio dn_d_dgamma_cwo_v[i, j] +=
            F_idx * (2 * coc / h_cut) * n_cwo[i] * dn_dgamma_v[j]
    end

    n_d12 = sqrt.(n_d)
    dn_d12_dgamma = 0.5 * dn_d_dgamma ./ max.(n_d12, 10^-15)

    fi = n .* (1 .- n)
    fi[fi .<= 0] .= 0

    dfi_dgamma = zeros(nbf5, nv)
    if ista == 0 || ista == 1 || ista == 5
        fi = sqrt.(fi)
        for i = (no1+1):nbf5
            a = max(fi[i], 10^-15)
            for k = 1:nv
                dfi_dgamma[i, k] = 1 / (2 * a) * (1 - 2 * n[i]) * dn_dgamma[i, k]
            end
        end
    elseif ista == 2
        alpha = 0.9
        fi = alpha * sqrt.(fi)
        for i = (no1+1):nbf5
            a = max(fi[i], 10^-15)
            for k = 1:nv
                dfi_dgamma[i, k] = alpha^2 / (2 * a) * (1 - 2 * n[i]) * dn_dgamma[i, k]
            end
        end
    elseif ista == 3
        alpha = 0.55
        aa = 2.0^(2.0*alpha-1)
        aa = aa ^ (1/alpha)
        fi = aa * fi
        fi = fi .^ alpha
        for i = (no1+1):nbf5
            a = max(aa * n[i] * (1 - n[i]), 10^-15)
            for k = 1:nv
                dfi_dgamma[i, k] =
                    alpha * a^(alpha - 1) * aa * (1 - 2 * n[i]) * dn_dgamma[i, k]
            end
        end
    elseif ista == 4
        fi = sqrt.(fi)
        for i = (no1+1):nbf5
            a = max(fi[i], 10^-15)
            for k = 1:nv
                dfi_dgamma[i, k] =
                    1 / (2 * a) * (1 - 2 * n[i]) * dn_dgamma[i, k] * exp(-(n[i] - 0.5)^2)
                dfi_dgamma[i, k] +=
                    - fi[i] * 2 * (n[i] - 0.5) * dn_dgamma[i, k] * exp(-(n[i] - 0.5)^2)
            end
        end
        fi = fi .* exp.(- (n .- 0.5) .^ 2)
    end

    # Interpair Electron correlation #

    @tullio Dcj12r[i, j, k] := 2 * dn_dgamma[i, k] * n[j]
    @tullio Dck12r[i, j, k] := dn_dgamma[i, k] * n[j]

    if ista==0
        Dck12r_beta_cwo = view(Dck12r, (no1+1):nbeta, (nalpha+1):nbf5, 1:nv)
        Dck12r_cwo_beta = view(Dck12r, (nalpha+1):nbf5, (no1+1):nbeta, 1:nv)
        Dck12r_cwo_cwo = view(Dck12r, (nalpha+1):nbf5, (nalpha+1):nbf5, 1:nv)
        fi_beta = view(fi, (no1+1):nbeta)
        fi_cwo = view(fi, (nalpha+1):nbf5)
        dfi_beta = view(dfi_dgamma, (no1+1):nbeta, 1:nv)
        dfi_cwo = view(dfi_dgamma, (nalpha+1):nbf5, 1:nv)
        @tullio Dck12r_beta_cwo[i, j, k] += dfi_beta[i, k] * fi_cwo[j]
        @tullio Dck12r_cwo_beta[i, j, k] += fi_beta[j] * dfi_cwo[i, k]
        @tullio Dck12r_cwo_cwo[i, j, k] += fi_cwo[j] * dfi_cwo[i, k]

        if nsoc > 0
            Dck12r_beta_alpha = view(Dck12r, (no1+1):nbeta, (nbeta+1):nalpha, 1:nv)
            Dck12r_cwo_alpha = view(Dck12r, (nalpha+1):nbf5, (nbeta+1):nalpha, 1:nv)
            dfi_cwo = view(dfi_dgamma, (nalpha+1):nbf5, 1:nv)
            @tullio Dck12r_beta_alpha[i, j, k] += 0.5 * dfi_beta[i, k] * 0.5
            @tullio Dck12r_cwo_alpha[i, j, k] += dfi_cwo[i, k] * 0.5
        end

        if nsoc > 1
            Dck12r[(nbeta+1):nalpha, (nbeta+1):nalpha, 1:nv] .= 0.0
        end
    elseif ista>0
        @tullio Dck12r[i, j, k] := dn_dgamma[i, k] * n[j] + dfi_dgamma[i, k] * fi[j]
        Dck12r_beta_cwo = view(Dck12r, (no1+1):nbeta, (nalpha+1):nbf5, 1:nv)
        Dck12r_cwo_beta = view(Dck12r, (nalpha+1):nbf5, (no1+1):nbeta, 1:nv)
        Dck12r_cwo_cwo = view(Dck12r, (nalpha+1):nbf5, (nalpha+1):nbf5, 1:nv)
        if nsoc > 1
            Dck12r[(nbeta+1):nalpha, (nbeta+1):nalpha, 1:nv] .= 0.0
        end
    end

    n_d12_beta = view(n_d12, (no1+1):nbeta)
    n_d12_cwo = view(n_d12, (nalpha+1):nbf5)
    n_d_beta = view(n_d, (no1+1):nbeta)
    n_d_cwo = view(n_d, (nalpha+1):nbf5)
    dn_d12_beta = view(dn_d12_dgamma, (no1+1):nbeta, 1:nv)
    dn_d12_cwo = view(dn_d12_dgamma, (nalpha+1):nbf5, 1:nv)
    dn_d_beta = view(dn_d_dgamma, (no1+1):nbeta, 1:nv)
    dn_d_cwo = view(dn_d_dgamma, (nalpha+1):nbf5, 1:nv)
    @tullio Dck12r_beta_cwo[i, j, k] +=
        dn_d12_beta[i, k] * n_d12_cwo[j] - dn_d_beta[i, k] * n_d_cwo[j]
    @tullio Dck12r_cwo_beta[i, j, k] +=
        n_d12_beta[j] * dn_d12_cwo[i, k] - n_d_beta[j] * dn_d_cwo[i, k]
    @tullio Dck12r_cwo_cwo[i, j, k] +=
        -n_d12_cwo[j] * dn_d12_cwo[i, k] - n_d_cwo[j] * dn_d_cwo[i, k]

    # Intrapair Electron Correlation

    for l = 1:ndoc
        ldx = no1 + l

        # inicio y fin de los orbitales acoplados a los fuertemente ocupados
        ll = no1 + ndns + (ndoc - l) + 1
        ul = ll + ndoc * (ncwo - 1)

        Dcj12r[ldx, ll:ndoc:ul, 1:nv] .= 0
        Dcj12r[ll:ndoc:ul, ldx, 1:nv] .= 0

        Dcj12r[ll:ndoc:ul, ll:ndoc:ul, 1:nv] .= 0

        a = max(n[ldx], 10^-15)
        b = n[ll:ndoc:ul]
        b[b .< 10^-15] .= 10^-15

        Dck12r_occ_cwo = view(Dck12r, ldx, ll:ndoc:ul, 1:nv)
        Dck12r_cwo_occ = view(Dck12r, ll:ndoc:ul, ldx, 1:nv)
        Dck12r_cwo_cwo = view(Dck12r, ll:ndoc:ul, ll:ndoc:ul, 1:nv)
        n_cwo = view(n, ll:ndoc:ul)
        n_occ = n[ldx]
        dn_dgamma_occ = view(dn_dgamma, ldx, 1:nv)
        dn_dgamma_cwo = view(dn_dgamma, ll:ndoc:ul, 1:nv)
        @tullio Dck12r_occ_cwo[i, j] =
            1 / 2 * 1 / sqrt(a) * dn_dgamma_occ[j] * sqrt(n_cwo[i])
        @tullio Dck12r_cwo_occ[i, j] =
            1 / 2 * 1 / sqrt(b[i]) * dn_dgamma_cwo[i, j] * sqrt(n_occ)
        @tullio Dck12r_cwo_cwo[i, j, k] =
            -1 / 2 * 1 / sqrt(b[i]) * dn_dgamma_cwo[i, k] * sqrt(n_cwo[j])

    end

    return Dcj12r, Dck12r

end

function CJCKD9(n, no1, ndoc, nsoc, nbeta, nalpha, ndns, ncwo, h_cut)

    nbf5 = size(n)[1]

    #h_cut = p.h_cut#0.02*sqrt(2.0)
    n_d = zeros(nbf5)

    for i = 1:ndoc
        idx = no1 + i
        # inicio y fin de los orbitales acoplados a los fuertemente ocupados
        ll = no1 + ndns + (ndoc - i) + 1
        ul = ll + ndoc * (ncwo - 1)

        h = 1.0 - n[idx]
        coc = h / h_cut
        arg = -coc^2
        F = exp(arg)  # ! Hd/Hole
        n_d[idx] = n[idx] * F
        n_d[ll:ndoc:ul] = n[ll:ndoc:ul] * F  # ROd = RO*Hd/Hole

    end

    n_d12 = sqrt.(n_d)
    fi = n .* (1 .- n)
    fi[fi .<= 0] .= 0
    fi = sqrt.(fi)

    # Interpair Electron correlation #

    @tullio cj12[i, j] := 2 * n[i] * n[j]

    #@tullio ck12[i,j] := n[i]*n[j]
    @tullio ck12[i, j] := n[i] * n[j] + fi[i] * fi[j]
    ck12_beta_cwo = view(ck12, (no1+1):nbeta, (nalpha+1):nbf5)
    ck12_cwo_beta = view(ck12, (nalpha+1):nbf5, (no1+1):nbeta)
    ck12_cwo_cwo = view(ck12, (nalpha+1):nbf5, (nalpha+1):nbf5)
    #fi_beta = view(fi,no1+1:nbeta)
    #fi_cwo = view(fi,nalpha+1:nbf5)
    #@tullio ck12_beta_cwo[i,j] += fi_beta[i]*fi_cwo[j]
    #@tullio ck12_cwo_beta[i,j] += fi_cwo[i]*fi_beta[j]
    #@tullio ck12_cwo_cwo[i,j] += fi_cwo[i]*fi_cwo[j]

    # Intrapair Electron Correlation

    #    ck12[no1+1:nbeta,nbeta+1:nalpha] .+= 0.5*fi[no1+1:nbeta]*0.5
    #    ck12[nbeta+1:nalpha,no1+1:nbeta] .+= 0.5*0.5*fi[no1+1:nbeta]'
    #    ck12[nbeta+1:nalpha,nalpha+1:nbf5] .+= 0.5*fi[nalpha+1:nbf5]'
    #    ck12[nalpha+1:nbf5,nbeta+1:nalpha] .+= fi[nalpha+1:nbf5]*0.5
    #end

    if nsoc > 1
        ck12[(nbeta+1):nalpha, (nbeta+1):nalpha] .= 0.5
    end

    n_d12_beta = view(n_d12, (no1+1):nbeta)
    n_d12_cwo = view(n_d12, (nalpha+1):nbf5)
    n_d_beta = view(n_d, (no1+1):nbeta)
    n_d_cwo = view(n_d, (nalpha+1):nbf5)
    @tullio ck12_beta_cwo[i, j] += n_d12_beta[i] * n_d12_cwo[j] - n_d_beta[i] * n_d_cwo[j]
    @tullio ck12_cwo_beta[i, j] += n_d12_cwo[i] * n_d12_beta[j] - n_d_cwo[i] * n_d_beta[j]
    @tullio ck12_cwo_cwo[i, j] += -n_d12_cwo[i] * n_d12_cwo[j] - n_d_cwo[i] * n_d_cwo[j]

    for l = 1:ndoc
        ldx = no1 + l
        # inicio y fin de los orbitales acoplados a los fuertemente ocupados
        ll = no1 + ndns + (ndoc - l) + 1
        ul = ll + ndoc * (ncwo - 1)

        cj12[ldx, ll:ndoc:ul] .= 0
        cj12[ll:ndoc:ul, ldx] .= 0

        cj12[ll:ndoc:ul, ll:ndoc:ul] .= 0

        ck12[ldx, ll:ndoc:ul] .= sqrt.(n[ldx] * n[ll:ndoc:ul])
        ck12[ll:ndoc:ul, ldx] .= sqrt.(n[ldx] * n[ll:ndoc:ul])

        ck12_ww = view(ck12, ll:ndoc:ul, ll:ndoc:ul)
        n_ww = view(n, ll:ndoc:ul)
        @tullio ck12_ww[i, j] = -sqrt(n_ww[i] * n_ww[j])
    end

    return cj12, ck12

end

function der_CJCKD9(
    n,
    dn_dgamma,
    no1,
    ndoc,
    nalpha,
    nbeta,
    nv,
    nbf5,
    ndns,
    ncwo,
    nsoc,
    h_cut,
)

    nbf5 = size(n)[1]

    #h_cut = p.h_cut#0.02*sqrt(2.0)
    n_d = zeros(nbf5)
    dn_d_dgamma = zeros(nbf5, nv)
    dn_d12_dgamma = zeros(nbf5, nv)

    for i = 1:ndoc
        idx = no1 + i
        # inicio y fin de los orbitales acoplados a los fuertemente ocupados
        ll = no1 + ndns + (ndoc - i) + 1
        ul = ll + ndoc * (ncwo - 1)

        h_idx = 1.0 - n[idx]
        coc = h_idx / h_cut
        arg = -coc^2
        F_idx = exp(arg)                # Hd/Hole
        n_d[idx] = n[idx] * F_idx
        n_d[ll:ndoc:ul] = n[ll:ndoc:ul] * F_idx      # n_d = RO*Hd/Hole
        dn_d_dgamma[idx, 1:nv] .=
            F_idx * dn_dgamma[idx, 1:nv] .* (1 - n[idx] * (-2 * coc / h_cut))
        dn_d_dgamma[ll:ndoc:ul, 1:nv] .= F_idx * dn_dgamma[ll:ndoc:ul, 1:nv]
        dn_d_dgamma_cwo_v = view(dn_d_dgamma, ll:ndoc:ul, 1:nv)
        dn_dgamma_v = view(dn_dgamma, idx, 1:nv)
        n_cwo = view(n, ll:ndoc:ul)
        @tullio dn_d_dgamma_cwo_v[i, j] +=
            F_idx * (2 * coc / h_cut) * n_cwo[i] * dn_dgamma_v[j]
    end

    n_d12 = sqrt.(n_d)
    dn_d12_dgamma = 0.5 * dn_d_dgamma ./ max.(n_d12, 10^-15)

    fi = n .* (1 .- n)
    fi[fi .<= 0] .= 0
    fi = sqrt.(fi)

    dfi_dgamma = zeros(nbf5, nv)
    for i = (no1+1):nbf5
        a = max(fi[i], 10^-15)
        for k = 1:nv
            dfi_dgamma[i, k] = 1 / (2 * a) * (1 - 2 * n[i]) * dn_dgamma[i, k]
        end
    end


    # Interpair Electron correlation #

    @tullio Dcj12r[i, j, k] := 2 * dn_dgamma[i, k] * n[j]

    #@tullio Dck12r[i,j,k] := dn_dgamma[i,k]*n[j]
    @tullio Dck12r[i, j, k] := dn_dgamma[i, k] * n[j] + dfi_dgamma[i, k] * fi[j]
    Dck12r_beta_cwo = view(Dck12r, (no1+1):nbeta, (nalpha+1):nbf5, 1:nv)
    Dck12r_cwo_beta = view(Dck12r, (nalpha+1):nbf5, (no1+1):nbeta, 1:nv)
    Dck12r_cwo_cwo = view(Dck12r, (nalpha+1):nbf5, (nalpha+1):nbf5, 1:nv)
    #fi_beta = view(fi,no1+1:nbeta)
    #fi_cwo = view(fi,nalpha+1:nbf5)
    #dfi_beta = view(dfi_dgamma,no1+1:nbeta,1:nv)
    #dfi_cwo = view(dfi_dgamma,nalpha+1:nbf5,1:nv)
    #@tullio Dck12r_beta_cwo[i,j,k] += dfi_beta[i,k]*fi_cwo[j]
    #@tullio Dck12r_cwo_beta[i,j,k] += fi_beta[j]*dfi_cwo[i,k]
    #@tullio Dck12r_cwo_cwo[i,j,k] += fi_cwo[j]*dfi_cwo[i,k]

    #    Dck12r_beta_alpha = view(Dck12r,no1+1:nbeta,nbeta+1:nalpha,1:nv)
    #    Dck12r_cwo_alpha = view(Dck12r,nalpha+1:nbf5,nbeta+1:nalpha,1:nv)
    #    dfi_cwo = view(dfi_dgamma,nalpha+1:nbf5,1:nv)
    #	@tullio Dck12r_beta_alpha[i,j,k] += 0.5*dfi_beta[i,k]*0.5
    #	@tullio Dck12r_cwo_alpha[i,j,k] += dfi_cwo[i,k]*0.5
    #end

    if nsoc > 1
        Dck12r[(nbeta+1):nalpha, (nbeta+1):nalpha, 1:nv] .= 0.0
    end

    n_d12_beta = view(n_d12, (no1+1):nbeta)
    n_d12_cwo = view(n_d12, (nalpha+1):nbf5)
    n_d_beta = view(n_d, (no1+1):nbeta)
    n_d_cwo = view(n_d, (nalpha+1):nbf5)
    dn_d12_beta = view(dn_d12_dgamma, (no1+1):nbeta, 1:nv)
    dn_d12_cwo = view(dn_d12_dgamma, (nalpha+1):nbf5, 1:nv)
    dn_d_beta = view(dn_d_dgamma, (no1+1):nbeta, 1:nv)
    dn_d_cwo = view(dn_d_dgamma, (nalpha+1):nbf5, 1:nv)
    @tullio Dck12r_beta_cwo[i, j, k] +=
        dn_d12_beta[i, k] * n_d12_cwo[j] - dn_d_beta[i, k] * n_d_cwo[j]
    @tullio Dck12r_cwo_beta[i, j, k] +=
        n_d12_beta[j] * dn_d12_cwo[i, k] - n_d_beta[j] * dn_d_cwo[i, k]
    @tullio Dck12r_cwo_cwo[i, j, k] +=
        -n_d12_cwo[j] * dn_d12_cwo[i, k] - n_d_cwo[j] * dn_d_cwo[i, k]

    # Intrapair Electron Correlation

    for l = 1:ndoc
        ldx = no1 + l

        # inicio y fin de los orbitales acoplados a los fuertemente ocupados
        ll = no1 + ndns + (ndoc - l) + 1
        ul = ll + ndoc * (ncwo - 1)

        Dcj12r[ldx, ll:ndoc:ul, 1:nv] .= 0
        Dcj12r[ll:ndoc:ul, ldx, 1:nv] .= 0

        Dcj12r[ll:ndoc:ul, ll:ndoc:ul, 1:nv] .= 0

        a = max(n[ldx], 10^-15)
        b = n[ll:ndoc:ul]
        b[b .< 10^-15] .= 10^-15

        Dck12r_occ_cwo = view(Dck12r, ldx, ll:ndoc:ul, 1:nv)
        Dck12r_cwo_occ = view(Dck12r, ll:ndoc:ul, ldx, 1:nv)
        Dck12r_cwo_cwo = view(Dck12r, ll:ndoc:ul, ll:ndoc:ul, 1:nv)
        n_cwo = view(n, ll:ndoc:ul)
        n_occ = n[ldx]
        dn_dgamma_occ = view(dn_dgamma, ldx, 1:nv)
        dn_dgamma_cwo = view(dn_dgamma, ll:ndoc:ul, 1:nv)
        @tullio Dck12r_occ_cwo[i, j] =
            1 / 2 * 1 / sqrt(a) * dn_dgamma_occ[j] * sqrt(n_cwo[i])
        @tullio Dck12r_cwo_occ[i, j] =
            1 / 2 * 1 / sqrt(b[i]) * dn_dgamma_cwo[i, j] * sqrt(n_occ)
        @tullio Dck12r_cwo_cwo[i, j, k] =
            -1 / 2 * 1 / sqrt(b[i]) * dn_dgamma_cwo[i, k] * sqrt(n_cwo[j])

    end

    return Dcj12r, Dck12r

end

function ocupacion(
    gamma, no1, ndoc, nalpha, nv, nbf5, ndns, ncwo, occ_method, ipnof = nothing
)
    if occ_method == "Trigonometric"
        n, dn_dgamma = ocupacion_trigonometric(
            gamma, no1, ndoc, nalpha, nv, nbf5, ndns, ncwo
        )
    elseif occ_method == "Softmax"
        n, dn_dgamma =
            ocupacion_softmax(gamma, no1, ndoc, nalpha, nv, nbf5, ndns, ncwo)
    elseif occ_method == "EBI"
        indices = ebi_variable_indices(no1, ndoc, ndns, nbf5)
        if length(gamma) != length(indices) || nv != length(indices)
            throw(ArgumentError("EBI gamma and variable subspace sizes are inconsistent"))
        end
        bounded = ipnof in (0, 1, 2, 3)
        n_variable, dn_variable = ocupacion_ebi(gamma, ndoc, bounded)
        n = zeros(nbf5)
        dn_dgamma = zeros(nbf5, nv)
        n[1:no1] .= 1.0
        n[(no1+ndoc+1):(no1+ndns)] .= 0.5
        n[indices] .= n_variable
        dn_dgamma[indices, :] .= dn_variable
    else
        throw(ArgumentError("Unknown occupation method: $occ_method"))
    end
    return n, dn_dgamma
end

function ocupacion_trigonometric(gamma, no1, ndoc, nalpha, nv, nbf5, ndns, ncwo)

    n = zeros(nbf5)
    dni_dgammai = zeros(nbf5)
    dn_dgamma = zeros(nbf5, nv)

    n[1:no1] .= 1

    n[(no1+1):(no1+ndoc)] .= 1 / 2 * (1 .+ (cos.(gamma[1:ndoc])) .^ 2)
    dni_dgammai[(no1+1):(no1+ndoc)] .= -1 / 2 * sin.(2 * gamma[1:ndoc])

    n[(no1+ndoc+1):(no1+ndns)] .= 0.5

    dn_dgamma = zeros(nbf5, nv)
    h = 1 .- n

    for i = 1:ndoc
        ll_n = no1 + ndns + (ndoc - i) + 1
        ul_n = ll_n + ndoc * (ncwo - 1)
        n_pi = @view n[ll_n:ndoc:ul_n]

        ll_gamma = ndoc + (ndoc - i) + 1
        ul_gamma = ll_gamma + ndoc * (ncwo - 2)
        gamma_pi = @view gamma[ll_gamma:ndoc:ul_gamma]

        n_pi .= h[no1+i]
        for kw = 1:(ncwo-1)
            n_pi[kw] *= sin(gamma_pi[kw])^2
            n_pi[(kw+1):end] .*= cos(gamma_pi[kw])^2
        end

        # dn_g/dgamma_g
        dn_dgamma[no1+i, i] = dni_dgammai[no1+i]

        # dn_pi/dgamma_g
        dn_pi_dgamma_g = @view dn_dgamma[ll_n:ndoc:ul_n, i]
        dn_pi_dgamma_g .= -dni_dgammai[no1+i]
        for kw = 1:(ncwo-1)
            dn_pi_dgamma_g[kw] *= sin(gamma_pi[kw])^2
            dn_pi_dgamma_g[(kw+1):end] .*= cos(gamma_pi[kw])^2
        end

        # dn_pi/dgamma_pj (j<i)
        dn_pi_dgamma_pj = @view dn_dgamma[ll_n:ndoc:ul_n, ll_gamma:ndoc:ul_gamma]
        for jw = 1:(ncwo-1)
            dn_pi_dgamma_pj[(jw+1):end, jw] .= n[no1+i] - 1
            for kw = 1:(jw-1)
                dn_pi_dgamma_pj[(jw+1):end, jw] .*= cos(gamma_pi[kw])^2
            end
            dn_pi_dgamma_pj[(jw+1):end, jw] .*= sin(2 * gamma_pi[jw])
            for kw = (jw+1):(ncwo-1)
                dn_pi_dgamma_pj[kw, jw] *= sin(gamma_pi[kw])^2
                dn_pi_dgamma_pj[(kw+1):end, jw] .*= cos(gamma_pi[kw])^2
            end
        end

        # dn_pi/dgamma_pi
        for jw = 1:(ncwo-1)
            dn_pi_dgamma_pj[jw, jw] = 1 - n[no1+i]
        end
        for kw = 1:(ncwo-1)
            dn_pi_dgamma_pj[kw, kw] *= sin(2 * gamma_pi[kw])
            for lw = (kw+1):(ncwo-1)
                dn_pi_dgamma_pj[lw, lw] *= cos(gamma_pi[kw])^2
            end
        end
    end

    return n, dn_dgamma
end

function ocupacion_softmax(gamma, no1, ndoc, nalpha, nv, nbf5, ndns, ncwo)

    n = Vector{Float64}(undef, nbf5)
    dn_dgamma = zeros(nbf5, nv)

    n[1:no1] .= 1                                              # [1,no1]
    n[(no1+ndoc+1):(no1+ndns)] .= 0.5   # (no1+ndoc,no1+ndns]

    exp_gamma = exp.(gamma)

    for i = 1:ndoc

        ll = no1 + ndns + (ndoc - i) + 1
        ul = ll + ndoc * (ncwo - 1)
        n_pi = @view n[ll:ndoc:ul]

        llg = (ndoc - i) + 1
        ulg = llg + ndoc * (ncwo - 1)
        exp_gamma_pi = @view exp_gamma[llg:ndoc:ulg]

        den = 1 + sum(exp_gamma_pi)

        n[no1+i] = 1 / den
        n_pi .= exp_gamma_pi / den

        dn_g_dgamma_pi = @view dn_dgamma[no1 + i, llg:ndoc:ulg]
        dn_g_dgamma_pi .= - n[no1 + i] * n_pi

        dn_pi_dgamma_pi = @view dn_dgamma[ll:ndoc:ul, llg:ndoc:ulg]
        dn_pi_dgamma_pi .= - n_pi * n_pi'

        dn_pi_dgamma_pi = @view dn_dgamma[ll:ndoc:ul, llg:ndoc:ulg]
        dn_pi_dgamma_pi[diagind(dn_pi_dgamma_pi)] += n_pi

    end

    return n, dn_dgamma
end

function _ebi_occupations(shifted)
    return 0.5 .* (1.0 .+ erf.(shifted))
end

function _ebi_chemical_potential(x, N)
    """Solve sum_p n_p(mu) = N with a safeguarded Newton iteration."""
    deviation(mu) = sum(_ebi_occupations(x .+ mu)) - N
    bound = 1.0 + maximum(abs.(x))
    lower, upper = -bound, bound
    f_lower, f_upper = deviation(lower), deviation(upper)
    while f_lower > 0.0 || f_upper < 0.0
        lower *= 2.0
        upper *= 2.0
        if max(abs(lower), abs(upper)) > 1e6
            error("Could not bracket the EBI chemical potential")
        end
        f_lower, f_upper = deviation(lower), deviation(upper)
    end

    mu = 0.0
    for _ = 1:60
        residual = deviation(mu)
        shifted = x .+ mu
        derivative = sum(exp.(-(shifted .^ 2)) ./ sqrt(pi))
        if abs(residual) <= 1e-12 * max(1.0, N) &&
           isfinite(derivative) && derivative > 0.0
            return mu
        end
        if residual > 0.0
            upper = mu
        elseif residual < 0.0
            lower = mu
        else
            # A zero-residual plateau still needs a nonzero Jacobian.
            upper = mu
        end
        candidate = derivative > 0.0 ? mu - residual / derivative : NaN
        if !isfinite(candidate) || candidate <= lower || candidate >= upper
            candidate = (lower + upper) / 2
        end
        if abs(candidate - mu) <= 1e-14
            mu = candidate
            break
        end
        mu = candidate
    end
    if !isfinite(mu) || abs(deviation(mu)) > 1e-11 * max(1.0, N)
        error("EBI chemical potential solve did not satisfy the sum rule")
    end
    return mu
end

function ocupacion_ebi(x, N, enforce_strong_virtual = false)
    """Map EBI variables to occupations and their constrained Jacobian."""
    x = Float64.(x)
    if ndims(x) != 1 || isempty(x) || !all(isfinite, x)
        throw(ArgumentError("EBI variables must be a finite, nonempty one-dimensional array"))
    end
    if !isfinite(N) || N < 0.0 || N > length(x)
        throw(ArgumentError("EBI electron target must be between zero and the variable count"))
    end
    if enforce_strong_virtual && N != round(Int, N)
        throw(ArgumentError("Bounded EBI requires an integer number of strong orbitals"))
    end
    if N == 0.0 || N == length(x)
        return fill(N / length(x), length(x)), zeros(length(x), length(x))
    end

    mu = _ebi_chemical_potential(x, N)
    shifted = x .+ mu
    n = _ebi_occupations(shifted)
    weights = exp.(-(shifted .^ 2)) ./ sqrt(pi)
    denominator = sum(weights)
    if !isfinite(denominator) || denominator <= 1e-14
        error("EBI chemical potential produced a singular Jacobian")
    end

    dmu_dx = -weights ./ denominator
    D_n_x = weights * dmu_dx'
    for i in eachindex(weights)
        D_n_x[i, i] += weights[i]
    end
    if enforce_strong_virtual
        strong = round(Int, N)
        n[1:strong] .= 0.5 .* (1.0 .+ n[1:strong])
        n[(strong+1):end] .*= 0.5
        D_n_x .*= 0.5
    end
    return n, D_n_x
end

function ocupacion_ebi(x, no1, ndoc, nalpha, nv, nbf5, ndns, ncwo)
    # Compatibility with the former variable-only, unbounded EBI interface.
    if length(x) != nv
        throw(ArgumentError("EBI gamma and variable subspace sizes are inconsistent"))
    end
    return ocupacion_ebi(x, ndoc, false)
end

function calce(n, cj12, ck12, J_MO, K_MO, H_core, p)

    E = 0.0
    n_diagonal = diagonal_coulomb_weights(n, p)
    n_beta = view(n, 1:p.nbeta)
    n_alpha = view(n, (p.nbeta+1):p.nalpha)
    n_nbf5 = view(n, (p.nalpha+1):p.nbf5)
    n_diag_beta = view(n_diagonal, 1:p.nbeta)
    n_diag_nbf5 = view(n_diagonal, (p.nalpha+1):p.nbf5)
    H_beta = view(H_core, 1:p.nbeta)
    H_alpha = view(H_core, (p.nbeta+1):p.nalpha)
    H_nbf5 = view(H_core, (p.nalpha+1):p.nbf5)
    J_MO_beta = view(J_MO, 1:p.nbeta, 1:p.nbeta)
    J_MO_nbf5 = view(J_MO, (p.nalpha+1):p.nbf5, (p.nalpha+1):p.nbf5)

    # 2H + J; practical N>2 PNOF0/1 use n_p^2 K_pp on the diagonal.
    @tullio E += n_beta[i] * 2 * H_beta[i]
    @tullio E += n_diag_beta[i] * J_MO_beta[i, i]
    if p.nsoc > 0
        @tullio E += n_alpha[i] * 2 * H_alpha[i]
    end
    @tullio E += n_nbf5[i] * 2 * H_nbf5[i]
    @tullio E += n_diag_nbf5[i] * J_MO_nbf5[i, i]

    cj12 = _offdiagonal(cj12)
    @tullio E += cj12[i, j] * J_MO[j, i]
    ck12 = _offdiagonal(ck12)
    @tullio E += -ck12[i, j] * K_MO[j, i]

    return E
end

function calcocce(gamma, J_MO, K_MO, H_core, p)

    n, dn_dgamma = ocupacion(
        gamma,
        p.no1,
        p.ndoc,
        p.nalpha,
        p.nv,
        p.nbf5,
        p.ndns,
        p.ncwo,
        p.occ_method,
        p.ipnof,
    )
    cj12, ck12 = PNOFi_selector(n, p)

    E = calce(n, cj12, ck12, J_MO, K_MO, H_core, p)

    return E

end

function calcoccg(gamma, J_MO, K_MO, H_core, p)

    grad = zeros(p.nv)
    n, dn_dgamma = ocupacion(
        gamma,
        p.no1,
        p.ndoc,
        p.nalpha,
        p.nv,
        p.nbf5,
        p.ndns,
        p.ncwo,
        p.occ_method,
        p.ipnof,
    )
    Dcj12r, Dck12r = der_PNOFi_selector(n, dn_dgamma, p)

    diagonal_J = diag(J_MO)
    if (p.ipnof == 0 || p.ipnof == 1) &&
       !_is_two_electron_closed_shell(p.nbeta, p.nalpha)
        diagonal_gradient = 2 .* H_core .+ 2 .* n .* diagonal_J
    else
        diagonal_gradient = 2 .* H_core .+ diagonal_J
    end
    for k = 1:p.nv
        grad[k] = dot(dn_dgamma[:, k], diagonal_gradient)
        grad[k] += 2 * sum(Dcj12r[:, :, k] .* J_MO')
        grad[k] -= 2 * sum(Dck12r[:, :, k] .* K_MO')
    end
    return grad
end

function calcorbe(y, n, cj12, ck12, C, H, I, b_mnl, p)

    Cnew = rotate_orbital(y, C, p)
    J_MO, K_MO, H_core = computeJKH_MO(Cnew, H, I, b_mnl, p)
    E = calce(n, cj12, ck12, J_MO, K_MO, H_core, p)

    return E

end

function calcorbg(y, n, cj12, ck12, C, H, I, pa)

    Cnew = rotate_orbital(y, C, pa)

    elag, Hmat = compute_Lagrange2(Cnew, n, H, I, cj12, ck12, pa)

    grad = 4 * elag - 4 * elag'
    grads = zeros(pa.nvar)
    n = 1
    for i = 1:pa.nbf5
        for j = (i+1):pa.nbf
            grads[n] = grad[i, j]
            n += 1
        end
    end

    return grads

end

function calcorbeg(F, G, y, n, cj12, ck12, C, H, I, pa)

    Cnew = rotate_orbital(y, C, pa)

    elag, Hmat = compute_Lagrange2(Cnew, n, H, I, cj12, ck12, pa)

    if G !== nothing
        grad = 4 * elag - 4 * elag'
        grads = zeros(pa.nvar)
        nn = 1
        for i = 1:pa.nbf5
            for j = (i+1):pa.nbf
                grads[nn] = grad[i, j]
                nn += 1
            end
        end
        G .= grads
    end
    if F !== nothing
        E = computeE_elec(Hmat, n, elag, pa)
        return E
    end

end

function calccombe(x, C, H, I, b_mnl, p)

    y = x[1:p.nvar]
    gamma = x[(p.nvar+1):end]

    Cnew = rotate_orbital(y, C, p)

    n, dn_dgamma = ocupacion(
        gamma,
        p.no1,
        p.ndoc,
        p.nalpha,
        p.nv,
        p.nbf5,
        p.ndns,
        p.ncwo,
        p.occ_method,
        p.ipnof,
    )
    cj12, ck12 = PNOFi_selector(n, p)

    J_MO, K_MO, H_core = computeJKH_MO(Cnew, H, I, b_mnl, p)

    E = calce(n, cj12, ck12, J_MO, K_MO, H_core, p)

    return E
end

function calccombg(x, C, H, I, b_mnl, p)

    y = x[1:p.nvar]
    gamma = x[(p.nvar+1):end]

    Cnew = rotate_orbital(y, C, p)

    n, dn_dgamma = ocupacion(
        gamma,
        p.no1,
        p.ndoc,
        p.nalpha,
        p.nv,
        p.nbf5,
        p.ndns,
        p.ncwo,
        p.occ_method,
        p.ipnof,
    )
    cj12, ck12 = PNOFi_selector(n, p)

    J_MO, K_MO, H_core = computeJKH_MO(Cnew, H, I, b_mnl, p)

    grad = zeros(p.nvar + p.nv)

    grad[1:p.nvar] = calcorbg(y, n, cj12, ck12, C, H, I, b_mnl, p)
    grad[(p.nvar+1):end] = calcoccg(gamma, J_MO, K_MO, H_core, p)

    return grad
end

function calccombeg(F, G, x, C, H, I, b_mnl, p)

    y = x[1:p.nvar]
    gamma = x[(p.nvar+1):end]

    Cnew = rotate_orbital(y, C, p)

    n, dn_dgamma = ocupacion(
        gamma,
        p.no1,
        p.ndoc,
        p.nalpha,
        p.nv,
        p.nbf5,
        p.ndns,
        p.ncwo,
        p.occ_method,
        p.ipnof,
    )
    cj12, ck12 = PNOFi_selector(n, p)

    J_MO, K_MO, H_core = computeJKH_MO(Cnew, H, I, b_mnl, p)

    if G !== nothing
        grad = zeros(p.nvar + p.nv)

        grad[(p.nvar+1):end] = calcoccg(gamma, J_MO, K_MO, H_core, p)
        if F !== nothing
            gv = view(grad, 1:p.nvar)
            E = calcorbeg(F, gv, y, n, cj12, ck12, C, H, I, b_mnl, p)
            G .= grad
            return E
        else
            grad[1:p.nvar] = calcorbg(y, n, cj12, ck12, C, H, I, b_mnl, p)
            G .= grad
        end
    end
    if F !== nothing
        E = calcocce(gamma, J_MO, K_MO, H_core, p)
        return E
    end

end

function compute_2RDM(pp, n)

    if pp.ipnof in (0, 1, 2, 3)
        throw(ArgumentError("compute_2RDM is not implemented for PNOF$(pp.ipnof)"))
    end

    # PNOF5
    # Interpair Electron correlation
    Id = 1.0 * Matrix(I, pp.nbf5, pp.nbf5)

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

    @tullio Daa[p, q, r, t] := inter[p, q] * Id[p, r] * Id[q, t]
    @tullio Daa[p, q, r, t] += -inter[p, q] * Id[p, t] * Id[q, r]
    @tullio Dab[p, q, r, t] := inter[p, q] * Id[p, r] * Id[q, t]
    @tullio Dab[p, q, r, t] += intra[p, r] * Id[p, q] * Id[r, t]

    # PNOF7
    if (pp.ipnof == 7 || pp.ipnof == 8)
        fi = n .* (1 .- n)
        fi[fi .<= 0] .= 0
        if (pp.ista == 2)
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

        @tullio Dab[p, q, r, t] += -inter2[p, q] * Id[p, t] * Id[q, r]

        if (pp.ipnof == 8 && pp.ista==0)
            Pi_s[1:pp.nbeta, 1:pp.nbeta] .= 0
            Pi_s[1:pp.nbeta, (pp.nbeta+1):pp.nalpha] *= 0.5
            Pi_s[(pp.nbeta+1):pp.nalpha, 1:pp.nbeta] *= 0.5
        end

        @tullio Dab[p, q, r, t] += -Pi_s[p, r] * Id[p, q] * Id[r, t]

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

            @tullio Dab[p, q, r, t] += -Pi_d[p, r] * Id[p, q] * Id[r, t]
        end
    end

    return Daa, Dab

end
