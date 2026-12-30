function print_dipole(mu_total)
    norm_mu = norm(mu_total)
    println("----------------")
    println(" Dipole Moment ")
    println("----------------")
    @printf(
        "%15.10f Debye [%15.10f (%15.10f, %15.10f, %15.10f)]\n",
        norm_mu * 2.54174,
        norm_mu,
        mu_total[1],
        mu_total[2],
        mu_total[3],
    )
    println("")
end

struct _RawBasisShell
    l::Int
    exp::Vector{Float64}
    coef::Vector{Float64}
end

_fchk_number(field) = parse(Float64, replace(field, "D" => "E"))

function _raw_basis_shells(bset, atom)
    clean_bname = replace(lowercase(bset.name), "*" => "_st_")
    file_path = joinpath(GaussianBasis.LIBPATH, clean_bname * ".gbs")
    isfile(file_path) || throw(ArgumentError("Basis set file for $(bset.name) was not found."))
    symbol = GaussianBasis.Molecules.symbol(atom)
    info = GaussianBasis.extract_atom_from_bs(file_path, symbol)
    isempty(info) && throw(ArgumentError("Empty basis set block for $symbol."))

    blocks = [info[1]]
    for line in info[2:end]
        if occursin(GaussianBasis.AM_pat, line)
            push!(blocks, line)
        else
            blocks[end] *= "\n" * line
        end
    end

    shells = _RawBasisShell[]
    for block in blocks
        lines = split(strip(block), "\n")
        header = match(GaussianBasis.AM_pat, lines[1])
        header === nothing && throw(ArgumentError("Cannot parse basis set line: $(lines[1])"))
        labels = String(header.captures[1])
        nprim = parse(Int, header.captures[2])
        exponents = zeros(nprim)
        coefficients = [zeros(nprim) for _ in labels]
        pattern = length(labels) == 2 ? GaussianBasis.prim_pat3 : GaussianBasis.prim_pat
        for i = 1:nprim
            primitive = match(pattern, lines[i+1])
            primitive === nothing && throw(ArgumentError("Cannot parse basis set line: $(lines[i+1])"))
            exponents[i] = _fchk_number(primitive.captures[1])
            for j in eachindex(coefficients)
                coefficients[j][i] = _fchk_number(primitive.captures[j+1])
            end
        end
        for j in eachindex(coefficients)
            push!(shells, _RawBasisShell(
                GaussianBasis.AMDict[string(labels[j])], copy(exponents), coefficients[j]
            ))
        end
    end
    return shells
end

function _fchk_contraction_coefficients(bset)
    coefficients = Float64[]
    shell_offset = 0
    for iatom = 1:bset.natoms
        raw_shells = _raw_basis_shells(bset, bset.atoms[iatom])
        nshells = bset.shells_per_atom[iatom]
        length(raw_shells) == nshells ||
            throw(ArgumentError("Basis shell count mismatch for atom $iatom."))
        for local_shell = 1:nshells
            shell = bset.basis[shell_offset+local_shell]
            raw = raw_shells[local_shell]
            if shell.l != raw.l || length(shell.exp) != length(raw.exp) ||
               !isapprox(shell.exp, raw.exp; rtol=1e-8, atol=1e-12)
                throw(ArgumentError("Basis shell mismatch for atom $iatom, shell $local_shell."))
            end
            append!(coefficients, raw.coef)
        end
        shell_offset += nshells
    end
    return coefficients
end

function _fchk_cartesian_shell_order(l)
    count = (l + 1) * (l + 2) ÷ 2
    if l <= 1
        return collect(1:count)
    elseif l == 2
        return [1, 4, 6, 2, 3, 5]
    elseif l == 3
        return [1, 7, 10, 4, 2, 3, 6, 9, 8, 5]
    else
        return collect(count:-1:1)
    end
end

function _fchk_spherical_shell_order(l)
    l <= 1 && return collect(1:(2l+1))
    order = [l + 1]
    for m = 1:l
        append!(order, [l + m + 1, l - m + 1])
    end
    return order
end

function _fchk_ao_order(bset, spherical = false)
    order = Int[]
    offset = 0
    for shell in bset.basis
        shell_order = spherical ? _fchk_spherical_shell_order(shell.l) :
                                   _fchk_cartesian_shell_order(shell.l)
        append!(order, offset .+ shell_order)
        offset += length(shell_order)
    end
    return order
end

function _fchk_mo_coefficients(C, bset, spherical = false)
    if spherical
        return C[_fchk_ao_order(bset, true), :]
    end
    normalization = sqrt.(diag(overlap(bset)))
    return (normalization .* C)[_fchk_ao_order(bset), :]
end

function fchk(filename, p, bset, jobtype, E_t, elag, n, C)

    Cnew = _fchk_mo_coefficients(C, bset, p.spherical)

    charge = sum(atom.Z for atom in bset.atoms) - p.ne
    angstrom_to_bohr = inv(GaussianBasis.Molecules.bohr_to_angstrom)

    max_l = 0
    max_nprimitives = 0
    nprimitives = 0
    for i = 1:bset.nshells
        max_l = max(max_l, bset.basis[i].l)
        max_nprimitives = max(max_nprimitives, size(bset.basis[i].exp)[1])
        nprimitives += size(bset.basis[i].exp)[1]
    end

    coef = _fchk_contraction_coefficients(bset)
    length(coef) == nprimitives || throw(ArgumentError(
        "FCHK coefficient count $(length(coef)) does not match $nprimitives primitives."
    ))

    shells2atom = zeros(bset.nshells)
    i = 0
    for iatom = 1:bset.natoms
        nshells_atom = bset.shells_per_atom[iatom]
        shells2atom[(i+1):(i+nshells_atom)] .= iatom
        i += nshells_atom
    end

    f = open(filename * ".fchk", "w")

    @printf(f, "%s\n", filename)
    if (p.ista == 0)
        @printf(f, "%s PNOF%d %s\n", jobtype, p.ipnof, bset.name)
    else
        @printf(f, "%s PNOF%ds %s\n", jobtype, p.ipnof, bset.name)
    end
    @printf(f, "Number of atoms                            I           %6d\n", p.natoms)
    @printf(f, "Charge                                     I           %6d\n", charge)
    @printf(f, "Multiplicity                               I           %6d\n", p.mul)
    @printf(f, "Number of electrons                        I           %6d\n", p.ne)
    @printf(f, "Number of alpha electrons                  I           %6d\n", p.nalpha)
    @printf(f, "Number of beta electrons                   I           %6d\n", p.nbeta)
    @printf(f, "Number of basis functions                  I           %6d\n", p.nbf)
    @printf(f, "Number of independent functions            I           %6d\n", p.nbf5)
    @printf(f, "Number of contracted shells                I           %6d\n", bset.nshells)
    @printf(f, "Highest angular momentum                   I           %6d\n", max_l)
    @printf(
        f,
        "Largest degree of contraction              I           %6d\n",
        max_nprimitives
    )
    @printf(f, "Number of primitive shells                 I           %6d\n", nprimitives)
    #    print("Virial Ratio                               R                {}".format(p.natoms),file=f)
    #    print("SCF Energy                                 R                {}".format(p.natoms),file=f)
    @printf(f, "Atomic numbers                             I   N=      %6d\n", bset.natoms)
    for i = 1:bset.natoms
        Z = bset.atoms[i].Z
        @printf(f, " %11d", Z)
        if ((i) % 6 == 0 || i == p.natoms)
            @printf(f, "\n")
        end
    end
    @printf(f, "Nuclear Charges                            R   N=      %6d\n", bset.natoms)
    for i = 1:bset.natoms
        Z = bset.atoms[i].Z
        @printf(f, " %.8e", Z)
        if ((i) % 6 == 0 || i == p.natoms)
            @printf(f, "\n")
        end
    end
    @printf(
        f,
        "Current cartesian coordinates              R   N=      %6d\n",
        bset.natoms * 3
    )
    idata = 0
    for i = 1:bset.natoms
        for ixyz = 1:3
            idata += 1
            @printf(f, " % .8e", bset.atoms[i].xyz[ixyz] * angstrom_to_bohr)
            if (idata % 5 == 0 || idata == p.natoms * 3)
                @printf(f, "\n")
            end
        end
    end
    @printf(f, "Shell types                                I   N=      %6d\n", bset.nshells)
    for ishell = 1:bset.nshells
        if (p.spherical && bset.basis[ishell].l > 1)
            @printf(f, " %11d", -1 * bset.basis[ishell].l)
        else
            @printf(f, " %11d", bset.basis[ishell].l)
        end
        if ((ishell) % 6 == 0 || ishell == bset.nshells)
            @printf(f, "\n")
        end
    end
    @printf(f, "Number of primitives per shell             I   N=      %6d\n", bset.nshells)
    for ishell = 1:bset.nshells
        @printf(f, " %11d", size(bset.basis[ishell].exp)[1])
        if ((ishell) % 6 == 0 || ishell == bset.nshells)
            @printf(f, "\n")
        end
    end
    @printf(f, "Shell to atom map                          I   N=      %6d\n", bset.nshells)
    for ishell = 1:bset.nshells
        @printf(f, " %11d", shells2atom[ishell])
        if ((ishell) % 6 == 0 || ishell == bset.nshells)
            @printf(f, "\n")
        end
    end

    @printf(
        f,
        "Coordinates of each shell                  R   N=      %6d\n",
        bset.nshells * 3
    )
    idata = 0
    for ishell = 1:bset.nshells
        for ixyz = 1:3
            idata += 1
            @printf(f, " % .8e", bset.basis[ishell].atom.xyz[ixyz] * angstrom_to_bohr)
            if (idata % 5 == 0 || idata == bset.nshells * 3)
                @printf(f, "\n")
            end
        end
    end

    @printf(f, "Total Energy                               R     %.15e\n", E_t)
    @printf(f, "Primitive exponents                        R   N=      %6d\n", nprimitives)
    idata = 0
    for ishell = 1:bset.nshells
        for iprim = 1:size(bset.basis[ishell].exp)[1]
            idata += 1
            @printf(f, " % .8e", bset.basis[ishell].exp[iprim])
            if (idata % 5 == 0 || idata == nprimitives)
                @printf(f, "\n")
            end
        end
    end
    @printf(f, "Contraction coefficients                   R   N=      %6d\n", nprimitives)
    idata = 0
    for iprim = 1:nprimitives
        idata += 1
        @printf(f, " % .8e", coef[iprim])
        if (idata % 5 == 0 || idata == nprimitives)
            @printf(f, "\n")
        end
    end
    #for ishell in 1:bset.nshells
    #	for iprim in 1:size(bset.basis[ishell].exp)[1]
    #        idata += 1
    #        @printf(f," % .8e",bset.basis[ishell].coef[iprim])
    #        if(idata%5==0 || idata==nprimitives)
    #            @printf(f,"\n")
    #        end
    #    end
    #end

    e_val = diag(elag)
    Cactive = Cnew[:, 1:p.nbf5]
    @printf(f, "Alpha Orbital Energies                     R   N=      %6d\n", p.nbf5)
    for i = 1:p.nbf5
        @printf(f, " % .8e", e_val[i])
        if ((i) % 5 == 0 || i == p.nbf5)
            @printf(f, "\n")
        end
    end
    @printf(
        f,
        "Alpha MO coefficients                      R   N=      %6d\n",
        p.nbf * p.nbf5
    )
    idata = 0
    for j = 1:p.nbf5
        for i = 1:p.nbf
            idata += 1
            @printf(f, " % .8e", Cactive[i, j])
            if (idata % 5 == 0 || idata == p.nbf * p.nbf5)
                @printf(f, "\n")
            end
        end
    end
    @printf(
        f,
        "Total SCF Density                          R   N=       %6d\n",
        p.nbf * (p.nbf + 1) / 2
    )
    @tullio DM[m, nn] := 2 * n[i] * Cactive[m, i] * Cactive[nn, i]
    idata = 0
    for mu = 1:p.nbf
        for nu = 1:mu
            idata += 1
            @printf(f, " % .8e", DM[mu, nu])
            if (idata % 5 == 0 || idata == p.nbf * (p.nbf + 1) / 2)
                @printf(f, "\n")
            end
        end
    end
    @printf(f, "Natural orbital occupancies                R   N=       %6d\n", p.nbf5)
    for i = 1:p.nbf5
        @printf(f, " % .8e", n[i])
        if (i % 5 == 0 || i == p.nbf5)
            @printf(f, "\n")
        end
    end

    close(f)

end
