function fchk_array(lines, label)
    index = findfirst(line -> startswith(line, label), lines)
    index === nothing && throw(ArgumentError("Missing FCHK field $label"))
    header = match(r"N=\s*(\d+)", lines[index])
    header === nothing && throw(ArgumentError("Missing array size for FCHK field $label"))
    count = parse(Int, header.captures[1])
    values = Float64[]
    for line in lines[index+1:end]
        startswith(line, " ") || break
        append!(values, parse.(Float64, split(line)))
    end
    @test length(values) == count
    return values
end

function fchk_integer(lines, label)
    index = findfirst(line -> startswith(line, label), lines)
    index === nothing && throw(ArgumentError("Missing FCHK field $label"))
    return parse(Int, split(lines[index])[end])
end

function write_test_fchk(directory, name, bset, p)
    n, C = synthetic_state(bset, p)
    filename = joinpath(directory, name)
    DoNOF.fchk(filename, p, bset, "SP", 0.0, zeros(p.nbf, p.nbf), n, C)
    return readlines(filename * ".fchk")
end

function acsint_cartesian_quanta(l)
    quanta = Tuple{Int,Int,Int}[]
    for lx in l:-1:0
        for ly in (l-lx):-1:0
            push!(quanta, (lx, ly, l - lx - ly))
        end
    end
    return quanta
end

function gaussian_cartesian_permutation(l)
    source = acsint_cartesian_quanta(l)
    if l == 2
        target = [
            (2, 0, 0), (0, 2, 0), (0, 0, 2),
            (1, 1, 0), (1, 0, 1), (0, 1, 1),
        ]
    elseif l == 3
        target = [
            (3, 0, 0), (0, 3, 0), (0, 0, 3), (1, 2, 0), (2, 1, 0),
            (2, 0, 1), (1, 0, 2), (0, 1, 2), (0, 2, 1), (1, 1, 1),
        ]
    elseif l >= 4
        target = Tuple{Int,Int,Int}[]
        for lx in 0:l
            for ly in 0:(l-lx)
                push!(target, (lx, ly, l - lx - ly))
            end
        end
    else
        target = source
    end
    return [something(findfirst(==(quanta), source)) for quanta in target]
end

function gaussian_spherical_permutation(l)
    l <= 1 && return collect(1:(2l+1))
    order = [l + 1]
    for m = 1:l
        append!(order, [l + m + 1, l - m + 1])
    end
    return order
end

function expected_fchk_ao_order(bset, spherical = false)
    order = Int[]
    offset = 0
    for shell in bset.basis
        shell_order = spherical ? gaussian_spherical_permutation(shell.l) :
                                   gaussian_cartesian_permutation(shell.l)
        append!(order, offset .+ shell_order)
        offset += length(shell_order)
    end
    return order
end

@testset "FCHK original contraction coefficients" begin
    expected_coef = [
        0.1543289673, 0.5353281423, 0.4446345422,
        -0.09996722919, 0.3995128261, 0.7001154689,
        0.1559162750, 0.6076837186, 0.3919573931,
        0.1543289673, 0.5353281423, 0.4446345422,
    ]
    expected_exp = [
        16.11957475, 2.936200663, 0.7946504870,
        0.6362897469, 0.1478600533, 0.04808867840,
        0.6362897469, 0.1478600533, 0.04808867840,
        3.425250914, 0.6239137298, 0.1688554040,
    ]
    mktempdir() do directory
        for spherical in (true, false)
            bset, p = DoNOF.molecule(LIH, "sto-3g", spherical=spherical)
            lines = write_test_fchk(directory, "lih_$(spherical)", bset, p)
            coefficients = fchk_array(lines, "Contraction coefficients")
            exponents = fchk_array(lines, "Primitive exponents")
            @test isapprox(coefficients, expected_coef; atol=6e-9, rtol=0)
            @test isapprox(exponents, expected_exp; atol=1e-10, rtol=6e-9)
        end
    end
end

@testset "FCHK charge sign" begin
    mktempdir() do directory
        for charge in (1, -1)
            mol = """
$charge 2
 H  0.0  0.0  0.0
 H  0.0  0.0  0.74
"""
            bset, p = DoNOF.molecule(mol, "sto-3g", spherical=true)
            lines = write_test_fchk(directory, "h2_charge_$(charge)", bset, p)
            @test fchk_integer(lines, "Charge") == charge
            @test fchk_integer(lines, "Number of electrons") == 2 - charge
        end
    end
end

@testset "FCHK coordinate units" begin
    mktempdir() do directory
        bset, p = DoNOF.molecule(H2, "sto-3g", spherical=true)
        lines = write_test_fchk(directory, "h2_units", bset, p)
        angstrom_to_bohr = inv(GaussianBasis.Molecules.bohr_to_angstrom)
        expected = [0.0, 0.0, 0.0, 0.0, 0.0, 0.74 * angstrom_to_bohr]
        atomic = fchk_array(lines, "Current cartesian coordinates")
        shells = fchk_array(lines, "Coordinates of each shell")
        @test bset.nshells == 2
        @test isapprox(atomic, expected; atol=6e-9, rtol=0)
        @test isapprox(shells, expected; atol=6e-9, rtol=0)
    end
end

@testset "FCHK Cartesian angular momentum" begin
    @test DoNOF._fchk_cartesian_shell_order(4) == collect(15:-1:1)
    for l = 0:5
        atom = Molecules.Atom(1, 1.0, [0.0, 0.0, 0.0])
        shell = GaussianBasis.CartesianShell(l, [1.0], [1.2], atom)
        bset = GaussianBasis.BasisSet(
            "custom", [atom], [shell], GaussianBasis.ACSint()
        )
        S = DoNOF.overlap(bset)
        C = orthonormal_coefficients(S)
        normalization = sqrt.(diag(S))
        order = DoNOF._fchk_ao_order(bset)
        Cnew = DoNOF._fchk_mo_coefficients(C, bset)
        transformed_S = S[order, order] ./ normalization[order] ./ normalization[order]'
        @test Cnew' * transformed_S * Cnew ≈ I atol=1e-11

        @test order == expected_fchk_ao_order(bset)
    end
end

@testset "FCHK file with Cartesian g functions" begin
    mktempdir() do directory
        bset, p = DoNOF.molecule("""
0 2
 H  0.0  0.0  0.0
""", "cc-pv5z", spherical=false)
        @test maximum(shell.l for shell in bset.basis) == 4
        n, C = synthetic_state(bset, p)
        filename = joinpath(directory, "h_g")
        DoNOF.fchk(filename, p, bset, "SP", 0.0, zeros(p.nbf, p.nbf), n, C)
        lines = readlines(filename * ".fchk")
        @test fchk_integer(lines, "Highest angular momentum") == 4

        order = expected_fchk_ao_order(bset)
        normalization = sqrt.(diag(DoNOF.overlap(bset)))
        expected_Cnew = (normalization .* C)[order, :]
        mo = fchk_array(lines, "Alpha MO coefficients")
        @test isapprox(mo, vec(expected_Cnew); atol=6e-9, rtol=1e-8)

        occupancies = fchk_array(lines, "Natural orbital occupancies")
        @test isapprox(occupancies, n; atol=6e-9, rtol=1e-8)
        Cactive = expected_Cnew[:, 1:length(occupancies)]
        density_matrix = 2 .* (Cactive * Diagonal(occupancies)) * Cactive'
        expected_density = Float64[]
        for mu in 1:p.nbf
            for nu in 1:mu
                push!(expected_density, density_matrix[mu, nu])
            end
        end
        density = fchk_array(lines, "Total SCF Density")
        @test isapprox(density, expected_density; atol=2e-7, rtol=3e-8)

        coefficients = fchk_array(lines, "Contraction coefficients")
        expected_coefficients = DoNOF._fchk_contraction_coefficients(bset)
        @test isapprox(coefficients, expected_coefficients; atol=6e-9, rtol=1e-8)
    end
end

@testset "FCHK active dimensions and compensated open shell" begin
    mktempdir() do directory
        bset, p = DoNOF.molecule(WATER_CATION, "sto-3g", spherical=true)
        @test p.nbf5 < p.nbf
        C = orthonormal_coefficients(DoNOF.overlap(bset))
        n = zeros(p.nbf5)
        n[1:p.nbeta] .= 0.8
        n[(p.nbeta+1):p.nalpha] .= 0.5
        filename = joinpath(directory, "water_cation")
        DoNOF.fchk(
            filename, p, bset, "SP", 0.0,
            Diagonal(collect(1.0:p.nbf)), n, C,
        )
        lines = readlines(filename * ".fchk")

        @test fchk_integer(lines, "Number of independent functions") == p.nbf5
        @test fchk_integer(lines, "Multiplicity") == p.mul
        @test fchk_array(lines, "Alpha Orbital Energies") ≈ collect(1.0:p.nbf5)
        order = expected_fchk_ao_order(bset, true)
        expected_Cnew = C[order, 1:p.nbf5]
        @test fchk_array(lines, "Alpha MO coefficients") ≈ vec(expected_Cnew) atol=6e-9
        @test !any(line -> startswith(line, "Beta"), lines)
        @test !any(line -> startswith(line, "Spin SCF Density"), lines)

        density_matrix = 2 .* (expected_Cnew * Diagonal(n)) * expected_Cnew'
        expected_density = Float64[]
        for mu = 1:p.nbf
            for nu = 1:mu
                push!(expected_density, density_matrix[mu, nu])
            end
        end
        @test fchk_array(lines, "Total SCF Density") ≈ expected_density atol=2e-7
    end
end

@testset "FCHK spherical Gaussian ordering" begin
    @test DoNOF._fchk_spherical_shell_order(2) == [3, 4, 2, 5, 1]
    @test DoNOF._fchk_spherical_shell_order(3) == [4, 5, 3, 6, 2, 7, 1]
    mktempdir() do directory
        bset, p = DoNOF.molecule(WATER, "cc-pvdz", spherical=true)
        n, C = synthetic_state(bset, p)
        filename = joinpath(directory, "water_spherical")
        DoNOF.fchk(filename, p, bset, "SP", 0.0, zeros(p.nbf, p.nbf), n, C)
        lines = readlines(filename * ".fchk")
        order = expected_fchk_ao_order(bset, true)
        @test order != collect(1:p.nbf)
        @test fchk_array(lines, "Alpha MO coefficients") ≈ vec(C[order, :]) atol=6e-9 rtol=1e-8
        @test fchk_array(lines, "Natural orbital occupancies") ≈ n atol=6e-9 rtol=1e-8
    end
end
