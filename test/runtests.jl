using DoNOF
using DoNOF
using GaussianBasis
using LinearAlgebra
using Molecules
using Test

const H2 = """
0 1
 H  0.0  0.0  0.0
 H  0.0  0.0  0.74
"""

const LIH = """
0 1
 Li  0.0  0.0  0.0
 H   0.0  0.0  1.595
"""

const WATER = """
0 1
 O  0.0000   0.000   0.116
 H  0.0000   0.749  -0.453
 H  0.0000  -0.749  -0.453
"""

const WATER_SHIFTED = """
0 1
 O  0.1300  -0.0700   0.226
 H  0.1300   0.6790  -0.343
 H  0.1300  -0.8190  -0.343
"""

const WATER_CATION = """
1 2
 O  0.0000   0.000   0.116
 H  0.0000   0.749  -0.453
 H  0.0000  -0.749  -0.453
"""

function parameters(mol)
    bset, p = DoNOF.molecule(mol, "sto-3g", spherical=true)
    p.ipnof = 6
    p.RI = false
    p.occ_method = "Softmax"
    p.orb_method = "ADAM"
    return bset, p
end

function check_derivatives(n, p)
    p.nv = length(n)
    dn = Matrix{Float64}(I, length(n), length(n))
    Dcj, Dck = DoNOF.der_PNOFi_selector(n, dn, p)
    cj, ck = DoNOF.PNOFi_selector(n, p)
    @test cj ≈ cj' atol=1e-13
    @test ck ≈ ck' atol=1e-13
    eps = 1e-6
    for k = 1:length(n)
        step = zeros(length(n))
        step[k] = eps
        cj_plus, ck_plus = DoNOF.PNOFi_selector(n + step, p)
        cj_minus, ck_minus = DoNOF.PNOFi_selector(n - step, p)
        @test 2 .* Dcj[:, :, k] ≈ (cj_plus - cj_minus) ./ (2eps) atol=3e-6 rtol=3e-5
        @test 2 .* Dck[:, :, k] ≈ (ck_plus - ck_minus) ./ (2eps) atol=3e-6 rtol=3e-5
    end
end

function active_params(method)
    _, p = parameters(LIH)
    p.no1 = 1
    p.ndoc = 1
    p.ndns = 1
    p.nbf5 = 4
    p.no0 = p.nbf - p.nbf5
    p.ncwo = 2
    p.nv = 2
    p.occ_method = method
    return p
end

function occupations(gamma, p)
    return DoNOF.ocupacion(
        gamma,
        p.no1,
        p.ndoc,
        p.nalpha,
        p.nv,
        p.nbf5,
        p.ndns,
        p.ncwo,
        p.occ_method,
    )
end

function orthonormal_coefficients(S)
    evals, evecs = eigen(Symmetric(S))
    return evecs * Diagonal(1 ./ sqrt.(evals)) * evecs'
end

function synthetic_state(bset, p)
    C = orthonormal_coefficients(DoNOF.overlap(bset))
    p.nbf5 = p.nbf
    n = zeros(p.nbf)
    n[1:p.nbeta] .= 0.9
    if p.nsoc == 0
        n[(p.nbeta+1):end] .= (p.nbeta - sum(n[1:p.nbeta])) / (p.nbf - p.nbeta)
    else
        n[(p.nbeta+1):p.nalpha] .= 0.5
        weak_sum = (p.ne - 2 * sum(n[1:p.nalpha])) / 2
        n[(p.nalpha+1):end] .= weak_sum / (p.nbf - p.nalpha)
    end
    return n, C
end

@testset "spin parameters removed" begin
    _, p = parameters(H2)
    @test isempty(filter(x -> occursin("Spin", String(x)), fieldnames(typeof(p))))
    gamma = DoNOF.guess_gamma_softmax(p.ndoc, p.ncwo)
    n, _ = DoNOF.ocupacion_softmax(
        gamma, p.no1, p.ndoc, p.nalpha, p.nv, p.nbf5, p.ndns, p.ncwo
    )
    @test sum(n) ≈ 1.0 atol=1e-12

    _, p_open = DoNOF.molecule("""
0 3
 H  0.0  0.0  0.0
 H  0.0  0.0  0.74
""", "sto-3g", spherical=true)
    p_open.ipnof = 5
    _, ck = DoNOF.PNOFi_selector(fill(0.5, p_open.nbf5), p_open)
    @test p_open.nsoc == 2
    @test ck ≈ [0.0 0.5; 0.5 0.0] atol=1e-14
end

@testset "PNOF6 coefficients" begin
    _, p = parameters(LIH)
    check_derivatives([0.90, 0.80, 0.10, 0.08, 0.07, 0.05], p)

    _, p_two = parameters(H2)
    p_two.nbf5 = 3
    p_two.ncwo = 2
    n = [0.80, 0.15, 0.05]
    check_derivatives(n, p_two)
    cj, ck = DoNOF.PNOFi_selector(n, p_two)
    expected_cj = [
        0.0 0.0011992344924661863 -0.0011992344924661447
        0.0011992344924661863 0.0 0.0024725996547327045
        -0.0011992344924661447 0.0024725996547327045 0.0
    ]
    expected_ck = [
        0.0 0.34476392705085174 0.20253589183639562
        0.34476392705085174 0.0 -0.07090416310250967
        0.20253589183639562 -0.07090416310250967 0.0
    ]
    @test cj ≈ expected_cj atol=1e-13
    @test ck ≈ expected_ck atol=1e-13

    _, p_no1 = parameters(LIH)
    p_no1.no1 = 1
    p_no1.ndoc = 1
    p_no1.ndns = 1
    p_no1.nbf5 = 4
    p_no1.ncwo = 2
    check_derivatives([0.95, 0.80, 0.15, 0.10], p_no1)

    _, p_hf = parameters(LIH)
    p_hf.nbf5 = 4
    p_hf.nv = 4
    n_hf = [1.0, 1.0, 0.0, 0.0]
    arrays = (
        DoNOF.PNOFi_selector(n_hf, p_hf)...,
        DoNOF.der_PNOFi_selector(n_hf, ones(4, 4), p_hf)...,
    )
    @test all(all(isfinite, array) for array in arrays)

    @test_throws ArgumentError DoNOF.PNOFi_selector([0.4, 0.8, 0.1, 0.08, 0.07, 0.05], p)
    @test_throws ArgumentError DoNOF.PNOFi_selector([NaN, 0.8, 0.1, 0.08, 0.07, 0.05], p)
    p_unknown = deepcopy(p)
    p_unknown.ipnof = 99
    @test_throws ArgumentError DoNOF.PNOFi_selector(ones(6), p_unknown)
end

@testset "PNOF6 occupation gradients with NO1" begin
    A = reshape(sin.(1:16), 4, 4)
    B = reshape(cos.(1:16), 4, 4)
    J = A .+ A'
    K = B .+ B'
    H = collect(cos.(1:4))
    for (method, gamma) in (("Softmax", [-1.0, -1.5]), ("Trigonometric", [0.4, 0.3]))
        p = active_params(method)
        n, dn = occupations(gamma, p)
        @test sum(n) ≈ p.nbeta atol=1e-12
        @test n[1] == 1.0
        @test all(n[1:p.nbeta] .>= 0.5)
        @test all(n[(p.nbeta+1):end] .<= 0.5)

        eps = 1e-6
        for k = 1:p.nv
            step = zeros(p.nv)
            step[k] = eps
            n_plus, _ = occupations(gamma + step, p)
            n_minus, _ = occupations(gamma - step, p)
            @test dn[:, k] ≈ (n_plus - n_minus) ./ (2eps) atol=2e-7 rtol=2e-5
        end

        analytic = DoNOF.calcoccg(gamma, J, K, H, p)
        numeric = zeros(p.nv)
        for k = 1:p.nv
            step = zeros(p.nv)
            step[k] = eps
            numeric[k] = (
                DoNOF.calcocce(gamma + step, J, K, H, p) -
                DoNOF.calcocce(gamma - step, J, K, H, p)
            ) / (2eps)
        end
        @test analytic ≈ numeric atol=3e-6 rtol=3e-5
    end
end

@testset "Softmax NO1 restart" begin
    p = active_params("Softmax")
    gamma = [-1.0, -1.5]
    n, _ = occupations(gamma, p)
    gamma_restart = DoNOF.n_to_gammas_softmax(n, p)
    n_restart, _ = occupations(gamma_restart, p)
    @test gamma_restart ≈ gamma atol=1e-12
    @test n_restart ≈ n atol=1e-12
end

@testset "PNOF6 driver validation" begin
    bset, p = parameters(H2)
    @test_throws ArgumentError DoNOF.energy(bset, p; printmode=false, do_mbpt=true, do_fchk=false)
    p.occ_method = "EBI"
    @test_throws ArgumentError DoNOF.energy(bset, p; printmode=false, do_fchk=false)

    _, p_bad = parameters(H2)
    p_bad.nv += 1
    @test_throws ArgumentError DoNOF.energy(bset, p_bad; printmode=false, do_fchk=false)

    bset_open, p_open = DoNOF.molecule("""
1 2
 H  0.0  0.0  0.0
 H  0.0  0.0  0.74
""", "sto-3g", spherical=true)
    p_open.ipnof = 6
    @test_throws ArgumentError DoNOF.energy(bset_open, p_open; printmode=false, do_fchk=false)
end

@testset "dipole integrals and moments" begin
    sto3g = Dict{Bool,Array{Float64,3}}()
    for spherical in (true, false)
        bset, p = DoNOF.molecule(WATER, "sto-3g", spherical=spherical)
        Dipole = DoNOF.compute_dipole_integrals(bset, p)
        sto3g[spherical] = Dipole
        @test size(Dipole) == (7, 7, 3)
        for k = 1:3
            @test Dipole[:, :, k] ≈ Dipole[:, :, k]' atol=2e-12
        end

        n, C = synthetic_state(bset, p)
        electronic0, nuclear0, total0 = DoNOF.compute_dipole(
            bset, n, C, p; origin=zeros(3), Dipole=Dipole
        )
        electronic1, nuclear1, total1 = DoNOF.compute_dipole(bset, n, C, p; Dipole=Dipole)
        com_bohr = DoNOF.center_of_mass(bset)[2] ./ GaussianBasis.Molecules.bohr_to_angstrom
        nuclear_charge = sum(atom.Z for atom in bset.atoms)
        ne_density = 2 * sum(n)
        @test electronic1 ≈ electronic0 .+ ne_density .* com_bohr atol=1e-11
        @test nuclear1 ≈ nuclear0 .- nuclear_charge .* com_bohr atol=1e-11
        @test total1 ≈ total0 atol=1e-11
        @test total1 ≈ electronic1 .+ nuclear1 atol=1e-12
        @test_throws ArgumentError DoNOF.compute_dipole(
            bset, n, C, p; origin=zeros(2), Dipole=Dipole
        )

        n_scaled = 0.9 .* n
        electronic_scaled0, _, _ = DoNOF.compute_dipole(
            bset, n_scaled, C, p; origin=zeros(3), Dipole=Dipole
        )
        electronic_scaled1, _, _ = DoNOF.compute_dipole(
            bset, n_scaled, C, p; Dipole=Dipole
        )
        @test electronic_scaled1 ≈
              electronic_scaled0 .+ (2 * sum(n_scaled)) .* com_bohr atol=1e-11
    end
    @test sto3g[true] ≈ sto3g[false] atol=3e-8

    bset, p = DoNOF.molecule(WATER_CATION, "sto-3g", spherical=true)
    n, C = synthetic_state(bset, p)
    _, _, total0 = DoNOF.compute_dipole(bset, n, C, p; origin=zeros(3))
    _, _, total1 = DoNOF.compute_dipole(bset, n, C, p)
    com_bohr = DoNOF.center_of_mass(bset)[2] ./ GaussianBasis.Molecules.bohr_to_angstrom
    @test total1 ≈ total0 .- com_bohr atol=1e-11

    shift_angstrom = [0.13, -0.07, 0.11]
    shift_bohr = shift_angstrom ./ GaussianBasis.Molecules.bohr_to_angstrom
    for spherical in (true, false)
        bset, p = DoNOF.molecule(WATER, "6-31g(d,p)", spherical=spherical)
        shifted, p_shifted = DoNOF.molecule(WATER_SHIFTED, "6-31g(d,p)", spherical=spherical)
        Dipole = DoNOF.compute_dipole_integrals(bset, p)
        Dipole_shifted = DoNOF.compute_dipole_integrals(shifted, p_shifted)
        S = DoNOF.overlap(bset)
        for k = 1:3
            @test Dipole_shifted[:, :, k] ≈ Dipole[:, :, k] .+ shift_bohr[k] .* S atol=1e-9
        end
    end
end

function run_molecular_case(name, mol, method, reference, tolerance; C=nothing, n=nothing)
    bset, p = parameters(mol)
    p.occ_method = method
    p.maxit = 300
    p.threshgorb = 1e-5
    p.threshgocc = 1e-6
    p.title = "$(name)_$(lowercase(method))"
    E, C_new, n_new, _ = redirect_stdout(devnull) do
        DoNOF.energy(bset, p; C=C, n=n, printmode=false, do_dipole=false, do_fchk=false)
    end
    @test E ≈ reference atol=tolerance
    @test sum(n_new) ≈ (name == "h2" ? 1.0 : 2.0) atol=1e-8
    return C_new, n_new
end

mktempdir() do directory
    cd(directory) do
        @testset "PNOF6 molecular references with paired guesses" begin
            C, n = run_molecular_case("h2", H2, "Softmax", -1.13728383424845, 1e-7)
            run_molecular_case("h2", H2, "Trigonometric", -1.13728383424845, 1e-7; C=C, n=n)
            C, n = run_molecular_case("lih", LIH, "Trigonometric", -7.8818434180, 1e-5)
            run_molecular_case("lih", LIH, "Softmax", -7.8818434180, 1e-5; C=C, n=n)
        end
    end
end

@testset "NO1 reused coefficients keep explicit diagonal energy" begin
    C = Matrix{Float64}(I, 2, 2)
    H = zeros(2, 2)
    I4 = zeros(2, 2, 2, 2)
    I4[1, 1, 1, 1] = 0.7
    I4[2, 2, 2, 2] = 1.1
    n = ones(2)

    for no1 in (1, 2)
        p = (
            ipnof=5, no1=no1, ndoc=2-no1, nsoc=0, nbeta=2, nalpha=2,
            ndns=2-no1, ncwo=0, nbf5=2, nbf=2, noptorb=2, RI=false,
        )
        cj, ck = DoNOF.PNOFi_selector(n, p)
        cj[diagind(cj)] .= 2.0
        ck[diagind(ck)] .= 1.0
        cj_before, ck_before = copy(cj), copy(ck)
        J, K, Hcore = DoNOF.computeJKH_MO(C, H, I4, p)

        direct = DoNOF.calce(n, cj, ck, J, K, Hcore, p)
        @test cj == cj_before
        @test ck == ck_before
        E_rc, elag_rc, _, _ = DoNOF.ENERGY1r(C, n, H, I4, cj, ck, p)
        @test cj == cj_before
        @test ck == ck_before
        elag2, Hmat = DoNOF.compute_Lagrange2(C, n, H, I4, cj, ck, p.nalpha, p.nbeta)
        @test cj == cj_before
        @test ck == ck_before
        E2 = sum(diag(elag2)) + dot(n, diag(Hmat))
        E_reused, _, _, _ = DoNOF.ENERGY1r(C, n, H, I4, cj, ck, p)
        @test cj == cj_before
        @test ck == ck_before

        @test direct ≈ 1.8 atol=1e-12
        @test E_rc ≈ 1.8 atol=1e-12
        @test E2 ≈ 1.8 atol=1e-12
        @test E_reused ≈ 1.8 atol=1e-12
        @test diag(elag_rc) ≈ [0.7, 1.1] atol=1e-12
        @test elag_rc ≈ elag2 atol=1e-12
    end
end

@testset "NO1 off-diagonal Full and RI consistency" begin
    C = Matrix{Float64}(I, 2, 2)
    H = zeros(2, 2)
    n = ones(2)
    I4 = zeros(2, 2, 2, 2)
    I4[1, 1, 1, 1] = 0.7
    I4[2, 2, 2, 2] = 1.1
    a, c = 0.3, 0.2
    I4[1, 1, 2, 2] = a
    I4[2, 2, 1, 1] = a
    I4[1, 2, 1, 2] = c
    I4[1, 2, 2, 1] = c
    I4[2, 1, 1, 2] = c
    I4[2, 1, 2, 1] = c
    p = (
        ipnof=5, no1=2, ndoc=0, nsoc=0, nbeta=2, nalpha=2,
        ndns=0, ncwo=0, nbf5=2, nbf=2, noptorb=2, RI=false, nbfaux=0,
    )
    cj, ck = DoNOF.PNOFi_selector(n, p)
    cj[diagind(cj)] .= 2.0
    ck[diagind(ck)] .= 1.0
    cj_before, ck_before = copy(cj), copy(ck)

    J, K, Hcore = DoNOF.computeJKH_MO(C, H, I4, p)
    direct = DoNOF.calce(n, cj, ck, J, K, Hcore, p)
    E_full, elag_full, _, _ = DoNOF.ENERGY1r(C, n, H, I4, cj, ck, p)
    elag2, Hmat = DoNOF.compute_Lagrange2(C, n, H, I4, cj, ck, p.nalpha, p.nbeta)
    @test direct ≈ 2.6 atol=1e-12
    @test E_full ≈ direct atol=1e-12
    @test sum(diag(elag2)) + dot(n, diag(Hmat)) ≈ direct atol=1e-12
    @test elag_full ≈ elag2 atol=1e-12

    pairs = [(1, 1), (1, 2), (2, 1), (2, 2)]
    supermatrix = zeros(4, 4)
    for (i, (m, n)) in enumerate(pairs), (j, (s, l)) in enumerate(pairs)
        supermatrix[i, j] = I4[m, n, s, l]
    end
    evals, evecs = eigen(Symmetric(supermatrix))
    @test minimum(evals) >= -1e-14
    B = evecs * Diagonal(sqrt.(max.(evals, 0.0)))
    b_mnl = zeros(2, 2, 4)
    for P = 1:4, (index, (m, n)) in enumerate(pairs)
        b_mnl[m, n, P] = B[index, P]
    end
    I_ri = zeros(2, 2, 2, 2)
    for m = 1:2, n = 1:2, s = 1:2, l = 1:2
        I_ri[m, n, s, l] = sum(b_mnl[m, n, P] * b_mnl[s, l, P] for P = 1:4)
    end
    @test I_ri ≈ I4 atol=1e-12

    p_ri = merge(p, (RI=true, nbfaux=4))
    J_ri, K_ri, Hcore_ri = DoNOF.computeJKH_MO(C, H, b_mnl, p_ri)
    direct_ri = DoNOF.calce(n, cj, ck, J_ri, K_ri, Hcore_ri, p_ri)
    E_ri, elag_ri, _, _ = DoNOF.ENERGY1r(C, n, H, b_mnl, cj, ck, p_ri)
    elag_ri2, Hmat_ri = DoNOF.compute_Lagrange2(C, n, H, b_mnl, cj, ck, p.nalpha, p.nbeta)
    @test direct_ri ≈ direct atol=1e-10
    @test E_ri ≈ direct atol=1e-10
    @test sum(diag(elag_ri2)) + dot(n, diag(Hmat_ri)) ≈ direct atol=1e-10
    @test elag_ri ≈ elag_full atol=1e-10
    @test elag_ri2 ≈ elag2 atol=1e-10
    @test cj == cj_before
    @test ck == ck_before
end

@testset "Orthonormalization validates rank and residual" begin
    p = (nbf=2,)
    C = Matrix{Float64}(I, 2, 2)
    for S in (
        Matrix(Diagonal([1.0, 0.0])),
        Matrix(Diagonal([1.0, -1.0])),
        Matrix(Diagonal([1.0, eps(Float64) / 4])),
    )
        @test_throws ArgumentError DoNOF.orthonormalize(C, S, p)
        @test_throws ArgumentError DoNOF.check_ortho(C, S, p)
    end

    C_dependent = [1.0 1.0; 0.0 0.0]
    @test_throws ArgumentError DoNOF.orthonormalize(C_dependent, Matrix{Float64}(I, 2, 2), p)

    for scale in (1.0, 1e-20)
        S = Matrix(Diagonal([scale, scale * 1e-12]))
        C_out = DoNOF.orthonormalize(C, S, p)
        @test all(isfinite, C_out)
        @test C_out' * S * C_out ≈ I atol=1e-8
    end

    for C_scaled in (
        1e-200 .* C,
        1e200 .* C,
        Matrix(Diagonal([1e-200, 1e200])),
    )
        C_out = DoNOF.orthonormalize(C_scaled, Matrix{Float64}(I, 2, 2), p)
        @test all(isfinite, C_out)
        @test C_out' * C_out ≈ I atol=1e-12
    end
end

include("fchk.jl")
include("lazy_postpnof.jl")
