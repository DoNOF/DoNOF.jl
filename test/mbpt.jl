using DoNOF
using LinearAlgebra
using Test

DoNOF._load_postpnof("nofmp2.jl", DoNOF._NOFMP2_LOADED)
DoNOF._load_postpnof("mbpt.jl", DoNOF._MBPT_LOADED)

@testset "NOF-MBPT pair labels and NO0 sentinel" begin
    @test DoNOF._nofmp2_pair_labels(2, 5, 2) == [2, 1, 2, 1, -1]
    @test DoNOF._nofmp2_pair_labels(1, 3, 1) == [1, -1, -1]
    @test DoNOF._mbpt_subspaces(0, 2, 0, 2, 2, 6, 7) ==
          [1.0, 2.0, 2.0, 1.0, 2.0, 1.0, -1.0]

    F_MO = [0.0 2.0; 2.0 0.0]
    F_at = DoNOF.F_MO_attenuated(
        F_MO, [3.0, 4.0], [5.0, 6.0], 0, 0, 0, 0, 0, 0, 0, 2
    )
    @test F_at[1, 2] ≈ 60.0
    @test F_at[2, 1] ≈ 60.0
end

@testset "NOF-MBPT canonicalization preserves occupied and virtual blocks" begin
    F = Matrix(Diagonal([3.0, 0.0, 1.0]))
    eig, U = DoNOF._canonicalize_fock(F, 2)
    @test eig ≈ [0.0, 3.0, 1.0]
    @test U' * U ≈ I atol=1e-12
    @test U[1:2, 3] == zeros(2)
    @test U[3, 1:2] == zeros(2)
    @test U' * F * U ≈ Diagonal(eig) atol=1e-12
end

@testset "NOF-MBPT excludes singly occupied diagonal SS terms" begin
    eig = [-2.0, -1.0, -0.5, 1.0]
    eri = zeros(4, 4, 4, 4)
    eri[2, 3, 2, 3] = 0.7
    eri[3, 4, 3, 4] = 0.5
    eri[2, 3, 3, 3] = 0.2
    eri[3, 3, 2, 3] = 0.2
    eri[2, 4, 3, 4] = 0.1
    eri[3, 4, 2, 4] = 0.1

    without_ss_diagonal = copy(eri)
    for i = 2:3, a = 3:4, b = 3:4
        without_ss_diagonal[i, a, i, b] = 0.0
    end
    with_diagonal = DoNOF.mp2_eq(eig, eri, eri, 1, 3, 4)
    without_diagonal = DoNOF.mp2_eq(
        eig, without_ss_diagonal, without_ss_diagonal, 1, 3, 4
    )
    @test with_diagonal ≈ without_diagonal atol=1e-12
    @test abs(without_diagonal) > 1e-8

    eig_ri = [-2.0, -1.0, 1.0, 2.0, 3.0, 4.0]
    pql = zeros(6, 6, 1)
    pql_at_intra = zeros(6, 6, 1)
    pql_at_inter = zeros(6, 6, 1)
    pql[2, 3, 1] = 1.0
    pql_at_intra[2, 3, 1] = 1.0
    pql_at_inter[2, 3, 1] = 1.0
    @test DoNOF.mp2_RI_eq(
        eig_ri, pql, pql_at_intra, pql_at_inter,
        0, 1, 1, 2, 4, 6, 1, 2, 6, 1,
    ) == 0.0
end

@testset "NOF-MBPT pair-ordered amplitude matrices" begin
    iajb = zeros(2, 5, 2, 5)
    iajb[1, 1, 1, 1] = 0.3
    iajb[2, 1, 2, 1] = 0.3
    FI1 = collect(1.0:7.0)
    FI2 = 2.0 .* FI1
    B = DoNOF.build_B(iajb, FI1, FI2, 2, 2, 5, 2)
    @test B[1] ≈ -144.0 * 0.3
    @test B[4] ≈ -36.0 * 0.3

    F = zeros(4, 4)
    F[3, 4] = F[4, 3] = 0.7
    FI1a = collect(1.0:4.0)
    FI2a = 2.0 .* FI1a
    A = DoNOF.build_A(F, FI1a, FI2a, 0, 1, 1, 3, 1, 4, 1e-10)
    @test A[3, 2] ≈ (2 * FI1a[3]) * (2 * FI1a[4]) * 0.7

    ndoc, ndns, nvir, ncwo = 2, 2, 5, 2
    nbf = ndns + nvir
    iajb2 = reshape(sin.(1:100), ndns, nvir, ndns, nvir)
    FI1b = collect(1.0:nbf) ./ 10
    FI2b = 2.0 .* FI1b
    F2 = zeros(nbf, nbf)
    for i = 1:nbf, j = 1:nbf
        F2[i, j] = i == j ? -0.2 * i + 0.1 * j : 0.01 * sin(i * j)
    end
    F2 = (F2 + F2') ./ 2
    B2 = DoNOF.build_B(iajb2, FI1b, FI2b, ndoc, ndns, nvir, ncwo)
    A2 = DoNOF.build_A(F2, FI1b, FI2b, 0, ndoc, ndns, nvir, ncwo, nbf, 1e-10)
    T = cos.(1:length(B2)) ./ 10
    R2 = DoNOF.build_R(T, B2, F2, FI1b, FI2b, 0, ndoc, ndns, nvir, ncwo, nbf)
    @test R2 ≈ norm(B2 - A2 * T)^2 atol=1e-10
end

@testset "NOF-MBPT full and exact-RI MP2 agree" begin
    nbf = 5
    nbfaux = nbf^2
    pql = reshape(sin.(1:(nbf * nbf * nbfaux)), nbf, nbf, nbfaux) ./ 10
    pqrt = zeros(nbf, nbf, nbf, nbf)
    for i = 1:nbf, j = 1:nbf, a = 1:nbf, b = 1:nbf
        pqrt[i, a, j, b] = sum(pql[i, a, l] * pql[j, b, l] for l = 1:nbfaux)
    end

    occ = [0.9, 0.5, 0.5, 0.2, 0.1]
    Cintra = 1.0 .- (1.0 .- abs.(1.0 .- 2.0 .* occ)).^2
    Cinter = abs.(1.0 .- 2.0 .* occ).^2
    Cinter[1:3] .= 1.0
    pqrt_at = DoNOF.ERIS_attenuated(pqrt, Cintra, Cinter, 0, 1, 2, 3, 1, 4, nbf)
    pql_at_intra, pql_at_inter = DoNOF.ERIS_RI_attenuated(
        pql, Cintra, Cinter, 0, 1, 2, 3, 1, 4, nbf, nbfaux
    )
    eig = [-2.0, -1.0, -0.5, 1.0, 2.0]
    full = DoNOF.mp2_eq(eig, pqrt, pqrt_at, 1, 3, nbf)
    ri = DoNOF.mp2_RI_eq(
        eig, pql, pql_at_intra, pql_at_inter,
        0, 1, 2, 3, 1, 4, 1, 3, nbf, nbfaux,
    )
    @test ri ≈ full atol=1e-8
end

@testset "PNOF8 nondynamic correlation uses strided weak orbitals" begin
    n = [0.9, 0.8, 0.2, 0.1, 0.05, 0.02]
    p = (
        ipnof=8, no1=0, nbeta=2, nalpha=2, nsoc=0,
        ndoc=2, ndns=2, ncwo=2, nbf5=6, nbf=6, RI=false, nbfaux=0,
    )
    C = Matrix{Float64}(I, 6, 6)
    H = zeros(6, 6)
    eri = zeros(6, 6, 6, 6)
    for i = 1:6, j = 1:6
        eri[i, j, i, j] = 0.01 * (i + j)
        eri[j, i, j, i] = 0.01 * (i + j)
    end
    _, K_MO, _ = DoNOF.computeJKH_MO(C, H, eri, p)

    fi = 2.0 .* n .* (1.0 .- n)
    CK = fi .* fi'
    CK[1:2, 1:2] .= 0.0
    beta = sqrt.((1.0 .- abs.(1.0 .- 2.0 .* n)) .* n)
    for (strong, weak) in ((1, [4, 6]), (2, [3, 5]))
        CK[strong, weak] .= beta[strong] .* beta[weak]
        CK[weak, strong] .= beta[weak] .* beta[strong]
        CK[weak, weak] .= -beta[weak] .* beta[weak]'
    end
    CK[diagind(CK)] .= 0.0
    expected = -sum(CK .* K_MO')

    ECndHF, ECndl = DoNOF.ECorrNonDyn(n, C, H, eri, nothing, p)
    @test ECndHF ≈ 0.0 atol=1e-12
    @test ECndl ≈ expected atol=1e-12
end

@testset "NOF-MBPT RPA matrices admit a Hermitian Cholesky factorization" begin
    eig = [-2.0, -1.0, 1.0, 2.0]
    _, _, ApB = DoNOF._build_AmB_ApB(eig, zeros(4, 4, 4, 4), 2, 4)
    @test ApB ≈ ApB' atol=1e-14
    L = cholesky(Symmetric((ApB + ApB') / 2)).L
    @test size(L) == (4, 4)
    @test all(isfinite, L)
end

@testset "NOF-MBPT restricted CCSD preserves the ERI permutation" begin
    raw = zeros(2, 2, 2, 2)
    for p = 1:2, q = 1:2, r = 1:2, s = 1:2
        raw[p, q, r, s] = 0.002 * (p + 2 * (q - 1) + 4 * (r - 1) + 8 * (s - 1))
    end
    eri = zeros(2, 2, 2, 2)
    for permutation in (
        (1, 2, 3, 4), (2, 1, 4, 3), (3, 4, 1, 2), (4, 3, 2, 1),
        (1, 2, 4, 3), (2, 1, 3, 4), (3, 4, 2, 1), (4, 3, 1, 2),
    )
        eri .+= permutedims(raw, permutation)
    end
    eri ./= 8
    eri_at = 0.5 .* eri
    energy = redirect_stdout(devnull) do
        DoNOF._ccsd_eq_nof_jl([-1.2, 0.7], eri, eri_at, 1, 1, 2)
    end
    @test energy ≈ -3.802671537781958e-5 atol=2e-12

    direct = redirect_stdout(devnull) do
        DoNOF.ccsd_eq(
            [-1.2, 0.7], permutedims(eri, (3, 2, 1, 4)),
            permutedims(eri_at, (3, 2, 1, 4)), 1, 1, 2,
        )
    end
    @test energy ≈ direct atol=1e-14
end

@testset "NOF-MBPT rejects zero MP2 denominators" begin
    @test_throws ArgumentError DoNOF.mp2_eq(
        zeros(4), zeros(4, 4, 4, 4), zeros(4, 4, 4, 4), 1, 2, 4
    )
end
