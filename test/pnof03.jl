using DoNOF
using LinearAlgebra
using Random
using Test

function _pnof03_params(
    ipnof;
    no1 = 0,
    ndoc = 2,
    nbeta = 2,
    nalpha = 2,
    ndns = 2,
    ncwo = 2,
    nbf5 = 6,
    nv = 6,
)
    return (
        ipnof = ipnof,
        ista = 0,
        no1 = no1,
        ndoc = ndoc,
        nsoc = nalpha - nbeta,
        nbeta = nbeta,
        nalpha = nalpha,
        ndns = ndns,
        ncwo = ncwo,
        nbf5 = nbf5,
        nbf = nbf5,
        nv = nv,
        noptorb = nbf5,
        nbfaux = 0,
        RI = false,
        gpu = false,
        h_cut = 0.02 * sqrt(2.0),
    )
end

function _pnof03_occupations(x, p)
    return DoNOF.ocupacion(
        x, p.no1, p.ndoc, p.nalpha, p.nv, p.nbf5, p.ndns, p.ncwo, "EBI", p.ipnof
    )
end

@testset "PNOF0-3 coefficients and derivatives" begin
    n = [0.90, 0.80, 0.10, 0.08, 0.07, 0.05]
    dn = Matrix{Float64}(I, 6, 6)
    eps = 1e-6
    for ipnof = 0:3
        p = _pnof03_params(ipnof)
        cj, ck = DoNOF.PNOFi_selector(n, p)
        Dcj, Dck = DoNOF.der_PNOFi_selector(n, dn, p)
        @test cj ≈ cj' atol=1e-13
        @test ck ≈ ck' atol=1e-13
        for k = 1:6
            step = zeros(6)
            step[k] = eps
            cj_plus, ck_plus = DoNOF.PNOFi_selector(n + step, p)
            cj_minus, ck_minus = DoNOF.PNOFi_selector(n - step, p)
            @test 2 .* Dcj[:, :, k] ≈ (cj_plus - cj_minus) ./ (2eps) atol=3e-6 rtol=3e-5
            @test 2 .* Dck[:, :, k] ≈ (ck_plus - ck_minus) ./ (2eps) atol=3e-6 rtol=3e-5
        end
    end
end

@testset "PNOF0-3 exact two-electron limit" begin
    n = [0.80, 0.15, 0.05]
    root = sqrt.(n)
    expected_ck = root * root'
    expected_ck[2:3, 2:3] .*= -1.0
    expected_ck[diagind(expected_ck)] .= 0.0
    for ipnof = 0:3
        p = _pnof03_params(ipnof; ndoc = 1, nbeta = 1, nalpha = 1, ndns = 1, nbf5 = 3, nv = 3)
        cj, ck = DoNOF.PNOFi_selector(n, p)
        @test cj ≈ zeros(3, 3) atol=1e-14
        @test ck ≈ expected_ck atol=1e-14
        @test DoNOF.diagonal_coulomb_weights(n, p) ≈ n
    end
end

@testset "PNOF0 and PNOF1 diagonal and hole contributions" begin
    n = [0.90, 0.80, 0.15, 0.15]
    p0 = _pnof03_params(0; nbf5 = 4, nv = 4)
    p1 = _pnof03_params(1; nbf5 = 4, nv = 4)
    cj0, ck0 = DoNOF.CJCKD0(n, 0, 2, 0, 2, 2, 2, 2)
    cj1, ck1 = DoNOF.CJCKD1(n, 0, 2, 0, 2, 2, 2, 2)
    @test DoNOF.diagonal_coulomb_weights(n, p0) ≈ n .^ 2
    @test DoNOF.diagonal_coulomb_weights(n, p1) ≈ n .^ 2
    @test cj0 ≈ 2 .* (n * n')
    @test cj1 ≈ cj0

    difference = ck1 - ck0
    difference[diagind(difference)] .= 0.0
    root_h = sqrt.(1.0 .- n[1:2])
    expected = zeros(4, 4)
    expected[1:2, 1:2] = root_h * root_h'
    expected[diagind(expected)] .= 0.0
    @test difference ≈ expected atol=1e-14
end

@testset "Bounded EBI occupations, Jacobians and restart" begin
    for ipnof = 0:3
        p = _pnof03_params(ipnof; ncwo = 0)
        x = DoNOF.guess_gamma_ebi(p.ndoc, p.nbf) .+ range(-0.03, 0.03, length = p.nv)
        n, dn = _pnof03_occupations(x, p)
        @test sum(n) ≈ p.nbeta atol=1e-11
        @test all(n[1:p.nbeta] .>= 0.5)
        @test all(n[(p.nbeta+1):end] .<= 0.5)
        @test all(isfinite, dn)

        eps = 1e-6
        for k = 1:p.nv
            step = zeros(p.nv)
            step[k] = eps
            n_plus, _ = _pnof03_occupations(x + step, p)
            n_minus, _ = _pnof03_occupations(x - step, p)
            @test dn[:, k] ≈ (n_plus - n_minus) ./ (2eps) atol=2e-7 rtol=2e-5
        end

        gamma = DoNOF.n_to_gammas_ebi(n, p.no1, p.ndoc, p.ndns, true)
        n_restart, _ = _pnof03_occupations(gamma, p)
        @test n_restart ≈ n atol=1e-10
    end
end

@testset "EBI fixed NO1 and endpoint handling" begin
    p = _pnof03_params(0; no1 = 1, ndoc = 1, ndns = 1, ncwo = 0, nv = 5)
    x = DoNOF.guess_gamma_ebi(p.ndoc, p.nbf, p.no1, p.nsoc)
    n, dn = _pnof03_occupations(x, p)
    @test n[1] == 1.0
    @test sum(n) ≈ 2.0 atol=1e-11
    @test all(iszero, dn[1, :])
    gamma = DoNOF.n_to_gammas_ebi(n, p.no1, p.ndoc, p.ndns, true)
    n_restart, _ = _pnof03_occupations(gamma, p)
    @test n_restart ≈ n atol=1e-10

    for N in (0.0, 4.0)
        n, dn = DoNOF.ocupacion_ebi(zeros(4), N)
        @test n ≈ fill(N / 4, 4)
        @test all(iszero, dn)
        @test all(isfinite, DoNOF.n_to_gammas_ebi(n))
    end
    for N in (-0.01, 4.01, NaN)
        @test_throws ArgumentError DoNOF.ocupacion_ebi(zeros(4), N)
    end
    n, dn = DoNOF.ocupacion_ebi([-1000.0, -2.0, 0.0, 3.0, 1000.0], 2.0, true)
    @test sum(n) ≈ 2.0 atol=1e-11
    @test all(isfinite, n)
    @test all(isfinite, dn)

    x_legacy = DoNOF.guess_gamma_ebi(2, 4)
    n_new, dn_new = DoNOF.ocupacion_ebi(x_legacy, 2, false)
    n_legacy, dn_legacy = DoNOF.ocupacion_ebi(x_legacy, 0, 2, 2, 4, 4, 2, 0)
    @test n_legacy ≈ n_new
    @test dn_legacy ≈ dn_new
    @test all(isfinite, DoNOF.guess_gamma_ebi(1000, 1001))
    @test_throws ErrorException DoNOF.ocupacion_ebi([-1000.0, 1000.0], 1.0)
end

@testset "EBI trial domain errors" begin
    p = merge(
        _pnof03_params(2; ndoc = 3, nbeta = 3, nalpha = 3, ndns = 3),
        (occ_method = "EBI",),
    )
    gamma = [fill(-2.0, 3); fill(2.0, 3)]
    J = zeros(6, 6)
    K = zeros(6, 6)
    H = zeros(6)
    @test_throws ArgumentError DoNOF.calcocce(gamma, J, K, H, p)
    @test DoNOF._occupation_trial_energy(gamma, J, K, H, p) == Inf
    @test DoNOF._occupation_trial_gradient(gamma, J, K, H, p) == zeros(6)
end

@testset "PNOF0-3 driver validation" begin
    geometry = """
    0 1
     H 0.0 0.0 0.0
     H 0.0 0.0 0.74
    """
    for ipnof = 0:3
        bset, p = DoNOF.molecule(geometry, "sto-3g", spherical=true)
        p.ipnof = ipnof
        p.occ_method = "Softmax"
        @test_throws ArgumentError DoNOF.energy(bset, p; printmode=false, do_fchk=false)
        @test_throws ArgumentError DoNOF.compute_2RDM(p, zeros(p.nbf5))
    end

    bset, p = DoNOF.molecule(geometry, "sto-3g", spherical=true)
    p.ipnof = 0
    p.occ_method = "EBI"
    fields = (:ndns, :nbf5, :no0, :nv, :nac, :ncwo, :noptorb, :nvar)
    before = Tuple(getfield(p, field) for field in fields)
    @test_throws ArgumentError DoNOF.energy(bset, p; do_hfidr=true, printmode=false, do_fchk=false)
    @test Tuple(getfield(p, field) for field in fields) == before
    @test_throws ArgumentError DoNOF.energy(bset, p; do_mbpt=true, printmode=false, do_fchk=false)
    @test Tuple(getfield(p, field) for field in fields) == before
    @test !isdefined(DoNOF, :energy2)

    no1 = p.no1
    @test_throws Exception DoNOF.hfidr(
        zeros(1, 1), zeros(1, 1), zeros(1, 1, 1, 1), 0.0, p; printmode=false
    )
    @test p.no1 == no1

    bset_open, p_open = DoNOF.molecule("""
    0 3
     H 0.0 0.0 0.0
     H 0.0 0.0 0.74
    """, "sto-3g", spherical=true)
    p_open.ipnof = 0
    p_open.occ_method = "EBI"
    @test_throws ArgumentError DoNOF.energy(bset_open, p_open; printmode=false, do_fchk=false)
end

const _PNOF03_BOHR_PER_ANGSTROM = 1 / 0.529177210903
const _PNOF03_LIH_REFERENCES = (
    -7.876192000446673,
    -7.8761935982539155,
    -7.883049056425217,
    -7.8779461505949735,
)

function _pnof03_geometry(kind, r)
    if kind == "H2"
        return """
        0 1
         H 0.0 0.0 0.0
         H 0.0 0.0 $r
        """
    end
    return """
    0 1
     Li 0.0 0.0 0.0
     H 0.0 0.0 $r
    """
end

function _pnof03_parameters(kind, r, ipnof, use_ri; no1 = 0)
    bset, p = DoNOF.molecule(_pnof03_geometry(kind, r), "sto-3g", spherical=true)
    p.ipnof = ipnof
    p.ista = 0
    p.RI = use_ri
    p.occ_method = "EBI"
    p.no1 = no1
    p.ndoc = p.nbeta - p.no1
    DoNOF._configure_ebi(p)
    return bset, p
end

function _pnof03_integrals(kind, r, ipnof, use_ri; no1 = 0)
    bset, p = _pnof03_parameters(kind, r, ipnof, use_ri; no1 = no1)
    S, T, V, H, I = DoNOF.compute_integrals(bset, p)
    return bset, p, S, H, I
end

function _pnof03_check_reference(kind, ipnof, reference, tolerance)
    r = kind == "H2" ? 0.74 : 1.595
    bset, p = _pnof03_parameters(kind, r, ipnof, false)
    p.orb_method = "ID"
    p.maxit = 300
    p.maxloop = 30
    p.threshgorb = 1e-5
    p.threshgocc = 1e-6
    p.threshen = 1e-10
    p.title = "$(kind)_PNOF$(ipnof)"
    E, C, n, _ = redirect_stdout(devnull) do
        DoNOF.energy(
            bset, p; printmode=false, do_dipole=false, do_fchk=false,
            do_lowdin_pop=false, do_m_diagnostic=false,
        )
    end
    pairs = kind == "H2" ? 1.0 : 2.0
    @test E ≈ reference atol=tolerance
    @test sum(n) ≈ pairs atol=1e-8
    @test (p.nbf5, p.no0, p.ncwo) == (p.nbf, 0, 0)
end

function _pnof03_gradient_errors(use_ri)
    bset, p, S, H, I = _pnof03_integrals("LiH", 1.595, 0, use_ri; no1 = 1)
    rng = Random.default_rng(144)
    C = DoNOF.orthonormalize(randn(rng, p.nbf, p.nbf), S, p)
    x = DoNOF.guess_gamma_ebi(p.ndoc, p.nbf, p.no1, p.nsoc)
    x .+= 0.05 .* randn(rng, p.nv)
    n, _ = _pnof03_occupations(x, p)
    cj, ck = DoNOF.PNOFi_selector(n, p)

    y0 = zeros(p.nvar)
    analytic = DoNOF.calcorbg(y0, n, cj, ck, C, H, I, p)
    numeric = zeros(p.nvar)
    eps = 1e-6
    for k = 1:p.nvar
        energies = map((-eps, eps)) do delta
            y = copy(y0)
            y[k] = delta
            Cnew = DoNOF.rotate_orbital(y, C, p)
            J, K, Hcore = DoNOF.computeJKH_MO(Cnew, H, I, p)
            DoNOF.calce(n, cj, ck, J, K, Hcore, p)
        end
        numeric[k] = (energies[2] - energies[1]) / (2eps)
    end
    orbital_error = maximum(abs.(analytic .- numeric))

    _, elag, _, _ = DoNOF.ENERGY1r(C, n, H, I, cj, ck, p)
    lag = 2 .* C * elag * C'
    analytic_nuclear = DoNOF.compute_geom_gradients(bset, n, C, cj, ck, elag, p)[2, 3]
    function lagrangian(r)
        bset_r, p_r, S_r, H_r, I_r = _pnof03_integrals("LiH", r, 0, use_ri; no1 = 1)
        cj_r, ck_r = DoNOF.PNOFi_selector(n, p_r)
        J, K, Hcore = DoNOF.computeJKH_MO(C, H_r, I_r, p_r)
        electronic = DoNOF.calce(n, cj_r, ck_r, J, K, Hcore, p_r)
        return electronic + DoNOF.compute_E_nuc(bset_r, p_r) - sum(lag .* S_r)
    end
    dr = 1e-4
    numeric_nuclear = (lagrangian(1.595 + dr) - lagrangian(1.595 - dr)) /
                      (2 * dr * _PNOF03_BOHR_PER_ANGSTROM)
    return orbital_error, abs(analytic_nuclear - numeric_nuclear)
end

mktempdir() do directory
    cd(directory) do
        @testset "PNOF0-3 molecular references" begin
            for ipnof = 0:3
                _pnof03_check_reference("H2", ipnof, -1.13728383424845, 1e-8)
            end
            for ipnof = 0:3
                _pnof03_check_reference("LiH", ipnof, _PNOF03_LIH_REFERENCES[ipnof+1], 2e-5)
            end
        end

        @testset "PNOF0 Full and RI gradients RI=$use_ri" for use_ri in (false, true)
            orbital_error, nuclear_error = _pnof03_gradient_errors(use_ri)
            @test orbital_error < 2e-6
            @test nuclear_error < 2e-6
        end
    end
end
