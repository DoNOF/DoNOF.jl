using DoNOF
using LinearAlgebra
using Test

const _CRITICAL_BOHR_PER_ANGSTROM = 1 / 0.529177210903
const _CRITICAL_CACHE = Dict{String,Any}()

function _critical_cases()
    lines = readlines(joinpath(@__DIR__, "critical_cases.csv"))
    header = split(lines[1], ','; keepempty=true)
    return [Dict(header .=> split(line, ','; keepempty=true))
            for line in lines[2:end] if !isempty(line)]
end

const _CRITICAL_CASES = _critical_cases()
const _CRITICAL_REFERENCES = filter(case -> case["kind"] == "reference", _CRITICAL_CASES)
const _CRITICAL_BY_NAME = Dict(case["name"] => case for case in _CRITICAL_REFERENCES)

function _critical_molecule(case, r)
    if case["geometry"] == "LiH"
        distance = r === nothing ? 1.595 : r
        return """
        0 1
         Li 0.0 0.0 0.0
         H 0.0 0.0 $distance
        """
    end
    distance = r === nothing ? 0.74 : r
    return """
    0 1
     H 0.0 0.0 0.0
     H 0.0 0.0 $distance
    """
end

function _critical_parameters(case; r=nothing, ri=nothing)
    bset, p = DoNOF.molecule(
        _critical_molecule(case, r), String(case["basis"]), spherical=true
    )
    p.ipnof = parse(Int, case["ipnof"])
    p.ista = 0
    p.occ_method = String(case["occ_method"])
    p.orb_method = String(case["orb_method"])
    p.RI = ri === nothing ? case["ri"] == "true" : ri
    p.maxit = parse(Int, case["maxit"])
    p.maxloop = parse(Int, case["maxloop"])
    p.threshgorb = parse(Float64, case["gradient_orb"])
    p.threshgocc = parse(Float64, case["gradient_occ"])
    p.threshen = parse(Float64, case["energy_occ"])
    p.title = case["name"]
    return bset, p
end

function _critical_run(case; r=nothing, state=nothing, ri=nothing)
    bset, p = _critical_parameters(case; r=r, ri=ri)
    C = state === nothing ? nothing : state[2]
    n = state === nothing ? nothing : state[3]
    fmiug0 = state === nothing ? nothing : state[4]
    E, C_new, n_new, fmiug0_new = redirect_stdout(devnull) do
        DoNOF.energy(
            bset, p; C=C, n=n, fmiug0=fmiug0, printmode=false,
            do_dipole=false, do_fchk=false, do_lowdin_pop=false,
            do_m_diagnostic=false,
        )
    end
    return E, C_new, n_new, fmiug0_new, bset, p
end

function _critical_reference(case)
    name = case["name"]
    if !haskey(_CRITICAL_CACHE, name)
        parent = case["restart_from"]
        state = isempty(parent) ? nothing : _critical_reference(_CRITICAL_BY_NAME[parent])
        _CRITICAL_CACHE[name] = _critical_run(case; state=state)
    end
    return _CRITICAL_CACHE[name]
end

function _critical_lagrangian_gradient(case)
    r0 = parse(Float64, case["r0"])
    dr = parse(Float64, case["dr"])
    use_ri = case["ri"] == "true"
    state = _critical_run(case; r=r0, ri=use_ri)
    C, n, bset, p = state[2], state[3], state[5], state[6]
    S, _, _, H, I = DoNOF.compute_integrals(bset, p)
    cj, ck = DoNOF.PNOFi_selector(n, p)
    _, elag, _, _ = DoNOF.ENERGY1r(C, n, H, I, cj, ck, p)
    lag = 2 .* C * elag * C'
    analytic = DoNOF.compute_geom_gradients(bset, n, C, cj, ck, elag, p)[2, 3]

    function lagrangian(r)
        bset_r, p_r = _critical_parameters(case; r=r, ri=use_ri)
        S_r, _, _, H_r, I_r = DoNOF.compute_integrals(bset_r, p_r)
        cj_r, ck_r = DoNOF.PNOFi_selector(n, p_r)
        J, K, Hcore = DoNOF.computeJKH_MO(C, H_r, I_r, p_r)
        electronic = DoNOF.calce(n, cj_r, ck_r, J, K, Hcore, p_r)
        return electronic + DoNOF.compute_E_nuc(bset_r, p_r) - sum(lag .* S_r)
    end

    numeric = (lagrangian(r0 + dr) - lagrangian(r0 - dr)) /
              (2 * dr * _CRITICAL_BOHR_PER_ANGSTROM)
    return analytic, numeric
end

mktempdir() do directory
    cd(directory) do
        @testset "Shared critical cases: $(case["name"])" for case in _CRITICAL_REFERENCES
            state = _critical_reference(case)
            E, n = state[1], state[3]
            @test E ≈ parse(Float64, case["reference"]) atol=parse(Float64, case["tolerance"])
            @test sum(n) ≈ parse(Float64, case["electron_pairs"]) atol=1e-9
            @test all(isfinite, n)
        end

        for case in filter(case -> case["kind"] == "full_ri", _CRITICAL_CASES)
            @testset "Shared critical cases: $(case["name"])" begin
                full = _critical_run(case; ri=false)
                ri = _critical_run(case; ri=true)
                @test ri[1] ≈ full[1] atol=parse(Float64, case["tolerance"])
                @test sum(full[3]) ≈ 1.0 atol=1e-9
                @test sum(ri[3]) ≈ 1.0 atol=1e-9
            end
        end

        for case in filter(case -> case["kind"] == "gradient", _CRITICAL_CASES)
            @testset "Shared critical cases: $(case["name"])" begin
                analytic, numeric = _critical_lagrangian_gradient(case)
                @test analytic ≈ numeric atol=parse(Float64, case["tolerance"])
            end
        end
    end
end
