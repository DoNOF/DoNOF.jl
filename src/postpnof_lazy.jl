const _POSTPNOF_LOCK = Threads.ReentrantLock()
const _NOFMP2_LOADED = Ref(false)
const _KOOPMANS_LOADED = Ref(false)
const _MBPT_LOADED = Ref(false)
const _ERPA_LOADED = Ref(false)

function _postpnof_dir()
    root = pkgdir(@__MODULE__)
    if isnothing(root)
        return @__DIR__
    end
    return joinpath(root, "src")
end

function _load_postpnof(filename, loaded)
    lock(_POSTPNOF_LOCK)
    try
        if !loaded[]
            Base.include(@__MODULE__, joinpath(_postpnof_dir(), filename))
            loaded[] = true
        end
    finally
        unlock(_POSTPNOF_LOCK)
    end
    return nothing
end

function _load_all_postpnof()
    _load_postpnof("nofmp2.jl", _NOFMP2_LOADED)
    _load_postpnof("koopmans.jl", _KOOPMANS_LOADED)
    _load_postpnof("mbpt.jl", _MBPT_LOADED)
    _load_postpnof("erpa.jl", _ERPA_LOADED)
    return nothing
end

function nofmp2(n, C, H, I, b_mnl, E_nuc, p, nofmp2strategy, tol)
    _load_postpnof("nofmp2.jl", _NOFMP2_LOADED)
    return Base.invokelatest() do
        _nofmp2_impl(n, C, H, I, b_mnl, E_nuc, p, nofmp2strategy, tol)
    end
end

function ext_koopmans(p, elag, n)
    _load_postpnof("koopmans.jl", _KOOPMANS_LOADED)
    return Base.invokelatest() do
        _ext_koopmans_impl(p, elag, n)
    end
end

function mbpt(n, C, H, I, b_mnl, E_nuc, E_elec, p, Dipole=nothing)
    _load_postpnof("mbpt.jl", _MBPT_LOADED)
    return Base.invokelatest() do
        _mbpt_impl(n, C, H, I, b_mnl, E_nuc, E_elec, p, Dipole)
    end
end

function erpa(n, C, H, I_AO, E_nuc, E_elec, pp)
    _load_postpnof("erpa.jl", _ERPA_LOADED)
    return Base.invokelatest() do
        _erpa_impl(n, C, H, I_AO, E_nuc, E_elec, pp)
    end
end

if get(ENV, "DONOF_PRECOMPILE_POST", "0") == "1"
    _load_all_postpnof()
end
