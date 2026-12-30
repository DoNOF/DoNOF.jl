function _ext_koopmans_impl(p, elag, n)

    elag_small = view(elag, 1:p.nbf5, 1:p.nbf5)
    n_sqrt = 1 ./ sqrt.(n)
    @tullio nu[q, p] := -elag_small[q, p] * n_sqrt[q] * n_sqrt[p]

    println("")
    println("---------------------------")
    println(" Extended Koopmans Theorem ")
    println("   Ionization Potentials   ")
    println("---------------------------")

    eigval, eigvec = eigen(nu)
    println(" OM        (eV)")
    println("---------------------------")
    for (i, val) in enumerate(reverse(eigval))
        @printf(" %3i       %7.3f\n", i, real(val) * 27.2114)
    end

    println("")
    @printf("EKT IP: %7.3f eV", real(eigval[1]) * 27.2114)
    println("")
end
