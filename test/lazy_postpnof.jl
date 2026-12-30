@testset "Lazy optional postprocessing" begin
    @test !DoNOF._KOOPMANS_LOADED[]
    @test !isdefined(DoNOF, :_ext_koopmans_impl)
    @test !DoNOF._MBPT_LOADED[]

    result = redirect_stdout(devnull) do
        DoNOF.ext_koopmans(
            (nbf5=2,),
            [1.0 0.1; 0.1 0.5],
            [0.9, 0.1],
        )
    end

    @test isnothing(result)
    @test DoNOF._KOOPMANS_LOADED[]
    @test isdefined(DoNOF, :_ext_koopmans_impl)
    @test !DoNOF._MBPT_LOADED[]
    @test !isdefined(DoNOF, :_mbpt_impl)
end
