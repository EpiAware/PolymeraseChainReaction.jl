@testitem "the package loads with documentation" begin
    using PolymeraseChainReaction

    @test PolymeraseChainReaction isa Module
    @test Base.Docs.hasdoc(PolymeraseChainReaction, :PolymeraseChainReaction)
end
