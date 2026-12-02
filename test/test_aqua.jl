using Aqua
using PhysiologicallyBasedDemographicModels
using Test

@testset "Aqua quality assurance" begin
    Aqua.test_all(PhysiologicallyBasedDemographicModels)
end
