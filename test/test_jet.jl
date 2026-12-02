using JET
using PhysiologicallyBasedDemographicModels
using Test

@testset "JET static analysis" begin
    JET.test_package(
        PhysiologicallyBasedDemographicModels;
        target_modules = (PhysiologicallyBasedDemographicModels,),
        toplevel_logger = nothing,
    )
end
