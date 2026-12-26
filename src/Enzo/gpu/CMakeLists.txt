# See LICENSE_CELLO file for license and copyright information

add_library(Enzo_gpu
   CloudyCoolingData.h
   CoolData.h
   CUDAUtil.h
   cuPPM.cu
   cuPPM.cuh
   cuPPM.h
   EquilibriumTable.h
   Fluxes.h
   fortran.def
   gpu.hpp
   macros_and_parameters.h
   message.h
   RadiationFieldData.h
   RateData.h
   SaveSubgridFluxCUDA.cu
   SaveSubgridFluxCUDA.h
   TestProblemData.h
   transpose_cuda.cuh
   typedefs.h
)

add_library(Enzo::gpu ALIAS Enzo_gpu)

# the following can be improved
# target_link_libraries(Enzo_gpu
#   PUBLIC enzo ${CELLO_LIBS}
# )
target_link_options(Enzo_gpu PRIVATE ${Cello_TARGET_LINK_OPTIONS})
target_compile_options(Enzo_gpu PRIVATE $<$<COMPILE_LANGUAGE:CUDA>:-G -g> )

