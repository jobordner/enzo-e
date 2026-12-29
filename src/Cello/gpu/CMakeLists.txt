add_library(Cello_gpu
   CUDAUtil.cu
   CUDAUtil.h
)

add_library(Cello::gpu ALIAS Cello_gpu)

## target_compile_options(Cello_gpu PRIVATE $<$<COMPILE_LANGUAGE:CUDA>:-G -g> )

target_link_options(Cello_gpu PRIVATE ${Cello_TARGET_LINK_OPTIONS})

