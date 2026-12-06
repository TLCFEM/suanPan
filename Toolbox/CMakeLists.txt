target_sources(${PROJECT_NAME} PRIVATE
        argument.cpp
        async_print.cpp
        command.cpp
        Expression.cpp
        ExpressionParser.cpp
        graph.cpp
        HDF5Wrapper.cpp
        IntegrationPlan.cpp
        misc.cpp
        resampling.cpp
        sort_rcm.cpp
        tensor.cpp
        utility.cpp
)

if (SP_ENABLE_MPI)
    target_sources(${PROJECT_NAME} PRIVATE eigen_parpack.cpp eigen_pfeast.cpp)
else ()
    target_sources(${PROJECT_NAME} PRIVATE eigen_arpack.cpp eigen_feast.cpp)
endif ()

if (SP_ENABLE_AOCL)
    set_source_files_properties(argument.cpp PROPERTIES COMPILE_DEFINITIONS "SUANPAN_AOCL")
endif ()

if (SUANPAN_DATE)
    set_source_files_properties(argument.cpp PROPERTIES COMPILE_DEFINITIONS "SUANPAN_DATE=${SUANPAN_DATE}")
endif ()

if (SP_AMD64)
    if (SP_ENABLE_AVX512)
        set_source_files_properties(argument.cpp PROPERTIES COMPILE_DEFINITIONS "SUANPAN_AVX512")
    elseif (SP_ENABLE_AVX2)
        set_source_files_properties(argument.cpp PROPERTIES COMPILE_DEFINITIONS "SUANPAN_AVX2")
    elseif (SP_ENABLE_AVX)
        set_source_files_properties(argument.cpp PROPERTIES COMPILE_DEFINITIONS "SUANPAN_AVX")
    endif ()
endif ()
