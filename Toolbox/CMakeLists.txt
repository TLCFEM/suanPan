target_sources(${PROJECT_NAME} PRIVATE
        argument.cpp
        async_print.cpp
        command.cpp
        Expression.cpp
        ExpressionParser.cpp
        HDF5Wrapper.cpp
        IntegrationPlan.cpp
        misc.cpp
        resampling.cpp
        tensor.cpp
        utility.cpp
)

if (SP_ENABLE_MPI)
    target_sources(${PROJECT_NAME} PRIVATE eigen_parpack.cpp eigen_pfeast.cpp)
else ()
    target_sources(${PROJECT_NAME} PRIVATE eigen_arpack.cpp eigen_feast.cpp)
endif ()

set(SP_ARGUMENT_COMPILE_DEFINITIONS)

if (SP_ENABLE_AOCL)
    list(APPEND SP_ARGUMENT_COMPILE_DEFINITIONS SUANPAN_AOCL)
endif ()

if (SUANPAN_DATE)
    list(APPEND SP_ARGUMENT_COMPILE_DEFINITIONS SUANPAN_DATE=${SUANPAN_DATE})
endif ()

if (SP_AMD64)
    if (SP_ENABLE_AVX512)
        list(APPEND SP_ARGUMENT_COMPILE_DEFINITIONS SUANPAN_AVX512)
    elseif (SP_ENABLE_AVX2)
        list(APPEND SP_ARGUMENT_COMPILE_DEFINITIONS SUANPAN_AVX2)
    elseif (SP_ENABLE_AVX)
        list(APPEND SP_ARGUMENT_COMPILE_DEFINITIONS SUANPAN_AVX)
    endif ()
endif ()

if (SP_ARGUMENT_COMPILE_DEFINITIONS)
    set_property(SOURCE ${CMAKE_CURRENT_SOURCE_DIR}/argument.cpp
            TARGET_DIRECTORY ${PROJECT_NAME}
            APPEND PROPERTY COMPILE_DEFINITIONS "${SP_ARGUMENT_COMPILE_DEFINITIONS}"
    )
endif ()
