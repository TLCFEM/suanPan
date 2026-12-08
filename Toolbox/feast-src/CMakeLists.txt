file(GLOB SPIKE_SRC CONFIGURE_DEPENDS
        spike-src/*.f
        spike-src/*.f90
)

# The X-prefixed files are templates included by the concrete SPIKE sources.
list(FILTER SPIKE_SRC EXCLUDE REGEX "spike-src/X[^/]*$")

set(FEAST_COMMON_SRC
        dzlsprim.f90
        feast_aux.f90
        sclsprim.f90
)

file(GLOB FEAST_SRC *.f90)
list(FILTER FEAST_SRC EXCLUDE REGEX "pdz")
list(FILTER FEAST_SRC EXCLUDE REGEX "(dzlsprim|feast_aux|sclsprim)\\.f90$")

file(GLOB FEAST_MPI_SRC *.f90)
list(FILTER FEAST_MPI_SRC EXCLUDE REGEX "(dzlsprim|feast_aux|sclsprim)\\.f90$")

set(SP_FEAST_COMPILE_DEFINITIONS)
set(SP_FEAST_COMPILE_OPTIONS)
if (SP_ENABLE_MKL)
    list(APPEND SP_FEAST_COMPILE_DEFINITIONS MKL)
endif ()

if (NOT COMPILER_IDENTIFIER MATCHES "vs") # GNU GCC COMPILER
    list(APPEND SP_FEAST_COMPILE_OPTIONS -ffree-line-length-none -ffixed-line-length-none)
endif ()

add_library(feast_comm_obj OBJECT ${FEAST_COMMON_SRC} ${SPIKE_SRC})
target_compile_definitions(feast_comm_obj PRIVATE ${SP_FEAST_COMPILE_DEFINITIONS})
target_compile_options(feast_comm_obj PRIVATE ${SP_FEAST_COMPILE_OPTIONS})

if (SP_ENABLE_MPI)
    add_library(feast_mpi_obj OBJECT ${FEAST_MPI_SRC})
    target_compile_definitions(feast_mpi_obj PRIVATE MPI ${SP_FEAST_COMPILE_DEFINITIONS})
    target_compile_options(feast_mpi_obj PRIVATE ${SP_FEAST_COMPILE_OPTIONS})
    target_link_libraries(feast_mpi_obj PRIVATE MPI::MPI_Fortran)

    add_library(pfeast $<TARGET_OBJECTS:feast_mpi_obj> $<TARGET_OBJECTS:feast_comm_obj>)

    set_target_properties(pfeast PROPERTIES
            ARCHIVE_OUTPUT_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/../../Libs
            LIBRARY_OUTPUT_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/../../Libs
    )
else ()
    add_library(feast_obj OBJECT ${FEAST_SRC})
    target_compile_definitions(feast_obj PRIVATE ${SP_FEAST_COMPILE_DEFINITIONS})
    target_compile_options(feast_obj PRIVATE ${SP_FEAST_COMPILE_OPTIONS})

    add_library(feast $<TARGET_OBJECTS:feast_obj> $<TARGET_OBJECTS:feast_comm_obj>)

    set_target_properties(feast PROPERTIES
            ARCHIVE_OUTPUT_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/../../Libs
            LIBRARY_OUTPUT_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/../../Libs
    )
endif ()
