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

if (NOT OpenMP_Fortran_FOUND)
    list(APPEND FEAST_COMMON_SRC omp_lib_stub.f90)
endif ()

file(GLOB FEAST_SRC *.f90)
list(FILTER FEAST_SRC EXCLUDE REGEX "pdz")
list(FILTER FEAST_SRC EXCLUDE REGEX "(dzlsprim|feast_aux|sclsprim|sp_mpi_shim|omp_lib_stub)\\.f90$")

file(GLOB FEAST_MPI_SRC *.f90)
list(FILTER FEAST_MPI_SRC EXCLUDE REGEX "(dzlsprim|feast_aux|sclsprim|sp_mpi_shim|omp_lib_stub)\\.f90$")

set(SP_FEAST_COMPILE_DEFINITIONS)
set(SP_FEAST_COMPILE_OPTIONS)
if (SP_ENABLE_MKL)
    list(APPEND SP_FEAST_COMPILE_DEFINITIONS MKL)
endif ()

if (CMAKE_Fortran_COMPILER_ID MATCHES "GNU") # GNU GCC COMPILER
    list(APPEND SP_FEAST_COMPILE_OPTIONS -ffree-line-length-none -ffixed-line-length-none)
endif ()

add_library(feast_comm_obj OBJECT ${FEAST_COMMON_SRC} ${SPIKE_SRC})
target_compile_definitions(feast_comm_obj PRIVATE ${SP_FEAST_COMPILE_DEFINITIONS})
target_compile_options(feast_comm_obj PRIVATE ${SP_FEAST_COMPILE_OPTIONS})
sp_enable_fortran_64bit_integer(feast_comm_obj)

if (SP_ENABLE_MPI)
    if (SP_ENABLE_64BIT_INDEXING)
        list(APPEND SP_FEAST_COMPILE_DEFINITIONS
                MPI_ALLREDUCE=sp_mpi_allreduce
                MPI_BCAST=sp_mpi_bcast
                MPI_BARRIER=sp_mpi_barrier
                MPI_COMM_RANK=sp_mpi_comm_rank
                MPI_COMM_SIZE=sp_mpi_comm_size
                MPI_COMM_SPLIT=sp_mpi_comm_split
                MPI_ISEND=sp_mpi_isend
                MPI_RECV=sp_mpi_recv
        )
    endif ()

    add_library(feast_mpi_obj OBJECT ${FEAST_MPI_SRC})
    target_compile_definitions(feast_mpi_obj PRIVATE MPI ${SP_FEAST_COMPILE_DEFINITIONS})
    target_compile_options(feast_mpi_obj PRIVATE ${SP_FEAST_COMPILE_OPTIONS})
    target_link_libraries(feast_mpi_obj PRIVATE MPI::MPI_Fortran)
    sp_enable_fortran_64bit_integer(feast_mpi_obj)

    if (SP_ENABLE_64BIT_INDEXING)
        add_library(feast_mpi_shim_obj OBJECT sp_mpi_shim.f90)
        set_target_properties(feast_mpi_shim_obj PROPERTIES LINK_LIBRARIES "MPI::MPI_Fortran")
        target_link_libraries(feast_mpi_shim_obj PRIVATE MPI::MPI_Fortran)

        add_library(pfeast $<TARGET_OBJECTS:feast_mpi_obj> $<TARGET_OBJECTS:feast_comm_obj> $<TARGET_OBJECTS:feast_mpi_shim_obj>)
    else ()
        add_library(pfeast $<TARGET_OBJECTS:feast_mpi_obj> $<TARGET_OBJECTS:feast_comm_obj>)
    endif ()

    set_target_properties(pfeast PROPERTIES
            ARCHIVE_OUTPUT_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/../../Libs
            LIBRARY_OUTPUT_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/../../Libs
    )

    target_link_libraries(pfeast PRIVATE MPI::MPI_Fortran)
else ()
    add_library(feast_obj OBJECT ${FEAST_SRC})
    target_compile_definitions(feast_obj PRIVATE ${SP_FEAST_COMPILE_DEFINITIONS})
    target_compile_options(feast_obj PRIVATE ${SP_FEAST_COMPILE_OPTIONS})
    sp_enable_fortran_64bit_integer(feast_obj)

    add_library(feast $<TARGET_OBJECTS:feast_obj> $<TARGET_OBJECTS:feast_comm_obj>)

    set_target_properties(feast PROPERTIES
            ARCHIVE_OUTPUT_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/../../Libs
            LIBRARY_OUTPUT_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/../../Libs
    )
endif ()
