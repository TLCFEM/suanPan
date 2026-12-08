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
list(FILTER FEAST_SRC EXCLUDE REGEX "(dzlsprim|feast_aux|sclsprim|sp_mpi_shim)\\.f90$")

file(GLOB FEAST_MPI_SRC *.f90)
list(FILTER FEAST_MPI_SRC EXCLUDE REGEX "(dzlsprim|feast_aux|sclsprim|sp_mpi_shim)\\.f90$")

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
sp_enable_fortran_64bit_integer(feast_comm_obj)

if (SP_ENABLE_MPI)
    # FEAST itself keeps the BLAS integer width (it calls the ILP64 MKL routines), but the
    # standard MPI library is always 32-bit. In a 64-bit indexing build every MPI call is
    # therefore routed through a thin shim that is compiled with default (32-bit) integers
    # and converts the scalars. In a 32-bit build the calls already match the MPI ABI.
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
        # The shim must keep the default 32-bit integers while the imported MKL target adds
        # -fdefault-integer-8 for ILP64. Drop the inherited libraries, then link only MPI.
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
