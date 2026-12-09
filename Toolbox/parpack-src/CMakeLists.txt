file(GLOB PARPACK_SRC "*.f")

add_library(parpack_obj OBJECT ${PARPACK_SRC})
sp_enable_fortran_64bit_integer(parpack_obj)
target_link_libraries(parpack_obj PRIVATE MPI::MPI_Fortran)
add_library(parpack $<TARGET_OBJECTS:parpack_obj>)

set_target_properties(parpack PROPERTIES
        ARCHIVE_OUTPUT_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/../../Libs
        LIBRARY_OUTPUT_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/../../Libs
)

target_link_libraries(parpack PRIVATE arpack MPI::MPI_Fortran)
