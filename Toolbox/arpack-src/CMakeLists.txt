file(GLOB ARPACK_SRC "*.f")

add_library(arpack_obj OBJECT ${ARPACK_SRC})
sp_enable_fortran_64bit_integer(arpack_obj)
add_library(arpack $<TARGET_OBJECTS:arpack_obj>)

set_target_properties(arpack PROPERTIES
        ARCHIVE_OUTPUT_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/../../Libs
        LIBRARY_OUTPUT_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/../../Libs
)
