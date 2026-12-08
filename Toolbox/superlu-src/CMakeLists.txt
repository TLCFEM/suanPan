file(GLOB SUPERLU_SRC "*.c")

add_library(superlu STATIC ${SUPERLU_SRC})

set_target_properties(superlu PROPERTIES
        ARCHIVE_OUTPUT_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/../../Libs
        LIBRARY_OUTPUT_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/../../Libs
)

target_compile_definitions(superlu PRIVATE NDEBUG PRNTlevel=0 Add_)

if (CMAKE_C_COMPILER_ID MATCHES "MSVC")
    target_compile_options(superlu PRIVATE /W0)
else ()
    target_compile_options(superlu PRIVATE -w)
endif ()
