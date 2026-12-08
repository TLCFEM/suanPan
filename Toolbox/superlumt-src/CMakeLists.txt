file(GLOB SUPERLUMT_SRC "*.c")

add_library(superlumt ${SUPERLUMT_SRC})

set_target_properties(superlumt PROPERTIES
        ARCHIVE_OUTPUT_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/../../Libs
        LIBRARY_OUTPUT_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/../../Libs
)

target_compile_definitions(superlumt PRIVATE NDEBUG PRNTlevel=0 Add_ __OPENMP)
if (SP_ENABLE_64BIT_INDEXING)
    target_compile_definitions(superlumt PRIVATE _LONGINT)
endif ()

if (CMAKE_C_COMPILER_ID MATCHES "MSVC")
    target_compile_options(superlumt PRIVATE /W0)
    set_source_files_properties(await.c PROPERTIES COMPILE_OPTIONS "/Od")
else ()
    target_compile_options(superlumt PRIVATE -w)
    set_source_files_properties(await.c PROPERTIES COMPILE_OPTIONS "-O0")
endif ()

find_package(OpenMP REQUIRED COMPONENTS C)
target_link_libraries(superlumt PRIVATE OpenMP::OpenMP_C)
