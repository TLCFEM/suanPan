add_library(MaterialExample SHARED
        ElasticExternal.cpp
        MaterialExample.cpp
        ../../Domain/Tag.cpp
        ../../Material/Material.cpp
        ../../Include/fmt/src/format.cc
)

set_target_properties(MaterialExample PROPERTIES
        LIBRARY_OUTPUT_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/../../Libs
)

target_compile_definitions(MaterialExample PRIVATE SUANPAN_DLL)

if (CMAKE_SYSTEM_NAME MATCHES "Darwin") # MAC PLATFORM
    target_link_options(MaterialExample PRIVATE -Wl,-U,_SUANPAN_PRINT)
endif ()

target_link_libraries(MaterialExample PRIVATE suanPan)

install(TARGETS MaterialExample)
