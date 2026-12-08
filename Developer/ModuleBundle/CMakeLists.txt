add_library(ModuleBundle SHARED
        ../../Domain/Node.cpp
        ../../Domain/Tag.cpp
        ../../Domain/Group/Group.cpp
        ../../Element/Element.cpp
        ../../Material/Material.cpp
        ../../Section/Section.cpp
        ../Element/ElementExample.cpp
        ../Material/MaterialExample.cpp
        ../Material/ElasticExternal.cpp
        ../Section/SectionExample.cpp
        ../../Include/fmt/src/format.cc
)

set_target_properties(ModuleBundle PROPERTIES
        LIBRARY_OUTPUT_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/../../Libs
)

target_compile_definitions(ModuleBundle PRIVATE SUANPAN_DLL)

if (CMAKE_SYSTEM_NAME MATCHES "Darwin") # MAC PLATFORM
    target_link_options(ModuleBundle PRIVATE -Wl,-U,_SUANPAN_PRINT)
endif ()

target_link_libraries(ModuleBundle PRIVATE suanPan)

install(TARGETS ModuleBundle)
