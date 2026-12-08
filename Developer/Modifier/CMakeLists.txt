add_library(ModifierExample SHARED
        ModifierExample.cpp
        ../../Domain/Group/Group.cpp
        ../../Domain/Node.cpp
        ../../Domain/Tag.cpp
        ../../Element/Element.cpp
        ../../Element/Modifier/Modifier.cpp
        ../../Material/Material.cpp
        ../../Section/Section.cpp
        ../../Include/fmt/src/format.cc
)

set_target_properties(ModifierExample PROPERTIES
        LIBRARY_OUTPUT_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/../../Libs
)

target_compile_definitions(ModifierExample PRIVATE SUANPAN_DLL)

if (CMAKE_SYSTEM_NAME MATCHES "Darwin") # MAC PLATFORM
    target_link_options(ModifierExample PRIVATE -Wl,-U,_SUANPAN_PRINT)
endif ()

target_link_libraries(ModifierExample PRIVATE suanPan)

install(TARGETS ModifierExample)
