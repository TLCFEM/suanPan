add_library(ElementExample SHARED
        ElementExample.cpp
        ../../Domain/Group/Group.cpp
        ../../Domain/Node.cpp
        ../../Domain/Tag.cpp
        ../../Element/Element.cpp
        ../../Material/Material.cpp
        ../../Section/Section.cpp
        ../../Include/fmt/src/format.cc
)

set_target_properties(ElementExample PROPERTIES
        LIBRARY_OUTPUT_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/../../Libs
)

target_compile_definitions(ElementExample PRIVATE SUANPAN_DLL)

if (CMAKE_SYSTEM_NAME MATCHES "Darwin") # MAC PLATFORM
    target_link_options(ElementExample PRIVATE -Wl,-U,_SUANPAN_PRINT)
endif ()

target_link_libraries(ElementExample PRIVATE suanPan)

install(TARGETS ElementExample)
