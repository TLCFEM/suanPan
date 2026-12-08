add_library(SectionExample SHARED
        SectionExample.cpp
        ../../Domain/Tag.cpp
        ../../Material/Material.cpp
        ../../Section/Section.cpp
        ../../Include/fmt/src/format.cc
)

set_target_properties(SectionExample PROPERTIES
        LIBRARY_OUTPUT_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/../../Libs
)

target_compile_definitions(SectionExample PRIVATE SUANPAN_DLL)

if (CMAKE_SYSTEM_NAME MATCHES "Darwin") # MAC PLATFORM
    target_link_options(SectionExample PRIVATE -Wl,-U,_SUANPAN_PRINT)
endif ()

target_link_libraries(SectionExample PRIVATE suanPan)

install(TARGETS SectionExample)
