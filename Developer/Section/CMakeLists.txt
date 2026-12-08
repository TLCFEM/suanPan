include(${CMAKE_CURRENT_LIST_DIR}/../Module.cmake)

suanpan_add_developer_module(SectionExample
        SectionExample.cpp
        ../../Domain/Tag.cpp
        ../../Material/Material.cpp
        ../../Section/Section.cpp
        ../../Include/fmt/src/format.cc
)
