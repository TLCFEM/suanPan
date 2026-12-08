include(${CMAKE_CURRENT_LIST_DIR}/../Module.cmake)

suanpan_add_developer_module(ModuleBundle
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
